//! B1 · Recovery after acute illness (`recovery.rs`).
//!
//! Pure, read-only observation adapter, Halm et al. (PMID 9600479) clinical stability
//! evaluator, reversible post-discharge functional recovery model, structural floor
//! deduplication (`insult_id`), Herridge ARDS (PMID 21470008) & Iwashyna sepsis
//! (PMID 20978258) distinct endpoint adapters, and competing-death accounting.
//!
//! Zero hidden coupling into acute solvers or irreversible organ floors.

use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

pub const US_PER_DAY: i64 = 86_400_000_000;
pub const MAX_ABS_US: i64 = 9_007_199_254_740_991;

/// Provenance PMIDs for B1 (verified clean, zero retractions in Wave B/C audit).
pub const RECOVERY_PMIDS: &[&str] = &[
    "9600479",  // Halm et al. 1998 JAMA (CAP clinical stability thresholds)
    "21470008", // Herridge et al. 2011 NEJM (ARDS 5-year functional outcomes)
    "20978258", // Iwashyna et al. 2010 JAMA (severe sepsis cognitive & ADL/IADL outcomes)
    "26858290", // Austin et al. 2016 Circulation (competing risks CIF)
];

fn resolve_us(at_us: Option<i64>, at_days: Option<f64>, label: &str) -> Result<i64, String> {
    match (at_us, at_days) {
        (Some(u), Some(d)) => {
            if !d.is_finite() {
                return Err(format!("{label}_days must be finite"));
            }
            let du = (d * (US_PER_DAY as f64)).round_ties_even();
            if !du.is_finite() || du.abs() > (MAX_ABS_US as f64) {
                return Err(format!("{label}_days out of safe microsecond range"));
            }
            if (u - (du as i64)).abs() > 1 {
                return Err(format!(
                    "conflicting {label} representations: {u} us vs {d} days"
                ));
            }
            if u.abs() > MAX_ABS_US {
                return Err(format!("{label}_us out of safe range"));
            }
            Ok(u)
        }
        (Some(u), None) => {
            if u.abs() > MAX_ABS_US {
                return Err(format!("{label}_us out of safe range"));
            }
            Ok(u)
        }
        (None, Some(d)) => {
            if !d.is_finite() {
                return Err(format!("{label}_days must be finite"));
            }
            let du = (d * (US_PER_DAY as f64)).round_ties_even();
            if !du.is_finite() || du.abs() > (MAX_ABS_US as f64) {
                return Err(format!("{label}_days out of safe microsecond range"));
            }
            Ok(du as i64)
        }
        (None, None) => Err(format!("missing {label}_us or {label}_days")),
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum SupportStatus {
    RoomAir,
    Oxygen,
    AssistedVentilation,
    Unknown,
}

impl Default for SupportStatus {
    fn default() -> Self {
        SupportStatus::Unknown
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PanelSpec {
    #[serde(default = "default_hr_max")]
    pub hr_max_bpm: f64,
    #[serde(default = "default_sbp_min")]
    pub sbp_min_mmhg: f64,
    #[serde(default = "default_rr_max")]
    pub rr_max_bpm: f64,
    #[serde(default = "default_spo2_min")]
    pub spo2_min_pct: f64,
    #[serde(default = "default_temp_max")]
    pub temp_max_c: f64,
    /// When true, panel stability requires explicitly documented `support_status == room_air`.
    #[serde(default)]
    pub require_room_air: bool,
    /// When true, requires `mental_status_normal == Some(true)` (full Halm panel).
    #[serde(default)]
    pub require_mental_status: bool,
    /// When true, requires `eating_able == Some(true)` (full Halm panel).
    #[serde(default)]
    pub require_eating_ability: bool,
    /// Optional sustained stability duration (in days) requiring consecutive qualifying visits.
    #[serde(default)]
    pub sustained_duration_days: Option<f64>,
    /// Maximum allowed gap between consecutive qualifying visits for sustained confirmation.
    #[serde(default)]
    pub sustained_max_gap_days: Option<f64>,
}

fn default_hr_max() -> f64 {
    100.0
}
fn default_sbp_min() -> f64 {
    90.0
}
fn default_rr_max() -> f64 {
    24.0
}
fn default_spo2_min() -> f64 {
    90.0
}
fn default_temp_max() -> f64 {
    37.2
}

impl Default for PanelSpec {
    fn default() -> Self {
        Self {
            hr_max_bpm: default_hr_max(),
            sbp_min_mmhg: default_sbp_min(),
            rr_max_bpm: default_rr_max(),
            spo2_min_pct: default_spo2_min(),
            temp_max_c: default_temp_max(),
            require_room_air: false,
            require_mental_status: false,
            require_eating_ability: false,
            sustained_duration_days: None,
            sustained_max_gap_days: None,
        }
    }
}

impl PanelSpec {
    pub fn validate(&self) -> Result<(), String> {
        if !self.hr_max_bpm.is_finite() || self.hr_max_bpm <= 0.0 {
            return Err("panel_spec.hr_max_bpm must be finite and > 0".into());
        }
        if !self.sbp_min_mmhg.is_finite() || self.sbp_min_mmhg <= 0.0 {
            return Err("panel_spec.sbp_min_mmhg must be finite and > 0".into());
        }
        if !self.rr_max_bpm.is_finite() || self.rr_max_bpm <= 0.0 {
            return Err("panel_spec.rr_max_bpm must be finite and > 0".into());
        }
        if !self.spo2_min_pct.is_finite() || !(0.0..=100.0).contains(&self.spo2_min_pct) {
            return Err("panel_spec.spo2_min_pct must be within 0..=100".into());
        }
        if !self.temp_max_c.is_finite() || !(30.0..=45.0).contains(&self.temp_max_c) {
            return Err("panel_spec.temp_max_c must be within 30..=45 C".into());
        }
        if let Some(d) = self.sustained_duration_days {
            if !d.is_finite() || d < 0.0 {
                return Err("panel_spec.sustained_duration_days must be finite and >= 0".into());
            }
        }
        if let Some(g) = self.sustained_max_gap_days {
            if !g.is_finite() || g <= 0.0 {
                return Err("panel_spec.sustained_max_gap_days must be finite and > 0".into());
            }
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Visit {
    pub person_id: String,
    pub episode_id: String,
    pub admission_id: String,
    pub visit_id: String,
    #[serde(default)]
    pub at_us: Option<i64>,
    #[serde(default)]
    pub at_days: Option<f64>,
    #[serde(default)]
    pub known_at_us: Option<i64>,
    #[serde(default)]
    pub known_at_days: Option<f64>,
    #[serde(default)]
    pub support_status: SupportStatus,
    /// Inspired oxygen fraction strictly in `(0, 1]` (e.g. `0.21` room air, `0.40` O2).
    #[serde(default)]
    pub fio2_fraction: Option<f64>,
    #[serde(default)]
    pub circulatory_support: Option<String>,
    /// Observed pulse / heart rate (beats/min).
    #[serde(default)]
    pub hr_bpm: Option<f64>,
    /// Measured systolic blood pressure (mmHg) — arterial MAP cannot substitute.
    #[serde(default)]
    pub sbp_mmhg: Option<f64>,
    /// Observed respiratory rate (breaths/min).
    #[serde(default)]
    pub rr_bpm: Option<f64>,
    /// Observed pulse oximetry SpO2 (% in `[0, 100]`) — strictly distinct from arterial SaO2 / PaO2.
    #[serde(default)]
    pub spo2_pct: Option<f64>,
    /// Documented temperature (°C) with site/method.
    #[serde(default)]
    pub temp_c: Option<f64>,
    #[serde(default)]
    pub temp_site: Option<String>,
    /// Arterial oxygen tension PaO2 (mmHg) — strictly distinct from SpO2 / SaO2.
    #[serde(default)]
    pub pao2_mmhg: Option<f64>,
    /// Arterial blood gas saturation SaO2 (%) — strictly distinct from pulse oximetry SpO2.
    #[serde(default)]
    pub sao2_pct: Option<f64>,
    #[serde(default)]
    pub mental_status_normal: Option<bool>,
    #[serde(default)]
    pub eating_able: Option<bool>,
    #[serde(default)]
    pub method: Option<String>,
    #[serde(default)]
    pub source_ref: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PanelReading {
    pub person_id: String,
    pub episode_id: String,
    pub admission_id: String,
    pub visit_id: String,
    pub at_us: i64,
    pub known_at_us: i64,
    pub support_status: SupportStatus,
    pub fio2_fraction: Option<f64>,
    pub circulatory_support: Option<String>,
    /// Distinct oxygenation fields (NEVER conflated).
    pub spo2_pct: Option<f64>,
    pub sao2_pct: Option<f64>,
    pub pao2_mmhg: Option<f64>,
    pub pao2_fio2_ratio_mmhg: Option<f64>,
    /// Per-measure qualification: `Some(true)` = qualifies, `Some(false)` = fails, `None` = missing.
    pub hr_qualifies: Option<bool>,
    pub sbp_qualifies: Option<bool>,
    pub rr_qualifies: Option<bool>,
    pub spo2_qualifies: Option<bool>,
    pub temp_qualifies: Option<bool>,
    pub mental_status_qualifies: Option<bool>,
    pub eating_qualifies: Option<bool>,
    pub support_qualifies: Option<bool>,
    /// Complete fixed-panel verdict: `Some(false)` if any required measure fails (definite failure dominates),
    /// `None` if any required measure is missing and none failed, `Some(true)` iff all required pass.
    pub panel_qualifies: Option<bool>,
    pub panel_label: String,
    pub missing_measures: Vec<String>,
}

/// Pure observation adapter: validates units, bounds, oxygenation separation, and scores
/// a single clinical visit against the frozen `PanelSpec` without mutating any solver.
pub fn adapt(visit: &Visit, spec: &PanelSpec) -> Result<PanelReading, String> {
    spec.validate()?;
    if visit.person_id.trim().is_empty()
        || visit.episode_id.trim().is_empty()
        || visit.admission_id.trim().is_empty()
        || visit.visit_id.trim().is_empty()
    {
        return Err("visit requires non-empty person_id, episode_id, admission_id, visit_id".into());
    }
    let at_us = resolve_us(visit.at_us, visit.at_days, "visit.at")?;
    let known_at_us = if visit.known_at_us.is_some() || visit.known_at_days.is_some() {
        resolve_us(visit.known_at_us, visit.known_at_days, "visit.known_at")?
    } else {
        at_us
    };

    if let Some(hr) = visit.hr_bpm {
        if !hr.is_finite() || !(0.0..=320.0).contains(&hr) {
            return Err(format!("visit '{}' invalid hr_bpm {hr}", visit.visit_id));
        }
    }
    if let Some(sbp) = visit.sbp_mmhg {
        if !sbp.is_finite() || !(0.0..=350.0).contains(&sbp) {
            return Err(format!("visit '{}' invalid sbp_mmhg {sbp}", visit.visit_id));
        }
    }
    if let Some(rr) = visit.rr_bpm {
        if !rr.is_finite() || !(0.0..=120.0).contains(&rr) {
            return Err(format!("visit '{}' invalid rr_bpm {rr}", visit.visit_id));
        }
    }
    if let Some(spo2) = visit.spo2_pct {
        if !spo2.is_finite() || !(0.0..=100.0).contains(&spo2) {
            return Err(format!("visit '{}' invalid spo2_pct {spo2} (must be 0..=100)", visit.visit_id));
        }
    }
    if let Some(sao2) = visit.sao2_pct {
        if !sao2.is_finite() || !(0.0..=100.0).contains(&sao2) {
            return Err(format!("visit '{}' invalid sao2_pct {sao2} (must be 0..=100)", visit.visit_id));
        }
    }
    if let Some(pao2) = visit.pao2_mmhg {
        if !pao2.is_finite() || !(0.0..=800.0).contains(&pao2) {
            return Err(format!("visit '{}' invalid pao2_mmhg {pao2}", visit.visit_id));
        }
    }
    if let Some(fio2) = visit.fio2_fraction {
        if !fio2.is_finite() || !(0.15..=1.0).contains(&fio2) {
            return Err(format!(
                "visit '{}' invalid fio2_fraction {fio2} (expected fraction in 0.15..=1.0)",
                visit.visit_id
            ));
        }
        if visit.support_status == SupportStatus::RoomAir && (fio2 - 0.21).abs() > 0.015 {
            return Err(format!(
                "visit '{}' declares room_air with conflicting fio2_fraction {fio2}",
                visit.visit_id
            ));
        }
    }
    if let Some(temp) = visit.temp_c {
        if !temp.is_finite() || !(25.0..=45.0).contains(&temp) {
            return Err(format!("visit '{}' invalid temp_c {temp}", visit.visit_id));
        }
    }

    let pao2_fio2_ratio_mmhg = match (visit.pao2_mmhg, visit.fio2_fraction) {
        (Some(pao2), Some(fio2)) => Some(pao2 / fio2),
        _ => None,
    };

    let hr_q = visit.hr_bpm.map(|v| v <= spec.hr_max_bpm);
    let sbp_q = visit.sbp_mmhg.map(|v| v >= spec.sbp_min_mmhg);
    let rr_q = visit.rr_bpm.map(|v| v <= spec.rr_max_bpm);
    let spo2_q = visit.spo2_pct.map(|v| v >= spec.spo2_min_pct);
    let temp_q = visit.temp_c.map(|v| v <= spec.temp_max_c);

    // Support gate: room-air-only endpoint requires documented room_air (and FiO2 ~ 0.21 if present).
    let support_q = if spec.require_room_air {
        match visit.support_status {
            SupportStatus::RoomAir => Some(visit.fio2_fraction.map_or(true, |f| (f - 0.21).abs() <= 0.015)),
            SupportStatus::Oxygen | SupportStatus::AssistedVentilation => Some(false),
            SupportStatus::Unknown => None,
        }
    } else {
        Some(true)
    };

    let mut missing = Vec::new();
    let mut checks: Vec<(&str, Option<bool>)> = vec![
        ("hr_bpm", hr_q),
        ("sbp_mmhg", sbp_q),
        ("rr_bpm", rr_q),
        ("spo2_pct", spo2_q),
        ("temp_c", temp_q),
    ];
    if spec.require_room_air {
        checks.push(("support_status_room_air", support_q));
    }
    if spec.require_mental_status {
        checks.push(("mental_status", visit.mental_status_normal));
    }
    if spec.require_eating_ability {
        checks.push(("eating_ability", visit.eating_able));
    }

    let mut any_false = false;
    let mut any_none = false;
    for (name, val) in checks {
        match val {
            Some(false) => any_false = true,
            None => {
                any_none = true;
                missing.push(name.to_string());
            }
            Some(true) => {}
        }
    }
    // Definite failure dominates; otherwise any missing required value gives unknown (None).
    let panel_qualifies = if any_false {
        Some(false)
    } else if any_none {
        None
    } else {
        Some(true)
    };

    let panel_label = if visit.mental_status_normal.is_some() && visit.eating_able.is_some() {
        "full_halm_panel".to_string()
    } else {
        "vital_sign_subset".to_string()
    };

    Ok(PanelReading {
        person_id: visit.person_id.clone(),
        episode_id: visit.episode_id.clone(),
        admission_id: visit.admission_id.clone(),
        visit_id: visit.visit_id.clone(),
        at_us,
        known_at_us,
        support_status: visit.support_status,
        fio2_fraction: visit.fio2_fraction,
        circulatory_support: visit.circulatory_support.clone(),
        spo2_pct: visit.spo2_pct,
        sao2_pct: visit.sao2_pct,
        pao2_mmhg: visit.pao2_mmhg,
        pao2_fio2_ratio_mmhg,
        hr_qualifies: hr_q,
        sbp_qualifies: sbp_q,
        rr_qualifies: rr_q,
        spo2_qualifies: spo2_q,
        temp_qualifies: temp_q,
        mental_status_qualifies: visit.mental_status_normal,
        eating_qualifies: visit.eating_able,
        support_qualifies: support_q,
        panel_qualifies,
        panel_label,
        missing_measures: missing,
    })
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct FollowupContext {
    #[serde(default)]
    pub admission_at_us: Option<i64>,
    #[serde(default)]
    pub admission_at_days: Option<f64>,
    #[serde(default)]
    pub discharge_at_us: Option<i64>,
    #[serde(default)]
    pub discharge_at_days: Option<f64>,
    #[serde(default)]
    pub death_at_us: Option<i64>,
    #[serde(default)]
    pub death_at_days: Option<f64>,
    #[serde(default)]
    pub as_of_us: Option<i64>,
    #[serde(default)]
    pub as_of_days: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct MeasureQualification {
    pub measure: String,
    pub first_qualifying_us: Option<i64>,
    pub first_qualifying_days: Option<f64>,
    pub last_prior_abnormal_us: Option<i64>,
    pub last_prior_abnormal_days: Option<f64>,
    pub qualifying_at_entry: bool,
    pub unknown_gap_count: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct StabilityTransition {
    pub from_state: String,
    pub to_state: String,
    pub prev_us: i64,
    pub at_us: i64,
    pub at_days: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct StabilitySummary {
    pub panel_label: String,
    pub visit_count: usize,
    pub per_measure: Vec<MeasureQualification>,
    /// First simultaneous complete-panel qualification (NEVER max of separate measure times!).
    pub first_simultaneous_panel_us: Option<i64>,
    pub first_simultaneous_panel_days: Option<f64>,
    pub first_panel_interval_lower_us: Option<i64>,
    pub first_panel_interval_lower_days: Option<f64>,
    pub first_panel_status: String,
    /// First subsequent observed loss of stability (relapse).
    pub first_loss_after_stability_us: Option<i64>,
    pub first_loss_after_stability_days: Option<f64>,
    pub first_loss_interval_lower_us: Option<i64>,
    pub first_loss_interval_lower_days: Option<f64>,
    /// Optional sustained stability confirmation.
    pub sustained_stability_confirmed: Option<bool>,
    pub sustained_confirmed_at_us: Option<i64>,
    pub competing_death_before_stability: bool,
    pub discharge_without_stability_observation: bool,
    pub unknown_visit_count: usize,
    pub transitions: Vec<StabilityTransition>,
}

fn filter_visible_readings(
    readings: &[PanelReading],
    followup: &FollowupContext,
) -> Result<(Vec<PanelReading>, i64, Option<i64>, Option<i64>, Option<i64>), String> {
    let admit_us = if followup.admission_at_us.is_some() || followup.admission_at_days.is_some() {
        resolve_us(followup.admission_at_us, followup.admission_at_days, "admission_at")?
    } else {
        0
    };
    let raw_discharge_us =
        if followup.discharge_at_us.is_some() || followup.discharge_at_days.is_some() {
            Some(resolve_us(
                followup.discharge_at_us,
                followup.discharge_at_days,
                "discharge_at",
            )?)
        } else {
            None
        };
    let raw_death_us = if followup.death_at_us.is_some() || followup.death_at_days.is_some() {
        Some(resolve_us(followup.death_at_us, followup.death_at_days, "death_at")?)
    } else {
        None
    };
    let as_of_us = if followup.as_of_us.is_some() || followup.as_of_days.is_some() {
        Some(resolve_us(followup.as_of_us, followup.as_of_days, "as_of")?)
    } else {
        None
    };

    // Hide later death/discharge flags until observed at `as_of_us`.
    let effective_death_us = raw_death_us.filter(|&d| as_of_us.map_or(true, |a| d <= a));
    let effective_discharge_us = raw_discharge_us.filter(|&d| as_of_us.map_or(true, |a| d <= a));

    // Build ONE visible stream keyed by (person_id, episode_id, admission_id):
    // require knowledge by cutoff, reject pre-entry visits, exclude visits at/after observed death,
    // deduplicate exact repeats, and reject contradictions.
    let mut by_key: BTreeMap<(i64, String), PanelReading> = BTreeMap::new();
    let mut expected_triple: Option<(&str, &str, &str)> = None;
    for r in readings {
        if let Some(a) = as_of_us {
            if r.known_at_us > a || r.at_us > a {
                continue;
            }
        }
        if let Some(d) = effective_death_us {
            if r.at_us >= d {
                continue;
            }
        }
        if r.at_us < admit_us {
            return Err(format!(
                "visit '{}' at {} us precedes admission_at {} us",
                r.visit_id, r.at_us, admit_us
            ));
        }
        if let Some((ep, eep, ea)) = expected_triple {
            if r.person_id != ep || r.episode_id != eep || r.admission_id != ea {
                return Err(format!(
                    "mismatched person/episode/admission in recovery visits: ({}, {}, {}) vs ({}, {}, {})",
                    r.person_id, r.episode_id, r.admission_id, ep, eep, ea
                ));
            }
        } else {
            expected_triple = Some((
                r.person_id.as_str(),
                r.episode_id.as_str(),
                r.admission_id.as_str(),
            ));
        }
        let key = (r.at_us, r.visit_id.clone());
        if let Some(existing) = by_key.get(&key) {
            if existing != r {
                return Err(format!(
                    "contradictory duplicate visit '{}' at {} us rejected",
                    r.visit_id, r.at_us
                ));
            }
            continue;
        }
        by_key.insert(key, r.clone());
    }
    let ordered: Vec<PanelReading> = by_key.into_values().collect();
    Ok((
        ordered,
        admit_us,
        effective_discharge_us,
        effective_death_us,
        as_of_us,
    ))
}

/// Pure longitudinal stability summary over adapted `PanelReading`s (deduplicates exact duplicates,
/// rejects contradictory duplicate visits, filters strictly by `as_of`, and enforces death cutoff).
pub fn summarise(
    readings: &[PanelReading],
    followup: &FollowupContext,
    spec: &PanelSpec,
) -> Result<StabilitySummary, String> {
    spec.validate()?;
    let (ordered, admit_us, discharge_us, death_us, _as_of_us) =
        filter_visible_readings(readings, followup)?;
    summarise_ordered(&ordered, admit_us, discharge_us, death_us, spec)
}

fn summarise_ordered(
    ordered: &[PanelReading],
    admit_us: i64,
    discharge_us: Option<i64>,
    death_us: Option<i64>,
    spec: &PanelSpec,
) -> Result<StabilitySummary, String> {
    let us_to_days = |u: i64| -> f64 { ((u - admit_us) as f64) / (US_PER_DAY as f64) };

    let panel_label = if ordered.is_empty() {
        if spec.require_mental_status && spec.require_eating_ability {
            "full_halm_panel".to_string()
        } else {
            "vital_sign_subset".to_string()
        }
    } else if ordered.iter().all(|r| r.panel_label == "full_halm_panel") {
        "full_halm_panel".to_string()
    } else {
        "vital_sign_subset".to_string()
    };

    // 1. Per-measure first observed qualification with (last_prior_abnormal, first_qualifying]
    let extractors: [(&str, fn(&PanelReading) -> Option<bool>); 5] = [
        ("hr_bpm", |r| r.hr_qualifies),
        ("sbp_mmhg", |r| r.sbp_qualifies),
        ("rr_bpm", |r| r.rr_qualifies),
        ("spo2_pct", |r| r.spo2_qualifies),
        ("temp_c", |r| r.temp_qualifies),
    ];
    let mut per_measure = Vec::with_capacity(5);
    for (name, f) in extractors {
        let mut first_q: Option<i64> = None;
        let mut last_abn: Option<i64> = None;
        let mut unknown_gaps = 0usize;
        for r in ordered {
            match f(r) {
                Some(true) => {
                    first_q = Some(r.at_us);
                    break;
                }
                Some(false) => {
                    last_abn = Some(r.at_us);
                }
                None => {
                    unknown_gaps += 1;
                }
            }
        }
        let qualifying_at_entry = first_q.is_some() && last_abn.is_none() && unknown_gaps == 0;
        per_measure.push(MeasureQualification {
            measure: name.to_string(),
            first_qualifying_us: first_q,
            first_qualifying_days: first_q.map(us_to_days),
            last_prior_abnormal_us: last_abn,
            last_prior_abnormal_days: last_abn.map(us_to_days),
            qualifying_at_entry,
            unknown_gap_count: unknown_gaps,
        });
    }

    // 2. First simultaneous complete-panel qualification + 3. First subsequent observed loss & transitions
    let mut first_panel_us: Option<i64> = None;
    let mut first_panel_lower_us: Option<i64> = None;
    let mut first_loss_us: Option<i64> = None;
    let mut first_loss_lower_us: Option<i64> = None;
    let mut unknown_visit_count = 0usize;
    let mut transitions = Vec::new();
    let mut prev_state_str: Option<&'static str> = None;
    let mut prev_us: Option<i64> = None;
    let mut last_qualifying_us: Option<i64> = None;

    for r in ordered {
        let st_str = match r.panel_qualifies {
            Some(true) => "qualifying",
            Some(false) => "abnormal",
            None => {
                unknown_visit_count += 1;
                "unknown"
            }
        };
        if let (Some(ps), Some(pu)) = (prev_state_str, prev_us) {
            if ps != st_str {
                transitions.push(StabilityTransition {
                    from_state: ps.to_string(),
                    to_state: st_str.to_string(),
                    prev_us: pu,
                    at_us: r.at_us,
                    at_days: us_to_days(r.at_us),
                });
            }
        }

        if first_panel_us.is_none() {
            match r.panel_qualifies {
                Some(true) => {
                    first_panel_us = Some(r.at_us);
                    last_qualifying_us = Some(r.at_us);
                }
                Some(false) => {
                    first_panel_lower_us = Some(r.at_us);
                }
                None => {}
            }
        } else {
            match r.panel_qualifies {
                Some(true) => {
                    last_qualifying_us = Some(r.at_us);
                }
                Some(false) => {
                    if first_loss_us.is_none() {
                        first_loss_us = Some(r.at_us);
                        first_loss_lower_us = last_qualifying_us;
                    }
                }
                None => {}
            }
        }

        prev_state_str = Some(st_str);
        prev_us = Some(r.at_us);
    }

    // Optional sustained stability confirmation (unknown breaks consecutive run!)
    let (sustained_confirmed, sustained_at) = if let Some(dur_d) = spec.sustained_duration_days {
        let dur_us = (dur_d * (US_PER_DAY as f64)).round_ties_even() as i64;
        let max_gap_us = spec
            .sustained_max_gap_days
            .map(|g| (g * (US_PER_DAY as f64)).round_ties_even() as i64);
        let mut run_start: Option<i64> = None;
        let mut run_prev: Option<i64> = None;
        let mut confirmed: Option<i64> = None;
        for r in ordered {
            if r.panel_qualifies == Some(true) {
                if let (Some(rs), Some(rp)) = (run_start, run_prev) {
                    if max_gap_us.map_or(false, |mg| r.at_us - rp > mg) {
                        run_start = Some(r.at_us);
                        run_prev = Some(r.at_us);
                    } else {
                        run_prev = Some(r.at_us);
                        if r.at_us - rs >= dur_us {
                            confirmed = Some(r.at_us);
                            break;
                        }
                    }
                } else {
                    run_start = Some(r.at_us);
                    run_prev = Some(r.at_us);
                    if dur_us == 0 {
                        confirmed = Some(r.at_us);
                        break;
                    }
                }
            } else {
                // Both abnormal AND unknown break sustained confirmation!
                run_start = None;
                run_prev = None;
            }
        }
        (Some(confirmed.is_some()), confirmed)
    } else {
        (None, None)
    };

    let competing_death_before_stability =
        death_us.is_some() && first_panel_us.is_none();
    let discharge_without_stability_observation =
        discharge_us.is_some() && first_panel_us.is_none() && !competing_death_before_stability;

    let first_panel_status = if first_panel_us.is_some() {
        "observed_qualifying".to_string()
    } else if competing_death_before_stability {
        "competing_death_before_stability".to_string()
    } else if ordered.is_empty() {
        "no_followup_observations".to_string()
    } else if unknown_visit_count > 0 {
        "unobserved_incomplete_panel".to_string()
    } else {
        "unobserved_never_qualified".to_string()
    };

    Ok(StabilitySummary {
        panel_label,
        visit_count: ordered.len(),
        per_measure,
        first_simultaneous_panel_us: first_panel_us,
        first_simultaneous_panel_days: first_panel_us.map(us_to_days),
        first_panel_interval_lower_us: first_panel_lower_us,
        first_panel_interval_lower_days: first_panel_lower_us.map(us_to_days),
        first_panel_status,
        first_loss_after_stability_us: first_loss_us,
        first_loss_after_stability_days: first_loss_us.map(us_to_days),
        first_loss_interval_lower_us: first_loss_lower_us,
        first_loss_interval_lower_days: first_loss_lower_us.map(us_to_days),
        sustained_stability_confirmed: sustained_confirmed,
        sustained_confirmed_at_us: sustained_at,
        competing_death_before_stability,
        discharge_without_stability_observation,
        unknown_visit_count,
        transitions,
    })
}

// ---------------------------------------------------------------------------
// Reversible post-discharge functional recovery & structural floor dedup
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum EndpointDirection {
    HigherIsBetter,
    LowerIsBetter,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct FunctionalAnchor {
    pub endpoint: String,
    pub unit: String,
    pub direction: EndpointDirection,
    #[serde(default)]
    pub pre_illness_baseline: Option<f64>,
    #[serde(default)]
    pub baseline_date_iso: Option<String>,
    #[serde(default)]
    pub origin_us: Option<i64>,
    #[serde(default)]
    pub origin_days: Option<f64>,
    /// Initial nonnegative functional deficit `D0` at origin (required for exponential model).
    #[serde(default)]
    pub d0: Option<f64>,
    /// Asymptotic residual deficit `r` (`0 <= r <= D0`).
    #[serde(default)]
    pub residual_r: Option<f64>,
    /// Exponential recovery time constant `tau` in days (`tau > 0`).
    #[serde(default)]
    pub tau_days: Option<f64>,
    /// Optional raw observed value at origin (used when baseline is missing to emit absolute value only).
    #[serde(default)]
    pub observed_value_at_origin: Option<f64>,
    #[serde(default)]
    pub insult_ids: Vec<String>,
    /// Optional second/subsequent episode re-anchoring events.
    #[serde(default)]
    pub reanchors: Vec<FunctionalReanchor>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct FunctionalReanchor {
    pub insult_id: String,
    #[serde(default)]
    pub at_us: Option<i64>,
    #[serde(default)]
    pub at_days: Option<f64>,
    /// Measured total functional loss at re-anchor time (re-anchors to `max(measured_total_loss, D_prev)`).
    #[serde(default)]
    pub measured_total_loss: Option<f64>,
    /// Synthetic lower-bound overlap rule (takes `max(existing, lower_bound)` — never adds totals!).
    #[serde(default)]
    pub lower_bound_loss: Option<f64>,
    #[serde(default)]
    pub residual_r: Option<f64>,
    #[serde(default)]
    pub tau_days: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct FunctionalProjection {
    pub endpoint: String,
    pub unit: String,
    pub at_us: i64,
    pub elapsed_days: f64,
    pub deficit_model_applicable: bool,
    pub deficit: Option<f64>,
    pub projected_value: Option<f64>,
    pub absolute_value_only: Option<f64>,
    pub unresolved_overlap: bool,
    pub missing_reason: Option<String>,
    pub unique_insult_ids: Vec<String>,
}

/// Pure projection `D(t) = r + (D0 - r) * exp(-t / tau)` with exact re-anchoring and missing-baseline safety.
pub fn project(anchor: &FunctionalAnchor, target_us: i64) -> Result<FunctionalProjection, String> {
    project_as_of(anchor, target_us, None, None)
}

/// Causal projection bounding BOTH `unique_insult_ids` and applied re-anchors by
/// `min(as_of_us, target_us)`, rejecting conflicting repeat re-anchor definitions, and refusing
/// post-death recovery claims.
pub fn project_as_of(
    anchor: &FunctionalAnchor,
    target_us: i64,
    as_of_us: Option<i64>,
    effective_death_us: Option<i64>,
) -> Result<FunctionalProjection, String> {
    if anchor.endpoint.trim().is_empty() || anchor.unit.trim().is_empty() {
        return Err("functional_anchor requires non-empty endpoint and unit".into());
    }
    let origin_us = if anchor.origin_us.is_some() || anchor.origin_days.is_some() {
        resolve_us(anchor.origin_us, anchor.origin_days, "anchor.origin")?
    } else {
        0
    };
    if target_us < origin_us {
        return Err(format!(
            "projection target_us ({target_us}) precedes anchor origin_us ({origin_us})"
        ));
    }

    let effective_limit_us = match as_of_us {
        Some(a) => target_us.min(a),
        None => target_us,
    };

    // Validate all re-anchors, reject conflicting repeat `insult_id` definitions, and sort chronologically.
    let mut seen_ra_defs: BTreeMap<String, (i64, &FunctionalReanchor)> = BTreeMap::new();
    let mut sorted_ra: Vec<(i64, &FunctionalReanchor)> = Vec::with_capacity(anchor.reanchors.len());
    for ra in &anchor.reanchors {
        if ra.insult_id.trim().is_empty() {
            return Err("reanchor requires non-empty insult_id".into());
        }
        let u = resolve_us(ra.at_us, ra.at_days, "reanchor.at")?;
        if u < origin_us {
            return Err("reanchor time precedes anchor origin".into());
        }
        if let Some((prev_u, prev_ra)) = seen_ra_defs.get(&ra.insult_id) {
            if *prev_u != u
                || prev_ra.measured_total_loss != ra.measured_total_loss
                || prev_ra.lower_bound_loss != ra.lower_bound_loss
                || prev_ra.residual_r != ra.residual_r
                || prev_ra.tau_days != ra.tau_days
            {
                return Err(format!(
                    "conflicting duplicate reanchor for insult_id '{}' rejected",
                    ra.insult_id
                ));
            }
            continue;
        }
        seen_ra_defs.insert(ra.insult_id.clone(), (u, ra));
        sorted_ra.push((u, ra));
    }
    sorted_ra.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.insult_id.cmp(&b.1.insult_id)));

    // Only insults known/occurring on or before `min(as_of_us, target_us)` enter `unique_insult_ids`.
    let mut unique_insults: BTreeSet<String> = anchor.insult_ids.iter().cloned().collect();
    for &(u, ra) in &sorted_ra {
        if u <= effective_limit_us {
            unique_insults.insert(ra.insult_id.clone());
        }
    }

    let elapsed_days = ((target_us - origin_us) as f64) / (US_PER_DAY as f64);

    // Competing death observed on or before target -> never claim post-death recovery!
    if effective_death_us.is_some_and(|d| d <= target_us) {
        return Ok(FunctionalProjection {
            endpoint: anchor.endpoint.clone(),
            unit: anchor.unit.clone(),
            at_us: target_us,
            elapsed_days,
            deficit_model_applicable: false,
            deficit: None,
            projected_value: None,
            absolute_value_only: None,
            unresolved_overlap: false,
            missing_reason: Some("competing_death_before_target".into()),
            unique_insult_ids: unique_insults.into_iter().collect(),
        });
    }

    // Missing pre-illness baseline -> absolute outcomes only (never invent a deficit!)
    let Some(baseline) = anchor.pre_illness_baseline else {
        return Ok(FunctionalProjection {
            endpoint: anchor.endpoint.clone(),
            unit: anchor.unit.clone(),
            at_us: target_us,
            elapsed_days,
            deficit_model_applicable: false,
            deficit: None,
            projected_value: None,
            absolute_value_only: anchor.observed_value_at_origin,
            unresolved_overlap: false,
            missing_reason: Some("missing_pre_illness_baseline_absolute_outcomes_only".into()),
            unique_insult_ids: unique_insults.into_iter().collect(),
        });
    };
    if !baseline.is_finite() {
        return Err("pre_illness_baseline must be finite".into());
    }

    let (Some(mut d0), Some(mut r), Some(mut tau)) = (anchor.d0, anchor.residual_r, anchor.tau_days) else {
        return Ok(FunctionalProjection {
            endpoint: anchor.endpoint.clone(),
            unit: anchor.unit.clone(),
            at_us: target_us,
            elapsed_days,
            deficit_model_applicable: false,
            deficit: None,
            projected_value: None,
            absolute_value_only: anchor.observed_value_at_origin,
            unresolved_overlap: false,
            missing_reason: Some("unidentified_deficit_parameters".into()),
            unique_insult_ids: unique_insults.into_iter().collect(),
        });
    };
    if !d0.is_finite() || !r.is_finite() || !tau.is_finite() || r < 0.0 || d0 < r || tau <= 0.0 {
        return Err(format!(
            "invalid deficit parameters: require 0 <= r ({r}) <= D0 ({d0}) and tau ({tau}) > 0"
        ));
    }

    let mut cur_origin_us = origin_us;
    let mut unresolved_overlap = false;
    let mut seen_ra_insults: BTreeSet<String> = anchor.insult_ids.iter().cloned().collect();

    for (u, ra) in sorted_ra {
        if u > effective_limit_us {
            continue;
        }
        let dt_d = ((u - cur_origin_us) as f64) / (US_PER_DAY as f64);
        let d_prev = r + (d0 - r) * (-dt_d / tau).exp();
        if !seen_ra_insults.insert(ra.insult_id.clone()) {
            // Exact same insult_id replayed -> do NOT stack again!
            continue;
        }
        let next_r = ra.residual_r.unwrap_or(r);
        let next_tau = ra.tau_days.unwrap_or(tau);
        if !next_r.is_finite() || !next_tau.is_finite() || next_r < 0.0 || next_tau <= 0.0 {
            return Err("invalid reanchor residual_r or tau_days".into());
        }
        if let Some(total) = ra.measured_total_loss {
            if !total.is_finite() || total < 0.0 {
                return Err("reanchor measured_total_loss must be finite and >= 0".into());
            }
            d0 = total.max(d_prev).max(next_r);
            r = next_r;
            tau = next_tau;
            cur_origin_us = u;
        } else if let Some(lb) = ra.lower_bound_loss {
            if !lb.is_finite() || lb < 0.0 {
                return Err("reanchor lower_bound_loss must be finite and >= 0".into());
            }
            d0 = lb.max(d_prev).max(next_r);
            r = next_r;
            tau = next_tau;
            cur_origin_us = u;
        } else {
            // Without a measured total or validated combination rule, retain existing deficit & flag unresolved overlap!
            unresolved_overlap = true;
        }
    }

    let dt_final = ((target_us - cur_origin_us) as f64) / (US_PER_DAY as f64);
    let deficit = r + (d0 - r) * (-dt_final / tau).exp();
    let projected_value = match anchor.direction {
        EndpointDirection::HigherIsBetter => baseline - deficit,
        EndpointDirection::LowerIsBetter => baseline + deficit,
    };

    Ok(FunctionalProjection {
        endpoint: anchor.endpoint.clone(),
        unit: anchor.unit.clone(),
        at_us: target_us,
        elapsed_days,
        deficit_model_applicable: true,
        deficit: Some(deficit),
        projected_value: Some(projected_value),
        absolute_value_only: None,
        unresolved_overlap,
        missing_reason: None,
        unique_insult_ids: unique_insults.into_iter().collect(),
    })
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct StructuralFloorEvent {
    pub insult_id: String,
    pub organ: String,
    pub floor_fraction: f64,
}

/// Deduplicate irreversible structural floors strictly by `insult_id` (unique floor `0.12` after `0.08`
/// yields `0.12` even when replayed repeatedly; never adds floors across visits).
pub fn aggregate_structural_floors(events: &[StructuralFloorEvent]) -> Result<BTreeMap<String, f64>, String> {
    let mut by_organ_insult: BTreeMap<(String, String), f64> = BTreeMap::new();
    for ev in events {
        if ev.insult_id.trim().is_empty() || ev.organ.trim().is_empty() {
            return Err("structural floor event requires non-empty insult_id and organ".into());
        }
        if !ev.floor_fraction.is_finite() || !(0.0..=1.0).contains(&ev.floor_fraction) {
            return Err(format!("invalid floor_fraction {}", ev.floor_fraction));
        }
        let key = (ev.organ.clone(), ev.insult_id.clone());
        let entry = by_organ_insult.entry(key).or_insert(0.0);
        if ev.floor_fraction > *entry {
            *entry = ev.floor_fraction;
        }
    }
    let mut organ_max: BTreeMap<String, f64> = BTreeMap::new();
    for ((organ, _insult), val) in by_organ_insult {
        let entry = organ_max.entry(organ).or_insert(0.0);
        if val > *entry {
            *entry = val;
        }
    }
    Ok(organ_max)
}

/// Herridge ARDS 5-year functional vs pulmonary outcome adapter (PMID 21470008).
/// Strictly separates walking distance (`6mwd_m`) from spirometry/DLCO; never derives walk from animation.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct HerridgeArdsObservation {
    pub months_post_icu: f64,
    #[serde(default)]
    pub six_min_walk_m: Option<f64>,
    #[serde(default)]
    pub six_min_walk_pct_predicted: Option<f64>,
    #[serde(default)]
    pub fev1_pct_predicted: Option<f64>,
    #[serde(default)]
    pub dlco_pct_predicted: Option<f64>,
    #[serde(default)]
    pub source_method: Option<String>,
}

/// Iwashyna severe-sepsis survivor cognitive & ADL/IADL outcome adapter (PMID 20978258).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct IwashynaSepsisObservation {
    pub baseline_adl_iadl_limitations: Option<u8>,
    pub followup_adl_iadl_limitations: Option<u8>,
    pub baseline_cognitive_impaired: Option<bool>,
    pub followup_cognitive_impaired: Option<bool>,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RecoveryEvaluateRequest {
    #[serde(default)]
    pub panel_spec: PanelSpec,
    #[serde(default)]
    pub visits: Vec<Visit>,
    #[serde(default)]
    pub followup: FollowupContext,
    #[serde(default)]
    pub functional_anchor: Option<FunctionalAnchor>,
    #[serde(default)]
    pub project_at_days: Vec<f64>,
    #[serde(default)]
    pub structural_floors: Vec<StructuralFloorEvent>,
    #[serde(default)]
    pub herridge_ards: Option<HerridgeArdsObservation>,
    #[serde(default)]
    pub iwashyna_sepsis: Option<IwashynaSepsisObservation>,
}

/// Top-level pure-JSON entrypoint for WASM (`recovery_evaluate_json`).
pub fn recovery_evaluate_json(raw: &str) -> Result<Value, String> {
    let req: RecoveryEvaluateRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid recovery_evaluate JSON: {e}"))?;
    req.panel_spec.validate()?;

    let mut adapted = Vec::with_capacity(req.visits.len());
    for v in &req.visits {
        adapted.push(adapt(v, &req.panel_spec)?);
    }
    let (visible_readings, admit_us, effective_discharge_us, effective_death_us, as_of_us) =
        filter_visible_readings(&adapted, &req.followup)?;
    let stability = summarise_ordered(
        &visible_readings,
        admit_us,
        effective_discharge_us,
        effective_death_us,
        &req.panel_spec,
    )?;

    let mut projections = Vec::new();
    if let Some(ref anchor) = req.functional_anchor {
        let origin_us = if anchor.origin_us.is_some() || anchor.origin_days.is_some() {
            resolve_us(anchor.origin_us, anchor.origin_days, "anchor.origin")?
        } else {
            0
        };
        for &d in &req.project_at_days {
            if !d.is_finite() || d < 0.0 {
                return Err(format!("project_at_days entry ({d}) must be finite and >= 0"));
            }
            let target_us = origin_us + ((d * (US_PER_DAY as f64)).round_ties_even() as i64);
            projections.push(project_as_of(
                anchor,
                target_us,
                as_of_us,
                effective_death_us,
            )?);
        }
    }

    let floors = aggregate_structural_floors(&req.structural_floors)?;

    let herridge_out = if let Some(ref h) = req.herridge_ards {
        if !h.months_post_icu.is_finite() || h.months_post_icu < 0.0 {
            return Err("herridge_ards.months_post_icu must be finite and >= 0".into());
        }
        if h.source_method.as_deref() == Some("treadmill_animation") {
            return Err("treadmill animation cannot supply measured 6-minute walk distance".into());
        }
        json!({
            "cohort_reference": "Herridge 2011 NEJM PMID 21470008 (n=109 ARDS survivors; 5-yr median 6MWD 436 m / 76% predicted)",
            "months_post_icu": h.months_post_icu,
            "walk_endpoint": { "six_min_walk_m": h.six_min_walk_m, "pct_predicted": h.six_min_walk_pct_predicted },
            "pulmonary_endpoint": { "fev1_pct_predicted": h.fev1_pct_predicted, "dlco_pct_predicted": h.dlco_pct_predicted },
            "separate_endpoints_enforced": true,
        })
    } else {
        Value::Null
    };

    let iwashyna_out = if let Some(ref iw) = req.iwashyna_sepsis {
        let new_adl = match (iw.baseline_adl_iadl_limitations, iw.followup_adl_iadl_limitations) {
            (Some(b), Some(f)) => Some((f as i32) - (b as i32)),
            _ => None,
        };
        let incident_cog = match (iw.baseline_cognitive_impaired, iw.followup_cognitive_impaired) {
            (Some(false), Some(true)) => Some(true),
            (Some(false), Some(false)) => Some(false),
            _ => None,
        };
        json!({
            "cohort_reference": "Iwashyna 2010 JAMA PMID 20978258 (n=516 severe sepsis survivors; +10.6 pp moderate-to-severe cognitive impairment, +1.57 new ADL/IADL limitations in the subgroup without prior limitations)",
            "delta_adl_iadl_limitations": new_adl,
            "incident_cognitive_impairment": incident_cog,
            "baseline_missing": iw.baseline_adl_iadl_limitations.is_none() || iw.baseline_cognitive_impaired.is_none(),
        })
    } else {
        Value::Null
    };

    Ok(json!({
        "schema": "kc_recovery_v1",
        "panel_readings": visible_readings,
        "stability": stability,
        "functional_projections": projections,
        "structural_floors": floors,
        "herridge_ards": herridge_out,
        "iwashyna_sepsis": iwashyna_out,
        "provenance_pmids": RECOVERY_PMIDS,
    }))
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct PostDischargeRecovery {
    /// Days to clinical stability during admission (Halm 1998 PMID 9600479 applies to hospitalized CAP;
    /// non-CAP diagnoses use illustrative mechanistic stability priors).
    pub halm_stability_days: f64,
    /// Illustrative post-discharge functional recovery horizon (days; informed by Herridge ARDS
    /// PMID 21470008 and Iwashyna sepsis PMID 20978258).
    pub post_discharge_recovery_days: f64,
}

/// Deterministic post-discharge functional recovery horizon for severe inpatient diagnoses.
/// Only becomes active AFTER live discharge (never while still inpatient or after in-hospital death!).
pub fn compute_post_discharge_recovery(
    diagnosis: &str,
    severity_01: f64,
    los_days: u32,
    age_years: f64,
    hai_occurred: bool,
) -> PostDischargeRecovery {
    let sev = severity_01.clamp(0.0, 1.0);
    let age_mult = 1.0 + ((age_years - 55.0).max(0.0) / 50.0);
    let hai_mult = if hai_occurred { 1.30 } else { 1.0 };
    let halm_days = ((2.0 + 3.5 * sev) * age_mult).clamp(1.0, (los_days.max(1)) as f64);
    let base_rec = match diagnosis {
        "ards" => 150.0,
        "ischemic_stroke" => 120.0,
        "sepsis_severe" => 90.0,
        "myocardial_infarction" => 75.0,
        _ => 35.0,
    };
    let rec_days = ((base_rec * (0.65 + 0.55 * sev) * age_mult * hai_mult) * 10.0).round() / 10.0;
    PostDischargeRecovery {
        halm_stability_days: (halm_days * 10.0).round() / 10.0,
        post_discharge_recovery_days: rec_days.clamp(7.0, 365.0),
    }
}

/// Separate post-discharge functional deficit trajectory (`[0, 1]`) driven strictly after live discharge
/// over `post_discharge_recovery_days` (strictly `0.0` before discharge and exact `0.0` after recovery).
pub fn post_discharge_functional_deficit_at(
    days_since_discharge: f64,
    severity_01: f64,
    post_discharge_recovery_days: f64,
) -> f64 {
    if days_since_discharge < 0.0
        || post_discharge_recovery_days <= 0.0
        || days_since_discharge >= post_discharge_recovery_days
    {
        return 0.0;
    }
    let u = (days_since_discharge / post_discharge_recovery_days).clamp(0.0, 1.0);
    let peak = (0.35 * severity_01.clamp(0.2, 1.0)).clamp(0.05, 0.40);
    let env = (1.0 - u) * (1.0 - u) * (1.0 + 2.0 * u);
    ((peak * env).clamp(0.0, 1.0) * 1e12).round() / 1e12
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_visit(id: &str, day: f64, hr: Option<f64>, sbp: Option<f64>, rr: Option<f64>, spo2: Option<f64>, temp: Option<f64>) -> Visit {
        Visit {
            person_id: "p1".into(),
            episode_id: "cap1".into(),
            admission_id: "adm1".into(),
            visit_id: id.into(),
            at_us: None,
            at_days: Some(day),
            known_at_us: None,
            known_at_days: None,
            support_status: SupportStatus::RoomAir,
            fio2_fraction: Some(0.21),
            circulatory_support: None,
            hr_bpm: hr,
            sbp_mmhg: sbp,
            rr_bpm: rr,
            spo2_pct: spo2,
            temp_c: temp,
            temp_site: Some("oral".into()),
            pao2_mmhg: None,
            sao2_pct: None,
            mental_status_normal: None,
            eating_able: None,
            method: Some("bedside_vitals".into()),
            source_ref: Some("chart".into()),
        }
    }

    #[test]
    fn halm_four_visit_fixture_and_missing_spo2_and_pf() {
        let spec = PanelSpec::default();
        let visits = vec![
            mk_visit("A", 0.0, Some(100.0), Some(90.0), Some(24.0), Some(90.0), Some(38.0)),
            mk_visit("B", 1.0, Some(101.0), Some(90.0), Some(24.0), Some(90.0), Some(37.2)),
            mk_visit("C", 2.0, Some(100.0), Some(90.0), Some(24.0), Some(90.0), Some(37.2)),
            mk_visit("D", 3.0, Some(100.0), Some(90.0), Some(25.0), Some(90.0), Some(37.2)),
        ];
        let adapted: Vec<PanelReading> = visits.iter().map(|v| adapt(v, &spec).unwrap()).collect();
        let sum = summarise(&adapted, &FollowupContext::default(), &spec).unwrap();
        let first_days: Vec<Option<f64>> = sum.per_measure.iter().map(|m| m.first_qualifying_days).collect();
        assert_eq!(first_days, vec![Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(1.0)]);
        assert_eq!(sum.first_simultaneous_panel_days, Some(2.0));
        assert_eq!(sum.first_panel_interval_lower_days, Some(1.0));
        assert_eq!(sum.first_loss_after_stability_days, Some(3.0));
        assert_eq!(sum.first_loss_interval_lower_days, Some(2.0));
        assert_eq!(sum.panel_label, "vital_sign_subset");

        // Omit SpO2 at C -> complete first crossing stays unobserved!
        let mut v_miss = visits.clone();
        v_miss[2].spo2_pct = None;
        let a_miss: Vec<PanelReading> = v_miss.iter().map(|v| adapt(v, &spec).unwrap()).collect();
        assert_eq!(a_miss[2].panel_qualifies, None);
        let s_miss = summarise(&a_miss, &FollowupContext::default(), &spec).unwrap();
        assert_eq!(s_miss.first_simultaneous_panel_days, None);

        // PaO2 / FiO2 = 80 / 0.40 = 200 mmHg
        let mut vo2 = mk_visit("O2", 1.0, Some(90.0), Some(110.0), Some(20.0), Some(95.0), Some(36.8));
        vo2.support_status = SupportStatus::Oxygen;
        vo2.fio2_fraction = Some(0.40);
        vo2.pao2_mmhg = Some(80.0);
        let r_o2 = adapt(&vo2, &PanelSpec { require_room_air: true, ..Default::default() }).unwrap();
        assert!((r_o2.pao2_fio2_ratio_mmhg.unwrap() - 200.0).abs() < 1e-9);
        assert_eq!(r_o2.panel_qualifies, Some(false), "room-air gate must fail on FiO2 0.40");
    }

    #[test]
    fn functional_deficit_reanchor_and_structural_floor_oracles() {
        let anchor = FunctionalAnchor {
            endpoint: "6mwd".into(),
            unit: "m".into(),
            direction: EndpointDirection::HigherIsBetter,
            pre_illness_baseline: Some(500.0),
            baseline_date_iso: Some("2025-01-01".into()),
            origin_us: Some(0),
            origin_days: None,
            d0: Some(120.0),
            residual_r: Some(20.0),
            tau_days: Some(30.0),
            observed_value_at_origin: Some(380.0),
            insult_ids: vec!["ards_1".into()],
            reanchors: vec![],
        };
        let p30 = project(&anchor, 30 * US_PER_DAY).unwrap();
        let p60 = project(&anchor, 60 * US_PER_DAY).unwrap();
        assert!((p30.deficit.unwrap() - 56.787944117).abs() < 1e-7);
        assert!((p60.deficit.unwrap() - 33.533528324).abs() < 1e-7);

        let mut re = anchor.clone();
        re.reanchors.push(FunctionalReanchor {
            insult_id: "cap_2".into(),
            at_us: None,
            at_days: Some(30.0),
            measured_total_loss: Some(90.0),
            lower_bound_loss: None,
            residual_r: Some(20.0),
            tau_days: Some(30.0),
        });
        let p60_re = project(&re, 60 * US_PER_DAY).unwrap();
        assert!((p60_re.deficit.unwrap() - 45.751560882).abs() < 1e-7);

        // Structural floor deduplication: 0.12 after 0.08 yields 0.12 even after replay!
        let floors = aggregate_structural_floors(&[
            StructuralFloorEvent { insult_id: "mi_1".into(), organ: "heart".into(), floor_fraction: 0.08 },
            StructuralFloorEvent { insult_id: "mi_2".into(), organ: "heart".into(), floor_fraction: 0.12 },
            StructuralFloorEvent { insult_id: "mi_2".into(), organ: "heart".into(), floor_fraction: 0.12 },
        ])
        .unwrap();
        assert!((floors["heart"] - 0.12).abs() < 1e-12);
    }
}
