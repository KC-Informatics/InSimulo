//! Common Longitudinal Patient Foundation, Deterministic Event Replay,
//! Three-Source Seeded RNG Separation, v3 Checkpoints & Competing-Risk Follow-Up Accounting.
//!
//! Pure Rust (no GPU, zero new crates), native + WASM.
//! Implements the Section 0 (Steps 1-4) & Section A data contract:
//! - `Person`, `DatedEvent`, `ModelState` (`kc_longitudinal_v3`), `Observation`, `EvidenceRecord`
//! - Strict `#[serde(deny_unknown_fields)]` fail-closed validation (never partially applies invalid input)
//! - Absolute integer microsecond clock (`at_us: i64`) bounded over the human lifespan (`0..=130 yr`)
//! - Strict single active primary residence interval enforcement (rejects overlapping primary residences;
//!   travel/temporary context tracked separately; zero future move leakage)
//! - Three independent deterministic `SplitMix64` RNG sources:
//!   1. `calendar_context_rng(location_id, date_bucket, env_seed, draw_idx)`
//!   2. `person_persistent_rng(person_id, baseline_seed, trait_tag, draw_idx)`
//!   3. `dated_event_rng(person_id, module_tag, event_key, draw_idx, event_seed)`
//! - Deterministic replay sorted by `(at_us, precedence, event_id)`, duplicate `event_id` conflict
//!   rejection, exact SHA-256 consumed-event prefix digest, read-only `ObservationSample` invariance,
//!   split-interval (`180.4 + 184.6 d`) continuity, legacy v1/v2 `LifeCheckpoint` migration without
//!   fabricating missing history, alternative timeline forking (matched virtual twins), and
//!   Aalen-Johansen competing-risk cumulative incidence + follow-up accounting.
//!
//! This standalone ledger is accessed through longitudinal_replay_json, not
//! living_body_step. Legacy migration imports an age/record anchor only. It
//! does not continue the native organ solvers or infer an earlier history.

use crate::environment_exposure::{
    dated_city_pm25_at, integrate_city_pm25_and_excess_over_5, lookup_uk_city,
    pick_move_destination, pick_uk_city_for_person, ENVIRONMENT_EXPOSURE_PMIDS,
    UK_DEFRA_AURN_CATALOGUE_VERSION,
};
use crate::hospital_events::{
    simulate_inpatient_journey, update_inpatient_journey_observed, InpatientJourneySummary,
    HOSPITAL_EVENTS_PMIDS,
};
use crate::immune_history::{longitudinal_vaccine_protection, IMMUNE_PROTECTION_PMIDS};
use crate::life_checkpoint::LifeCheckpoint;
use crate::lifetime_events::{
    acute_reversible_burden_at, adult_varicella_annual_rate, cap_annual_rate,
    childhood_varicella_prior_prob, classify_clinical_episode, cold_annual_rate,
    default_severity_for_episode_code, episode_pathogen, influenza_annual_rate, mi_annual_rate,
    stroke_annual_rate, winter_seasonality_mult, EpisodePathogen, OrganChronicBurdens,
    SPONTANEOUS_ILLNESS_CATALOGUE_VERSION, SPONTANEOUS_ILLNESS_PMIDS,
};
use crate::recovery::post_discharge_functional_deficit_at;
use crate::sha256::sha256_hex;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

pub const LONGITUDINAL_SCHEMA_V3: &str = "kc_longitudinal_v3";
pub const LONGITUDINAL_CODE_DATA_VERSION_V3_1: &str = "kc-body-longitudinal-v3.1";
pub const LONGITUDINAL_CODE_DATA_VERSION: &str = "kc-body-longitudinal-v3.2";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EngineMode {
    V3_1,
    V3_2,
}

impl EngineMode {
    fn version_str(self) -> &'static str {
        match self {
            EngineMode::V3_1 => LONGITUDINAL_CODE_DATA_VERSION_V3_1,
            EngineMode::V3_2 => LONGITUDINAL_CODE_DATA_VERSION,
        }
    }

    fn from_code_data_version(v: &str) -> Result<Self, String> {
        match v {
            LONGITUDINAL_CODE_DATA_VERSION_V3_1 => Ok(EngineMode::V3_1),
            LONGITUDINAL_CODE_DATA_VERSION => Ok(EngineMode::V3_2),
            other => Err(format!(
                "longitudinal checkpoint code_data_version '{other}' != '{LONGITUDINAL_CODE_DATA_VERSION}' or '{LONGITUDINAL_CODE_DATA_VERSION_V3_1}'"
            )),
        }
    }
}

// JSON numbers cannot carry all 64 bits through a JS parse/stringify cycle.
mod wire_u64 {
    use serde::{Deserialize, Deserializer, Serializer};

    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Wire {
        Number(u64),
        Text(String),
    }

    fn parse<E: serde::de::Error>(v: Wire) -> Result<u64, E> {
        match v {
            Wire::Number(n) => Ok(n),
            Wire::Text(s) if !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) => {
                s.parse().map_err(E::custom)
            }
            _ => Err(E::custom("expected u64 or decimal digits")),
        }
    }
    pub fn serialize<S: Serializer>(n: &u64, s: S) -> Result<S::Ok, S::Error> {
        s.collect_str(n)
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<u64, D::Error> {
        parse(Wire::deserialize(d)?)
    }
    pub mod opt {
        use super::*;
        pub fn serialize<S: Serializer>(n: &Option<u64>, s: S) -> Result<S::Ok, S::Error> {
            match n {
                None => s.serialize_none(),
                Some(x) => s.collect_str(x),
            }
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Option<u64>, D::Error> {
            Option::<Wire>::deserialize(d)?.map(parse).transpose()
        }
    }
}

// Proleptic Gregorian day index. No local time, DST or wall clock dependency.
fn calendar_day(iso: &str) -> Result<i64, String> {
    let invalid = "expected a valid YYYY-MM-DD calendar date";
    if iso.len() != 10
        || !iso.bytes().enumerate().all(|(i, c)| {
            if i == 4 || i == 7 {
                c == b'-'
            } else {
                c.is_ascii_digit()
            }
        })
    {
        return Err(invalid.into());
    }
    let y = iso[..4].parse::<i64>().map_err(|_| invalid)?;
    let m = iso[5..7].parse::<usize>().map_err(|_| invalid)?;
    let d = iso[8..].parse::<i64>().map_err(|_| invalid)?;
    let leap = y % 4 == 0 && (y % 100 != 0 || y % 400 == 0);
    let months = [
        31,
        if leap { 29 } else { 28 },
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ];
    if y == 0 || !(1..=12).contains(&m) || !(1..=months[m - 1]).contains(&d) {
        return Err(invalid.into());
    }
    let prev = y - 1;
    Ok(
        prev * 365 + prev / 4 - prev / 100 + prev / 400 + months[..m - 1].iter().sum::<i64>() + d
            - 1,
    )
}

/// 0-based day-of-year (0.0 for Jan 1, 181.0 for Jul 1 in a non-leap year) for seasonal anchoring.
fn calendar_day_of_year(iso: Option<&str>) -> f64 {
    let Some(s) = iso else {
        return 0.0;
    };
    if s.len() != 10 {
        return 0.0;
    }
    let Ok(y) = s[..4].parse::<i64>() else { return 0.0 };
    let Ok(m) = s[5..7].parse::<usize>() else { return 0.0 };
    let Ok(d) = s[8..].parse::<i64>() else { return 0.0 };
    let leap = y % 4 == 0 && (y % 100 != 0 || y % 400 == 0);
    let months = [
        31,
        if leap { 29 } else { 28 },
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ];
    if !(1..=12).contains(&m) || !(1..=months[m - 1]).contains(&d) {
        return 0.0;
    }
    (months[..m - 1].iter().sum::<i64>() + d - 1) as f64
}

pub const US_PER_SECOND: i64 = 1_000_000;
pub const US_PER_MINUTE: i64 = 60_000_000;
pub const US_PER_HOUR: i64 = 3_600_000_000;
pub const US_PER_DAY: i64 = 86_400_000_000;
/// 130 Julian years in integer microseconds (`4_102_488_000_000_000`, well inside i64 & JS 2^53-1).
pub const MAX_LIFESPAN_US: i64 = 4_102_488_000_000_000;

/// Exact conversion from fractional days to integer microseconds with finite & bounds checking.
pub fn days_to_us(days: f64) -> Result<i64, String> {
    if !days.is_finite() || days < 0.0 {
        return Err(format!("time in days must be finite and >= 0 (got {days})"));
    }
    let us_f = (days * (US_PER_DAY as f64)).round_ties_even();
    if !us_f.is_finite() || us_f < 0.0 || us_f > (MAX_LIFESPAN_US as f64) {
        return Err(format!(
            "time in days ({days}) exceeds supported human lifespan microsecond range"
        ));
    }
    Ok(us_f as i64)
}

/// Exact conversion from fractional seconds to integer microseconds with finite & bounds checking.
pub fn seconds_to_us(seconds: f64) -> Result<i64, String> {
    if !seconds.is_finite() || seconds < 0.0 {
        return Err(format!(
            "time in seconds must be finite and >= 0 (got {seconds})"
        ));
    }
    let us_f = (seconds * (US_PER_SECOND as f64)).round_ties_even();
    if !us_f.is_finite() || us_f < 0.0 || us_f > (MAX_LIFESPAN_US as f64) {
        return Err(format!(
            "time in seconds ({seconds}) exceeds supported human lifespan microsecond range"
        ));
    }
    Ok(us_f as i64)
}

/// Exact conversion from fractional minutes to integer microseconds with finite & bounds checking.
pub fn minutes_to_us(minutes: f64) -> Result<i64, String> {
    if !minutes.is_finite() || minutes < 0.0 {
        return Err(format!(
            "time in minutes must be finite and >= 0 (got {minutes})"
        ));
    }
    let us_f = (minutes * (US_PER_MINUTE as f64)).round_ties_even();
    if !us_f.is_finite() || us_f < 0.0 || us_f > (MAX_LIFESPAN_US as f64) {
        return Err(format!(
            "time in minutes ({minutes}) exceeds supported human lifespan microsecond range"
        ));
    }
    Ok(us_f as i64)
}

/// Resolve optional `(at_us, at_seconds, at_minutes, at_days)` into one validated `i64` microsecond
/// timestamp, rejecting missing timestamps, out-of-range values, and conflicting representations.
pub fn resolve_time_us(
    at_us: Option<i64>,
    at_seconds: Option<f64>,
    at_minutes: Option<f64>,
    at_days: Option<f64>,
) -> Result<i64, String> {
    let mut resolved: Option<i64> = None;
    if let Some(u) = at_us {
        if !(0..=MAX_LIFESPAN_US).contains(&u) {
            return Err(format!(
                "at_us ({u}) out of valid 0..={MAX_LIFESPAN_US} range"
            ));
        }
        resolved = Some(u);
    }
    if let Some(s) = at_seconds {
        let u = seconds_to_us(s)?;
        if let Some(prev) = resolved {
            if prev != u {
                return Err(format!(
                    "conflicting time representations: at_us={prev} vs at_seconds={s} ({u} us)"
                ));
            }
        } else {
            resolved = Some(u);
        }
    }
    if let Some(m) = at_minutes {
        let u = minutes_to_us(m)?;
        if let Some(prev) = resolved {
            if prev != u {
                return Err(format!(
                    "conflicting time representations: {prev} us vs at_minutes={m} ({u} us)"
                ));
            }
        } else {
            resolved = Some(u);
        }
    }
    if let Some(d) = at_days {
        let u = days_to_us(d)?;
        if let Some(prev) = resolved {
            if prev != u {
                return Err(format!(
                    "conflicting time representations: {prev} us vs at_days={d} ({u} us)"
                ));
            }
        } else {
            resolved = Some(u);
        }
    }
    resolved
        .ok_or_else(|| "missing timestamp: supply at_us, at_seconds, at_minutes, or at_days".into())
}

// ---------------------------------------------------------------------------
// Three strictly independent deterministic SplitMix64 RNG sources (Section A.2)
// ---------------------------------------------------------------------------

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn fnv1a_64(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// Exact 12-decimal-digit uniform draw in `(0, 1)` that round-trips bit-identically across
/// JavaScript V8 `JSON.stringify`/`JSON.parse` and Rust `serde_json` without 1-ULP drift.
#[inline]
fn bits_to_u01(bits: u64) -> f64 {
    (((bits % 999_999_999_999_u64) + 1) as f64) / 1_000_000_000_000.0
}

/// Source 1: Shared calendar / environmental context RNG keyed strictly by
/// `(location_id, date_bucket, env_seed, draw_idx)`.
/// Identical across all people in the same place and date; rerolling `env_seed` never perturbs
/// personal traits or dated-event keys.
pub fn calendar_context_rng(
    location_id: &str,
    date_bucket: i64,
    env_seed: u64,
    draw_idx: u64,
) -> f64 {
    let domain = 0xC1A1_E001_5EED_0001_u64;
    let loc_h = fnv1a_64(location_id.as_bytes());
    let s1 = splitmix64(domain ^ env_seed);
    let s2 = splitmix64(s1 ^ loc_h.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let s3 = splitmix64(s2 ^ (date_bucket as u64).wrapping_mul(0xD1B5_4A32_D192_ED03));
    bits_to_u01(splitmix64(
        s3 ^ draw_idx.wrapping_mul(0x94D0_49BB_1331_11EB),
    ))
}

/// Source 2: Persistent personal characteristic RNG keyed strictly by
/// `(person_id, baseline_seed, trait_tag, draw_idx)`.
/// Shared across counterfactual arms and invariant to `env_seed`, cohort order, or playback rate.
pub fn person_persistent_rng(
    person_id: &str,
    baseline_seed: u64,
    trait_tag: &str,
    draw_idx: u64,
) -> f64 {
    let domain = 0x9E37_0002_5EED_0002_u64;
    let pid_h = fnv1a_64(person_id.as_bytes());
    let tag_h = fnv1a_64(trait_tag.as_bytes());
    let s1 = splitmix64(domain ^ baseline_seed);
    let s2 = splitmix64(s1 ^ pid_h.wrapping_mul(0xBF58_476D_1CE4_E5B9));
    let s3 = splitmix64(s2 ^ tag_h.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    bits_to_u01(splitmix64(
        s3 ^ draw_idx.wrapping_mul(0xD1B5_4A32_D192_ED03),
    ))
}

/// Source 3: Dated-event RNG keyed strictly by
/// `(person_id, module_tag, event_key, draw_idx, event_seed)`.
/// Independent of frame rate, display sampling, cohort sorting, or parallel worker order.
pub fn dated_event_rng(
    person_id: &str,
    module_tag: &str,
    event_key: &str,
    draw_idx: u64,
    event_seed: u64,
) -> f64 {
    let domain = 0xD1B5_0003_5EED_0003_u64;
    let pid_h = fnv1a_64(person_id.as_bytes());
    let mod_h = fnv1a_64(module_tag.as_bytes());
    let ev_h = fnv1a_64(event_key.as_bytes());
    let s1 = splitmix64(domain ^ event_seed);
    let s2 = splitmix64(s1 ^ pid_h.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let s3 = splitmix64(s2 ^ mod_h.wrapping_mul(0xBF58_476D_1CE4_E5B9));
    let s4 = splitmix64(s3 ^ ev_h.wrapping_mul(0x94D0_49BB_1331_11EB));
    bits_to_u01(splitmix64(
        s4 ^ draw_idx.wrapping_mul(0xD1B5_4A32_D192_ED03),
    ))
}

// ---------------------------------------------------------------------------
// Section 0 Step 2 Core Data Contract
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum ChildhoodHistoryStatus {
    Known,
    Historical,
    Unknown,
}

impl Default for ChildhoodHistoryStatus {
    fn default() -> Self {
        ChildhoodHistoryStatus::Unknown
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Person {
    pub person_id: String,
    pub subject: String,
    pub baseline_age: f64,
    #[serde(default)]
    pub birth_date_iso: Option<String>,
    #[serde(default)]
    pub genotype_ref: Option<String>,
    #[serde(with = "wire_u64")]
    pub seed: u64,
    #[serde(default, with = "wire_u64::opt")]
    pub env_seed: Option<u64>,
    #[serde(default, with = "wire_u64::opt")]
    pub event_seed: Option<u64>,
    /// Missing origin means a shared synthetic day axis, never a historical date.
    #[serde(default)]
    pub calendar_origin_iso: Option<String>,
    #[serde(default)]
    pub environment_snapshot_id: Option<String>,
    pub baseline_id: String,
    #[serde(default)]
    pub childhood_history_status: ChildhoodHistoryStatus,
}

impl Person {
    pub fn validate(&self) -> Result<(), String> {
        if self.person_id.trim().is_empty() {
            return Err("person.person_id must be non-empty".into());
        }
        if !matches!(self.subject.as_str(), "female_ref" | "male_ref") {
            return Err(format!(
                "invalid person.subject '{}' (expected female_ref or male_ref)",
                self.subject
            ));
        }
        if !self.baseline_age.is_finite() || !(18.0..=110.0).contains(&self.baseline_age) {
            return Err(format!(
                "person.baseline_age must be finite and within 18..=110 (got {})",
                self.baseline_age
            ));
        }
        if self.baseline_id.trim().is_empty() {
            return Err("person.baseline_id must be non-empty".into());
        }
        let dob = self
            .birth_date_iso
            .as_deref()
            .map(calendar_day)
            .transpose()?;
        let origin = self
            .calendar_origin_iso
            .as_deref()
            .map(calendar_day)
            .transpose()?;
        if matches!((dob,origin), (Some(b),Some(o)) if b >= o) {
            return Err("birth must precede run origin".into());
        }
        if [&self.environment_snapshot_id, &self.genotype_ref]
            .iter()
            .any(|v| v.as_ref().is_some_and(|x| x.trim().is_empty()))
        {
            return Err("empty snapshot or genotype identifier".into());
        }
        Ok(())
    }

    pub fn effective_env_seed(&self) -> u64 {
        self.env_seed.unwrap_or(1_000_003)
    }

    pub fn effective_event_seed(&self) -> u64 {
        self.event_seed.unwrap_or(self.seed ^ 0x5A5A_A5A5_1234_5678)
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum EventKind {
    ResidenceIntervalStart,
    ResidenceIntervalEnd,
    TravelContext,
    CareSettingInterval,
    Vaccination,
    MedicationChange,
    InterventionBranch,
    ClinicalEpisode,
    LaboratoryObservation,
    ObservationSample,
    CheckpointMarker,
    LossToFollowUp,
    Death,
}

impl EventKind {
    pub fn default_precedence(self) -> u8 {
        match self {
            EventKind::Death => 0,
            EventKind::ResidenceIntervalEnd => 8,
            EventKind::ResidenceIntervalStart => 10,
            EventKind::TravelContext => 15,
            EventKind::CareSettingInterval => 20,
            EventKind::Vaccination => 30,
            EventKind::MedicationChange => 40,
            EventKind::InterventionBranch => 45,
            EventKind::ClinicalEpisode => 50,
            EventKind::LaboratoryObservation => 60,
            EventKind::ObservationSample => 70,
            EventKind::CheckpointMarker => 80,
            EventKind::LossToFollowUp => 90,
        }
    }

    /// True iff this event is strictly read-only and must NEVER alter biological state,
    /// consumed prefix digest, or any RNG counter.
    pub fn is_read_only(self) -> bool {
        matches!(
            self,
            EventKind::ObservationSample | EventKind::CheckpointMarker
        )
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceGrade {
    Observed,
    Measured,
    Derived,
    Calibrated,
    Simulated,
    Illustrative,
    Unknown,
}

impl Default for EvidenceGrade {
    fn default() -> Self {
        EvidenceGrade::Unknown
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct DatedEventInput {
    pub event_id: String,
    pub person_id: String,
    #[serde(default)]
    pub at_us: Option<i64>,
    #[serde(default)]
    pub at_seconds: Option<f64>,
    #[serde(default)]
    pub at_minutes: Option<f64>,
    #[serde(default)]
    pub at_days: Option<f64>,
    #[serde(default)]
    pub precedence: Option<u8>,
    pub kind: EventKind,
    #[serde(default)]
    pub payload: Value,
    pub source: String,
    #[serde(default)]
    pub evidence_grade: EvidenceGrade,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct DatedEvent {
    pub event_id: String,
    pub person_id: String,
    pub at_us: i64,
    pub precedence: u8,
    pub kind: EventKind,
    pub payload: Value,
    pub source: String,
    pub evidence_grade: EvidenceGrade,
}

impl DatedEventInput {
    pub fn resolve(&self, expected_person_id: &str) -> Result<DatedEvent, String> {
        if self.event_id.trim().is_empty() {
            return Err("dated event requires non-empty event_id".into());
        }
        if self.person_id != expected_person_id {
            return Err(format!(
                "event '{}' belongs to person_id '{}' != expected '{}'",
                self.event_id, self.person_id, expected_person_id
            ));
        }
        if self.source.trim().is_empty() {
            return Err(format!(
                "event '{}' requires non-empty source",
                self.event_id
            ));
        }
        let at_us = resolve_time_us(self.at_us, self.at_seconds, self.at_minutes, self.at_days)?;
        let precedence = self.kind.default_precedence();
        if self.precedence.is_some_and(|x| x != precedence) {
            return Err("caller cannot override canonical event precedence".into());
        }
        Ok(DatedEvent {
            event_id: self.event_id.clone(),
            person_id: self.person_id.clone(),
            at_us,
            precedence,
            kind: self.kind,
            payload: self.payload.clone(),
            source: self.source.clone(),
            evidence_grade: self.evidence_grade,
        })
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum ObservationOrigin {
    Observed,
    Simulated,
    Derived,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Observation {
    pub endpoint: String,
    pub at_us: i64,
    pub result: Option<Value>,
    pub unit: String,
    pub method: String,
    pub origin: ObservationOrigin,
    #[serde(default)]
    pub missing_reason: Option<String>,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceRole {
    Defined,
    Calibrated,
    Evaluated,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct EvidenceRecord {
    pub endpoint: String,
    pub population: String,
    pub time_origin: String,
    pub window: String,
    pub statistic: String,
    pub unit: String,
    pub source: String,
    pub role: EvidenceRole,
    pub uncertainty: String,
    pub acceptance_rule: String,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum CensorReason {
    AdministrativeCutoff,
    LostToFollowUp,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
pub enum FollowUpOutcome {
    ObservedDeath { at_us: i64, cause: String },
    Censored { at_us: i64, reason: CensorReason },
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ResidenceState {
    pub location_id: String,
    pub started_at_us: i64,
    pub ambient_pm25_ug_m3: Option<f64>,
    pub source: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct TravelState {
    pub event_id: String,
    pub destination_id: String,
    pub at_us: i64,
    pub duration_days: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct CareSettingState {
    pub setting: String,
    pub facility_id: Option<String>,
    pub started_at_us: i64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RecordedEpisode {
    pub event_id: String,
    pub code: String,
    pub at_us: i64,
    pub severity_01: f64,
    pub event_draw_u01: f64,
    pub source: String,
    #[serde(default)]
    pub causes_permanent_organ_damage: bool,
    #[serde(default)]
    pub acute_peak_burden_01: f64,
    #[serde(default)]
    pub recovery_duration_days: f64,
    #[serde(default)]
    pub classification: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
#[serde(deny_unknown_fields)]
pub struct OrganPhysiologicalState {
    pub pulmonary_pm25_remodeling_01: f64,
    pub vascular_atherogenic_load_01: f64,
    pub cardiac_afterload_strain_01: f64,
    pub cerebrovascular_risk_load_01: f64,
    pub inflammatory_flare_control_01: f64,
    pub vaccine_protection_influenza_01: f64,
    pub vaccine_protection_varicella_01: f64,
    pub vaccine_protection_pneumococcal_01: f64,
    pub vaccine_protection_composite_01: f64,
    #[serde(default)]
    pub post_discharge_functional_deficit_01: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RecordedVaccination {
    pub event_id: String,
    pub vaccine_category: String,
    pub at_us: i64,
    pub source: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
#[serde(deny_unknown_fields)]
pub struct RandomCounters {
    #[serde(with = "wire_u64")]
    pub calendar_context_draws: u64,
    #[serde(with = "wire_u64")]
    pub person_persistent_draws: u64,
    #[serde(with = "wire_u64")]
    pub dated_event_draws: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct LongitudinalModuleStates {
    pub childhood_history_status: ChildhoodHistoryStatus,
    pub vaccination_history_status: String,
    pub prior_illness_history_status: String,
    #[serde(default)]
    pub genotype_ref: Option<String>,
    pub personal_frailty_draw: f64,
    pub personal_sensitivity_draw: f64,
    pub cumulative_env_pm25_ug_m3_days: f64,
    pub cumulative_known_env_days: f64,
    pub cumulative_unknown_env_days: f64,
    pub last_calendar_context_draw: Option<f64>,
    pub irreversible_organ_burden_01: f64,
    #[serde(default)]
    pub reversible_acute_burden_01: f64,
    #[serde(default)]
    pub organ_burdens: OrganChronicBurdens,
    #[serde(default)]
    pub organ_physiological_state: OrganPhysiologicalState,
    #[serde(default)]
    pub childhood_varicella_immune: bool,
    #[serde(default)]
    pub adult_varicella_immune: bool,
    #[serde(default)]
    pub residential_moves_count: u32,
    #[serde(default)]
    pub initial_uk_city_id: Option<String>,
    #[serde(default)]
    pub last_residence_location_id: Option<String>,
    #[serde(default)]
    pub pre_entry_pm25_ug_m3_years: f64,
    #[serde(default)]
    pub inpatient_journeys: Vec<InpatientJourneySummary>,
    pub active_medications: BTreeMap<String, f64>,
    pub intervention_branches: Vec<String>,
    pub recorded_vaccinations: Vec<RecordedVaccination>,
    pub recorded_episodes: Vec<RecordedEpisode>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub legacy_living_checkpoint: Option<LifeCheckpoint>,
}

/// Complete v3 longitudinal checkpoint & resumable state (`schema = "kc_longitudinal_v3"`).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ModelState {
    pub schema: String,
    pub code_data_version: String,
    pub as_of_us: i64,
    pub time_origin_us: i64,
    pub person_id: String,
    pub subject: String,
    pub baseline_age: f64,
    pub current_age_years: f64,
    #[serde(with = "wire_u64")]
    pub seed: u64,
    #[serde(with = "wire_u64")]
    pub env_seed: u64,
    #[serde(with = "wire_u64")]
    pub event_seed: u64,
    pub baseline_id: String,
    pub last_event_key: Option<String>,
    pub consumed_event_count: usize,
    pub prefix_digest_sha256: String,
    /// Immutable, ordered prefix for both standalone verification and exact replay.
    pub consumed_events: Vec<DatedEvent>,
    pub follow_up_outcome: FollowUpOutcome,
    pub active_primary_residence: Option<ResidenceState>,
    pub travel_contexts: Vec<TravelState>,
    pub active_care_setting: Option<CareSettingState>,
    pub module_states: LongitudinalModuleStates,
    pub random_counters: RandomCounters,
}

#[derive(Serialize)]
struct LegacyRecordedEpisodeV31<'a> {
    event_id: &'a str,
    code: &'a str,
    at_us: i64,
    severity_01: f64,
    event_draw_u01: f64,
    source: &'a str,
}

#[derive(Serialize)]
struct LegacyModuleStatesV31<'a> {
    childhood_history_status: &'a ChildhoodHistoryStatus,
    vaccination_history_status: &'a str,
    prior_illness_history_status: &'a str,
    genotype_ref: &'a Option<String>,
    personal_frailty_draw: f64,
    personal_sensitivity_draw: f64,
    cumulative_env_pm25_ug_m3_days: f64,
    cumulative_known_env_days: f64,
    cumulative_unknown_env_days: f64,
    last_calendar_context_draw: Option<f64>,
    irreversible_organ_burden_01: f64,
    active_medications: &'a BTreeMap<String, f64>,
    intervention_branches: &'a [String],
    recorded_vaccinations: &'a [RecordedVaccination],
    recorded_episodes: Vec<LegacyRecordedEpisodeV31<'a>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    legacy_living_checkpoint: &'a Option<LifeCheckpoint>,
}

#[derive(Serialize)]
struct LegacyModelStateV31<'a> {
    schema: &'a str,
    code_data_version: &'a str,
    as_of_us: i64,
    time_origin_us: i64,
    person_id: &'a str,
    subject: &'a str,
    baseline_age: f64,
    current_age_years: f64,
    #[serde(with = "wire_u64")]
    seed: u64,
    #[serde(with = "wire_u64")]
    env_seed: u64,
    #[serde(with = "wire_u64")]
    event_seed: u64,
    baseline_id: &'a str,
    last_event_key: &'a Option<String>,
    consumed_event_count: usize,
    prefix_digest_sha256: &'a str,
    consumed_events: &'a [DatedEvent],
    follow_up_outcome: &'a FollowUpOutcome,
    active_primary_residence: &'a Option<ResidenceState>,
    travel_contexts: &'a [TravelState],
    active_care_setting: &'a Option<CareSettingState>,
    module_states: LegacyModuleStatesV31<'a>,
    random_counters: &'a RandomCounters,
}

fn state_to_wire_value(state: &ModelState) -> Value {
    if state.code_data_version == LONGITUDINAL_CODE_DATA_VERSION_V3_1 {
        let ms = &state.module_states;
        let legacy = LegacyModelStateV31 {
            schema: &state.schema,
            code_data_version: &state.code_data_version,
            as_of_us: state.as_of_us,
            time_origin_us: state.time_origin_us,
            person_id: &state.person_id,
            subject: &state.subject,
            baseline_age: state.baseline_age,
            current_age_years: state.current_age_years,
            seed: state.seed,
            env_seed: state.env_seed,
            event_seed: state.event_seed,
            baseline_id: &state.baseline_id,
            last_event_key: &state.last_event_key,
            consumed_event_count: state.consumed_event_count,
            prefix_digest_sha256: &state.prefix_digest_sha256,
            consumed_events: &state.consumed_events,
            follow_up_outcome: &state.follow_up_outcome,
            active_primary_residence: &state.active_primary_residence,
            travel_contexts: &state.travel_contexts,
            active_care_setting: &state.active_care_setting,
            module_states: LegacyModuleStatesV31 {
                childhood_history_status: &ms.childhood_history_status,
                vaccination_history_status: &ms.vaccination_history_status,
                prior_illness_history_status: &ms.prior_illness_history_status,
                genotype_ref: &ms.genotype_ref,
                personal_frailty_draw: ms.personal_frailty_draw,
                personal_sensitivity_draw: ms.personal_sensitivity_draw,
                cumulative_env_pm25_ug_m3_days: ms.cumulative_env_pm25_ug_m3_days,
                cumulative_known_env_days: ms.cumulative_known_env_days,
                cumulative_unknown_env_days: ms.cumulative_unknown_env_days,
                last_calendar_context_draw: ms.last_calendar_context_draw,
                irreversible_organ_burden_01: ms.irreversible_organ_burden_01,
                active_medications: &ms.active_medications,
                intervention_branches: &ms.intervention_branches,
                recorded_vaccinations: &ms.recorded_vaccinations,
                recorded_episodes: ms
                    .recorded_episodes
                    .iter()
                    .map(|e| LegacyRecordedEpisodeV31 {
                        event_id: &e.event_id,
                        code: &e.code,
                        at_us: e.at_us,
                        severity_01: e.severity_01,
                        event_draw_u01: e.event_draw_u01,
                        source: &e.source,
                    })
                    .collect(),
                legacy_living_checkpoint: &ms.legacy_living_checkpoint,
            },
            random_counters: &state.random_counters,
        };
        serde_json::to_value(legacy).expect("serializable legacy v3.1 longitudinal state")
    } else {
        serde_json::to_value(state).expect("serializable longitudinal state")
    }
}

impl ModelState {
    pub fn validate(&self, person: &Person) -> Result<(), String> {
        self.verified_anchor(person).map(|_| ())
    }

    fn check_header(&self, expected_person: &Person) -> Result<EngineMode, String> {
        if self.schema != LONGITUDINAL_SCHEMA_V3 {
            return Err(format!(
                "unsupported longitudinal checkpoint schema '{}' (expected '{}')",
                self.schema, LONGITUDINAL_SCHEMA_V3
            ));
        }
        let cp_mode = EngineMode::from_code_data_version(&self.code_data_version)?;
        if self.person_id != expected_person.person_id {
            return Err(format!(
                "cross-patient checkpoint rejected: checkpoint person_id '{}' != requested '{}'",
                self.person_id, expected_person.person_id
            ));
        }
        if self.subject != expected_person.subject {
            return Err(format!(
                "checkpoint subject '{}' != requested '{}'",
                self.subject, expected_person.subject
            ));
        }
        if !(0..=MAX_LIFESPAN_US).contains(&self.as_of_us) {
            return Err(format!("invalid checkpoint as_of_us {}", self.as_of_us));
        }
        if !(0..=MAX_LIFESPAN_US).contains(&self.time_origin_us)
            || self.time_origin_us > self.as_of_us
        {
            return Err("invalid checkpoint time_origin_us".into());
        }
        Ok(cp_mode)
    }

    // Recover the last biological boundary, not the fractional display/save
    // instant. Recompute from the embedded prefix, even on suffix-only resume.
    fn verified_anchor(&self, person: &Person) -> Result<(Self, EngineMode), String> {
        person.validate()?;
        let cp_mode = self.check_header(person)?;
        if self.time_origin_us != 0 || self.consumed_event_count != self.consumed_events.len() {
            return Err("invalid checkpoint origin or event count".into());
        }
        let legacy = self.module_states.legacy_living_checkpoint.as_ref();
        let origin = match legacy {
            Some(l) => migrate_legacy_checkpoint_with_mode(person, l, cp_mode)?,
            None => init_fresh_state_with_mode(person, cp_mode),
        };
        let mut ids = BTreeSet::new();
        for ev in &self.consumed_events {
            if ev.kind.is_read_only()
                || ev.precedence != ev.kind.default_precedence()
                || ev.person_id != person.person_id
                || ev.event_id.trim().is_empty()
                || ev.source.trim().is_empty()
                || !ids.insert(&ev.event_id)
                || ev.at_us < origin.as_of_us
                || ev.at_us > self.as_of_us
            {
                return Err("invalid consumed event".into());
            }
            validate_event_payload(ev)?;
        }
        if self
            .consumed_events
            .windows(2)
            .any(|pair| event_key(&pair[0]) >= event_key(&pair[1]))
        {
            return Err("unordered consumed events".into());
        }
        let boundary = self
            .consumed_events
            .last()
            .map_or(origin.as_of_us, |ev| ev.at_us);
        let anchor =
            apply_events(person, origin, &self.consumed_events, boundary, false, cp_mode)?.state;
        if anchor.prefix_digest_sha256 != self.prefix_digest_sha256 {
            return Err("checkpoint_v3 prefix_digest_sha256 mismatch".into());
        }
        let origin_doy = calendar_day_of_year(person.calendar_origin_iso.as_deref());
        let mut expected = anchor.clone();
        finish_at(&mut expected, self.as_of_us, origin_doy, cp_mode);
        // This also checks every module field, cursor, count, seed and terminal
        // outcome against the reconstruction, including the empty prefix.
        if self != &expected {
            let wire = serde_json::to_vec(&state_to_wire_value(&expected))
                .map_err(|e| e.to_string())?;
            let decoded: Self = serde_json::from_slice(&wire).map_err(|e| e.to_string())?;
            if self != &decoded {
                return Err("checkpoint state does not match verified history".into());
            }
        }
        Ok((anchor, cp_mode))
    }
}

/// Migrate a legacy v1 or v2 `LifeCheckpoint` into a `kc_longitudinal_v3` `ModelState`
/// WITHOUT fabricating missing vaccination records, genotype calls, childhood history,
/// or earlier illness history (all explicitly remain `"unknown"` / `None`).
pub fn migrate_legacy_checkpoint(
    person: &Person,
    legacy: &LifeCheckpoint,
) -> Result<ModelState, String> {
    migrate_legacy_checkpoint_with_mode(person, legacy, EngineMode::V3_1)
}

fn migrate_legacy_checkpoint_with_mode(
    person: &Person,
    legacy: &LifeCheckpoint,
    mode: EngineMode,
) -> Result<ModelState, String> {
    person.validate()?;
    legacy.validate(&person.subject)?;
    let as_of_us = days_to_us(legacy.lived_days)?;
    let baseline = legacy.age_years - legacy.lived_days / 365.25;
    // v1 lived_days is rounded to 0.001 d on write.
    if (baseline - person.baseline_age).abs() > 0.001 / 365.25 {
        return Err("person.baseline_age conflicts with legacy age anchor".into());
    }
    let personal_frailty = person_persistent_rng(&person.person_id, person.seed, "frailty", 0);
    let personal_sens = person_persistent_rng(&person.person_id, person.seed, "env_sensitivity", 0);
    let env_seed = person.effective_env_seed();
    let event_seed = person.effective_event_seed();

    let follow_up_outcome = match legacy.life_course_state {
        Some(ref lc) if !lc.alive => FollowUpOutcome::ObservedDeath {
            at_us: lc
                .death_day
                .and_then(|d| days_to_us(d).ok())
                .unwrap_or(as_of_us),
            cause: lc
                .cause_of_death
                .clone()
                .unwrap_or_else(|| "unspecified_legacy_death".into()),
        },
        _ => FollowUpOutcome::Censored {
            at_us: as_of_us,
            reason: CensorReason::AdministrativeCutoff,
        },
    };

    let init_digest = initial_digest(person, Some(legacy), mode.version_str());

    Ok(ModelState {
        schema: LONGITUDINAL_SCHEMA_V3.into(),
        code_data_version: mode.version_str().into(),
        as_of_us,
        time_origin_us: 0,
        person_id: person.person_id.clone(),
        subject: person.subject.clone(),
        baseline_age: person.baseline_age,
        current_age_years: legacy.age_years,
        seed: person.seed,
        env_seed,
        event_seed,
        baseline_id: person.baseline_id.clone(),
        last_event_key: None,
        consumed_event_count: 0,
        prefix_digest_sha256: init_digest,
        consumed_events: Vec::new(),
        follow_up_outcome,
        active_primary_residence: None,
        travel_contexts: Vec::new(),
        active_care_setting: None,
        module_states: LongitudinalModuleStates {
            childhood_history_status: ChildhoodHistoryStatus::Unknown,
            vaccination_history_status: "unknown".into(),
            prior_illness_history_status: "unknown".into(),
            genotype_ref: None,
            personal_frailty_draw: personal_frailty,
            personal_sensitivity_draw: personal_sens,
            cumulative_env_pm25_ug_m3_days: 0.0,
            cumulative_known_env_days: 0.0,
            cumulative_unknown_env_days: legacy.lived_days,
            last_calendar_context_draw: None,
            irreversible_organ_burden_01: legacy
                .irreversible_state
                .lv_scar_fraction
                .max(legacy.irreversible_state.alveolar_loss_fraction)
                .clamp(0.0, 1.0),
            reversible_acute_burden_01: 0.0,
            organ_burdens: if mode == EngineMode::V3_2 {
                OrganChronicBurdens {
                    lung: legacy.irreversible_state.alveolar_loss_fraction.clamp(0.0, 1.0),
                    heart: legacy.irreversible_state.lv_scar_fraction.clamp(0.0, 1.0),
                    ..OrganChronicBurdens::default()
                }
            } else {
                OrganChronicBurdens::default()
            },
            organ_physiological_state: OrganPhysiologicalState::default(),
            childhood_varicella_immune: false,
            adult_varicella_immune: false,
            residential_moves_count: 0,
            initial_uk_city_id: None,
            last_residence_location_id: None,
            pre_entry_pm25_ug_m3_years: 0.0,
            inpatient_journeys: Vec::new(),
            active_medications: BTreeMap::new(),
            intervention_branches: Vec::new(),
            recorded_vaccinations: Vec::new(),
            recorded_episodes: Vec::new(),
            legacy_living_checkpoint: Some(legacy.clone()),
        },
        random_counters: RandomCounters {
            calendar_context_draws: 0,
            person_persistent_draws: 2,
            dated_event_draws: 0,
        },
    })
}

fn event_key(ev: &DatedEvent) -> (i64, u8, &str) {
    (ev.at_us, ev.precedence, &ev.event_id)
}

// Structured encoding covers provenance (including evidence_grade) and
// avoids field-boundary collisions from concatenating user strings.
fn initial_digest(
    person: &Person,
    legacy: Option<&LifeCheckpoint>,
    code_data_version: &str,
) -> String {
    let root = (
        LONGITUDINAL_SCHEMA_V3,
        code_data_version,
        0_i64,
        person,
        person.effective_env_seed().to_string(),
        person.effective_event_seed().to_string(),
        legacy,
    );
    sha256_hex(&serde_json::to_vec(&root).expect("serializable validated person"))
}

fn chain_digest(prev: &str, ev: &DatedEvent) -> String {
    sha256_hex(&serde_json::to_vec(&(prev, ev)).expect("serializable validated event"))
}

fn validate_and_sort_events(
    person: &Person,
    raw_events: &[DatedEventInput],
) -> Result<Vec<DatedEvent>, String> {
    let mut by_id: BTreeMap<String, DatedEvent> = BTreeMap::new();
    let mut unique: Vec<DatedEvent> = Vec::with_capacity(raw_events.len());
    for raw in raw_events {
        let ev = raw.resolve(&person.person_id)?;
        validate_event_payload(&ev)?;
        if let Some(existing) = by_id.get(&ev.event_id) {
            if existing != &ev {
                return Err(format!(
                    "duplicate event_id '{}' with differing payload/timestamp/kind rejected",
                    ev.event_id
                ));
            }
            // Exact duplicate record: deduplicate cleanly (apply once)
            continue;
        }
        by_id.insert(ev.event_id.clone(), ev.clone());
        unique.push(ev);
    }
    unique.sort_by(|a, b| {
        a.at_us
            .cmp(&b.at_us)
            .then_with(|| a.precedence.cmp(&b.precedence))
            .then_with(|| a.event_id.cmp(&b.event_id))
    });
    Ok(unique)
}

fn init_fresh_state_with_mode(person: &Person, mode: EngineMode) -> ModelState {
    let env_seed = person.effective_env_seed();
    let event_seed = person.effective_event_seed();
    let frailty = person_persistent_rng(&person.person_id, person.seed, "frailty", 0);
    let sens = person_persistent_rng(&person.person_id, person.seed, "env_sensitivity", 0);
    let init_digest = initial_digest(person, None, mode.version_str());
    ModelState {
        schema: LONGITUDINAL_SCHEMA_V3.into(),
        code_data_version: mode.version_str().into(),
        as_of_us: 0,
        time_origin_us: 0,
        person_id: person.person_id.clone(),
        subject: person.subject.clone(),
        baseline_age: person.baseline_age,
        current_age_years: person.baseline_age,
        seed: person.seed,
        env_seed,
        event_seed,
        baseline_id: person.baseline_id.clone(),
        last_event_key: None,
        consumed_event_count: 0,
        prefix_digest_sha256: init_digest,
        consumed_events: Vec::new(),
        follow_up_outcome: FollowUpOutcome::Censored {
            at_us: 0,
            reason: CensorReason::AdministrativeCutoff,
        },
        active_primary_residence: None,
        travel_contexts: Vec::new(),
        active_care_setting: None,
        module_states: LongitudinalModuleStates {
            childhood_history_status: person.childhood_history_status,
            vaccination_history_status: "unknown".into(),
            prior_illness_history_status: "unknown".into(),
            genotype_ref: person.genotype_ref.clone(),
            personal_frailty_draw: frailty,
            personal_sensitivity_draw: sens,
            cumulative_env_pm25_ug_m3_days: 0.0,
            cumulative_known_env_days: 0.0,
            cumulative_unknown_env_days: 0.0,
            last_calendar_context_draw: None,
            irreversible_organ_burden_01: 0.0,
            reversible_acute_burden_01: 0.0,
            organ_burdens: OrganChronicBurdens::default(),
            organ_physiological_state: OrganPhysiologicalState::default(),
            childhood_varicella_immune: false,
            adult_varicella_immune: false,
            residential_moves_count: 0,
            initial_uk_city_id: None,
            last_residence_location_id: None,
            pre_entry_pm25_ug_m3_years: 0.0,
            inpatient_journeys: Vec::new(),
            active_medications: BTreeMap::new(),
            intervention_branches: Vec::new(),
            recorded_vaccinations: Vec::new(),
            recorded_episodes: Vec::new(),
            legacy_living_checkpoint: None,
        },
        random_counters: RandomCounters {
            calendar_context_draws: 0,
            person_persistent_draws: 2,
            dated_event_draws: 0,
        },
    }
}

/// Exact canonical drug-class matching (NO substring traps: `"nonstatin"` NEVER matches `"statin"`!).
fn med_class_effect(meds: &BTreeMap<String, f64>, exact_ids: &[&str]) -> f64 {
    let mut best = 0.0_f64;
    for (name, &dose) in meds {
        if dose <= 0.0 {
            continue;
        }
        let low = name.trim().to_ascii_lowercase().replace(['-', ' '], "_");
        if exact_ids.iter().any(|&k| low == k) {
            let eff = (dose / (0.35 + dose)).clamp(0.0, 1.0);
            if eff > best {
                best = eff;
            }
        }
    }
    best
}

const STATIN_DRUG_IDS: &[&str] = &[
    "atorvastatin",
    "rosuvastatin",
    "simvastatin",
    "pravastatin",
    "fluvastatin",
    "lovastatin",
    "pitavastatin",
    "statin",
];
const ANTIHYPERTENSIVE_DRUG_IDS: &[&str] = &[
    "lisinopril",
    "ramipril",
    "enalapril",
    "perindopril",
    "amlodipine",
    "nifedipine",
    "losartan",
    "valsartan",
    "candesartan",
    "metoprolol",
    "bisoprolol",
    "atenolol",
    "indapamide",
    "bendroflumethiazide",
    "antihypertensive",
];
const ANTICOAGULANT_DRUG_IDS: &[&str] = &[
    "apixaban",
    "rivaroxaban",
    "dabigatran",
    "edoxaban",
    "warfarin",
    "anticoagulant",
];
const IMMUNOMODULATOR_DRUG_IDS: &[&str] = &[
    "methotrexate",
    "adalimumab",
    "tocilizumab",
    "infliximab",
    "etanercept",
    "secukinumab",
    "prednisolone",
    "azathioprine",
    "dmard",
    "biologic",
];

fn death_timestamp(state: &ModelState) -> Option<i64> {
    match state.follow_up_outcome {
        FollowUpOutcome::ObservedDeath { at_us, .. } => Some(at_us),
        _ => None,
    }
}

fn recompute_dynamic_organ_states(state: &mut ModelState) {
    let r12 = |x: f64| (x.clamp(0.0, 1.0) * 1e12).round() / 1e12;
    let d_us = death_timestamp(state);

    // Refresh observable inpatient journey fields strictly as-of state.as_of_us (censored at death!)
    let mut func_surv = 1.0_f64;
    for j in &mut state.module_states.inpatient_journeys {
        update_inpatient_journey_observed(j, state.as_of_us, d_us);
        if j.disposition == "discharged_alive"
            && d_us.is_none()
            && state.as_of_us >= j.discharge_at_us
            && j.post_discharge_recovery_days > 0.0
        {
            let days_post = ((state.as_of_us - j.discharge_at_us) as f64) / (US_PER_DAY as f64);
            let d = post_discharge_functional_deficit_at(
                days_post,
                j.severity_01,
                j.post_discharge_recovery_days,
            );
            func_surv *= 1.0 - d.clamp(0.0, 1.0);
        }
    }
    state
        .module_states
        .organ_physiological_state
        .post_discharge_functional_deficit_01 = r12(1.0 - func_surv);

    // Closed-form reversible acute burden across recorded episodes (EXACT 0.0 after clinical recovery!)
    let mut acute_surv = 1.0_f64;
    for ep in &state.module_states.recorded_episodes {
        if ep.at_us <= state.as_of_us && ep.acute_peak_burden_01 > 0.0 && ep.recovery_duration_days > 0.0 {
            let elapsed_days = ((state.as_of_us - ep.at_us) as f64) / (US_PER_DAY as f64);
            let b = acute_reversible_burden_at(
                elapsed_days,
                ep.acute_peak_burden_01,
                ep.recovery_duration_days,
            );
            acute_surv *= 1.0 - b.clamp(0.0, 1.0);
        }
    }
    state.module_states.reversible_acute_burden_01 = r12(1.0 - acute_surv);

    // Closed-form longitudinal vaccine protection via immune_history.rs (non-overlapping with humoral ODE)
    let v_pairs: Vec<(&str, i64)> = state
        .module_states
        .recorded_vaccinations
        .iter()
        .map(|v| (v.vaccine_category.as_str(), v.at_us))
        .collect();
    let flu_p = longitudinal_vaccine_protection(&v_pairs, "influenza", state.as_of_us).protection_fraction_01;
    let vzv_p = longitudinal_vaccine_protection(&v_pairs, "varicella", state.as_of_us).protection_fraction_01;
    let pneu_p = longitudinal_vaccine_protection(&v_pairs, "pneumococcal", state.as_of_us).protection_fraction_01;
    let comp_p = r12(1.0 - (1.0 - flu_p) * (1.0 - vzv_p) * (1.0 - pneu_p));

    state.module_states.organ_physiological_state.vaccine_protection_influenza_01 = flu_p;
    state.module_states.organ_physiological_state.vaccine_protection_varicella_01 = vzv_p;
    state.module_states.organ_physiological_state.vaccine_protection_pneumococcal_01 = pneu_p;
    state.module_states.organ_physiological_state.vaccine_protection_composite_01 = comp_p;

    let immune_med = med_class_effect(&state.module_states.active_medications, IMMUNOMODULATOR_DRUG_IDS);
    state.module_states.organ_physiological_state.inflammatory_flare_control_01 =
        (immune_med * 0.65 * 1e6).round() / 1e6;

    // Composite irreversible burden is computed strictly from organ-specific chronic burdens
    state.module_states.irreversible_organ_burden_01 =
        state.module_states.organ_burdens.composite_irreversible_01();
}

// Shared by the displayed organ ledger and the competing-risk simulation.
fn pm25_damage(excess_years: f64, statin: f64, bp: f64) -> OrganChronicBurdens {
    let vascular = (1.0 - 0.28 * statin - 0.22 * bp).clamp(0.45, 1.0);
    let cardiac = (1.0 - 0.20 * statin - 0.25 * bp).clamp(0.50, 1.0);
    OrganChronicBurdens {
        lung: 0.00022 * excess_years,
        heart: 0.00006 * excess_years * cardiac,
        vascular: 0.00014 * excess_years * vascular,
        ..OrganChronicBurdens::default()
    }
}

fn advance_continuous(state: &mut ModelState, target_us: i64, origin_doy: f64, mode: EngineMode) {
    if target_us <= state.as_of_us {
        if mode == EngineMode::V3_2 {
            recompute_dynamic_organ_states(state);
        }
        return;
    }
    if mode == EngineMode::V3_1 {
        let dt_us = target_us - state.as_of_us;
        let dt_days = (dt_us as f64) / (US_PER_DAY as f64);
        state.as_of_us = target_us;
        state.current_age_years = if let Some(legacy) = &state.module_states.legacy_living_checkpoint {
            legacy.age_years + (target_us as f64 / US_PER_DAY as f64 - legacy.lived_days) / 365.25
        } else {
            state.baseline_age + target_us as f64 / (US_PER_DAY as f64 * 365.25)
        };
        match state.active_primary_residence {
            Some(ref res) => {
                if let Some(pm25) = res.ambient_pm25_ug_m3 {
                    state.module_states.cumulative_env_pm25_ug_m3_days += pm25 * dt_days;
                    state.module_states.cumulative_known_env_days += dt_days;
                } else {
                    state.module_states.cumulative_unknown_env_days += dt_days;
                }
            }
            None => {
                state.module_states.cumulative_unknown_env_days += dt_days;
            }
        }
        return;
    }

    let t0_days = (state.as_of_us as f64) / (US_PER_DAY as f64);
    let t1_days = (target_us as f64) / (US_PER_DAY as f64);
    let dt_days = t1_days - t0_days;
    let dt_years = dt_days / 365.25;
    state.as_of_us = target_us;
    state.current_age_years = if let Some(legacy) = &state.module_states.legacy_living_checkpoint {
        legacy.age_years + (t1_days - legacy.lived_days) / 365.25
    } else {
        state.baseline_age + t1_days / 365.25
    };

    let statin_eff = med_class_effect(&state.module_states.active_medications, STATIN_DRUG_IDS);
    let bp_eff = med_class_effect(&state.module_states.active_medications, ANTIHYPERTENSIVE_DRUG_IDS);
    let anticoag_eff = med_class_effect(&state.module_states.active_medications, ANTICOAGULANT_DRUG_IDS);

    // Exact additive microsecond-precision exposure integration anchored to calendar date,
    // integrating positive excess over 5 ug/m3 strictly at its analytical crossing points!
    let mut pm25_excess_ug_m3_years = 0.0_f64;
    match state.active_primary_residence {
        Some(ref res) => {
            if let Some(pm25) = res.ambient_pm25_ug_m3 {
                let (integral_pm_days, excess_pm_days) = if res.source == "defra_aurn_builtin_v1" {
                    if let Some(city) = lookup_uk_city(&res.location_id) {
                        integrate_city_pm25_and_excess_over_5(
                            pm25,
                            city.seasonal_amp_ug_m3,
                            origin_doy + t0_days,
                            origin_doy + t1_days,
                        )
                    } else {
                        (pm25 * dt_days, (pm25 - 5.0).max(0.0) * dt_days)
                    }
                } else {
                    (pm25 * dt_days, (pm25 - 5.0).max(0.0) * dt_days)
                };
                state.module_states.cumulative_env_pm25_ug_m3_days += integral_pm_days;
                state.module_states.cumulative_known_env_days += dt_days;
                pm25_excess_ug_m3_years = excess_pm_days / 365.25;
            } else {
                // Unknown ambient air is tracked explicitly as unknown — NEVER treated as clean air 0!
                state.module_states.cumulative_unknown_env_days += dt_days;
            }
        }
        None => {
            state.module_states.cumulative_unknown_env_days += dt_days;
        }
    }

    // Illustrative organ-specific PM2.5 cardiopulmonary chronic remodeling (anchored to Klompmaker 2021
    // PMID 33395948 exposure-mortality), modulated by cardioprotective medications (CTT 2010 / Ettehad 2016)
    if pm25_excess_ug_m3_years > 0.0 {
        state.module_states.organ_burdens.add_clamped(&pm25_damage(
            pm25_excess_ug_m3_years, statin_eff, bp_eff,
        ));
        state.module_states.organ_physiological_state.pulmonary_pm25_remodeling_01 =
            (((state.module_states.organ_physiological_state.pulmonary_pm25_remodeling_01
                + 0.00022 * pm25_excess_ug_m3_years)
                .clamp(0.0, 1.0))
                * 1e12)
                .round()
                / 1e12;
    }

    // Continuous cardiometabolic physiological risk tracking (split-interval exact!)
    let vasc_prot_mult = (1.0 - 0.28 * statin_eff - 0.22 * bp_eff).clamp(0.45, 1.0);
    let vasc_inc = (0.0022 * dt_years + 0.00018 * pm25_excess_ug_m3_years) * vasc_prot_mult;
    let heart_inc = 0.0014 * (1.0 - 0.15 * statin_eff - 0.25 * bp_eff).clamp(0.50, 1.0) * dt_years;
    let brain_inc = 0.0011 * (1.0 - 0.27 * bp_eff - 0.30 * anticoag_eff).clamp(0.40, 1.0) * dt_years;
    let r12 = |x: f64| (x.clamp(0.0, 1.0) * 1e12).round() / 1e12;
    let phys = &mut state.module_states.organ_physiological_state;
    phys.vascular_atherogenic_load_01 = r12(phys.vascular_atherogenic_load_01 + vasc_inc);
    phys.cardiac_afterload_strain_01 = r12(phys.cardiac_afterload_strain_01 + heart_inc);
    phys.cerebrovascular_risk_load_01 = r12(phys.cerebrovascular_risk_load_01 + brain_inc);

    recompute_dynamic_organ_states(state);
}

fn make_snapshot_observations(state: &ModelState) -> Vec<Observation> {
    let mut obs = Vec::with_capacity(4);
    obs.push(Observation {
        endpoint: "age_years".into(),
        at_us: state.as_of_us,
        result: Some(json!((state.current_age_years * 1e6).round() / 1e6)),
        unit: "years".into(),
        method: "integer_microsecond_clock".into(),
        origin: ObservationOrigin::Derived,
        missing_reason: None,
    });
    let (pm_res, pm_missing) = match state.active_primary_residence {
        Some(ref r) => match r.ambient_pm25_ug_m3 {
            Some(v) => (Some(json!(v)), None),
            None => (None, Some("ambient_pm25_unmeasured_at_residence".into())),
        },
        None => (None, Some("no_active_primary_residence".into())),
    };
    obs.push(Observation {
        endpoint: "ambient_pm25_ug_m3".into(),
        at_us: state.as_of_us,
        result: pm_res,
        unit: "ug/m3".into(),
        method: "residence_interval_context".into(),
        origin: ObservationOrigin::Observed,
        missing_reason: pm_missing,
    });
    obs.push(Observation {
        endpoint: "cumulative_env_pm25_ug_m3_days".into(),
        at_us: state.as_of_us,
        result: if state.module_states.cumulative_known_env_days > 0.0 {
            Some(json!(
                (state.module_states.cumulative_env_pm25_ug_m3_days * 1e6).round() / 1e6
            ))
        } else {
            None
        },
        unit: "ug/m3*days".into(),
        method: "exact_piecewise_microsecond_integral".into(),
        origin: ObservationOrigin::Derived,
        missing_reason: if state.module_states.cumulative_known_env_days > 0.0 {
            None
        } else {
            Some("no_known_ambient_exposure_interval".into())
        },
    });
    obs.push(Observation {
        endpoint: "irreversible_organ_burden_01".into(),
        at_us: state.as_of_us,
        result: Some(json!(
            (state.module_states.irreversible_organ_burden_01 * 1e6).round() / 1e6
        )),
        unit: "fraction_01".into(),
        method: "organ_specific_chronic_burden_union".into(),
        origin: ObservationOrigin::Simulated,
        missing_reason: None,
    });
    obs.push(Observation {
        endpoint: "reversible_acute_burden_01".into(),
        at_us: state.as_of_us,
        result: Some(json!(
            (state.module_states.reversible_acute_burden_01 * 1e6).round() / 1e6
        )),
        unit: "fraction_01".into(),
        method: "transient_episode_recovery_curve".into(),
        origin: ObservationOrigin::Simulated,
        missing_reason: None,
    });
    obs
}

// ---------------------------------------------------------------------------
// Request / Response Contracts for Replay, Fork & Checkpoint Validation
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LongitudinalReplayRequest {
    pub person: Person,
    #[serde(default)]
    pub horizon_us: Option<i64>,
    #[serde(default)]
    pub horizon_seconds: Option<f64>,
    #[serde(default)]
    pub horizon_minutes: Option<f64>,
    #[serde(default)]
    pub horizon_days: Option<f64>,
    #[serde(default)]
    pub events: Vec<DatedEventInput>,
    /// Optional v3 longitudinal checkpoint to resume from.
    #[serde(default)]
    pub checkpoint_v3: Option<ModelState>,
    /// Optional legacy v1/v2 `LifeCheckpoint` (or `LivingCheckpoint`) to migrate cleanly without fabricating history.
    #[serde(default)]
    pub legacy_checkpoint: Option<Value>,
    #[serde(default)]
    pub evidence_records: Vec<EvidenceRecord>,
    /// Opt-in master switch enabling full spontaneous UK life-course generation (built-in UK city
    /// scenarios + seasonal PM2.5 + moves + spontaneous illnesses + coupled hospital journeys + competing mortality).
    /// Default `false` disables spontaneous generation (omitted and explicit `false` produce identical v3.2 output;
    /// prior-build `kc-body-longitudinal-v3.1` checkpoints are explicitly verified and upgraded on resume).
    #[serde(default)]
    pub auto_populate_life_course: bool,
    #[serde(default)]
    pub auto_populate_environment: bool,
    #[serde(default)]
    pub auto_populate_illnesses: bool,
    #[serde(default)]
    pub auto_populate_hospital_journeys: bool,
    #[serde(default)]
    pub auto_populate_competing_mortality: bool,
}

/// Strictly parse a legacy v1 or v2 `LifeCheckpoint` (accepting either bare `LifeCheckpoint`
/// or the real `LivingCheckpoint` envelope emitted by `living_body_step`, while rejecting any
/// unknown field fail-closed via `LifeCheckpoint`'s `#[serde(deny_unknown_fields)]`).
pub fn parse_legacy_checkpoint_value(raw: &Value) -> Result<LifeCheckpoint, String> {
    if !raw.is_object() {
        return Err("legacy_checkpoint must be a JSON object".into());
    }
    // Use the same strict typed envelope as living_body_step. Its flattened
    // core also accepts bare v1/v2 history. Never promote simulation stocks
    // into a record of observed clinical events.
    let checkpoint = serde_json::from_value::<crate::living_body::LivingCheckpoint>(raw.clone())
        .map_err(|e| format!("invalid legacy_checkpoint: {e}"))?;
    checkpoint.into_history()
}

fn is_auto_lifecourse_source(src: &str) -> bool {
    matches!(
        src,
        "defra_aurn_builtin_v1" | "auto_lifecourse_v1" | "auto_hospital_v1"
    )
}

#[derive(Debug, Clone, Copy)]
struct AutoPopulateFlags {
    environment: bool,
    illnesses: bool,
    hospital_journeys: bool,
    competing_mortality: bool,
}

impl AutoPopulateFlags {
    fn from_replay(req: &LongitudinalReplayRequest) -> Self {
        Self {
            environment: req.auto_populate_life_course || req.auto_populate_environment,
            illnesses: req.auto_populate_life_course || req.auto_populate_illnesses,
            hospital_journeys: req.auto_populate_life_course || req.auto_populate_hospital_journeys,
            competing_mortality: req.auto_populate_life_course
                || req.auto_populate_competing_mortality,
        }
    }

    fn from_fork(req: &LongitudinalForkRequest) -> Self {
        Self {
            environment: req.auto_populate_life_course || req.auto_populate_environment,
            illnesses: req.auto_populate_life_course || req.auto_populate_illnesses,
            hospital_journeys: req.auto_populate_life_course || req.auto_populate_hospital_journeys,
            competing_mortality: req.auto_populate_life_course
                || req.auto_populate_competing_mortality,
        }
    }

    fn any(self) -> bool {
        self.environment || self.illnesses || self.hospital_journeys || self.competing_mortality
    }
}

/// Single authoritative vaccine-attenuated conditional severity helper shared by BOTH
/// spontaneous generation and `apply_events` (using exact `episode_pathogen`, NEVER substring traps!).
fn effective_episode_severity(
    code: &str,
    raw_sev: f64,
    v_pairs: &[(&str, i64)],
    at_us: i64,
) -> (EpisodePathogen, f64) {
    let pathogen = episode_pathogen(code);
    let cond_sev_att = match pathogen {
        EpisodePathogen::Influenza => {
            longitudinal_vaccine_protection(v_pairs, "influenza", at_us)
                .illustrative_conditional_severity_modifier_01
        }
        EpisodePathogen::BacterialCap => {
            longitudinal_vaccine_protection(v_pairs, "pneumococcal", at_us)
                .illustrative_conditional_severity_modifier_01
        }
        EpisodePathogen::Varicella => {
            longitudinal_vaccine_protection(v_pairs, "varicella", at_us)
                .illustrative_conditional_severity_modifier_01
        }
        EpisodePathogen::Other => 0.0,
    };
    let eff_sev = (raw_sev * (1.0 - cond_sev_att)).clamp(0.0, 1.0);
    (pathogen, eff_sev)
}

/// Strictly causal, horizon-invariant spontaneous UK life-course event generator.
/// Steps chronologically over fixed absolute 30-day calendar cells (`CELL_DAYS = 30.0`,
/// `CELL_DT_YR = 30.0 / 365.25`) independent of `horizon_us`, filtering emitted events to
/// `at_us <= horizon_us` without EVER resizing probabilities or clamping timestamps to `horizon_us`.
/// Guarantees:
///   1. 100% bit-exact checkpoint split invariance at integer ages, fractional ages, active colds,
///      moves, admissions, inpatient days, HAIs, and exact death dates.
///   2. Zero backwards leakage from future manual residence moves or post-fork interventions.
///   3. One authoritative calendar-anchored PM2.5 kernel, documented varicella immunity, exact
///      NHSN >2 actual device-day HAI onset, and unified as-of organ state for competing mortality.
fn generate_spontaneous_lifecourse_events(
    person: &Person,
    manual_events: &[DatedEvent],
    horizon_us: i64,
    flags: AutoPopulateFlags,
) -> Vec<DatedEvent> {
    if !flags.any() {
        return Vec::new();
    }
    let event_seed = person.effective_event_seed();
    let is_male = person.subject == "male_ref";
    let origin_doy = calendar_day_of_year(person.calendar_origin_iso.as_deref());

    let mut out: Vec<DatedEvent> = Vec::new();
    let mk = |event_id: String,
              at_us: i64,
              kind: EventKind,
              payload: Value,
              source: &str,
              grade: EvidenceGrade| DatedEvent {
        event_id,
        person_id: person.person_id.clone(),
        at_us,
        precedence: kind.default_precedence(),
        kind,
        payload,
        source: source.to_string(),
        evidence_grade: grade,
    };

    // Source 2 persistent personal traits (invariant across arms & env_seed!)
    let u_city0 = person_persistent_rng(&person.person_id, person.seed, "uk_city_init", 0);
    let u_pers_pm = person_persistent_rng(&person.person_id, person.seed, "pm25_personal_factor", 0);
    let personal_pm_factor = 0.85 + 0.30 * u_pers_pm;
    let u_vzv_child = person_persistent_rng(&person.person_id, person.seed, "childhood_varicella", 0);
    let u_frailty = person_persistent_rng(&person.person_id, person.seed, "frailty", 0);
    let frailty_mult = 0.72 + 0.56 * u_frailty;

    let mut current_city = pick_uk_city_for_person(u_city0);
    let mut auto_mean_pm25 =
        (current_city.annual_mean_pm25_ug_m3 * personal_pm_factor * 1000.0).round() / 1000.0;
    let mut auto_res_active = false;
    let mut manual_res_taken_over = false;
    let mut manual_pm25: Option<f64> = None;
    let mut varicella_immune = false;

    // Strictly causal t == 0 check ONLY (NEVER peeks at manual events at t > 0!)
    let manual_res_at_t0 = manual_events.iter().any(|e| {
        e.at_us == 0
            && matches!(
                e.kind,
                EventKind::ResidenceIntervalStart | EventKind::ResidenceIntervalEnd
            )
    });
    let manual_vzv_at_t0 = manual_events.iter().any(|e| {
        e.at_us == 0
            && e.kind == EventKind::ClinicalEpisode
            && e.payload
                .get("code")
                .and_then(|v| v.as_str())
                .is_some_and(|c| episode_pathogen(c) == EpisodePathogen::Varicella)
    });
    let manual_dead_at_t0 = manual_events.iter().any(|e| {
        e.at_us == 0 && matches!(e.kind, EventKind::Death | EventKind::LossToFollowUp)
    });

    if manual_vzv_at_t0 {
        varicella_immune = true;
    }
    if manual_res_at_t0 {
        manual_res_taken_over = true;
    }

    // 1. Pre-entry childhood history & initial UK scenario residence at t = 0
    if flags.illnesses
        && !manual_dead_at_t0
        && !varicella_immune
        && person.baseline_age >= 18.0
        && u_vzv_child < childhood_varicella_prior_prob()
    {
        varicella_immune = true;
        out.push(mk(
            "auto_childhood_varicella_prior".into(),
            0,
            EventKind::InterventionBranch,
            json!({ "label": "auto_prior_childhood_varicella_immune" }),
            "auto_lifecourse_v1",
            EvidenceGrade::Calibrated,
        ));
    }

    if flags.environment && !manual_dead_at_t0 && !manual_res_at_t0 {
        auto_res_active = true;
        out.push(mk(
            "auto_res_init".into(),
            0,
            EventKind::ResidenceIntervalStart,
            json!({
                "location_id": current_city.id,
                "ambient_pm25_ug_m3": auto_mean_pm25,
            }),
            "defra_aurn_builtin_v1",
            EvidenceGrade::Illustrative,
        ));
    }

    let mut manual_idx = 0usize;
    let mut active_meds: BTreeMap<String, f64> = BTreeMap::new();
    let mut vac_history: Vec<(String, i64)> = Vec::new();
    let mut dead = false;
    let mut sim_burdens = OrganChronicBurdens::default();
    let mut scheduled_hosp: Vec<DatedEvent> = Vec::new();

    let absorb_manual = |mev: &DatedEvent,
                         dead_ref: &mut bool,
                         auto_res_active_ref: &mut bool,
                         manual_res_taken_over_ref: &mut bool,
                         manual_pm25_ref: &mut Option<f64>,
                         current_city_ref: &mut &'static crate::environment_exposure::UkCityBaseline,
                         vac_hist_ref: &mut Vec<(String, i64)>,
                         meds_ref: &mut BTreeMap<String, f64>,
                         vzv_imm_ref: &mut bool,
                         burdens_ref: &mut OrganChronicBurdens,
                         out_vec: &mut Vec<DatedEvent>| {
        if *dead_ref {
            return;
        }
        match mev.kind {
            EventKind::Death | EventKind::LossToFollowUp => {
                *dead_ref = true;
            }
            EventKind::ResidenceIntervalStart => {
                if *auto_res_active_ref {
                    if mev.at_us <= horizon_us {
                        out_vec.push(mk(
                            format!("auto_res_end_before_{}", mev.event_id),
                            mev.at_us,
                            EventKind::ResidenceIntervalEnd,
                            json!({ "location_id": current_city_ref.id }),
                            "defra_aurn_builtin_v1",
                            EvidenceGrade::Illustrative,
                        ));
                    }
                    *auto_res_active_ref = false;
                }
                *manual_res_taken_over_ref = true;
                *manual_pm25_ref = mev.payload.get("ambient_pm25_ug_m3").and_then(|v| v.as_f64());
                if let Some(loc) = mev.payload.get("location_id").and_then(|v| v.as_str()) {
                    if let Some(c) = lookup_uk_city(loc) {
                        *current_city_ref = c;
                    }
                }
            }
            EventKind::ResidenceIntervalEnd => {
                if *auto_res_active_ref {
                    *auto_res_active_ref = false;
                }
                *manual_res_taken_over_ref = true;
                *manual_pm25_ref = None;
            }
            EventKind::Vaccination => {
                if let Some(cat) = mev.payload.get("vaccine_category").and_then(|v| v.as_str()) {
                    vac_hist_ref.push((cat.to_string(), mev.at_us));
                }
            }
            EventKind::MedicationChange => {
                if let (Some(drug), Some(dose)) = (
                    mev.payload.get("drug_id").and_then(|v| v.as_str()),
                    mev.payload.get("dose_scale").and_then(|v| v.as_f64()),
                ) {
                    if dose == 0.0 {
                        meds_ref.remove(drug);
                    } else {
                        meds_ref.insert(drug.to_string(), dose);
                    }
                }
            }
            EventKind::ClinicalEpisode => {
                if let Some(code) = mev.payload.get("code").and_then(|v| v.as_str()) {
                    let v_pairs: Vec<(&str, i64)> =
                        vac_hist_ref.iter().map(|(c, t)| (c.as_str(), *t)).collect();
                    let raw_sev = mev
                        .payload
                        .get("severity_01")
                        .and_then(|v| v.as_f64())
                        .unwrap_or_else(|| default_severity_for_episode_code(code));
                    let (pathogen, eff_sev) =
                        effective_episode_severity(code, raw_sev, &v_pairs, mev.at_us);
                    if pathogen == EpisodePathogen::Varicella {
                        *vzv_imm_ref = true;
                    }
                    let ev_draw = dated_event_rng(
                        &person.person_id,
                        "clinical_episode",
                        &mev.event_id,
                        0,
                        event_seed,
                    );
                    let imp = classify_clinical_episode(code, eff_sev, ev_draw);
                    if imp.causes_permanent_organ_damage {
                        burdens_ref.add_clamped(&imp.chronic_delta);
                    }
                }
            }
            _ => {}
        }
    };

    // Chronologically drain both manual events and scheduled inpatient events (HAI / discharge)
    // up to `limit_us` (strictly capped at `horizon_us`), stopping immediately if death occurs!
    let mut pm_cursor_us = 0;
    let mut drain_up_to = |limit_us: i64,
                           city_mean: f64,
                           manual_idx_ref: &mut usize,
                           sched_ref: &mut Vec<DatedEvent>,
                           dead_ref: &mut bool,
                           auto_res_active_ref: &mut bool,
                           manual_res_taken_over_ref: &mut bool,
                           manual_pm25_ref: &mut Option<f64>,
                           current_city_ref: &mut &'static crate::environment_exposure::UkCityBaseline,
                           vac_hist_ref: &mut Vec<(String, i64)>,
                           meds_ref: &mut BTreeMap<String, f64>,
                           vzv_imm_ref: &mut bool,
                           burdens_ref: &mut OrganChronicBurdens,
                           out_vec: &mut Vec<DatedEvent>| {
        let cap_us = limit_us.min(horizon_us);
        let mut excess_days = 0.0;
        loop {
            if *dead_ref {
                break;
            }
            let next_m = (*manual_idx_ref < manual_events.len()
                && manual_events[*manual_idx_ref].at_us <= cap_us)
                .then(|| &manual_events[*manual_idx_ref]);
            let next_s_idx = sched_ref
                .iter()
                .enumerate()
                .filter(|(_, e)| e.at_us <= cap_us)
                .min_by(|(_, a), (_, b)| event_key(a).cmp(&event_key(b)))
                .map(|(idx, _)| idx);
            // Charge [cursor, next) to the residence and medications in force BEFORE
            // the handoff. Automatic moves and mortality draws also call this drain.
            if flags.competing_mortality {
                let mut next = next_m.map_or(cap_us, |m| m.at_us);
                if let Some(si) = next_s_idx {
                    next = next.min(sched_ref[si].at_us);
                }
                if next > pm_cursor_us {
                    let dt = (next - pm_cursor_us) as f64 / US_PER_DAY as f64;
                    let dose = if *auto_res_active_ref {
                        integrate_city_pm25_and_excess_over_5(
                            city_mean,
                            current_city_ref.seasonal_amp_ug_m3,
                            origin_doy + pm_cursor_us as f64 / US_PER_DAY as f64,
                            origin_doy + next as f64 / US_PER_DAY as f64,
                        )
                        .1
                    } else {
                        manual_pm25_ref.map_or(0.0, |pm| (pm - 5.0).max(0.0) * dt)
                    };
                    if dose > 0.0 {
                        excess_days += dose;
                        burdens_ref.add_clamped(&pm25_damage(
                            dose / 365.25,
                            med_class_effect(meds_ref, STATIN_DRUG_IDS),
                            med_class_effect(meds_ref, ANTIHYPERTENSIVE_DRUG_IDS),
                        ));
                    }
                    pm_cursor_us = next;
                }
            }
            match (next_m, next_s_idx) {
                (None, None) => break,
                (Some(mev), None) => {
                    absorb_manual(
                        mev,
                        dead_ref,
                        auto_res_active_ref,
                        manual_res_taken_over_ref,
                        manual_pm25_ref,
                        current_city_ref,
                        vac_hist_ref,
                        meds_ref,
                        vzv_imm_ref,
                        burdens_ref,
                        out_vec,
                    );
                    *manual_idx_ref += 1;
                }
                (None, Some(si)) => {
                    let hev = sched_ref.remove(si);
                    if hev.kind == EventKind::ClinicalEpisode {
                        if let Some(code) = hev.payload.get("code").and_then(|v| v.as_str()) {
                            let sev = hev
                                .payload
                                .get("severity_01")
                                .and_then(|v| v.as_f64())
                                .unwrap_or_else(|| default_severity_for_episode_code(code));
                            let ev_draw = dated_event_rng(
                                &person.person_id,
                                "clinical_episode",
                                &hev.event_id,
                                0,
                                event_seed,
                            );
                            let imp = classify_clinical_episode(code, sev, ev_draw);
                            if imp.causes_permanent_organ_damage {
                                burdens_ref.add_clamped(&imp.chronic_delta);
                            }
                        }
                    }
                    out_vec.push(hev);
                }
                (Some(mev), Some(si)) => {
                    if event_key(mev) <= event_key(&sched_ref[si]) {
                        absorb_manual(
                            mev,
                            dead_ref,
                            auto_res_active_ref,
                            manual_res_taken_over_ref,
                            manual_pm25_ref,
                            current_city_ref,
                            vac_hist_ref,
                            meds_ref,
                            vzv_imm_ref,
                            burdens_ref,
                            out_vec,
                        );
                        *manual_idx_ref += 1;
                    } else {
                        let hev = sched_ref.remove(si);
                        if hev.kind == EventKind::ClinicalEpisode {
                            if let Some(code) = hev.payload.get("code").and_then(|v| v.as_str()) {
                                let sev = hev
                                    .payload
                                    .get("severity_01")
                                    .and_then(|v| v.as_f64())
                                    .unwrap_or_else(|| default_severity_for_episode_code(code));
                                let ev_draw = dated_event_rng(
                                    &person.person_id,
                                    "clinical_episode",
                                    &hev.event_id,
                                    0,
                                    event_seed,
                                );
                                let imp = classify_clinical_episode(code, sev, ev_draw);
                                if imp.causes_permanent_organ_damage {
                                    burdens_ref.add_clamped(&imp.chronic_delta);
                                }
                            }
                        }
                        out_vec.push(hev);
                    }
                }
            }
        }
        excess_days
    };

    // Fixed absolute 30-day calendar cells: probabilities and timestamps NEVER depend on horizon_us!
    const CELL_DAYS: f64 = 30.0;
    const CELL_US: i64 = 30 * US_PER_DAY;
    const CELL_DT_YR: f64 = CELL_DAYS / 365.25;
    let mut step_k: u64 = 0;
    let mut last_draw_us = 0;
    let mut excess_since_draw = 0.0;

    while (step_k as i64) * CELL_US <= horizon_us && !dead {
        let cell_start = (step_k as i64) * CELL_US;
        let cell_end = cell_start + CELL_US;

        excess_since_draw += drain_up_to(
            cell_start,
            auto_mean_pm25,
            &mut manual_idx,
            &mut scheduled_hosp,
            &mut dead,
            &mut auto_res_active,
            &mut manual_res_taken_over,
            &mut manual_pm25,
            &mut current_city,
            &mut vac_history,
            &mut active_meds,
            &mut varicella_immune,
            &mut sim_burdens,
            &mut out,
        );
        if dead || cell_start >= horizon_us {
            break;
        }

        // Fixed cell-level parameters strictly as-of cell_start (100% independent of horizon_us!)
        let age_yr = person.baseline_age + ((cell_start as f64) / (US_PER_DAY as f64)) / 365.25;
        let cal_day_start = origin_doy + (cell_start as f64) / (US_PER_DAY as f64);
        let cal_day_mid = cal_day_start + 0.5 * CELL_DAYS;
        let eff_pm25 = if manual_res_taken_over {
            manual_pm25.unwrap_or(5.0)
        } else if auto_res_active {
            dated_city_pm25_at(auto_mean_pm25, current_city.seasonal_amp_ug_m3, cal_day_mid)
        } else {
            manual_pm25.unwrap_or(5.0)
        };
        let winter_mult = winter_seasonality_mult(cal_day_mid.rem_euclid(365.25));
        let v_refs: Vec<(&str, i64)> = vac_history
            .iter()
            .map(|(c, t)| (c.as_str(), *t))
            .collect();
        let flu_ve = longitudinal_vaccine_protection(&v_refs, "influenza", cell_start).protection_fraction_01;
        let vzv_ve = longitudinal_vaccine_protection(&v_refs, "varicella", cell_start).protection_fraction_01;
        let all_cap_ve = crate::immune_history::all_cause_cap_protection(&v_refs, cell_start);

        let statin_eff = med_class_effect(&active_meds, STATIN_DRUG_IDS);
        let bp_eff = med_class_effect(&active_meds, ANTIHYPERTENSIVE_DRUG_IDS);
        let anticoag_eff = med_class_effect(&active_meds, ANTICOAGULANT_DRUG_IDS);

        enum CellAction {
            Move {
                at_us: i64,
                old_id: &'static str,
                next_city: &'static crate::environment_exposure::UkCityBaseline,
                new_pm: f64,
            },
            Episode {
                at_us: i64,
                eid: String,
                code: &'static str,
                sev: f64,
                allow_hosp: bool,
                is_varicella: bool,
            },
            Death {
                at_us: i64,
            },
        }

        let mut actions: Vec<(i64, u8, String, CellAction)> = Vec::new();
        let fixed_ev_us = |offset_frac: f64| -> i64 {
            cell_start + ((offset_frac.clamp(0.05, 0.92) * CELL_DAYS) * (US_PER_DAY as f64)) as i64
        };

        // A. Residential move candidate (fixed 30-day cell probability & exact move_us)
        if flags.environment && !manual_res_taken_over && auto_res_active && step_k > 0 {
            let annual_move_p = if age_yr < 35.0 {
                0.060
            } else if age_yr < 50.0 {
                0.032
            } else {
                0.015
            };
            let p_move = 1.0 - (-annual_move_p * CELL_DT_YR).exp();
            let u_move = dated_event_rng(&person.person_id, "auto_move", &format!("m{step_k}"), 0, event_seed);
            if u_move < p_move {
                let u_dest = dated_event_rng(
                    &person.person_id,
                    "auto_move_dest",
                    &format!("m{step_k}"),
                    1,
                    event_seed,
                );
                let old_id = current_city.id;
                let next_city = pick_move_destination(old_id, u_dest);
                let new_pm =
                    (next_city.annual_mean_pm25_ug_m3 * personal_pm_factor * 1000.0).round() / 1000.0;
                let move_us = cell_start + US_PER_DAY;
                actions.push((
                    move_us,
                    5,
                    format!("auto_res_end_m{step_k}"),
                    CellAction::Move {
                        at_us: move_us,
                        old_id,
                        next_city,
                        new_pm,
                    },
                ));
            }
        }

        // B. Spontaneous ordinary & severe clinical illness candidates (fixed 30-day cell!)
        if flags.illnesses {
            let lam_cold = cold_annual_rate(age_yr) * winter_mult * CELL_DT_YR;
            let p_cold1 = 1.0 - (-lam_cold).exp();
            let u_c1 = dated_event_rng(&person.person_id, "auto_cold", &format!("m{step_k}"), 0, event_seed);
            if u_c1 < p_cold1 {
                let u_off = dated_event_rng(&person.person_id, "auto_cold_off", &format!("m{step_k}"), 1, event_seed);
                let t1 = fixed_ev_us(u_off);
                actions.push((
                    t1,
                    50,
                    format!("auto_cold_m{step_k}_0"),
                    CellAction::Episode {
                        at_us: t1,
                        eid: format!("auto_cold_m{step_k}_0"),
                        code: "common_cold",
                        sev: 0.22 + 0.16 * u_off,
                        allow_hosp: false,
                        is_varicella: false,
                    },
                ));
                let p_cold2 = (lam_cold * 0.35).min(0.25);
                let u_c2 = dated_event_rng(&person.person_id, "auto_cold2", &format!("m{step_k}"), 2, event_seed);
                if u_c2 < p_cold2 {
                    let t2 = fixed_ev_us((u_off * 0.5 + 0.45).min(0.92));
                    actions.push((
                        t2,
                        50,
                        format!("auto_cold_m{step_k}_1"),
                        CellAction::Episode {
                            at_us: t2,
                            eid: format!("auto_cold_m{step_k}_1"),
                            code: "common_cold",
                            sev: 0.20 + 0.15 * u_c2,
                            allow_hosp: false,
                            is_varicella: false,
                        },
                    ));
                }
            }

            let lam_flu = influenza_annual_rate(age_yr) * winter_mult * (1.0 - flu_ve) * CELL_DT_YR;
            let u_flu = dated_event_rng(&person.person_id, "auto_flu", &format!("m{step_k}"), 0, event_seed);
            if u_flu < (1.0 - (-lam_flu).exp()) {
                let u_off = dated_event_rng(&person.person_id, "auto_flu_off", &format!("m{step_k}"), 1, event_seed);
                let tf = fixed_ev_us(u_off);
                actions.push((
                    tf,
                    50,
                    format!("auto_flu_m{step_k}"),
                    CellAction::Episode {
                        at_us: tf,
                        eid: format!("auto_flu_m{step_k}"),
                        code: "seasonal_influenza_uncomplicated",
                        sev: 0.38 + 0.25 * u_off,
                        allow_hosp: false,
                        is_varicella: false,
                    },
                ));
            }

            if !varicella_immune {
                let lam_vzv = adult_varicella_annual_rate() * (1.0 - vzv_ve) * CELL_DT_YR;
                let u_vzv = dated_event_rng(&person.person_id, "auto_vzv", &format!("m{step_k}"), 0, event_seed);
                if u_vzv < (1.0 - (-lam_vzv).exp()) {
                    let u_pneu = dated_event_rng(&person.person_id, "auto_vzv_pneu", &format!("m{step_k}"), 1, event_seed);
                    let (code, sev, hosp) = if u_pneu < 0.14 {
                        ("varicella_adult_pneumonia", 0.72, true)
                    } else {
                        ("varicella_adult", 0.42, false)
                    };
                    let tv = fixed_ev_us(0.35 + 0.4 * u_pneu);
                    actions.push((
                        tv,
                        50,
                        format!("auto_vzv_m{step_k}"),
                        CellAction::Episode {
                            at_us: tv,
                            eid: format!("auto_vzv_m{step_k}"),
                            code,
                            sev,
                            allow_hosp: hosp,
                            is_varicella: true,
                        },
                    ));
                }
            }

            let lam_cap = cap_annual_rate(age_yr, eff_pm25, is_male)
                * winter_mult
                * (1.0 - all_cap_ve)
                * frailty_mult
                * CELL_DT_YR;
            let u_cap = dated_event_rng(&person.person_id, "auto_cap", &format!("m{step_k}"), 0, event_seed);
            if u_cap < (1.0 - (-lam_cap).exp()) {
                let u_sev = dated_event_rng(&person.person_id, "auto_cap_sev", &format!("m{step_k}"), 1, event_seed);
                let sev = (0.30 + 0.55 * u_sev + if age_yr >= 65.0 { 0.12 } else { 0.0 }).min(0.95);
                let code = if sev >= 0.45 {
                    "pneumonia_severe"
                } else {
                    "pneumonia"
                };
                let tc = fixed_ev_us(0.2 + 0.6 * u_sev);
                actions.push((
                    tc,
                    50,
                    format!("auto_cap_m{step_k}"),
                    CellAction::Episode {
                        at_us: tc,
                        eid: format!("auto_cap_m{step_k}"),
                        code,
                        sev,
                        allow_hosp: sev >= 0.45,
                        is_varicella: false,
                    },
                ));
            }

            let cvd_med_mult = (1.0 - 0.25 * statin_eff) * (1.0 - 0.20 * bp_eff);
            let lam_mi = mi_annual_rate(age_yr, eff_pm25, is_male) * cvd_med_mult * frailty_mult * CELL_DT_YR;
            let u_mi = dated_event_rng(&person.person_id, "auto_mi", &format!("m{step_k}"), 0, event_seed);
            if u_mi < (1.0 - (-lam_mi).exp()) {
                let u_sev = dated_event_rng(&person.person_id, "auto_mi_sev", &format!("m{step_k}"), 1, event_seed);
                let tm = fixed_ev_us(0.15 + 0.65 * u_sev);
                actions.push((
                    tm,
                    50,
                    format!("auto_mi_m{step_k}"),
                    CellAction::Episode {
                        at_us: tm,
                        eid: format!("auto_mi_m{step_k}"),
                        code: "myocardial_infarction",
                        sev: 0.55 + 0.38 * u_sev,
                        allow_hosp: true,
                        is_varicella: false,
                    },
                ));
            }

            let stroke_med_mult = (1.0 - 0.27 * bp_eff) * (1.0 - 0.25 * anticoag_eff);
            let lam_str = stroke_annual_rate(age_yr, eff_pm25, is_male) * stroke_med_mult * frailty_mult * CELL_DT_YR;
            let u_str = dated_event_rng(&person.person_id, "auto_stroke", &format!("m{step_k}"), 0, event_seed);
            if u_str < (1.0 - (-lam_str).exp()) {
                let u_sev = dated_event_rng(&person.person_id, "auto_stroke_sev", &format!("m{step_k}"), 1, event_seed);
                let ts = fixed_ev_us(0.25 + 0.55 * u_sev);
                actions.push((
                    ts,
                    50,
                    format!("auto_stroke_m{step_k}"),
                    CellAction::Episode {
                        at_us: ts,
                        eid: format!("auto_stroke_m{step_k}"),
                        code: "ischemic_stroke",
                        sev: 0.55 + 0.38 * u_sev,
                        allow_hosp: true,
                        is_varicella: false,
                    },
                ));
            }
        }

        // C. Competing-risk mortality candidate at fixed cell midpoint (evaluated strictly as-of
        //    death_us using unified manual + prior-generated organ burdens, NEVER later events!)
        if flags.competing_mortality {
            let death_us = cell_start + (15 * US_PER_DAY);
            actions.push((
                death_us,
                0,
                format!("auto_death_m{step_k}"),
                CellAction::Death { at_us: death_us },
            ));
        }

        // Sort candidate actions chronologically within this fixed 30-day cell
        actions.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)).then_with(|| a.2.cmp(&b.2)));

        let mut hit_horizon = false;
        for (act_us, _, _, act) in actions {
            if act_us > horizon_us {
                hit_horizon = true;
                break;
            }
            excess_since_draw += drain_up_to(
                act_us,
                auto_mean_pm25,
                &mut manual_idx,
                &mut scheduled_hosp,
                &mut dead,
                &mut auto_res_active,
                &mut manual_res_taken_over,
                &mut manual_pm25,
                &mut current_city,
                &mut vac_history,
                &mut active_meds,
                &mut varicella_immune,
                &mut sim_burdens,
                &mut out,
            );
            if dead {
                break;
            }

            match act {
                CellAction::Move {
                    at_us,
                    old_id,
                    next_city,
                    new_pm,
                } => {
                    if !manual_res_taken_over && auto_res_active {
                        out.push(mk(
                            format!("auto_res_end_m{step_k}"),
                            at_us,
                            EventKind::ResidenceIntervalEnd,
                            json!({ "location_id": old_id }),
                            "defra_aurn_builtin_v1",
                            EvidenceGrade::Illustrative,
                        ));
                        out.push(mk(
                            format!("auto_res_start_m{step_k}"),
                            at_us,
                            EventKind::ResidenceIntervalStart,
                            json!({
                                "location_id": next_city.id,
                                "ambient_pm25_ug_m3": new_pm,
                            }),
                            "defra_aurn_builtin_v1",
                            EvidenceGrade::Illustrative,
                        ));
                        current_city = next_city;
                        auto_mean_pm25 = new_pm;
                    }
                }
                CellAction::Episode {
                    at_us,
                    eid,
                    code,
                    sev,
                    allow_hosp,
                    is_varicella,
                } => {
                    if is_varicella && varicella_immune {
                        continue;
                    }
                    if is_varicella {
                        varicella_immune = true;
                    }
                    let sev_r = (sev.clamp(0.05, 0.98) * 1000.0).round() / 1000.0;
                    out.push(mk(
                        eid.clone(),
                        at_us,
                        EventKind::ClinicalEpisode,
                        json!({ "code": code, "severity_01": sev_r }),
                        "auto_lifecourse_v1",
                        EvidenceGrade::Simulated,
                    ));
                    let v_now: Vec<(&str, i64)> = vac_history
                        .iter()
                        .map(|(c, t)| (c.as_str(), *t))
                        .collect();
                    let (_, eff_sev) = effective_episode_severity(code, sev_r, &v_now, at_us);
                    let ev_draw = dated_event_rng(
                        &person.person_id,
                        "clinical_episode",
                        &eid,
                        0,
                        event_seed,
                    );
                    let imp = classify_clinical_episode(code, eff_sev, ev_draw);
                    if imp.causes_permanent_organ_damage {
                        sim_burdens.add_clamped(&imp.chronic_delta);
                    }
                    if allow_hosp && flags.hospital_journeys {
                        let age_at_ev =
                            person.baseline_age + ((at_us as f64) / (US_PER_DAY as f64)) / 365.25;
                        if let Some(j) = simulate_inpatient_journey(
                            &person.person_id,
                            &eid,
                            code,
                            eff_sev,
                            age_at_ev,
                            at_us,
                            event_seed,
                        ) {
                            out.push(mk(
                                format!("auto_hosp_admit_{eid}"),
                                at_us,
                                EventKind::CareSettingInterval,
                                json!({
                                    "setting": "adult_acute_inpatient",
                                    "facility_id": format!("nhs_acute_{}", current_city.id),
                                }),
                                "auto_hospital_v1",
                                EvidenceGrade::Simulated,
                            ));
                            // Schedule HAI (strictly >= admit + 3d, >2 device days, NEVER clamped!)
                            // and discharge in chronological queue so death or horizon cleanly censors them!
                            if let Some(hai_us) = j.planned_hai_onset_at_us {
                                if j.planned_clabsi {
                                    let hai_code = match j.planned_hai_organism.as_deref() {
                                        Some("MRSA") => "hai_mrsa_bacteremia",
                                        Some("MSSA") => "hai_mssa_bacteremia",
                                        _ => "hai_clabsi",
                                    };
                                    scheduled_hosp.push(mk(
                                        format!("auto_hai_clabsi_{eid}"),
                                        hai_us,
                                        EventKind::ClinicalEpisode,
                                        json!({ "code": hai_code, "severity_01": 0.72 }),
                                        "auto_hospital_v1",
                                        EvidenceGrade::Simulated,
                                    ));
                                } else if j.planned_cauti {
                                    scheduled_hosp.push(mk(
                                        format!("auto_hai_cauti_{eid}"),
                                        hai_us,
                                        EventKind::ClinicalEpisode,
                                        json!({ "code": "hai_cauti_complicated", "severity_01": 0.55 }),
                                        "auto_hospital_v1",
                                        EvidenceGrade::Simulated,
                                    ));
                                }
                            }
                            scheduled_hosp.push(mk(
                                format!("auto_hosp_disch_{eid}"),
                                j.planned_discharge_at_us,
                                EventKind::CareSettingInterval,
                                json!({ "setting": "community" }),
                                "auto_hospital_v1",
                                EvidenceGrade::Simulated,
                            ));
                        }
                    }
                }
                CellAction::Death { at_us } => {
                    let sex_gomp = if is_male { 1.38 } else { 1.0 };
                    let base_haz_yr = 0.00028 * sex_gomp * (0.088 * (age_yr - 25.0).max(0.0)).exp();
                    // Unified as-of organ burdens across ALL injured organs (manual AND generated!)
                    let burden_mult = 1.0
                        + 2.2 * sim_burdens.lung
                        + 2.8 * sim_burdens.heart
                        + 2.0 * sim_burdens.vascular
                        + 2.4 * sim_burdens.brain
                        + 2.0 * sim_burdens.kidney
                        + 2.0 * sim_burdens.liver;
                    // Time-weighted positive excess since the previous hazard draw
                    // (15 days at entry, then 30). Never include a future residence.
                    let days = (at_us - last_draw_us) as f64 / US_PER_DAY as f64;
                    let pm_mult = 1.0 + 0.012 * (excess_since_draw / days);
                    last_draw_us = at_us;
                    excess_since_draw = 0.0;
                    let med_mort_mult = (1.0 - 0.14 * statin_eff) * (1.0 - 0.15 * bp_eff);
                    let lam_mort =
                        base_haz_yr * burden_mult * pm_mult * med_mort_mult * frailty_mult * CELL_DT_YR;
                    let u_mort = dated_event_rng(&person.person_id, "auto_mort", &format!("m{step_k}"), 0, event_seed);
                    if u_mort < (1.0 - (-lam_mort).exp()) {
                        let u_cause = dated_event_rng(
                            &person.person_id,
                            "auto_mort_cause",
                            &format!("m{step_k}"),
                            1,
                            event_seed,
                        );
                        let cv_acc = sim_burdens.heart + sim_burdens.vascular;
                        let cause = if u_cause < 0.28 + 0.20 * cv_acc {
                            "cardiovascular"
                        } else if u_cause < 0.58 {
                            "malignant_neoplasm"
                        } else if u_cause < 0.72 + 0.15 * sim_burdens.lung {
                            "respiratory_copd_pneumonia"
                        } else if u_cause < 0.84 + 0.10 * sim_burdens.brain {
                            "cerebrovascular_stroke"
                        } else {
                            "senescent_frailty_other"
                        };
                        out.push(mk(
                            format!("auto_death_m{step_k}"),
                            at_us,
                            EventKind::Death,
                            json!({ "cause": cause }),
                            "auto_lifecourse_v1",
                            EvidenceGrade::Simulated,
                        ));
                        dead = true;
                        break;
                    }
                }
            }
        }

        // Drain any remaining manual / scheduled hospital events in this cell up to min(cell_end - 1, horizon_us)
        if !dead {
            let drain_end = if hit_horizon {
                horizon_us
            } else {
                (cell_end - 1).min(horizon_us)
            };
            excess_since_draw += drain_up_to(
                drain_end,
                auto_mean_pm25,
                &mut manual_idx,
                &mut scheduled_hosp,
                &mut dead,
                &mut auto_res_active,
                &mut manual_res_taken_over,
                &mut manual_pm25,
                &mut current_city,
                &mut vac_history,
                &mut active_meds,
                &mut varicella_immune,
                &mut sim_burdens,
                &mut out,
            );
        }
        if hit_horizon || dead {
            break;
        }

        step_k += 1;
    }

    // Final exact as-of drain at `horizon_us` in case any scheduled hospital event or manual handoff
    // sits exactly on `horizon_us`
    if !dead {
        drain_up_to(
            horizon_us,
            auto_mean_pm25,
            &mut manual_idx,
            &mut scheduled_hosp,
            &mut dead,
            &mut auto_res_active,
            &mut manual_res_taken_over,
            &mut manual_pm25,
            &mut current_city,
            &mut vac_history,
            &mut active_meds,
            &mut varicella_immune,
            &mut sim_burdens,
            &mut out,
        );
    }

    out
}

fn terminal_at_us(state: &ModelState) -> Option<i64> {
    match state.follow_up_outcome {
        FollowUpOutcome::ObservedDeath { at_us, .. } => Some(at_us),
        FollowUpOutcome::Censored {
            at_us,
            reason: CensorReason::LostToFollowUp,
        } => Some(at_us),
        _ => None,
    }
}

/// Pure, atomic, fail-closed longitudinal replay engine.
/// Validates ALL inputs before touching any state; never returns partial results on error.
pub fn replay_longitudinal(req: &LongitudinalReplayRequest) -> Result<Value, String> {
    req.person.validate()?;
    if req.checkpoint_v3.is_some() && req.legacy_checkpoint.is_some() {
        return Err("cannot supply both checkpoint_v3 and legacy_checkpoint".into());
    }

    let horizon_us = resolve_time_us(
        req.horizon_us,
        req.horizon_seconds,
        req.horizon_minutes,
        req.horizon_days,
    )?;

    for evidence in &req.evidence_records {
        if [
            &evidence.endpoint,
            &evidence.population,
            &evidence.time_origin,
            &evidence.window,
            &evidence.statistic,
            &evidence.unit,
            &evidence.source,
            &evidence.uncertainty,
            &evidence.acceptance_rule,
        ]
        .iter()
        .any(|x| x.trim().is_empty())
        {
            return Err("incomplete evidence record".into());
        }
    }

    let mode = EngineMode::V3_2;
    let auto_flags = AutoPopulateFlags::from_replay(req);
    let caller_sorted = validate_and_sort_events(&req.person, &req.events)?;

    let (state, pending) = if let Some(cp) = &req.checkpoint_v3 {
        let (anchor, cp_mode) = cp.verified_anchor(&req.person)?;
        if horizon_us < cp.as_of_us {
            return Err("horizon precedes checkpoint; scrub from an earlier snapshot".into());
        }

        // Step 1: Validate caller-supplied events (suffix-only, full canonical ledger, or full
        // manual ledger when auto_flags.any()) BEFORE automatic generation!
        let prefix: BTreeMap<&str, &DatedEvent> = cp
            .consumed_events
            .iter()
            .map(|e| (e.event_id.as_str(), e))
            .collect();
        let total_prefix = prefix.len();
        let manual_prefix = cp
            .consumed_events
            .iter()
            .filter(|e| !is_auto_lifecourse_source(&e.source))
            .count();
        let cp_term_us = terminal_at_us(cp);

        let mut seen_total = 0usize;
        let mut seen_manual = 0usize;
        for ev in &caller_sorted {
            if let Some(prev) = prefix.get(ev.event_id.as_str()) {
                if *prev != ev {
                    return Err(
                        "checkpoint_v3 prefix_digest_sha256 mismatch: conflicting event ID".into(),
                    );
                }
                seen_total += 1;
                if !is_auto_lifecourse_source(&ev.source) {
                    seen_manual += 1;
                }
            } else if !ev.kind.is_read_only() {
                let is_post_term = cp_term_us.is_some_and(|t| ev.at_us > t);
                if !is_post_term
                    && (ev.at_us < cp.as_of_us
                        || cp
                            .consumed_events
                            .last()
                            .is_some_and(|last| event_key(ev) <= event_key(last)))
                {
                    return Err("backdated event requires replay from an earlier snapshot".into());
                }
            }
        }
        let valid_full_manual =
            auto_flags.any() && seen_manual == manual_prefix && seen_total == seen_manual;
        if seen_total != 0 && seen_total != total_prefix && !valid_full_manual {
            return Err("partial consumed prefix resubmitted".into());
        }

        // Step 2: Generate automatic history and verify its prefix independently against cp's auto subset
        let mut combined = caller_sorted;
        if auto_flags.any() {
            let mut manual_all: Vec<DatedEvent> = Vec::new();
            let mut manual_ids: BTreeSet<String> = BTreeSet::new();
            for ev in &cp.consumed_events {
                if !is_auto_lifecourse_source(&ev.source) && manual_ids.insert(ev.event_id.clone()) {
                    manual_all.push(ev.clone());
                }
            }
            for ev in &combined {
                if !is_auto_lifecourse_source(&ev.source) && manual_ids.insert(ev.event_id.clone()) {
                    manual_all.push(ev.clone());
                }
            }
            manual_all.sort_by(|a, b| event_key(a).cmp(&event_key(b)));

            let generated = generate_spontaneous_lifecourse_events(
                &req.person,
                &manual_all,
                horizon_us,
                auto_flags,
            );
            let mut seen_auto_ids: BTreeSet<String> = BTreeSet::new();
            let mut existing_ids: BTreeSet<String> =
                combined.iter().map(|e| e.event_id.clone()).collect();
            for g in generated {
                if let Some(prev) = prefix.get(g.event_id.as_str()) {
                    if *prev != &g {
                        return Err(
                            "checkpoint_v3 prefix_digest_sha256 mismatch: conflicting event ID"
                                .into(),
                        );
                    }
                    seen_auto_ids.insert(g.event_id.clone());
                } else {
                    let is_post_term = cp_term_us.is_some_and(|t| g.at_us > t);
                    if !is_post_term
                        && (g.at_us < cp.as_of_us
                            || cp
                                .consumed_events
                                .last()
                                .is_some_and(|last| event_key(&g) <= event_key(last)))
                    {
                        return Err(
                            "backdated event requires replay from an earlier snapshot".into()
                        );
                    }
                    if existing_ids.insert(g.event_id.clone()) {
                        combined.push(g);
                    }
                }
            }
            // Verify every previously consumed automatic event is accounted for in regenerated history
            for ev in &cp.consumed_events {
                if is_auto_lifecourse_source(&ev.source) && !seen_auto_ids.contains(&ev.event_id) {
                    return Err(
                        "checkpoint_v3 prefix_digest_sha256 mismatch: automatic prefix diverged"
                            .into(),
                    );
                }
            }
            combined.sort_by(|a, b| event_key(a).cmp(&event_key(b)));
        }

        // Step 3: Retain strictly post-checkpoint suffix events (never apply a consumed ID twice)
        combined.retain(|ev| {
            !prefix.contains_key(ev.event_id.as_str())
                && (ev.at_us >= cp.as_of_us || cp_term_us.is_some_and(|t| ev.at_us > t))
        });

        let upgraded_anchor = if cp_mode == EngineMode::V3_1 {
            // Seamlessly upgrade verified prior-build v3.1 ledger onto v3.2 disease-specific engine
            let origin = match cp.module_states.legacy_living_checkpoint.as_ref() {
                Some(l) => migrate_legacy_checkpoint_with_mode(&req.person, l, EngineMode::V3_2)?,
                None => init_fresh_state_with_mode(&req.person, EngineMode::V3_2),
            };
            let boundary = cp
                .consumed_events
                .last()
                .map_or(origin.as_of_us, |ev| ev.at_us);
            apply_events(
                &req.person,
                origin,
                &cp.consumed_events,
                boundary,
                false,
                EngineMode::V3_2,
            )?
            .state
        } else {
            anchor
        };
        (upgraded_anchor, combined)
    } else {
        let mut combined = caller_sorted;
        if auto_flags.any() {
            let mut manual_all: Vec<DatedEvent> = combined
                .iter()
                .filter(|e| !is_auto_lifecourse_source(&e.source))
                .cloned()
                .collect();
            manual_all.sort_by(|a, b| event_key(a).cmp(&event_key(b)));
            let generated = generate_spontaneous_lifecourse_events(
                &req.person,
                &manual_all,
                horizon_us,
                auto_flags,
            );
            let mut existing_ids: BTreeSet<String> =
                combined.iter().map(|e| e.event_id.clone()).collect();
            for g in generated {
                if existing_ids.insert(g.event_id.clone()) {
                    combined.push(g);
                }
            }
            combined.sort_by(|a, b| event_key(a).cmp(&event_key(b)));
        }
        let init_state = if let Some(raw) = &req.legacy_checkpoint {
            let legacy = parse_legacy_checkpoint_value(raw)?;
            let migrated = migrate_legacy_checkpoint_with_mode(&req.person, &legacy, mode)?;
            if horizon_us < migrated.as_of_us || combined.iter().any(|e| e.at_us < migrated.as_of_us)
            {
                return Err("horizon or event precedes legacy checkpoint".into());
            }
            migrated
        } else {
            init_fresh_state_with_mode(&req.person, mode)
        };
        (init_state, combined)
    };

    let result = apply_events(&req.person, state, &pending, horizon_us, true, mode)?;
    Ok(json!({
        "schema": LONGITUDINAL_SCHEMA_V3,
        "code_data_version": result.state.code_data_version,
        "horizon_us": horizon_us,
        "state": result.state,
        "applied_event_ids": result.applied,
        "suppressed_post_terminal_events": result.suppressed,
        "future_events_ignored_count": pending.iter().filter(|ev| ev.at_us > horizon_us).count(),
        "observations": result.observations,
        "clinical_observations": result.clinical_observations,
        "evidence_records": req.evidence_records,
    }))
}

struct Applied {
    clinical_observations: Vec<Value>,
    state: ModelState,
    observations: Vec<Observation>,
    applied: Vec<String>,
    suppressed: Vec<Value>,
}

fn terminal(state: &ModelState) -> bool {
    !matches!(
        state.follow_up_outcome,
        FollowUpOutcome::Censored {
            reason: CensorReason::AdministrativeCutoff,
            ..
        }
    )
}

fn finish_at(state: &mut ModelState, at_us: i64, origin_doy: f64, mode: EngineMode) {
    if !terminal(state) {
        advance_continuous(state, at_us, origin_doy, mode);
        state.follow_up_outcome = FollowUpOutcome::Censored {
            at_us,
            reason: CensorReason::AdministrativeCutoff,
        };
    } else if mode == EngineMode::V3_2 {
        recompute_dynamic_organ_states(state);
    }
}

fn apply_events(
    person: &Person,
    mut state: ModelState,
    sorted: &[DatedEvent],
    horizon_us: i64,
    emit: bool,
    mode: EngineMode,
) -> Result<Applied, String> {
    let mut observations = Vec::new();
    let mut applied = Vec::new();
    let mut suppressed = Vec::new();
    let mut clinical_observations = Vec::new();
    let mut pending_admit_episode_ids: BTreeSet<String> = BTreeSet::new();
    let origin = person
        .calendar_origin_iso
        .as_deref()
        .map(calendar_day)
        .transpose()?;
    let origin_doy = calendar_day_of_year(person.calendar_origin_iso.as_deref());
    let snapshot = person
        .environment_snapshot_id
        .as_deref()
        .unwrap_or("ambient_v1");
    let mut residence = state
        .active_primary_residence
        .as_ref()
        .map(|r| (r.location_id.as_str(), r.source.as_str()));
    for ev in sorted {
        if terminal(&state) {
            break;
        }
        match ev.kind {
            EventKind::Death | EventKind::LossToFollowUp => break,
            EventKind::ResidenceIntervalStart => {
                if let Some((_, prev_src)) = residence {
                    if !(mode == EngineMode::V3_2
                        && ev.at_us > horizon_us
                        && prev_src == "defra_aurn_builtin_v1"
                        && ev.source != "defra_aurn_builtin_v1")
                    {
                        return Err("overlapping primary residence".into());
                    }
                }
                residence = ev
                    .payload["location_id"]
                    .as_str()
                    .map(|id| (id, ev.source.as_str()));
            }
            EventKind::ResidenceIntervalEnd => {
                if residence.map(|(id, _)| id) != ev.payload["location_id"].as_str() {
                    return Err("residence end does not match active residence".into());
                }
                residence = None;
            }
            _ => {}
        }
    }

    for (i, ev) in sorted.iter().enumerate() {
        if ev.at_us > horizon_us {
            break;
        }
        if terminal(&state) {
            suppressed.push(json!({
                "event_id": ev.event_id, "at_us": ev.at_us, "kind": ev.kind,
                "reason": if matches!(state.follow_up_outcome, FollowUpOutcome::ObservedDeath {..}) {
                    "post_mortem_event_suppressed"
                } else { "post_loss_to_follow_up_suppressed" },
            }));
            continue;
        }
        if ev.kind.is_read_only() {
            // Diagnostic observations are links, not a second insult. Look
            // only in the consumed prefix, including restored checkpoints.
            if let Some(kind) = ev.payload.get("observation_kind") {
                let onset = ev.payload["onset_event_id"].as_str().map(|id| {
                    state.consumed_events.iter().find(|past|
                        past.event_id == id && past.at_us <= ev.at_us &&
                        past.kind == EventKind::ClinicalEpisode)
                        .ok_or("observation references an absent or future clinical onset")
                }).transpose()?;
                if emit {
                    clinical_observations.push(json!({
                        "person_id": ev.person_id, "event_id": ev.event_id, "kind": kind,
                        "observed_at_us": ev.at_us, "onset_at_us": onset.map(|e| e.at_us),
                        "onset_event_id": onset.map(|e| &e.event_id),
                        "code": onset.map(|e| &e.payload["code"]).unwrap_or(&ev.payload["code"]),
                        "source": ev.source, "evidence_grade": ev.evidence_grade,
                    }));
                }
            }
            if emit {
                let mut sample = state.clone();
                advance_continuous(&mut sample, ev.at_us, origin_doy, mode);
                observations.extend(make_snapshot_observations(&sample));
            }
            continue;
        }
        advance_continuous(&mut state, ev.at_us, origin_doy, mode);

        // Apply state-changing event exactly once
        match ev.kind {
            EventKind::ResidenceIntervalStart => {
                let loc = ev.payload["location_id"]
                    .as_str()
                    .ok_or_else(|| format!("event '{}' requires payload.location_id", ev.event_id))?
                    .to_string();
                let pm25 = match ev.payload.get("ambient_pm25_ug_m3") {
                    None | Some(Value::Null) => None,
                    Some(v) => {
                        let x = v.as_f64().ok_or_else(|| {
                            format!(
                                "event '{}' ambient_pm25_ug_m3 must be number or null",
                                ev.event_id
                            )
                        })?;
                        if !x.is_finite() || !(0.0..=1000.0).contains(&x) {
                            return Err(format!(
                                "event '{}' ambient_pm25_ug_m3 ({x}) out of valid 0..=1000 range",
                                ev.event_id
                            ));
                        }
                        Some(x)
                    }
                };
                let day = origin.unwrap_or(0) + ev.at_us / US_PER_DAY;
                let context = serde_json::to_string(&(snapshot, origin.is_some(), &loc))
                    .expect("serializable context");
                let cal_draw = calendar_context_rng(&context, day, state.env_seed, 0);
                state.random_counters.calendar_context_draws += 1;
                state.module_states.last_calendar_context_draw = Some(cal_draw);
                if mode == EngineMode::V3_2 {
                    if state.module_states.initial_uk_city_id.is_none() {
                        if let Some(c) = lookup_uk_city(&loc) {
                            state.module_states.initial_uk_city_id = Some(c.id.to_string());
                            if ev.source == "defra_aurn_builtin_v1" {
                                state.module_states.pre_entry_pm25_ug_m3_years =
                                    ((c.annual_mean_pm25_ug_m3 * state.baseline_age) * 1000.0)
                                        .round()
                                        / 1000.0;
                            }
                        }
                    }
                    if let Some(prev) = state.module_states.last_residence_location_id.as_deref() {
                        if prev != loc.as_str() && ev.at_us > 0 {
                            state.module_states.residential_moves_count += 1;
                        }
                    }
                    state.module_states.last_residence_location_id = Some(loc.clone());
                }
                state.active_primary_residence = Some(ResidenceState {
                    location_id: loc,
                    started_at_us: ev.at_us,
                    ambient_pm25_ug_m3: pm25,
                    source: ev.source.clone(),
                });
            }
            EventKind::ResidenceIntervalEnd => {
                state.active_primary_residence = None;
            }
            EventKind::TravelContext => {
                let dest = ev.payload["destination_id"]
                    .as_str()
                    .ok_or_else(|| {
                        format!("event '{}' requires payload.destination_id", ev.event_id)
                    })?
                    .to_string();
                let dur = ev.payload["duration_days"].as_f64().ok_or_else(|| {
                    format!(
                        "event '{}' requires finite payload.duration_days",
                        ev.event_id
                    )
                })?;
                if !dur.is_finite() || !(0.0..=3650.0).contains(&dur) {
                    return Err(format!(
                        "event '{}' invalid travel duration_days {dur}",
                        ev.event_id
                    ));
                }
                state.travel_contexts.push(TravelState {
                    event_id: ev.event_id.clone(),
                    destination_id: dest,
                    at_us: ev.at_us,
                    duration_days: dur,
                });
            }
            EventKind::CareSettingInterval => {
                let setting = ev.payload["setting"]
                    .as_str()
                    .ok_or_else(|| format!("event '{}' requires payload.setting", ev.event_id))?
                    .to_string();
                let facility_id = ev
                    .payload
                    .get("facility_id")
                    .and_then(|v| v.as_str())
                    .map(|s| s.to_string());
                if setting == "community" || setting == "discharged" {
                    state.active_care_setting = None;
                } else {
                    state.active_care_setting = Some(CareSettingState {
                        setting: setting.clone(),
                        facility_id,
                        started_at_us: ev.at_us,
                    });
                    if mode == EngineMode::V3_2 && ev.source == "auto_hospital_v1" {
                        if let Some(eid) = ev.event_id.strip_prefix("auto_hosp_admit_") {
                            pending_admit_episode_ids.insert(eid.to_string());
                        }
                    }
                }
                if mode == EngineMode::V3_2 {
                    recompute_dynamic_organ_states(&mut state);
                }
            }
            EventKind::Vaccination => {
                let cat = ev.payload["vaccine_category"]
                    .as_str()
                    .ok_or_else(|| {
                        format!("event '{}' requires payload.vaccine_category", ev.event_id)
                    })?
                    .to_string();
                state.module_states.vaccination_history_status = "documented".into();
                state
                    .module_states
                    .recorded_vaccinations
                    .push(RecordedVaccination {
                        event_id: ev.event_id.clone(),
                        vaccine_category: cat,
                        at_us: ev.at_us,
                        source: ev.source.clone(),
                    });
                if mode == EngineMode::V3_2 {
                    recompute_dynamic_organ_states(&mut state);
                }
            }
            EventKind::MedicationChange => {
                let drug_id = ev.payload["drug_id"]
                    .as_str()
                    .ok_or_else(|| format!("event '{}' requires payload.drug_id", ev.event_id))?
                    .to_string();
                let dose = ev.payload["dose_scale"].as_f64().ok_or_else(|| {
                    format!("event '{}' requires finite payload.dose_scale", ev.event_id)
                })?;
                if !dose.is_finite() || !(0.0..=10.0).contains(&dose) {
                    return Err(format!("event '{}' invalid dose_scale {dose}", ev.event_id));
                }
                if dose == 0.0 {
                    state.module_states.active_medications.remove(&drug_id);
                } else {
                    state.module_states.active_medications.insert(drug_id, dose);
                }
                if mode == EngineMode::V3_2 {
                    recompute_dynamic_organ_states(&mut state);
                }
            }
            EventKind::InterventionBranch => {
                let label = ev.payload["label"]
                    .as_str()
                    .ok_or_else(|| format!("event '{}' requires payload.label", ev.event_id))?
                    .to_string();
                if mode == EngineMode::V3_2 && label == "auto_prior_childhood_varicella_immune" {
                    state.module_states.childhood_history_status = ChildhoodHistoryStatus::Historical;
                    state.module_states.childhood_varicella_immune = true;
                }
                state.module_states.intervention_branches.push(label);
            }
            EventKind::ClinicalEpisode => {
                let code = ev.payload["code"]
                    .as_str()
                    .ok_or_else(|| format!("event '{}' requires payload.code", ev.event_id))?
                    .to_string();
                let ev_draw = dated_event_rng(
                    &state.person_id,
                    "clinical_episode",
                    &ev.event_id,
                    0,
                    state.event_seed,
                );
                state.random_counters.dated_event_draws += 1;
                state.module_states.prior_illness_history_status = "documented".into();

                if mode == EngineMode::V3_1 {
                    let sev = ev
                        .payload
                        .get("severity_01")
                        .and_then(|v| v.as_f64())
                        .unwrap_or(0.25);
                    if !sev.is_finite() || !(0.0..=1.0).contains(&sev) {
                        return Err(format!("event '{}' invalid severity_01 {sev}", ev.event_id));
                    }
                    let delta_burden =
                        ((sev * 0.08 * (0.75 + 0.50 * ev_draw)).clamp(0.0, 0.25) * 1e12).round()
                            / 1e12;
                    state.module_states.irreversible_organ_burden_01 =
                        (((state.module_states.irreversible_organ_burden_01 + delta_burden)
                            .clamp(0.0, 1.0))
                            * 1e12)
                            .round()
                            / 1e12;
                    state.module_states.recorded_episodes.push(RecordedEpisode {
                        event_id: ev.event_id.clone(),
                        code,
                        at_us: ev.at_us,
                        severity_01: sev,
                        event_draw_u01: ev_draw,
                        source: ev.source.clone(),
                        causes_permanent_organ_damage: false,
                        acute_peak_burden_01: 0.0,
                        recovery_duration_days: 0.0,
                        classification: String::new(),
                    });
                } else {
                    let sev = ev
                        .payload
                        .get("severity_01")
                        .and_then(|v| v.as_f64())
                        .unwrap_or_else(|| default_severity_for_episode_code(&code));
                    if !sev.is_finite() || !(0.0..=1.0).contains(&sev) {
                        return Err(format!("event '{}' invalid severity_01 {sev}", ev.event_id));
                    }
                    let v_pairs: Vec<(&str, i64)> = state
                        .module_states
                        .recorded_vaccinations
                        .iter()
                        .map(|v| (v.vaccine_category.as_str(), v.at_us))
                        .collect();
                    let (pathogen, eff_sev) =
                        effective_episode_severity(&code, sev, &v_pairs, ev.at_us);
                    if pathogen == EpisodePathogen::Varicella {
                        let code_low = code.trim().to_ascii_lowercase();
                        if code_low.contains("child") {
                            state.module_states.childhood_varicella_immune = true;
                        } else {
                            state.module_states.adult_varicella_immune = true;
                        }
                    }
                    let impact = classify_clinical_episode(&code, eff_sev, ev_draw);
                    if impact.causes_permanent_organ_damage {
                        state.module_states.organ_burdens.add_clamped(&impact.chronic_delta);
                    }
                    if pending_admit_episode_ids.remove(&ev.event_id) {
                        if let Some(mut j) = simulate_inpatient_journey(
                            &state.person_id,
                            &ev.event_id,
                            &code,
                            eff_sev,
                            state.current_age_years,
                            ev.at_us,
                            state.event_seed,
                        ) {
                            update_inpatient_journey_observed(&mut j, state.as_of_us, None);
                            state.module_states.inpatient_journeys.push(j);
                        }
                    }
                    state.module_states.recorded_episodes.push(RecordedEpisode {
                        event_id: ev.event_id.clone(),
                        code,
                        at_us: ev.at_us,
                        severity_01: sev,
                        event_draw_u01: ev_draw,
                        source: ev.source.clone(),
                        causes_permanent_organ_damage: impact.causes_permanent_organ_damage,
                        acute_peak_burden_01: impact.acute_peak_burden_01,
                        recovery_duration_days: impact.recovery_duration_days,
                        classification: impact.classification.to_string(),
                    });
                    recompute_dynamic_organ_states(&mut state);
                }
            }
            EventKind::LaboratoryObservation => {
                let endpoint = ev.payload["endpoint"]
                    .as_str()
                    .ok_or_else(|| format!("event '{}' requires payload.endpoint", ev.event_id))?
                    .to_string();
                let unit = ev.payload["unit"].as_str().unwrap_or("unknown").to_string();
                let method = ev.payload["method"]
                    .as_str()
                    .unwrap_or("lab_assay")
                    .to_string();
                let result = ev.payload.get("result").cloned().filter(|v| !v.is_null());
                let missing_reason = if result.is_none() {
                    Some(
                        ev.payload
                            .get("missing_reason")
                            .and_then(|v| v.as_str())
                            .unwrap_or("unmeasured_or_below_limit")
                            .to_string(),
                    )
                } else {
                    None
                };
                observations.push(Observation {
                    endpoint,
                    at_us: ev.at_us,
                    result,
                    unit,
                    method,
                    origin: ObservationOrigin::Observed,
                    missing_reason,
                });
            }
            EventKind::LossToFollowUp => {
                state.follow_up_outcome = FollowUpOutcome::Censored {
                    at_us: ev.at_us,
                    reason: CensorReason::LostToFollowUp,
                };
                if mode == EngineMode::V3_2 {
                    recompute_dynamic_organ_states(&mut state);
                }
            }
            EventKind::Death => {
                let cause = ev
                    .payload
                    .get("cause")
                    .and_then(|v| v.as_str())
                    .filter(|s| !s.trim().is_empty())
                    .ok_or_else(|| {
                        format!(
                            "death event '{}' requires non-empty payload.cause",
                            ev.event_id
                        )
                    })?
                    .to_string();
                state.follow_up_outcome = FollowUpOutcome::ObservedDeath {
                    at_us: ev.at_us,
                    cause,
                };
                if mode == EngineMode::V3_2 {
                    state.active_care_setting = None;
                    recompute_dynamic_organ_states(&mut state);
                }
            }
            EventKind::ObservationSample | EventKind::CheckpointMarker => {}
        }

        // Update consumed digest & key ONLY for non-read-only events
        state.prefix_digest_sha256 = chain_digest(&state.prefix_digest_sha256, ev);
        state.last_event_key = Some(ev.event_id.clone());
        state.consumed_event_count += 1;
        state.consumed_events.push(ev.clone());
        if emit {
            applied.push(ev.event_id.clone());
            let group_end = sorted
                .get(i + 1)
                .is_none_or(|next| next.at_us != ev.at_us || next.kind.is_read_only());
            if group_end && !terminal(&state) {
                observations.extend(make_snapshot_observations(&state));
            }
        }
    }
    finish_at(&mut state, horizon_us, origin_doy, mode);
    Ok(Applied {
        clinical_observations,
        state,
        observations,
        applied,
        suppressed,
    })
}

fn validate_event_payload(ev: &DatedEvent) -> Result<(), String> {
    if !ev.payload.is_object() && !ev.payload.is_null() {
        return Err(format!(
            "event '{}' payload must be a JSON object or null",
            ev.event_id
        ));
    }
    use EventKind::*;
    let allowed: &[&str] = match ev.kind {
        ResidenceIntervalStart => &["location_id", "ambient_pm25_ug_m3"],
        ResidenceIntervalEnd => &["location_id"],
        TravelContext => &["destination_id", "duration_days"],
        CareSettingInterval => &["setting", "facility_id"],
        Vaccination => &["vaccine_category"],
        MedicationChange => &["drug_id", "dose_scale"],
        InterventionBranch => &["label"],
        ClinicalEpisode => &["code", "severity_01"],
        LaboratoryObservation => &["endpoint", "unit", "method", "result", "missing_reason"],
        Death => &["cause"],
        ObservationSample => &["observation_kind", "onset_event_id", "code"],
        CheckpointMarker | LossToFollowUp => &[],
    };
    if let Some(obj) = ev.payload.as_object() {
        if let Some(key) = obj.keys().find(|k| !allowed.contains(&k.as_str())) {
            return Err(format!("unknown payload field '{key}' in {}", ev.event_id));
        }
    }
    let required_text = |key: &str| {
        if ev.payload[key]
            .as_str()
            .is_some_and(|s| !s.trim().is_empty())
        {
            Ok(())
        } else {
            Err(format!(
                "event '{}' requires non-empty payload.{key}",
                ev.event_id
            ))
        }
    };
    let number = |key: &str, max: f64| {
        if ev.payload[key]
            .as_f64()
            .is_some_and(|v| v.is_finite() && (0.0..=max).contains(&v))
        {
            Ok(())
        } else {
            Err(format!(
                "event '{}' requires numeric payload.{key} in [0,{max}]",
                ev.event_id
            ))
        }
    };
    match ev.kind {
        ResidenceIntervalStart | ResidenceIntervalEnd => {
            required_text("location_id")?;
            if !ev.payload["ambient_pm25_ug_m3"].is_null() {
                number("ambient_pm25_ug_m3", 1000.0)?;
            }
        }
        TravelContext => {
            required_text("destination_id")?;
            number("duration_days", 3650.0)?;
        }
        CareSettingInterval => {
            required_text("setting")?;
            if !ev.payload["facility_id"].is_null() {
                required_text("facility_id")?;
            }
        }
        Vaccination => required_text("vaccine_category")?,
        MedicationChange => {
            required_text("drug_id")?;
            number("dose_scale", 10.0)?;
        }
        InterventionBranch => required_text("label")?,
        ClinicalEpisode => {
            required_text("code")?;
            if ev.payload.get("severity_01").is_some() {
                number("severity_01", 1.0)?;
            }
        }
        LaboratoryObservation => {
            required_text("endpoint")?;
            for k in ["unit", "method", "missing_reason"] {
                if ev.payload.get(k).is_some() {
                    required_text(k)?;
                }
            }
            if !ev.payload["result"].is_null()
                && (ev.payload.get("missing_reason").is_some()
                    || ev.payload["result"].is_object()
                    || ev.payload["result"].is_array())
            {
                return Err("lab result requires a scalar and no missing reason".into());
            }
        }
        Death => required_text("cause")?,
        ObservationSample if ev.payload.as_object().is_some_and(|o| !o.is_empty()) => {
            if !matches!(ev.payload["observation_kind"].as_str(),Some("diagnosis" | "observation")) ||
                ev.payload.get("onset_event_id").is_some() == ev.payload.get("code").is_some() {
                return Err("clinical sample needs kind and either onset_event_id or code for unknown onset".into());
            }
            required_text(if ev.payload.get("onset_event_id").is_some() {"onset_event_id"} else {"code"})?;
        }
        ObservationSample | CheckpointMarker | LossToFollowUp => {}
    }
    Ok(())
}

/// Alternative timeline fork comparison (matched virtual twins sharing exact pre-fork prefix & CRN).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LongitudinalForkRequest {
    pub person: Person,
    #[serde(default)]
    pub fork_at_us: Option<i64>,
    #[serde(default)]
    pub fork_at_days: Option<f64>,
    #[serde(default)]
    pub horizon_us: Option<i64>,
    #[serde(default)]
    pub horizon_days: Option<f64>,
    #[serde(default)]
    pub shared_prefix_events: Vec<DatedEventInput>,
    #[serde(default)]
    pub arm_a_events: Vec<DatedEventInput>,
    #[serde(default)]
    pub arm_b_events: Vec<DatedEventInput>,
    #[serde(default)]
    pub auto_populate_life_course: bool,
    #[serde(default)]
    pub auto_populate_environment: bool,
    #[serde(default)]
    pub auto_populate_illnesses: bool,
    #[serde(default)]
    pub auto_populate_hospital_journeys: bool,
    #[serde(default)]
    pub auto_populate_competing_mortality: bool,
}

fn build_counterfactual_organ_diff(arm_a: &Value, arm_b: &Value) -> (Value, Vec<Value>) {
    let r6 = |x: f64| {
        let v = (x * 1_000_000.0).round() / 1_000_000.0;
        if v == 0.0 { 0.0 } else { v }
    };
    let ma = &arm_a["state"]["module_states"];
    let mb = &arm_b["state"]["module_states"];
    let ob_a = &ma["organ_burdens"];
    let ob_b = &mb["organ_burdens"];
    let pa = &ma["organ_physiological_state"];
    let pb = &mb["organ_physiological_state"];

    let mut diffs: Vec<Value> = Vec::new();
    let mut push_diff = |organ: &str, metric: &str, va: f64, vb: f64, mech: &str, tier: &str| {
        let d = r6(vb - va);
        if d.abs() > 1e-9 {
            diffs.push(json!({
                "organ": organ,
                "metric": metric,
                "arm_a": r6(va),
                "arm_b": r6(vb),
                "delta_b_minus_a": d,
                "direction": if d < 0.0 { "reduced_in_arm_b" } else { "increased_in_arm_b" },
                "mechanism": mech,
                "evidence_tier": tier,
            }));
        }
    };

    let mut organ_deltas = serde_json::Map::new();
    for (organ, mech, tier) in [
        ("lung", "Illustrative PM2.5 chronic remodeling (anchored to Klompmaker mortality) & CAP/ARDS/varicella pneumonia sequelae", "illustrative_organ_model_and_epi"),
        ("heart", "Illustrative MI sequelae, PM2.5 cardiac strain & statin/BP cardioprotection", "rct_anchored_illustrative_organ"),
        ("kidney", "Illustrative severe AKI/sepsis/CAUTI renal sequelae", "illustrative_clinical_and_nhsn"),
        ("liver", "Illustrative severe hepatic injury/cirrhosis sequelae", "illustrative_clinical_hepatic"),
        ("brain", "Illustrative ischaemic stroke/sepsis neurological sequelae & BP/anticoagulation protection", "rct_anchored_illustrative_organ"),
        ("vascular", "Illustrative atherosclerotic/PM2.5 vascular remodeling & statin/antihypertensive attenuation", "rct_anchored_illustrative_organ"),
        ("immune", "Illustrative autoimmune flare / HAI immune burden", "illustrative_clinical_immunology"),
    ] {
        let va = ob_a[organ].as_f64().unwrap_or(0.0);
        let vb = ob_b[organ].as_f64().unwrap_or(0.0);
        organ_deltas.insert(organ.into(), json!(r6(vb - va)));
        push_diff(organ, "chronic_organ_burden_01", va, vb, mech, tier);
    }

    let irr_a = ma["irreversible_organ_burden_01"].as_f64().unwrap_or(0.0);
    let irr_b = mb["irreversible_organ_burden_01"].as_f64().unwrap_or(0.0);
    let rev_a = ma["reversible_acute_burden_01"].as_f64().unwrap_or(0.0);
    let rev_b = mb["reversible_acute_burden_01"].as_f64().unwrap_or(0.0);

    let vasc_load_a = pa["vascular_atherogenic_load_01"].as_f64().unwrap_or(0.0);
    let vasc_load_b = pb["vascular_atherogenic_load_01"].as_f64().unwrap_or(0.0);
    push_diff(
        "vascular",
        "vascular_atherogenic_load_01",
        vasc_load_a,
        vasc_load_b,
        "LDL/statin (CTT 2010 PMID 21067804), BP wall-stress (Ettehad 2016 PMID 26724178) & PM2.5 vascular remodeling",
        "rct_meta_analysis_and_epi",
    );

    let heart_load_a = pa["cardiac_afterload_strain_01"].as_f64().unwrap_or(0.0);
    let heart_load_b = pb["cardiac_afterload_strain_01"].as_f64().unwrap_or(0.0);
    push_diff(
        "heart",
        "cardiac_afterload_strain_01",
        heart_load_a,
        heart_load_b,
        "Antihypertensive afterload reduction & statin cardioprotection",
        "rct_meta_analysis",
    );

    let brain_load_a = pa["cerebrovascular_risk_load_01"].as_f64().unwrap_or(0.0);
    let brain_load_b = pb["cerebrovascular_risk_load_01"].as_f64().unwrap_or(0.0);
    push_diff(
        "brain",
        "cerebrovascular_risk_load_01",
        brain_load_a,
        brain_load_b,
        "Antihypertensive & anticoagulant cerebrovascular risk attenuation",
        "rct_meta_analysis",
    );

    let pulm_a = pa["pulmonary_pm25_remodeling_01"].as_f64().unwrap_or(0.0);
    let pulm_b = pb["pulmonary_pm25_remodeling_01"].as_f64().unwrap_or(0.0);
    push_diff(
        "lung",
        "pulmonary_pm25_remodeling_01",
        pulm_a,
        pulm_b,
        "Illustrative pulmonary remodeling driven by cumulative ambient PM2.5 excess above 5 ug/m3 (exposure-mortality anchored to Klompmaker 2021 PMID 33395948)",
        "illustrative_pm25_remodeling",
    );

    let vac_a = pa["vaccine_protection_composite_01"].as_f64().unwrap_or(0.0);
    let vac_b = pb["vaccine_protection_composite_01"].as_f64().unwrap_or(0.0);
    push_diff(
        "immune",
        "vaccine_protection_composite_01",
        vac_a,
        vac_b,
        "Documented longitudinal vaccination protection (Belongia 2016 PMID 27061888; Bonten 2015 PMID 25785969 vaccine-type CAPiTA; Gershon 2015 PMID 27188665)",
        "illustrative_ve_anchored_to_rct_cohort",
    );

    let inf_a = pa["inflammatory_flare_control_01"].as_f64().unwrap_or(0.0);
    let inf_b = pb["inflammatory_flare_control_01"].as_f64().unwrap_or(0.0);
    push_diff(
        "immune",
        "inflammatory_flare_control_01",
        inf_a,
        inf_b,
        "DMARD/biologic systemic inflammatory suppression",
        "clinical_pharmacology",
    );

    let pm_a = ma["cumulative_env_pm25_ug_m3_days"].as_f64().unwrap_or(0.0);
    let pm_b = mb["cumulative_env_pm25_ug_m3_days"].as_f64().unwrap_or(0.0);
    let eps_a = ma["recorded_episodes"].as_array().map(|v| v.len()).unwrap_or(0) as i64;
    let eps_b = mb["recorded_episodes"].as_array().map(|v| v.len()).unwrap_or(0) as i64;
    let hosp_a = ma["inpatient_journeys"].as_array().map(|v| v.len()).unwrap_or(0) as i64;
    let hosp_b = mb["inpatient_journeys"].as_array().map(|v| v.len()).unwrap_or(0) as i64;

    let summary = json!({
        "organ_chronic_burden_deltas": Value::Object(organ_deltas),
        "irreversible_organ_burden_delta": r6(irr_b - irr_a),
        "reversible_acute_burden_delta": r6(rev_b - rev_a),
        "vascular_atherogenic_load_delta": r6(vasc_load_b - vasc_load_a),
        "cardiac_afterload_strain_delta": r6(heart_load_b - heart_load_a),
        "cerebrovascular_risk_load_delta": r6(brain_load_b - brain_load_a),
        "pulmonary_pm25_remodeling_delta": r6(pulm_b - pulm_a),
        "immune_vaccine_protection_delta": r6(vac_b - vac_a),
        "inflammatory_flare_control_delta": r6(inf_b - inf_a),
        "cumulative_pm25_ug_m3_days_delta": r6(pm_b - pm_a),
        "recorded_episodes_delta": eps_b - eps_a,
        "hospital_admissions_delta": hosp_b - hosp_a,
        "changed_organs_count": diffs.len(),
    });
    (summary, diffs)
}

pub fn fork_compare_longitudinal(req: &LongitudinalForkRequest) -> Result<Value, String> {
    req.person.validate()?;
    let fork_us = resolve_time_us(req.fork_at_us, None, None, req.fork_at_days)?;
    let horizon_us = resolve_time_us(req.horizon_us, None, None, req.horizon_days)?;
    if horizon_us < fork_us {
        return Err("horizon must be >= fork_at".into());
    }

    // Validate all post-fork events occur strictly at or after `fork_us`
    for (arm_name, evs) in [("arm_a", &req.arm_a_events), ("arm_b", &req.arm_b_events)] {
        for raw in evs {
            let resolved = raw.resolve(&req.person.person_id)?;
            if resolved.at_us < fork_us {
                return Err(format!(
                    "{arm_name} event '{}' at {} us precedes fork_at_us ({fork_us})",
                    resolved.event_id, resolved.at_us
                ));
            }
        }
    }

    // The shared checkpoint is the left limit at the fork. All work at
    // exactly fork_us joins each arm's own ordered boundary group.
    let mut prefix = Vec::new();
    let mut boundary = Vec::new();
    for raw in &req.shared_prefix_events {
        let ev = raw.resolve(&req.person.person_id)?;
        if ev.at_us > fork_us {
            return Err("shared event after fork".into());
        }
        if ev.at_us == fork_us {
            boundary.push(raw.clone());
        } else {
            prefix.push(raw.clone());
        }
    }
    let auto_flags = AutoPopulateFlags::from_fork(req);
    let mode = EngineMode::V3_2;
    let run_arm = |arm: &[DatedEventInput]| -> Result<(ModelState, Value), String> {
        // Pre-fork checkpoint MUST depend ONLY on strictly pre-fork events (`at_us < fork_us`) —
        // NEVER pass post-fork arm events into pre-fork generation!
        let mut pre_ordered = validate_and_sort_events(&req.person, &prefix)?;
        if auto_flags.any() {
            let gen_pre = generate_spontaneous_lifecourse_events(
                &req.person,
                &pre_ordered,
                fork_us,
                auto_flags,
            );
            let mut ids: BTreeSet<String> =
                pre_ordered.iter().map(|e| e.event_id.clone()).collect();
            for g in gen_pre {
                if g.at_us < fork_us && ids.insert(g.event_id.clone()) {
                    pre_ordered.push(g);
                }
            }
            pre_ordered.sort_by(|a, b| event_key(a).cmp(&event_key(b)));
        }
        let split = pre_ordered.partition_point(|ev| ev.at_us < fork_us);
        let cp = apply_events(
            &req.person,
            init_fresh_state_with_mode(&req.person, mode),
            &pre_ordered[..split],
            fork_us,
            false,
            mode,
        )?
        .state;
        let mut all = prefix.clone();
        all.extend_from_slice(&boundary);
        all.extend_from_slice(arm);
        let output = replay_longitudinal(&LongitudinalReplayRequest {
            person: req.person.clone(),
            horizon_us: Some(horizon_us),
            horizon_seconds: None,
            horizon_minutes: None,
            horizon_days: None,
            events: all,
            checkpoint_v3: Some(cp.clone()),
            legacy_checkpoint: None,
            evidence_records: vec![],
            auto_populate_life_course: req.auto_populate_life_course,
            auto_populate_environment: req.auto_populate_environment,
            auto_populate_illnesses: req.auto_populate_illnesses,
            auto_populate_hospital_journeys: req.auto_populate_hospital_journeys,
            auto_populate_competing_mortality: req.auto_populate_competing_mortality,
        })?;
        Ok((cp, output))
    };
    let (left, arm_a) = run_arm(&req.arm_a_events)?;
    let (right, arm_b) = run_arm(&req.arm_b_events)?;
    let matched = left.prefix_digest_sha256 == right.prefix_digest_sha256 && left == right;
    if !matched {
        return Err("pre-fork histories diverged".into());
    }
    let (organ_delta_summary, counterfactual_physiological_diff) =
        build_counterfactual_organ_diff(&arm_a, &arm_b);
    Ok(json!({
        "schema": LONGITUDINAL_SCHEMA_V3,
        "code_data_version": mode.version_str(),
        "person_id": req.person.person_id, "subject": req.person.subject,
        "fork_at_us": fork_us, "horizon_us": horizon_us,
        "shared_fork_checkpoint": left,
        "pre_fork_prefix_digest_sha256": left.prefix_digest_sha256,
        "pre_fork_identical": matched, "arm_a": arm_a, "arm_b": arm_b,
        "organ_delta_summary": organ_delta_summary,
        "counterfactual_physiological_diff": counterfactual_physiological_diff,
        "catalogues": {
            "uk_defra_aurn": UK_DEFRA_AURN_CATALOGUE_VERSION,
            "spontaneous_illness": SPONTANEOUS_ILLNESS_CATALOGUE_VERSION,
            "pmids": {
                "environment": ENVIRONMENT_EXPOSURE_PMIDS,
                "illnesses": SPONTANEOUS_ILLNESS_PMIDS,
                "hospital": HOSPITAL_EVENTS_PMIDS,
                "immune_protection": IMMUNE_PROTECTION_PMIDS,
            }
        }
    }))
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CheckpointValidateRequest {
    pub person: Person,
    #[serde(default)]
    pub checkpoint_v3: Option<ModelState>,
    #[serde(default)]
    pub legacy_checkpoint: Option<Value>,
}

pub fn validate_checkpoint_json(raw: &str) -> Result<Value, String> {
    let req: CheckpointValidateRequest = serde_json::from_str(raw)
        .map_err(|e| format!("invalid checkpoint validation JSON: {e}"))?;
    req.person.validate()?;
    if req.checkpoint_v3.is_some() && req.legacy_checkpoint.is_some() {
        return Err("supply only one checkpoint".into());
    }
    if let Some(ref v3) = req.checkpoint_v3 {
        v3.validate(&req.person)?;
        Ok(
            json!({ "valid": true, "schema": v3.schema, "migrated": false,
                   "verification": "prefix_verified", "state": v3 }),
        )
    } else if let Some(ref leg_val) = req.legacy_checkpoint {
        let leg = parse_legacy_checkpoint_value(leg_val)?;
        let migrated = migrate_legacy_checkpoint(&req.person, &leg)?;
        Ok(
            json!({ "valid": true, "schema": LONGITUDINAL_SCHEMA_V3, "migrated": true, "from_legacy_version": leg.schema_version, "state": migrated }),
        )
    } else {
        Err("supply either checkpoint_v3 or legacy_checkpoint".into())
    }
}

// ---------------------------------------------------------------------------
// Follow-Up Accounting & Aalen-Johansen Competing-Risk Cumulative Incidence
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FollowUpParticipantInput {
    pub person_id: String,
    pub subject: String,
    #[serde(default)]
    pub events: Vec<DatedEventInput>,
    #[serde(default)]
    pub baseline_age: Option<f64>,
    #[serde(default, deserialize_with = "wire_u64::opt::deserialize")]
    pub seed: Option<u64>,
    #[serde(default)]
    pub recovered_at_us: Option<i64>,
    #[serde(default)]
    pub recovered_at_days: Option<f64>,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FollowUpAccountingRequest {
    #[serde(default)]
    pub horizon_us: Option<i64>,
    #[serde(default)]
    pub horizon_days: Option<f64>,
    pub participants: Vec<FollowUpParticipantInput>,
    #[serde(default)]
    pub intervention_label: Option<String>,
}

const VALID_INTERVENTION_LABELS: &[&str] = &[
    "control",
    "usual_care",
    "smoking_cessation",
    "statin_bp_control",
    "cancer_screening",
    "senolytic_dq_hypothetical",
    "treatment_a",
    "treatment_b",
];

/// Reconcile enrolled participants into exact tagged `ObservedDeath` vs `Censored`
/// (`AdministrativeCutoff` | `LostToFollowUp`) outcomes, compute exact Aalen-Johansen
/// competing-risk cumulative incidence (both cause-specific mortality AND competing
/// recovery vs pre-recovery death!), and enforce zero death causes on censored records.
pub fn followup_accounting_json(raw: &str) -> Result<Value, String> {
    let req: FollowUpAccountingRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid followup_accounting JSON: {e}"))?;
    let horizon_us = resolve_time_us(req.horizon_us, None, None, req.horizon_days)?;

    if let Some(ref lbl) = req.intervention_label {
        if !VALID_INTERVENTION_LABELS.contains(&lbl.as_str()) {
            return Err(format!(
                "invalid intervention_label '{lbl}': expected one of {:?}",
                VALID_INTERVENTION_LABELS
            ));
        }
    }

    let mut seen_pids = BTreeSet::new();
    let mut records = Vec::with_capacity(req.participants.len());

    let mut observed_death_count = 0usize;
    let mut admin_censored_count = 0usize;
    let mut ltfu_count = 0usize;
    let mut recovered_count = 0usize;
    let mut death_before_recovery_count = 0usize;
    let mut cause_counts: BTreeMap<String, usize> = BTreeMap::new();

    // For exact Aalen-Johansen estimator: (time_us, event_type) where
    //   0 = censored, 1 = death (with cause string), 2 = recovery
    let mut survival_events: Vec<(i64, Option<String>)> =
        Vec::with_capacity(req.participants.len());
    let mut recovery_events: Vec<(i64, u8)> = Vec::with_capacity(req.participants.len());

    for p_in in &req.participants {
        if !seen_pids.insert(p_in.person_id.clone()) {
            return Err(format!(
                "duplicate participant person_id '{}'",
                p_in.person_id
            ));
        }
        let person = Person {
            person_id: p_in.person_id.clone(),
            subject: p_in.subject.clone(),
            baseline_age: p_in.baseline_age.unwrap_or(50.0),
            birth_date_iso: None,
            genotype_ref: None,
            seed: p_in.seed.unwrap_or(0),
            calendar_origin_iso: None,
            environment_snapshot_id: None,
            env_seed: None,
            event_seed: None,
            baseline_id: "followup_cohort".into(),
            childhood_history_status: ChildhoodHistoryStatus::Unknown,
        };
        let rep = replay_longitudinal(&LongitudinalReplayRequest {
            person,
            horizon_us: Some(horizon_us),
            horizon_seconds: None,
            horizon_minutes: None,
            horizon_days: None,
            events: p_in.events.clone(),
            checkpoint_v3: None,
            legacy_checkpoint: None,
            evidence_records: Vec::new(),
            auto_populate_life_course: false,
            auto_populate_environment: false,
            auto_populate_illnesses: false,
            auto_populate_hospital_journeys: false,
            auto_populate_competing_mortality: false,
        })?;
        let state: ModelState = serde_json::from_value(rep["state"].clone())
            .map_err(|e| format!("internal followup state decode error: {e}"))?;

        let rec_cand = if p_in.recovered_at_us.is_some() || p_in.recovered_at_days.is_some() {
            Some(resolve_time_us(
                p_in.recovered_at_us,
                None,
                None,
                p_in.recovered_at_days,
            )?)
        } else {
            None
        };

        let (exit_us, death_cause_opt, outcome_tag, censor_reason_opt) =
            match state.follow_up_outcome {
                FollowUpOutcome::ObservedDeath { at_us, ref cause } => {
                    observed_death_count += 1;
                    *cause_counts.entry(cause.clone()).or_insert(0) += 1;
                    survival_events.push((at_us, Some(cause.clone())));
                    (at_us, Some(cause.clone()), "observed_death", None)
                }
                FollowUpOutcome::Censored { at_us, reason } => {
                    match reason {
                        CensorReason::AdministrativeCutoff => admin_censored_count += 1,
                        CensorReason::LostToFollowUp => ltfu_count += 1,
                    }
                    survival_events.push((at_us, None));
                    let r_str = match reason {
                        CensorReason::AdministrativeCutoff => "administrative_cutoff",
                        CensorReason::LostToFollowUp => "lost_to_follow_up",
                    };
                    (at_us, None, "censored", Some(r_str))
                }
            };

        // Competing-risk recovery status: recovery counts ONLY if strictly <= exit_us and
        // strictly before any death (withdrawal/LTFU before recovery -> censored; death before
        // recovery -> competing death event!).
        let (rec_status, rec_time_us) = match rec_cand {
            Some(rt) if rt <= exit_us && rt <= horizon_us => {
                if death_cause_opt.is_some() && rt >= exit_us {
                    death_before_recovery_count += 1;
                    recovery_events.push((exit_us, 1)); // competing death
                    ("competing_death_before_recovery", None)
                } else {
                    recovered_count += 1;
                    recovery_events.push((rt, 2)); // observed recovery
                    ("recovered", Some(rt))
                }
            }
            _ => {
                if death_cause_opt.is_some() {
                    death_before_recovery_count += 1;
                    recovery_events.push((exit_us, 1)); // competing death
                    ("competing_death_before_recovery", None)
                } else {
                    recovery_events.push((exit_us, 0)); // censored without recovery
                    ("censored_without_recovery", None)
                }
            }
        };

        records.push(json!({
            "person_id": p_in.person_id,
            "subject": p_in.subject,
            "outcome": outcome_tag,
            "exit_us": exit_us,
            "cause_of_death": death_cause_opt,
            "censor_reason": censor_reason_opt,
            "recovery_status": rec_status,
            "recovered_at_us": rec_time_us,
            "suppressed_post_terminal_count": rep["suppressed_post_terminal_events"].as_array().map(|a| a.len()).unwrap_or(0),
        }));
    }

    let enrolled = req.participants.len();
    let censored = admin_censored_count + ltfu_count;
    debug_assert_eq!(observed_death_count + censored, enrolled);

    // Exact Aalen-Johansen estimator for competing-risk cause-specific mortality CIF_k(horizon)
    let (km_surv_horizon, aj_cause_cif) = compute_aalen_johansen_mortality(&survival_events);
    // Exact Aalen-Johansen estimator for competing recovery vs death-before-recovery
    let (aj_recovery_cif, aj_competing_death_cif, aj_event_free_surv) =
        compute_aalen_johansen_recovery(&recovery_events);

    let mut causes_summary = serde_json::Map::new();
    for (cause, &cnt) in &cause_counts {
        let pct_deaths = if observed_death_count > 0 {
            json!(((cnt as f64) * 100_000.0 / (observed_death_count as f64)).round() / 1000.0)
        } else {
            Value::Null
        };
        let pct_enrolled = if enrolled > 0 {
            json!(((cnt as f64) * 100_000.0 / (enrolled as f64)).round() / 1000.0)
        } else {
            Value::Null
        };
        let aj_cif = aj_cause_cif.get(cause).copied().unwrap_or(0.0);
        causes_summary.insert(
            cause.clone(),
            json!({
                "count": cnt,
                "pct_of_observed_deaths": pct_deaths,
                "pct_of_enrolled": pct_enrolled,
                "aalen_johansen_cif": aj_cif,
            }),
        );
    }

    Ok(json!({
        "schema": LONGITUDINAL_SCHEMA_V3,
        "horizon_us": horizon_us,
        "intervention_label": req.intervention_label,
        "enrolled_count": enrolled,
        "observed_death_count": observed_death_count,
        "censored_count": censored,
        "administrative_censored_count": admin_censored_count,
        "lost_to_follow_up_count": ltfu_count,
        "reconciliation_residual": (observed_death_count + censored).abs_diff(enrolled),
        "km_overall_survival_at_horizon": km_surv_horizon,
        "all_cause_mortality_at_horizon": km_surv_horizon.map(|x| 1.0 - x),
        "causes_of_death": Value::Object(causes_summary),
        "recovery_competing_risks": {
            "recovered_count": recovered_count,
            "competing_death_before_recovery_count": death_before_recovery_count,
            "aalen_johansen_recovery_cif": aj_recovery_cif,
            "aalen_johansen_competing_death_cif": aj_competing_death_cif,
            "event_free_survival": aj_event_free_surv,
        },
        "participants": records,
    }))
}

/// Exact Aalen-Johansen competing-risk cumulative incidence for mortality causes under censoring.
/// At every distinct event time `t_j` with `n_j` at risk, `d_jk` deaths of cause `k`, and `d_j = sum_k d_jk`:
///   `CIF_k += S(t_j-) * (d_jk / n_j)`
///   `S(t_j) = S(t_j-) * (1 - d_j / n_j)`
/// Guarantees `sum_k CIF_k(t) == 1 - S(t)` identically!
pub fn compute_aalen_johansen_mortality(
    events: &[(i64, Option<String>)],
) -> (Option<f64>, BTreeMap<String, f64>) {
    if events.is_empty() {
        return (None, BTreeMap::new());
    }
    let mut by_time: BTreeMap<i64, (usize, BTreeMap<String, usize>)> = BTreeMap::new();
    for (t, cause_opt) in events {
        let entry = by_time.entry(*t).or_insert_with(|| (0, BTreeMap::new()));
        match cause_opt {
            Some(c) => *entry.1.entry(c.clone()).or_insert(0) += 1,
            None => entry.0 += 1,
        }
    }
    let mut at_risk = events.len();
    let mut surv = 1.0_f64;
    let mut cif: BTreeMap<String, f64> = BTreeMap::new();
    for (_t, (cens_here, deaths_here)) in by_time {
        let d_tot: usize = deaths_here.values().sum();
        if d_tot > 0 && at_risk > 0 {
            let weight = surv / at_risk as f64;
            for (cause, d_k) in &deaths_here {
                *cif.entry(cause.clone()).or_insert(0.0) += weight * *d_k as f64;
            }
            surv = weight * (at_risk - d_tot) as f64;
        }
        at_risk = at_risk.saturating_sub(d_tot + cens_here);
    }
    (Some(surv), cif)
}

/// Exact Aalen-Johansen estimator for two competing events: recovery (2) vs competing death (1),
/// with censoring (0).
fn compute_aalen_johansen_recovery(
    events: &[(i64, u8)],
) -> (Option<f64>, Option<f64>, Option<f64>) {
    if events.is_empty() {
        return (None, None, None);
    }
    let mut by_time: BTreeMap<i64, (usize, usize, usize)> = BTreeMap::new();
    for &(t, kind) in events {
        let e = by_time.entry(t).or_insert((0, 0, 0));
        match kind {
            0 => e.0 += 1,
            1 => e.1 += 1,
            _ => e.2 += 1,
        }
    }
    let mut at_risk = events.len();
    let mut surv = 1.0_f64;
    let mut cif_rec = 0.0_f64;
    let mut cif_death = 0.0_f64;
    for (_t, (cens, deaths, recs)) in by_time {
        let d_tot = deaths + recs;
        if d_tot > 0 && at_risk > 0 {
            let weight = surv / at_risk as f64;
            cif_rec += weight * recs as f64;
            cif_death += weight * deaths as f64;
            surv = weight * (at_risk - d_tot) as f64;
        }
        at_risk = at_risk.saturating_sub(d_tot + cens);
    }
    (Some(cif_rec), Some(cif_death), Some(surv))
}

pub fn replay_longitudinal_json(raw: &str) -> Result<Value, String> {
    let req: LongitudinalReplayRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid longitudinal_replay JSON: {e}"))?;
    replay_longitudinal(&req)
}

pub fn fork_compare_longitudinal_json(raw: &str) -> Result<Value, String> {
    let req: LongitudinalForkRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid longitudinal_fork JSON: {e}"))?;
    fork_compare_longitudinal(&req)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_person(subject: &str) -> Person {
        Person {
            person_id: format!("p_{subject}_001"),
            subject: subject.into(),
            baseline_age: 35.0,
            calendar_origin_iso: None,
            environment_snapshot_id: None,
            birth_date_iso: Some("1991-06-15".into()),
            genotype_ref: None,
            seed: 42,
            env_seed: Some(9001),
            event_seed: Some(7007),
            baseline_id: "uk_adult_v1".into(),
            childhood_history_status: ChildhoodHistoryStatus::Unknown,
        }
    }

    #[test]
    fn three_rng_sources_are_strictly_independent() {
        // Shared calendar context identical across two distinct people at same location + day
        let c1 = calendar_context_rng("leeds_aurn", 19000, 100, 0);
        let c2 = calendar_context_rng("leeds_aurn", 19000, 100, 0);
        assert_eq!(c1, c2);
        // Rerolling env_seed changes calendar context WITHOUT touching personal or event RNG
        let c_reroll = calendar_context_rng("leeds_aurn", 19000, 101, 0);
        assert_ne!(c1, c_reroll);
        let p_before = person_persistent_rng("p_001", 42, "frailty", 0);
        let p_after = person_persistent_rng("p_001", 42, "frailty", 0);
        assert_eq!(p_before, p_after);
        let e1 = dated_event_rng("p_001", "clinical_episode", "ep_01", 0, 7007);
        let e2 = dated_event_rng("p_001", "clinical_episode", "ep_01", 0, 7007);
        assert_eq!(e1, e2);
    }

    #[test]
    fn split_interval_180_4_plus_184_6_and_observation_sample_invariance() {
        for subject in ["female_ref", "male_ref"] {
            let person = test_person(subject);
            let base_events = vec![
                DatedEventInput {
                    event_id: "res_leeds".into(),
                    person_id: person.person_id.clone(),
                    at_us: Some(0),
                    at_seconds: None,
                    at_minutes: None,
                    at_days: None,
                    precedence: None,
                    kind: EventKind::ResidenceIntervalStart,
                    payload: json!({ "location_id": "leeds", "ambient_pm25_ug_m3": 14.5 }),
                    source: "defra_aurn".into(),
                    evidence_grade: EvidenceGrade::Measured,
                },
                DatedEventInput {
                    event_id: "ep_uri_1".into(),
                    person_id: person.person_id.clone(),
                    at_us: None,
                    at_seconds: None,
                    at_minutes: None,
                    at_days: Some(90.0),
                    precedence: None,
                    kind: EventKind::ClinicalEpisode,
                    payload: json!({ "code": "uri_cold", "severity_01": 0.3 }),
                    source: "gp_record".into(),
                    evidence_grade: EvidenceGrade::Observed,
                },
            ];

            // 1. Continuous 365 d
            let cont = replay_longitudinal(&LongitudinalReplayRequest {
                person: person.clone(),
                horizon_us: None,
                horizon_seconds: None,
                horizon_minutes: None,
                horizon_days: Some(365.0),
                events: base_events.clone(),
                checkpoint_v3: None,
                legacy_checkpoint: None,
                evidence_records: vec![],
                auto_populate_life_course: false,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();

            // 2. Split 180.4 d -> v3 checkpoint -> 365.0 d (+184.6 d)
            let p1 = replay_longitudinal(&LongitudinalReplayRequest {
                person: person.clone(),
                horizon_us: None,
                horizon_seconds: None,
                horizon_minutes: None,
                horizon_days: Some(180.4),
                events: base_events.clone(),
                checkpoint_v3: None,
                legacy_checkpoint: None,
                evidence_records: vec![],
                auto_populate_life_course: false,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();
            let cp: ModelState = serde_json::from_value(p1["state"].clone()).unwrap();
            let p2 = replay_longitudinal(&LongitudinalReplayRequest {
                person: person.clone(),
                horizon_us: None,
                horizon_seconds: None,
                horizon_minutes: None,
                horizon_days: Some(365.0),
                events: base_events.clone(),
                checkpoint_v3: Some(cp),
                legacy_checkpoint: None,
                evidence_records: vec![],
                auto_populate_life_course: false,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();
            assert_eq!(
                cont["state"], p2["state"],
                "split 180.4+184.6 must match continuous 365d"
            );

            // 3. Adding read-only ObservationSample points changes ONLY observations count, NEVER state!
            let mut with_samples = base_events.clone();
            for d in [15.0, 45.0, 120.5, 250.25, 310.0] {
                with_samples.push(DatedEventInput {
                    event_id: format!("sample_{d}"),
                    person_id: person.person_id.clone(),
                    at_us: None,
                    at_seconds: None,
                    at_minutes: None,
                    at_days: Some(d),
                    precedence: None,
                    kind: EventKind::ObservationSample,
                    payload: json!({}),
                    source: "chart_sampler".into(),
                    evidence_grade: EvidenceGrade::Derived,
                });
            }
            let sampled = replay_longitudinal(&LongitudinalReplayRequest {
                person: person.clone(),
                horizon_us: None,
                horizon_seconds: None,
                horizon_minutes: None,
                horizon_days: Some(365.0),
                events: with_samples,
                checkpoint_v3: None,
                legacy_checkpoint: None,
                evidence_records: vec![],
                auto_populate_life_course: false,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();
            assert_eq!(
                cont["state"], sampled["state"],
                "read-only ObservationSample must not mutate state"
            );
            assert!(
                sampled["observations"].as_array().unwrap().len()
                    > cont["observations"].as_array().unwrap().len()
            );
        }
    }

    #[test]
    fn worked_three_participant_followup_fixture() {
        let raw = json!({
            "horizon_days": 365.0,
            "participants": [
                {
                    "person_id": "p_died",
                    "subject": "female_ref",
                    "events": [
                        { "event_id": "d1", "person_id": "p_died", "at_days": 120.0, "kind": "death", "payload": { "cause": "cardiovascular" }, "source": "registry" }
                    ]
                },
                {
                    "person_id": "p_ltfu",
                    "subject": "male_ref",
                    "events": [
                        { "event_id": "l1", "person_id": "p_ltfu", "at_days": 200.0, "kind": "loss_to_follow_up", "payload": {}, "source": "clinic" }
                    ]
                },
                {
                    "person_id": "p_alive",
                    "subject": "female_ref",
                    "events": []
                }
            ]
        });
        let out = followup_accounting_json(&raw.to_string()).unwrap();
        assert_eq!(out["enrolled_count"], 3);
        assert_eq!(out["observed_death_count"], 1);
        assert_eq!(out["censored_count"], 2);
        assert_eq!(out["lost_to_follow_up_count"], 1);
        assert_eq!(out["administrative_censored_count"], 1);
        assert_eq!(out["reconciliation_residual"], 0);
        for p in out["participants"].as_array().unwrap() {
            if p["outcome"] == "censored" {
                assert!(
                    p["cause_of_death"].is_null(),
                    "censored participant must have null death cause"
                );
            }
        }
        // Aalen-Johansen CIF sums to exact 1 - S(t)
        let mort = out["all_cause_mortality_at_horizon"].as_f64().unwrap();
        let cvd_cif = out["causes_of_death"]["cardiovascular"]["aalen_johansen_cif"]
            .as_f64()
            .unwrap();
        assert!((mort - cvd_cif).abs() < 1e-6);
    }

    #[test]
    fn genius_p0_1_common_cold_zero_permanent_damage_vs_severe_pneumonia_and_mi() {
        for subject in ["female_ref", "male_ref"] {
            let p = test_person(subject);
            let run_ep = |code: &str, sev: f64, horizon_days: f64| -> Value {
                replay_longitudinal(&LongitudinalReplayRequest {
                    person: p.clone(),
                    horizon_us: None,
                    horizon_seconds: None,
                    horizon_minutes: None,
                    horizon_days: Some(horizon_days),
                    events: vec![DatedEventInput {
                        event_id: format!("ep_{code}"),
                        person_id: p.person_id.clone(),
                        at_us: None,
                        at_seconds: None,
                        at_minutes: None,
                        at_days: Some(1.0),
                        precedence: None,
                        kind: EventKind::ClinicalEpisode,
                        payload: json!({ "code": code, "severity_01": sev }),
                        source: "gp_record".into(),
                        evidence_grade: EvidenceGrade::Observed,
                    }],
                    checkpoint_v3: None,
                    legacy_checkpoint: None,
                    evidence_records: vec![],
                    auto_populate_life_course: false,
                    auto_populate_environment: false,
                    auto_populate_illnesses: false,
                    auto_populate_hospital_journeys: false,
                    auto_populate_competing_mortality: false,
                })
                .unwrap()
            };

            // Common cold & resolved minor symptom: transient acute burden at Day 2, EXACT 0.0 permanent damage at Day 1, Year 1, Year 10!
            for benign in ["common_cold", "resolved_minor_symptom", "upper_respiratory_infection"] {
                let d2 = run_ep(benign, 0.35, 2.0);
                let y1 = run_ep(benign, 0.35, 365.25);
                let y10 = run_ep(benign, 0.35, 3652.5);
                assert!(d2["state"]["module_states"]["reversible_acute_burden_01"].as_f64().unwrap() > 0.0);
                assert_eq!(d2["state"]["module_states"]["irreversible_organ_burden_01"], 0.0);
                assert_eq!(y1["state"]["module_states"]["irreversible_organ_burden_01"], 0.0);
                assert_eq!(y1["state"]["module_states"]["reversible_acute_burden_01"], 0.0);
                assert_eq!(y10["state"]["module_states"]["irreversible_organ_burden_01"], 0.0);
            }

            // Severe pneumonia -> lung chronic burden; MI -> heart + vascular chronic burden
            let cap = run_ep("pneumonia_severe", 0.80, 365.25);
            let mi = run_ep("myocardial_infarction", 0.80, 365.25);
            assert!(cap["state"]["module_states"]["organ_burdens"]["lung"].as_f64().unwrap() > 0.03);
            assert_eq!(cap["state"]["module_states"]["organ_burdens"]["heart"], 0.0);
            assert!(mi["state"]["module_states"]["organ_burdens"]["heart"].as_f64().unwrap() > 0.08);
            assert!(mi["state"]["module_states"]["organ_burdens"]["vascular"].as_f64().unwrap() > 0.03);
            assert_eq!(mi["state"]["module_states"]["organ_burdens"]["lung"], 0.0);
        }
    }

    #[test]
    fn genius_p0_2_spontaneous_lifecourse_and_checkpoint_split_invariance() {
        for subject in ["female_ref", "male_ref"] {
            let mut p = test_person(subject);
            p.baseline_age = 25.0;
            let full = replay_longitudinal(&LongitudinalReplayRequest {
                person: p.clone(),
                horizon_us: None,
                horizon_seconds: None,
                horizon_minutes: None,
                horizon_days: Some(50.0 * 365.25),
                events: vec![],
                checkpoint_v3: None,
                legacy_checkpoint: None,
                evidence_records: vec![],
                auto_populate_life_course: true,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();

            let ms = &full["state"]["module_states"];
            assert_eq!(ms["cumulative_unknown_env_days"], 0.0);
            assert!(ms["cumulative_known_env_days"].as_f64().unwrap() > 3650.0);
            assert!(ms["recorded_episodes"].as_array().unwrap().len() >= 30);

            // Split at age 50 (25 yr elapsed) -> checkpoint -> resume to age 75 (50 yr elapsed)
            let mid = replay_longitudinal(&LongitudinalReplayRequest {
                person: p.clone(),
                horizon_us: None,
                horizon_seconds: None,
                horizon_minutes: None,
                horizon_days: Some(25.0 * 365.25),
                events: vec![],
                checkpoint_v3: None,
                legacy_checkpoint: None,
                evidence_records: vec![],
                auto_populate_life_course: true,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();
            let cp: ModelState = serde_json::from_value(mid["state"].clone()).unwrap();
            let resumed = replay_longitudinal(&LongitudinalReplayRequest {
                person: p.clone(),
                horizon_us: None,
                horizon_seconds: None,
                horizon_minutes: None,
                horizon_days: Some(50.0 * 365.25),
                events: vec![],
                checkpoint_v3: Some(cp),
                legacy_checkpoint: None,
                evidence_records: vec![],
                auto_populate_life_course: true,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();
            assert_eq!(
                full["state"], resumed["state"],
                "{subject}: 25->50->75 spontaneous lifecourse split must match continuous 25->75 bit-for-bit"
            );
        }
    }

    #[test]
    fn genius_p0_3_counterfactual_organ_deltas_city_vaccine_medication() {
        for subject in ["female_ref", "male_ref"] {
            let mut p = test_person(subject);
            p.baseline_age = 45.0;
            // 1. London vs Edinburgh PM2.5 -> lung & vascular burden lower in Edinburgh
            let f_air = fork_compare_longitudinal(&LongitudinalForkRequest {
                person: p.clone(),
                fork_at_us: Some(0),
                fork_at_days: None,
                horizon_us: None,
                horizon_days: Some(20.0 * 365.25),
                shared_prefix_events: vec![],
                arm_a_events: vec![DatedEventInput {
                    event_id: "res_lon".into(),
                    person_id: p.person_id.clone(),
                    at_us: Some(0),
                    at_seconds: None,
                    at_minutes: None,
                    at_days: None,
                    precedence: None,
                    kind: EventKind::ResidenceIntervalStart,
                    payload: json!({ "location_id": "london", "ambient_pm25_ug_m3": 11.8 }),
                    source: "defra_aurn".into(),
                    evidence_grade: EvidenceGrade::Measured,
                }],
                arm_b_events: vec![DatedEventInput {
                    event_id: "res_edi".into(),
                    person_id: p.person_id.clone(),
                    at_us: Some(0),
                    at_seconds: None,
                    at_minutes: None,
                    at_days: None,
                    precedence: None,
                    kind: EventKind::ResidenceIntervalStart,
                    payload: json!({ "location_id": "edinburgh", "ambient_pm25_ug_m3": 6.4 }),
                    source: "defra_aurn".into(),
                    evidence_grade: EvidenceGrade::Measured,
                }],
                auto_populate_life_course: false,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();
            assert!(f_air["organ_delta_summary"]["organ_chronic_burden_deltas"]["lung"].as_f64().unwrap() < -0.01);
            assert!(f_air["organ_delta_summary"]["organ_chronic_burden_deltas"]["vascular"].as_f64().unwrap() < -0.005);

            // 2. PCV changes protection but cannot rewrite documented pneumonia severity
            let f_vac = fork_compare_longitudinal(&LongitudinalForkRequest {
                person: p.clone(),
                fork_at_us: Some(0),
                fork_at_days: None,
                horizon_us: None,
                horizon_days: Some(365.0),
                shared_prefix_events: vec![],
                arm_a_events: vec![DatedEventInput {
                    event_id: "cap_1".into(),
                    person_id: p.person_id.clone(),
                    at_us: None,
                    at_seconds: None,
                    at_minutes: None,
                    at_days: Some(90.0),
                    precedence: None,
                    kind: EventKind::ClinicalEpisode,
                    payload: json!({ "code": "pneumonia_severe", "severity_01": 0.75 }),
                    source: "hes".into(),
                    evidence_grade: EvidenceGrade::Observed,
                }],
                arm_b_events: vec![
                    DatedEventInput {
                        event_id: "vax_pcv".into(),
                        person_id: p.person_id.clone(),
                        at_us: None,
                        at_seconds: None,
                        at_minutes: None,
                        at_days: Some(10.0),
                        precedence: None,
                        kind: EventKind::Vaccination,
                        payload: json!({ "vaccine_category": "pneumococcal" }),
                        source: "gp".into(),
                        evidence_grade: EvidenceGrade::Observed,
                    },
                    DatedEventInput {
                        event_id: "cap_1".into(),
                        person_id: p.person_id.clone(),
                        at_us: None,
                        at_seconds: None,
                        at_minutes: None,
                        at_days: Some(90.0),
                        precedence: None,
                        kind: EventKind::ClinicalEpisode,
                        payload: json!({ "code": "pneumonia_severe", "severity_01": 0.75 }),
                        source: "hes".into(),
                        evidence_grade: EvidenceGrade::Observed,
                    },
                ],
                auto_populate_life_course: false,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();
            assert!(f_vac["organ_delta_summary"]["immune_vaccine_protection_delta"].as_f64().unwrap() > 0.25);
            assert_eq!(f_vac["organ_delta_summary"]["organ_chronic_burden_deltas"]["lung"], 0.0);

            // 3. Added statin + antihypertensive -> vascular, heart & brain physiological risk reduction
            let f_med = fork_compare_longitudinal(&LongitudinalForkRequest {
                person: p.clone(),
                fork_at_us: Some(0),
                fork_at_days: None,
                horizon_us: None,
                horizon_days: Some(10.0 * 365.25),
                shared_prefix_events: vec![],
                arm_a_events: vec![],
                arm_b_events: vec![
                    DatedEventInput {
                        event_id: "med_statin".into(),
                        person_id: p.person_id.clone(),
                        at_us: Some(0),
                        at_seconds: None,
                        at_minutes: None,
                        at_days: None,
                        precedence: None,
                        kind: EventKind::MedicationChange,
                        payload: json!({ "drug_id": "atorvastatin", "dose_scale": 1.0 }),
                        source: "gp".into(),
                        evidence_grade: EvidenceGrade::Observed,
                    },
                    DatedEventInput {
                        event_id: "med_bp".into(),
                        person_id: p.person_id.clone(),
                        at_us: Some(0),
                        at_seconds: None,
                        at_minutes: None,
                        at_days: None,
                        precedence: None,
                        kind: EventKind::MedicationChange,
                        payload: json!({ "drug_id": "lisinopril", "dose_scale": 1.0 }),
                        source: "gp".into(),
                        evidence_grade: EvidenceGrade::Observed,
                    },
                ],
                auto_populate_life_course: false,
                auto_populate_environment: false,
                auto_populate_illnesses: false,
                auto_populate_hospital_journeys: false,
                auto_populate_competing_mortality: false,
            })
            .unwrap();
            assert!(f_med["organ_delta_summary"]["vascular_atherogenic_load_delta"].as_f64().unwrap() < -0.005);
            assert!(f_med["organ_delta_summary"]["cardiac_afterload_strain_delta"].as_f64().unwrap() < -0.002);
            assert!(f_med["organ_delta_summary"]["cerebrovascular_risk_load_delta"].as_f64().unwrap() < -0.001);
        }
    }
}
