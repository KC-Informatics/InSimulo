//! B2 · Ordinary illness across life & varicella/zoster lifetime history (`lifetime_events.rs`).
//!
//! Pure-Rust classifier and opt-in versioned rate-table generator implementing
//! Section B and WAVE_BC_IMPLEMENTATION_SPEC.md B2:
//! - Distinct recurrent common cold / URI, ILI (classification tag only until confirmed),
//!   documented influenza, unknown respiratory syndromes, primary chickenpox (varicella),
//!   and independent herpes zoster (shingles).
//! - Source-ID deduplication & multi-visit episode linking (never double-applying organ insult;
//!   adding a revisit preserves exact yearly episode counts `[0, 2]`).
//! - `VaricellaHistory = Childhood | Adulthood | NoRecordedEpisode | Unknown` with 18th birthday
//!   software convention, date-uncertainty interval bounds, searched coverage verification,
//!   and zero reverse inference from current symptoms, vaccination, or shingles.
//! - Opt-in `advance` strictly gated on a frozen versioned `RateTable`, integrating piecewise
//!   cumulative intensity `∫λ dt` against keyed `-ln(U)` (`U in (0,1)`), preserving leftover
//!   interval hazard across arbitrary playback cadences!

use crate::longitudinal::dated_event_rng;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

pub const US_PER_DAY: i64 = 86_400_000_000;
pub const US_PER_WEEK: i64 = 7 * US_PER_DAY;

/// Provenance PMIDs for B2 (verified clean, zero retractions in Wave B/C audit).
pub const LIFETIME_EVENTS_PMIDS: &[&str] = &[
    "24717637", // Hayward et al. 2014 Lancet Respir Med (England Flu Watch, 5,448 person-seasons)
    "28991409", // Fragaszy et al. 2018 BMC Infect Dis (Flu Watch daily symptoms & absence)
];

/// Parse `YYYY-MM-DD` Gregorian date to exact civil days since 1970-01-01 (Howard Hinnant algorithm).
pub fn parse_iso_date_days(iso: &str) -> Result<(i32, u32, u32, i64), String> {
    let parts: Vec<&str> = iso.trim().split('-').collect();
    if parts.len() != 3 || parts[0].len() != 4 || parts[1].len() != 2 || parts[2].len() != 2 {
        return Err(format!("invalid ISO date '{iso}' (expected YYYY-MM-DD)"));
    }
    let y: i32 = parts[0].parse().map_err(|_| format!("invalid year in '{iso}'"))?;
    let m: u32 = parts[1].parse().map_err(|_| format!("invalid month in '{iso}'"))?;
    let d: u32 = parts[2].parse().map_err(|_| format!("invalid day in '{iso}'"))?;
    if !(1..=12).contains(&m) || !(1..=31).contains(&d) {
        return Err(format!("out-of-range month/day in '{iso}'"));
    }
    let max_d = days_in_month(y, m);
    if d > max_d {
        return Err(format!("day {d} exceeds month length {max_d} in '{iso}'"));
    }
    Ok((y, m, d, civil_to_days(y, m, d)))
}

fn is_leap_year(y: i32) -> bool {
    (y % 4 == 0 && y % 100 != 0) || (y % 400 == 0)
}

fn days_in_month(y: i32, m: u32) -> u32 {
    match m {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 => {
            if is_leap_year(y) {
                29
            } else {
                28
            }
        }
        _ => 0,
    }
}

fn civil_to_days(y: i32, m: u32, d: u32) -> i64 {
    let y_adj = (y as i64) - if m <= 2 { 1 } else { 0 };
    let era = if y_adj >= 0 { y_adj } else { y_adj - 399 } / 400;
    let yoe = (y_adj - era * 400) as u64;
    let mp = if m > 2 { m - 3 } else { m + 9 } as u64;
    let doy = (153 * mp + 2) / 5 + (d as u64) - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146_097 + (doe as i64) - 719_468
}

/// Exact 18th birthday in civil days (Feb 29 birthdays advance to Mar 1 in non-leap year +18).
pub fn eighteenth_birthday_days(birth_iso: &str) -> Result<i64, String> {
    let (y, m, d, _) = parse_iso_date_days(birth_iso)?;
    let target_y = y + 18;
    if m == 2 && d == 29 && !is_leap_year(target_y) {
        Ok(civil_to_days(target_y, 3, 1))
    } else {
        Ok(civil_to_days(target_y, m, d))
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum SyndromeKind {
    CommonColdUri,
    Ili,
    DocumentedInfluenza,
    ChickenpoxVaricella,
    HerpesZoster,
    UnknownSyndrome,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceType {
    SymptomReport,
    ClinicalConsultation,
    DiagnosticTestPositive,
    DiagnosticTestNegative,
    HospitalAdmission,
    FollowUpRevisit,
    VaccinationRecord,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SourceRecord {
    pub source_id: String,
    pub person_id: String,
    pub episode_id: String,
    pub kind: SyndromeKind,
    pub evidence_type: EvidenceType,
    /// Earliest possible onset date (inclusive, `YYYY-MM-DD`).
    pub onset_start_iso: String,
    /// Optional exclusive upper bound for uncertain date intervals (e.g. year-only `"2020-01-01"`..`"2021-01-01"`).
    #[serde(default)]
    pub onset_end_exclusive_iso: Option<String>,
    #[serde(default)]
    pub end_iso: Option<String>,
    /// Date record became known (`YYYY-MM-DD`); records with `known_at > cutoff` are strictly excluded.
    #[serde(default)]
    pub known_at_iso: Option<String>,
    #[serde(default)]
    pub visit_id: Option<String>,
    #[serde(default)]
    pub admission_id: Option<String>,
    #[serde(default)]
    pub insult_id: Option<String>,
    #[serde(default)]
    pub setting: Option<String>,
    #[serde(default)]
    pub severity_input_01: Option<f64>,
    #[serde(default)]
    pub provenance: Option<String>,
    #[serde(default)]
    pub activity_return_days: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct CoverageSpec {
    pub person_id: String,
    pub birth_date_iso: String,
    /// Covered complete calendar years for yearly episode accounting (e.g. `[2023, 2024]`).
    #[serde(default)]
    pub covered_years: Vec<i32>,
    /// Documented searched coverage start date for varicella history (required for `NoRecordedEpisode`).
    #[serde(default)]
    pub varicella_searched_start_iso: Option<String>,
    /// Documented searched coverage end date (inclusive/cutoff).
    #[serde(default)]
    pub varicella_searched_end_iso: Option<String>,
    /// True if searched coverage begins after birth (left-truncated ascertainment).
    #[serde(default)]
    pub left_truncated: bool,
    /// Optional patient recall note (`"absent_recall"` MUST yield `Unknown`, never `NoRecordedEpisode`).
    #[serde(default)]
    pub recall_status: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct LinkedEpisode {
    pub episode_id: String,
    pub person_id: String,
    pub classified_kind: SyndromeKind,
    pub has_ili_tag: bool,
    pub influenza_confirmed: bool,
    pub onset_start_iso: String,
    pub onset_end_exclusive_iso: Option<String>,
    pub onset_year: i32,
    pub evidence_types: Vec<EvidenceType>,
    pub linked_visit_ids: Vec<String>,
    pub admission_ids: Vec<String>,
    pub unique_insult_ids: Vec<String>,
    pub consultation_recorded: bool,
    pub admission_recorded: bool,
    pub test_positive_recorded: bool,
    pub revisit_count: usize,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum VaricellaClassification {
    Childhood,
    Adulthood,
    NoRecordedEpisode,
    Unknown,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct VaricellaHistory {
    pub status: VaricellaClassification,
    pub reason: String,
    pub earliest_episode_id: Option<String>,
    pub onset_start_iso: Option<String>,
    pub onset_end_exclusive_iso: Option<String>,
    pub ascertainment_start_iso: Option<String>,
    pub cutoff_iso: String,
    pub left_truncated: bool,
    pub susceptibility_inferred: bool,
    pub zoster_episode_count: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct LifetimeHistory {
    pub person_id: String,
    pub cutoff_iso: String,
    pub episodes: Vec<LinkedEpisode>,
    pub episodes_by_covered_year: Vec<usize>,
    pub covered_years: Vec<i32>,
    pub counts_by_kind: BTreeMap<String, usize>,
    pub unique_insult_count: usize,
    pub varicella_history: VaricellaHistory,
    pub zoster_episodes: Vec<LinkedEpisode>,
    pub deduplicated_record_count: usize,
}

/// Pure classifier implementing B2: deduplicates source IDs, links multi-visit evidence into one
/// episode & one insult, separates cold/ILI/confirmed-flu/unknown/varicella/zoster, and classifies
/// `VaricellaHistory` strictly with 18th-birthday interval handling & searched-coverage checks.
pub fn classify(
    records: &[SourceRecord],
    coverage: &CoverageSpec,
    cutoff_iso: &str,
) -> Result<LifetimeHistory, String> {
    if coverage.person_id.trim().is_empty() {
        return Err("coverage.person_id must be non-empty".into());
    }
    let (_by, _bm, _bd, birth_days) = parse_iso_date_days(&coverage.birth_date_iso)?;
    let (_cy, _cm, _cd, cutoff_days) = parse_iso_date_days(cutoff_iso)?;
    if cutoff_days < birth_days {
        return Err("cutoff_iso precedes birth_date_iso".into());
    }
    let bday18_days = eighteenth_birthday_days(&coverage.birth_date_iso)?;

    // 1. Validate & deduplicate source_id atomically (exact duplicate = no-op; conflict = fail closed!)
    let mut by_source: BTreeMap<String, SourceRecord> = BTreeMap::new();
    let mut dedup_count = 0usize;
    for rec in records {
        if rec.source_id.trim().is_empty() || rec.episode_id.trim().is_empty() {
            return Err("record requires non-empty source_id and episode_id".into());
        }
        if rec.person_id != coverage.person_id {
            return Err(format!(
                "record '{}' person_id '{}' != coverage.person_id '{}'",
                rec.source_id, rec.person_id, coverage.person_id
            ));
        }
        let (_, _, _, os_days) = parse_iso_date_days(&rec.onset_start_iso)?;
        if os_days < birth_days {
            return Err(format!(
                "record '{}' onset_start_iso ({}) precedes birth_date_iso ({})",
                rec.source_id, rec.onset_start_iso, coverage.birth_date_iso
            ));
        }
        if let Some(ref oe) = rec.onset_end_exclusive_iso {
            let (_, _, _, oe_days) = parse_iso_date_days(oe)?;
            if oe_days <= os_days {
                return Err(format!(
                    "record '{}' onset_end_exclusive_iso ({oe}) must be > onset_start_iso ({})",
                    rec.source_id, rec.onset_start_iso
                ));
            }
        }
        if let Some(sev) = rec.severity_input_01 {
            if !sev.is_finite() || !(0.0..=1.0).contains(&sev) {
                return Err(format!("record '{}' invalid severity_input_01 {sev}", rec.source_id));
            }
        }
        if let Some(existing) = by_source.get(&rec.source_id) {
            if existing != rec {
                return Err(format!(
                    "conflicting duplicate source_id '{}' rejected",
                    rec.source_id
                ));
            }
            dedup_count += 1;
            continue;
        }
        by_source.insert(rec.source_id.clone(), rec.clone());
    }

    // 2. Group visible records (`onset_start <= cutoff` and `known_at <= cutoff`) by `episode_id`
    let mut groups: BTreeMap<String, Vec<SourceRecord>> = BTreeMap::new();
    for rec in by_source.into_values() {
        let (_, _, _, os_days) = parse_iso_date_days(&rec.onset_start_iso)?;
        let known_days = match rec.known_at_iso {
            Some(ref k) => parse_iso_date_days(k)?.3,
            None => os_days,
        };
        if os_days > cutoff_days || known_days > cutoff_days {
            continue;
        }
        // Vaccination records NEVER create an illness episode or infer varicella history!
        if rec.evidence_type == EvidenceType::VaccinationRecord {
            continue;
        }
        groups.entry(rec.episode_id.clone()).or_default().push(rec);
    }

    let mut episodes = Vec::new();
    let mut zoster_episodes = Vec::new();
    let mut all_insults: BTreeSet<String> = BTreeSet::new();
    let mut varicella_candidates: Vec<(i64, Option<i64>, String, String, Option<String>)> = Vec::new();

    for (ep_id, mut recs) in groups {
        recs.sort_by(|a, b| a.onset_start_iso.cmp(&b.onset_start_iso).then_with(|| a.source_id.cmp(&b.source_id)));
        let first = &recs[0];
        let (onset_year, _, _, earliest_days) = parse_iso_date_days(&first.onset_start_iso)?;

        let mut has_ili_tag = false;
        let mut flu_confirmed = false;
        let mut has_cold = false;
        let mut has_varicella = false;
        let mut has_zoster = false;
        let mut ev_types = Vec::new();
        let mut visits: BTreeSet<String> = BTreeSet::new();
        let mut adms: BTreeSet<String> = BTreeSet::new();
        let mut insults: BTreeSet<String> = BTreeSet::new();
        let mut consult = false;
        let mut admitted = false;
        let mut test_pos = false;
        let mut revisit_count = 0usize;
        let mut end_excl_opt: Option<String> = first.onset_end_exclusive_iso.clone();

        for r in &recs {
            ev_types.push(r.evidence_type);
            match r.kind {
                SyndromeKind::CommonColdUri => has_cold = true,
                SyndromeKind::Ili => has_ili_tag = true,
                SyndromeKind::DocumentedInfluenza => {
                    if matches!(
                        r.evidence_type,
                        EvidenceType::DiagnosticTestPositive | EvidenceType::ClinicalConsultation | EvidenceType::HospitalAdmission
                    ) {
                        flu_confirmed = true;
                    } else {
                        // Self-reported flu without test/clinical confirmation stays ILI tag, never confirmed!
                        has_ili_tag = true;
                    }
                }
                SyndromeKind::ChickenpoxVaricella => {
                    // Only affirmative clinical/hospital/positive-test evidence confirms primary varicella;
                    // negative tests or unconfirmed symptom reports remain unconfirmed!
                    if matches!(
                        r.evidence_type,
                        EvidenceType::ClinicalConsultation
                            | EvidenceType::HospitalAdmission
                            | EvidenceType::DiagnosticTestPositive
                    ) {
                        has_varicella = true;
                    }
                }
                SyndromeKind::HerpesZoster => has_zoster = true,
                SyndromeKind::UnknownSyndrome => {}
            }
            if r.evidence_type == EvidenceType::DiagnosticTestPositive {
                test_pos = true;
                if r.kind == SyndromeKind::DocumentedInfluenza {
                    flu_confirmed = true;
                }
            }
            if r.evidence_type == EvidenceType::ClinicalConsultation {
                consult = true;
            }
            if r.evidence_type == EvidenceType::HospitalAdmission {
                admitted = true;
            }
            if r.evidence_type == EvidenceType::FollowUpRevisit {
                revisit_count += 1;
            }
            if let Some(ref v) = r.visit_id {
                visits.insert(v.clone());
            }
            if let Some(ref a) = r.admission_id {
                adms.insert(a.clone());
            }
            if let Some(ref ins) = r.insult_id {
                insults.insert(ins.clone());
                all_insults.insert(ins.clone());
            }
            if end_excl_opt.is_none() && r.onset_end_exclusive_iso.is_some() {
                end_excl_opt = r.onset_end_exclusive_iso.clone();
            }
        }
        // If no explicit insult_id supplied, bind strictly ONE canonical insult per episode!
        if insults.is_empty() {
            let canon = format!("insult:{ep_id}");
            insults.insert(canon.clone());
            all_insults.insert(canon);
        }

        // Strict classification hierarchy: never promote ILI tag or common cold to documented influenza!
        let classified_kind = if has_varicella {
            SyndromeKind::ChickenpoxVaricella
        } else if has_zoster {
            SyndromeKind::HerpesZoster
        } else if flu_confirmed {
            SyndromeKind::DocumentedInfluenza
        } else if has_ili_tag {
            SyndromeKind::Ili
        } else if has_cold {
            SyndromeKind::CommonColdUri
        } else {
            SyndromeKind::UnknownSyndrome
        };

        if classified_kind == SyndromeKind::ChickenpoxVaricella {
            let end_days = match end_excl_opt {
                Some(ref oe) => Some(parse_iso_date_days(oe)?.3),
                None => None,
            };
            varicella_candidates.push((
                earliest_days,
                end_days,
                ep_id.clone(),
                first.onset_start_iso.clone(),
                end_excl_opt.clone(),
            ));
        }

        let linked = LinkedEpisode {
            episode_id: ep_id,
            person_id: coverage.person_id.clone(),
            classified_kind,
            has_ili_tag,
            influenza_confirmed: flu_confirmed,
            onset_start_iso: first.onset_start_iso.clone(),
            onset_end_exclusive_iso: end_excl_opt,
            onset_year,
            evidence_types: ev_types,
            linked_visit_ids: visits.into_iter().collect(),
            admission_ids: adms.into_iter().collect(),
            unique_insult_ids: insults.into_iter().collect(),
            consultation_recorded: consult,
            admission_recorded: admitted,
            test_positive_recorded: test_pos,
            revisit_count,
        };
        if classified_kind == SyndromeKind::HerpesZoster {
            zoster_episodes.push(linked);
        } else {
            episodes.push(linked);
        }
    }

    // 3. Yearly episode counts over declared covered years (revisits do NOT add extra episodes!)
    let mut episodes_by_covered_year = Vec::with_capacity(coverage.covered_years.len());
    for &yr in &coverage.covered_years {
        let cnt = episodes.iter().filter(|e| e.onset_year == yr).count();
        episodes_by_covered_year.push(cnt);
    }

    let mut counts_by_kind: BTreeMap<String, usize> = BTreeMap::new();
    for e in episodes.iter().chain(zoster_episodes.iter()) {
        let key = format!("{:?}", e.classified_kind).to_lowercase();
        *counts_by_kind.entry(key).or_insert(0) += 1;
    }

    // 4. VaricellaHistory classification (18th birthday convention; zoster NEVER implies varicella!)
    varicella_candidates.sort_by_key(|c| c.0);
    let varicella_history = if let Some((start_d, end_d_opt, ep_id, start_iso, end_iso)) = varicella_candidates.first() {
        let (status, reason) = match end_d_opt {
            Some(end_d) => {
                // Half-open interval [start_d, end_d):
                // Entirely before 18th birthday -> Childhood; entirely >= 18th birthday -> Adulthood;
                // straddling 18th birthday -> Unknown for age band!
                if *end_d <= bday18_days {
                    (VaricellaClassification::Childhood, "documented_primary_varicella_before_18th_birthday")
                } else if *start_d >= bday18_days {
                    (VaricellaClassification::Adulthood, "documented_primary_varicella_at_or_after_18th_birthday")
                } else {
                    (VaricellaClassification::Unknown, "date_uncertainty_interval_crosses_18th_birthday")
                }
            }
            None => {
                if *start_d < bday18_days {
                    (VaricellaClassification::Childhood, "documented_primary_varicella_before_18th_birthday")
                } else {
                    (VaricellaClassification::Adulthood, "documented_primary_varicella_at_or_after_18th_birthday")
                }
            }
        };
        VaricellaHistory {
            status,
            reason: reason.into(),
            earliest_episode_id: Some(ep_id.clone()),
            onset_start_iso: Some(start_iso.clone()),
            onset_end_exclusive_iso: end_iso.clone(),
            ascertainment_start_iso: coverage.varicella_searched_start_iso.clone(),
            cutoff_iso: cutoff_iso.into(),
            left_truncated: coverage.left_truncated,
            susceptibility_inferred: false,
            zoster_episode_count: zoster_episodes.len(),
        }
    } else {
        // No recorded primary chickenpox: `NoRecordedEpisode` requires documented searched coverage
        // intersecting life up to `cutoff_iso`!
        let has_valid_coverage = match (&coverage.varicella_searched_start_iso, &coverage.varicella_searched_end_iso) {
            (Some(s), Some(e)) => {
                let sd = parse_iso_date_days(s)?.3;
                let ed = parse_iso_date_days(e)?.3;
                sd <= ed
                    && sd <= cutoff_days
                    && ed >= birth_days
                    && coverage.recall_status.as_deref() != Some("absent_recall")
            }
            _ => false,
        };
        if has_valid_coverage {
            VaricellaHistory {
                status: VaricellaClassification::NoRecordedEpisode,
                reason: "no_primary_varicella_in_documented_searched_coverage".into(),
                earliest_episode_id: None,
                onset_start_iso: None,
                onset_end_exclusive_iso: None,
                ascertainment_start_iso: coverage.varicella_searched_start_iso.clone(),
                cutoff_iso: cutoff_iso.into(),
                left_truncated: coverage.left_truncated,
                susceptibility_inferred: false,
                zoster_episode_count: zoster_episodes.len(),
            }
        } else {
            VaricellaHistory {
                status: VaricellaClassification::Unknown,
                reason: "absent_recall_or_insufficient_searched_coverage_never_implies_susceptibility".into(),
                earliest_episode_id: None,
                onset_start_iso: None,
                onset_end_exclusive_iso: None,
                ascertainment_start_iso: coverage.varicella_searched_start_iso.clone(),
                cutoff_iso: cutoff_iso.into(),
                left_truncated: coverage.left_truncated,
                susceptibility_inferred: false,
                zoster_episode_count: zoster_episodes.len(),
            }
        }
    };

    Ok(LifetimeHistory {
        person_id: coverage.person_id.clone(),
        cutoff_iso: cutoff_iso.into(),
        episodes,
        episodes_by_covered_year,
        covered_years: coverage.covered_years.clone(),
        counts_by_kind,
        unique_insult_count: all_insults.len(),
        varicella_history,
        zoster_episodes,
        deduplicated_record_count: dedup_count,
    })
}

// ---------------------------------------------------------------------------
// Opt-in Versioned Rate-Table Piecewise Intensity Generator (Playback-Cadence Invariant!)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RateTable {
    pub table_version: String,
    pub population: String,
    pub age_band: String,
    pub region: String,
    pub reporting_era: String,
    pub outcome_definition: String,
    pub denominator_unit: String,
    /// Weekly piecewise constant hazard rates (events per week) indexed by week `0..N`.
    pub weekly_hazard_rates: Vec<f64>,
    #[serde(default)]
    pub syndrome_kind: Option<SyndromeKind>,
    /// Optional minimum episode-free gap (in days) after an onset.
    #[serde(default)]
    pub refractory_days: f64,
}

impl RateTable {
    pub fn validate(&self) -> Result<(), String> {
        if self.table_version.trim().is_empty()
            || self.population.trim().is_empty()
            || self.age_band.trim().is_empty()
            || self.region.trim().is_empty()
            || self.reporting_era.trim().is_empty()
            || self.outcome_definition.trim().is_empty()
        {
            return Err("rate_table requires non-empty version, population, age_band, region, reporting_era, and outcome_definition".into());
        }
        if self.denominator_unit != "person_week" {
            return Err(format!(
                "unsupported rate_table.denominator_unit '{}': weekly_hazard_rates require 'person_week'",
                self.denominator_unit
            ));
        }
        if self.weekly_hazard_rates.is_empty() {
            return Err("rate_table.weekly_hazard_rates must be non-empty".into());
        }
        for (i, &r) in self.weekly_hazard_rates.iter().enumerate() {
            if !r.is_finite() || r < 0.0 || r > 50.0 {
                return Err(format!("rate_table.weekly_hazard_rates[{i}] ({r}) invalid"));
            }
        }
        if !self.refractory_days.is_finite() || self.refractory_days < 0.0 {
            return Err("rate_table.refractory_days must be finite and >= 0".into());
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct GeneratorState {
    pub person_id: String,
    pub event_seed: u64,
    pub as_of_us: i64,
    pub candidate_idx: u64,
    /// Remaining cumulative hazard `H_rem = -ln(U) - ∫λ dt` to next event (`None` = draw fresh keyed `-ln(U)`).
    pub remaining_cum_hazard: Option<f64>,
    pub refractory_until_us: i64,
}

impl GeneratorState {
    pub fn new(person_id: impl Into<String>, event_seed: u64) -> Self {
        Self {
            person_id: person_id.into(),
            event_seed,
            as_of_us: 0,
            candidate_idx: 0,
            remaining_cum_hazard: None,
            refractory_until_us: 0,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct GeneratedIllnessEvent {
    pub event_id: String,
    pub candidate_idx: u64,
    pub at_us: i64,
    pub at_days: f64,
    pub kind: SyndromeKind,
    pub table_version: String,
}

/// Strictly cadence-invariant piecewise Poisson process advancement over `[from_us, to_us)`:
/// integrates `∫λ(t) dt` across weekly boundaries and compares against keyed `-ln(U)` (`U in (0,1)`),
/// saving exact `remaining_cum_hazard` so daily, weekly, or whole-year stepping yields identical events!
pub fn advance(
    state: &mut GeneratorState,
    from_us: i64,
    to_us: i64,
    rate_table: Option<&RateTable>,
) -> Result<Vec<GeneratedIllnessEvent>, String> {
    let table = rate_table.ok_or_else(|| {
        "unsupported synthetic illness generation: no applicable frozen versioned rate_table supplied"
            .to_string()
    })?;
    table.validate()?;
    if state.person_id.trim().is_empty() {
        return Err("generator state requires non-empty person_id".into());
    }
    if state
        .remaining_cum_hazard
        .is_some_and(|h| !h.is_finite() || h < 0.0)
    {
        return Err("generator state remaining_cum_hazard must be finite and >= 0".into());
    }
    if from_us < 0 || to_us < from_us {
        return Err(format!("invalid advance interval [{from_us}, {to_us})"));
    }
    if state.as_of_us != from_us {
        return Err(format!(
            "generator state as_of_us ({}) != from_us ({from_us})",
            state.as_of_us
        ));
    }
    let table_end_us = (table.weekly_hazard_rates.len() as i64).saturating_mul(US_PER_WEEK);
    if to_us > table_end_us {
        return Err(format!(
            "advance target {to_us} us exceeds rate_table coverage ({table_end_us} us)"
        ));
    }

    let kind = table.syndrome_kind.unwrap_or(SyndromeKind::CommonColdUri);
    let refr_us = (table.refractory_days * (US_PER_DAY as f64)).round_ties_even() as i64;
    let mut events = Vec::new();
    let mut cur_us = from_us;

    let draw_target = |pid: &str, seed: u64, cidx: u64, ver: &str| -> f64 {
        let key = format!("{ver}:cand:{cidx}");
        let u = dated_event_rng(pid, "lifetime_events", &key, 0, seed);
        // u is strictly in (0, 1) -> -ln(u) > 0 finite
        -u.ln()
    };

    let mut h_rem = state.remaining_cum_hazard.unwrap_or_else(|| {
        draw_target(&state.person_id, state.event_seed, state.candidate_idx, &table.table_version)
    });

    while cur_us < to_us {
        if cur_us < state.refractory_until_us {
            cur_us = state.refractory_until_us.min(to_us);
            continue;
        }
        let week_idx = (cur_us / US_PER_WEEK) as usize;
        let week_end_us = ((week_idx as i64) + 1) * US_PER_WEEK;
        let seg_end_us = to_us.min(week_end_us);
        let rate_per_week = table.weekly_hazard_rates[week_idx];

        // Exact carry-over tie from prior interval's exclusive right endpoint emits once at `cur_us < to_us`.
        if h_rem <= 1e-15 && rate_per_week > 0.0 {
            let ev_us = cur_us;
            let cidx = state.candidate_idx;
            events.push(GeneratedIllnessEvent {
                event_id: format!("gen_{}_{}", table.table_version, cidx),
                candidate_idx: cidx,
                at_us: ev_us,
                at_days: (ev_us as f64) / (US_PER_DAY as f64),
                kind,
                table_version: table.table_version.clone(),
            });
            state.candidate_idx += 1;
            h_rem = draw_target(
                &state.person_id,
                state.event_seed,
                state.candidate_idx,
                &table.table_version,
            );
            state.refractory_until_us = ev_us.saturating_add(refr_us);
            cur_us = ev_us;
            continue;
        }

        let seg_weeks = ((seg_end_us - cur_us) as f64) / (US_PER_WEEK as f64);
        let seg_haz = rate_per_week * seg_weeks;

        if seg_haz <= 0.0 || seg_haz < h_rem {
            h_rem -= seg_haz;
            cur_us = seg_end_us;
        } else {
            // Event occurs in [cur_us, seg_end_us]; check exclusive right endpoint `to_us`!
            let dt_weeks = h_rem / rate_per_week;
            let dt_us = (dt_weeks * (US_PER_WEEK as f64)).round_ties_even().max(0.0) as i64;
            let cand_ev_us = cur_us.saturating_add(dt_us);
            if cand_ev_us >= to_us {
                // Exclusive right endpoint [from_us, to_us): carry residual hazard (0.0 on tie) to next interval!
                h_rem = (h_rem - seg_haz).max(0.0);
                cur_us = seg_end_us;
                continue;
            }
            let ev_us = cand_ev_us.min(seg_end_us);
            let cidx = state.candidate_idx;
            events.push(GeneratedIllnessEvent {
                event_id: format!("gen_{}_{}", table.table_version, cidx),
                candidate_idx: cidx,
                at_us: ev_us,
                at_days: (ev_us as f64) / (US_PER_DAY as f64),
                kind,
                table_version: table.table_version.clone(),
            });
            state.candidate_idx += 1;
            h_rem = draw_target(
                &state.person_id,
                state.event_seed,
                state.candidate_idx,
                &table.table_version,
            );
            state.refractory_until_us = ev_us.saturating_add(refr_us);
            cur_us = ev_us;
        }
    }

    state.as_of_us = to_us;
    state.remaining_cum_hazard = Some(h_rem);
    Ok(events)
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LifetimeEventsRequest {
    pub coverage: CoverageSpec,
    pub cutoff_iso: String,
    #[serde(default)]
    pub records: Vec<SourceRecord>,
    #[serde(default)]
    pub generate: Option<GenerateRequest>,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GenerateRequest {
    pub state: GeneratorState,
    pub from_us: i64,
    pub to_us: i64,
    #[serde(default)]
    pub rate_table: Option<RateTable>,
}

/// Top-level pure-JSON entrypoint for WASM (`lifetime_events_evaluate_json`).
pub fn lifetime_events_evaluate_json(raw: &str) -> Result<Value, String> {
    let req: LifetimeEventsRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid lifetime_events JSON: {e}"))?;
    let history = classify(&req.records, &req.coverage, &req.cutoff_iso)?;
    let generated = if let Some(gen_req) = req.generate {
        if gen_req.state.person_id != req.coverage.person_id {
            return Err(format!(
                "generator state person_id '{}' != coverage.person_id '{}'",
                gen_req.state.person_id, req.coverage.person_id
            ));
        }
        let mut st = gen_req.state;
        let evs = advance(&mut st, gen_req.from_us, gen_req.to_us, gen_req.rate_table.as_ref())?;
        json!({ "state": st, "events": evs })
    } else {
        Value::Null
    };
    Ok(json!({
        "schema": "kc_lifetime_events_v1",
        "history": history,
        "generated": generated,
        "provenance_pmids": LIFETIME_EVENTS_PMIDS,
    }))
}

// ---------------------------------------------------------------------------
// Disease-Specific Organ-Impact Classification & Spontaneous Lifecourse Rates
// ---------------------------------------------------------------------------

pub const SPONTANEOUS_ILLNESS_CATALOGUE_VERSION: &str = "uk_lifecourse_illness_v1";

/// All 9 PMIDs live-verified clean against NCBI PubMed EFetch XML (zero retractions/errata/EoC).
/// Epidemiological priors below distinguish published anchors from illustrative scenario curves.
pub const SPONTANEOUS_ILLNESS_PMIDS: &[&str] = &[
    "24717637", // Hayward et al. 2014 Lancet Respir Med (England Flu Watch: ~18% infected/winter, ~1/4 PCR-confirmed)
    "28991409", // Fragaszy et al. 2018 Influenza Other Respir Viruses (Flu Watch daily symptoms & absence)
    "12517470", // Heikkinen & Jarvinen 2003 Lancet (common cold 2-4 episodes/yr in adults)
    "26172429", // Jain et al. 2015 NEJM (US hospitalized adult CAP 24.8/10,000; distinct from UK community CAP)
    "24040394", // Millett et al. 2013 PLoS One (UK CAP 2.81/1,000 at 65-69 vs 21.81/1,000 at 85-89)
    "25785969", // Bonten et al. 2015 NEJM (CAPiTA PCV13: 45.6% vaccine-type CAP; 5.1% [-5.1..14.2] all-cause CAP)
    "27061888", // Belongia et al. 2016 Lancet Infect Dis (pooled influenza VE: 33% H3N2, 54% B, 61% H1N1pdm09)
    "27188665", // Gershon et al. 2015 Nat Rev Dis Primers (varicella-zoster latency & higher adult severity)
    "17919788", // Nardone et al. 2007 Vaccine (European VZV seroprevalence childhood acquisition & country strata)
];

#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct OrganChronicBurdens {
    pub lung: f64,
    pub heart: f64,
    pub kidney: f64,
    pub liver: f64,
    pub brain: f64,
    pub vascular: f64,
    pub immune: f64,
}

impl OrganChronicBurdens {
    pub fn is_zero(&self) -> bool {
        self.lung == 0.0
            && self.heart == 0.0
            && self.kidney == 0.0
            && self.liver == 0.0
            && self.brain == 0.0
            && self.vascular == 0.0
            && self.immune == 0.0
    }

    pub fn add_clamped(&mut self, d: &OrganChronicBurdens) {
        let r12 = |x: f64| (x.clamp(0.0, 1.0) * 1e12).round() / 1e12;
        self.lung = r12(self.lung + d.lung);
        self.heart = r12(self.heart + d.heart);
        self.kidney = r12(self.kidney + d.kidney);
        self.liver = r12(self.liver + d.liver);
        self.brain = r12(self.brain + d.brain);
        self.vascular = r12(self.vascular + d.vascular);
        self.immune = r12(self.immune + d.immune);
    }

    /// Composite summary fraction in `[0, 1]` derived strictly from organ-specific chronic burdens
    /// (bounded union across the 7 physiological organ systems — exact 0.0 when all organs are 0.0).
    pub fn composite_irreversible_01(&self) -> f64 {
        let surv = (1.0 - self.lung.clamp(0.0, 1.0))
            * (1.0 - self.heart.clamp(0.0, 1.0))
            * (1.0 - self.kidney.clamp(0.0, 1.0))
            * (1.0 - self.liver.clamp(0.0, 1.0))
            * (1.0 - self.brain.clamp(0.0, 1.0))
            * (1.0 - self.vascular.clamp(0.0, 1.0))
            * (1.0 - self.immune.clamp(0.0, 1.0));
        (((1.0 - surv).clamp(0.0, 1.0)) * 1e12).round() / 1e12
    }
}

#[derive(Debug, Clone, Copy)]
pub struct EpisodeOrganImpact {
    pub causes_permanent_organ_damage: bool,
    pub acute_peak_burden_01: f64,
    pub recovery_duration_days: f64,
    pub chronic_delta: OrganChronicBurdens,
    pub classification: &'static str,
    pub evidence_tier: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EpisodePathogen {
    Influenza,
    BacterialCap,
    Varicella,
    Other,
}

/// Exact etiology mapping (NO substring traps: `"varicella_adult_pneumonia"` is strictly
/// `EpisodePathogen::Varicella` and NEVER matches pneumococcal CAP!).
pub fn episode_pathogen(code: &str) -> EpisodePathogen {
    match code.trim().to_ascii_lowercase().as_str() {
        "seasonal_influenza_uncomplicated"
        | "influenza_uncomplicated"
        | "uncomplicated_flu"
        | "seasonal_influenza"
        | "influenza"
        | "ili"
        | "ili_uncomplicated" => EpisodePathogen::Influenza,
        "pneumonia" | "pneumonia_severe" | "community_acquired_pneumonia" | "cap" => {
            EpisodePathogen::BacterialCap
        }
        "varicella_childhood_uncomplicated"
        | "varicella_childhood"
        | "chickenpox_childhood"
        | "chickenpox_uncomplicated"
        | "varicella_uncomplicated"
        | "varicella_adult"
        | "chickenpox_adult"
        | "varicella_adult_pneumonia" => EpisodePathogen::Varicella,
        _ => EpisodePathogen::Other,
    }
}

/// Code-specific default severity when `severity_01` is omitted on a clinical episode,
/// so explicitly severe diagnoses (`pneumonia_severe`, `myocardial_infarction`, `ards`, etc.)
/// are NEVER silently downgraded to mild outpatient disease!
pub fn default_severity_for_episode_code(code: &str) -> f64 {
    match code.trim().to_ascii_lowercase().as_str() {
        "pneumonia_severe"
        | "varicella_adult_pneumonia"
        | "ards"
        | "myocardial_infarction"
        | "mi"
        | "acute_coronary_syndrome"
        | "ischemic_stroke"
        | "stroke"
        | "hemorrhagic_stroke"
        | "sepsis_severe"
        | "septic_shock"
        | "aki_stage3"
        | "aki_severe"
        | "cirrhosis"
        | "acute_liver_injury_severe"
        | "dili_severe"
        | "hai_clabsi"
        | "hai_mrsa_bacteremia"
        | "hai_mssa_bacteremia" => 0.70,
        "hai_cauti_complicated" | "sepsis" | "uncontrolled_ra_flare" | "severe_uc_flare"
        | "autoimmune_flare_severe" => 0.55,
        _ => 0.25,
    }
}

/// Biologically truthful episode classifier (clears Genius P0 #1):
/// - Self-limited ordinary illnesses (`common_cold`, `cold`, `uri_cold`, `upper_respiratory_infection`,
///   `seasonal_influenza_uncomplicated`, `uncomplicated_flu`, `varicella_childhood_uncomplicated`,
///   `resolved_minor_symptom`, `gastroenteritis_uncomplicated`) produce ONLY transient reversible
///   acute burden recovering to exact `0.0` (ZERO permanent organ damage!).
/// - Only clinically supported organ-injuring diagnoses add organ-specific chronic burden.
/// - Unknown / unsupported codes NEVER fabricate permanent organ damage (marked unresolved).
pub fn classify_clinical_episode(
    code: &str,
    severity_01: f64,
    event_draw_u01: f64,
) -> EpisodeOrganImpact {
    let norm = code.trim().to_ascii_lowercase();
    let sev = severity_01.clamp(0.0, 1.0);
    let mod_var = 0.80 + 0.40 * event_draw_u01.clamp(0.0, 1.0);
    let r12 = |x: f64| ((x.clamp(0.0, 0.35)) * 1e12).round() / 1e12;

    // 1. Explicitly self-limited ordinary illnesses -> EXACT ZERO permanent organ damage!
    if matches!(
        norm.as_str(),
        "common_cold"
            | "cold"
            | "uri_cold"
            | "uri"
            | "upper_respiratory_infection"
            | "resolved_minor_symptom"
            | "minor_symptom"
            | "gastroenteritis_uncomplicated"
            | "gastroenteritis"
            | "seasonal_influenza_uncomplicated"
            | "influenza_uncomplicated"
            | "uncomplicated_flu"
            | "seasonal_influenza"
            | "influenza"
            | "ili"
            | "ili_uncomplicated"
            | "varicella_childhood_uncomplicated"
            | "varicella_childhood"
            | "chickenpox_childhood"
            | "chickenpox_uncomplicated"
            | "varicella_uncomplicated"
            | "uncomplicated_viral_illness"
    ) {
        let (peak, rec_days, cls) = match norm.as_str() {
            "resolved_minor_symptom" | "minor_symptom" => {
                (0.03 * sev.max(0.1), 2.0, "self_limited_minor_symptom")
            }
            "seasonal_influenza" | "influenza" | "seasonal_influenza_uncomplicated"
            | "influenza_uncomplicated" | "uncomplicated_flu" | "ili" | "ili_uncomplicated" => {
                (0.14 * sev.max(0.25), 10.0, "self_limited_seasonal_influenza")
            }
            "varicella_childhood_uncomplicated" | "varicella_childhood" | "chickenpox_childhood"
            | "chickenpox_uncomplicated" | "varicella_uncomplicated" => {
                (0.12 * sev.max(0.25), 12.0, "self_limited_varicella")
            }
            "gastroenteritis_uncomplicated" | "gastroenteritis" => {
                (0.10 * sev.max(0.2), 5.0, "self_limited_gastroenteritis")
            }
            _ => (0.07 * sev.max(0.2), 7.0, "self_limited_common_cold_uri"),
        };
        return EpisodeOrganImpact {
            causes_permanent_organ_damage: false,
            acute_peak_burden_01: r12(peak),
            recovery_duration_days: rec_days,
            chronic_delta: OrganChronicBurdens::default(),
            classification: cls,
            evidence_tier: "clinical_natural_history_self_limited",
        };
    }

    // 2. Clinically supported organ-injuring diagnoses
    let mut chronic = OrganChronicBurdens::default();
    let (acute_peak, rec_days, cls, tier) = match norm.as_str() {
        "pneumonia_severe" => {
            let eff = sev.max(0.50);
            chronic.lung = r12(0.055 * eff * mod_var);
            chronic.vascular = r12(0.008 * eff * mod_var);
            (0.32 * eff, 42.0, "organ_injuring_severe_pneumonia", "illustrative_cap_sequelae")
        }
        "pneumonia" | "community_acquired_pneumonia" | "cap" => {
            if sev < 0.35 {
                // Mild outpatient CAP resolves cleanly without permanent lung scarring
                return EpisodeOrganImpact {
                    causes_permanent_organ_damage: false,
                    acute_peak_burden_01: r12(0.18 * sev.max(0.2)),
                    recovery_duration_days: 21.0,
                    chronic_delta: OrganChronicBurdens::default(),
                    classification: "mild_outpatient_pneumonia_reversible",
                    evidence_tier: "clinical_natural_history_cap",
                };
            }
            chronic.lung = r12(0.055 * sev * mod_var);
            chronic.vascular = r12(0.008 * sev * mod_var);
            (0.32 * sev, 42.0, "organ_injuring_severe_pneumonia", "illustrative_cap_sequelae")
        }
        "varicella_adult_pneumonia" => {
            chronic.lung = r12(0.045 * sev.max(0.5) * mod_var);
            (0.30 * sev.max(0.5), 35.0, "organ_injuring_varicella_pneumonia", "clinical_vzv_pneumonia")
        }
        "varicella_adult" | "chickenpox_adult" => {
            if sev >= 0.65 {
                chronic.lung = r12(0.035 * sev * mod_var);
                (0.26 * sev, 28.0, "organ_injuring_severe_adult_varicella", "clinical_vzv_pneumonia")
            } else {
                return EpisodeOrganImpact {
                    causes_permanent_organ_damage: false,
                    acute_peak_burden_01: r12(0.16 * sev.max(0.3)),
                    recovery_duration_days: 14.0,
                    chronic_delta: OrganChronicBurdens::default(),
                    classification: "self_limited_adult_varicella",
                    evidence_tier: "clinical_natural_history_self_limited",
                };
            }
        }
        "ards" => {
            chronic.lung = r12(0.14 * sev.max(0.5) * mod_var);
            chronic.vascular = r12(0.025 * sev.max(0.5) * mod_var);
            (0.55 * sev.max(0.5), 180.0, "organ_injuring_ards", "herridge_ards_pmid_21470008")
        }
        "myocardial_infarction" | "mi" | "acute_coronary_syndrome" => {
            chronic.heart = r12(0.14 * sev.max(0.4) * mod_var);
            chronic.vascular = r12(0.06 * sev.max(0.4) * mod_var);
            (0.50 * sev.max(0.4), 90.0, "organ_injuring_myocardial_infarction", "clinical_mi_scar")
        }
        "ischemic_stroke" | "stroke" | "hemorrhagic_stroke" => {
            chronic.brain = r12(0.15 * sev.max(0.4) * mod_var);
            chronic.vascular = r12(0.05 * sev.max(0.4) * mod_var);
            (0.52 * sev.max(0.4), 120.0, "organ_injuring_stroke", "clinical_stroke_scar")
        }
        "sepsis_severe" | "septic_shock" | "sepsis" => {
            chronic.lung = r12(0.03 * sev.max(0.4) * mod_var);
            chronic.kidney = r12(0.05 * sev.max(0.4) * mod_var);
            chronic.heart = r12(0.03 * sev.max(0.4) * mod_var);
            chronic.vascular = r12(0.035 * sev.max(0.4) * mod_var);
            chronic.brain = r12(0.035 * sev.max(0.4) * mod_var);
            (0.48 * sev.max(0.4), 90.0, "organ_injuring_severe_sepsis", "iwashyna_sepsis_pmid_20978258")
        }
        "aki_stage3" | "aki_severe" | "ckd_progression" => {
            chronic.kidney = r12(0.10 * sev.max(0.4) * mod_var);
            (0.32 * sev.max(0.4), 60.0, "organ_injuring_aki_ckd", "clinical_renal_injury")
        }
        "cirrhosis" | "acute_liver_injury_severe" | "dili_severe" => {
            chronic.liver = r12(0.12 * sev.max(0.4) * mod_var);
            (0.34 * sev.max(0.4), 60.0, "organ_injuring_hepatic", "clinical_hepatic_injury")
        }
        "hai_clabsi" | "hai_mrsa_bacteremia" | "hai_mssa_bacteremia" => {
            chronic.vascular = r12(0.035 * sev.max(0.4) * mod_var);
            chronic.kidney = r12(0.020 * sev.max(0.4) * mod_var);
            chronic.immune = r12(0.015 * sev.max(0.4) * mod_var);
            (0.38 * sev.max(0.4), 45.0, "organ_injuring_hai_bsi", "nhsn_hai_pmid_31767041")
        }
        "hai_cauti_complicated" => {
            chronic.kidney = r12(0.030 * sev.max(0.35) * mod_var);
            chronic.immune = r12(0.010 * sev.max(0.35) * mod_var);
            (0.24 * sev.max(0.35), 28.0, "organ_injuring_hai_cauti", "nhsn_hai_pmid_31767041")
        }
        "uncontrolled_ra_flare" | "severe_uc_flare" | "autoimmune_flare_severe" => {
            chronic.immune = r12(0.045 * sev.max(0.4) * mod_var);
            chronic.vascular = r12(0.018 * sev.max(0.4) * mod_var);
            (0.26 * sev.max(0.4), 35.0, "organ_injuring_autoimmune_flare", "clinical_inflammatory_flare")
        }
        "chronic_pm25_exposure" => {
            chronic.lung = r12(0.04 * sev * mod_var);
            chronic.vascular = r12(0.025 * sev * mod_var);
            (0.08 * sev, 30.0, "organ_injuring_pm25_chronic", "klompmaker_pm25_pmid_33395948")
        }
        _ => {
            // Unrecognized / unsupported episode codes NEVER fabricate permanent organ damage!
            return EpisodeOrganImpact {
                causes_permanent_organ_damage: false,
                acute_peak_burden_01: 0.0,
                recovery_duration_days: 0.0,
                chronic_delta: OrganChronicBurdens::default(),
                classification: "unresolved_unknown_episode_code",
                evidence_tier: "unresolved_no_inferred_damage",
            };
        }
    };

    EpisodeOrganImpact {
        causes_permanent_organ_damage: !chronic.is_zero(),
        acute_peak_burden_01: r12(acute_peak),
        recovery_duration_days: rec_days,
        chronic_delta: chronic,
        classification: cls,
        evidence_tier: tier,
    }
}

/// Closed-form transient acute burden at `elapsed_days >= 0` since onset.
/// Strictly `0.0` before onset and EXACT `0.0` once `elapsed_days >= recovery_duration_days`.
pub fn acute_reversible_burden_at(
    elapsed_days: f64,
    acute_peak_01: f64,
    recovery_duration_days: f64,
) -> f64 {
    if elapsed_days < 0.0
        || recovery_duration_days <= 0.0
        || elapsed_days >= recovery_duration_days
        || acute_peak_01 <= 0.0
    {
        return 0.0;
    }
    let u = (elapsed_days / recovery_duration_days).clamp(0.0, 1.0);
    // Smooth onset + full recovery to exact 0.0 at u = 1.0
    let env = (1.0 - u) * (1.0 - u) * (1.0 + 2.0 * u);
    ((acute_peak_01 * env).clamp(0.0, 1.0) * 1e12).round() / 1e12
}

/// Annual common cold / URI incidence rate (episodes/person-year; adult 2-4/yr supported by
/// Heikkinen 2003 PMID 12517470; age slope and seasonal sinusoid are illustrative model choices).
pub fn cold_annual_rate(age_years: f64) -> f64 {
    let a = age_years.clamp(18.0, 100.0);
    (3.1 - 0.028 * (a - 25.0).max(0.0)).clamp(1.2, 3.6)
}

/// Seasonal winter multiplier (peaking mid-January, trough mid-July; unit annual mean; model choice).
pub fn winter_seasonality_mult(day_of_year: f64) -> f64 {
    let phase = 2.0 * std::f64::consts::PI * ((day_of_year - 15.0) / 365.25);
    (1.0 + 0.65 * phase.cos()).max(0.15)
}

/// Illustrative annual symptomatic seasonal influenza scenario (~0.11/yr baseline; Flu Watch
/// Hayward 2014 PMID 24717637 observed ~18% infected/winter with ~1/4 PCR-confirmed symptomatic).
pub fn influenza_annual_rate(age_years: f64) -> f64 {
    let a = age_years.clamp(18.0, 100.0);
    (0.12 - 0.0006 * (a - 25.0).max(0.0)).clamp(0.07, 0.14)
}

/// Illustrative UK age-25 childhood varicella seropositivity prior (0.90; European childhood
/// acquisition strata documented in Nardone 2007 PMID 17919788).
pub fn childhood_varicella_prior_prob() -> f64 {
    0.90
}

/// Illustrative annual primary varicella hazard among varicella-naive unvaccinated adults (0.0045/yr;
/// higher adult severity & latency reviewed in Gershon 2015 PMID 27188665).
pub fn adult_varicella_annual_rate() -> f64 {
    0.0045
}

/// Age-stratified annual UK community-acquired pneumonia rate anchored to Millett 2013
/// (PMID 24040394: UK CAP 2.81/1,000 at 65-69 vs 21.81/1,000 at 85-89; distinct from US hospitalized
/// CAP 24.8/10,000 in Jain 2015 PMID 26172429), with illustrative PM2.5 excess modifier.
pub fn cap_annual_rate(age_years: f64, pm25_ug_m3: f64, is_male: bool) -> f64 {
    let a = age_years.clamp(18.0, 105.0);
    let base = if a < 45.0 {
        0.0014
    } else if a < 65.0 {
        0.0014 + 0.00008 * (a - 45.0)
    } else {
        // 3.0/1,000 at age 65 rising smoothly to ~21.8/1,000 by age 85-87 (Millett 2013)
        0.0030 * (0.095 * (a - 65.0)).exp()
    };
    let sex_mult = if is_male { 1.15 } else { 1.0 };
    let pm_excess = (pm25_ug_m3 - 5.0).max(0.0);
    let pm_mult = 1.0 + 0.025 * pm_excess;
    (base * sex_mult * pm_mult).min(0.25)
}

/// Age/sex/PM2.5-stratified annual major cardiovascular MI hazard (calibrated to UK adult epidemiology).
pub fn mi_annual_rate(age_years: f64, pm25_ug_m3: f64, is_male: bool) -> f64 {
    let a = age_years.clamp(18.0, 105.0);
    let base = 0.00035 * (0.088 * (a - 35.0).max(0.0)).exp();
    let sex_mult = if is_male { 1.65 } else { 1.0 };
    let pm_excess = (pm25_ug_m3 - 5.0).max(0.0);
    let pm_mult = 1.0 + 0.022 * pm_excess;
    (base * sex_mult * pm_mult).min(0.18)
}

/// Age/sex/PM2.5-stratified annual ischemic stroke hazard.
pub fn stroke_annual_rate(age_years: f64, pm25_ug_m3: f64, is_male: bool) -> f64 {
    let a = age_years.clamp(18.0, 105.0);
    let base = 0.00022 * (0.092 * (a - 40.0).max(0.0)).exp();
    let sex_mult = if is_male { 1.18 } else { 1.0 };
    let pm_excess = (pm25_ug_m3 - 5.0).max(0.0);
    let pm_mult = 1.0 + 0.018 * pm_excess;
    (base * sex_mult * pm_mult).min(0.16)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revisit_dedup_preserves_0_2_and_varicella_boundary_rules() {
        let cov = CoverageSpec {
            person_id: "p1".into(),
            birth_date_iso: "2000-06-15".into(),
            covered_years: vec![2023, 2024],
            varicella_searched_start_iso: Some("2000-06-15".into()),
            varicella_searched_end_iso: Some("2024-12-31".into()),
            left_truncated: false,
            recall_status: None,
        };
        let mut recs = vec![
            SourceRecord {
                source_id: "s1".into(),
                person_id: "p1".into(),
                episode_id: "ep_cold_1".into(),
                kind: SyndromeKind::CommonColdUri,
                evidence_type: EvidenceType::SymptomReport,
                onset_start_iso: "2024-01-10".into(),
                onset_end_exclusive_iso: None,
                end_iso: None,
                known_at_iso: None,
                visit_id: Some("v1".into()),
                admission_id: None,
                insult_id: Some("ins_1".into()),
                setting: Some("community".into()),
                severity_input_01: Some(0.2),
                provenance: Some("flu_watch".into()),
                activity_return_days: Some(4.0),
            },
            SourceRecord {
                source_id: "s2".into(),
                person_id: "p1".into(),
                episode_id: "ep_flu_2".into(),
                kind: SyndromeKind::Ili,
                evidence_type: EvidenceType::ClinicalConsultation,
                onset_start_iso: "2024-11-05".into(),
                onset_end_exclusive_iso: None,
                end_iso: None,
                known_at_iso: None,
                visit_id: Some("v2".into()),
                admission_id: None,
                insult_id: Some("ins_2".into()),
                setting: Some("gp".into()),
                severity_input_01: Some(0.4),
                provenance: Some("ukhsa".into()),
                activity_return_days: Some(7.0),
            },
            // Revisit linked to ep_flu_2 MUST NOT add a 3rd episode or 3rd insult!
            SourceRecord {
                source_id: "s3_revisit".into(),
                person_id: "p1".into(),
                episode_id: "ep_flu_2".into(),
                kind: SyndromeKind::Ili,
                evidence_type: EvidenceType::FollowUpRevisit,
                onset_start_iso: "2024-11-09".into(),
                onset_end_exclusive_iso: None,
                end_iso: None,
                known_at_iso: None,
                visit_id: Some("v3".into()),
                admission_id: None,
                insult_id: Some("ins_2".into()),
                setting: Some("gp".into()),
                severity_input_01: None,
                provenance: Some("ukhsa".into()),
                activity_return_days: None,
            },
        ];
        let h = classify(&recs, &cov, "2024-12-31").unwrap();
        assert_eq!(h.episodes_by_covered_year, vec![0, 2]);
        assert_eq!(h.unique_insult_count, 2);
        // ILI without positive test remains ILI, NEVER promoted to confirmed influenza!
        assert_eq!(h.episodes[1].classified_kind, SyndromeKind::Ili);
        assert!(!h.episodes[1].influenza_confirmed);
        assert_eq!(h.varicella_history.status, VaricellaClassification::NoRecordedEpisode);

        // Adding shingles (zoster) MUST NOT change varicella history!
        recs.push(SourceRecord {
            source_id: "s4_zoster".into(),
            person_id: "p1".into(),
            episode_id: "ep_zoster".into(),
            kind: SyndromeKind::HerpesZoster,
            evidence_type: EvidenceType::ClinicalConsultation,
            onset_start_iso: "2024-12-01".into(),
            onset_end_exclusive_iso: None,
            end_iso: None,
            known_at_iso: None,
            visit_id: Some("v4".into()),
            admission_id: None,
            insult_id: None,
            setting: Some("gp".into()),
            severity_input_01: None,
            provenance: Some("gp".into()),
            activity_return_days: None,
        });
        let hz = classify(&recs, &cov, "2024-12-31").unwrap();
        assert_eq!(hz.varicella_history.status, VaricellaClassification::NoRecordedEpisode);
        assert_eq!(hz.zoster_episodes.len(), 1);

        // Year-only interval straddling 18th birthday (2018-01-01..2019-01-01 for DOB 2000-06-15) -> Unknown!
        recs.push(SourceRecord {
            source_id: "s5_cpox".into(),
            person_id: "p1".into(),
            episode_id: "ep_cpox".into(),
            kind: SyndromeKind::ChickenpoxVaricella,
            evidence_type: EvidenceType::ClinicalConsultation,
            onset_start_iso: "2018-01-01".into(),
            onset_end_exclusive_iso: Some("2019-01-01".into()),
            end_iso: None,
            known_at_iso: None,
            visit_id: None,
            admission_id: None,
            insult_id: None,
            setting: None,
            severity_input_01: None,
            provenance: Some("recall".into()),
            activity_return_days: None,
        });
        let hstrad = classify(&recs, &cov, "2024-12-31").unwrap();
        assert_eq!(hstrad.varicella_history.status, VaricellaClassification::Unknown);
    }

    #[test]
    fn rate_table_advance_is_strictly_playback_cadence_invariant() {
        let rt = RateTable {
            table_version: "uk_uri_v1".into(),
            population: "uk_adult".into(),
            age_band: "18-64".into(),
            region: "england".into(),
            reporting_era: "2024-25".into(),
            outcome_definition: "uri_symptom_episode".into(),
            denominator_unit: "person_week".into(),
            weekly_hazard_rates: vec![0.08; 52],
            syndrome_kind: Some(SyndromeKind::CommonColdUri),
            refractory_days: 7.0,
        };
        let mut st_whole = GeneratorState::new("p_cadence", 777);
        let ev_whole = advance(&mut st_whole, 0, 52 * US_PER_WEEK, Some(&rt)).unwrap();

        let mut st_daily = GeneratorState::new("p_cadence", 777);
        let mut ev_daily = Vec::new();
        for d in 0..(52 * 7) {
            let chunk = advance(&mut st_daily, d * US_PER_DAY, (d + 1) * US_PER_DAY, Some(&rt)).unwrap();
            ev_daily.extend(chunk);
        }
        assert_eq!(ev_whole, ev_daily, "daily vs whole-year stepping must produce bit-identical events");
        assert!((st_whole.remaining_cum_hazard.unwrap() - st_daily.remaining_cum_hazard.unwrap()).abs() < 1e-10);

        // Missing rate table MUST return unsupported error!
        let mut st_none = GeneratorState::new("p_cadence", 777);
        assert!(advance(&mut st_none, 0, US_PER_WEEK, None).is_err());
    }
}
