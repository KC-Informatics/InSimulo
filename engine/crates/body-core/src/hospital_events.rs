//! B3 · Hospitals, indwelling devices, NHSN 2025 CAUTI/CLABSI surveillance & Staph separation (`hospital_events.rs`).
//!
//! Pure-Rust, read-only inpatient clinical & surveillance replay implementing Section C
//! and WAVE_BC_IMPLEMENTATION_SPEC.md B3:
//! - Adult acute inpatient wards (`daily_census` denominator only; other settings return explicit unsupported).
//! - Exact NHSN 2025 Patient Safety Component Manual (chapters 2, 4, 7) calendar classifier:
//!   - 7-calendar-day Infection Window Period (IWP = `[test_day - 3, test_day + 3]`)
//!   - Date of Event (DOE = earliest qualifying criterion element inside IWP)
//!   - POA (`[admit - 2, admit + 1]`) vs HAI (`inpatient day >= 3`, i.e. `doe >= admit + 2`)
//!   - 14-day same-type Repeat Infection Timeframe (RIT, admit day = day 1 for pre-entry POA)
//!   - Device eligibility: `> 2` consecutive inpatient calendar days (`day - stretch_start >= 2`)
//!     AND present on `DOE` or `DOE - 1` (IUC day 1 = insertion or inpatient entry; Central line
//!     day 1 = first qualifying inpatient access, never imputing undocumented access; full
//!     calendar day free of device resets consecutive count; central-line eligibility ends at
//!     earlier of discharge and `removal_day + 1`).
//!   - Transfer/discharge day and next-day attribution to sending unit (first-location rule).
//!   - Cross-facility deduplication via `related_clinical_episode_id` (sending HAI + receiving POA
//!     never generate two clinical insults).
//! - Explicit separation of CAUTI, CLABSI, documented Staphylococcus clinical diagnosis/organism
//!   evidence, other infections, and noninfectious complications (never equating positive lab
//!   result alone with reportable case, never assuming catheter == Staph or staff attribution).
//! - Fixed daily census ward denominator (`patient_days`, `iuc_days`, `central_line_days`,
//!   overlapping devices of same type counted once per patient per census, including early &
//!   unaccessed device days): `1000 * attributed_cases / applicable_device_days`, utilisation
//!   `device_days / patient_days`, zero denominator -> `null` (`unavailable`).

use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum DeviceType {
    Iuc,
    CentralLine,
    Other,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum EventSite {
    Uti,
    Bsi,
    OtherInfection,
    NoninfectiousComplication,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum AdjudicationStatus {
    AdjudicatedQualifying,
    EvidenceOnlyPositive,
    ExcludedOrSecondary,
    Pending,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RuleEdition {
    pub edition: String,
    pub country: String,
    pub reporting_year: u32,
    /// Must be `"adult_acute_inpatient"` in v1; other settings return explicit unsupported error.
    pub care_setting: String,
    #[serde(default = "default_census_mode")]
    pub denominator_mode: String,
}

fn default_census_mode() -> String {
    "daily_census".into()
}

impl Default for RuleEdition {
    fn default() -> Self {
        Self {
            edition: "NHSN_2025_PSC_Ch2_Ch4_Ch7".into(),
            country: "US_NHSN_comparator".into(),
            reporting_year: 2025,
            care_setting: "adult_acute_inpatient".into(),
            denominator_mode: default_census_mode(),
        }
    }
}

impl RuleEdition {
    pub fn validate(&self) -> Result<(), String> {
        if self.care_setting != "adult_acute_inpatient" {
            return Err(format!(
                "unsupported hospital care_setting '{}': v1 supports adult_acute_inpatient daily_census only",
                self.care_setting
            ));
        }
        if self.denominator_mode != "daily_census" {
            return Err(format!(
                "unsupported denominator_mode '{}': v1 supports daily_census only",
                self.denominator_mode
            ));
        }
        if self.edition != "NHSN_2025_PSC_Ch2_Ch4_Ch7" && self.edition != "NHSN_2025" {
            return Err(format!(
                "unsupported surveillance edition '{}': v1 supports NHSN_2025_PSC_Ch2_Ch4_Ch7 only",
                self.edition
            ));
        }
        if self.country != "US_NHSN_comparator" {
            return Err(format!(
                "unsupported surveillance country '{}': v1 supports US_NHSN_comparator only",
                self.country
            ));
        }
        if self.reporting_year != 2025 {
            return Err(format!(
                "unsupported surveillance reporting_year {}: v1 supports 2025 NHSN rules only",
                self.reporting_year
            ));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Admission {
    pub encounter_id: String,
    pub person_id: String,
    pub facility_id: String,
    pub timezone: String,
    /// Facility-local inpatient admission calendar day (integer day index, e.g. 1).
    pub admitted_day: i64,
    pub indication: String,
    #[serde(default)]
    pub baseline_severity_01: Option<f64>,
    #[serde(default)]
    pub comorbidities: Vec<String>,
    #[serde(default)]
    pub pre_existing_conditions: Vec<String>,
    #[serde(default)]
    pub disposition: Option<String>,
    #[serde(default)]
    pub discharge_day: Option<i64>,
    #[serde(default)]
    pub death_day: Option<i64>,
    #[serde(default)]
    pub prior_encounter_id: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct LocationMovement {
    pub encounter_id: String,
    pub unit_id: String,
    /// Inclusive facility-local calendar day start.
    pub start_day: i64,
    /// Inclusive facility-local calendar day end.
    pub end_day: i64,
    #[serde(default)]
    pub transfer_pair_id: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct DeviceEpisode {
    pub device_episode_id: String,
    pub encounter_id: String,
    pub person_id: String,
    pub device_type: DeviceType,
    pub indication: String,
    #[serde(default)]
    pub indication_day: Option<i64>,
    /// Facility-local calendar day device was placed (or `present_at_entry` day).
    pub placed_day: i64,
    #[serde(default)]
    pub present_at_entry: bool,
    /// Required for CentralLine eligibility counting; `None` = never accessed during this admission!
    #[serde(default)]
    pub first_inpatient_access_day: Option<i64>,
    /// Inclusive facility-local calendar day device was removed (if removed before discharge/as_of).
    #[serde(default)]
    pub removed_day: Option<i64>,
    /// Optional explicit daily presence days (overrides `[placed_day..=removed_day]` if supplied).
    #[serde(default)]
    pub documented_presence_days: Option<Vec<i64>>,
    #[serde(default)]
    pub known_at_day: Option<i64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ClinicalSurveillanceRecord {
    pub diagnosis_id: String,
    pub encounter_id: String,
    pub person_id: String,
    pub site: EventSite,
    /// Qualifying diagnostic test day (anchors 7-day IWP `[test_day - 3, test_day + 3]`).
    pub qualifying_test_day: i64,
    /// Earliest qualifying criterion element day inside the 7-day IWP (becomes DOE).
    pub first_criterion_day: i64,
    /// Day the evidence/adjudication became known (strictly filtered by `as_of_day`).
    #[serde(default)]
    pub known_at_day: Option<i64>,
    pub adjudication: AdjudicationStatus,
    pub source: String,
    /// Optional explicit organism documented (e.g. `"staphylococcus_aureus"`, `"e_coli"`, `None`).
    /// Never inferred from catheter presence!
    #[serde(default)]
    pub documented_organism: Option<String>,
    /// True ONLY when a documented clinical Staphylococcus diagnosis is explicitly recorded.
    #[serde(default)]
    pub documented_staph_clinical_diagnosis: bool,
    /// Links sending HAI + receiving POA across facilities into ONE biological clinical episode.
    #[serde(default)]
    pub related_clinical_episode_id: Option<String>,
    #[serde(default)]
    pub criterion_ids: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ClassifiedEvent {
    pub diagnosis_id: String,
    pub encounter_id: String,
    pub person_id: String,
    pub site: EventSite,
    pub iwp_start_day: i64,
    pub iwp_end_day: i64,
    pub doe_day: i64,
    pub poa_or_hai: String,
    pub suppressed_by_14d_rit: bool,
    pub reportable_hai: bool,
    pub device_associated: Option<String>,
    pub device_eligibility_status: String,
    pub attributed_unit: Option<String>,
    pub transfer_next_day_attributed: bool,
    pub documented_organism: Option<String>,
    pub documented_staph_clinical_diagnosis: bool,
    pub documented_staph_organism: bool,
    pub related_clinical_episode_id: String,
    pub adjudication: AdjudicationStatus,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct WardDenominatorSummary {
    pub unit_id: String,
    pub patient_days: usize,
    pub iuc_days: usize,
    pub central_line_days: usize,
    pub cauti_cases: usize,
    pub clabsi_cases: usize,
    pub cauti_per_1000_iuc_days: Option<f64>,
    pub clabsi_per_1000_cl_days: Option<f64>,
    pub iuc_utilisation_ratio: Option<f64>,
    pub central_line_utilisation_ratio: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct HospitalSummary {
    pub schema: String,
    pub rules: RuleEdition,
    pub as_of_day: i64,
    pub admissions_count: usize,
    pub admissions_without_devices_count: usize,
    pub uncomplicated_device_episodes_count: usize,
    pub classified_events: Vec<ClassifiedEvent>,
    pub ward_summaries: Vec<WardDenominatorSummary>,
    pub unique_clinical_episodes_count: usize,
    pub staph_crosstab: BTreeMap<String, usize>,
}

/// Compute consecutive inpatient presence stretches for a device type on an encounter,
/// respecting full calendar days free of device resetting the consecutive day counter!
/// Returns `true` iff there exists an eligible stretch day `d in {doe, doe - 1}` where
/// `d` is inside a consecutive stretch of documented inpatient device presence starting at `s`
/// with `d - s >= 2` (i.e. `> 2` consecutive calendar days = day 3+) AND `d <= max_eligible_day`.
fn check_device_eligibility(
    device_type: DeviceType,
    devices: &[&DeviceEpisode],
    admit_day: i64,
    end_inpatient_day: i64,
    as_of_day: i64,
    doe_day: i64,
) -> (bool, &'static str, Vec<String>) {
    let mut eligible_presence_days: BTreeMap<i64, Vec<String>> = BTreeMap::new();
    let mut has_any_unaccessed_cl = false;

    for dev in devices {
        if dev.device_type != device_type {
            continue;
        }
        // Strict anti-leakage: future placement or future knowledge cannot count at `as_of_day`!
        let known = dev.known_at_day.unwrap_or(dev.placed_day);
        if dev.placed_day > as_of_day || known > as_of_day {
            continue;
        }

        let eff_start = match device_type {
            DeviceType::Iuc => {
                if dev.present_at_entry {
                    admit_day
                } else {
                    dev.placed_day.max(admit_day)
                }
            }
            DeviceType::CentralLine => {
                // NHSN 2025: central line eligibility counts strictly from first qualifying inpatient access!
                match dev.first_inpatient_access_day {
                    Some(acc) if acc <= as_of_day && acc >= admit_day => acc,
                    _ => {
                        has_any_unaccessed_cl = true;
                        continue;
                    }
                }
            }
            DeviceType::Other => dev.placed_day.max(admit_day),
        };

        let raw_end = dev.removed_day.unwrap_or(end_inpatient_day).min(end_inpatient_day).min(as_of_day);
        if raw_end < eff_start {
            continue;
        }

        if let Some(ref explicit_days) = dev.documented_presence_days {
            for &d in explicit_days {
                if d >= eff_start && d <= raw_end {
                    eligible_presence_days
                        .entry(d)
                        .or_default()
                        .push(dev.device_episode_id.clone());
                }
            }
        } else {
            for d in eff_start..=raw_end {
                eligible_presence_days
                    .entry(d)
                    .or_default()
                    .push(dev.device_episode_id.clone());
            }
        }
    }

    if eligible_presence_days.is_empty() {
        return if device_type == DeviceType::CentralLine && has_any_unaccessed_cl {
            (false, "central_line_not_accessed_inpatient", Vec::new())
        } else {
            (false, "no_eligible_device_present", Vec::new())
        };
    }

    // Build contiguous day stretches: any missing calendar day resets consecutive count!
    let days_vec: Vec<i64> = eligible_presence_days.keys().copied().collect();
    let mut stretches: Vec<(i64, i64)> = Vec::new();
    let mut s_start = days_vec[0];
    let mut s_prev = days_vec[0];
    for &d in &days_vec[1..] {
        if d == s_prev + 1 {
            s_prev = d;
        } else {
            stretches.push((s_start, s_prev));
            s_start = d;
            s_prev = d;
        }
    }
    stretches.push((s_start, s_prev));

    // Check NHSN rule: present on DOE or DOE - 1 with day - stretch_start >= 2 (>2 consecutive days)
    // AND for central line, eligibility ends at earlier of discharge and removal_day + 1 (automatically
    // satisfied because `d <= end_inpatient_day` and `doe <= d + 1` -> `doe <= end_inpatient_day` when inpatient!).
    let max_doe_allowed = if device_type == DeviceType::CentralLine {
        end_inpatient_day
    } else {
        end_inpatient_day + 1
    };
    if doe_day > max_doe_allowed {
        return (false, "doe_after_device_eligibility_window", Vec::new());
    }

    for &(st, en) in &stretches {
        for cand_day in [doe_day, doe_day - 1] {
            if cand_day >= st && cand_day <= en && (cand_day - st) >= 2 {
                // Collect only device episodes contributing to this implicated consecutive stretch.
                let mut implicated: BTreeSet<String> = BTreeSet::new();
                for d in st..=en {
                    if let Some(ids) = eligible_presence_days.get(&d) {
                        for id in ids {
                            implicated.insert(id.clone());
                        }
                    }
                }
                return (
                    true,
                    "eligible_gt2_consecutive_inpatient_days",
                    implicated.into_iter().collect(),
                );
            }
        }
    }

    (false, "ineligible_le2_consecutive_inpatient_days", Vec::new())
}

/// Pure hospital inpatient surveillance & denominator replay engine (`hospital_events.rs`).
pub fn replay(
    admissions: &[Admission],
    movements: &[LocationMovement],
    devices: &[DeviceEpisode],
    evidence: &[ClinicalSurveillanceRecord],
    rules: &RuleEdition,
    as_of_day: i64,
) -> Result<HospitalSummary, String> {
    rules.validate()?;

    // 1. Validate admissions & index by encounter_id
    let mut adm_by_id: BTreeMap<String, &Admission> = BTreeMap::new();
    for a in admissions {
        if a.encounter_id.trim().is_empty() || a.person_id.trim().is_empty() || a.facility_id.trim().is_empty() {
            return Err("admission requires non-empty encounter_id, person_id, facility_id".into());
        }
        if let Some(d) = a.discharge_day {
            if d < a.admitted_day {
                return Err(format!("admission '{}' discharge_day precedes admitted_day", a.encounter_id));
            }
        }
        if let Some(dd) = a.death_day {
            if dd < a.admitted_day {
                return Err(format!("admission '{}' death_day precedes admitted_day", a.encounter_id));
            }
        }
        if adm_by_id.insert(a.encounter_id.clone(), a).is_some() {
            return Err(format!("duplicate encounter_id '{}'", a.encounter_id));
        }
    }

    // 2. Validate location movements: strictly within admission & zero overlapping primary locations!
    let mut mov_by_enc: BTreeMap<String, Vec<&LocationMovement>> = BTreeMap::new();
    for m in movements {
        let adm = adm_by_id.get(&m.encounter_id).ok_or_else(|| {
            format!("movement references unknown encounter_id '{}'", m.encounter_id)
        })?;
        if m.unit_id.trim().is_empty() {
            return Err("location movement requires non-empty unit_id".into());
        }
        if m.end_day < m.start_day {
            return Err(format!("movement in '{}' has end_day < start_day", m.encounter_id));
        }
        let enc_end = adm
            .death_day
            .or(adm.discharge_day)
            .unwrap_or(as_of_day);
        if m.start_day < adm.admitted_day || m.end_day > enc_end.max(as_of_day) {
            return Err(format!(
                "movement [{}, {}] outside admission '{}' bounds",
                m.start_day, m.end_day, m.encounter_id
            ));
        }
        mov_by_enc.entry(m.encounter_id.clone()).or_default().push(m);
    }
    for (enc, mv_list) in &mut mov_by_enc {
        mv_list.sort_by_key(|m| (m.start_day, m.end_day));
        for w in mv_list.windows(2) {
            // Transfer day itself may be shared boundary (`w[0].end_day == w[1].start_day`),
            // but strict interior overlap (`w[1].start_day < w[0].end_day`) is rejected!
            if w[1].start_day < w[0].end_day {
                return Err(format!(
                    "overlapping primary ward locations in encounter '{}': {} [{},{}] vs {} [{},{}]",
                    enc, w[0].unit_id, w[0].start_day, w[0].end_day, w[1].unit_id, w[1].start_day, w[1].end_day
                ));
            }
        }
    }

    // 3. Validate devices & group by encounter_id (strictly bounded by as_of_day & death_day)
    let mut dev_by_enc: BTreeMap<String, Vec<&DeviceEpisode>> = BTreeMap::new();
    let mut seen_dev_ids: BTreeSet<String> = BTreeSet::new();
    for d in devices {
        let adm = adm_by_id.get(&d.encounter_id).ok_or_else(|| {
            format!("device '{}' references unknown encounter_id '{}'", d.device_episode_id, d.encounter_id)
        })?;
        if d.person_id != adm.person_id {
            return Err(format!("device '{}' person_id mismatch", d.device_episode_id));
        }
        if !seen_dev_ids.insert(d.device_episode_id.clone()) {
            return Err(format!("duplicate device_episode_id '{}'", d.device_episode_id));
        }
        if let Some(rem) = d.removed_day {
            if rem < d.placed_day {
                return Err(format!("device '{}' removed_day precedes placed_day", d.device_episode_id));
            }
        }
        if let Some(acc) = d.first_inpatient_access_day {
            if acc < d.placed_day && !d.present_at_entry {
                return Err(format!("device '{}' first_inpatient_access_day precedes placed_day", d.device_episode_id));
            }
        }
        dev_by_enc.entry(d.encounter_id.clone()).or_default().push(d);
    }

    // Helper: map (encounter, day) -> primary census unit (first-location rule if transfer on day)
    // and also resolve NHSN transfer/discharge next-day attribution!
    let resolve_unit_on_day = |enc_id: &str, day: i64| -> (Option<String>, bool) {
        let Some(mv_list) = mov_by_enc.get(enc_id) else {
            return (None, false);
        };
        // Check if DOE falls on transfer day or calendar day after transfer (sending-unit rule!)
        for w in mv_list.windows(2) {
            let transfer_day = w[0].end_day;
            if day == transfer_day || day == transfer_day + 1 {
                return (Some(w[0].unit_id.clone()), true);
            }
        }
        // Check discharge next-day attribution to last inpatient unit
        if let Some(last) = mv_list.last() {
            if day == last.end_day + 1 {
                return (Some(last.unit_id.clone()), true);
            }
        }
        for m in mv_list {
            if day >= m.start_day && day <= m.end_day {
                return (Some(m.unit_id.clone()), false);
            }
        }
        (None, false)
    };

    // 4. Daily census denominator aggregation per ward unit (patient-days, IUC-days, CL-days)
    // Overlapping lines of same type count ONCE per patient per daily census!
    // Early device days and lines present before first access ARE included in denominator!
    let mut unit_patient_days: BTreeMap<String, usize> = BTreeMap::new();
    let mut unit_iuc_days: BTreeMap<String, usize> = BTreeMap::new();
    let mut unit_cl_days: BTreeMap<String, usize> = BTreeMap::new();
    let mut admissions_without_devices_count = 0usize;

    for (enc_id, adm) in &adm_by_id {
        if adm.admitted_day > as_of_day {
            continue;
        }
        let enc_end = adm
            .death_day
            .or(adm.discharge_day)
            .unwrap_or(as_of_day)
            .min(as_of_day);
        let enc_devs = dev_by_enc.get(enc_id).map(|v| v.as_slice()).unwrap_or(&[]);
        let active_devs: Vec<&DeviceEpisode> = enc_devs
            .iter()
            .copied()
            .filter(|d| d.placed_day <= enc_end && d.known_at_day.unwrap_or(d.placed_day) <= as_of_day)
            .collect();
        if active_devs.is_empty() {
            admissions_without_devices_count += 1;
        }

        for day in adm.admitted_day..=enc_end {
            // Census unit for this inpatient day (first-location rule if transfer occurs on this day)
            let census_unit = mov_by_enc
                .get(enc_id)
                .and_then(|list| list.iter().find(|m| day >= m.start_day && day <= m.end_day))
                .map(|m| m.unit_id.clone())
                .unwrap_or_else(|| format!("{}:ward_default", adm.facility_id));
            *unit_patient_days.entry(census_unit.clone()).or_insert(0) += 1;

            let mut has_iuc_today = false;
            let mut has_cl_today = false;
            for dev in &active_devs {
                let present = if let Some(ref days) = dev.documented_presence_days {
                    days.contains(&day)
                } else {
                    let s = if dev.present_at_entry { adm.admitted_day } else { dev.placed_day };
                    let e = dev.removed_day.unwrap_or(enc_end).min(enc_end);
                    day >= s && day <= e
                };
                if present {
                    match dev.device_type {
                        DeviceType::Iuc => has_iuc_today = true,
                        DeviceType::CentralLine => has_cl_today = true,
                        DeviceType::Other => {}
                    }
                }
            }
            if has_iuc_today {
                *unit_iuc_days.entry(census_unit.clone()).or_insert(0) += 1;
            }
            if has_cl_today {
                *unit_cl_days.entry(census_unit).or_insert(0) += 1;
            }
        }
    }

    // 5. Classify clinical & surveillance records chronologically (strictly <= as_of_day & <= death_day)
    // Exact identical duplicate records replay idempotently; conflicting duplicates fail closed.
    let mut sorted_ev: Vec<&ClinicalSurveillanceRecord> = Vec::new();
    let mut seen_diag: BTreeMap<String, &ClinicalSurveillanceRecord> = BTreeMap::new();
    for ev in evidence {
        if let Some(prev) = seen_diag.get(&ev.diagnosis_id) {
            if *prev != ev {
                return Err(format!(
                    "conflicting duplicate diagnosis_id '{}'",
                    ev.diagnosis_id
                ));
            }
            continue;
        }
        let adm = adm_by_id.get(&ev.encounter_id).ok_or_else(|| {
            format!("record '{}' references unknown encounter_id '{}'", ev.diagnosis_id, ev.encounter_id)
        })?;
        if ev.person_id != adm.person_id {
            return Err(format!("record '{}' person_id mismatch", ev.diagnosis_id));
        }
        if let Some(k) = ev.known_at_day {
            if k < ev.qualifying_test_day {
                return Err(format!(
                    "record '{}' contradictory chronology: known_at_day ({k}) precedes qualifying_test_day ({})",
                    ev.diagnosis_id, ev.qualifying_test_day
                ));
            }
        }
        seen_diag.insert(ev.diagnosis_id.clone(), ev);
        let known = ev.known_at_day.unwrap_or(ev.qualifying_test_day);
        if known > as_of_day || ev.qualifying_test_day > as_of_day || ev.first_criterion_day > as_of_day {
            // Strict anti-leakage: no prospective leakage from later test or later confirmation!
            continue;
        }
        if let Some(dd) = adm.death_day {
            if ev.first_criterion_day > dd {
                // Death ends clinical onset timeline
                continue;
            }
        }
        sorted_ev.push(ev);
    }
    sorted_ev.sort_by(|a, b| {
        a.first_criterion_day
            .cmp(&b.first_criterion_day)
            .then_with(|| a.diagnosis_id.cmp(&b.diagnosis_id))
    });

    // Track 14-day same-type RIT per (encounter_id, site): list of active RIT end days
    let mut active_rit_ends: BTreeMap<(String, EventSite), i64> = BTreeMap::new();
    let mut unit_cauti_cases: BTreeMap<String, usize> = BTreeMap::new();
    let mut unit_clabsi_cases: BTreeMap<String, usize> = BTreeMap::new();
    let mut complicated_device_episode_ids: BTreeSet<String> = BTreeSet::new();
    let mut unique_clinical_episodes: BTreeSet<(String, String)> = BTreeSet::new();
    let mut staph_crosstab: BTreeMap<String, usize> = BTreeMap::new();
    let mut classified = Vec::with_capacity(sorted_ev.len());

    for ev in sorted_ev {
        let adm = adm_by_id[&ev.encounter_id];
        let enc_end = adm
            .death_day
            .or(adm.discharge_day)
            .unwrap_or(as_of_day)
            .min(as_of_day);
        let iwp_start = ev.qualifying_test_day - 3;
        let iwp_end = ev.qualifying_test_day + 3;
        if ev.first_criterion_day < iwp_start || ev.first_criterion_day > iwp_end {
            return Err(format!(
                "record '{}' first_criterion_day ({}) lies outside 7-day IWP [{iwp_start}, {iwp_end}]",
                ev.diagnosis_id, ev.first_criterion_day
            ));
        }
        let doe = ev.first_criterion_day;

        // POA: [admit - 2, admit + 1]; HAI: inpatient day >= 3 (doe >= admit + 2) within admission
        // attribution window (through discharge_day + 1 for NHSN next-day post-discharge attribution).
        let post_discharge_outside = adm.discharge_day.is_some_and(|d| doe > d + 1);
        let poa_or_hai = if post_discharge_outside {
            "post_discharge_outside_window"
        } else if doe >= adm.admitted_day - 2 && doe <= adm.admitted_day + 1 {
            "POA"
        } else if doe >= adm.admitted_day + 2 {
            "HAI"
        } else {
            "pre_admission_outside_poa"
        };

        // 14-day same-type RIT check (admit day = day 1 for pre-entry POA)
        let rit_key = (ev.encounter_id.clone(), ev.site);
        let suppressed_by_rit = if let Some(&rit_end) = active_rit_ends.get(&rit_key) {
            doe <= rit_end
        } else {
            false
        };

        let reportable_qualifying =
            ev.adjudication == AdjudicationStatus::AdjudicatedQualifying
                && matches!(ev.site, EventSite::Uti | EventSite::Bsi);
        if reportable_qualifying && !suppressed_by_rit && (poa_or_hai == "POA" || poa_or_hai == "HAI") {
            let rit_anchor = if poa_or_hai == "POA" && doe < adm.admitted_day {
                adm.admitted_day
            } else {
                doe
            };
            active_rit_ends.insert(rit_key, rit_anchor + 13);
        }

        let enc_devs = dev_by_enc.get(&ev.encounter_id).map(|v| v.as_slice()).unwrap_or(&[]);
        let (device_associated, elig_status) = if ev.adjudication != AdjudicationStatus::AdjudicatedQualifying {
            (None, "non_reportable_adjudication_status")
        } else if poa_or_hai != "HAI" {
            (None, "not_hai_poa_or_outside")
        } else if suppressed_by_rit {
            (None, "suppressed_by_14d_rit")
        } else {
            match ev.site {
                EventSite::Uti => {
                    let (ok, why, implicated) = check_device_eligibility(
                        DeviceType::Iuc,
                        enc_devs,
                        adm.admitted_day,
                        enc_end,
                        as_of_day,
                        doe,
                    );
                    if ok {
                        complicated_device_episode_ids.extend(implicated);
                        (Some("CAUTI".to_string()), why)
                    } else {
                        (None, why)
                    }
                }
                EventSite::Bsi => {
                    let (ok, why, implicated) = check_device_eligibility(
                        DeviceType::CentralLine,
                        enc_devs,
                        adm.admitted_day,
                        enc_end,
                        as_of_day,
                        doe,
                    );
                    if ok {
                        complicated_device_episode_ids.extend(implicated);
                        (Some("CLABSI".to_string()), why)
                    } else {
                        (None, why)
                    }
                }
                _ => (None, "not_device_surveillance_site"),
            }
        };

        let (attr_unit_opt, transfer_next_day) = resolve_unit_on_day(&ev.encounter_id, doe);
        let attr_unit = attr_unit_opt.unwrap_or_else(|| format!("{}:ward_default", adm.facility_id));
        let reportable_hai = reportable_qualifying && poa_or_hai == "HAI" && !suppressed_by_rit;

        if device_associated.as_deref() == Some("CAUTI") {
            *unit_cauti_cases.entry(attr_unit.clone()).or_insert(0) += 1;
        } else if device_associated.as_deref() == Some("CLABSI") {
            *unit_clabsi_cases.entry(attr_unit.clone()).or_insert(0) += 1;
        }

        // Cross-facility episode deduplication scoped by person_id (sending HAI + receiving POA -> 1 episode;
        // two different patients sharing a local episode ID remain 2 distinct clinical episodes!).
        let rel_ep = ev
            .related_clinical_episode_id
            .clone()
            .unwrap_or_else(|| format!("ep:{}", ev.diagnosis_id));
        if ev.adjudication == AdjudicationStatus::AdjudicatedQualifying {
            unique_clinical_episodes.insert((ev.person_id.clone(), rel_ep.clone()));
        }

        let doc_staph_org = ev
            .documented_organism
            .as_deref()
            .map(|o| o.to_lowercase().contains("staph"))
            .unwrap_or(false);
        let has_staph = ev.documented_staph_clinical_diagnosis || doc_staph_org;

        // Cross-tabulate Staph cleanly without ever equating catheter == Staph or microbiology == clinical diagnosis!
        let category = match device_associated.as_deref() {
            Some("CAUTI") => {
                if has_staph {
                    "cauti_with_documented_staph"
                } else {
                    "cauti_without_staph"
                }
            }
            Some("CLABSI") => {
                if has_staph {
                    "clabsi_with_documented_staph"
                } else {
                    "clabsi_without_staph"
                }
            }
            _ => match ev.site {
                EventSite::NoninfectiousComplication => "noninfectious_complication",
                _ if ev.adjudication == AdjudicationStatus::EvidenceOnlyPositive => "evidence_only_positive_non_reportable",
                _ if ev.documented_staph_clinical_diagnosis => "independent_documented_staph_non_device",
                _ if doc_staph_org => "documented_staph_organism_only_non_device",
                _ => "other_infection_non_device",
            },
        };
        *staph_crosstab.entry(category.to_string()).or_insert(0) += 1;

        classified.push(ClassifiedEvent {
            diagnosis_id: ev.diagnosis_id.clone(),
            encounter_id: ev.encounter_id.clone(),
            person_id: ev.person_id.clone(),
            site: ev.site,
            iwp_start_day: iwp_start,
            iwp_end_day: iwp_end,
            doe_day: doe,
            poa_or_hai: poa_or_hai.into(),
            suppressed_by_14d_rit: suppressed_by_rit,
            reportable_hai,
            device_associated,
            device_eligibility_status: elig_status.into(),
            attributed_unit: Some(attr_unit),
            transfer_next_day_attributed: transfer_next_day,
            documented_organism: ev.documented_organism.clone(),
            documented_staph_clinical_diagnosis: ev.documented_staph_clinical_diagnosis,
            documented_staph_organism: doc_staph_org,
            related_clinical_episode_id: rel_ep,
            adjudication: ev.adjudication,
        });
    }

    // Count uncomplicated device episodes (visible individual device episodes not implicated in any CAUTI/CLABSI)
    let mut uncomplicated_device_episodes_count = 0usize;
    for d in devices {
        if d.placed_day > as_of_day || d.known_at_day.unwrap_or(d.placed_day) > as_of_day {
            continue;
        }
        if !complicated_device_episode_ids.contains(&d.device_episode_id) {
            uncomplicated_device_episodes_count += 1;
        }
    }

    // Build ward denominator & rate summaries (zero denominator -> None / unavailable!)
    let mut all_units: BTreeSet<String> = unit_patient_days.keys().cloned().collect();
    for u in unit_cauti_cases.keys().chain(unit_clabsi_cases.keys()) {
        all_units.insert(u.clone());
    }
    let mut ward_summaries = Vec::with_capacity(all_units.len());
    for u in all_units {
        let pd = *unit_patient_days.get(&u).unwrap_or(&0);
        let iuc_d = *unit_iuc_days.get(&u).unwrap_or(&0);
        let cl_d = *unit_cl_days.get(&u).unwrap_or(&0);
        let cauti_c = *unit_cauti_cases.get(&u).unwrap_or(&0);
        let clabsi_c = *unit_clabsi_cases.get(&u).unwrap_or(&0);
        ward_summaries.push(WardDenominatorSummary {
            unit_id: u,
            patient_days: pd,
            iuc_days: iuc_d,
            central_line_days: cl_d,
            cauti_cases: cauti_c,
            clabsi_cases: clabsi_c,
            cauti_per_1000_iuc_days: if iuc_d > 0 {
                Some(1000.0 * (cauti_c as f64) / (iuc_d as f64))
            } else {
                None
            },
            clabsi_per_1000_cl_days: if cl_d > 0 {
                Some(1000.0 * (clabsi_c as f64) / (cl_d as f64))
            } else {
                None
            },
            iuc_utilisation_ratio: if pd > 0 {
                Some((iuc_d as f64) / (pd as f64))
            } else {
                None
            },
            central_line_utilisation_ratio: if pd > 0 {
                Some((cl_d as f64) / (pd as f64))
            } else {
                None
            },
        });
    }

    Ok(HospitalSummary {
        schema: "kc_hospital_events_v1".into(),
        rules: rules.clone(),
        as_of_day,
        admissions_count: admissions.len(),
        admissions_without_devices_count,
        uncomplicated_device_episodes_count,
        classified_events: classified,
        ward_summaries,
        unique_clinical_episodes_count: unique_clinical_episodes.len(),
        staph_crosstab,
    })
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HospitalReplayRequest {
    #[serde(default)]
    pub rules: RuleEdition,
    pub as_of_day: i64,
    #[serde(default)]
    pub admissions: Vec<Admission>,
    #[serde(default)]
    pub movements: Vec<LocationMovement>,
    #[serde(default)]
    pub devices: Vec<DeviceEpisode>,
    #[serde(default)]
    pub evidence: Vec<ClinicalSurveillanceRecord>,
}

/// Top-level pure-JSON entrypoint for WASM (`hospital_events_replay_json`).
pub fn hospital_events_replay_json(raw: &str) -> Result<Value, String> {
    let req: HospitalReplayRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid hospital_events JSON: {e}"))?;
    let summary = replay(
        &req.admissions,
        &req.movements,
        &req.devices,
        &req.evidence,
        &req.rules,
        req.as_of_day,
    )?;
    serde_json::to_value(summary).map_err(|e| format!("serialize hospital_events error: {e}"))
}

// ---------------------------------------------------------------------------
// Coupled Inpatient Admission, Device-Day & NHSN 2025 HAI Journey Simulator
// ---------------------------------------------------------------------------

/// Live-verified clean PMID for NHSN adult HAI pathogen distribution (note: simulated chronic
/// sequelae & device-day calendar below are illustrative mechanistic scenarios).
pub const HOSPITAL_EVENTS_PMIDS: &[&str] = &[
    "31767041", // Weiner-Lastinger et al. 2020 ICHE (NHSN adult HAI pathogen summary)
];

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct InpatientJourneySummary {
    pub encounter_id: String,
    pub trigger_episode_id: String,
    pub diagnosis: String,
    pub admit_at_us: i64,
    /// Observed discharge/censoring timestamp as-of the current clock (or death timestamp if died inpatient).
    pub discharge_at_us: i64,
    /// Observed elapsed inpatient days as-of `as_of_us` / death (never leaks future LOS before discharge!).
    pub los_days: u32,
    /// Observed elapsed IUC days as-of `as_of_us` / death.
    pub iuc_days: u32,
    /// Observed elapsed central-line days as-of `as_of_us` / death.
    pub central_line_days: u32,
    /// Observed NHSN-eligible IUC days strictly > 2 device days (`iuc_days.saturating_sub(2)`).
    #[serde(default)]
    pub eligible_iuc_days: u32,
    /// Observed NHSN-eligible central-line days strictly > 2 device days (`central_line_days.saturating_sub(2)`).
    #[serde(default)]
    pub eligible_central_line_days: u32,
    /// True ONLY once CAUTI onset (`>= admit_at_us + 3 days`, >2 device days) has actually occurred before cutoff/death.
    pub cauti_occurred: bool,
    /// True ONLY once CLABSI onset (`>= admit_at_us + 3 days`, >2 device days) has actually occurred before cutoff/death.
    pub clabsi_occurred: bool,
    pub hai_organism: Option<String>,
    pub halm_stability_days: f64,
    /// Active post-discharge recovery horizon (EXACT 0.0 while still inpatient or after in-hospital death!).
    pub post_discharge_recovery_days: f64,
    /// Current encounter disposition: `"inpatient_ongoing"` | `"discharged_alive"` | `"in_hospital_death"`.
    #[serde(default)]
    pub disposition: String,
    /// Actual HAI onset timestamp if observed (`None` when no HAI occurred by `as_of_us` / death).
    #[serde(default)]
    pub hai_onset_at_us: Option<i64>,
    #[serde(default)]
    pub severity_01: f64,
    #[serde(default)]
    pub planned_discharge_at_us: i64,
    #[serde(default)]
    pub planned_los_days: u32,
    #[serde(default)]
    pub planned_iuc_days: u32,
    #[serde(default)]
    pub planned_central_line_days: u32,
    #[serde(default)]
    pub planned_cauti: bool,
    #[serde(default)]
    pub planned_clabsi: bool,
    #[serde(default)]
    pub planned_hai_organism: Option<String>,
    #[serde(default)]
    pub planned_hai_onset_at_us: Option<i64>,
    #[serde(default)]
    pub planned_halm_stability_days: f64,
    #[serde(default)]
    pub planned_post_discharge_recovery_days: f64,
}

/// Deterministic inpatient journey generator coupled to severe spontaneous episodes.
/// Follows NHSN 2025 >2 consecutive inpatient device-day eligibility before HAI risk applies,
/// separating CAUTI, CLABSI, and organism identity (MRSA/MSSA/Enterobacterales).
pub fn simulate_inpatient_journey(
    person_id: &str,
    episode_id: &str,
    diagnosis: &str,
    severity_01: f64,
    age_years: f64,
    admit_at_us: i64,
    event_seed: u64,
) -> Option<InpatientJourneySummary> {
    let norm = diagnosis.trim().to_ascii_lowercase();
    let sev = severity_01.clamp(0.0, 1.0);
    let requires_admission = matches!(
        norm.as_str(),
        "pneumonia_severe"
            | "pneumonia"
            | "community_acquired_pneumonia"
            | "varicella_adult_pneumonia"
            | "ards"
            | "myocardial_infarction"
            | "ischemic_stroke"
            | "sepsis_severe"
            | "aki_stage3"
    ) && sev >= 0.45;
    if !requires_admission {
        return None;
    }

    let u_los = crate::longitudinal::dated_event_rng(person_id, "hosp_los", episode_id, 0, event_seed);
    let u_iuc = crate::longitudinal::dated_event_rng(person_id, "hosp_iuc", episode_id, 1, event_seed);
    let u_cl = crate::longitudinal::dated_event_rng(person_id, "hosp_cl", episode_id, 2, event_seed);
    let u_cauti =
        crate::longitudinal::dated_event_rng(person_id, "hosp_cauti", episode_id, 3, event_seed);
    let u_clabsi =
        crate::longitudinal::dated_event_rng(person_id, "hosp_clabsi", episode_id, 4, event_seed);
    let u_org = crate::longitudinal::dated_event_rng(person_id, "hosp_org", episode_id, 5, event_seed);

    let age_extra = ((age_years - 50.0).max(0.0) / 15.0) * 1.5;
    let base_los = match norm.as_str() {
        "ards" | "sepsis_severe" => 9.0 + 8.0 * sev,
        "ischemic_stroke" => 7.0 + 6.0 * sev,
        "myocardial_infarction" => 5.0 + 4.0 * sev,
        _ => 4.0 + 6.0 * sev,
    };
    let los_days = ((base_los + age_extra) * (0.75 + 0.50 * u_los)).round().clamp(2.0, 45.0) as u32;

    // Clinical indication for indwelling devices (strictly severity/diagnosis-gated!)
    let iuc_prob = (0.20 + 0.55 * sev + if age_years >= 70.0 { 0.12 } else { 0.0 }).clamp(0.0, 0.90);
    let iuc_days = if u_iuc < iuc_prob && los_days >= 3 {
        ((los_days as f64) * 0.72).round().clamp(2.0, los_days as f64) as u32
    } else {
        0
    };
    let cl_prob = if matches!(norm.as_str(), "sepsis_severe" | "ards" | "myocardial_infarction") || sev >= 0.75 {
        (0.25 + 0.50 * sev).clamp(0.0, 0.85)
    } else {
        0.05 * sev
    };
    let central_line_days = if u_cl < cl_prob && los_days >= 3 {
        ((los_days as f64) * 0.65).round().clamp(2.0, los_days as f64) as u32
    } else {
        0
    };

    // NHSN 2025 eligibility: > 2 consecutive inpatient device days before HAI hazard applies
    // Adult acute inpatient comparator rates: CAUTI ~1.4 / 1000 IUC-days, CLABSI ~0.95 / 1000 CL-days
    let elig_iuc = iuc_days.saturating_sub(2) as f64;
    let elig_cl = central_line_days.saturating_sub(2) as f64;
    let p_cauti = 1.0 - (-0.0014 * elig_iuc).exp();
    let p_clabsi = 1.0 - (-0.00095 * elig_cl).exp();
    let cauti_occurred = elig_iuc > 0.0 && u_cauti < p_cauti;
    let clabsi_occurred = elig_cl > 0.0 && u_clabsi < p_clabsi;

    let hai_organism = if clabsi_occurred {
        Some(if u_org < 0.22 {
            "MRSA".into()
        } else if u_org < 0.45 {
            "MSSA".into()
        } else {
            "Enterobacterales_or_CoNS".into()
        })
    } else if cauti_occurred {
        Some(if u_org < 0.68 {
            "Escherichia_coli_or_Enterobacterales".into()
        } else {
            "Enterococcus_or_Candida".into()
        })
    } else {
        None
    };

    let extra_hai_days = if clabsi_occurred {
        7
    } else if cauti_occurred {
        3
    } else {
        0
    };
    let total_los = (los_days + extra_hai_days).min(60);
    // Strict NHSN 2025 > 2 consecutive device days: HAI onset MUST be >= day 3 (strictly > 2 device days)
    // and <= actual device days; NEVER clamped earlier to any horizon!
    let u_onset = crate::longitudinal::dated_event_rng(person_id, "hosp_hai_onset", episode_id, 6, event_seed);
    let planned_hai_onset_at_us = if clabsi_occurred && central_line_days >= 3 {
        let span = central_line_days.saturating_sub(3);
        let onset_day = 3 + ((u_onset * (span as f64 + 1.0)).floor() as u32).min(span);
        Some(admit_at_us + (onset_day as i64) * crate::longitudinal::US_PER_DAY)
    } else if cauti_occurred && iuc_days >= 3 {
        let span = iuc_days.saturating_sub(3);
        let onset_day = 3 + ((u_onset * (span as f64 + 1.0)).floor() as u32).min(span);
        Some(admit_at_us + (onset_day as i64) * crate::longitudinal::US_PER_DAY)
    } else {
        None
    };

    let rec = crate::recovery::compute_post_discharge_recovery(
        &norm,
        sev,
        total_los,
        age_years,
        cauti_occurred || clabsi_occurred,
    );
    let planned_discharge_at_us = admit_at_us + (total_los as i64) * crate::longitudinal::US_PER_DAY;

    Some(InpatientJourneySummary {
        encounter_id: format!("enc_{episode_id}"),
        trigger_episode_id: episode_id.to_string(),
        diagnosis: norm,
        admit_at_us,
        discharge_at_us: admit_at_us,
        los_days: 0,
        iuc_days: 0,
        central_line_days: 0,
        eligible_iuc_days: 0,
        eligible_central_line_days: 0,
        cauti_occurred: false,
        clabsi_occurred: false,
        hai_organism: None,
        halm_stability_days: 0.0,
        post_discharge_recovery_days: 0.0,
        disposition: "inpatient_ongoing".into(),
        hai_onset_at_us: None,
        severity_01: sev,
        planned_discharge_at_us,
        planned_los_days: total_los,
        planned_iuc_days: iuc_days,
        planned_central_line_days: central_line_days,
        planned_cauti: cauti_occurred,
        planned_clabsi: clabsi_occurred,
        planned_hai_organism: hai_organism,
        planned_hai_onset_at_us,
        planned_halm_stability_days: rec.halm_stability_days,
        planned_post_discharge_recovery_days: rec.post_discharge_recovery_days,
    })
}

/// Update an inpatient journey's observable fields strictly as-of `as_of_us` (censored at `death_at_us`).
/// Guarantees zero future HAI/discharge leakage during active admission and zero post-discharge
/// recovery or completed LOS after in-hospital death!
pub fn update_inpatient_journey_observed(
    j: &mut InpatientJourneySummary,
    as_of_us: i64,
    death_at_us: Option<i64>,
) {
    let eff_us = death_at_us.map_or(as_of_us, |d| as_of_us.min(d));
    let elapsed_days = ((eff_us - j.admit_at_us).max(0) as f64) / (crate::longitudinal::US_PER_DAY as f64);
    let elapsed_whole = elapsed_days.floor().max(0.0) as u32;

    let hai_observed = j
        .planned_hai_onset_at_us
        .is_some_and(|t| t <= eff_us && (t - j.admit_at_us) >= 3 * crate::longitudinal::US_PER_DAY);
    j.cauti_occurred = j.planned_cauti && hai_observed;
    j.clabsi_occurred = j.planned_clabsi && hai_observed;
    j.hai_organism = if hai_observed {
        j.planned_hai_organism.clone()
    } else {
        None
    };
    j.hai_onset_at_us = if hai_observed {
        j.planned_hai_onset_at_us
    } else {
        None
    };

    if let Some(d_us) = death_at_us {
        if d_us < j.planned_discharge_at_us {
            j.disposition = "in_hospital_death".into();
            j.discharge_at_us = d_us.max(j.admit_at_us);
            j.los_days = elapsed_whole.min(j.planned_los_days);
            j.iuc_days = elapsed_whole.min(j.planned_iuc_days);
            j.central_line_days = elapsed_whole.min(j.planned_central_line_days);
            j.eligible_iuc_days = j.iuc_days.saturating_sub(2);
            j.eligible_central_line_days = j.central_line_days.saturating_sub(2);
            j.halm_stability_days = 0.0;
            j.post_discharge_recovery_days = 0.0;
            return;
        }
    }

    if eff_us >= j.planned_discharge_at_us {
        j.disposition = "discharged_alive".into();
        j.discharge_at_us = j.planned_discharge_at_us;
        j.los_days = j.planned_los_days;
        j.iuc_days = j.planned_iuc_days;
        j.central_line_days = j.planned_central_line_days;
        j.eligible_iuc_days = j.iuc_days.saturating_sub(2);
        j.eligible_central_line_days = j.central_line_days.saturating_sub(2);
        j.halm_stability_days = j.planned_halm_stability_days;
        j.post_discharge_recovery_days = j.planned_post_discharge_recovery_days;
    } else {
        j.disposition = "inpatient_ongoing".into();
        j.discharge_at_us = eff_us.max(j.admit_at_us);
        j.los_days = elapsed_whole.min(j.planned_los_days);
        j.iuc_days = elapsed_whole.min(j.planned_iuc_days);
        j.central_line_days = elapsed_whole.min(j.planned_central_line_days);
        j.eligible_iuc_days = j.iuc_days.saturating_sub(2);
        j.eligible_central_line_days = j.central_line_days.saturating_sub(2);
        j.halm_stability_days = (j.planned_halm_stability_days.min(elapsed_days) * 10.0).round() / 10.0;
        j.post_discharge_recovery_days = 0.0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nhsn_five_census_fixture_exact_oracles() {
        let adm = Admission {
            encounter_id: "enc1".into(),
            person_id: "p1".into(),
            facility_id: "hospA".into(),
            timezone: "UTC".into(),
            admitted_day: 1,
            indication: "pneumonia".into(),
            baseline_severity_01: Some(0.5),
            comorbidities: vec![],
            pre_existing_conditions: vec![],
            disposition: Some("discharged".into()),
            discharge_day: Some(5),
            death_day: None,
            prior_encounter_id: None,
        };
        let mv = LocationMovement {
            encounter_id: "enc1".into(),
            unit_id: "ward_med_1".into(),
            start_day: 1,
            end_day: 5,
            transfer_pair_id: None,
        };
        let iuc = DeviceEpisode {
            device_episode_id: "iuc1".into(),
            encounter_id: "enc1".into(),
            person_id: "p1".into(),
            device_type: DeviceType::Iuc,
            indication: "retention".into(),
            indication_day: Some(2),
            placed_day: 2,
            present_at_entry: false,
            first_inpatient_access_day: None,
            removed_day: Some(4),
            documented_presence_days: None,
            known_at_day: Some(2),
        };
        let cl = DeviceEpisode {
            device_episode_id: "cl1".into(),
            encounter_id: "enc1".into(),
            person_id: "p1".into(),
            device_type: DeviceType::CentralLine,
            indication: "iv_access".into(),
            indication_day: Some(1),
            placed_day: 1,
            present_at_entry: true,
            first_inpatient_access_day: Some(3),
            removed_day: Some(4),
            documented_presence_days: None,
            known_at_day: Some(1),
        };

        // Check exact IUC eligibility on days 3,4,5,6 -> [false, true, true, false]
        let devs_ref = vec![&iuc, &cl];
        let iuc_elig: Vec<bool> = (3..=6)
            .map(|doe| check_device_eligibility(DeviceType::Iuc, &devs_ref, 1, 5, 6, doe).0)
            .collect();
        assert_eq!(iuc_elig, vec![false, true, true, false]);
        // Central line first accessed day 3, removed day 4 -> NEVER reaches 3rd accessed day -> day 5 ineligible!
        assert!(!check_device_eligibility(DeviceType::CentralLine, &devs_ref, 1, 5, 6, 5).0);

        let ev = ClinicalSurveillanceRecord {
            diagnosis_id: "uti_d4".into(),
            encounter_id: "enc1".into(),
            person_id: "p1".into(),
            site: EventSite::Uti,
            qualifying_test_day: 4,
            first_criterion_day: 4,
            known_at_day: Some(5),
            adjudication: AdjudicationStatus::AdjudicatedQualifying,
            source: "nhsn_adjudicator".into(),
            documented_organism: Some("e_coli".into()),
            documented_staph_clinical_diagnosis: false,
            related_clinical_episode_id: Some("ep_uti_1".into()),
            criterion_ids: vec!["SUTI_1a".into()],
        };
        let sum = replay(&[adm], &[mv], &[iuc, cl], &[ev], &RuleEdition::default(), 5).unwrap();
        assert_eq!(sum.ward_summaries.len(), 1);
        let w = &sum.ward_summaries[0];
        assert_eq!(w.patient_days, 5);
        assert_eq!(w.iuc_days, 3);
        assert_eq!(w.central_line_days, 4);
        assert_eq!(w.cauti_cases, 1);
        assert_eq!(w.clabsi_cases, 0);
        assert!((w.cauti_per_1000_iuc_days.unwrap() - 333.333333333).abs() < 1e-6);
        assert!((w.iuc_utilisation_ratio.unwrap() - 0.6).abs() < 1e-9);
        assert!((w.central_line_utilisation_ratio.unwrap() - 0.8).abs() < 1e-9);
        assert!((w.clabsi_per_1000_cl_days.unwrap() - 0.0).abs() < 1e-9);
    }
}
