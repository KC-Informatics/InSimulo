//! B4 · DEFRA AURN City-Specific Air Quality & Single-Owner PM2.5 Exposure Adapter (`environment_exposure.rs`).
//!
//! Pure-Rust, zero-network snapshot resolver implementing Section D & WAVE_BC_IMPLEMENTATION_SPEC.md B4:
//! - Frozen DEFRA AURN snapshot contract (`Manifest`, `Station`, `Sample`, `ResidenceInterval`)
//! - v1 strict policy: frozen, ratified, valid-QA, hourly `urban_background` stations ONLY
//!   (`roadside`, `rural`, `personal` are strictly separate strata and rejected from urban-background roster).
//! - Equal-station hourly mean across the frozen eligible roster; strict complete-case missingness
//!   policy (`Unknown(reason)` blocks dependent advance with typed error — NEVER clean air `0`;
//!   an explicitly observed `0.0` IS valid!).
//! - Prospective `as_known` mode rejects samples ratified/known after `as_of_us`; retrospective mode
//!   explicitly flagged.
//! - One primary residence at a time (half-open `[start_us, end_us)`), coalescing adjacent equal
//!   concentrations into minimal `ExposureSlice` intervals, supporting mutually-exclusive known
//!   time-away duration shares summing to `1.0`.
//! - Duration-weighted display mean (`6h@8 + 18h@24 = 20.0 µg/m³`; missing interval -> `None`),
//!   100% invariant to city label renaming at identical measured samples (city-label negative control!),
//!   and single-owner `Pm25Series` driving `living_body.rs` (lungs, vessels) and `stochastic_biology.rs`
//!   (plaque vulnerability/rupture) without ever adding a second PM2.5 hazard!

use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

pub const US_PER_HOUR: i64 = 3_600_000_000;
pub const US_PER_DAY: i64 = 86_400_000_000;

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Manifest {
    pub schema: String,
    pub network: String,
    pub release: String,
    pub retrieved_utc: String,
    pub source_url: String,
    pub licence: String,
    pub raw_sha256: String,
    pub transform_version: String,
    pub derived_sha256: String,
    pub site_registry_version: String,
    pub timezone_basis: String,
    pub averaging_rule: String,
    pub coverage_rule: String,
    pub city_map_version: String,
}

impl Manifest {
    pub fn validate(&self) -> Result<(), String> {
        if self.schema.trim().is_empty()
            || self.network.trim().is_empty()
            || self.release.trim().is_empty()
            || self.raw_sha256.trim().is_empty()
            || self.derived_sha256.trim().is_empty()
        {
            return Err("snapshot manifest requires non-empty schema, network, release, and sha256 digests".into());
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum StationClassification {
    UrbanBackground,
    Roadside,
    Kerbside,
    Rural,
    Industrial,
    Personal,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Station {
    pub site_code: String,
    pub valid_from_us: i64,
    pub valid_to_us: i64,
    pub city_id: String,
    pub lat: f64,
    pub lon: f64,
    pub crs: String,
    pub classification: StationClassification,
    pub monitor_method: String,
    pub source_type: String,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum QaFlag {
    Valid,
    Quarantined,
    Invalid,
    Missing,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum RatificationStatus {
    Ratified,
    Provisional,
    Unverified,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Sample {
    pub site_code: String,
    pub pollutant: String,
    pub period_start_us: i64,
    pub period_end_us: i64,
    #[serde(default)]
    pub original_timestamp: Option<String>,
    #[serde(default)]
    pub stamp_convention: Option<String>,
    pub unit: String,
    #[serde(default)]
    pub value: Option<f64>,
    pub qa_flag: QaFlag,
    pub ratification: RatificationStatus,
    pub known_at_us: i64,
    #[serde(default = "default_expected_min")]
    pub expected_minutes: u32,
    #[serde(default = "default_expected_min")]
    pub valid_minutes: u32,
    #[serde(default)]
    pub missing_reason: Option<String>,
}

fn default_expected_min() -> u32 {
    60
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct AurnSnapshot {
    pub snapshot_id: String,
    pub manifest: Manifest,
    pub stations: Vec<Station>,
    pub samples: Vec<Sample>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct TimeAwayShare {
    pub city_id: String,
    pub share: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ResidenceInterval {
    pub start_us: i64,
    pub end_us: i64,
    pub city_id: String,
    /// Optional mutually exclusive shares summing to `1.0` for known time spent across locations.
    #[serde(default)]
    pub time_away_shares: Vec<TimeAwayShare>,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum ForecastMode {
    ProspectiveAsKnown,
    RetrospectiveReconstruction,
}

impl Default for ForecastMode {
    fn default() -> Self {
        ForecastMode::ProspectiveAsKnown
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "mode", rename_all = "snake_case")]
pub enum ExposureMode {
    Manual {
        pm25_ug_m3: f64,
    },
    Residence {
        snapshot_id: String,
        #[serde(default)]
        forecast_mode: ForecastMode,
        /// Optional frozen station roster override per city; if empty, uses all `urban_background`
        /// stations registered for `city_id` active over the period.
        #[serde(default)]
        frozen_roster_by_city: BTreeMap<String, Vec<String>>,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ExposureSlice {
    pub start_us: i64,
    pub end_us: i64,
    pub start_days: f64,
    pub end_days: f64,
    pub ambient_ug_m3: f64,
    pub raw_source_ids: Vec<String>,
    pub coverage_fraction: f64,
    pub mode: String,
    pub quality: String,
}

/// Compact piecewise-constant PM2.5 time series consumed by `living_body.rs` (lungs + vessels)
/// and `stochastic_biology.rs` (plaque vulnerability & rupture) as the SINGLE PM2.5 owner!
#[derive(Debug, Clone, PartialEq)]
pub struct Pm25Series {
    /// Sorted, non-overlapping, coalesced segments `(start_day, end_day, raw_ambient_ug_m3)`.
    pub segments: Vec<(f64, f64, f64)>,
}

impl Pm25Series {
    pub fn from_slices(slices: &[ExposureSlice], origin_us: i64) -> Result<Self, String> {
        if slices.is_empty() {
            return Err("cannot construct Pm25Series from empty exposure slices".into());
        }
        let mut segs: Vec<(f64, f64, f64)> = Vec::with_capacity(slices.len());
        for s in slices {
            let sd = ((s.start_us - origin_us) as f64) / (US_PER_DAY as f64);
            let ed = ((s.end_us - origin_us) as f64) / (US_PER_DAY as f64);
            if let Some(last) = segs.last_mut() {
                if (last.1 - sd).abs() <= 1e-12 && (last.2 - s.ambient_ug_m3).abs() <= 1e-12 {
                    last.1 = ed;
                    continue;
                }
            }
            segs.push((sd, ed, s.ambient_ug_m3));
        }
        Ok(Self { segments: segs })
    }

    /// Raw PM2.5 at time `t_day`, holding the outgoing value strictly up to boundary changes
    /// (`start_day <= t < end_day`, and last segment's value at `t == max_day`).
    #[inline]
    pub fn raw_at_day(&self, t_day: f64) -> f64 {
        for &(s, e, val) in &self.segments {
            if t_day < e - 1e-12 || (t_day >= s - 1e-12 && t_day < e) {
                return val;
            }
        }
        self.segments.last().map(|x| x.2).unwrap_or(0.0)
    }

    /// Outgoing value inside `[t_left, t_right]` (evaluates strictly at `t_left` so RK4 k4 at the
    /// right endpoint of a segment holds the outgoing value before committing the next segment!).
    #[inline]
    pub fn outgoing_on_step(&self, t_left: f64) -> f64 {
        for &(s, e, val) in &self.segments {
            if t_left >= s - 1e-12 && t_left < e - 1e-12 {
                return val;
            }
        }
        self.segments.last().map(|x| x.2).unwrap_or(0.0)
    }

    /// Next concentration change knot strictly inside `(t, upper)`.
    #[inline]
    pub fn next_knot_between(&self, t: f64, upper: f64) -> Option<f64> {
        for &(s, e, _) in &self.segments {
            if s > t + 1e-9 && s < upper - 1e-9 {
                return Some(s);
            }
            if e > t + 1e-9 && e < upper - 1e-9 {
                return Some(e);
            }
        }
        None
    }

    /// Time-weighted mean raw PM2.5 over `[t0, t1)` (used for sub-day integration inside stochastic days).
    pub fn mean_over_interval(&self, t0: f64, t1: f64) -> f64 {
        let dur = t1 - t0;
        if dur <= 1e-12 {
            return self.raw_at_day(t0);
        }
        let mut weighted = 0.0;
        let mut covered = 0.0;
        for &(s, e, val) in &self.segments {
            let lo = t0.max(s);
            let hi = t1.min(e);
            if hi > lo {
                weighted += (hi - lo) * val;
                covered += hi - lo;
            }
        }
        if covered > 1e-12 {
            weighted / covered
        } else {
            self.raw_at_day(t0)
        }
    }

    pub fn max_raw(&self) -> f64 {
        self.segments
            .iter()
            .map(|x| x.2)
            .fold(0.0_f64, f64::max)
    }

    pub fn any_above(&self, threshold: f64) -> bool {
        self.segments.iter().any(|x| x.2 > threshold)
    }

    pub fn all_knots(&self) -> Vec<f64> {
        let mut ks = Vec::with_capacity(self.segments.len() + 1);
        for &(s, e, _) in &self.segments {
            ks.push(s);
            ks.push(e);
        }
        ks.sort_by(f64::total_cmp);
        ks.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        ks
    }
}

/// Duration-weighted display mean over optional `(duration_hours, ambient_ug_m3)` rows.
/// Any missing value (`None`) over a positive duration invalidates the comparison (`None`).
pub fn duration_weighted_mean(rows: &[(f64, Option<f64>)]) -> Option<f64> {
    let mut tot_h = 0.0;
    let mut sum = 0.0;
    for &(h, val_opt) in rows {
        if h <= 0.0 {
            continue;
        }
        let v = val_opt?;
        if !v.is_finite() || v < 0.0 {
            return None;
        }
        tot_h += h;
        sum += h * v;
    }
    if tot_h <= 0.0 {
        None
    } else {
        Some(sum / tot_h)
    }
}

/// Pure DEFRA AURN / manual exposure resolver (`resolve(mode, residence, snapshot, [from, to), as_of)`).
pub fn resolve(
    mode: &ExposureMode,
    residences: &[ResidenceInterval],
    snapshot: Option<&AurnSnapshot>,
    from_us: i64,
    to_us: i64,
    as_of_us: i64,
) -> Result<Vec<ExposureSlice>, String> {
    if to_us < from_us {
        return Err(format!("invalid exposure window [{from_us}, {to_us})"));
    }

    match mode {
        ExposureMode::Manual { pm25_ug_m3 } => {
            if !pm25_ug_m3.is_finite() || *pm25_ug_m3 < 0.0 {
                return Err(format!("manual pm25_ug_m3 ({pm25_ug_m3}) must be finite and >= 0"));
            }
            return Ok(vec![ExposureSlice {
                start_us: from_us,
                end_us: to_us,
                start_days: 0.0,
                end_days: ((to_us - from_us) as f64) / (US_PER_DAY as f64),
                ambient_ug_m3: *pm25_ug_m3,
                raw_source_ids: vec!["manual_input".into()],
                coverage_fraction: 1.0,
                mode: "manual".into(),
                quality: if to_us == from_us {
                    "zero_width_window".into()
                } else {
                    "manual_override".into()
                },
            }]);
        }
        ExposureMode::Residence {
            snapshot_id,
            forecast_mode,
            frozen_roster_by_city,
        } => {
            let snap = snapshot.ok_or_else(|| {
                format!("unknown_exposure: residence mode requires frozen snapshot '{snapshot_id}'")
            })?;
            if snap.snapshot_id != *snapshot_id {
                return Err(format!(
                    "snapshot_id mismatch: requested '{}' != provided '{}'",
                    snapshot_id, snap.snapshot_id
                ));
            }
            snap.manifest.validate()?;

            // 1. Validate residences: strictly non-overlapping half-open intervals covering [from_us, to_us)
            if residences.is_empty() {
                return Err("unknown_exposure: no primary residence interval supplied for requested window".into());
            }
            let mut sorted_res: Vec<&ResidenceInterval> = residences.iter().collect();
            sorted_res.sort_by_key(|r| (r.start_us, r.end_us));
            for r in &sorted_res {
                if r.end_us <= r.start_us {
                    return Err(format!("invalid residence interval [{}, {})", r.start_us, r.end_us));
                }
                if r.city_id.trim().is_empty() {
                    return Err("residence interval requires non-empty city_id".into());
                }
                if !r.time_away_shares.is_empty() {
                    let sum: f64 = r.time_away_shares.iter().map(|s| s.share).sum();
                    if r.time_away_shares.iter().any(|s| !s.share.is_finite() || s.share < 0.0 || s.share > 1.0)
                        || (sum - 1.0).abs() > 1e-6
                    {
                        return Err(format!(
                            "residence time_away_shares must be non-negative and sum to 1.0 (got {sum})"
                        ));
                    }
                }
            }
            for w in sorted_res.windows(2) {
                if w[1].start_us < w[0].end_us {
                    return Err(format!(
                        "overlapping primary residence intervals rejected: [{}, {}) vs [{}, {})",
                        w[0].start_us, w[0].end_us, w[1].start_us, w[1].end_us
                    ));
                }
            }

            // 2. Index stations & validate strict unit/non-negativity/non-overlap on PM2.5 samples
            let mut stations_by_code: BTreeMap<&str, &Station> = BTreeMap::new();
            for st in &snap.stations {
                if st.site_code.trim().is_empty() || st.city_id.trim().is_empty() {
                    return Err("station requires non-empty site_code and city_id".into());
                }
                if let Some(prev) = stations_by_code.insert(st.site_code.as_str(), st) {
                    if *prev != *st {
                        return Err(format!(
                            "conflicting duplicate station metadata for '{}'",
                            st.site_code
                        ));
                    }
                }
            }

            // Index samples by (site_code, period_start_us, period_end_us) — detect contradictory duplicates
            // and reject ANY overlapping PM2.5 sample intervals at the same station (order-independent!).
            let mut samples_by_site: BTreeMap<&str, Vec<&Sample>> = BTreeMap::new();
            let mut seen_sample_keys: BTreeMap<(&str, i64, i64), &Sample> = BTreeMap::new();
            for s in &snap.samples {
                if s.period_end_us <= s.period_start_us {
                    return Err(format!("sample at '{}' has end_us <= start_us", s.site_code));
                }
                if s.pollutant.to_uppercase() != "PM2.5" && s.pollutant.to_uppercase() != "PM25" {
                    continue;
                }
                if s.unit != "ug/m3" && s.unit != "µg/m³" {
                    return Err(format!(
                        "unsupported PM2.5 unit '{}' at station '{}' (expected ug/m3)",
                        s.unit, s.site_code
                    ));
                }
                if let Some(v) = s.value {
                    if !v.is_finite() || v < 0.0 {
                        return Err(format!(
                            "invalid negative or non-finite PM2.5 value {v} at station '{}'",
                            s.site_code
                        ));
                    }
                }
                let k = (s.site_code.as_str(), s.period_start_us, s.period_end_us);
                if let Some(prev) = seen_sample_keys.get(&k) {
                    if *prev != s {
                        return Err(format!(
                            "conflicting duplicate AURN sample at '{}' [{}, {})",
                            s.site_code, s.period_start_us, s.period_end_us
                        ));
                    }
                    continue;
                }
                seen_sample_keys.insert(k, s);
                samples_by_site.entry(s.site_code.as_str()).or_default().push(s);
            }
            for (code, list) in &mut samples_by_site {
                list.sort_by_key(|s| (s.period_start_us, s.period_end_us));
                for w in list.windows(2) {
                    if w[1].period_start_us < w[0].period_end_us {
                        return Err(format!(
                            "overlapping AURN PM2.5 samples at station '{}': [{}, {}) vs [{}, {})",
                            code,
                            w[0].period_start_us,
                            w[0].period_end_us,
                            w[1].period_start_us,
                            w[1].period_end_us
                        ));
                    }
                }
            }

            // Helper: resolve a single city's urban-background equal-station mean on atomic sub-interval [a, b)
            // (when a == b, resolves the verified instantaneous observation covering `a`!).
            let resolve_city_interval = |city_id: &str, a: i64, b: i64| -> Result<(f64, Vec<String>), String> {
                let is_instant = a == b;
                let station_covers = |st: &Station| -> bool {
                    if is_instant {
                        a >= st.valid_from_us && a < st.valid_to_us
                    } else {
                        a >= st.valid_from_us && b <= st.valid_to_us
                    }
                };
                let sample_covers = |s: &Sample| -> bool {
                    if is_instant {
                        s.period_start_us <= a && a < s.period_end_us
                    } else {
                        s.period_start_us <= a && s.period_end_us >= b
                    }
                };

                let eligible_codes: Vec<&str> = if let Some(roster) = frozen_roster_by_city.get(city_id) {
                    let mut out = Vec::with_capacity(roster.len());
                    let mut seen_codes: BTreeSet<&str> = BTreeSet::new();
                    for code in roster {
                        if !seen_codes.insert(code.as_str()) {
                            return Err(format!(
                                "duplicate station code '{code}' in frozen_roster_by_city for city '{city_id}'"
                            ));
                        }
                        let st = stations_by_code.get(code.as_str()).ok_or_else(|| {
                            format!("unknown_exposure: frozen roster station '{code}' not found in snapshot")
                        })?;
                        if st.city_id != city_id {
                            return Err(format!(
                                "unknown_exposure: frozen roster station '{}' belongs to city '{}', not '{city_id}'",
                                st.site_code, st.city_id
                            ));
                        }
                        if st.classification != StationClassification::UrbanBackground {
                            return Err(format!(
                                "unsupported_stratum: station '{}' has classification {:?}; v1 urban_background policy rejects roadside/rural/personal strata",
                                st.site_code, st.classification
                            ));
                        }
                        if !station_covers(st) {
                            return Err(format!(
                                "unknown_exposure: station '{}' outside validity window for [{a}, {b})",
                                st.site_code
                            ));
                        }
                        out.push(st.site_code.as_str());
                    }
                    out
                } else {
                    let mut out = Vec::new();
                    let mut non_ub_found = false;
                    let mut seen_codes: BTreeSet<&str> = BTreeSet::new();
                    for st in &snap.stations {
                        if st.city_id == city_id && station_covers(st) {
                            if st.classification == StationClassification::UrbanBackground {
                                if seen_codes.insert(st.site_code.as_str()) {
                                    out.push(st.site_code.as_str());
                                }
                            } else {
                                non_ub_found = true;
                            }
                        }
                    }
                    if out.is_empty() && non_ub_found {
                        return Err(format!(
                            "unsupported_stratum: city '{city_id}' has only non-urban-background (roadside/rural/personal) stations in [{a}, {b})"
                        ));
                    }
                    out
                };

                if eligible_codes.is_empty() {
                    return Err(format!(
                        "unknown_exposure: no eligible urban_background station for city '{city_id}' on [{a}, {b})"
                    ));
                }

                let mut sum = 0.0;
                let mut used_ids = Vec::with_capacity(eligible_codes.len());
                for code in eligible_codes {
                    let site_samples = samples_by_site.get(code).ok_or_else(|| {
                        format!("unknown_exposure: missing all PM2.5 samples for station '{code}'")
                    })?;
                    let found = site_samples.iter().copied().find(|s| sample_covers(s));
                    let Some(s) = found else {
                        return Err(format!(
                            "unknown_exposure: complete-case gap at station '{code}' for [{a}, {b}) (never falls back to clean air 0)"
                        ));
                    };
                    if s.qa_flag != QaFlag::Valid {
                        return Err(format!(
                            "unknown_exposure: quarantined/invalid QA flag ({:?}) at station '{code}' for [{a}, {b})",
                            s.qa_flag
                        ));
                    }
                    if s.ratification != RatificationStatus::Ratified {
                        return Err(format!(
                            "unknown_exposure: unratified sample ({:?}) at station '{code}' for [{a}, {b})",
                            s.ratification
                        ));
                    }
                    if s.expected_minutes == 0 || s.valid_minutes < s.expected_minutes {
                        return Err(format!(
                            "unknown_exposure: incomplete AURN sample ({}/{} valid minutes) at station '{code}' for [{a}, {b})",
                            s.valid_minutes, s.expected_minutes
                        ));
                    }
                    if *forecast_mode == ForecastMode::ProspectiveAsKnown {
                        if s.known_at_us < s.period_end_us {
                            return Err(format!(
                                "unknown_exposure: prospective sample known_at ({}) precedes period_end ({}) at station '{code}'",
                                s.known_at_us, s.period_end_us
                            ));
                        }
                        if s.known_at_us > as_of_us {
                            return Err(format!(
                                "unknown_exposure: prospective as_of ({as_of_us}) precedes sample ratification known_at ({}) at station '{code}'",
                                s.known_at_us
                            ));
                        }
                    }
                    let Some(val) = s.value else {
                        return Err(format!(
                            "unknown_exposure: null PM2.5 value at station '{code}' for [{a}, {b})"
                        ));
                    };
                    sum += val;
                    used_ids.push(code.to_string());
                }
                used_ids.sort();
                Ok((sum / (used_ids.len() as f64), used_ids))
            };

            // Zero-width window (`to_us == from_us`): resolve verified instantaneous observation at `from_us`
            // (never fabricate clean air 0 when undocumented!).
            if to_us == from_us {
                let active_res = sorted_res
                    .iter()
                    .copied()
                    .find(|r| r.start_us <= from_us && from_us < r.end_us)
                    .ok_or_else(|| {
                        format!(
                            "unknown_exposure: uncovered primary residence at instant {from_us} (never falls back to clean air 0)"
                        )
                    })?;
                let (ambient, source_ids) = if active_res.time_away_shares.is_empty() {
                    resolve_city_interval(&active_res.city_id, from_us, from_us)?
                } else {
                    let mut weighted_val = 0.0;
                    let mut all_ids: BTreeSet<String> = BTreeSet::new();
                    for part in &active_res.time_away_shares {
                        if part.share <= 0.0 {
                            continue;
                        }
                        let (v, ids) = resolve_city_interval(&part.city_id, from_us, from_us)?;
                        weighted_val += part.share * v;
                        all_ids.extend(ids);
                    }
                    (weighted_val, all_ids.into_iter().collect())
                };
                return Ok(vec![ExposureSlice {
                    start_us: from_us,
                    end_us: to_us,
                    start_days: 0.0,
                    end_days: 0.0,
                    ambient_ug_m3: ambient,
                    raw_source_ids: source_ids,
                    coverage_fraction: 1.0,
                    mode: match forecast_mode {
                        ForecastMode::ProspectiveAsKnown => "residence_prospective_as_known".into(),
                        ForecastMode::RetrospectiveReconstruction => "residence_retrospective".into(),
                    },
                    quality: "verified_instantaneous_observation".into(),
                }]);
            }

            // Collect all split boundaries strictly inside [from_us, to_us]
            let mut knots: BTreeSet<i64> = BTreeSet::new();
            knots.insert(from_us);
            knots.insert(to_us);
            for r in &sorted_res {
                if r.start_us > from_us && r.start_us < to_us {
                    knots.insert(r.start_us);
                }
                if r.end_us > from_us && r.end_us < to_us {
                    knots.insert(r.end_us);
                }
            }
            for s in &snap.samples {
                if s.period_start_us > from_us && s.period_start_us < to_us {
                    knots.insert(s.period_start_us);
                }
                if s.period_end_us > from_us && s.period_end_us < to_us {
                    knots.insert(s.period_end_us);
                }
            }
            let knot_vec: Vec<i64> = knots.into_iter().collect();

            let mut slices: Vec<ExposureSlice> = Vec::new();
            for win in knot_vec.windows(2) {
                let (a, b) = (win[0], win[1]);
                let active_res = sorted_res
                    .iter()
                    .copied()
                    .find(|r| r.start_us <= a && r.end_us >= b)
                    .ok_or_else(|| {
                        format!(
                            "unknown_exposure: uncovered primary residence gap on [{a}, {b}) (never falls back to clean air 0)"
                        )
                    })?;

                let (ambient, source_ids) = if active_res.time_away_shares.is_empty() {
                    resolve_city_interval(&active_res.city_id, a, b)?
                } else {
                    let mut weighted_val = 0.0;
                    let mut all_ids: BTreeSet<String> = BTreeSet::new();
                    for part in &active_res.time_away_shares {
                        if part.share <= 0.0 {
                            continue;
                        }
                        let (v, ids) = resolve_city_interval(&part.city_id, a, b)?;
                        weighted_val += part.share * v;
                        all_ids.extend(ids);
                    }
                    (weighted_val, all_ids.into_iter().collect())
                };

                // Coalesce adjacent slices with identical concentration & source roster
                if let Some(last) = slices.last_mut() {
                    if last.end_us == a
                        && (last.ambient_ug_m3 - ambient).abs() <= 1e-12
                        && last.raw_source_ids == source_ids
                    {
                        last.end_us = b;
                        last.end_days = ((b - from_us) as f64) / (US_PER_DAY as f64);
                        continue;
                    }
                }
                slices.push(ExposureSlice {
                    start_us: a,
                    end_us: b,
                    start_days: ((a - from_us) as f64) / (US_PER_DAY as f64),
                    end_days: ((b - from_us) as f64) / (US_PER_DAY as f64),
                    ambient_ug_m3: ambient,
                    raw_source_ids: source_ids,
                    coverage_fraction: 1.0,
                    mode: match forecast_mode {
                        ForecastMode::ProspectiveAsKnown => "residence_prospective_as_known".into(),
                        ForecastMode::RetrospectiveReconstruction => "residence_retrospective".into(),
                    },
                    quality: "ratified_urban_background_complete_case".into(),
                });
            }
            Ok(slices)
        }
    }
}

/// Optional exposure configuration attached to `LivingBodyRequest` (`living_body.rs`).
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct LivingBodyExposureConfig {
    pub mode: ExposureMode,
    #[serde(default)]
    pub from_us: i64,
    #[serde(default)]
    pub as_of_us: Option<i64>,
    #[serde(default)]
    pub residences: Vec<ResidenceInterval>,
    #[serde(default)]
    pub snapshot: Option<AurnSnapshot>,
}

impl LivingBodyExposureConfig {
    pub fn resolve_for_horizon(&self, horizon_days: f64) -> Result<(Vec<ExposureSlice>, Pm25Series), String> {
        self.resolve_for_horizon_at(horizon_days, None)
    }

    /// Resolve exposure over `[eff_from_us, eff_from_us + horizon_days)`.
    /// On checkpoint continuation when `from_us == 0` (omitted/default) and the supplied residence
    /// schedule spans `[cp_lived_us, cp_lived_us + dur_us)`, automatically advance `eff_from_us`
    /// to `cp_lived_us` so resuming on the same history never silently restarts at day 0.
    pub fn resolve_for_horizon_at(
        &self,
        horizon_days: f64,
        cp_lived_days: Option<f64>,
    ) -> Result<(Vec<ExposureSlice>, Pm25Series), String> {
        let dur_us = (horizon_days * (US_PER_DAY as f64)).round_ties_even() as i64;
        let mut eff_from_us = self.from_us;
        if eff_from_us == 0 {
            if let Some(d) = cp_lived_days {
                if d > 0.0 {
                    let cand_from = (d * (US_PER_DAY as f64)).round_ties_even() as i64;
                    let cand_to = cand_from + dur_us;
                    let covers_cand = if dur_us == 0 {
                        self.residences
                            .iter()
                            .any(|r| r.start_us <= cand_from && cand_from < r.end_us)
                    } else {
                        let min_s = self.residences.iter().map(|r| r.start_us).min();
                        let max_e = self.residences.iter().map(|r| r.end_us).max();
                        matches!((min_s, max_e), (Some(s), Some(e)) if s <= cand_from && e >= cand_to)
                    };
                    if covers_cand {
                        eff_from_us = cand_from;
                    }
                }
            }
        }
        let to_us = eff_from_us + dur_us;
        let as_of_us = self.as_of_us.unwrap_or(to_us);
        let slices = resolve(
            &self.mode,
            &self.residences,
            self.snapshot.as_ref(),
            eff_from_us,
            to_us,
            as_of_us,
        )?;
        let series = Pm25Series::from_slices(&slices, eff_from_us)?;
        Ok((slices, series))
    }
}

/// A representative monodisperse aerodynamic size (MMAD, GSD = 1).
/// PM uses only the existing exposure slices. Drug challenges start as
/// an inhaled bolus at from_us, upstream of regional deposition.
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Aerosol {
    subject: AdultBody,
    age_years: f64,
    mmad_um: f64,
    minute_ventilation_l_min: f64,
    substance: Inhalant,
    #[serde(default, deserialize_with = "explicit_mass")]
    inhaled_ug: Option<f64>,
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
enum AdultBody {
    FemaleRef,
    MaleRef,
}

#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Inhalant {
    Pm25,
    Albuterol,
    Budesonide,
}

#[derive(Clone, Copy, Debug, Serialize)]
struct Deposition {
    f_et: f64,
    f_tb: f64,
    f_alv: f64,
    f_exhaled: f64,
}

// Hinds, Aerosol Technology (1999), chapter 11, simplified ICRP regional
// fits. The unit-density MMAD is also the mobility diameter. Flow scaling
// is a reduced hypothesis: greater inertial impaction, shorter residence
// for diffusion and sedimentation. No airway-tree or device calibration.
fn deposition(d: f64, flow_ratio: f64) -> Deposition {
    let log = d.ln();
    let diff = flow_ratio.powf(-0.15);
    let imp = flow_ratio.sqrt();
    let head_diff = 1. / (1. + (6.84 + 1.183 * log).exp() / diff);
    let head_imp = 1. / (1. + (0.924 - 1.885 * log).exp() / imp);
    let thoracic = (1. - head_diff) * (1. - head_imp);
    let tb = 0.00352 / d
        * (diff * (-0.234 * (log + 3.40).powi(2)).exp()
            + 63.9 / diff * (-0.819 * (log - 1.61).powi(2)).exp());
    let alv = 0.0155 / d
        * diff
        * ((-0.416 * (log + 2.84).powi(2)).exp() + 19.11 * (-0.482 * (log - 1.362).powi(2)).exp());
    // Condition on inhaled mass. Independent curve fits can jointly
    // exceed the post-ET supply for large diameters. Smoothly saturate
    // the total extraction probability while preserving the TB:ALV split.
    let inhalability = 0.5 + 0.5 / (1. + 0.00076 * d.powf(2.8));
    let q = (tb + alv) / (inhalability * thoracic);
    let capture = q / (1. + q.powi(8)).sqrt().sqrt().sqrt();
    let distal = thoracic * capture.min(1.);
    let f_tb = distal * tb / (tb + alv);
    Deposition {
        f_et: 1. - thoracic,
        f_tb,
        f_alv: distal - f_tb,
        f_exhaled: thoracic - distal,
    }
}

#[derive(Default, Debug, Serialize)]
struct AerosolLedger {
    inhaled_ug: f64,
    exhaled_ug: f64,
    et_retained_ug: f64,
    tb_retained_ug: f64,
    et_swallowed_ug: f64,
    tb_mucociliary_swallowed_ug: f64,
    alveolar_undissolved_ug: f64,
    macrophage_cleared_ug: f64,
    elf_dissolved_ug: f64,
    systemic_absorbed_ug: f64,
}

// Average exp(-kt) over all arrival times in a rectangular source.
// span = 0 is a single bolus. Age since the last input is nonnegative.
fn survival(k: f64, age: f64, span: f64) -> f64 {
    let width = k * span;
    let mean = if width == 0. {
        1.
    } else {
        -(-width).exp_m1() / width
    };
    (-k * age).exp() * mean
}

impl AerosolLedger {
    // Parallel conducting-airway clearance and alveolar dissolution.
    // Solid -> ELF -> blood, competing with macrophage clearance.
    // Blood and gut are cumulative exits, not instantaneous concentrations.
    // See PMCID PMC6029458 for pathway structure. Rates below are class
    // sensitivity assumptions, not product-specific clinical parameters.
    fn add(&mut self, mass: f64, dep: Deposition, age: f64, span: f64, source: Inhalant) {
        use std::f64::consts::LN_2;
        let (dissolution_min, absorption_min) = match source {
            Inhalant::Albuterol => (5., 15.),
            Inhalant::Budesonide => (120., 30.),
            Inhalant::Pm25 => (4320., 360.),
        };
        let kd = LN_2 / dissolution_min;
        let ka = LN_2 / absorption_min;
        let km = LN_2 / (60. * 1440.);
        let solid_loss = kd + km;
        let et = mass * dep.f_et;
        let tb = mass * dep.f_tb;
        let alv = mass * dep.f_alv;
        let et_left = et * survival(LN_2 / 30., age, span);
        let tb_left = tb * survival(LN_2 / 120., age, span);
        let solid = survival(solid_loss, age, span);
        let removed = alv * (1. - solid);
        let dissolved = removed * kd / solid_loss;
        // Integrated Bateman solution. The three rate pairs are distinct.
        let elf =
            (alv * kd * (solid - survival(ka, age, span)) / (ka - solid_loss)).clamp(0., dissolved);
        self.inhaled_ug += mass;
        self.exhaled_ug += mass * dep.f_exhaled;
        self.et_retained_ug += et_left;
        self.tb_retained_ug += tb_left;
        self.et_swallowed_ug += et - et_left;
        self.tb_mucociliary_swallowed_ug += tb - tb_left;
        self.alveolar_undissolved_ug += alv * solid;
        self.macrophage_cleared_ug += removed - dissolved;
        self.elf_dissolved_ug += elf;
        self.systemic_absorbed_ug += dissolved - elf;
    }

    fn residual(&self) -> f64 {
        self.inhaled_ug
            - (self.exhaled_ug
                + self.et_retained_ug
                + self.tb_retained_ug
                + self.et_swallowed_ug
                + self.tb_mucociliary_swallowed_ug
                + self.alveolar_undissolved_ug
                + self.macrophage_cleared_ug
                + self.elf_dissolved_ug
                + self.systemic_absorbed_ug)
    }
}

fn explicit_mass<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Option<f64>, D::Error> {
    f64::deserialize(d).map(Some)
}

impl Aerosol {
    fn evaluate(&self, rows: &[ExposureSlice], from: i64, to: i64) -> Result<Value, String> {
        if !(18.0..=85.).contains(&self.age_years)
            || !(0.1..=20.).contains(&self.mmad_um)
            || !(2.0..=120.).contains(&self.minute_ventilation_l_min)
        {
            return Err("invalid adult aerosol age, MMAD or minute ventilation".into());
        }
        let (reference, elf_ml) = match self.subject {
            AdultBody::FemaleRef => (7.2, 22.),
            AdultBody::MaleRef => (8., 26.),
        };
        let dep = deposition(self.mmad_um, self.minute_ventilation_l_min / reference);
        let minute = |us: i64| us as f64 / 60_000_000.;
        let mut ledger = AerosolLedger::default();
        let name = match self.substance {
            Inhalant::Pm25 => {
                if self.inhaled_ug.is_some() {
                    return Err("PM2.5 mass comes only from the resolved timeline".into());
                }
                if self.mmad_um > 2.5 {
                    return Err("PM2.5 requires an aerodynamic diameter at most 2.5 um".into());
                }
                for row in rows {
                    let span = minute(row.end_us - row.start_us);
                    let age = minute(to - row.end_us);
                    let mass = row.ambient_ug_m3 * (self.minute_ventilation_l_min / 1000.) * span;
                    if !mass.is_finite() || mass < 0. {
                        return Err("invalid aerosol mass".into());
                    }
                    ledger.add(mass, dep, age, span, self.substance);
                }
                "pm25"
            }
            Inhalant::Albuterol | Inhalant::Budesonide => {
                let inhaled_ug = self
                    .inhaled_ug
                    .ok_or("an inhaled bolus requires inhaled_ug")?;
                if !(0.0..=1e6).contains(&inhaled_ug) {
                    return Err("invalid inhaled_ug".into());
                }
                ledger.add(inhaled_ug, dep, minute(to - from), 0., self.substance);
                if matches!(self.substance, Inhalant::Albuterol) {
                    "albuterol"
                } else {
                    "budesonide"
                }
            }
        };
        let residual = ledger.residual();
        if !residual.is_finite() || residual.abs() > 1e-12 * ledger.inhaled_ug.max(1.) {
            return Err("aerosol mass ledger failed".into());
        }
        let gut = ledger.et_swallowed_ug + ledger.tb_mucociliary_swallowed_ug;
        Ok(json!({
            "subject":self.subject, "substance":name, "age_years":self.age_years,
            "mmad_um":self.mmad_um, "minute_ventilation_l_min":self.minute_ventilation_l_min,
            "fractions":dep, "mass":ledger, "mass_residual_ug":residual,
            "elf_volume_ml":elf_ml, "elf_ug_ml":ledger.elf_dissolved_ug / elf_ml,
            "gut_fraction": if ledger.inhaled_ug > 0. { gut / ledger.inhaled_ug } else { 0. },
            "scope":"Illustrative single-size regional deposition and post-deposition disposition"
        }))
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EnvironmentResolveRequest {
    #[serde(default, deserialize_with = "explicit_aerosol")]
    pub aerosol: Option<Aerosol>,
    pub mode: ExposureMode,
    pub from_us: i64,
    pub to_us: i64,
    pub as_of_us: i64,
    #[serde(default)]
    pub residences: Vec<ResidenceInterval>,
    #[serde(default)]
    pub snapshot: Option<AurnSnapshot>,
    /// Optional explicit `(hours, pm25_or_null)` display check table.
    #[serde(default)]
    pub display_weight_rows: Option<Vec<(f64, Option<f64>)>>,
}

fn explicit_aerosol<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Option<Aerosol>, D::Error> {
    Aerosol::deserialize(d).map(Some)
}

/// Top-level pure-JSON entrypoint for WASM (`environment_exposure_resolve_json`).
pub fn environment_exposure_resolve_json(raw: &str) -> Result<Value, String> {
    let req: EnvironmentResolveRequest = serde_json::from_str(raw)
        .map_err(|e| format!("invalid environment_exposure JSON: {e}"))?;
    req.to_us.checked_sub(req.from_us).ok_or("exposure window overflow")?;
    let slices = resolve(
        &req.mode,
        &req.residences,
        req.snapshot.as_ref(),
        req.from_us,
        req.to_us,
        req.as_of_us,
    )?;
    let total_hours = ((req.to_us - req.from_us) as f64) / (US_PER_HOUR as f64);
    let weighted_rows: Vec<(f64, Option<f64>)> = slices
        .iter()
        .map(|s| (((s.end_us - s.start_us) as f64) / (US_PER_HOUR as f64), Some(s.ambient_ug_m3)))
        .collect();
    let display_mean = duration_weighted_mean(&weighted_rows);
    let custom_weighted_mean = req
        .display_weight_rows
        .as_ref()
        .map(|rows| duration_weighted_mean(rows));
    let mut out = json!({
        "schema": "kc_environment_exposure_v1",
        "from_us": req.from_us,
        "to_us": req.to_us,
        "as_of_us": req.as_of_us,
        "total_hours": total_hours,
        "duration_weighted_mean_ug_m3": display_mean,
        "custom_display_weighted_mean_ug_m3": custom_weighted_mean,
        "slices": slices,
    });
    if let Some(a) = req.aerosol {
        out["aerosol"] = a.evaluate(&slices, req.from_us, req.to_us)?;
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Built-In UK DEFRA AURN City Baseline Catalogue (v1)
// ---------------------------------------------------------------------------

pub const UK_DEFRA_AURN_CATALOGUE_VERSION: &str = "uk_defra_aurn_baseline_v1";

/// Live-verified clean PMID for long-term PM2.5 cardiopulmonary mortality & exposure.
/// Note: Klompmaker 2021 concerns long-term PM2.5 exposure and mortality; organ-specific
/// chronic remodeling and CAP incidence modifiers in `longitudinal.rs` are illustrative priors.
pub const ENVIRONMENT_EXPOSURE_PMIDS: &[&str] = &[
    "33395948", // Klompmaker et al. 2021 Environ Int (mortality & long-term PM2.5 air pollution)
];

#[derive(Debug, Clone, Copy)]
pub struct UkCityBaseline {
    pub id: &'static str,
    pub display_name: &'static str,
    /// Illustrative UK urban-background annual mean PM2.5 scenario (ug/m^3).
    pub annual_mean_pm25_ug_m3: f64,
    /// Winter-high / summer-low seasonal sinusoidal half-amplitude (ug/m^3; illustrative dispersion).
    pub seasonal_amp_ug_m3: f64,
    /// Relative UK adult population weight across the 10-city catalogue (sums to 1.0).
    pub pop_weight: f64,
    pub evidence_tier: &'static str,
    pub provenance_note: &'static str,
}

const UK_CITIES: [UkCityBaseline; 10] = [
    UkCityBaseline {
        id: "london",
        display_name: "London (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 11.8,
        seasonal_amp_ug_m3: 3.2,
        pop_weight: 0.28,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges (not a versioned single-year station extract).",
    },
    UkCityBaseline {
        id: "birmingham",
        display_name: "Birmingham (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 10.9,
        seasonal_amp_ug_m3: 2.9,
        pop_weight: 0.12,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges.",
    },
    UkCityBaseline {
        id: "manchester",
        display_name: "Manchester (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 10.4,
        seasonal_amp_ug_m3: 2.8,
        pop_weight: 0.11,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges.",
    },
    UkCityBaseline {
        id: "leeds",
        display_name: "Leeds (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 9.9,
        seasonal_amp_ug_m3: 2.7,
        pop_weight: 0.10,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges.",
    },
    UkCityBaseline {
        id: "sheffield",
        display_name: "Sheffield (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 9.6,
        seasonal_amp_ug_m3: 2.6,
        pop_weight: 0.08,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges.",
    },
    UkCityBaseline {
        id: "bristol",
        display_name: "Bristol (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 9.1,
        seasonal_amp_ug_m3: 2.4,
        pop_weight: 0.08,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges.",
    },
    UkCityBaseline {
        id: "liverpool",
        display_name: "Liverpool (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 8.8,
        seasonal_amp_ug_m3: 2.3,
        pop_weight: 0.07,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges.",
    },
    UkCityBaseline {
        id: "cardiff",
        display_name: "Cardiff (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 8.2,
        seasonal_amp_ug_m3: 2.1,
        pop_weight: 0.06,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges.",
    },
    UkCityBaseline {
        id: "york",
        display_name: "York (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 7.9,
        seasonal_amp_ug_m3: 2.1,
        pop_weight: 0.04,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges.",
    },
    UkCityBaseline {
        id: "edinburgh",
        display_name: "Edinburgh (illustrative UK urban background scenario)",
        annual_mean_pm25_ug_m3: 6.4,
        seasonal_amp_ug_m3: 1.8,
        pop_weight: 0.06,
        evidence_tier: "illustrative_uk_city_scenario",
        provenance_note: "Illustrative urban-background annual mean scenario inspired by UK DEFRA AURN urban ranges.",
    },
];

pub fn uk_city_catalogue() -> &'static [UkCityBaseline] {
    &UK_CITIES
}

pub fn lookup_uk_city(location_id: &str) -> Option<&'static UkCityBaseline> {
    let norm = location_id.trim().to_ascii_lowercase();
    UK_CITIES.iter().find(|c| {
        c.id == norm
            || norm.starts_with(&format!("{}_", c.id))
            || norm.ends_with(&format!("_{}", c.id))
    })
}

pub fn pick_uk_city_for_person(u01: f64) -> &'static UkCityBaseline {
    let u = u01.clamp(0.0, 0.999999999);
    let mut acc = 0.0_f64;
    for c in &UK_CITIES {
        acc += c.pop_weight;
        if u < acc {
            return c;
        }
    }
    &UK_CITIES[0]
}

pub fn pick_move_destination(current_id: &str, u01: f64) -> &'static UkCityBaseline {
    let total_other: f64 = UK_CITIES
        .iter()
        .filter(|c| c.id != current_id)
        .map(|c| c.pop_weight)
        .sum();
    let target = u01.clamp(0.0, 0.999999999) * total_other;
    let mut acc = 0.0_f64;
    for c in &UK_CITIES {
        if c.id == current_id {
            continue;
        }
        acc += c.pop_weight;
        if target < acc {
            return c;
        }
    }
    UK_CITIES
        .iter()
        .find(|c| c.id != current_id)
        .unwrap_or(&UK_CITIES[0])
}

/// Exact closed-form integral of `max(a + b * cos(theta), 0.0)` over `theta in [t0, t1]` (`b >= 0`).
/// Strictly additive across arbitrary interval splits (`I(t0, t2) == I(t0, t1) + I(t1, t2)` to ~1e-15).
fn integrate_pos_cos(a: f64, b: f64, t0: f64, t1: f64) -> f64 {
    if t1 <= t0 {
        return 0.0;
    }
    let b = b.abs();
    if b == 0.0 || a - b >= 0.0 {
        return (a * (t1 - t0) + b * (t1.sin() - t0.sin())).max(0.0);
    }
    if a + b <= 0.0 {
        return 0.0;
    }
    let alpha = (-a / b).clamp(-1.0, 1.0).acos();
    let tau = std::f64::consts::TAU;
    let pi = std::f64::consts::PI;
    let k_start = ((t0 - pi) / tau).floor() as i64 - 1;
    let k_end = ((t1 + pi) / tau).ceil() as i64 + 1;
    let mut total = 0.0_f64;
    for k in k_start..=k_end {
        let center = (k as f64) * tau;
        let lo = (center - alpha).max(t0);
        let hi = (center + alpha).min(t1);
        if hi > lo {
            total += a * (hi - lo) + b * (hi.sin() - lo.sin());
        }
    }
    total.max(0.0)
}

/// Instantaneous dated PM2.5 concentration (ug/m^3) for a built-in city scenario at absolute
/// calendar day `cal_day` (anchored so Jan 15 = winter peak, Jul 17 = summer trough).
/// Single canonical PM2.5 kernel shared by BOTH hazard rates and chronic organ stock integration.
pub fn dated_city_pm25_at(mean_pm25_ug_m3: f64, seasonal_amp_ug_m3: f64, cal_day: f64) -> f64 {
    let w = std::f64::consts::TAU / 365.25;
    let raw = mean_pm25_ug_m3 + seasonal_amp_ug_m3 * (w * (cal_day - 15.0)).cos();
    raw.max(1.5)
}

/// Exact additive closed-form integrals over calendar days `[cal_day_0, cal_day_1]` of:
/// 1. `PM(d) = max(mean + amp * cos(2*pi*(d - 15)/365.25), 1.5)` (ug/m^3 * days)
/// 2. `max(PM(d) - 5.0, 0.0)` integrated strictly over its true positive arcs above 5.0 ug/m^3 (ug/m^3 * days)
///
/// Split-interval invariant to machine precision regardless of intermediate dummy events!
pub fn integrate_city_pm25_and_excess_over_5(
    mean_pm25_ug_m3: f64,
    seasonal_amp_ug_m3: f64,
    cal_day_0: f64,
    cal_day_1: f64,
) -> (f64, f64) {
    if cal_day_1 <= cal_day_0 {
        return (0.0, 0.0);
    }
    let dt = cal_day_1 - cal_day_0;
    if seasonal_amp_ug_m3 <= 0.0 {
        let pm = mean_pm25_ug_m3.max(1.5);
        return (pm * dt, (pm - 5.0).max(0.0) * dt);
    }
    let w = std::f64::consts::TAU / 365.25;
    let t0 = w * (cal_day_0 - 15.0);
    let t1 = w * (cal_day_1 - 15.0);
    // max(mean + amp*cos, 1.5) = 1.5 + max((mean - 1.5) + amp*cos, 0)
    let pm_int = 1.5 * dt + integrate_pos_cos(mean_pm25_ug_m3 - 1.5, seasonal_amp_ug_m3, t0, t1) / w;
    // max(max(mean + amp*cos, 1.5) - 5.0, 0) == max((mean - 5.0) + amp*cos, 0) since 5.0 > 1.5
    let excess_int = integrate_pos_cos(mean_pm25_ug_m3 - 5.0, seasonal_amp_ug_m3, t0, t1) / w;
    (pm_int, excess_int)
}

/// Deterministic seasonal + personal indoor/commute + shared calendar-weather PM2.5 (ug/m^3).
/// Peak winter occurs around day 15 (mid-January); trough around day 197 (mid-July).
pub fn city_seasonal_pm25(
    city: &UkCityBaseline,
    day_of_year: f64,
    personal_factor: f64,
    calendar_draw_u01: f64,
) -> f64 {
    let phase = 2.0 * std::f64::consts::PI * ((day_of_year - 15.0) / 365.25);
    let seasonal = city.annual_mean_pm25_ug_m3 + city.seasonal_amp_ug_m3 * phase.cos();
    let weather_mult = 0.86 + 0.28 * calendar_draw_u01.clamp(0.0, 1.0);
    let pers = personal_factor.clamp(0.80, 1.25);
    (((seasonal * weather_mult * pers).clamp(1.5, 80.0)) * 1000.0).round() / 1000.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn region_budget_and_distal_peak() {
        for reference in [7.2, 8.] {
            for ventilation in [2., 8., 15., 35., 60., 120.] {
                for i in 0..=1990 {
                    let d = 0.1 + i as f64 * 0.01;
                    let p = deposition(d, ventilation / reference);
                    let v = [p.f_et, p.f_tb, p.f_alv, p.f_exhaled];
                    assert!(v.iter().all(|x| (0.0..=1.).contains(x)));
                    assert!((v.iter().sum::<f64>() - 1.).abs() < 1e-13);
                    if d >= 8. {
                        assert!(p.f_et > 5. * p.f_alv);
                    }
                }
            }
            let p = |d| deposition(d, 10. / reference);
            let distal = |d| p(d).f_tb + p(d).f_alv;
            assert!(distal(2.) > distal(0.1) && distal(2.) > distal(5.));
            assert!(p(0.1).f_alv > p(0.3).f_alv && p(0.1).f_alv > p(0.1).f_tb);
        }
    }

    #[test]
    fn elf_dissolution_and_continuous_input_are_conservative() {
        for ref_rate in [7.2, 8.] {
            for substance in [Inhalant::Albuterol, Inhalant::Budesonide, Inhalant::Pm25] {
                let dep = deposition(2.5, 10. / ref_rate);
                for t in [0., 1e-8, 1., 30., 240., 1440., 1e6] {
                    let mut bolus = AerosolLedger::default();
                    bolus.add(100., dep, t, 0., substance);
                    assert!(bolus.residual().abs() < 1e-12);
                    assert!(bolus.systemic_absorbed_ug >= 0. && bolus.elf_dissolved_ug >= 0.);
                    if t == 0. {
                        assert_eq!(bolus.systemic_absorbed_ug + bolus.elf_dissolved_ug, 0.);
                    }
                }
                let mut whole = AerosolLedger::default();
                whole.add(100., dep, 0., 120., substance);
                for n in [2, 4, 8, 32] {
                    let mut parts = AerosolLedger::default();
                    for i in 0..n {
                        let dt = 120. / n as f64;
                        parts.add(100. / n as f64, dep, dt * i as f64, dt, substance);
                    }
                    assert!((parts.elf_dissolved_ug - whole.elf_dissolved_ug).abs() < 1e-12);
                    assert!((parts.systemic_absorbed_ug - whole.systemic_absorbed_ug).abs() < 1e-12);
                    assert!(parts.residual().abs() < 1e-12);
                }
            }
        }
    }

    fn sample_manifest() -> Manifest {
        Manifest {
            schema: "defra_aurn_snapshot_v1".into(),
            network: "DEFRA_AURN".into(),
            release: "2025-ratified".into(),
            retrieved_utc: "2026-12-14T00:00:00Z".into(),
            source_url: "https://uk-air.defra.gov.uk".into(),
            licence: "OGL-3.0".into(),
            raw_sha256: "a".repeat(64),
            transform_version: "v1.0".into(),
            derived_sha256: "b".repeat(64),
            site_registry_version: "2025".into(),
            timezone_basis: "UTC".into(),
            averaging_rule: "equal_station_hourly_mean".into(),
            coverage_rule: "strict_complete_case".into(),
            city_map_version: "uk_city_v1".into(),
        }
    }

    #[test]
    fn weighted_6_18_and_gap_and_table1_pm105_oracles() {
        assert!((duration_weighted_mean(&[(6.0, Some(8.0)), (18.0, Some(24.0))]).unwrap() - 20.0).abs() < 1e-12);
        assert_eq!(duration_weighted_mean(&[(6.0, None), (18.0, Some(24.0))]), None);

        // Table 1 p=105 arithmetic checks
        let p = 105.0_f64;
        let x = (p.clamp(0.0, 500.0) - 5.0).max(0.0);
        let z = (p - 12.0).max(0.0);
        assert!((0.65 * (x / 100.0).tanh() - 0.495036201).abs() < 1e-8);
        assert!((0.45 * (x / 100.0).tanh() - 0.342717370).abs() < 1e-8);
        assert!(((z / 100.0).min(0.25) - 0.25).abs() < 1e-12);
        assert!((z / 160.0 - 0.58125).abs() < 1e-12);
    }

    #[test]
    fn aurn_complete_case_missing_roadside_and_city_label_invariance() {
        let make_snap = |city: &str, class: StationClassification, gap: bool| -> AurnSnapshot {
            let mut samples = vec![Sample {
                site_code: "LEED".into(),
                pollutant: "PM2.5".into(),
                period_start_us: 0,
                period_end_us: 6 * US_PER_HOUR,
                original_timestamp: None,
                stamp_convention: Some("start_utc".into()),
                unit: "ug/m3".into(),
                value: Some(8.0),
                qa_flag: QaFlag::Valid,
                ratification: RatificationStatus::Ratified,
                known_at_us: 6 * US_PER_HOUR,
                expected_minutes: 360,
                valid_minutes: 360,
                missing_reason: None,
            }];
            if !gap {
                samples.push(Sample {
                    site_code: "LEED".into(),
                    pollutant: "PM2.5".into(),
                    period_start_us: 6 * US_PER_HOUR,
                    period_end_us: 24 * US_PER_HOUR,
                    original_timestamp: None,
                    stamp_convention: Some("start_utc".into()),
                    unit: "ug/m3".into(),
                    value: Some(24.0),
                    qa_flag: QaFlag::Valid,
                    ratification: RatificationStatus::Ratified,
                    known_at_us: 24 * US_PER_HOUR,
                    expected_minutes: 1080,
                    valid_minutes: 1080,
                    missing_reason: None,
                });
            }
            AurnSnapshot {
                snapshot_id: "snap_1".into(),
                manifest: sample_manifest(),
                stations: vec![Station {
                    site_code: "LEED".into(),
                    valid_from_us: 0,
                    valid_to_us: 100 * US_PER_DAY,
                    city_id: city.into(),
                    lat: 53.8,
                    lon: -1.55,
                    crs: "EPSG:4326".into(),
                    classification: class,
                    monitor_method: "FIDAS".into(),
                    source_type: "urban_background".into(),
                }],
                samples,
            }
        };

        let mode = ExposureMode::Residence {
            snapshot_id: "snap_1".into(),
            forecast_mode: ForecastMode::ProspectiveAsKnown,
            frozen_roster_by_city: BTreeMap::new(),
        };
        let res_leeds = vec![ResidenceInterval {
            start_us: 0,
            end_us: 24 * US_PER_HOUR,
            city_id: "leeds".into(),
            time_away_shares: vec![],
        }];
        let res_renamed = vec![ResidenceInterval {
            start_us: 0,
            end_us: 24 * US_PER_HOUR,
            city_id: "city_label_renamed_xyz".into(),
            time_away_shares: vec![],
        }];

        let s1 = resolve(&mode, &res_leeds, Some(&make_snap("leeds", StationClassification::UrbanBackground, false)), 0, 24 * US_PER_HOUR, 24 * US_PER_HOUR).unwrap();
        let s2 = resolve(&mode, &res_renamed, Some(&make_snap("city_label_renamed_xyz", StationClassification::UrbanBackground, false)), 0, 24 * US_PER_HOUR, 24 * US_PER_HOUR).unwrap();
        assert_eq!(s1, s2, "renaming city label at identical measured exposure must produce identical slices");
        let ser = Pm25Series::from_slices(&s1, 0).unwrap();
        assert!((ser.mean_over_interval(0.0, 1.0) - 20.0).abs() < 1e-12);

        // Missing gap MUST fail closed (never clean air 0)!
        assert!(resolve(&mode, &res_leeds, Some(&make_snap("leeds", StationClassification::UrbanBackground, true)), 0, 24 * US_PER_HOUR, 24 * US_PER_HOUR).is_err());

        // Roadside stratum MUST be rejected from urban_background v1 policy!
        assert!(resolve(&mode, &res_leeds, Some(&make_snap("leeds", StationClassification::Roadside, false)), 0, 24 * US_PER_HOUR, 24 * US_PER_HOUR).is_err());
    }
}
