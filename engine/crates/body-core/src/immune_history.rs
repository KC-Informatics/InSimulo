//! C2 · Immune Memory & Vaccination History (`immune_history.rs`).
//!
//! Pure-Rust, append-only vaccination ledger & assay-specific laboratory observation
//! summariser implementing WAVE_BC_IMPLEMENTATION_SPEC.md Section 4 C2 & Section 3:
//! - Strictly read-only with respect to `humoral_immune.rs` (zero mutation of `H`,
//!   zero inferred personal protection, zero duplicate antibody stock).
//! - Append-only `VaccineRecord` with exact duplicate deduplication, disagreeing-ID &
//!   wrong-person fail-closed rejection, linear amendment chains with nondecreasing
//!   `known_at_us` (forks adjudicated as conflicts), half-open year intervals
//!   (`[2020-01-01, 2021-01-01)`), and strict `as_of(ledger, person, forecast_us)`
//!   returning frozen SHA-256 view digests!
//! - Distinct `unknown | documented_absence | documented_receipt` statuses: `documented_absence`
//!   requires explicit category + covered interval (missing paperwork NEVER implies negative).
//! - Assay-specific `LabObservation` table separating serum antibody, measured memory B cells,
//!   and simulated counts (Amanna PMID 17989383; Praphasiri PMID 36735691), blocking incompatible
//!   assay/unit merges, preserving `<LLOQ` as `(0, LLOQ)` and `>ULOQ` as `(ULOQ, None)` (NEVER 0!),
//!   computing exact GMT (`exp(mean(ln y))`) and exact log-normal interval-censored likelihood
//!   `Φ((ln U - μ)/σ) - Φ((ln L - μ)/σ)`!

use crate::lifetime_events::parse_iso_date_days;
use crate::sha256::sha256_hex;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

pub const IMMUNE_HISTORY_PMIDS: &[&str] = &[
    "17989383", // Amanna et al. 2007 NEJM (45 subjects up to 26 yr; 5/8 antigens uncorrelated memory B vs Ab)
    "36735691", // Praphasiri et al. 2023 Vaccine (370 older adults, 203 vs 167, baseline & m1/6/12)
];

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum VaccineStatus {
    Unknown,
    DocumentedAbsence,
    DocumentedReceipt,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum DatePrecision {
    Day,
    Month,
    Year,
    Interval,
    Unknown,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct VaccineRecord {
    pub person_id: String,
    pub record_id: String,
    pub category: String,
    #[serde(default)]
    pub product_id: Option<String>,
    #[serde(default)]
    pub dose_sequence: Option<u8>,
    /// Inclusive lower bound (`YYYY-MM-DD`). For year-only `2020`, supply `2020-01-01` and
    /// `date_end_exclusive_iso = "2021-01-01"` (or `precision = "year"` auto-expands `[Y-01-01, Y+1-01-01)`).
    #[serde(default)]
    pub date_start_iso: Option<String>,
    #[serde(default)]
    pub date_end_exclusive_iso: Option<String>,
    pub precision: DatePrecision,
    pub source: String,
    pub verification_status: String,
    pub status: VaccineStatus,
    pub known_at_us: i64,
    #[serde(default)]
    pub coverage_start_iso: Option<String>,
    #[serde(default)]
    pub coverage_end_iso: Option<String>,
    #[serde(default)]
    pub supersedes: Option<String>,
    #[serde(default)]
    pub reason: Option<String>,
    #[serde(default = "default_version")]
    pub version: u32,
}

fn default_version() -> u32 {
    1
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ResolvedVaccineEntry {
    pub record_id: String,
    pub category: String,
    pub product_id: Option<String>,
    pub dose_sequence: Option<u8>,
    pub status: VaccineStatus,
    pub precision: DatePrecision,
    pub date_start_iso: Option<String>,
    pub date_end_exclusive_iso: Option<String>,
    pub known_at_us: i64,
    pub source: String,
    pub verification_status: String,
    pub supersedes: Option<String>,
    pub reason: Option<String>,
    pub coverage_start_iso: Option<String>,
    pub coverage_end_iso: Option<String>,
    pub version: u32,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct HistoryView {
    pub person_id: String,
    pub forecast_us: i64,
    pub active_records: Vec<ResolvedVaccineEntry>,
    pub superseded_record_ids: Vec<String>,
    pub deduplicated_count: usize,
    pub view_digest_sha256: String,
}

fn normalize_date_bounds(rec: &VaccineRecord) -> Result<(Option<String>, Option<String>), String> {
    match rec.precision {
        DatePrecision::Year => {
            let s = rec
                .date_start_iso
                .as_deref()
                .ok_or_else(|| format!("year-precision record '{}' requires date_start_iso", rec.record_id))?;
            let (y, m, d, _) = parse_iso_date_days(s)?;
            if m != 1 || d != 1 {
                return Err(format!(
                    "year-precision record '{}' must anchor at YYYY-01-01 (got '{s}')",
                    rec.record_id
                ));
            }
            let expected_end = format!("{:04}-01-01", y + 1);
            if let Some(ref oe) = rec.date_end_exclusive_iso {
                if oe != &expected_end {
                    return Err(format!(
                        "year-precision record '{}' end bound '{}' != expected '{expected_end}'",
                        rec.record_id, oe
                    ));
                }
            }
            Ok((Some(format!("{y:04}-01-01")), Some(expected_end)))
        }
        DatePrecision::Unknown => Ok((None, None)),
        _ => {
            if let Some(ref s) = rec.date_start_iso {
                let (_, _, _, sd) = parse_iso_date_days(s)?;
                if let Some(ref e) = rec.date_end_exclusive_iso {
                    let (_, _, _, ed) = parse_iso_date_days(e)?;
                    if ed <= sd {
                        return Err(format!(
                            "record '{}' date_end_exclusive_iso ({e}) must be > date_start_iso ({s})",
                            rec.record_id
                        ));
                    }
                }
            }
            Ok((rec.date_start_iso.clone(), rec.date_end_exclusive_iso.clone()))
        }
    }
}

/// Strictly causal `as_of` view over an append-only vaccination ledger.
/// - Deduplicates exact reimports; rejects disagreeing same `record_id` & wrong-person records.
/// - Enforces linear amendment chains (rejects forks & decreasing `known_at_us`).
/// - Evaluates strictly over versions with `known_at_us <= forecast_us`, returning a frozen SHA-256 digest!
pub fn as_of(
    ledger: &[VaccineRecord],
    person_id: &str,
    forecast_us: i64,
) -> Result<HistoryView, String> {
    if person_id.trim().is_empty() {
        return Err("person_id must be non-empty".into());
    }

    // 1. Validate & deduplicate ALL records in ledger (wrong-person & conflicting IDs fail closed!)
    let mut by_id: BTreeMap<String, VaccineRecord> = BTreeMap::new();
    let mut dedup_count = 0usize;
    for rec in ledger {
        if rec.record_id.trim().is_empty() || rec.category.trim().is_empty() || rec.source.trim().is_empty() {
            return Err("vaccine record requires non-empty record_id, category, and source".into());
        }
        if rec.person_id != person_id {
            return Err(format!(
                "wrong-person vaccine record '{}' ('{}' != '{}')",
                rec.record_id, rec.person_id, person_id
            ));
        }
        normalize_date_bounds(rec)?;
        if rec.version == 0
            || rec.verification_status.trim().is_empty()
            || (rec.precision != DatePrecision::Unknown && rec.date_start_iso.is_none())
            || (rec.precision == DatePrecision::Interval && rec.date_end_exclusive_iso.is_none())
            || (rec.precision == DatePrecision::Unknown
                && (rec.date_start_iso.is_some() || rec.date_end_exclusive_iso.is_some()))
        {
            return Err("invalid vaccine version, verification or precision bounds".into());
        }
        if rec.status == VaccineStatus::DocumentedAbsence {
            match (&rec.coverage_start_iso, &rec.coverage_end_iso) {
                (Some(cs), Some(ce)) => {
                    let sd = parse_iso_date_days(cs)?.3;
                    let ed = parse_iso_date_days(ce)?.3;
                    if ed < sd {
                        return Err(format!("record '{}' coverage_end precedes coverage_start", rec.record_id));
                    }
                }
                _ => {
                    return Err(format!(
                        "documented_absence record '{}' requires explicit coverage_start_iso and coverage_end_iso (missing paperwork is unknown, never negative)",
                        rec.record_id
                    ));
                }
            }
        }
        if let Some(existing) = by_id.get(&rec.record_id) {
            if existing != rec {
                return Err(format!(
                    "conflicting duplicate vaccine record_id '{}' rejected",
                    rec.record_id
                ));
            }
            dedup_count += usize::from(rec.known_at_us <= forecast_us);
            continue;
        }
        by_id.insert(rec.record_id.clone(), rec.clone());
    }

    // 2. Validate amendment graph across full ledger: linear chain (no forks!), valid targets, nondecreasing known_at_us
    let mut superseded_by: BTreeMap<String, String> = BTreeMap::new();
    for rec in by_id.values() {
        if let Some(ref target_id) = rec.supersedes {
            if target_id == &rec.record_id {
                return Err(format!("vaccine record '{}' cannot supersede itself", rec.record_id));
            }
            let target = by_id.get(target_id).ok_or_else(|| {
                format!(
                    "vaccine record '{}' supersedes unknown record_id '{target_id}'",
                    rec.record_id
                )
            })?;
            if rec.known_at_us < target.known_at_us {
                return Err(format!(
                    "amendment '{}' known_at_us ({}) precedes superseded record '{}' ({})",
                    rec.record_id, rec.known_at_us, target_id, target.known_at_us
                ));
            }
            if let Some(other_child) = superseded_by.insert(target_id.clone(), rec.record_id.clone()) {
                return Err(format!(
                    "amendment fork conflict on record '{target_id}': superseded by both '{other_child}' and '{}'",
                    rec.record_id
                ));
            }
        }
    }

    // Strict version ordering rules out cycles even for simultaneous corrections.
    for (parent, child) in &superseded_by {
        if by_id[child].version <= by_id[parent].version {
            return Err("amendment version must increase (cycle or stale version)".into());
        }
    }

    // 3. Filter strictly to records visible at `forecast_us` (`known_at_us <= forecast_us`)
    let visible: Vec<&VaccineRecord> = by_id
        .values()
        .filter(|r| r.known_at_us <= forecast_us)
        .collect();
    let visible_superseded: BTreeSet<&str> = visible
        .iter()
        .filter_map(|r| r.supersedes.as_deref())
        .collect();

    let mut active = Vec::new();
    for rec in &visible {
        if visible_superseded.contains(rec.record_id.as_str()) {
            continue;
        }
        let (ds, de) = normalize_date_bounds(rec)?;
        active.push(ResolvedVaccineEntry {
            record_id: rec.record_id.clone(),
            category: rec.category.clone(),
            product_id: rec.product_id.clone(),
            dose_sequence: rec.dose_sequence,
            status: rec.status,
            precision: rec.precision,
            date_start_iso: ds,
            date_end_exclusive_iso: de,
            known_at_us: rec.known_at_us,
            source: rec.source.clone(),
            verification_status: rec.verification_status.clone(),
            supersedes: rec.supersedes.clone(),
            reason: rec.reason.clone(),
            coverage_start_iso: rec.coverage_start_iso.clone(),
            coverage_end_iso: rec.coverage_end_iso.clone(),
            version: rec.version,
        });
    }
    active.sort_by(|a, b| {
        a.date_start_iso
            .cmp(&b.date_start_iso)
            .then_with(|| a.record_id.cmp(&b.record_id))
    });

    // Deterministic frozen SHA-256 digest of the active view at `forecast_us`
    // Length-delimited JSON strings keep source and product IDs unambiguous.
    let canonical = serde_json::to_vec(&("kc_immune_history_view_v2", person_id, &active))
        .map_err(|e| e.to_string())?;
    let view_digest = sha256_hex(&canonical);

    let mut sup_list: Vec<String> = visible_superseded.into_iter().map(|s| s.to_string()).collect();
    sup_list.sort();

    Ok(HistoryView {
        person_id: person_id.into(),
        forecast_us,
        active_records: active,
        superseded_record_ids: sup_list,
        deduplicated_count: dedup_count,
        view_digest_sha256: view_digest,
    })
}

// ---------------------------------------------------------------------------
// Assay-Specific Laboratory Observation Table, Exact GMT & Censored Log-Normal Likelihood
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum SeriesKind {
    SerumAntibody,
    MeasuredMemoryBCell,
    SimulatedHumoralCount,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum LabQualifier {
    Exact,
    BelowLloq,
    AboveUloq,
    IntervalCensored,
    MissingVisit,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct LabObservation {
    pub person_id: String,
    pub lab_id: String,
    pub visit_id: String,
    pub series_kind: SeriesKind,
    pub assay_id: String,
    pub method_version: String,
    pub analyte: String,
    #[serde(default)]
    pub strain: Option<String>,
    pub specimen_type: String,
    pub specimen_start_iso: String,
    #[serde(default)]
    pub specimen_end_exclusive_iso: Option<String>,
    pub reported_at_us: i64,
    pub known_at_us: i64,
    pub unit: String,
    #[serde(default)]
    pub lloq: Option<f64>,
    #[serde(default)]
    pub uloq: Option<f64>,
    /// Positive exact value (for `Exact`).
    #[serde(default)]
    pub exact_value: Option<f64>,
    /// Positive lower bound (`Some(0.0)` open lower bound for `<LLOQ`; `Some(ULOQ)` for `>ULOQ`).
    #[serde(default)]
    pub lower_bound: Option<f64>,
    /// Positive upper bound (`Some(LLOQ)` for `<LLOQ`; `None` for unbounded `>ULOQ`).
    #[serde(default)]
    pub upper_bound: Option<f64>,
    pub qualifier: LabQualifier,
    pub source: String,
    pub verification: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct AssaySpec {
    pub series_kind: SeriesKind,
    pub assay_id: String,
    pub method_version: String,
    pub analyte: String,
    #[serde(default)]
    pub strain: Option<String>,
    pub unit: String,
    /// Optional log-normal parameters `(mu_log, sigma_log)` for evaluating censored interval likelihoods.
    #[serde(default)]
    pub eval_lognormal_mu: Option<f64>,
    #[serde(default)]
    pub eval_lognormal_sigma: Option<f64>,
}

pub fn normal_cdf(z: f64) -> f64 {
    let tail = 0.5 * erfc_nonnegative(z.abs() / std::f64::consts::SQRT_2);
    if z < 0. {
        tail
    } else {
        1. - tail
    }
}

// Evaluate the small tail directly. Subtracting a rounded CDF from 1 loses it.
fn erfc_nonnegative(ax: f64) -> f64 {
    if ax == f64::INFINITY {
        return 0.;
    }
    // High-accuracy Winitzki/Abramowitz-style series for small ax, continued fraction for larger ax
    if ax < 2.2 {
        // Taylor series: erf(x) = (2/sqrt(pi)) * sum_{n=0..} (-1)^n x^(2n+1) / (n! (2n+1))
        let mut term = ax;
        let mut sum = ax;
        let x2 = ax * ax;
        for n in 1..40 {
            term *= -x2 / (n as f64);
            let add = term / ((2 * n + 1) as f64);
            sum += add;
            if add.abs() < 1e-16 * sum.abs() {
                break;
            }
        }
        return 1. - (sum * std::f64::consts::FRAC_2_SQRT_PI).clamp(-1.0, 1.0);
    }
    // Complementary error function continued fraction for ax >= 2.2:
    // erfc(x) = (e^(-x^2) / sqrt(pi)) * (1 / (x + (1/2)/(x + 1/(x + (3/2)/(x + ...)))))
    let mut cf = 0.0_f64;
    for k in (1..=40).rev() {
        let a = 0.5 * (k as f64);
        cf = a / (ax + cf);
    }
    let erfc = ((-ax * ax).exp() / std::f64::consts::PI.sqrt()) / (ax + cf);
    erfc.clamp(0.0, 1.0)
}

/// Evaluate exact log-normal interval likelihood contribution for one observation given `(mu, sigma)`:
/// - `BelowLloq` `(0, U)`: `Φ((ln U - μ)/σ)`
/// - `AboveUloq` `(L, ∞)`: `1 - Φ((ln L - μ)/σ)`
/// - `IntervalCensored` `(L, U)`: `Φ((ln U - μ)/σ) - Φ((ln L - μ)/σ)`
/// - `Exact` `y`: log-normal density on `ln y`: `exp(-0.5*((ln y - μ)/σ)^2) / (σ * sqrt(2π))`
pub fn lognormal_obs_likelihood(obs: &LabObservation, mu: f64, sigma: f64) -> Result<f64, String> {
    if !mu.is_finite() || !sigma.is_finite() || sigma <= 0.0 {
        return Err("log-normal mu must be finite and sigma > 0".into());
    }
    match obs.qualifier {
        LabQualifier::BelowLloq => {
            let u = obs.upper_bound.or(obs.lloq).ok_or("below_lloq requires positive upper_bound/lloq")?;
            if u <= 0.0 {
                return Err("lloq must be > 0".into());
            }
            Ok(normal_cdf((u.ln() - mu) / sigma))
        }
        LabQualifier::AboveUloq => {
            let l = obs.lower_bound.or(obs.uloq).ok_or("above_uloq requires positive lower_bound/uloq")?;
            if l <= 0.0 {
                return Err("uloq must be > 0".into());
            }
            Ok(normal_cdf((mu - l.ln()) / sigma))
        }
        LabQualifier::IntervalCensored => {
            let l = obs.lower_bound.ok_or("interval_censored requires positive lower_bound")?;
            let u = obs.upper_bound.ok_or("interval_censored requires positive upper_bound")?;
            if l <= 0.0 || u <= l {
                return Err("interval_censored requires 0 < lower_bound < upper_bound".into());
            }
            let a = (l.ln() - mu) / sigma;
            let b = (u.ln() - mu) / sigma;
            Ok(if a > 0. {
                normal_cdf(-a) - normal_cdf(-b)
            } else {
                normal_cdf(b) - normal_cdf(a)
            }
            .max(0.0))
        }
        LabQualifier::Exact => {
            let y = obs.exact_value.ok_or("exact observation requires positive exact_value")?;
            if y <= 0.0 {
                return Err("exact titer/concentration must be > 0".into());
            }
            let z = (y.ln() - mu) / sigma;
            Ok((-0.5 * z * z).exp() / (sigma * (2.0 * std::f64::consts::PI).sqrt()))
        }
        LabQualifier::MissingVisit => Ok(1.0),
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct VisitAssaySummary {
    pub visit_id: Option<String>,
    pub specimen_type: Option<String>,
    pub assay_id: String,
    pub series_kind: SeriesKind,
    pub unit: String,
    pub participant_count: usize,
    pub exact_count: usize,
    pub left_censored_count: usize,
    pub right_censored_count: usize,
    pub interval_censored_count: usize,
    pub missing_visit_count: usize,
    pub exact_gmt: Option<f64>,
    pub censored_status: String,
    pub censored_bound_low: Option<f64>,
    pub censored_bound_high: Option<f64>,
    pub likelihood_contributions: Vec<f64>,
}

/// Strictly assay-matched laboratory summariser: rejects cross-assay, cross-series, or unit
/// mismatches; never converts `<LLOQ` to `0`; computes exact GMT and log-normal likelihoods!
pub fn summarise_assay(
    labs: &[LabObservation],
    spec: &AssaySpec,
    cutoff_us: i64,
) -> Result<VisitAssaySummary, String> {
    if spec.assay_id.trim().is_empty() || spec.unit.trim().is_empty() {
        return Err("assay_spec requires non-empty assay_id and unit".into());
    }
    let mut seen_lab_ids: BTreeMap<String, &LabObservation> = BTreeMap::new();
    if spec.eval_lognormal_mu.is_some() != spec.eval_lognormal_sigma.is_some()
        || spec.eval_lognormal_sigma.is_some_and(|v| v <= 0.)
    {
        return Err("likelihood requires both mu and positive sigma".into());
    }
    let mut visible: Vec<&LabObservation> = Vec::new();
    for lab in labs {
        if let Some(prev) = seen_lab_ids.get(&lab.lab_id) {
            if *prev != lab {
                return Err(format!("conflicting duplicate lab_id '{}' rejected", lab.lab_id));
            }
            continue;
        }
        seen_lab_ids.insert(lab.lab_id.clone(), lab);
        if lab.known_at_us > cutoff_us {
            continue;
        }
        if lab.reported_at_us > lab.known_at_us
            || [
                &lab.person_id,
                &lab.visit_id,
                &lab.lab_id,
                &lab.source,
                &lab.verification,
                &lab.specimen_type,
                &lab.analyte,
                &lab.method_version,
            ]
            .iter()
            .any(|s| s.trim().is_empty())
        {
            return Err("invalid lab identity or report chronology".into());
        }
        let start = parse_iso_date_days(&lab.specimen_start_iso)?.3;
        if let Some(end) = &lab.specimen_end_exclusive_iso {
            if parse_iso_date_days(end)?.3 <= start {
                return Err("invalid specimen interval".into());
            }
        }
        if visible
            .first()
            .is_some_and(|v| v.visit_id != lab.visit_id || v.specimen_type != lab.specimen_type)
        {
            return Err("cannot pool different visits or specimen types".into());
        }
        // Strictly block incompatible series, assays, method versions, analytes, strains, or units!
        if lab.series_kind != spec.series_kind {
            return Err(format!(
                "incompatible series_kind {:?} != {:?} (keep serum antibody, memory B cell, and simulated counts separate)",
                lab.series_kind, spec.series_kind
            ));
        }
        if lab.assay_id != spec.assay_id || lab.method_version != spec.method_version {
            return Err(format!(
                "incompatible assay/method '{}/{}' != '{}/{}' (no validated crosswalk)",
                lab.assay_id, lab.method_version, spec.assay_id, spec.method_version
            ));
        }
        if lab.analyte != spec.analyte || lab.strain != spec.strain || lab.unit != spec.unit {
            return Err(format!(
                "incompatible analyte/strain/unit on lab '{}'",
                lab.lab_id
            ));
        }
        if [lab.lloq, lab.uloq]
            .into_iter()
            .flatten()
            .any(|x| !x.is_finite() || x <= 0.)
        {
            return Err("reporting limits must be finite and positive".into());
        }
        if lab.qualifier != LabQualifier::Exact && lab.exact_value.is_some() {
            return Err("non-exact result must NOT substitute zero or any exact value".into());
        }
        if matches!(
            lab.qualifier,
            LabQualifier::Exact | LabQualifier::MissingVisit
        ) && (lab.lower_bound.is_some() || lab.upper_bound.is_some())
        {
            return Err("unexpected censoring bounds".into());
        }
        if let (Some(lo), Some(hi)) = (lab.lloq, lab.uloq) {
            if !lo.is_finite() || !hi.is_finite() || lo <= 0.0 || hi <= lo {
                return Err(format!("invalid LLOQ/ULOQ order on lab '{}'", lab.lab_id));
            }
        }
        match lab.qualifier {
            LabQualifier::Exact => {
                let y = lab.exact_value.ok_or_else(|| format!("exact lab '{}' missing exact_value", lab.lab_id))?;
                if lab.lloq.is_some_and(|lo| y < lo) || lab.uloq.is_some_and(|hi| y > hi) {
                    return Err("exact result outside assay range".into());
                }
                if !y.is_finite() || y <= 0.0 {
                    return Err(format!("exact lab '{}' must have positive finite value (got {y})", lab.lab_id));
                }
            }
            LabQualifier::BelowLloq => {
                let u = lab.upper_bound.or(lab.lloq).ok_or_else(|| format!("below_lloq lab '{}' missing upper_bound/lloq", lab.lab_id))?;
                if !u.is_finite() || u <= 0.0 {
                    return Err(format!("below_lloq lab '{}' upper bound must be > 0", lab.lab_id));
                }
                if lab.lower_bound.is_some_and(|l| l != 0.)
                    || lab.lloq.is_some_and(|limit| u != limit)
                {
                    return Err("inconsistent below-LLOQ interval".into());
                }
            }
            LabQualifier::AboveUloq => {
                let l = lab.lower_bound.or(lab.uloq).ok_or_else(|| format!("above_uloq lab '{}' missing lower_bound/uloq", lab.lab_id))?;
                if lab.upper_bound.is_some() || lab.uloq.is_some_and(|limit| l != limit) {
                    return Err("inconsistent above-ULOQ interval".into());
                }
                if !l.is_finite() || l <= 0.0 {
                    return Err(format!("above_uloq lab '{}' lower bound must be > 0", lab.lab_id));
                }
            }
            LabQualifier::IntervalCensored => {
                let (Some(l), Some(u)) = (lab.lower_bound, lab.upper_bound) else {
                    return Err(format!("interval_censored lab '{}' requires lower_bound and upper_bound", lab.lab_id));
                };
                if !l.is_finite() || !u.is_finite() || l <= 0.0 || u <= l
                    || lab.lloq.is_some_and(|lo| l < lo) || lab.uloq.is_some_and(|hi| u > hi) {
                    return Err(format!("interval_censored lab '{}' requires 0 < lower < upper", lab.lab_id));
                }
            }
            LabQualifier::MissingVisit => {}
        }
        visible.push(lab);
    }

    let participants: BTreeSet<&str> = visible.iter().map(|l| l.person_id.as_str()).collect();
    let mut exact_logs = Vec::new();
    let mut left_c = 0usize;
    let mut right_c = 0usize;
    let mut int_c = 0usize;
    let mut miss_v = 0usize;
    let mut max_left_u = 0.0_f64;
    let mut min_right_l = f64::INFINITY;
    let mut likelihoods = Vec::new();

    for l in &visible {
        match l.qualifier {
            LabQualifier::Exact => exact_logs.push(l.exact_value.unwrap().ln()),
            LabQualifier::BelowLloq => {
                left_c += 1;
                max_left_u = max_left_u.max(l.upper_bound.or(l.lloq).unwrap());
            }
            LabQualifier::AboveUloq => {
                right_c += 1;
                min_right_l = min_right_l.min(l.lower_bound.or(l.uloq).unwrap());
            }
            LabQualifier::IntervalCensored => int_c += 1,
            LabQualifier::MissingVisit => miss_v += 1,
        }
        if let (Some(mu), Some(sig)) = (spec.eval_lognormal_mu, spec.eval_lognormal_sigma) {
            likelihoods.push(lognormal_obs_likelihood(l, mu, sig)?);
        }
    }

    let n_non_missing = exact_logs.len() + left_c + right_c + int_c;
    let (exact_gmt, censored_status, b_lo, b_hi) = if n_non_missing == 0 {
        (None, "no_observations".into(), None, None)
    } else if left_c == n_non_missing {
        (None, "unidentified_all_left_censored".into(), Some(0.0), Some(max_left_u))
    } else if right_c == n_non_missing {
        (None, "unidentified_all_right_censored".into(), Some(min_right_l), None)
    } else if left_c == 0 && right_c == 0 && int_c == 0 {
        let gmt = (exact_logs.iter().sum::<f64>() / (exact_logs.len() as f64)).exp();
        (Some(gmt), "exact_uncensored".into(), None, None)
    } else {
        let exact_only = if !exact_logs.is_empty() {
            Some((exact_logs.iter().sum::<f64>() / (exact_logs.len() as f64)).exp())
        } else {
            None
        };
        (exact_only, "partially_censored_requires_interval_likelihood".into(), None, None)
    };

    Ok(VisitAssaySummary {
        visit_id: visible.first().map(|l| l.visit_id.clone()),
        specimen_type: visible.first().map(|l| l.specimen_type.clone()),
        assay_id: spec.assay_id.clone(),
        series_kind: spec.series_kind,
        unit: spec.unit.clone(),
        participant_count: participants.len(),
        exact_count: exact_logs.len(),
        left_censored_count: left_c,
        right_censored_count: right_c,
        interval_censored_count: int_c,
        missing_visit_count: miss_v,
        exact_gmt,
        censored_status,
        censored_bound_low: b_lo,
        censored_bound_high: b_hi,
        likelihood_contributions: likelihoods,
    })
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImmuneHistoryEvaluateRequest {
    /// Assay summaries default to matched groups, never taken as a personal chart.
    #[serde(default)]
    pub personal_assay: bool,
    pub person_id: String,
    pub forecast_us: i64,
    #[serde(default)]
    pub vaccine_ledger: Vec<VaccineRecord>,
    #[serde(default)]
    pub labs: Vec<LabObservation>,
    #[serde(default)]
    pub assay_spec: Option<AssaySpec>,
}

/// Pure-JSON WASM entrypoint (`immune_history_evaluate_json`).
pub fn immune_history_evaluate_json(raw: &str) -> Result<Value, String> {
    let req: ImmuneHistoryEvaluateRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid immune_history JSON: {e}"))?;
    let history_view = as_of(&req.vaccine_ledger, &req.person_id, req.forecast_us)?;
    if req.personal_assay && req.labs.iter().any(|l| l.person_id != req.person_id) {
        return Err("wrong-person lab in personal assay".into());
    }
    let assay_summary = if let Some(ref spec) = req.assay_spec {
        Some(summarise_assay(&req.labs, spec, req.forecast_us)?)
    } else {
        None
    };
    Ok(json!({
        "schema": "kc_immune_history_v1",
        "read_only_with_respect_to_humoral_solver": true,
        "history_view": history_view,
        "assay_summary": assay_summary,
        "assay_scope": if req.personal_assay {"personal"} else {"matched_visit_group"},
        "provenance_pmids": IMMUNE_HISTORY_PMIDS,
    }))
}

// ---------------------------------------------------------------------------
// Longitudinal Vaccine Protection Modifier (Non-Overlapping with Humoral ODE)
// ---------------------------------------------------------------------------

pub const IMMUNE_PROTECTION_PMIDS: &[&str] = &[
    "17989383", // Amanna et al. 2007 NEJM (longitudinal humoral memory durability)
    "36735691", // Praphasiri et al. 2023 PLoS One (influenza vaccine immune responses)
    "27061888", // Belongia et al. 2016 Lancet Infect Dis (influenza VE meta-analysis: 33% H3N2, 54% B, 61% H1N1pdm09)
    "25785969", // Bonten et al. 2015 NEJM (CAPiTA PCV13: 45.6% vaccine-type CAP, 5.1% [95% CI -5.1..14.2] all-cause CAP)
    "27188665", // Gershon et al. 2015 Nat Rev Dis Primers (varicella-zoster natural & vaccine immunity)
];

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct VaccineProtectionEstimate {
    pub category: String,
    pub documented: bool,
    /// Valid deduplicated dose count (minimum 28-day spacing enforced).
    pub valid_dose_count: usize,
    /// Relative incidence-modifier protection fraction in `[0.0, 0.95]` (`0.0` if undocumented).
    /// Note: For pneumococcal PCV13 this reflects Bonten 2015 vaccine-type CAP efficacy (45.6% peak;
    /// all-cause CAP in CAPiTA was 5.1% [95% CI -5.1 to 14.2]); waning shapes are illustrative priors.
    pub protection_fraction_01: f64,
    /// Separate illustrative conditional severity-attenuation modifier (distinct estimand from incidence VE).
    pub illustrative_conditional_severity_modifier_01: f64,
    pub days_since_latest_dose: Option<f64>,
    pub role: &'static str,
}

// CAPiTA, Bonten et al. (PMID 25785969): separate first-episode endpoints.
// The all-cause point estimate (95% CI -5.1% to 14.2%) is an illustrative
// scenario for untyped CAP, not evidence of a significant all-cause benefit.
const PCV13_VACCINE_TYPE_VE: f64 = 0.456;
const PCV13_ALL_CAP_VE: f64 = 0.051;

pub(crate) fn all_cause_cap_protection(vaccinations: &[(&str, i64)], at_us: i64) -> f64 {
    let vt = longitudinal_vaccine_protection(vaccinations, "pneumococcal", at_us);
    // Reuse only the onset/waning envelope. Apply the all-cause endpoint once.
    PCV13_ALL_CAP_VE * (vt.protection_fraction_01 / PCV13_VACCINE_TYPE_VE)
}

/// Exact canonical vaccine category mapping (NO substring matching: `"haemophilus_influenzae_type_b"`
/// is strictly `"hib"` and NEVER matches `"influenza"`!).
pub fn canonical_vaccine_category(raw: &str) -> Option<&'static str> {
    let norm = raw.trim().to_ascii_lowercase().replace(['-', ' '], "_");
    match norm.as_str() {
        "influenza" | "seasonal_influenza" | "flu" | "qiv" | "qive" | "qivc" | "tiv" | "laiv"
        | "iia" | "iiav" | "influenza_vaccine" | "flu_vaccine" => Some("influenza"),
        // Legacy generic PCV scenarios assume PCV13. Other explicit products
        // remain documented but have no product-specific CAPiTA coefficient.
        "pneumococcal" | "pcv" | "pcv13"
        | "prevnar" | "pneumococcal_vaccine" => Some("pneumococcal"),
        "varicella" | "vzv" | "chickenpox" | "varivax" | "varilrix" | "mmrv"
        | "varicella_vaccine" => Some("varicella"),
        "hib" | "haemophilus_influenzae_type_b" | "haemophilus_influenzae_b" => Some("hib"),
        _ => None,
    }
}

/// Pure, read-only longitudinal vaccine protection lookup over documented vaccination timestamps.
/// Strictly non-double-counting relative to the acute `humoral_immune.rs` ODE:
/// - Exact canonical category matching (Hib never cross-matches influenza!).
/// - Deduplicates same-day / <28-day duplicate administrations (identical record IDs or separate IDs).
/// - Retains residual protection from prior valid doses during a booster's 14-day ramp-up via max envelope!
pub fn longitudinal_vaccine_protection(
    vaccinations: &[(&str, i64)],
    category: &str,
    at_us: i64,
) -> VaccineProtectionEstimate {
    let target = canonical_vaccine_category(category)
        .unwrap_or_else(|| category.trim())
        .to_ascii_lowercase();
    let mut matched_times: Vec<i64> = vaccinations
        .iter()
        .filter_map(|&(cat, v_us)| {
            if v_us > at_us {
                return None;
            }
            let canon = canonical_vaccine_category(cat)?;
            (canon == target.as_str()).then_some(v_us)
        })
        .collect();
    matched_times.sort_unstable();

    // Enforce minimum immunological spacing (28 days) so same-day duplicate entries
    // with distinct record IDs never inflate protection or count as a second booster dose.
    let min_spacing_us = 28 * crate::longitudinal::US_PER_DAY;
    let mut valid_doses: Vec<i64> = Vec::new();
    for t in matched_times {
        if valid_doses.last().is_none_or(|&prev| t - prev >= min_spacing_us) {
            valid_doses.push(t);
        }
    }

    if valid_doses.is_empty() {
        return VaccineProtectionEstimate {
            category: target,
            documented: false,
            valid_dose_count: 0,
            protection_fraction_01: 0.0,
            illustrative_conditional_severity_modifier_01: 0.0,
            days_since_latest_dose: None,
            role: "illustrative_longitudinal_incidence_modifier_non_overlapping_with_humoral_ode",
        };
    }

    // Evaluate envelope max_i p_i(at_us) across all prior valid spaced doses so a booster
    // at day 365 retains residual protection from day 0 during its 14-day onset ramp!
    let mut best_eff = 0.0_f64;
    for (idx, &dose_us) in valid_doses.iter().enumerate() {
        let elapsed_days = ((at_us - dose_us) as f64) / (crate::longitudinal::US_PER_DAY as f64);
        let ramp = (elapsed_days / 14.0).clamp(0.0, 1.0);
        let dose_num = idx + 1;
        let eff = match target.as_str() {
            // Illustrative seasonal scenario anchored to Belongia 2016 (33% H3N2, 54% B, 61% H1N1pdm09)
            "influenza" => {
                let wane = (-(elapsed_days / 420.0).powi(2)).exp();
                0.52 * ramp * wane.max(0.18 * (-(elapsed_days / 1825.0)).exp())
            }
            // Anchored to Bonten 2015 CAPiTA PCV13 vaccine-type CAP (45.6% peak; note all-cause CAP was 5.1% [-5.1..14.2])
            "pneumococcal" => {
                // Illustrative plateau over the mean follow-up (3.97 y), then
                // extrapolate with the existing illustrative decay timescale.
                let years_after = (elapsed_days / 365.25 - 3.97).max(0.0);
                PCV13_VACCINE_TYPE_VE * ramp * (-years_after / 10.0).exp().max(0.15)
            }
            // Varicella: 85% (1 valid dose) / 93% (2+ valid doses spaced >=28d), durable lifetime protection
            "varicella" => {
                let peak = if dose_num >= 2 { 0.93 } else { 0.85 };
                peak * ramp * (-(elapsed_days / (45.0 * 365.25))).exp().max(0.70)
            }
            _ => 0.35 * ramp * (-(elapsed_days / (5.0 * 365.25))).exp(),
        };
        if eff > best_eff {
            best_eff = eff;
        }
    }

    let latest_us = *valid_doses.last().unwrap();
    let latest_elapsed = ((at_us - latest_us) as f64) / (crate::longitudinal::US_PER_DAY as f64);
    let rounded_eff = (best_eff.clamp(0.0, 0.95) * 1e6).round() / 1e6;
    // Separate illustrative conditional severity modifier (distinct from incidence VE; never applied across pathogens)
    let cond_sev = if target == "pneumococcal" {
        // CAPiTA measured prevention. Do not attenuate an established CAP case again.
        0.0
    } else {
        ((0.55 * rounded_eff).clamp(0.0, 0.55) * 1e6).round() / 1e6
    };

    VaccineProtectionEstimate {
        category: target,
        documented: true,
        valid_dose_count: valid_doses.len(),
        protection_fraction_01: rounded_eff,
        illustrative_conditional_severity_modifier_01: cond_sev,
        days_since_latest_dose: Some((latest_elapsed * 1000.0).round() / 1000.0),
        role: "illustrative_longitudinal_incidence_modifier_non_overlapping_with_humoral_ode",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn capita_endpoints_are_distinct() {
        let day = crate::longitudinal::US_PER_DAY;
        let doses = [("pcv13", 0)];
        let vt = longitudinal_vaccine_protection(&doses, "pneumococcal", 30 * day);
        assert_eq!(vt.protection_fraction_01, 0.456);
        assert_eq!(vt.illustrative_conditional_severity_modifier_01, 0.0);
        assert_eq!(all_cause_cap_protection(&doses, 0), 0.0);
        assert_eq!(all_cause_cap_protection(&doses, 7 * day), 0.0255);
        assert_eq!(all_cause_cap_protection(&doses, 30 * day), 0.051);
        assert_eq!(all_cause_cap_protection(&[("ppsv23", 0)], 30 * day), 0.0);
    }

    #[test]
    fn worked_2020_2022_2023_amendment_and_frozen_digest_oracle() {
        let rec_a = VaccineRecord {
            person_id: "p1".into(),
            record_id: "a".into(),
            category: "influenza".into(),
            product_id: Some("QIVe".into()),
            dose_sequence: Some(1),
            date_start_iso: Some("2020-01-01".into()),
            date_end_exclusive_iso: None,
            precision: DatePrecision::Year,
            source: "gp".into(),
            verification_status: "verified".into(),
            status: VaccineStatus::DocumentedReceipt,
            known_at_us: 2021,
            coverage_start_iso: None,
            coverage_end_iso: None,
            supersedes: None,
            reason: None,
            version: 1,
        };
        let rec_b = VaccineRecord {
            record_id: "b".into(),
            date_start_iso: Some("2019-01-01".into()),
            known_at_us: 2023,
            supersedes: Some("a".into()),
            reason: Some("date_correction".into()),
            version: 2,
            ..rec_a.clone()
        };
        let ledger_before = vec![rec_a.clone(), rec_a.clone()];
        let ledger_after = vec![rec_a.clone(), rec_a, rec_b];

        let v2020 = as_of(&ledger_after, "p1", 2020).unwrap();
        let v2022_before = as_of(&ledger_before, "p1", 2022).unwrap();
        let v2022_after = as_of(&ledger_after, "p1", 2022).unwrap();
        let v2023 = as_of(&ledger_after, "p1", 2023).unwrap();

        assert!(v2020.active_records.is_empty());
        assert_eq!(v2022_after.active_records[0].date_start_iso.as_deref(), Some("2020-01-01"));
        assert_eq!(v2022_after.active_records[0].date_end_exclusive_iso.as_deref(), Some("2021-01-01"));
        assert_eq!(v2022_after.view_digest_sha256, v2022_before.view_digest_sha256, "2023 amendment must NOT alter frozen 2022 digest");
        assert_eq!(v2023.active_records[0].date_start_iso.as_deref(), Some("2019-01-01"));
        assert_eq!(v2023.deduplicated_count, 1);
    }

    #[test]
    fn gmt_and_censored_lognormal_likelihood_oracles() {
        let mk_lab = |id: &str, q: LabQualifier, exact: Option<f64>, lo: Option<f64>, hi: Option<f64>| LabObservation {
            person_id: format!("p_{id}"),
            lab_id: id.into(),
            visit_id: "m1".into(),
            series_kind: SeriesKind::SerumAntibody,
            assay_id: "hai_h3n2".into(),
            method_version: "v1".into(),
            analyte: "HAI".into(),
            strain: Some("A/H3N2".into()),
            specimen_type: "serum".into(),
            specimen_start_iso: "2024-11-01".into(),
            specimen_end_exclusive_iso: None,
            reported_at_us: 100,
            known_at_us: 100,
            unit: "titer".into(),
            lloq: Some(10.0),
            uloq: Some(640.0),
            exact_value: exact,
            lower_bound: lo,
            upper_bound: hi,
            qualifier: q,
            source: "lab".into(),
            verification: "verified".into(),
        };
        let spec = AssaySpec {
            series_kind: SeriesKind::SerumAntibody,
            assay_id: "hai_h3n2".into(),
            method_version: "v1".into(),
            analyte: "HAI".into(),
            strain: Some("A/H3N2".into()),
            unit: "titer".into(),
            eval_lognormal_mu: Some(10.0_f64.ln()),
            eval_lognormal_sigma: Some(1.0),
        };
        // GMT of 10 and 40 == 20.0
        let s_gmt = summarise_assay(
            &[
                mk_lab("l1", LabQualifier::Exact, Some(10.0), None, None),
                mk_lab("l2", LabQualifier::Exact, Some(40.0), None, None),
            ],
            &spec,
            200,
        )
        .unwrap();
        assert!((s_gmt.exact_gmt.unwrap() - 20.0).abs() < 1e-12);

        // Censored likelihood oracles at mu=ln(10), sigma=1:
        // left <10 -> 0.5, right >10 -> 0.5, interval [10*e^-1, 10*e^1] -> 0.6826894921
        let l_left = lognormal_obs_likelihood(&mk_lab("c1", LabQualifier::BelowLloq, None, Some(0.0), Some(10.0)), 10.0_f64.ln(), 1.0).unwrap();
        let l_right = lognormal_obs_likelihood(&mk_lab("c2", LabQualifier::AboveUloq, None, Some(10.0), None), 10.0_f64.ln(), 1.0).unwrap();
        let l_int = lognormal_obs_likelihood(
            &mk_lab("c3", LabQualifier::IntervalCensored, None, Some(10.0 * (-1.0_f64).exp()), Some(10.0 * 1.0_f64.exp())),
            10.0_f64.ln(),
            1.0,
        )
        .unwrap();
        assert!((l_left - 0.5).abs() < 1e-9);
        assert!((l_right - 0.5).abs() < 1e-9);
        assert!((l_int - 0.6826894921).abs() < 1e-7);
    }
}
