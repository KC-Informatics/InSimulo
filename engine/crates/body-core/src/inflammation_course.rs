//! Independent UC record replay, never a diagnosis from an IBS-D or microbiome scenario.
//! JSON: {subject,person_id,as_of_us,course_id:"uc_course_v1",diagnosis:"documented",
//! visits:[{id,at_us,known_at_us?,data:{activity:"inactive",...}}]}. The caller supplies
//! the complete dated ledger. Replaying a prefix requires no mutable global state.
//! See tools/test_inflammation_course_wasm.mjs for the versioned forecast interface.

use crate::longitudinal::{MAX_LIFESPAN_US, US_PER_DAY};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

pub(crate) fn validate_subject(s: &str) -> Result<(), String> {
    if matches!(s, "female_ref" | "male_ref") {
        Ok(())
    } else {
        Err("unknown reference body".into())
    }
}

#[derive(Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub(crate) struct Record<T> {
    pub id: String,
    pub at_us: i64,
    pub known_at_us: Option<i64>,
    pub source: Option<String>,
    pub data: T,
}
impl<T> Record<T> {
    pub fn validate_time(&self) -> Result<(), String> {
        if self.id.trim().is_empty()
            || !(0..=MAX_LIFESPAN_US).contains(&self.at_us)
            || self
                .known_at_us
                .is_some_and(|t| t < self.at_us || t > MAX_LIFESPAN_US)
        {
            return Err("invalid event identity or chronology".into());
        }
        Ok(())
    }
    pub fn available(&self, as_of: i64) -> bool {
        self.known_at_us.unwrap_or(self.at_us) <= as_of
    }
}

/// One person per request, one event-ID namespace across all typed streams.
/// Validate the complete submission before restricting the observable prefix.
pub(crate) struct RecordIds(BTreeSet<String>);

impl RecordIds {
    pub fn new(person: &str, cut: i64) -> Result<Self, String> {
        if person.trim().is_empty() || !(0..=MAX_LIFESPAN_US).contains(&cut) {
            return Err("invalid person or cutoff".into());
        }
        Ok(Self(BTreeSet::new()))
    }

    pub fn claim<T>(&mut self, row: &Record<T>) -> Result<(), String> {
        row.validate_time()?;
        if !self.0.insert(row.id.clone()) {
            return Err("conflicting duplicate event id across streams".into());
        }
        Ok(())
    }

    pub fn stream<T: PartialEq>(&mut self, rows: Vec<Record<T>>) -> Result<Vec<Record<T>>, String> {
        let mut by_id = BTreeMap::new();
        for row in rows {
            if let Some(prior) = by_id.get(&row.id) {
                if prior != &row {
                    return Err("conflicting duplicate event id".into());
                }
                continue;
            }
            self.claim(&row)?;
            by_id.insert(row.id.clone(), row);
        }
        let mut ordered: Vec<_> = by_id.into_values().collect();
        ordered.sort_by_key(|r| r.at_us);
        if ordered.windows(2).any(|p| p[0].at_us == p[1].at_us) {
            return Err("same-time observations require a single adjudicated visit".into());
        }
        Ok(ordered)
    }
}

#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum Activity {
    Active,
    Inactive,
    #[default]
    Unknown,
}

#[derive(Clone, Copy, PartialEq, Deserialize, Serialize, Debug)]
#[serde(rename_all = "snake_case")]
pub enum Stop {
    Death,
    Withdrawal,
    LostToFollowUp,
    AdministrativeCutoff,
}

#[derive(Deserialize, Serialize, Debug, Clone, Copy, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Terminal {
    pub at_us: i64,
    pub reason: Stop,
}

#[derive(Debug, Serialize)]
pub struct Interval {
    pub after_us: Option<i64>,
    pub through_us: i64,
}
#[derive(Debug, Serialize)]
pub struct Episode {
    pub first_positive_id: String,
    pub start_interval: Interval,
    pub end_interval: Option<Interval>,
    pub left_censored: bool,
    pub last_positive_us: i64,
    pub evidence_ids: Vec<String>,
    pub unresolved: bool,
    pub stop: Option<Terminal>,
    pub definition_version: String,
    pub confidence: String,
    pub duration_lower_us: i64,
    pub duration_upper_us: Option<i64>,
}
/// Input ordered by occurrence, already restricted to knowledge at the cutoff.
/// Interval bounds describe documented episodes and do not establish uninterrupted disease.
fn episodes<'a>(
    stream: impl Iterator<Item = (i64, &'a str, Activity)>,
    stop: Terminal,
    rule: &str,
) -> Vec<Episode> {
    let mut out = Vec::new();
    let mut open: Option<Episode> = None;
    let mut negative = None;
    for (at, id, state) in stream {
        match state {
            Activity::Unknown => continue,
            Activity::Inactive => {
                if let Some(mut ep) = open.take() {
                    ep.end_interval = Some(Interval {
                        after_us: Some(ep.last_positive_us),
                        through_us: at,
                    });
                    ep.duration_upper_us = ep.start_interval.after_us.map(|t| at - t);
                    ep.evidence_ids.push(id.into());
                    ep.unresolved = false;
                    out.push(ep);
                }
                negative = Some((at, id));
            }
            Activity::Active => {
                let ep = open.get_or_insert_with(|| Episode {
                    first_positive_id: id.into(),
                    start_interval: Interval {
                        after_us: negative.map(|(t, _)| t),
                        through_us: at,
                    },
                    end_interval: None,
                    left_censored: negative.is_none(),
                    last_positive_us: at,
                    evidence_ids: negative
                        .map_or_else(Vec::new, |(_, name): (_, &str)| vec![name.into()]),
                    unresolved: true,
                    stop: None,
                    definition_version: rule.into(),
                    confidence: "adjudicated".into(),
                    duration_lower_us: 0,
                    duration_upper_us: None,
                });
                ep.last_positive_us = at;
                ep.duration_lower_us = at - ep.start_interval.through_us;
                ep.evidence_ids.push(id.into());
            }
        }
    }
    if let Some(mut ep) = open {
        ep.stop = Some(stop);
        out.push(ep)
    }
    out
}

#[derive(Debug, Deserialize, Serialize, PartialEq, Clone, Copy, Default)]
#[serde(rename_all = "snake_case")]
enum Qualifier {
    #[default]
    Exact,
    BelowLloq,
    AboveUloq,
}
#[derive(Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Lab {
    value: f64,
    unit: String,
    method: String,
    #[serde(default)]
    qualifier: Qualifier,
    known_at_us: Option<i64>,
    reference_upper: Option<f64>,
}
impl Lab {
    fn read(&self, fc: bool, at: i64, cut: i64) -> Result<Option<Value>, String> {
        let factor = match (fc, self.unit.as_str()) {
            (true, "µg/g" | "ug/g" | "mg/kg") | (false, "mg/L") => 1.,
            (false, "mg/dL") => 10.,
            _ => return Err("incompatible biomarker unit".into()),
        };
        let reported = self.known_at_us.unwrap_or(at);
        if self.method.trim().is_empty()
            || self.value < 0.
            || !(at..=MAX_LIFESPAN_US).contains(&reported)
            || !(self.value * factor).is_finite()
            || self
                .reference_upper
                .is_some_and(|v| v < 0. || !(v * factor).is_finite())
        {
            return Err("invalid assay value, method, reference or date".into());
        }
        if reported > cut {
            return Ok(None);
        }
        let upper = self.reference_upper.map(|v| v * factor);
        let exact = self.qualifier == Qualifier::Exact;
        let high = self.reference_upper.and_then(|u| match self.qualifier {
            Qualifier::Exact => Some(self.value > u),
            Qualifier::AboveUloq if self.value >= u => Some(true),
            Qualifier::BelowLloq if self.value <= u => Some(false),
            _ => None,
        });
        Ok(Some(
            json!({"source":self,"value":exact.then_some(self.value*factor),
 "limit":(!exact).then_some(self.value*factor),"unit":if fc{"µg/g"}else{"mg/L"},
 "upper":upper,"above_reference":high,"method":self.method,"qualifier":self.qualifier}),
        ))
    }
}

#[derive(Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Symptoms {
    stool_count_24h: Option<u16>,
    usual_count_24h: Option<u16>,
    baseline_ref: Option<String>,
    rectal_bleeding: Option<u8>,
    score_version: Option<String>,
    // Documented prior window, never imputed from the current visit.
    blood_free_at_least_three_months: Option<bool>,
}

/// Anatomical vocabulary for uc_course_v1. Normalize only unambiguous
/// aliases, before checking for duplicate or overlapping coverage.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
enum ColorectalSegmentV1 {
    Rectum,
    #[serde(alias = "sigmoid_colon")]
    Sigmoid,
    Rectosigmoid,
    #[serde(alias = "descending_colon")]
    Descending,
    SplenicFlexure,
    #[serde(alias = "transverse_colon")]
    Transverse,
    HepaticFlexure,
    #[serde(alias = "ascending_colon")]
    Ascending,
    #[serde(alias = "cecum")]
    Caecum,
}

#[derive(Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Endoscopy {
    exam_id: String,
    score_version: String,
    examined_segments: Vec<ColorectalSegmentV1>,
    score: u16,
    histology_confirmed: Option<bool>,
    histology_known_at_us: Option<i64>,
}
#[derive(Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct UcVisit {
    #[serde(default)]
    activity: Activity,
    symptoms: Option<Symptoms>,
    calprotectin: Option<Lab>,
    crp: Option<Lab>,
    endoscopy: Option<Endoscopy>,
}
#[derive(Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Barrier {
    integrity: f64,
    solver_hash: String,
    independent_input: bool,
}
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Forecast {
    model_id: String,
    horizon_days: f64,
    relapse_rate_day: f64,
    remission_rate_day: f64,
    death_rate_day: f64,
    log_time_coef: f64,
    prior_episode_coef: f64,
    barrier_coef: Option<f64>,
    stool_delta_coef: Option<f64>,
    log_calprotectin_coef: Option<f64>,
    calprotectin_method: Option<String>,
}

#[derive(Deserialize, PartialEq, Debug, Clone, Copy, Serialize)]
#[serde(rename_all = "snake_case")]
enum Diagnosis {
    Documented,
    Synthetic,
    Suspected,
    Unknown,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    subject: String,
    person_id: String,
    as_of_us: i64,
    course_id: String,
    diagnosis: Diagnosis,
    visits: Vec<Record<UcVisit>>,
    terminal: Option<Terminal>,
    forecast: Option<Forecast>,
    #[serde(default)]
    barrier_history: Vec<Record<Barrier>>,
    thiopurine: Option<Record<Thiopurine>>,
}

// Pass through a single versioned joint PGx owner. Never recalculate a dose,
// toxicity probability, or UC benefit from TPMT and NUDT15 here.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Thiopurine {
    drug: String,
    exposed: bool,
    tpmt: Option<String>,
    nudt15: Option<String>,
    rule_version: Option<String>,
    effect_id: Option<String>,
}
fn safety(input: Option<&Record<Thiopurine>>, cut: i64) -> Result<Value, String> {
    let Some(r) = input else {
        return Ok(Value::Null);
    };
    let x = &r.data;
    if !matches!(
        x.drug.as_str(),
        "mercaptopurine" | "azathioprine" | "thioguanine"
    ) {
        return Err("not a thiopurine".into());
    }
    if !r.available(cut) {
        return Ok(Value::Null);
    }
    let resolved = [&x.tpmt, &x.nudt15, &x.rule_version, &x.effect_id]
        .iter()
        .all(|v| {
            v.as_deref()
                .is_some_and(|s| !s.trim().is_empty() && !s.trim().eq_ignore_ascii_case("unknown"))
        });
    Ok(
        json!({"status":if !x.exposed{"no_exposure"}else if resolved{"external_owner_only"}else{"unavailable"},
 "effect_id":(x.exposed && resolved).then_some(&x.effect_id),"drug":x.drug,
 "rule_version":x.rule_version,"incremental_effect":0}),
    )
}

// Cohort-specific rule from Jauregui-Amezaga 2014 (PMID 24874457).
// Track eligibility, pending results and confirmation separately from general flares.
fn read_visit(r: &Record<UcVisit>, cut: i64, allowed: bool) -> Result<Value, String> {
    let v = &r.data;
    let at = r.at_us;
    let mut blood = None;
    let mut delta = None;
    let mut eligible_history = None;
    if let Some(s) = &v.symptoms {
        if s.usual_count_24h.is_some() && s.baseline_ref.as_deref().unwrap_or("").trim().is_empty()
        {
            return Err("usual stool count needs a baseline reference".into());
        }
        delta = s
            .stool_count_24h
            .zip(s.usual_count_24h)
            .map(|(x, y)| i32::from(x) - i32::from(y));
        if let Some(value) = s.rectal_bleeding {
            if s.score_version.as_deref() != Some("mayo_rectal_bleeding_original_v1") || value > 3 {
                return Err("unsupported rectal bleeding scale".into());
            }
            blood = Some(value != 0);
        }
        eligible_history = s
            .blood_free_at_least_three_months
            .map(|h| h && blood != Some(true));
    }
    let mut mes = None;
    let mut rectosigmoid_exam = false;
    let mut histology = None;
    let mut confirmed_at = r.known_at_us.unwrap_or(at);
    let mut exam = Value::Null;
    if let Some(e) = &v.endoscopy {
        use ColorectalSegmentV1::{Rectosigmoid, Rectum, Sigmoid};
        let segments: BTreeSet<_> = e.examined_segments.iter().copied().collect();
        let distal = segments.contains(&Rectum) || segments.contains(&Sigmoid);
        if e.exam_id.trim().is_empty()
            || e.score_version.trim().is_empty()
            || segments.is_empty()
            || segments.len() != e.examined_segments.len()
            || (distal && segments.contains(&Rectosigmoid))
        {
            return Err("missing or ambiguous exam metadata".into());
        }
        // A valid proximal examination can report MES. A single score over
        // mixed regions cannot establish which region supplied that score.
        rectosigmoid_exam = segments
            .iter()
            .all(|s| matches!(s, Rectum | Sigmoid | Rectosigmoid));
        if e.score_version == "mayo_endoscopic_subscore_original_v1" {
            if e.score > 3 {
                return Err("MES must be 0..3".into());
            }
            mes = Some(e.score);
        }
        // No result and no date denotes missing/pending evidence. A recorded
        // result, even if delayed, must have a valid availability timestamp.
        match (e.histology_confirmed, e.histology_known_at_us) {
            (None, None) => {}
            (Some(h), Some(known)) if (at..=MAX_LIFESPAN_US).contains(&known) => {
                if known <= cut {
                    histology = Some(h);
                    confirmed_at = confirmed_at.max(known);
                }
            }
            _ => return Err("histology result and valid availability date must be paired".into()),
        }
        exam = json!({"exam_id":e.exam_id,"score_version":e.score_version,"examined_segments":e.examined_segments,
 "source_score":e.score,"mes":mes,"histology_confirmed":histology,
 "histology_known_at_us":histology.and(e.histology_known_at_us)});
    }
    let lab = |x: &Option<Lab>, fc| -> Result<Value, String> {
        Ok(if let Some(a) = x {
            a.read(fc, at, cut)?.unwrap_or(Value::Null)
        } else {
            Value::Null
        })
    };
    let eligible = eligible_history
        .zip(mes)
        .filter(|_| allowed && rectosigmoid_exam)
        .map(|(history, score)| history && score == 0);
    let confirmed = blood
        .filter(|_| allowed && rectosigmoid_exam)
        .zip(mes)
        .zip(histology)
        .map(|((b, score), h)| b && score >= 1 && h);
    Ok(
        json!({"id":r.id,"at_us":at,"known_at_us":r.known_at_us.unwrap_or(at),"source":r.source,
 "adjudicated_activity":v.activity,"symptoms":v.symptoms,"stool_delta_24h":delta,
 "biomarkers":{"calprotectin":lab(&v.calprotectin,true)?,"crp":lab(&v.crp,false)?},
 "endoscopy":exam,"study_entry_criteria":eligible,
 "study_relapse_criteria":confirmed,"confirmed_at_us":(confirmed==Some(true)).then_some(confirmed_at)}),
    )
}

// Constant hazards over a declared landmark window, in reciprocal days.
// Stable at zero. The conditional event is relapse from remission or
// remission from an active episode; it competes with death in either case.
fn competing(event: f64, death: f64, days: f64) -> Result<Value, String> {
    let hazard = event + death;
    if !hazard.is_finite() || event < 0. || death < 0. || days <= 0. {
        return Err("invalid competing rates or window".into());
    }
    let p = -(-hazard * days).exp_m1();
    let incidence = |rate: f64| {
        if hazard == 0. {
            0.
        } else {
            p * (rate / hazard)
        }
    };
    let restricted_days = if hazard == 0. { days } else { p / hazard };
    Ok(
        json!({"event_rate_day":event,"incidence":incidence(event),"competing_death":incidence(death),
 "event_free":(-hazard*days).exp(),"restricted_event_free_days":restricted_days}),
    )
}

fn predict(
    model: Option<&Forecast>,
    visits: &[Record<UcVisit>],
    episodes: &[Episode],
    barriers: &[Record<Barrier>],
    stop: Terminal,
    ended: bool,
) -> Result<Value, String> {
    let unavailable = |why: &str| json!({"available":false,"reason":why});
    if ended {
        return Ok(unavailable("follow_up_ended"));
    }
    let Some(m) = model else {
        return Ok(unavailable("no_versioned_model"));
    };
    if m.model_id.trim().is_empty()
        || m.horizon_days <= 0.
        || m.horizon_days > MAX_LIFESPAN_US as f64 / US_PER_DAY as f64
        || m.relapse_rate_day < 0.
        || m.remission_rate_day < 0.
        || m.death_rate_day < 0.
    {
        return Err("invalid model or rates".into());
    }
    let Some(last) = visits.last() else {
        return Ok(unavailable("no_assessment"));
    };
    let (endpoint, origin, rate) = match last.data.activity {
        Activity::Unknown => return Ok(unavailable("activity_unresolved")),
        Activity::Active => (
            "time_to_documented_remission",
            episodes.last().unwrap().start_interval.through_us,
            m.remission_rate_day,
        ),
        Activity::Inactive => {
            // Repeated negative visits do not reset time since remission.
            let start = visits
                .iter()
                .rev()
                .take_while(|r| r.data.activity != Activity::Active)
                .filter(|r| r.data.activity == Activity::Inactive)
                .last()
                .unwrap()
                .at_us;
            (
                "first_documented_relapse_after_remission",
                start,
                m.relapse_rate_day,
            )
        }
    };
    let since = (stop.at_us - origin) as f64 / US_PER_DAY as f64;
    let prior = episodes.iter().filter(|e| !e.unresolved).count();
    let eta = m.log_time_coef * since.ln_1p();
    let risk = |log_mult: f64| competing(rate * log_mult.exp(), m.death_rate_day, m.horizon_days);
    let m0 = risk(eta)?;
    let mut clinical = eta + m.prior_episode_coef * prior as f64;
    // Require an observed baseline for each selected covariate. Do not substitute
    // a zero when a report is pending, censored or measured by a different assay.
    if let Some(beta) = m.stool_delta_coef.filter(|b| *b != 0.) {
        let Some((x, usual)) = visits.iter().rev().find_map(|r| {
            let sym = r.data.symptoms.as_ref()?;
            sym.stool_count_24h.zip(sym.usual_count_24h)
        }) else {
            return Ok(unavailable("missing_personal_stool_baseline"));
        };
        clinical += beta * (f64::from(x) - f64::from(usual));
    }
    if let Some(beta) = m.log_calprotectin_coef.filter(|b| *b != 0.) {
        let sample = visits
            .iter()
            .rev()
            .filter_map(|r| r.data.calprotectin.as_ref())
            .find(|lab| lab.known_at_us.is_none_or(|t| t <= stop.at_us));
        let Some(lab) = sample.filter(|lab| {
            lab.qualifier == Qualifier::Exact && Some(&lab.method) == m.calprotectin_method.as_ref()
        }) else {
            return Ok(unavailable("missing_compatible_calprotectin"));
        };
        clinical += beta * lab.value.ln_1p();
    }
    let m1 = risk(clinical)?;
    // M2 is an explicit sensitivity experiment, never a replacement for M1.
    let mut candidate = None;
    let mut delta = None;
    let m2 = match m.barrier_coef {
        None | Some(0.) => m1.clone(),
        Some(_) if last.data.activity != Activity::Inactive => unavailable("relapse_ablation_only"),
        Some(beta) => {
            let pre = barriers
                .iter()
                .rev()
                .find(|r| r.at_us < stop.at_us && r.known_at_us.unwrap_or(r.at_us) < stop.at_us);
            if let Some(r) =
                pre.filter(|r| r.data.independent_input && !r.data.solver_hash.trim().is_empty())
            {
                candidate = Some(r);
                delta = Some(beta * (1. - r.data.integrity));
                risk(clinical + delta.unwrap())?
            } else {
                unavailable("no_independent_pre_index_barrier")
            }
        }
    };
    Ok(
        json!({"available":true,"evidence":"illustrative_external_coefficients","model_id":m.model_id,
 "endpoint":endpoint,"at_us":stop.at_us,"since_documented_state_days":since,
 "completed_episodes":prior,"horizon_days":m.horizon_days,
 "m0_time":m0,"m1_history":m1,"m2_barrier":m2,"barrier_record":candidate.map(|r| &r.id),
 "barrier_provenance":candidate,"barrier_log_increment":delta}),
    )
}

fn comparator(rows: &[Value], documented: bool) -> Value {
    // Wilson 95% interval for the crude published fraction. Never a model parameter.
    let (n, p, z) = (64., 17. / 64., 1.959963984540054_f64);
    let a = z * z / n;
    let mid = (p + a / 2.) / (1. + a);
    let half = z * (p * (1. - p) / n + a / (4. * n)).sqrt() / (1. + a);
    let entry = rows.first().filter(|r| r["study_entry_criteria"] == true);
    let relapse = entry.and_then(|e| {
        let index = e["at_us"].as_i64()?;
        rows.iter()
            .skip(1)
            .filter_map(|r| r["confirmed_at_us"].as_i64())
            .filter(|t| *t <= index + 52 * 7 * US_PER_DAY)
            .min()
    });
    json!({"rule_id":"uc_jauregui_2014_52w_v1","pmid":"24874457","role":"development_reference_only",
 "published":{"relapses":17,"enrolled":64,"fraction":p,"wilson95":[mid-half,mid+half]},
 "entry_documented":entry.is_some(),"confirmed_relapse_us":relapse,"documented_uc":documented,
 "scope":"Distal colorectal MES only. Three months blood-free plus MES 0 at entry. Blood, MES >=1 and histology at relapse. No trial score or imputed non-relapse."})
}

// Synthetic patient-level illness course. The count is a dimensionless
// burden mapped to an arbitrary CFU/mL display scale. No organism-specific
// kinetics, dose calculation or patient-level dosing interpretation.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SepsisCourse {
    subject: String,
    course_id: String,
    #[serde(default, alias = "bacterial_sepsis_inoculum")]
    inoculum: f64,
    #[serde(default)]
    endotoxin: f64,
    elapsed_hours: f64,
    antibiotic_delay_hours: Option<f64>,
    #[serde(default)]
    c_over_mic: f64,
    #[serde(default = "default_one_f64")]
    neutrophil_reserve: f64,
    #[serde(default = "default_one_f64")]
    macrophage_reserve: f64,
    #[serde(default = "default_one_f64")]
    il10_feedback: f64,
    #[serde(default = "default_course_dt")]
    max_step_hours: f64,
}
fn default_course_dt() -> f64 {
    0.5
}

#[derive(Clone, Copy, Default, Debug, Serialize)]
struct InfectionState {
    burden: f64,
    endotoxin: f64,
    tlr4: f64,
    tnf_alpha: f64,
    il6: f64,
    il10: f64,
    no_vasoplegia: f64,
    capillary_leak: f64,
    injury_integral_h: f64,
    effect_site_c_over_mic: f64,
}
#[derive(Clone, Copy, Default, Debug, Serialize)]
struct Maximum {
    value: f64,
    at_hours: f64,
}
impl Maximum {
    fn record(&mut self, x: f64, h: f64) {
        if x > self.value {
            *self = Self {
                value: x,
                at_hours: h,
            };
        }
    }
}
#[derive(Default, Debug, Serialize)]
struct Peaks {
    tnf_alpha: Maximum,
    il6: Maximum,
    il10: Maximum,
    no_vasoplegia: Maximum,
    capillary_leak: Maximum,
}
// Coefficients of the positive integrating factors for a fixed time
// interval. Reuse across equal steps only, never across patient states.
#[derive(Clone, Copy)]
struct Gains {
    dt: f64,
    effect: f64,
    fast: f64,
    receptor: f64,
    il6: f64,
    il10: f64,
    no: f64,
    leak: f64,
}
impl Gains {
    fn new(dt: f64) -> Self {
        let g = |tau: f64| -(-dt / tau).exp_m1();
        Self {
            dt,
            effect: g(0.5),
            fast: g(1.),
            receptor: g(0.65),
            il6: g(2.),
            il10: g(3.5),
            no: g(4.),
            leak: g(6.),
        }
    }
}
impl InfectionState {
    // Maintained normalized exposure with a finite effect-site lag.
    // Dimensionless Hill response (n=2), illustrative 2/h Emax.
    fn kill_rate(self) -> f64 {
        let c2 = self.effect_site_c_over_mic.powi(2);
        2. * c2 / (1. + c2)
    }
    fn sample(self, h: f64) -> Value {
        json!({"elapsed_hours":h,"pathogen_cfu_ml_proxy":1000.*self.burden,
               "antibiotic_kill_per_h":self.kill_rate(),"state":self})
    }
    // Modified midpoint: freeze rates at a provisional half-step.
    // Exact first-order relaxation keeps every signal nonnegative
    // under frozen input. The burden equation uses an integrating factor
    // for growth minus saturable host clearance and drug-mediated loss.
    #[inline]
    fn advance(self, m: Self, q: &SepsisCourse, concentration: f64, g: Gains) -> Self {
        let relax = |x: f64, to: f64, gain: f64| x + gain * (to - x);
        let dt = g.dt;
        let innate =
            (0.10 * q.macrophage_reserve + 0.075 * q.neutrophil_reserve) / (0.2 + m.burden);
        let net = 0.5 * (1. - m.burden) - innate - m.kill_rate();
        let brake = 1. / (1. + q.il10_feedback * m.il10 * 4.);
        let drive = m.endotoxin / (0.25 + m.endotoxin);
        let stress = (m.tnf_alpha + m.il6) * 0.5;
        Self {
            burden: self.burden * (net * dt).exp(),
            effect_site_c_over_mic: relax(self.effect_site_c_over_mic, concentration, g.effect),
            endotoxin: relax(self.endotoxin, 0.7 * m.burden, g.fast),
            tlr4: relax(self.tlr4, drive, g.receptor),
            tnf_alpha: relax(self.tnf_alpha, m.tlr4 * brake, g.fast),
            il6: relax(
                self.il6,
                (0.8 * m.tnf_alpha + 0.2 * m.tlr4) * brake.sqrt(),
                g.il6,
            ),
            il10: relax(self.il10, stress, g.il10),
            no_vasoplegia: relax(self.no_vasoplegia, stress / (0.35 + stress), g.no),
            capillary_leak: relax(self.capillary_leak, m.il6 / (0.30 + m.il6), g.leak),
            injury_integral_h: self.injury_integral_h + dt * m.no_vasoplegia * m.capillary_leak,
        }
    }
}
impl SepsisCourse {
    fn validate(&self) -> Result<(), String> {
        validate_subject(&self.subject)?;
        if self.course_id != "sepsis_course_v1"
            || [
                self.inoculum,
                self.endotoxin,
                self.neutrophil_reserve,
                self.macrophage_reserve,
                self.il10_feedback,
            ]
            .iter()
            .any(|v| !(0.0..=1.).contains(v))
            || !(0.0..=168.).contains(&self.elapsed_hours)
            || !(0.0..=100.).contains(&self.c_over_mic)
            || !(0.015625..=0.5).contains(&self.max_step_hours)
            || self
                .antibiotic_delay_hours
                .is_some_and(|d| !(0.0..=168.).contains(&d))
            || self.c_over_mic > 0. && self.antibiotic_delay_hours.is_none()
        {
            return Err("invalid sepsis course: normalized drives in [0,1], clock and delay in [0,168] h, step in [1/64,1/2] h, C/MIC in [0,100] requires a start time".into());
        }
        Ok(())
    }
    fn simulate(
        &self,
        mut sample: impl FnMut(f64, InfectionState),
    ) -> (InfectionState, Peaks, usize) {
        let mut s = InfectionState {
            burden: self.inoculum,
            endotoxin: self.inoculum + self.endotoxin,
            ..Default::default()
        };
        let mut peaks = Peaks::default();
        let mut t = 0.;
        let mut steps = 0;
        let start = self
            .antibiotic_delay_hours
            .filter(|_| self.c_over_mic > 0.)
            .unwrap_or(f64::INFINITY);
        // Resolve the cytokine rise and subsequent endothelial transient
        // across two leak time constants after a change in drive. A quarter
        // hour resolves the shortest (effect-site) time constant twice.
        // The caller's step remains an upper bound at fractional onset.
        let coefficients = |h: f64| (Gains::new(h * 0.5), Gains::new(h));
        let common = coefficients(self.max_step_hours);
        let rapid = coefficients(self.max_step_hours.min(0.25));
        for stop in [1., 3., 6., 12., 24., 48., 72., self.elapsed_hours] {
            if stop > self.elapsed_hours || stop < t {
                continue;
            }
            if stop == t && t > 0. {
                continue;
            }
            while t < stop {
                let transient_end = if t >= start { start + 12. } else { 12. };
                let (g, limit) = if t < transient_end {
                    (rapid, stop.min(transient_end))
                } else {
                    (common, stop)
                };
                let mut next = (t + g.1.dt).min(limit);
                if t < start {
                    next = next.min(start);
                }
                let c = if t >= start { self.c_over_mic } else { 0. };
                let dt = next - t;
                let (half, full) = if dt == g.1.dt { g } else { coefficients(dt) };
                let mid = s.advance(s, self, c, half);
                s = s.advance(mid, self, c, full);
                t = next;
                steps += 1;
                peaks.tnf_alpha.record(s.tnf_alpha, t);
                peaks.il6.record(s.il6, t);
                peaks.il10.record(s.il10, t);
                peaks.no_vasoplegia.record(s.no_vasoplegia, t);
                peaks.capillary_leak.record(s.capillary_leak, t);
            }
            sample(t, s);
        }
        (s, peaks, steps)
    }
}
fn sepsis_json(raw: &str) -> Result<Value, String> {
    let q: SepsisCourse = serde_json::from_str(raw).map_err(|e| e.to_string())?;
    q.validate()?;
    let mut samples = Vec::with_capacity(8);
    let (s, peaks, steps) = q.simulate(|h, row| samples.push(row.sample(h)));
    Ok(json!({"course_id":q.course_id,"subject":q.subject,
        "evidence_status":"illustrative","scope":"Synthetic within-host course. Normalized cytokine and endothelial drives. No patient dosing prediction.",
        "inputs":{"inoculum":q.inoculum,"endotoxin":q.endotoxin,"antibiotic_delay_hours":q.antibiotic_delay_hours,
        "c_over_mic":q.c_over_mic,"neutrophil_reserve":q.neutrophil_reserve,"macrophage_reserve":q.macrophage_reserve,"il10_feedback":q.il10_feedback},
        "endpoint":s.sample(q.elapsed_hours),"peaks":peaks,"series":samples,"steps":steps,
        "max_step_hours":q.max_step_hours,"evidence_pmids":["10745152","2124934","41217902"]}))
}

pub fn evaluate_json(raw: &str) -> Result<Value, String> {
    if let Ok(peek) = serde_json::from_str::<Value>(raw) {
        if let Some(cid) = peek.get("course_id").and_then(|v| v.as_str()) {
            match cid {
                "hashimoto_course_v1" => return evaluate_hashimoto_json(raw),
                "ms_course_v1" => return evaluate_ms_json(raw),
                "sepsis_course_v1" => return sepsis_json(raw),
                _ => {}
            }
        }
    }
    let q: Request = serde_json::from_str(raw).map_err(|e| e.to_string())?;
    validate_subject(&q.subject)?;
    if q.course_id != "uc_course_v1" {
        return Err("expected opt-in uc_course_v1".into());
    }
    if q.terminal
        .is_some_and(|s| !(0..=MAX_LIFESPAN_US).contains(&s.at_us))
    {
        return Err("invalid terminal time".into());
    }
    let terminal = q.terminal.filter(|s| s.at_us <= q.as_of_us);
    let stop = terminal.unwrap_or(Terminal {
        at_us: q.as_of_us,
        reason: Stop::AdministrativeCutoff,
    });
    let mut ids = RecordIds::new(&q.person_id, q.as_of_us)?;
    let mut visits = ids.stream(q.visits)?;
    let mut barriers = ids.stream(q.barrier_history)?;
    if let Some(drug) = &q.thiopurine {
        ids.claim(drug)?;
    }
    if barriers
        .iter()
        .any(|r| !(0.0..=1.).contains(&r.data.integrity))
    {
        return Err("invalid barrier index".into());
    }
    let allowed = matches!(q.diagnosis, Diagnosis::Documented | Diagnosis::Synthetic);
    let rule = "uc_adjudicated_activity_v1";
    let cut = stop.at_us - i64::from(stop.reason == Stop::Death);
    let pgx = safety(q.thiopurine.as_ref(), cut)?;
    // Validate nested measurements even on deferred or post-terminal
    // records. Only observations known by the cutoff enter any output.
    let mut rows = Vec::new();
    for v in &visits {
        let row = read_visit(v, cut, allowed)?;
        if v.available(cut) {
            rows.push(row);
        }
    }
    visits.retain(|v| v.available(cut));
    barriers.retain(|b| b.available(cut));
    let events = if allowed {
        episodes(
            visits
                .iter()
                .map(|r| (r.at_us, r.id.as_str(), r.data.activity)),
            stop,
            rule,
        )
    } else {
        vec![]
    };
    let n = events.iter().filter(|e| !e.left_censored).count();
    let first = events
        .iter()
        .find(|e| !e.left_censored)
        .map(|e| &e.start_interval);
    let risk = if allowed {
        predict(
            q.forecast.as_ref(),
            &visits,
            &events,
            &barriers,
            stop,
            terminal.is_some(),
        )?
    } else {
        json!({"available":false,"reason":"no_documented_uc_or_synthetic_fixture"})
    };
    Ok(
        json!({"course_id":"uc_course_v1","subject":q.subject,"person_id":q.person_id,"as_of_us":stop.at_us,
 "diagnosis":q.diagnosis,"active":allowed,"evidence":"replay_of_supplied_observations","definition_version":rule,
 "visits":rows,"episodes":events,"stop":stop,"first_relapse_interval":first,
 "documented_recurrences":(allowed&&visits.iter().any(|r|r.data.activity==Activity::Inactive)).then_some(n),
 "forecast":risk,"study":allowed.then(||comparator(&rows,q.diagnosis==Diagnosis::Documented)),
 "pmids":["36822736","24874457"],"thiopurine_pgx":pgx}),
    )
}

#[derive(Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct HashimotoVisit {
    tsh_miu_l: f64,
    free_t4_pmol_l: f64,
    #[serde(default)]
    anti_tpo_iu_ml: Option<f64>,
    #[serde(default)]
    anti_tg_iu_ml: Option<f64>,
    #[serde(default)]
    levothyroxine_mcg_day: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct HashimotoForecastParams {
    #[serde(default = "default_hashi_years")]
    forecast_years: f64,
    #[serde(default = "default_body_weight_kg")]
    body_weight_kg: f64,
    #[serde(default)]
    levothyroxine_mcg_day: f64,
    #[serde(default = "default_one_f64")]
    adherence_01: f64,
}

fn default_hashi_years() -> f64 {
    5.0
}
fn default_body_weight_kg() -> f64 {
    70.0
}
fn default_one_f64() -> f64 {
    1.0
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct HashimotoRequest {
    /// Optional local assay reference interval. Defaults are simulation assumptions.
    #[serde(default)]
    ft4_reference_pmol_l: Option<[f64; 2]>,
    subject: String,
    person_id: String,
    as_of_us: i64,
    course_id: String,
    visits: Vec<Record<HashimotoVisit>>,
    #[serde(default)]
    forecast: Option<HashimotoForecastParams>,
}

fn classify_thyroid_state(tsh: f64, ft4: f64, lt4: f64, [low, high]: [f64; 2]) -> &'static str {
    if (ft4 > high && tsh >= 0.4) || (ft4 < low && tsh <= 4.5) {
        "indeterminate_discordant_results"
    } else if tsh < 0.4 {
        if lt4 > 0.0 {
            "over_replaced_iatrogenic_hyperthyroid"
        } else {
            "hyperthyroid_or_hashitoxicosis"
        }
    } else if tsh <= 4.5 && ft4 >= low {
        if lt4 > 0.0 {
            "euthyroid_on_levothyroxine"
        } else {
            "euthyroid"
        }
    } else if tsh > 4.5 && ft4 >= low {
        "subclinical_hypothyroidism"
    } else {
        "overt_hypothyroidism"
    }
}

fn evaluate_hashimoto_json(raw: &str) -> Result<Value, String> {
    let q: HashimotoRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid hashimoto JSON: {e}"))?;
    validate_subject(&q.subject)?;
    if q.course_id != "hashimoto_course_v1" {
        return Err("expected course_id == 'hashimoto_course_v1'".into());
    }
    let mut ids = RecordIds::new(&q.person_id, q.as_of_us)?;
    let mut visits = ids.stream(q.visits)?;
    for r in &visits {
        let v = &r.data;
        if !v.tsh_miu_l.is_finite()
            || !(0.005..=250.0).contains(&v.tsh_miu_l)
            || !v.free_t4_pmol_l.is_finite()
            || !(1.0..=80.0).contains(&v.free_t4_pmol_l)
            || !v.levothyroxine_mcg_day.is_finite()
            || !(0.0..=400.0).contains(&v.levothyroxine_mcg_day)
            || v.anti_tpo_iu_ml.is_some_and(|x| !x.is_finite() || x < 0.0)
            || v.anti_tg_iu_ml.is_some_and(|x| !x.is_finite() || x < 0.0)
        {
            return Err("invalid Hashimoto thyroid lab or levothyroxine dose".into());
        }
    }
    visits.retain(|r| r.available(q.as_of_us));

    let limits = q.ft4_reference_pmol_l.unwrap_or([12.0, 22.0]);
    if !(1.0..=80.0).contains(&limits[0]) || limits[0] >= limits[1] || limits[1] > 80.0 {
        return Err("invalid free T4 reference interval".into());
    }
    let Some(last) = visits.last().map(|row| &row.data) else {
        return Ok(json!({"course_id":q.course_id,"subject":q.subject,"person_id":q.person_id,
            "as_of_us":q.as_of_us,"available":false,"reason":"no_observable_visits",
            "visits":[],"latest":null,"progression_forecast":null}));
    };
    let mut rows = Vec::new();
    let latest_tsh = last.tsh_miu_l;
    let latest_ft4 = last.free_t4_pmol_l;
    let latest_lt4 = last.levothyroxine_mcg_day;
    let (mut latest_tpo, mut latest_tg) = (None, None);
    let antibodies = |tpo: Option<f64>, tg: Option<f64>| {
        if tpo.is_some_and(|x| x > 35.0) || tg.is_some_and(|x| x > 40.0) {
            Some(true)
        } else if tpo.is_some() && tg.is_some() {
            Some(false)
        } else {
            None
        }
    };
    for r in &visits {
        let v = &r.data;
        latest_tpo = v.anti_tpo_iu_ml.or(latest_tpo);
        latest_tg = v.anti_tg_iu_ml.or(latest_tg);
        let seropos = antibodies(latest_tpo, latest_tg);
        let state = classify_thyroid_state(v.tsh_miu_l, v.free_t4_pmol_l, v.levothyroxine_mcg_day, limits);
        rows.push(json!({
            "id": r.id,
            "at_us": r.at_us,
            "tsh_miu_l": v.tsh_miu_l,
            "free_t4_pmol_l": v.free_t4_pmol_l,
            "anti_tpo_iu_ml": v.anti_tpo_iu_ml,
            "anti_tg_iu_ml": v.anti_tg_iu_ml,
            "levothyroxine_mcg_day": v.levothyroxine_mcg_day,
            "autoantibody_positive": seropos,
            "thyroid_state": state,
        }));
    }

    let forecast_val = if let Some(fp) = q.forecast {
        if !fp.forecast_years.is_finite()
            || !(0.25..=30.0).contains(&fp.forecast_years)
            || !fp.body_weight_kg.is_finite()
            || !(35.0..=200.0).contains(&fp.body_weight_kg)
            || !fp.levothyroxine_mcg_day.is_finite()
            || !(0.0..=400.0).contains(&fp.levothyroxine_mcg_day)
            || !fp.adherence_01.is_finite()
            || !(0.0..=1.0).contains(&fp.adherence_01)
        {
            return Err("invalid Hashimoto forecast parameters".into());
        }
        // Infer current endogenous follicular reserve from observed FT4 minus prior LT4 supply
        if classify_thyroid_state(latest_tsh, latest_ft4, latest_lt4, limits) == "indeterminate_discordant_results" {
            json!({"available":false,"reason":"discordant_baseline"})
        } else {
            let full_repl_mcg = 1.6 * fp.body_weight_kg; // Jonklaas 2014 ATA PMID 25266247
            let prior_exo_ft4 = 16.0 * (latest_lt4 / full_repl_mcg).clamp(0.0, 1.5);
            let init_reserve = ((latest_ft4 - prior_exo_ft4) / 16.5).clamp(0.05, 1.0);
            // Autoantibody-driven progressive follicular destruction (Vanderpump 1995 Whickham PMID 7641412)
            let tpo_drive = latest_tpo.map_or(0.0, |x| x / (x + 150.0));
            let tg_drive = latest_tg.map_or(0.0, |x| x / (x + 200.0));
            let k_destr_yr = 0.008 + 0.14 * tpo_drive + 0.05 * tg_drive;
            let end_reserve = (init_reserve * (-k_destr_yr * fp.forecast_years).exp()).clamp(0.04, 1.0);
            let endog_ft4 = 16.5 * end_reserve;
            let exo_ft4 = 16.0 * (fp.levothyroxine_mcg_day * fp.adherence_01 / full_repl_mcg).clamp(0.0, 1.6);
            let proj_ft4 = (endog_ft4 + exo_ft4).clamp(2.5, 45.0);
            // Pituitary log-linear TSH response to serum free T4 (euthyroid ~16.5 pmol/L -> TSH ~1.6 mIU/L)
            let proj_tsh = (1.6 * ((16.5 - proj_ft4) * 0.34).exp()).clamp(0.02, 140.0);
            let proj_state = classify_thyroid_state(proj_tsh, proj_ft4, fp.levothyroxine_mcg_day, limits);
            json!({
                "evidence_tier": "illustrative_mechanistic_forecast",
                "forecast_years": fp.forecast_years,
                "initial_follicular_reserve_01": (init_reserve * 1000.0).round() / 1000.0,
                "projected_follicular_reserve_01": (end_reserve * 1000.0).round() / 1000.0,
                "projected_endogenous_free_t4_pmol_l": (endog_ft4 * 100.0).round() / 100.0,
                "projected_total_free_t4_pmol_l": (proj_ft4 * 100.0).round() / 100.0,
                "projected_tsh_miu_l": (proj_tsh * 100.0).round() / 100.0,
                "projected_thyroid_state": proj_state,
                "euthyroid_stabilized": proj_state.starts_with("euthyroid"),
                "note": "Illustrative simulation only. Missing antibody assays contribute no additional drive."
            })
        }
    } else {
        json!({ "available": false, "reason": "no_forecast_params_supplied" })
    };

    Ok(json!({
        "course_id": "hashimoto_course_v1",
        "disease": "hashimoto_thyroiditis",
        "subject": q.subject,
        "person_id": q.person_id,
        "as_of_us": q.as_of_us,
        "evidence_tier": "published_clinical_scoring_criteria",
        "visits": rows,
        "latest": {
            "tsh_miu_l": latest_tsh,
            "free_t4_pmol_l": latest_ft4,
            "anti_tpo_iu_ml": latest_tpo,
            "anti_tg_iu_ml": latest_tg,
            "levothyroxine_mcg_day": latest_lt4,
            "autoantibody_positive": antibodies(latest_tpo, latest_tg),
            "ft4_reference_pmol_l": limits,
            "reference_source": if q.ft4_reference_pmol_l.is_some() {"supplied"} else {"illustrative"},
            "thyroid_state": classify_thyroid_state(latest_tsh, latest_ft4, latest_lt4, limits),
        },
        "progression_forecast": forecast_val,
        "pmids": ["7641412", "25266247", "24434360"],
    }))
}

#[derive(Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct MsVisit {
    /// Kurtzke EDSS (0.0..=10.0 in 0.5-point steps; Kurtzke 1983 PMID 6685237).
    edss: f64,
    #[serde(default)]
    relapses_since_last_visit: u16,
    #[serde(default)]
    gd_enhancing_lesions: u16,
    #[serde(default)]
    new_t2_lesions: u16,
    /// `"rrms"` | `"spms"` | `"ppms"` (Lublin 2014 PMID 24871874)
    #[serde(default = "default_rrms")]
    phenotype: String,
    #[serde(default = "default_none_dmt")]
    dmt_tier: String,
}

fn default_rrms() -> String {
    "rrms".into()
}
fn default_none_dmt() -> String {
    "none".into()
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct MsForecastParams {
    #[serde(default = "default_hashi_years")]
    forecast_years: f64,
    /// `"none"` | `"platform_low_efficacy"` | `"moderate_efficacy"` | `"high_efficacy_anti_cd20"`
    #[serde(default = "default_none_dmt")]
    dmt_tier: String,
    #[serde(default = "default_one_f64")]
    adherence_01: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct MsRequest {
    subject: String,
    person_id: String,
    as_of_us: i64,
    course_id: String,
    visits: Vec<Record<MsVisit>>,
    #[serde(default)]
    forecast: Option<MsForecastParams>,
}

fn edss_milestone(edss: f64) -> &'static str {
    if edss < 1.0 {
        "normal_neurologic_exam"
    } else if edss < 4.0 {
        "fully_ambulatory_mild_to_moderate_fs"
    } else if edss < 6.0 {
        "limited_walking_without_aid"
    } else if edss < 6.5 {
        "unilateral_assistance_required"
    } else if edss < 7.0 {
        "bilateral_assistance_required"
    } else if edss < 8.0 {
        "wheelchair_restricted"
    } else if edss < 10.0 {
        "bed_or_chair_restricted"
    } else {
        "death_due_to_ms"
    }
}

fn evaluate_ms_json(raw: &str) -> Result<Value, String> {
    let q: MsRequest = serde_json::from_str(raw).map_err(|e| format!("invalid MS JSON: {e}"))?;
    validate_subject(&q.subject)?;
    if q.course_id != "ms_course_v1" {
        return Err("expected course_id == 'ms_course_v1'".into());
    }
    let mut ids = RecordIds::new(&q.person_id, q.as_of_us)?;
    let mut visits = ids.stream(q.visits)?;
    for r in &visits {
        let e = r.data.edss;
        if !e.is_finite() || !(0.0..=10.0).contains(&e) || (e > 0.0 && e < 1.0) || (e * 2.0).fract() != 0.0 {
            return Err(format!("EDSS must be in 0.0..=10.0 in 0.5-point clinical steps (got {e})"));
        }
        if !matches!(r.data.dmt_tier.as_str(), "none" | "platform_low_efficacy" | "moderate_efficacy" | "high_efficacy_anti_cd20") {
            return Err("invalid visit dmt_tier".into());
        }
        if !matches!(r.data.phenotype.as_str(), "rrms" | "spms" | "ppms") {
            return Err(format!("unsupported MS phenotype '{}'", r.data.phenotype));
        }
    }
    visits.retain(|r| r.available(q.as_of_us));

    let mut rows = Vec::new();
    let mut total_relapses = 0u32;
    let mut total_gd = 0u32;
    let mut total_t2 = 0u32;
    let Some(baseline_edss) = visits.first().map(|r| r.data.edss) else {
        return Ok(json!({"course_id":q.course_id,"subject":q.subject,"person_id":q.person_id,
            "as_of_us":q.as_of_us,"available":false,"reason":"no_observable_visits","visits":[],
            "summary":{"visit_count":0,"baseline_edss":null,"latest_edss":null},
            "dmt_progression_forecast":null}));
    };
    if visits.windows(2).any(|pair| pair[0].data.edss == 10.0) {
        return Err("MS observation after terminal EDSS 10".into());
    }
    let mut latest_edss = baseline_edss;
    let mut latest_pheno = "rrms".to_string();
    let mut cdp_confirmed = false;
    let cdp_thresh = if baseline_edss <= 5.5 { 1.0 } else { 0.5 };
    let mut first_prog_us: Option<i64> = None;

    for r in &visits {
        let v = &r.data;
        total_relapses += u32::from(v.relapses_since_last_visit);
        total_gd += u32::from(v.gd_enhancing_lesions);
        total_t2 += u32::from(v.new_t2_lesions);
        latest_edss = v.edss;
        latest_pheno = v.phenotype.clone();
        if v.edss >= baseline_edss + cdp_thresh {
            if let Some(t0) = first_prog_us {
                if (r.at_us - t0) >= 84 * US_PER_DAY {
                    cdp_confirmed = true;
                }
            } else {
                first_prog_us = Some(r.at_us);
            }
        } else {
            first_prog_us = None;
        }
        rows.push(json!({
            "id": r.id,
            "at_us": r.at_us,
            "edss": v.edss,
            "milestone": edss_milestone(v.edss),
            "phenotype": v.phenotype,
            "relapses_since_last_visit": v.relapses_since_last_visit,
            "gd_enhancing_lesions": v.gd_enhancing_lesions,
            "new_t2_lesions": v.new_t2_lesions,
            "dmt_tier": v.dmt_tier,
        }));
    }

    let span_years = if visits.len() >= 2 {
        ((visits.last().unwrap().at_us - visits.first().unwrap().at_us) as f64)
            / (365.25 * US_PER_DAY as f64)
    } else {
        1.0
    };
    let arr = if span_years > 0.0 {
        (total_relapses as f64) / span_years.max(0.25)
    } else {
        0.0
    };

    let forecast_val = if let Some(fp) = q.forecast {
        if !fp.forecast_years.is_finite()
            || !(0.5..=25.0).contains(&fp.forecast_years)
            || !fp.adherence_01.is_finite()
            || !(0.0..=1.0).contains(&fp.adherence_01)
        {
            return Err("invalid MS forecast parameters".into());
        }
        // DMT relapse & CDP reduction priors (Hauser 2017 NEJM OPERA anti-CD20 PMID 28002679)
        let (rel_red, cdp_red, mri_red) = match fp.dmt_tier.as_str() {
            "none" => (0.0, 0.0, 0.0),
            "platform_low_efficacy" => (0.32, 0.22, 0.45),
            "moderate_efficacy" => (0.50, 0.35, 0.65),
            "high_efficacy_anti_cd20" => (0.76, 0.56, 0.94),
            other => {
                return Err(format!(
                    "unsupported MS dmt_tier '{other}' (expected none, platform_low_efficacy, moderate_efficacy, or high_efficacy_anti_cd20)"
                ))
            }
        };
        if latest_edss == 10.0 {
            json!({"available":false,"reason":"terminal_edss","projected_edss":10.0,
                "projected_milestone":edss_milestone(10.0)})
        } else {
            let eff_rel = 1.0 - rel_red * fp.adherence_01;
            let eff_cdp = 1.0 - cdp_red * fp.adherence_01;
            let eff_mri = 1.0 - mri_red * fp.adherence_01;
            let lesion_load = (total_gd as f64 * 0.45 + total_t2 as f64 * 0.18).min(4.0);
            let base_arr = arr.max(0.45 + 0.18 * lesion_load);
            let proj_arr = base_arr * eff_rel;
            let raw_edss_per_yr = 0.22 * proj_arr;
            let pira_edss_per_yr = (0.11 + 0.045 * lesion_load) * eff_cdp;
            let proj_edss_raw = (latest_edss + (raw_edss_per_yr + pira_edss_per_yr) * fp.forecast_years).min(9.5);
            let proj_edss = if proj_edss_raw < 0.5 { 0.0 } else {
                ((proj_edss_raw * 2.0).round() / 2.0).max(1.0)
            };
            let spms_hazard_yr = if latest_pheno == "rrms" {
                (0.035 + 0.028 * latest_edss + 0.015 * lesion_load) * eff_cdp
            } else {
                0.0
            };
            let spms_prob = if latest_pheno == "spms" {
                1.0
            } else {
                (1.0 - (-spms_hazard_yr * fp.forecast_years).exp()).clamp(0.0, 0.99)
            };
            json!({
                "evidence_tier": "illustrative_mechanistic_forecast",
                "dmt_tier": fp.dmt_tier,
                "adherence_01": fp.adherence_01,
                "forecast_years": fp.forecast_years,
                "projected_annualized_relapse_rate": (proj_arr * 1000.0).round() / 1000.0,
                "projected_gd_lesion_suppression_pct": ((1.0 - eff_mri) * 100.0).round(),
                "projected_edss": proj_edss,
                "projected_edss_unrounded": (proj_edss_raw * 100.0).round() / 100.0,
                "projected_milestone": edss_milestone(proj_edss),
                "spms_transition_probability_01": (spms_prob * 1000.0).round() / 1000.0,
                "note": "EDSS milestones and 12-week CDP follow Kurtzke 1983 & Lublin 2014 criteria; DMT ARR/EDSS/SPMS progression trajectories are illustrative mechanistic priors informed by OPERA anti-CD20 trial benchmarks.",
            })
        }
    } else {
        json!({ "available": false, "reason": "no_forecast_params_supplied" })
    };

    Ok(json!({
        "course_id": "ms_course_v1",
        "disease": "multiple_sclerosis",
        "subject": q.subject,
        "person_id": q.person_id,
        "as_of_us": q.as_of_us,
        "evidence_tier": "published_clinical_scoring_criteria",
        "visits": rows,
        "summary": {
            "visit_count": visits.len(),
            "baseline_edss": baseline_edss,
            "latest_edss": latest_edss,
            "terminal": latest_edss == 10.0,
            "latest_milestone": edss_milestone(latest_edss),
            "latest_phenotype": latest_pheno,
            "total_relapses": total_relapses,
            "annualized_relapse_rate": (arr * 1000.0).round() / 1000.0,
            "total_gd_enhancing_lesions": total_gd,
            "total_new_t2_lesions": total_t2,
            "confirmed_disability_progression_12w": cdp_confirmed,
        },
        "dmt_progression_forecast": forecast_val,
        "pmids": ["6685237", "24871874", "28002679"],
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn missing_does_not_remit() {
        let rows = [
            (0, "a", Activity::Inactive),
            (10, "b", Activity::Active),
            (20, "c", Activity::Unknown),
            (30, "d", Activity::Active),
        ];
        let e = episodes(
            rows.into_iter(),
            Terminal {
                at_us: 40,
                reason: Stop::Death,
            },
            "test",
        );
        assert_eq!(e.len(), 1);
        assert_eq!(e[0].last_positive_us, 30);
        assert!(e[0].unresolved);
    }
    #[test]
    fn competing_closure() {
        for r in [0., 1e-12, 0.004, 1.] {
            let p = competing(r, r * 1.5, 30.).unwrap();
            let sum: f64 = ["incidence", "competing_death", "event_free"]
                .iter()
                .map(|k| p[*k].as_f64().unwrap())
                .sum();
            assert!((sum - 1.).abs() < 1e-14);
        }
    }

    #[test]
    fn hashimoto_thyroiditis_and_multiple_sclerosis_models() {
        let h_untreated = evaluate_json(
            &json!({
                "subject": "female_ref",
                "person_id": "hashi_1",
                "as_of_us": 10 * US_PER_DAY,
                "course_id": "hashimoto_course_v1",
                "visits": [{
                    "id": "h1", "at_us": 0,
                    "data": { "tsh_miu_l": 7.8, "free_t4_pmol_l": 13.0, "anti_tpo_iu_ml": 620.0, "anti_tg_iu_ml": 280.0, "levothyroxine_mcg_day": 0.0 }
                }],
                "forecast": { "forecast_years": 6.0, "body_weight_kg": 65.0, "levothyroxine_mcg_day": 0.0 }
            })
            .to_string(),
        )
        .unwrap();
        assert_eq!(h_untreated["latest"]["thyroid_state"], "subclinical_hypothyroidism");
        assert_eq!(h_untreated["progression_forecast"]["projected_thyroid_state"], "overt_hypothyroidism");
        assert!(h_untreated["progression_forecast"]["projected_tsh_miu_l"].as_f64().unwrap() > 15.0);

        let h_lt4 = evaluate_json(
            &json!({
                "subject": "female_ref",
                "person_id": "hashi_1",
                "as_of_us": 10 * US_PER_DAY,
                "course_id": "hashimoto_course_v1",
                "visits": [{
                    "id": "h1", "at_us": 0,
                    "data": { "tsh_miu_l": 7.8, "free_t4_pmol_l": 13.0, "anti_tpo_iu_ml": 620.0, "anti_tg_iu_ml": 280.0, "levothyroxine_mcg_day": 0.0 }
                }],
                "forecast": { "forecast_years": 6.0, "body_weight_kg": 65.0, "levothyroxine_mcg_day": 75.0 }
            })
            .to_string(),
        )
        .unwrap();
        assert_eq!(h_lt4["progression_forecast"]["euthyroid_stabilized"], true);

        let ms_untreated = evaluate_json(
            &json!({
                "subject": "female_ref",
                "person_id": "ms_1",
                "as_of_us": 365 * US_PER_DAY,
                "course_id": "ms_course_v1",
                "visits": [
                    { "id": "m1", "at_us": 0, "data": { "edss": 2.0, "relapses_since_last_visit": 1, "gd_enhancing_lesions": 3, "new_t2_lesions": 4, "phenotype": "rrms" } },
                    { "id": "m2", "at_us": 200 * US_PER_DAY, "data": { "edss": 3.0, "relapses_since_last_visit": 1, "gd_enhancing_lesions": 2, "new_t2_lesions": 3, "phenotype": "rrms" } },
                    { "id": "m3", "at_us": 320 * US_PER_DAY, "data": { "edss": 3.0, "relapses_since_last_visit": 0, "gd_enhancing_lesions": 1, "new_t2_lesions": 1, "phenotype": "rrms" } }
                ],
                "forecast": { "forecast_years": 5.0, "dmt_tier": "none" }
            })
            .to_string(),
        )
        .unwrap();
        assert_eq!(ms_untreated["summary"]["confirmed_disability_progression_12w"], true);
        let ms_dmt = evaluate_json(
            &json!({
                "subject": "female_ref",
                "person_id": "ms_1",
                "as_of_us": 365 * US_PER_DAY,
                "course_id": "ms_course_v1",
                "visits": [
                    { "id": "m1", "at_us": 0, "data": { "edss": 2.0, "relapses_since_last_visit": 1, "gd_enhancing_lesions": 3, "new_t2_lesions": 4, "phenotype": "rrms" } },
                    { "id": "m2", "at_us": 200 * US_PER_DAY, "data": { "edss": 3.0, "relapses_since_last_visit": 1, "gd_enhancing_lesions": 2, "new_t2_lesions": 3, "phenotype": "rrms" } },
                    { "id": "m3", "at_us": 320 * US_PER_DAY, "data": { "edss": 3.0, "relapses_since_last_visit": 0, "gd_enhancing_lesions": 1, "new_t2_lesions": 1, "phenotype": "rrms" } }
                ],
                "forecast": { "forecast_years": 5.0, "dmt_tier": "high_efficacy_anti_cd20" }
            })
            .to_string(),
        )
        .unwrap();
        assert!(
            ms_dmt["dmt_progression_forecast"]["projected_edss_unrounded"].as_f64().unwrap()
                < ms_untreated["dmt_progression_forecast"]["projected_edss_unrounded"].as_f64().unwrap() - 1.0
        );
        assert!(
            ms_dmt["dmt_progression_forecast"]["spms_transition_probability_01"].as_f64().unwrap()
                < ms_untreated["dmt_progression_forecast"]["spms_transition_probability_01"].as_f64().unwrap() - 0.15
        );
    }
}

#[cfg(test)]
mod synthetic_course_tests {
    use super::*;
    fn course(inoculum: f64, delay: Option<f64>) -> SepsisCourse {
        SepsisCourse {
            course_id: "sepsis_course_v1".into(),
            subject: "male_ref".into(),
            inoculum,
            endotoxin: 0.,
            elapsed_hours: 72.,
            antibiotic_delay_hours: delay,
            c_over_mic: if delay.is_some() { 4. } else { 0. },
            neutrophil_reserve: 1.,
            macrophage_reserve: 1.,
            il10_feedback: 1.,
            max_step_hours: default_course_dt(),
        }
    }
    #[test]
    fn patient_course_regression_and_timing() {
        for (load, delay) in [
            (0., None),
            (0.1, None),
            (0.9, None),
            (0.9, Some(1.)),
            (0.9, Some(6.)),
        ] {
            let q = course(load, delay);
            let (s, p, _) = q.simulate(|_, r| {
                assert!(r.burden >= 0. && r.tnf_alpha >= 0. && r.il6 >= 0. && r.il10 >= 0.);
                if load == 0. {
                    assert_eq!(
                        r.burden + r.endotoxin + r.tnf_alpha + r.il6 + r.il10 + r.injury_integral_h,
                        0.
                    );
                }
            });
            println!(
                "infection {load} {delay:?} burden {}, injury {} peaks {p:?}",
                s.burden, s.injury_integral_h
            );
        }
        let mut q = course(0.9, Some(6.));
        let mut timings = Vec::new();
        for _ in 0..5 {
            let now = std::time::Instant::now();
            for i in 0..500 {
                q.inoculum = 0.5 + i as f64 / 1000.;
                std::hint::black_box(q.simulate(|_, _| {}));
            }
            timings.push(now.elapsed().as_secs_f64() * 2000.);
        }
        println!("infection 72h kernel us/course {timings:?}");
    }
}
