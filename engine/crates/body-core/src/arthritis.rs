//! RA visit replay. JSON request: {subject,person_id,as_of_us,visits:[{id,at_us,
//! known_at_us?,data:{joints:[{site,tender,swollen}],patient_global?,clinician_global?}}]}.
//! Each global is {raw_decimal:"4.0",scale:10}. See test_arthritis_wasm.mjs for optional inputs.
//! Fuchs PMID 2719728, England PMID 31709779 (PMC6884664), Felson PMID 7779114.
//! No expression perturbation is a joint examination. No coefficients are fitted here.

use crate::inflammation_course::{validate_subject, Record, RecordIds};
use crate::longitudinal::{person_persistent_rng, US_PER_DAY};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

const SITES: [&str; 14] = [
    "SH", "EL", "WR", "KN", "MCP1", "MCP2", "MCP3", "MCP4", "MCP5", "IP1", "PIP2", "PIP3", "PIP4",
    "PIP5",
];

fn ids() -> Vec<String> {
    ["L", "R"]
        .iter()
        .flat_map(|side| SITES.iter().map(move |site| format!("{side}.{site}")))
        .collect()
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MapRequest {
    subject: String,
}

/// Context IDs are navigation hints ONLY. Never colour bones as synovitis.
/// Manifest: Wave D LOD0 audit, 47 female and 50 male files. Fitted elbow
/// sections are called out separately. Only knee cartilage is paintable.
pub fn joint_map_json(raw: &str) -> Result<Value, String> {
    let MapRequest { subject } = serde_json::from_str(raw).map_err(|e| e.to_string())?;
    validate_subject(&subject)?;
    let mut out = Vec::new();
    for id in ids() {
        let (side, site) = id.split_once('.').unwrap();
        let s = side.to_ascii_lowercase();
        let suffix = |part: &str| format!("{part}_{s}");
        let context = match site {
            "SH" => vec![suffix("scapula"), suffix("humerus")],
            "EL" => vec![suffix("humerus"), suffix("ulna"), suffix("radius")],
            "WR" => vec![suffix("radius"), suffix("scaphoid"), suffix("lunate")],
            "KN" => vec![suffix("articular_cartilage_of_knee")],
            "IP1" => vec![
                suffix("hand_proximal_phalanx_1"),
                suffix("hand_distal_phalanx_1"),
            ],
            _ => {
                let digit = &site[3..];
                let proximal = format!("hand_proximal_phalanx_{digit}_{s}");
                if site.starts_with("MCP") {
                    vec![format!("metacarpal_{digit}_{s}"), proximal]
                } else {
                    vec![proximal, format!("hand_middle_phalanx_{digit}_{s}")]
                }
            }
        };
        let sections = if site == "EL" && (subject == "male_ref" || side == "R") {
            vec![
                suffix("humerus_elbow"),
                suffix("ulna_elbow"),
                suffix("radius_elbow"),
            ]
        } else {
            vec![]
        };
        let mesh = (site == "KN").then(|| &context[0]);
        out.push(
            json!({"clinical_id":id,"side":if side=="L"{"left"}else{"right"},
 "mode":if mesh.is_some(){"3D_cartilage"}else{"schematic"},
 "mesh_id":mesh,"context_ids":context,"illustrative_ids":sections}),
        );
    }
    Ok(
        json!({"subject":subject,"joints":out,"scope":"orientation only; unresolved mesh falls back to schematic"}),
    )
}

#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize, Default)]
#[serde(rename_all = "snake_case")]
enum Finding {
    Present,
    Absent,
    #[default]
    Missing,
}
impl Finding {
    fn observed(self) -> Option<u32> {
        match self {
            Self::Present => Some(1),
            Self::Absent => Some(0),
            Self::Missing => None,
        }
    }
}

#[derive(Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Global {
    raw_decimal: String,
    scale: u8,
}
impl Global {
    // Thousandths on the source scale, ten-thousandths after normalization.
    fn units(&self) -> Result<u32, String> {
        let (whole, frac) = match self.raw_decimal.split_once('.') {
            Some((_, "")) => return Err("incomplete decimal".into()),
            Some(pair) => pair,
            None => (self.raw_decimal.as_str(), ""),
        };
        if !matches!(self.scale, 10 | 100)
            || whole.is_empty()
            || whole.len() > 3
            || frac.len() > 3
            || (whole.len() > 1 && whole.starts_with('0'))
            || !whole
                .bytes()
                .chain(frac.bytes())
                .all(|b| b.is_ascii_digit())
        {
            return Err(
                "expected unsigned decimal with <=3 decimal places and scale 10 or 100".into(),
            );
        }
        let n =
            whole.parse::<u32>().unwrap() * 1000 + format!("{frac:0<3}").parse::<u32>().unwrap();
        if n > self.scale as u32 * 1000 {
            return Err("global assessment out of range".into());
        }
        Ok(if self.scale == 10 { 10 * n } else { n })
    }
}

#[derive(Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Exam {
    site: String,
    #[serde(default)]
    tender: Finding,
    #[serde(default)]
    swollen: Finding,
    tender_missing: Option<String>,
    swollen_missing: Option<String>,
    // Already adjudicated irreversible stocks, separate from noisy reader values.
    erosion: Option<f64>,
    joint_space_narrowing: Option<f64>,
    confirmed_erosion: Option<f64>,
    confirmed_narrowing: Option<f64>,
}
#[derive(Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Visit {
    #[serde(default)]
    joints: Vec<Exam>,
    patient_global: Option<Global>,
    clinician_global: Option<Global>,
    das28_crp: Option<f64>,
    imaging_method: Option<String>,
    reader: Option<String>,
}
#[derive(Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Treatment {
    regimen: String,
    exposure_01: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Model {
    model_id: String,
    baseline_seed: u32,
    lead_days: f64,
    swelling: Coefficients,
    tenderness: Coefficients,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Coefficients {
    intercept: f64,
    patient_sd: f64,
    previous: f64,
    log_elapsed_days: f64,
    other_activity: f64,
    mean_treatment: f64,
    missing_current: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    // The dispatcher validates the optional discriminator before decoding RA.
    #[serde(default, rename = "disease")]
    _disease: String,
    subject: String,
    person_id: String,
    as_of_us: i64,
    visits: Vec<Record<Visit>>,
    max_gap_days: Option<f64>,
    #[serde(default)]
    treatments: Vec<Record<Treatment>>,
    model: Option<Model>,
    acr20: Option<Record<AcrPair>>,
}

// The v1 trial adapter uses the full 68 tender / 66 swollen examination
// (e.g. NCT02706951), independently of the 28-site CDAI. A legacy
// protocol_matched=true attests matched time window and lower-is-better
// instruments in native integer units. An explicit protocol must also match.
const ACR_JOINT_SET: &str = "tjc68_sjc66_v1";
#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct AcrProtocol {
    joint_set: String,
    // Inclusive elapsed microseconds from the paired baseline.
    followup_window_us: [i64; 2],
    // Same instrument and direction at both times for each non-count domain.
    lower_is_better: bool,
    patient_global: String,
    physician_global: String,
    pain: String,
    disability: String,
    acute_phase_reactant: String,
}

impl AcrProtocol {
    fn matches(&self, elapsed: i64) -> Result<bool, String> {
        let [start, end] = self.followup_window_us;
        if start < 0 || end < start || end > crate::longitudinal::MAX_LIFESPAN_US {
            return Err("invalid ACR20 follow-up window".into());
        }
        Ok(self.joint_set == ACR_JOINT_SET
            && (start..=end).contains(&elapsed)
            && self.lower_is_better
            && [
                &self.patient_global,
                &self.physician_global,
                &self.pain,
                &self.disability,
                &self.acute_phase_reactant,
            ]
            .iter()
            .all(|s| !s.trim().is_empty()))
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct AcrPair {
    #[serde(default)]
    protocol_matched: bool,
    protocol: Option<AcrProtocol>,
    baseline_us: i64,
    tender: Option<[u32; 2]>,
    swollen: Option<[u32; 2]>,
    patient_global: Option<[u32; 2]>,
    physician_global: Option<[u32; 2]>,
    pain: Option<[u32; 2]>,
    disability: Option<[u32; 2]>,
    acute_phase_reactant: Option<[u32; 2]>,
}

fn acr20(pair: Option<&Record<AcrPair>>, cut: i64) -> Result<Value, String> {
    let unavailable = |why: &str| json!({"met":null,"missing_reason":why});
    let Some(r) = pair else {
        return Ok(unavailable("no_trial_pair"));
    };
    let p = &r.data;
    if p.baseline_us < 0 || p.baseline_us >= r.at_us {
        return Err("invalid ACR20 visit pair".into());
    }
    // Check both timepoints, even for incomplete or not-yet-visible pairs.
    for (counts, max) in [(p.tender, 68), (p.swollen, 66)] {
        if counts.is_some_and(|values| values.iter().any(|v| *v > max)) {
            return Err("ACR20 joint count exceeds TJC68 or SJC66".into());
        }
    }
    let matched = p
        .protocol
        .as_ref()
        .map(|v| v.matches(r.at_us - p.baseline_us))
        .transpose()?
        .unwrap_or(true);
    if !r.available(cut) {
        return Ok(unavailable("no_trial_pair"));
    }
    if !p.protocol_matched || !matched {
        return Ok(unavailable("protocol_mismatch"));
    }
    let mut hit = [false; 7];
    for (i, domain) in [
        p.tender,
        p.swollen,
        p.patient_global,
        p.physician_global,
        p.pain,
        p.disability,
        p.acute_phase_reactant,
    ]
    .into_iter()
    .enumerate()
    {
        let Some([base, now]) = domain else {
            return Ok(unavailable("missing_domain"));
        };
        if base == 0 {
            return Ok(unavailable("zero_baseline"));
        }
        hit[i] = 5 * u64::from(now) <= 4 * u64::from(base);
    }
    Ok(
        json!({"pair_id":r.id,"met":hit[0]&&hit[1]&&hit[2..].iter().filter(|&&x|x).count()>=3,
            "domains_met":hit,"missing_reason":null,"joint_set":ACR_JOINT_SET,
            "baseline_us":p.baseline_us,"followup_us":r.at_us,"protocol":p.protocol,
            "lower_is_better":true}),
    )
}

fn classify(u: u32) -> &'static str {
    match u {
        0..=28000 => "remission",
        28001..=100000 => "low",
        100001..=220000 => "moderate",
        _ => "high",
    }
}

fn count(states: &[Finding; 28], sites: &[String]) -> Value {
    let missing: Vec<_> = sites
        .iter()
        .zip(states)
        .filter_map(|(id, f)| (*f == Finding::Missing).then_some(id))
        .collect();
    json!({"positive":states.iter().filter(|&&x|x==Finding::Present).count(),"examined":28-missing.len(),"missing":missing})
}

fn score(
    v: &Visit,
    sites: &[String],
    tender: &[Finding; 28],
    swollen: &[Finding; 28],
) -> Result<Value, String> {
    let pt = v.patient_global.as_ref().map(Global::units).transpose()?;
    let pr = v.clinician_global.as_ref().map(Global::units).transpose()?;
    let mut missing = Vec::new();
    if pt.is_none() {
        missing.push("patient_global".to_string())
    }
    if pr.is_none() {
        missing.push("clinician_global".to_string())
    }
    let mut n = 0;
    for (i, id) in sites.iter().enumerate() {
        for (key, f) in [("tender", tender[i]), ("swollen", swollen[i])] {
            if let Some(x) = f.observed() {
                n += x
            } else {
                missing.push(format!("{id}.{key}"))
            }
        }
    }
    let u = pt
        .zip(pr)
        .filter(|_| missing.is_empty())
        .map(|(a, b)| 10000 * n + a + b);
    Ok(
        json!({"tender":count(tender,sites),"swollen":count(swollen,sites),
 "patient_1e4":pt,"clinician_1e4":pr,"official_cdai":u.map(|x|f64::from(x)/10000.),
 "category":u.map(classify),"missing_reason":(!missing.is_empty()).then_some(missing)}),
    )
}

// Keep a measured score separate from the clinician-confirmed irreversible floor.
// No extrapolation between images and no conversion from CDAI to DAS28 or damage.
#[derive(Default, Serialize)]
struct SiteHistory {
    eligible_days: f64,
    swollen_days: f64,
    step_left_days: f64,
    step_right_days: f64,
    confirmed_erosion: Option<f64>,
    confirmed_narrowing: Option<f64>,
    #[serde(skip)]
    previous: Option<(i64, Finding)>,
    #[serde(skip)]
    last_tender: Option<(i64, u32)>,
    #[serde(skip)]
    last_swollen: Option<(i64, u32)>,
}
fn days(us: i64) -> f64 {
    us as f64 / US_PER_DAY as f64
}
impl SiteHistory {
    fn observe(&mut self, at: i64, t: Finding, s: Finding, gap: Option<f64>) {
        if let Some(v) = t.observed() {
            self.last_tender = Some((at, v))
        }
        if let Some(v) = s.observed() {
            self.last_swollen = Some((at, v));
            if let Some((prev, old)) = self.previous {
                let dt = days(at - prev);
                if let (Some(y), Some(true)) = (old.observed(), gap.map(|g| dt <= g)) {
                    self.eligible_days += dt;
                    self.swollen_days += dt * f64::from(v + y) * 0.5;
                    self.step_left_days += dt * f64::from(y);
                    self.step_right_days += dt * f64::from(v);
                }
            }
        }
        self.previous = Some((at, s));
    }
    fn damage(&mut self, e: &Exam) -> Result<(), String> {
        for (dest, x) in [
            (&mut self.confirmed_erosion, e.confirmed_erosion),
            (&mut self.confirmed_narrowing, e.confirmed_narrowing),
        ] {
            if let Some(value) = x {
                if dest.is_some_and(|old| value < old) {
                    return Err(
                        "decreasing confirmed irreversible stock; amend the source record".into(),
                    );
                }
                *dest = Some(value);
            }
        }
        Ok(())
    }
}

// Time-weighted supplied regimen index. Missing treatment history is not zero exposure.
fn mean_treatment(history: &[Record<Treatment>], since: i64, cut: i64) -> Option<f64> {
    let mut level = None;
    let mut start = since;
    let mut area = 0.;
    for e in history {
        if e.at_us > since {
            area += days(e.at_us - start) * level?;
            start = e.at_us;
        }
        level = Some(e.data.exposure_01);
    }
    let value = level?;
    if since == cut {
        Some(value)
    } else {
        Some((area + days(cut - start) * value) / days(cut - since))
    }
}

impl Coefficients {
    fn predict(
        &self,
        last: Option<(i64, u32)>,
        current: &[Finding; 28],
        i: usize,
        cut: i64,
        lead: f64,
        offset: f64,
        exposure: Option<f64>,
    ) -> Result<Value, String> {
        let Some((time, prev)) = last else {
            return Ok(json!({"probability":null,"reason":"no_local_exam"}));
        };
        let others: Vec<_> = current
            .iter()
            .enumerate()
            .filter(|(j, _)| *j != i)
            .filter_map(|(_, v)| v.observed())
            .collect();
        if others.is_empty() || (exposure.is_none() && self.mean_treatment != 0.) {
            return Ok(
                json!({"probability":null,"reason":"missing_other_activity_or_treatment_history"}),
            );
        }
        let activity = others.iter().sum::<u32>() as f64 / others.len() as f64;
        let elapsed = days(cut - time) + lead;
        let z = self.intercept
            + self.patient_sd * offset
            + self.previous * f64::from(prev)
            + self.log_elapsed_days * elapsed.ln_1p()
            + self.other_activity * activity
            + self.mean_treatment * exposure.unwrap_or(0.)
            + if current[i] == Finding::Missing {
                self.missing_current
            } else {
                0.
            };
        if !z.is_finite() {
            return Err("non-finite model predictor".into());
        }
        let q = (-z.abs()).exp();
        let p = if z >= 0. { 1. / (1. + q) } else { q / (1. + q) };
        Ok(
            json!({"probability":p,"persistence":prev,"last_exam_us":time,"other_activity":activity,"other_examined":others.len()}),
        )
    }
}

// Validate the complete ordered stream in isolation. Do not carry future
// imaging, counts, missing observations or treatment into the visible history.
fn validate_visits(visits: &[Record<Visit>], ids: &[String]) -> Result<(), String> {
    let mut damage: [SiteHistory; 28] = Default::default();
    let mut method = None;
    for record in visits {
        let v = &record.data;
        for g in [&v.patient_global, &v.clinician_global]
            .into_iter()
            .flatten()
        {
            g.units()?;
        }
        if v.das28_crp.is_some_and(|das| !(0.0..=10.).contains(&das)) {
            return Err("invalid DAS28-CRP".into());
        }
        let mut seen = BTreeSet::new();
        for j in &v.joints {
            let i = ids
                .iter()
                .position(|k| *k == j.site)
                .ok_or("unknown clinical joint")?;
            if !seen.insert(i) {
                return Err("duplicate joint".into());
            }
            for (value, reason) in [
                (j.tender, &j.tender_missing),
                (j.swollen, &j.swollen_missing),
            ] {
                if reason
                    .as_ref()
                    .is_some_and(|r| r.trim().is_empty() || value != Finding::Missing)
                {
                    return Err("invalid missing reason".into());
                }
            }
            for value in [
                j.erosion,
                j.joint_space_narrowing,
                j.confirmed_erosion,
                j.confirmed_narrowing,
            ]
            .into_iter()
            .flatten()
            {
                let id = v
                    .imaging_method
                    .as_deref()
                    .filter(|s| !s.trim().is_empty())
                    .ok_or("missing imaging method")?;
                if value < 0.
                    || v.reader.as_deref().unwrap_or("").trim().is_empty()
                    || method.is_some_and(|m| m != id)
                {
                    return Err("invalid imaging value, reader or incompatible methods".into());
                }
                method = Some(id);
            }
            damage[i].damage(j)?;
        }
    }
    Ok(())
}

pub fn evaluate_json(raw: &str) -> Result<Value, String> {
    if let Ok(peek) = serde_json::from_str::<Value>(raw) {
        if let Some(disease) = peek.get("disease").and_then(|v| v.as_str()) {
            match disease {
                "sle" => return evaluate_sle_json(raw),
                "psoriasis_psa" => return evaluate_psoriasis_psa_json(raw),
                "ra" => {}
                other => {
                    return Err(format!(
                        "unsupported arthritis/autoimmune disease '{other}' (expected ra, sle, or psoriasis_psa)"
                    ))
                }
            }
        }
    }
    let q: Request = serde_json::from_str(raw).map_err(|e| e.to_string())?;
    validate_subject(&q.subject)?;
    let ids = ids();
    let mut registry = RecordIds::new(&q.person_id, q.as_of_us)?;
    let mut visits = registry.stream(q.visits)?;
    let mut treatment = registry.stream(q.treatments)?;
    if let Some(pair) = &q.acr20 {
        registry.claim(pair)?;
    }
    let response = acr20(q.acr20.as_ref(), q.as_of_us)?;
    validate_visits(&visits, &ids)?;
    if q.max_gap_days.is_some_and(|g| g <= 0.)
        || treatment
            .iter()
            .any(|t| t.data.regimen.trim().is_empty() || !(0.0..=1.).contains(&t.data.exposure_01))
    {
        return Err("invalid gap or treatment index".into());
    }
    visits.retain(|r| r.available(q.as_of_us));
    treatment.retain(|r| r.available(q.as_of_us));
    let mut history: [SiteHistory; 28] = Default::default();
    let mut last_tender = [Finding::Missing; 28];
    let mut last_swollen = last_tender;
    let mut reports = Vec::new();
    let mut method = None;
    let mut das_area = 0.;
    let mut das_days = 0.;
    let mut prev_das: Option<(i64, f64)> = None;
    for record in &visits {
        let v = &record.data;
        last_tender.fill(Finding::Missing);
        last_swollen.fill(Finding::Missing);
        for j in &v.joints {
            let i = ids
                .iter()
                .position(|k| *k == j.site)
                .ok_or("unknown clinical joint")?;
            last_tender[i] = j.tender;
            last_swollen[i] = j.swollen;
            if j.erosion.is_some()
                || j.joint_space_narrowing.is_some()
                || j.confirmed_erosion.is_some()
                || j.confirmed_narrowing.is_some()
            {
                method = v.imaging_method.as_deref();
            }
            history[i].damage(j)?;
        }
        for (i, state) in history.iter_mut().enumerate() {
            state.observe(
                record.at_us,
                last_tender[i],
                last_swollen[i],
                q.max_gap_days,
            );
        }
        if let Some(das) = v.das28_crp {
            if let Some((at, old)) = prev_das {
                let dt = days(record.at_us - at);
                if q.max_gap_days.is_some_and(|g| dt <= g) {
                    das_area += dt * (old + das) / 2.;
                    das_days += dt;
                }
            }
        }
        prev_das = v.das28_crp.map(|d| (record.at_us, d));
        reports.push(json!({"record":record,"score":score(v,&ids,&last_tender,&last_swollen)?}));
    }
    let start = visits.first().map_or(q.as_of_us, |r| r.at_us);
    let span = days(q.as_of_us - start);
    let exposure = mean_treatment(&treatment, start, q.as_of_us);
    let mut sites = BTreeMap::new();
    let mut forecast = BTreeMap::new();
    if let Some(m) = &q.model {
        if m.model_id.trim().is_empty()
            || m.lead_days <= 0.
            || m.swelling.patient_sd < 0.
            || m.tenderness.patient_sd < 0.
        {
            return Err("invalid model identity, horizon or patient spread".into());
        }
    }
    // One standard-normal draw per participant and endpoint, reused at all sites.
    let effect = |m: &Model, tag: &str| {
        let u = |i| person_persistent_rng(&q.person_id, m.baseline_seed.into(), tag, i);
        (-2. * u(0).max(f64::MIN_POSITIVE).ln()).sqrt() * (std::f64::consts::TAU * u(1)).cos()
    };
    let offsets = q
        .model
        .as_ref()
        .map(|m| (effect(m, "ra.swollen.v1"), effect(m, "ra.tender.v1")));
    for (i, h) in history.iter().enumerate() {
        let unknown = (span - h.eligible_days).max(0.);
        let mut row = json!(h);
        row["unknown_days"] = json!(unknown);
        row["swollen_day_bounds_given_linear_interpolation"] =
            json!([h.swollen_days, h.swollen_days + unknown]);
        if h.eligible_days == 0. {
            for k in ["swollen_days", "step_left_days", "step_right_days"] {
                row[k] = Value::Null;
            }
        }
        sites.insert(&ids[i], row);
        if let (Some(m), Some((s, t))) = (&q.model, offsets) {
            forecast.insert(&ids[i],json!({
 "swelling":m.swelling.predict(h.last_swollen,&last_swollen,i,q.as_of_us,m.lead_days,s,exposure)?,
 "tenderness":m.tenderness.predict(h.last_tender,&last_tender,i,q.as_of_us,m.lead_days,t,exposure)?}));
        }
    }
    let prediction = if let Some(m) = q.model {
        json!({"model_id":m.model_id,"lead_days":m.lead_days,"evidence":"illustrative_external_coefficients",
 "mean_treatment":exposure,"sites":forecast})
    } else {
        json!({"sites":null,"reason":"no_versioned_model"})
    };
    Ok(
        json!({"schema":"ra_visit_v1","subject":q.subject,"person_id":q.person_id,"as_of_us":q.as_of_us,
 "visits":reports,"sites":sites,"imaging_method":method,"treatment_history":treatment,
 "das28_crp_area_score_days":(das_days>0.).then_some(das_area),"das28_crp_eligible_days":das_days,
            "acr20":response,"prediction":prediction,
 "evidence":"record_replay_and_derived_scores","pmids":["2719728","31709779","21624120","7779114","12528101"]}),
    )
}

#[derive(Deserialize, Serialize, PartialEq, Default)]
#[serde(deny_unknown_fields)]
struct SleVisit {
    /// Independently adjudicated status, separate from the SLEDAI urinary items.
    #[serde(default)]
    confirmed_active_lupus_nephritis: Option<bool>,
    // 8-point CNS & Vascular domains (SLEDAI-2K, Gladman 2002 PMID 11838846)
    #[serde(default)]
    seizure: bool,
    #[serde(default)]
    psychosis: bool,
    #[serde(default)]
    organic_brain_syndrome: bool,
    #[serde(default)]
    visual_disturbance: bool,
    #[serde(default)]
    cranial_nerve_disorder: bool,
    #[serde(default)]
    lupus_headache: bool,
    #[serde(default)]
    cva: bool,
    #[serde(default)]
    vasculitis: bool,
    // 4-point Musculoskeletal & Renal domains
    #[serde(default)]
    arthritis: bool,
    #[serde(default)]
    myositis: bool,
    #[serde(default)]
    urinary_casts: bool,
    #[serde(default)]
    hematuria: bool,
    #[serde(default)]
    proteinuria: bool,
    #[serde(default)]
    pyuria: bool,
    // 2-point Mucocutaneous, Serositis & Immunologic domains
    #[serde(default)]
    rash: bool,
    #[serde(default)]
    alopecia: bool,
    #[serde(default)]
    mucosal_ulcers: bool,
    #[serde(default)]
    pleurisy: bool,
    #[serde(default)]
    pericarditis: bool,
    #[serde(default)]
    low_complement: bool,
    #[serde(default)]
    increased_dna_binding: bool,
    // 1-point Constitutional & Hematologic domains
    #[serde(default)]
    fever: bool,
    #[serde(default)]
    thrombocytopenia: bool,
    #[serde(default)]
    leukopenia: bool,
    // Optional quantitative labs (for clinical context, never replacing clinical flags)
    #[serde(default)]
    c3_g_l: Option<f64>,
    #[serde(default)]
    c4_g_l: Option<f64>,
    #[serde(default)]
    anti_dsdna_iu_ml: Option<f64>,
    #[serde(default)]
    urine_protein_g_24h: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SleForecastParams {
    #[serde(default = "default_sle_forecast_years")]
    forecast_years: f64,
    #[serde(default)]
    baseline_sdi: u32,
    #[serde(default)]
    prednisone_mg_day: f64,
    #[serde(default)]
    immunosuppression_control_01: f64,
    #[serde(default)]
    hydroxychloroquine_active: bool,
}

fn default_sle_forecast_years() -> f64 {
    5.0
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SleRequest {
    disease: String,
    subject: String,
    person_id: String,
    as_of_us: i64,
    visits: Vec<Record<SleVisit>>,
    #[serde(default)]
    forecast: Option<SleForecastParams>,
}

fn score_sledai_2k(v: &SleVisit) -> (u32, Value) {
    let b = |x: bool, w: u32| if x { w } else { 0 };
    let cns = b(v.seizure, 8)
        + b(v.psychosis, 8)
        + b(v.organic_brain_syndrome, 8)
        + b(v.visual_disturbance, 8)
        + b(v.cranial_nerve_disorder, 8)
        + b(v.lupus_headache, 8)
        + b(v.cva, 8);
    let vascular = b(v.vasculitis, 8);
    let msk = b(v.arthritis, 4) + b(v.myositis, 4);
    let renal = b(v.urinary_casts, 4)
        + b(v.hematuria, 4)
        + b(v.proteinuria, 4)
        + b(v.pyuria, 4);
    let mucocutaneous = b(v.rash, 2) + b(v.alopecia, 2) + b(v.mucosal_ulcers, 2);
    let serositis = b(v.pleurisy, 2) + b(v.pericarditis, 2);
    let immunologic = b(v.low_complement, 2) + b(v.increased_dna_binding, 2);
    let hematologic = b(v.thrombocytopenia, 1) + b(v.leukopenia, 1);
    let constitutional = b(v.fever, 1);
    let total = cns + vascular + msk + renal + mucocutaneous + serositis + immunologic + hematologic + constitutional;
    let activity_band = match total {
        0 => "no_activity",
        1..=5 => "mild",
        6..=10 => "moderate",
        11..=19 => "high",
        _ => "very_high",
    };
    (
        total,
        json!({
            "sledai_2k_total": total,
            "activity_band": activity_band,
            "renal_activity_flag": renal > 0,
            "active_lupus_nephritis": v.confirmed_active_lupus_nephritis,
            "domains": {
                "cns": cns,
                "vascular": vascular,
                "musculoskeletal": msk,
                "renal": renal,
                "mucocutaneous": mucocutaneous,
                "serositis": serositis,
                "immunologic": immunologic,
                "hematologic": hematologic,
                "constitutional": constitutional,
            },
            "labs": {
                "c3_g_l": v.c3_g_l,
                "c4_g_l": v.c4_g_l,
                "anti_dsdna_iu_ml": v.anti_dsdna_iu_ml,
                "urine_protein_g_24h": v.urine_protein_g_24h,
            }
        }),
    )
}

fn evaluate_sle_json(raw: &str) -> Result<Value, String> {
    let q: SleRequest = serde_json::from_str(raw).map_err(|e| format!("invalid SLE JSON: {e}"))?;
    if q.disease != "sle" {
        return Err("expected disease == 'sle'".into());
    }
    validate_subject(&q.subject)?;
    let mut registry = RecordIds::new(&q.person_id, q.as_of_us)?;
    let mut visits = registry.stream(q.visits)?;
    for r in &visits {
        for opt in [r.data.c3_g_l, r.data.c4_g_l, r.data.anti_dsdna_iu_ml, r.data.urine_protein_g_24h] {
            if let Some(x) = opt {
                if !x.is_finite() || x < 0.0 {
                    return Err("SLE lab values must be finite and non-negative".into());
                }
            }
        }
    }
    visits.retain(|r| r.available(q.as_of_us));

    if visits.is_empty() {
        return Ok(json!({"schema":"sle_sledai2k_sdi_v1","disease":q.disease,"subject":q.subject,
            "person_id":q.person_id,"as_of_us":q.as_of_us,"available":false,
            "reason":"no_observable_visits","visits":[],"summary":{"visit_count":0,
            "latest_sledai_2k":null,"mean_sledai_2k":null},"sdi_damage_forecast":null}));
    }
    let mut visit_reports = Vec::new();
    let mut prev_score: Option<u32> = None;
    let mut flare_count = 0u32;
    let mut severe_flare_count = 0u32;
    let mut sum_sledai = 0.0_f64;
    let mut nephritis_visits = 0u32;
    let mut cns_visits = 0u32;

    for r in &visits {
        let (tot, detail) = score_sledai_2k(&r.data);
        sum_sledai += tot as f64;
        if detail["active_lupus_nephritis"] == true {
            nephritis_visits += 1;
        }
        if detail["domains"]["cns"].as_u64().unwrap_or(0) > 0 {
            cns_visits += 1;
        }
        let flare = match prev_score {
            None => "baseline",
            Some(prev) => {
                let d = tot as i32 - prev as i32;
                if d >= 12 || (tot >= 12 && (detail["active_lupus_nephritis"] == true || detail["domains"]["cns"].as_u64().unwrap_or(0) > 0)) {
                    flare_count += 1;
                    severe_flare_count += 1;
                    "severe_flare"
                } else if d >= 3 {
                    flare_count += 1;
                    "mild_to_moderate_flare"
                } else {
                    "no_flare"
                }
            }
        };
        prev_score = Some(tot);
        visit_reports.push(json!({
            "id": r.id,
            "at_us": r.at_us,
            "score": detail,
            "flare_status": flare,
        }));
    }

    let mean_sledai = sum_sledai / visits.len() as f64;
    let latest_sledai = prev_score.expect("observable SLE visit");

    let forecast_val = if let Some(fp) = q.forecast {
        if !fp.forecast_years.is_finite()
            || fp.baseline_sdi > 47
            || !(0.25..=30.0).contains(&fp.forecast_years)
            || !fp.prednisone_mg_day.is_finite()
            || !(0.0..=120.0).contains(&fp.prednisone_mg_day)
            || !fp.immunosuppression_control_01.is_finite()
            || !(0.0..=1.0).contains(&fp.immunosuppression_control_01)
        {
            return Err("invalid SLE forecast parameters".into());
        }
        let ctrl = fp.immunosuppression_control_01;
        let hcq_mult = if fp.hydroxychloroquine_active { 0.72 } else { 1.0 };
        let eff_sledai = mean_sledai * (1.0 - 0.70 * ctrl);
        let organ_penalty = if nephritis_visits > 0 || cns_visits > 0 { 1.45 } else { 1.0 };
        let steroid_rate_per_yr = 0.018 * (fp.prednisone_mg_day - 5.0).max(0.0);
        let activity_rate_per_yr = 0.055 * eff_sledai * organ_penalty * hcq_mult;
        let projected_sdi_accrual = (activity_rate_per_yr + steroid_rate_per_yr) * fp.forecast_years;
        let projected_sdi = (fp.baseline_sdi as f64 + projected_sdi_accrual).min(47.0);
        let projected_annual_flare_rate =
            (0.18 + 0.08 * eff_sledai) * (1.0 - 0.45 * ctrl) * hcq_mult;
        json!({
            "evidence_tier": "illustrative_mechanistic_forecast",
            "forecast_years": fp.forecast_years,
            "baseline_sdi": fp.baseline_sdi,
            "potential_sdi_accrual": (projected_sdi_accrual * 1000.0).round() / 1000.0,
            "projected_sdi_accrual": ((projected_sdi - fp.baseline_sdi as f64) * 1000.0).round() / 1000.0,
            "projected_sdi": (projected_sdi * 1000.0).round() / 1000.0,
            "projected_effective_sledai_2k": (eff_sledai * 100.0).round() / 100.0,
            "projected_annual_flare_rate": (projected_annual_flare_rate * 1000.0).round() / 1000.0,
            "hydroxychloroquine_active": fp.hydroxychloroquine_active,
            "immunosuppression_control_01": ctrl,
            "note": "SLICC/ACR SDI organ damage accrual is non-decreasing and driven by uncontrolled SLEDAI-2K activity, renal/CNS flares, and supraphysiologic steroid exposure; rates are illustrative mechanistic priors.",
        })
    } else {
        json!({ "available": false, "reason": "no_forecast_params_supplied" })
    };

    Ok(json!({
        "schema": "sle_sledai2k_sdi_v1",
        "disease": "sle",
        "subject": q.subject,
        "person_id": q.person_id,
        "as_of_us": q.as_of_us,
        "evidence_tier": "published_clinical_scoring_criteria",
        "visits": visit_reports,
        "summary": {
            "visit_count": visits.len(),
            "latest_sledai_2k": latest_sledai,
            "mean_sledai_2k": (mean_sledai * 100.0).round() / 100.0,
            "flare_count": flare_count,
            "severe_flare_count": severe_flare_count,
            "nephritis_visit_count": nephritis_visits,
            "cns_visit_count": cns_visits,
        },
        "sdi_damage_forecast": forecast_val,
        "pmids": ["11838846", "8607884"],
    }))
}

#[derive(Deserialize, Serialize, PartialEq, Default)]
#[serde(deny_unknown_fields)]
struct PasiRegion {
    erythema: u8,
    induration: u8,
    desquamation: u8,
    area_score: u8,
}

impl PasiRegion {
    fn validate(&self, name: &str) -> Result<(), String> {
        if self.erythema > 4 || self.induration > 4 || self.desquamation > 4 || self.area_score > 6 {
            return Err(format!(
                "invalid PASI {name} subscores (E/I/D must be 0..=4, area_score 0..=6)"
            ));
        }
        Ok(())
    }

    fn tenths(&self, weight_tenths: u32) -> u32 {
        weight_tenths * u32::from(self.erythema + self.induration + self.desquamation)
            * u32::from(self.area_score)
    }
}

#[derive(Deserialize, Serialize, PartialEq, Default)]
#[serde(deny_unknown_fields)]
struct PsoriasisVisit {
    head: PasiRegion,
    upper_limbs: PasiRegion,
    trunk: PasiRegion,
    lower_limbs: PasiRegion,
    #[serde(default)]
    psa_tender_joints_68: Option<u8>,
    #[serde(default)]
    psa_swollen_joints_66: Option<u8>,
    #[serde(default)]
    enthesitis_sites_lei: Option<u8>,
    #[serde(default)]
    dactylitis_digits: Option<u8>,
    #[serde(default)]
    nail_dystrophy: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PsoriasisForecastParams {
    #[serde(default = "default_psa_weeks")]
    forecast_weeks: f64,
    /// `"none"` | `"topical"` | `"tnf_inhibitor"` | `"il17_inhibitor"` | `"il23_inhibitor"`
    #[serde(default = "default_none_str")]
    biologic_class: String,
    #[serde(default = "default_adherence")]
    adherence_01: f64,
}

fn default_psa_weeks() -> f64 {
    16.0
}
fn default_none_str() -> String {
    "none".into()
}
fn default_adherence() -> f64 {
    1.0
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PsoriasisRequest {
    disease: String,
    subject: String,
    person_id: String,
    as_of_us: i64,
    visits: Vec<Record<PsoriasisVisit>>,
    #[serde(default)]
    forecast: Option<PsoriasisForecastParams>,
}

fn evaluate_psoriasis_psa_json(raw: &str) -> Result<Value, String> {
    let q: PsoriasisRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid psoriasis/PsA JSON: {e}"))?;
    if q.disease != "psoriasis_psa" {
        return Err("expected disease == 'psoriasis_psa'".into());
    }
    validate_subject(&q.subject)?;
    let mut registry = RecordIds::new(&q.person_id, q.as_of_us)?;
    let mut visits = registry.stream(q.visits)?;
    for r in &visits {
        r.data.head.validate("head")?;
        r.data.upper_limbs.validate("upper_limbs")?;
        r.data.trunk.validate("trunk")?;
        r.data.lower_limbs.validate("lower_limbs")?;
        if r.data.psa_tender_joints_68.is_some_and(|x| x > 68)
            || r.data.psa_swollen_joints_66.is_some_and(|x| x > 66)
            || r.data.enthesitis_sites_lei.is_some_and(|x| x > 6)
            || r.data.dactylitis_digits.is_some_and(|x| x > 20)
        {
            return Err("invalid PsA joint/enthesitis/dactylitis count".into());
        }
    }
    visits.retain(|r| r.available(q.as_of_us));

    if visits.is_empty() {
        return Ok(json!({"schema":"psoriasis_pasi_psa_v1","disease":q.disease,"subject":q.subject,
            "person_id":q.person_id,"as_of_us":q.as_of_us,"available":false,
            "reason":"no_observable_visits","visits":[],"latest_pasi":null,
            "biologic_response_forecast":null}));
    }
    let mut baseline_pasi: Option<u32> = None;
    let mut latest_pasi = 0.0_f64;
    let mut latest_psa_joints = 0u32;
    let mut latest_enthesitis = 0u32;
    let mut reports = Vec::new();
    for r in &visits {
        let tenths = r.data.head.tenths(1) + r.data.upper_limbs.tenths(2)
            + r.data.trunk.tenths(3) + r.data.lower_limbs.tenths(4);
        let pasi_r = f64::from(tenths) / 10.0;
        let b0 = *baseline_pasi.get_or_insert(tenths);
        latest_pasi = pasi_r;
        let tj = r.data.psa_tender_joints_68.unwrap_or(0) as u32;
        let sj = r.data.psa_swollen_joints_66.unwrap_or(0) as u32;
        let ent = r.data.enthesitis_sites_lei.unwrap_or(0) as u32;
        latest_psa_joints = tj + sj;
        latest_enthesitis = ent;
        let pct_red = (b0 > 0).then(|| {
            ((1.0 - f64::from(tenths) / f64::from(b0)) * 1000.0).round() / 10.0
        });
        let severity = if pasi_r < 5.0 {
            "mild"
        } else if pasi_r < 10.0 {
            "moderate"
        } else {
            "severe"
        };
        reports.push(json!({
            "id": r.id,
            "at_us": r.at_us,
            "pasi": pasi_r,
            "severity": severity,
            "pasi_pct_reduction_from_baseline": pct_red,
            "pasi75_achieved": b0 > 0 && tenths * 4 <= b0,
            "pasi90_achieved": b0 > 0 && tenths * 10 <= b0,
            "pasi100_achieved": b0 > 0 && tenths == 0,
            "psa_coupled": {
                "tender_joints_68": r.data.psa_tender_joints_68,
                "swollen_joints_66": r.data.psa_swollen_joints_66,
                "enthesitis_sites_lei": r.data.enthesitis_sites_lei,
                "dactylitis_digits": r.data.dactylitis_digits,
                "nail_dystrophy": r.data.nail_dystrophy,
                "psa_active": tj + sj > 0 || ent > 0 || r.data.dactylitis_digits.unwrap_or(0) > 0,
            }
        }));
    }

    let forecast_val = if let Some(fp) = q.forecast {
        if !fp.forecast_weeks.is_finite()
            || !(1.0..=156.0).contains(&fp.forecast_weeks)
            || !fp.adherence_01.is_finite()
            || !(0.0..=1.0).contains(&fp.adherence_01)
        {
            return Err("invalid psoriasis/PsA forecast parameters".into());
        }
        let (max_pasi_drop, max_psa_drop, tau_w) = match fp.biologic_class.as_str() {
            "none" => (0.05, 0.04, 12.0),
            "topical" => (0.42, 0.05, 8.0),
            "tnf_inhibitor" => (0.76, 0.62, 7.5),
            "il17_inhibitor" => (0.91, 0.70, 4.5), // Langley 2014 NEJM ERASURE/FIXTURE PMID 25007392
            "il23_inhibitor" => (0.92, 0.64, 6.0),
            other => {
                return Err(format!(
                    "unsupported biologic_class '{other}' (expected none, topical, tnf_inhibitor, il17_inhibitor, or il23_inhibitor)"
                ))
            }
        };
        let frac = 1.0 - (-fp.forecast_weeks / tau_w).exp();
        let eff_drop = (max_pasi_drop * fp.adherence_01 * frac).clamp(0.0, 0.98);
        let proj_pasi = latest_pasi * (1.0 - eff_drop);
        let baseline = f64::from(baseline_pasi.unwrap_or(0)) / 10.0;
        let proj_pct_red = (baseline > 0.0).then(|| {
            ((1.0 - proj_pasi / baseline) * 10000.0).round() / 100.0
        });
        let psa_drop = (max_psa_drop * fp.adherence_01 * frac).clamp(0.0, 0.95);
        let proj_psa_joints = ((latest_psa_joints as f64) * (1.0 - psa_drop) * 10.0).round() / 10.0;
        let proj_enthesitis = ((latest_enthesitis as f64) * (1.0 - psa_drop) * 10.0).round() / 10.0;
        json!({
            "evidence_tier": "illustrative_mechanistic_forecast",
            "biologic_class": fp.biologic_class,
            "forecast_weeks": fp.forecast_weeks,
            "adherence_01": fp.adherence_01,
            "projected_pasi": (proj_pasi * 100.0).round() / 100.0,
            "projected_pasi_reduction_pct": proj_pct_red,
            "projected_pasi75": baseline > 0.0 && proj_pasi <= baseline / 4.0,
            "projected_pasi90": baseline > 0.0 && proj_pasi <= baseline / 10.0,
            "projected_pasi100": baseline > 0.0 && proj_pasi == 0.0,
            "projected_psa_active_joints": proj_psa_joints,
            "projected_enthesitis_sites": proj_enthesitis,
            "note": "Published PASI 0-72 scoring is exact; biologic kinetic curves are illustrative mechanistic responses informed by phase-3 trial class benchmarks.",
        })
    } else {
        json!({ "available": false, "reason": "no_forecast_params_supplied" })
    };

    Ok(json!({
        "schema": "psoriasis_pasi_psa_v1",
        "disease": "psoriasis_psa",
        "subject": q.subject,
        "person_id": q.person_id,
        "as_of_us": q.as_of_us,
        "evidence_tier": "published_clinical_scoring_criteria",
        "visits": reports,
        "latest_pasi": latest_pasi,
        "biologic_response_forecast": forecast_val,
        "pmids": ["357213", "16871531", "25007392"],
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn normalized_without_floats() {
        for (x, scale, want) in [("4", 10, 40000), ("4", 100, 4000), ("27.999", 100, 27999)] {
            assert_eq!(
                Global {
                    raw_decimal: x.into(),
                    scale
                }
                .units()
                .unwrap(),
                want
            );
        }
        assert_eq!(classify(28000), "remission");
        assert_eq!(classify(220001), "high");
    }
    #[test]
    fn bilateral_targets() {
        for subject in ["female_ref", "male_ref"] {
            let m = joint_map_json(&json!({"subject":subject}).to_string()).unwrap();
            let rows = m["joints"].as_array().unwrap();
            assert_eq!(rows.len(), 28);
            assert_eq!(rows.iter().filter(|r| !r["mesh_id"].is_null()).count(), 2);
        }
    }

    #[test]
    fn sle_sledai2k_sdi_and_psoriasis_pasi_biologic_models() {
        let sle = evaluate_json(
            &json!({
                "disease": "sle",
                "subject": "female_ref",
                "person_id": "sle_1",
                "as_of_us": 180 * US_PER_DAY,
                "visits": [
                    { "id": "v1", "at_us": 0, "data": { "rash": true, "arthritis": true, "low_complement": true } },
                    { "id": "v2", "at_us": 90 * US_PER_DAY, "data": { "confirmed_active_lupus_nephritis": true, "proteinuria": true, "urinary_casts": true, "low_complement": true, "increased_dna_binding": true, "arthritis": true, "rash": true, "thrombocytopenia": true } }
                ],
                "forecast": { "forecast_years": 5.0, "baseline_sdi": 0, "prednisone_mg_day": 15.0, "immunosuppression_control_01": 0.1, "hydroxychloroquine_active": false }
            })
            .to_string(),
        )
        .unwrap();
        assert_eq!(sle["summary"]["latest_sledai_2k"], 19);
        assert_eq!(sle["visits"][1]["score"]["active_lupus_nephritis"], true);
        assert_eq!(sle["visits"][1]["flare_status"], "severe_flare");
        let sdi_uncontrolled = sle["sdi_damage_forecast"]["projected_sdi"].as_f64().unwrap();
        assert!(sdi_uncontrolled > 3.0);

        let psa = evaluate_json(
            &json!({
                "disease": "psoriasis_psa",
                "subject": "male_ref",
                "person_id": "psa_1",
                "as_of_us": 10 * US_PER_DAY,
                "visits": [{
                    "id": "p1",
                    "at_us": 0,
                    "data": {
                        "head": { "erythema": 2, "induration": 2, "desquamation": 2, "area_score": 2 },
                        "upper_limbs": { "erythema": 3, "induration": 3, "desquamation": 2, "area_score": 3 },
                        "trunk": { "erythema": 3, "induration": 3, "desquamation": 3, "area_score": 4 },
                        "lower_limbs": { "erythema": 3, "induration": 2, "desquamation": 2, "area_score": 4 },
                        "psa_tender_joints_68": 8,
                        "psa_swollen_joints_66": 4,
                        "enthesitis_sites_lei": 3
                    }
                }],
                "forecast": { "forecast_weeks": 16.0, "biologic_class": "il17_inhibitor", "adherence_01": 1.0 }
            })
            .to_string(),
        )
        .unwrap();
        // Exact PASI: 0.1*6*2 + 0.2*8*3 + 0.3*9*4 + 0.4*7*4 = 1.2 + 4.8 + 10.8 + 11.2 = 28.0
        assert!((psa["latest_pasi"].as_f64().unwrap() - 28.0).abs() < 1e-6);
        assert_eq!(psa["biologic_response_forecast"]["projected_pasi75"], true);
        assert!(psa["biologic_response_forecast"]["projected_pasi"].as_f64().unwrap() < 4.0);
    }
}
