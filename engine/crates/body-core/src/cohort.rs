//! Deterministic pure-Rust Virtual Patient Cohort Engine (Halton low-discrepancy sampling, zero RNG crates).
//!
//! Evaluates `N = 10..=500` (default `200`) virtual patients across biological variability in sex,
//! age, BMI, baseline eGFR, CYP2D6 phenotype (~7% PM, 30% IM, 58% EM, 5% UM; Zanger & Schwab 2013
//! PMID 23333322), CYP3A4 activity, smoking pack-years, and tumour hypoxia — outputting exact
//! `p05 / p25 / median / p75 / p95 / mean` prediction bands and toxicity incidence rates.
//!
//! Scope: Illustrative mechanistic population variability engine grounded in first-principles
//! physiology and pharmacogenomics — NOT clinical trial prediction or patient-specific prognosis.

use crate::gi_transit;
use crate::living_body::{
    build_stochastic_context, evaluate_cohort_patient, prepare_cohort_sex, LivingBodyRequest,
    PreparedCohortSex,
};
use crate::pk_barrier::{PharmacogenomicsInput, PK_BARRIER_PMIDS};
use crate::research::ResearchEngine;
use crate::stochastic_biology;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

const PRIMES: [u64; 11] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31];

fn default_n_patients() -> usize {
    200
}
fn default_seed() -> u64 {
    42
}
fn default_age_mean() -> f64 {
    55.0
}
fn default_age_sd() -> f64 {
    12.0
}
fn default_smoking_sd() -> f64 {
    8.0
}

fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum PgxSamplingMode {
    LegacySampled,
    FixedProfile,
    KeyedProfiles,
}

#[derive(Debug, Clone, Deserialize)]
pub struct CohortRequest {
    #[serde(flatten)]
    pub base: LivingBodyRequest,
    #[serde(default = "default_n_patients")]
    pub n_patients: usize,
    #[serde(default = "default_seed")]
    pub seed: u64,
    #[serde(default = "default_age_mean")]
    pub age_mean: f64,
    #[serde(default = "default_age_sd")]
    pub age_sd: f64,
    #[serde(default = "default_smoking_sd")]
    pub smoking_pack_years_sd: f64,
    /// Wave C Table 3 mutually exclusive PGx sampling modes (`None` / `legacy_sampled` preserves
    /// 100% byte-identical legacy Halton PGx draws; `fixed_profile` bypasses ALL PGx resampling
    /// including CYP3A4; `keyed_profiles` resolves once per patient from `keyed_pgx_profiles`).
    #[serde(default)]
    pub pgx_sampling_mode: Option<PgxSamplingMode>,
    #[serde(default)]
    pub keyed_pgx_profiles: Option<Vec<PharmacogenomicsInput>>,
}

pub(crate) fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

fn seed_shift(seed: u64, dim: usize) -> f64 {
    let h = splitmix64(seed.wrapping_add((dim as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
    ((h >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

fn halton(mut index: u64, base: u64) -> f64 {
    let mut f = 1.0_f64;
    let mut r = 0.0_f64;
    let b = base as f64;
    while index > 0 {
        f /= b;
        r += f * ((index % base) as f64);
        index /= base;
    }
    r
}

fn scrambled_halton(index: usize, dim: usize, shifts: &[f64; 11]) -> f64 {
    let u = halton((index as u64) + 1, PRIMES[dim]) + shifts[dim];
    let wrapped = u - u.floor();
    wrapped.clamp(1e-7, 1.0 - 1e-7)
}

// A tagged adult physiology design, independent of the legacy PGx and
// lifespan samplers. The joint residual matrix is an illustrative prior,
// not an empirical estimate or a clinical prediction. Ordering is age,
// stature, BMI, cardiac index, indexed filtration, liver volume, hepatic
// flow share and albumin. Size and ageing trends are applied separately.
const DIM: usize = 8;
type Matrix = [[f64; DIM]; DIM];
const LATENT: Matrix = [
    [1., -0.08, 0.06, -0.10, -0.12, -0.04, -0.08, -0.08],
    [-0.08, 1., -0.10, 0.10, 0.06, 0.10, 0.00, 0.03],
    [0.06, -0.10, 1., -0.10, 0.03, 0.12, -0.05, -0.08],
    [-0.10, 0.10, -0.10, 1., 0.28, 0.10, -0.14, 0.05],
    [-0.12, 0.06, 0.03, 0.28, 1., 0.05, 0.02, 0.14],
    [-0.04, 0.10, 0.12, 0.10, 0.05, 1., 0.34, 0.06],
    [-0.08, 0.00, -0.05, -0.14, 0.02, 0.34, 1., 0.05],
    [-0.08, 0.03, -0.08, 0.05, 0.14, 0.06, 0.05, 1.],
];

fn cholesky(r: &Matrix) -> Result<Matrix, String> {
    let mut l = [[0.; DIM]; DIM];
    for i in 0..DIM {
        for j in 0..=i {
            let mut x = r[i][j];
            for k in 0..j {
                x -= l[i][k] * l[j][k];
            }
            if !x.is_finite() || r[i][j] != r[j][i] || (i == j && x <= 0.) {
                return Err("invalid copula correlation matrix".into());
            }
            l[i][j] = if i == j { x.sqrt() } else { x / l[j][j] };
        }
    }
    Ok(l)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct AdultCopula {
    subject: String,
    n_patients: usize,
    seed: u64,
    age_min_years: f64,
    age_max_years: f64,
}

#[derive(Serialize)]
struct AdultDraw {
    draw_index: usize,
    age_years: f64,
    height_cm: f64,
    bmi: f64,
    weight_kg: f64,
    lean_mass_kg: f64,
    bsa_m2: f64,
    cardiac_output_l_min: f64,
    gfr_ml_min: f64,
    gfr_indexed_ml_min_1_73m2: f64,
    liver_mass_kg: f64,
    hepatic_flow_l_min: f64,
    albumin_g_dl: f64,
}

impl AdultDraw {
    fn endpoints(&self) -> [f64; DIM] {
        [
            self.age_years,
            self.bmi,
            self.bsa_m2,
            self.cardiac_output_l_min,
            self.gfr_ml_min,
            self.liver_mass_kg,
            self.hepatic_flow_l_min,
            self.albumin_g_dl,
        ]
    }
}

impl AdultCopula {
    fn sample(&self) -> Result<Vec<AdultDraw>, String> {
        if !matches!(self.subject.as_str(), "female_ref" | "male_ref")
            || !(10..=4096).contains(&self.n_patients)
            || !(18.0..=85.0).contains(&self.age_min_years)
            || !(self.age_min_years..=85.0).contains(&self.age_max_years)
        {
            return Err("adult_copula requires an adult reference, 10–4096 draws and ordered ages within 18–85".into());
        }
        let male = self.subject == "male_ref";
        let l = cholesky(&LATENT)?;
        let shifts = std::array::from_fn(|i| seed_shift(self.seed, 32 + i));
        let mut rows = Vec::with_capacity(self.n_patients);
        for i in 0..self.n_patients {
            // The same row prefix and normal variates pair sexes and strata.
            // Condition the first latent coordinate on the requested range
            // of the uniform adult age marginal, including a single-age panel.
            let age = self.age_min_years
                + (self.age_max_years - self.age_min_years) * scrambled_halton(i, 0, &shifts);
            let mut z = [0.; DIM];
            z[0] = norm_icdf((age - 18.) / 67.);
            for (j, x) in z.iter_mut().enumerate().skip(1) {
                *x = norm_icdf(scrambled_halton(i, j, &shifts));
            }
            let normal: [f64; DIM] = std::array::from_fn(|j| (0..=j).map(|k| l[j][k] * z[k]).sum());
            // Smooth bounded residuals avoid atoms at clipping limits.
            let residual = |j: usize| 3. * (normal[j] / 3.).tanh();
            let excess = (age - 35.).max(0.);
            let height =
                (if male { 175.5 } else { 162. }) + 6.8 * residual(1) - 0.07 * (age - 50.).max(0.);
            let bmi = (if male { 26.8 } else { 26. }) * (0.18 * residual(2)).exp();
            let weight = bmi * (height * 0.01).powi(2);
            // Mosteller (PMID 3657876), Janmahasatian (PMID 16176118).
            let bsa = (height * weight / 3600.).sqrt();
            let lean = 9270. * weight
                / if male {
                    6680. + 216. * bmi
                } else {
                    8780. + 244. * bmi
                };
            let index = (2.85 - 0.011 * excess) * (0.115 * residual(3)).exp();
            let co = index * bsa;
            // UK measured GFR age slopes (PMID 30466393), converted to
            // absolute filtration using this person's actual surface area.
            let indexed =
                (100. - excess * if male { 0.66 } else { 0.77 }) * (0.125 * residual(4)).exp();
            // Vauthey adult CT volume (PMID 11910568); assume 1.05 kg/L.
            let liver = (1.26728 * bsa - 0.79441)
                * 1.05
                * (1. - 0.003 * excess)
                * (0.15 * residual(5)).exp();
            let share = (0.275 - 0.0007 * excess) * (0.105 * residual(6)).exp();
            rows.push(AdultDraw {
                draw_index: i,
                age_years: age,
                height_cm: height,
                bmi,
                weight_kg: weight,
                lean_mass_kg: lean,
                bsa_m2: bsa,
                cardiac_output_l_min: co,
                gfr_ml_min: indexed * bsa / 1.73,
                gfr_indexed_ml_min_1_73m2: indexed,
                liver_mass_kg: liver,
                hepatic_flow_l_min: co * share,
                albumin_g_dl: 4.4 - 0.006 * excess + 0.21 * residual(7),
            });
        }
        Ok(rows)
    }

    fn run(&self) -> Result<Value, String> {
        let rows = self.sample()?;
        let (mut mean, mut cross) = ([0.; DIM], [[0.; DIM]; DIM]);
        // Welford covariance, without sorting away patient identity.
        for (n, row) in rows.iter().enumerate() {
            let x = row.endpoints();
            for i in 0..DIM {
                let delta = x[i] - mean[i];
                mean[i] += delta / (n + 1) as f64;
                for j in 0..=i {
                    cross[i][j] += delta * (x[j] - mean[j]);
                }
            }
        }
        let corr: [[Option<f64>; DIM]; DIM] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let denom = (cross[i][i] * cross[j][j]).sqrt();
                // Correlation with a constant (e.g. a fixed age) is undefined.
                (denom > 0.).then(|| (cross[i.max(j)][i.min(j)] / denom).clamp(-1., 1.))
            })
        });
        Ok(json!({
            "schema":"kc_adult_copula_v1", "subject":self.subject, "seed":self.seed,
            "n_patients":self.n_patients, "sampling_method":"scrambled_halton_gaussian_copula",
            "scope":"Illustrative cross-sectional physiology. The latent residuals are model assumptions.",
            "columns":["age_years","bmi","bsa_m2","cardiac_output_l_min","gfr_ml_min",
                "liver_mass_kg","hepatic_flow_l_min","albumin_g_dl"],
            "mean":mean,"correlation":corr,"draws":rows
        }))
    }
}

/// Rational approximation to the standard normal inverse CDF (Peter J. Acklam, relative error < 1.15e-9).
pub(crate) fn norm_icdf(p_in: f64) -> f64 {
    let p = p_in.clamp(1e-7, 1.0 - 1e-7);
    const A: [f64; 6] = [
        -3.969683028665376e+01,
        2.209460984245205e+02,
        -2.759285104469687e+02,
        1.383577518672690e+02,
        -3.066479806614716e+01,
        2.506628277459239e+00,
    ];
    const B: [f64; 5] = [
        -5.447609879822406e+01,
        1.615858368580409e+02,
        -1.556989798598866e+02,
        6.680131188771972e+01,
        -1.328068155288572e+01,
    ];
    const C: [f64; 6] = [
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e+00,
        -2.549732539343734e+00,
        4.374664141464968e+00,
        2.938163982698783e+00,
    ];
    const D: [f64; 4] = [
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e+00,
        3.754408661907416e+00,
    ];
    let p_low = 0.02425;
    let p_high = 1.0 - p_low;
    if p < p_low {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= p_high {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    }
}

pub(crate) fn quantile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let pos = q.clamp(0.0, 1.0) * ((sorted.len() - 1) as f64);
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    let w = pos - (lo as f64);
    sorted[lo] * (1.0 - w) + sorted[hi] * w
}

fn summarize_band(values: &mut [f64], four_dec: bool) -> Value {
    values.sort_by(|a, b| a.total_cmp(b));
    let mean = if values.is_empty() {
        0.0
    } else {
        values.iter().sum::<f64>() / (values.len() as f64)
    };
    let r = if four_dec { round4 } else { round3 };
    json!({
        "p05": r(quantile(values, 0.05)),
        "p25": r(quantile(values, 0.25)),
        "median": r(quantile(values, 0.50)),
        "p75": r(quantile(values, 0.75)),
        "p95": r(quantile(values, 0.95)),
        "mean": r(mean),
    })
}

/// Check required fields before legacy EM defaults erase missingness. Older keyed
/// arrays use stable row positions. Named arrays are canonicalised before Halton
/// assignment so that a change of input order cannot swap host phenotypes.
fn prepare_profile_rows(request: &mut Value) -> Result<Option<Vec<String>>, String> {
    let keyed = match request["pgx_sampling_mode"].as_str() {
        Some("fixed_profile") => false,
        Some("keyed_profiles") => true,
        _ => return Ok(None),
    };
    let mut required = std::collections::BTreeSet::new();
    if let Some(drugs) = request["drugs"].as_array() {
        for drug in drugs {
            if drug["dose_scale"].as_f64() == Some(0.0) {
                continue;
            }
            let id = drug["id"].as_str().unwrap_or_default();
            if id == "warfarin" {
                required.insert("vkorc1_sensitivity");
            }
            if let Some(bp) = crate::pk_barrier::lookup_drug_biophysics(id) {
                match bp.cyp_pathway {
                    "CYP2D6" => {
                        required.insert("cyp2d6");
                    }
                    "CYP2C19" => {
                        required.insert("cyp2c19_phenotype");
                    }
                    "CYP2C9" => {
                        required.insert("cyp2c9_phenotype");
                    }
                    "CYP3A4" => {
                        required.insert("cyp3a4_activity");
                    }
                    _ => {}
                }
            }
        }
    }
    let check = |row: &Value| -> Result<(), String> {
        let fields = row.as_object().ok_or("expected explicit PGx fields")?;
        if !fields.keys().any(|k| {
            matches!(
                k.as_str(),
                "cyp2d6"
                    | "cyp2c19_phenotype"
                    | "cyp2c9_phenotype"
                    | "vkorc1_sensitivity"
                    | "cyp3a4_activity"
                    | "slco1b1_activity" | "cyp1a2_activity"
            )
        }) || required.iter().any(|k| !fields.contains_key(*k))
            || fields
                .values()
                .any(|v| v.is_null() || v.as_str().is_some_and(|s| s.trim().is_empty()))
        {
            return Err("missing or empty drug-specific PGx input".into());
        }
        if let Some(v) = fields.get("cyp3a4_activity") {
            if !v.as_f64().is_some_and(|x| (0.20..=2.50).contains(&x)) {
                return Err("cyp3a4_activity must be within 0.20..=2.50".into());
            }
        }
        Ok(())
    };
    if !keyed {
        check(&request["pharmacogenomics"])?;
        return Ok(None);
    }
    if request.get("pharmacogenomics").is_some() {
        return Err("keyed_profiles cannot be combined with a fixed profile".into());
    }
    let rows = request["keyed_pgx_profiles"]
        .as_array_mut()
        .ok_or("keyed_profiles requires profile array")?;
    for r in rows.iter() {
        check(r)?;
    }
    if !rows.iter().any(|r| r.get("person_id").is_some()) {
        return Ok(None);
    }
    // Keep the identity and its phenotype together through canonical ordering.
    // Only person_id belongs to the cohort envelope. Every other field must
    // still pass strict PharmacogenomicsInput deserialization.
    rows.sort_by(|a, b| a["person_id"].as_str().cmp(&b["person_id"].as_str()));
    let mut ids = Vec::with_capacity(rows.len());
    for row in rows.iter_mut() {
        let Some(Value::String(id)) = row.as_object_mut().and_then(|m| m.remove("person_id")) else {
            return Err("missing keyed person_id".into());
        };
        if id.trim().is_empty() || ids.last() == Some(&id) {
            return Err("empty or duplicate keyed person_id".into());
        }
        ids.push(id);
    }
    Ok(Some(ids))
}

const COHORT_WRAPPER_KEYS: &[&str] = &["base_request", "base"];
const COHORT_CONTROL_KEYS: &[&str] = &[
    "n_patients",
    "seed",
    "age_mean",
    "age_sd",
    "smoking_pack_years_sd",
    "pgx_sampling_mode",
    "keyed_pgx_profiles",
    "population_lifespan",
    "population_lifespan_mode",
];
const MODE_ROUTING_KEYS: &[&str] = &[
    "adult_copula",
    "adult_pk",
    "experiment",
    "population_lifespan",
    "population_lifespan_mode",
];
const UNKNOWN_ROUTING_KEYS: &[&str] = &[
    "base_req",
    "cohort_request",
    "request",
    "cohort",
    "mode",
    "copula",
    "lifespan",
    "population",
    "patients",
];

/// Normalize optional `base_request` or `base` nested host envelopes into the canonical flat
/// cohort object before downstream validation and deserialization.
///
/// Supports equivalent flat and nested (`base_request` / `base`) cohort forms while rejecting
/// simultaneous wrappers, non-object wrappers, mixed flat+nested host fields, misplaced cohort
/// or mode-routing keys inside the wrapper, and unknown cohort routing keys.
fn unpack_cohort_base_wrapper(v: &mut Value) -> Result<(), String> {
    let obj = v
        .as_object_mut()
        .ok_or_else(|| "invalid living_body_cohort JSON: expected object".to_string())?;
    for key in UNKNOWN_ROUTING_KEYS {
        if obj.contains_key(*key) {
            return Err(format!("unknown cohort routing field '{key}'"));
        }
    }
    let has_base_request = obj.contains_key("base_request");
    let has_base = obj.contains_key("base");
    if has_base_request && has_base {
        return Err(
            "conflicting cohort request wrappers: specify at most one of 'base_request' or 'base'"
                .into(),
        );
    }
    let wrapper_key = if has_base_request {
        "base_request"
    } else if has_base {
        "base"
    } else {
        return Ok(());
    };
    let raw_inner = obj
        .remove(wrapper_key)
        .expect("checked wrapper key must exist");
    let inner = match raw_inner {
        Value::Object(map) => map,
        _ => return Err(format!("invalid {wrapper_key}: expected JSON object")),
    };
    for key in obj.keys() {
        if !COHORT_CONTROL_KEYS.contains(&key.as_str()) {
            return Err(format!(
                "conflicting mixed cohort request: top-level field '{key}' cannot be combined with '{wrapper_key}' (place host fields exclusively inside '{wrapper_key}' or use flat form)"
            ));
        }
    }
    for key in inner.keys() {
        if COHORT_WRAPPER_KEYS.contains(&key.as_str())
            || COHORT_CONTROL_KEYS.contains(&key.as_str())
            || MODE_ROUTING_KEYS.contains(&key.as_str())
            || UNKNOWN_ROUTING_KEYS.contains(&key.as_str())
        {
            return Err(format!(
                "unexpected cohort or routing field '{key}' inside '{wrapper_key}'"
            ));
        }
    }
    for (k, val) in inner {
        obj.insert(k, val);
    }
    Ok(())
}

/// Run a deterministic virtual patient cohort (`N = 10..=500`, default `200`) and return percentile bands.
/// When `population_lifespan` or `population_lifespan_mode: true` is supplied, dispatches directly
/// to the competing-causes-of-death population lifespan engine (`N = 10..=10_000`).
pub fn run_cohort_json(eng: &ResearchEngine, raw: &str) -> Result<Value, String> {
    let mut v: Value =
        serde_json::from_str(raw).map_err(|e| format!("invalid living_body_cohort JSON: {e}"))?;
    if !v.is_object() {
        return Err("invalid living_body_cohort JSON: expected object".into());
    }
    // Parse the original text again into strict tagged requests so duplicate
    // fields or a mix of modes cannot silently fall through to legacy cohorts.
    if v.get("adult_copula").is_some() {
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Design {
            adult_copula: AdultCopula,
        }
        let q: Design = serde_json::from_str(raw).map_err(|e| e.to_string())?;
        return q.adult_copula.run();
    }
    if v.get("experiment").is_some() {
        return crate::experiment::dispatch(eng, raw);
    }
    if v.get("adult_pk").is_some() {
        #[derive(serde::Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Adult {
            adult_pk: crate::pk_barrier::adult_pk::Panel,
        }
        let q: Adult = serde_json::from_str(raw).map_err(|e| e.to_string())?;
        return crate::pk_barrier::adult_pk::run(&q.adult_pk);
    }
    if let Some(obj) = v.as_object() {
        let mode_flag = match obj.get("population_lifespan_mode") {
            None | Some(Value::Null) => false,
            Some(Value::Bool(b)) => *b,
            Some(_) => {
                return Err("invalid population_lifespan_mode field: expected boolean".into());
            }
        };
        let sub_enabled = match obj.get("population_lifespan") {
            None | Some(Value::Null) => false,
            Some(Value::Bool(b)) => *b,
            Some(Value::Object(m)) => match m.get("enabled") {
                None => true,
                Some(Value::Bool(b)) => *b,
                Some(_) => {
                    return Err("invalid population_lifespan.enabled: expected boolean".into());
                }
            },
            Some(_) => {
                return Err(
                    "invalid population_lifespan field: expected object, boolean, or null".into(),
                );
            }
        };
        if mode_flag || sub_enabled {
            return crate::population_lifespan::run_population_lifespan_json(&v);
        }
    }
    unpack_cohort_base_wrapper(&mut v)?;
    // The router already validated these flags and consumed enabled modes.
    // Disabled envelope fields do not belong to the flattened patient.
    if let Some(obj) = v.as_object_mut() {
        obj.remove("population_lifespan_mode");
        obj.remove("population_lifespan");
    }
    // LivingBodyRequest permits extension fields. Reject misplaced age
    // constraints rather than falling back to a different adult design.
    for field in ["age", "age_years", "baseline_age_years", "age_min", "age_max",
                  "age_min_years", "age_max_years"] {
        if v.get(field).is_some() {
            return Err(format!("unexpected {field}: use age_mean/age_sd or adult_copula age bounds"));
        }
    }
    if let Some(age) = v.pointer("/ageing_senescence/baseline_age_years") {
        if !age.as_f64().is_some_and(|a| (18.0..=85.0).contains(&a)) {
            return Err("cohort baseline_age_years must be within 18..=85".into());
        }
    }
    // Default cohort subject mode to mixed-sex "both" if omitted by caller
    if let Some(obj) = v.as_object_mut() {
        if !obj.contains_key("subject") {
            obj.insert("subject".into(), json!("both"));
        }
    }
    if !v["genetic_profile"].is_null() {
        return Err("single-person genetic_profile cannot be resampled; use keyed_profiles or fixed_profile".into());
    }
    let person_ids = prepare_profile_rows(&mut v)?;
    let mut req: CohortRequest =
        serde_json::from_value(v.clone()).map_err(|e| format!("invalid living_body_cohort fields: {e}"))?;
    crate::living_body::check_pm25_residence_conflict(&req.base, &v)?;
    crate::living_body::normalize_request(&mut req.base)?;
    if req.base.daily_life.as_ref().is_some_and(|q| q.active()) {
        return Err("daily_life requires an individual living_body_step timeline".into());
    }
    if req.base.conservation_bus.is_some_and(|q| q.maintenance_intake.is_some()) {
        return Err("maintenance_intake requires an individual living_body_step ledger".into());
    }

    if !(10..=500).contains(&req.n_patients) {
        return Err("n_patients must be within 10..=500".into());
    }
    if !req.age_mean.is_finite() || !(18.0..=85.0).contains(&req.age_mean) {
        return Err("age_mean must be within 18..=85".into());
    }
    if !req.age_sd.is_finite() || !(0.0..=30.0).contains(&req.age_sd) {
        return Err("age_sd must be within 0..=30".into());
    }
    if !req.smoking_pack_years_sd.is_finite() || !(0.0..=40.0).contains(&req.smoking_pack_years_sd)
    {
        return Err("smoking_pack_years_sd must be within 0..=40".into());
    }

    let need_female = req.base.subject == "female_ref" || req.base.subject == "both";
    let need_male = req.base.subject == "male_ref" || req.base.subject == "both";
    let prep_f: Option<PreparedCohortSex> = if need_female {
        Some(prepare_cohort_sex(eng, &req.base, "female_ref")?)
    } else {
        None
    };
    let prep_m: Option<PreparedCohortSex> = if need_male {
        Some(prepare_cohort_sex(eng, &req.base, "male_ref")?)
    } else {
        None
    };

    let mut shifts = [0.0_f64; 11];
    for (dim, slot) in shifts.iter_mut().enumerate() {
        *slot = seed_shift(req.seed, dim);
    }

    let n = req.n_patients;
    let mut paired_exposures = Vec::new();
    let mut ages = Vec::with_capacity(n);
    let mut adult_boundary = false;
    let mut bmis = Vec::with_capacity(n);
    let mut systems = [0.0; 9];
    let mut pao2s = Vec::with_capacity(n);
    let mut sao2s = Vec::with_capacity(n);
    let mut dlcos = Vec::with_capacity(n);
    let mut epos = Vec::with_capacity(n);
    let mut hcts = Vec::with_capacity(n);
    let mut fev1s = Vec::with_capacity(n);
    let mut lvefs = Vec::with_capacity(n);
    let mut egfrs = Vec::with_capacity(n);
    let mut albumins = Vec::with_capacity(n);
    let mut liver_scars = Vec::with_capacity(n);
    let mut primary_aucs = Vec::with_capacity(n);
    let mut primary_occs = Vec::with_capacity(n);
    let mut primary_drug_id: Option<String> = None;

    let mut ad_atrophies: Vec<f64> = Vec::new();
    let mut pd_updrs: Vec<f64> = Vec::new();
    let mut qtc_vals: Vec<f64> = Vec::new();
    let mut ards_pfs: Vec<f64> = Vec::new();
    let mut anc_nadirs: Vec<f64> = Vec::new();
    let mut dka_phs: Vec<f64> = Vec::new();
    let mut burn_maps: Vec<f64> = Vec::new();
    let mut rhabdo_egfrs: Vec<f64> = Vec::new();
    let mut ddi_max_aucs: Vec<f64> = Vec::new();
    let mut ddi_major_count = 0usize;
    let mut trauma_maps: Vec<f64> = Vec::new();
    let mut trauma_icps: Vec<f64> = Vec::new();
    let mut trauma_cpps: Vec<f64> = Vec::new();
    let mut trauma_losses: Vec<f64> = Vec::new();
    let mut fracture_heals: Vec<f64> = Vec::new();
    let mut fracture_total = 0usize;
    let mut fracture_f = 0usize;
    let mut fracture_m = 0usize;
    let mut atls_counts = std::collections::BTreeMap::<String, usize>::new();
    let mut warfarin_inrs: Vec<f64> = Vec::new();
    let mut warfarin_supra_count = 0usize;
    let mut warfarin_sub_count = 0usize;
    let mut clop_folds: Vec<f64> = Vec::new();
    let mut clop_poor_count = 0usize;

    let mut female_count = 0usize;
    let mut male_count = 0usize;
    let mut cyp2d6_pm = 0usize;
    let mut cyp2d6_im = 0usize;
    let mut cyp2d6_em = 0usize;
    let mut cyp2d6_um = 0usize;
    let mut cyp2c19_pm = 0usize;
    let mut cyp2c19_im = 0usize;
    let mut cyp2c19_em = 0usize;
    let mut cyp2c19_rm = 0usize;
    let mut cyp2c19_um = 0usize;
    let mut cyp2c19_pooled_legacy = 0usize;
    let pgx_mode = req.pgx_sampling_mode.unwrap_or(PgxSamplingMode::LegacySampled);
    if pgx_mode == PgxSamplingMode::KeyedProfiles {
        let Some(ref list) = req.keyed_pgx_profiles else {
            return Err("pgx_sampling_mode 'keyed_profiles' requires keyed_pgx_profiles array".into());
        };
        if list.len() != n {
            return Err(format!(
                "keyed_pgx_profiles length ({}) must equal n_patients ({n})",
                list.len()
            ));
        }
    } else if req.keyed_pgx_profiles.is_some() {
        return Err("keyed_pgx_profiles is only valid when pgx_sampling_mode is 'keyed_profiles'".into());
    }
    let mut cyp2c9_pm = 0usize;
    let mut cyp2c9_im = 0usize;
    let mut cyp2c9_em = 0usize;
    let mut vkorc1_normal = 0usize;
    let mut vkorc1_inter = 0usize;
    let mut vkorc1_high = 0usize;
    let mut renal_tox_count = 0usize;
    let mut hepatic_tox_count = 0usize;
    let mut any_tox_count = 0usize;
    let mut bbb_excl_count = 0usize;

    let has_smoking =
        req.base.exposures.smoking_pack_years > 0.0 || req.base.exposures.active_smoker;

    // Optional GI transit inter-individual variability (strictly zero work & zero delta when omitted!)
    // Uses dedicated prime bases (37, 41, 43) on dims 11..13 so dims 0..10 stay 100% bit-identical.
    let gi_engaged = req.base.gi_transit.is_engaged();
    let gi_shifts: [f64; 3] = [
        seed_shift(req.seed, 11),
        seed_shift(req.seed, 12),
        seed_shift(req.seed, 13),
    ];
    let semaglutide_dose_scale = req
        .base
        .drugs
        .iter()
        .find(|d| d.id == "semaglutide")
        .map(|d| crate::living_body::effective_drug_scale_at(d, req.base.horizon_days))
        .unwrap_or(0.0);
    let ibs_d_active = req
        .base
        .microbiome_preset
        .as_deref()
        .map(|p| p.eq_ignore_ascii_case("ibs_d"))
        .unwrap_or(false);
    let gi_base_f = if gi_engaged {
        Some(gi_transit::evaluate_gi_transit(
            &req.base.gi_transit,
            false,
            semaglutide_dose_scale,
            ibs_d_active,
        ))
    } else {
        None
    };
    let gi_base_m = if gi_engaged {
        Some(gi_transit::evaluate_gi_transit(
            &req.base.gi_transit,
            true,
            semaglutide_dose_scale,
            ibs_d_active,
        ))
    } else {
        None
    };
    let mut gi_gastric_t50s = Vec::with_capacity(if gi_engaged { n } else { 0 });
    let mut gi_oral_fas = Vec::with_capacity(if gi_engaged { n } else { 0 });
    let mut gi_portal_folds = Vec::with_capacity(if gi_engaged { n } else { 0 });
    let mut gi_sb_hours = Vec::with_capacity(if gi_engaged { n } else { 0 });
    let mut gi_col_hours = Vec::with_capacity(if gi_engaged { n } else { 0 });

    // Optional per-patient seeded stochastic biology accumulators (strictly zero work & zero delta when None!)
    let stoch_base_seed = req.base.stochastic_seed;
    let mut st_primary_extinct_count = 0usize;
    let mut st_disease_free_count = 0usize;
    let mut st_viable_met_count = 0usize;
    let mut st_relapse_count = 0usize;
    let mut st_relapse_days: Vec<f64> = Vec::new();
    let mut st_met_count = 0usize;
    let mut st_plaque_count = 0usize;
    let mut st_tdp_count = 0usize;
    let mut st_vte_count = 0usize;
    let mut st_ms_flare_count = 0usize;
    let mut st_dom_clone_counts = std::collections::BTreeMap::<String, usize>::new();
    let mut st_efs_event_days: Vec<f64> = Vec::new();

    for i in 0..n {
        let u_sex = scrambled_halton(i, 0, &shifts);
        let is_male = match req.base.subject.as_str() {
            "female_ref" => false,
            "male_ref" => true,
            _ => u_sex >= 0.5,
        };
        if is_male {
            male_count += 1;
        } else {
            female_count += 1;
        }

        let z_age = norm_icdf(scrambled_halton(i, 1, &shifts));
        // Preserve the historical lower truncation for legacy designs
        // unless the caller explicitly requests a younger adult mean.
        let raw_age = req.age_mean + req.age_sd * z_age;
        let age = raw_age.clamp(req.age_mean.min(22.), 85.);
        adult_boundary |= raw_age > 85. || age < 22.;
        ages.push(age);

        let z_bmi = norm_icdf(scrambled_halton(i, 2, &shifts));
        let bmi = (26.5 + 4.5 * z_bmi).clamp(18.5, 44.0);
        bmis.push(bmi);

        let z_egfr = norm_icdf(scrambled_halton(i, 3, &shifts));
        let baseline_egfr_scale = if req.base.ageing_senescence.enabled {
            // Section A4.4: When whole-body ageing is enabled, replace ONLY the legacy .006/yr
            // term with measured-GFR ratio R(age_end) applied upstream in evaluate_cohort_patient,
            // preserving exact Halton residual scatter & all Halton dimensions!
            (0.14 * z_egfr).exp().clamp(0.55, 1.30)
        } else {
            let age_egfr_decline = (1.0 - 0.006 * (age - 40.0).max(0.0)).clamp(0.65, 1.05);
            (age_egfr_decline * (0.14 * z_egfr).exp()).clamp(0.55, 1.30)
        };

        let pgx = match pgx_mode {
            PgxSamplingMode::LegacySampled => {
                // CYP2D6 human reference frequencies (Zanger & Schwab 2013 PMID 23333322)
                let u_2d6 = scrambled_halton(i, 4, &shifts);
                let cyp2d6_str = if u_2d6 < 0.07 {
                    cyp2d6_pm += 1;
                    "PM"
                } else if u_2d6 < 0.37 {
                    cyp2d6_im += 1;
                    "IM"
                } else if u_2d6 < 0.95 {
                    cyp2d6_em += 1;
                    "EM"
                } else {
                    cyp2d6_um += 1;
                    "UM"
                };

                let z_3a4 = norm_icdf(scrambled_halton(i, 5, &shifts));
                let cyp3a4_activity = (0.28 * z_3a4).exp().clamp(0.40, 2.20);

                // CYP2C19 illustrative synthetic population prevalences (~3% PM, 26% IM, 42% EM, 29% pooled RM+UM
                // [*17 carrier] bucket; note CPIC Lee 2022 PMID 35034351 distinguishes rapid [RM] from ultrarapid [UM]
                // phenotypes rather than assigning 29% to UM alone; Mega 2009 PMID 19106084).
                let u_2c19 = scrambled_halton(i, 8, &shifts);
                let cyp2c19_str = if u_2c19 < 0.03 {
                    cyp2c19_pm += 1;
                    "PM"
                } else if u_2c19 < 0.29 {
                    cyp2c19_im += 1;
                    "IM"
                } else if u_2c19 < 0.71 {
                    cyp2c19_em += 1;
                    "EM"
                } else {
                    cyp2c19_um += 1;
                    cyp2c19_pooled_legacy += 1;
                    "UM"
                };

                // CYP2C9 (~3% PM, 22% IM, 75% EM) & VKORC1 (~16% high AA, 48% intermediate GA, 36% normal GG;
                // IWPC Klein 2009 PMID 19228618; CPIC Johnson 2017 PMID 28198005)
                let u_2c9 = scrambled_halton(i, 9, &shifts);
                let cyp2c9_str = if u_2c9 < 0.03 {
                    cyp2c9_pm += 1;
                    "PM"
                } else if u_2c9 < 0.25 {
                    cyp2c9_im += 1;
                    "IM"
                } else {
                    cyp2c9_em += 1;
                    "EM"
                };
                let u_vk = scrambled_halton(i, 10, &shifts);
                let vkorc1_str = if u_vk < 0.16 {
                    vkorc1_high += 1;
                    "high"
                } else if u_vk < 0.64 {
                    vkorc1_inter += 1;
                    "intermediate"
                } else {
                    vkorc1_normal += 1;
                    "normal"
                };

                PharmacogenomicsInput {
                    adult:req.base.pharmacogenomics.adult,
                    cyp2d6: cyp2d6_str.to_owned(),
                    cyp2d6_diplotype: None,
                    cyp3a4_activity,
                    cyp2c19_phenotype: cyp2c19_str.to_owned(),
                    cyp2c9_phenotype: cyp2c9_str.to_owned(),
                    vkorc1_sensitivity: vkorc1_str.to_owned(),
                    slco1b1_activity: req.base.pharmacogenomics.slco1b1_activity,
                    cyp1a2_activity: req.base.pharmacogenomics.cyp1a2_activity,
                }
            }
            PgxSamplingMode::FixedProfile | PgxSamplingMode::KeyedProfiles => {
                let src = if pgx_mode == PgxSamplingMode::KeyedProfiles {
                    &req.keyed_pgx_profiles.as_ref().unwrap()[i]
                } else {
                    &req.base.pharmacogenomics
                };
                // Validate fail-closed & tally distinct RM vs UM counts without touching non-PGx Halton dims!
                src.validate_probe_activity()?;
                let _ = src.cyp2d6_scale()?;
                src.metoprolol_scale()?;
                let (c19_disp, _, _) = src.cyp2c19_resolved()?;
                let _ = src.cyp2c9_scale()?;
                let _ = src.vkorc1_ic50_mult()?;
                match src.cyp2d6.trim().to_ascii_uppercase().as_str() {
                    "PM" => cyp2d6_pm += 1,
                    "IM" => cyp2d6_im += 1,
                    "UM" => cyp2d6_um += 1,
                    _ => cyp2d6_em += 1,
                }
                match c19_disp {
                    "PM" => cyp2c19_pm += 1,
                    "IM" => cyp2c19_im += 1,
                    "RM" => cyp2c19_rm += 1,
                    "UM" => cyp2c19_um += 1,
                    _ => cyp2c19_em += 1,
                }
                match src.cyp2c9_phenotype.trim().to_ascii_uppercase().as_str() {
                    "PM" => cyp2c9_pm += 1,
                    "IM" => cyp2c9_im += 1,
                    _ => cyp2c9_em += 1,
                }
                match src.vkorc1_sensitivity.trim().to_ascii_lowercase().as_str() {
                    "high" | "aa" => vkorc1_high += 1,
                    "intermediate" | "ga" | "ag" => vkorc1_inter += 1,
                    _ => vkorc1_normal += 1,
                }
                src.clone()
            }
        };

        let z_smk = norm_icdf(scrambled_halton(i, 6, &shifts));
        let smoking_py = if has_smoking {
            (req.base.exposures.smoking_pack_years + req.smoking_pack_years_sd * z_smk).max(0.0)
        } else {
            0.0
        };

        let z_hyp = norm_icdf(scrambled_halton(i, 7, &shifts));
        let tumour_hypoxia = (0.18 * z_hyp).exp().clamp(0.65, 1.65);

        let prep = if is_male {
            prep_m.as_ref().unwrap()
        } else {
            prep_f.as_ref().unwrap()
        };

        // Compute per-patient GI transit & oral absorption modifier BEFORE patient PK evaluation
        // so individual oral drug exposure, occupancy, warfarin INR & clopidogrel activation couple live!
        let mut pt_gi_fa = 1.0_f64;
        if gi_engaged {
            // Human SmartPill inter-individual transit variability (Wang 2015 PMID 26223837):
            // gastric t50 CV ~25%, small-bowel transit CV ~20%, colonic transit CV ~30%.
            let u_ge = (halton((i as u64) + 1, 37) + gi_shifts[0]).fract().clamp(1e-7, 1.0 - 1e-7);
            let u_sb = (halton((i as u64) + 1, 41) + gi_shifts[1]).fract().clamp(1e-7, 1.0 - 1e-7);
            let u_col = (halton((i as u64) + 1, 43) + gi_shifts[2]).fract().clamp(1e-7, 1.0 - 1e-7);
            let ge_mult = (0.246 * norm_icdf(u_ge)).exp().clamp(0.45, 2.25);
            let sb_mult = (0.198 * norm_icdf(u_sb)).exp().clamp(0.55, 1.85);
            let col_mult = (0.294 * norm_icdf(u_col)).exp().clamp(0.45, 2.35);

            let base_gi = if is_male {
                gi_base_m.as_ref().unwrap()
            } else {
                gi_base_f.as_ref().unwrap()
            };
            let base_t50 = base_gi.json["stomach_breakdown"]["gastric_t50_min"]
                .as_f64()
                .unwrap_or(24.0);
            let base_sb_h = base_gi.json["small_bowel_transit_h"].as_f64().unwrap_or(3.5);
            let base_col_h = base_gi.json["colonic_transit_h"].as_f64().unwrap_or(32.0);
            let pt_t50 = (base_t50 * ge_mult).clamp(10.0, 4320.0);
            let pt_sb_h = (base_sb_h * sb_mult).clamp(0.7, 14.0);
            let pt_col_h = (base_col_h * col_mult).clamp(4.0, 140.0);

            let window = req
                .base
                .gi_transit
                .oral_absorption_window
                .trim()
                .to_ascii_lowercase();
            let sb_res = (pt_sb_h / 3.5).clamp(0.20, 4.0);
            let col_res = (pt_col_h / 32.0).clamp(0.15, 4.0);
            let fed_frac = (req.base.gi_transit.meal_kcal / 600.0).clamp(0.0, 1.0);
            let pt_fa = match window.as_str() {
                "upper_small_bowel" => {
                    let b = (1.0 - (-1.9 * sb_res).exp()) / (1.0 - (-1.9_f64).exp());
                    (b * (1.0 + 0.04 * fed_frac)).clamp(0.35, 1.15)
                }
                "ileocolonic_delayed" => {
                    let eff = 0.45 * sb_res + 0.55 * col_res;
                    ((1.0 - (-2.1 * eff).exp()) / (1.0 - (-2.1_f64).exp())).clamp(0.30, 1.10)
                }
                _ => ((1.0 - (-2.6 * sb_res).exp()) / (1.0 - (-2.6_f64).exp())).clamp(0.45, 1.08),
            };
            let pt_portal = (1.0 + (base_gi.portal_flow_fold - 1.0) * (1.0 / ge_mult).powf(0.35))
                .clamp(1.0, 1.60);

            pt_gi_fa = pt_fa;
            gi_gastric_t50s.push(pt_t50);
            gi_oral_fas.push(pt_fa);
            gi_portal_folds.push(pt_portal);
            gi_sb_hours.push(pt_sb_h);
            gi_col_hours.push(pt_col_h);
        }

        let summary = evaluate_cohort_patient(
            prep,
            &req.base,
            is_male,
            age,
            bmi,
            smoking_py,
            baseline_egfr_scale,
            tumour_hypoxia,
            &pgx,
            pt_gi_fa,
        )?;

        for (total, value) in systems.iter_mut().zip(summary.systems) {
            *total += value;
        }
        pao2s.push(summary.pao2_mmhg);
        sao2s.push(summary.sao2_pct);
        dlcos.push(summary.dlco_ml_min_mmhg);
        epos.push(summary.epo_mu_ml);
        hcts.push(summary.hct_fraction);
        fev1s.push(summary.fev1_proxy_pct);
        lvefs.push(summary.lvef_proxy_pct);
        egfrs.push(summary.egfr_ml_min);
        albumins.push(summary.albumin_g_dl);
        liver_scars.push(summary.liver_fibrosis_scar);

        // Never sort away paired patient identity when computing marginal
        // bands below. The join key identifies the same Halton draw across
        // arms of the same design, not independent observations or real IDs.
        if let Some(auc) = summary.primary_auc_fold {
            let body = if is_male { "male_ref" } else { "female_ref" };
            paired_exposures.push(json!({
                "draw_key": format!("{}:{body}:{i}",req.seed),
                "person_id": person_ids.as_ref().map(|ids| &ids[i]),
                "subject": body, "age_years": age, "bmi": bmi,
                "egfr_ml_min": summary.egfr_ml_min, "albumin_g_dl": summary.albumin_g_dl,
                "primary_drug_id": summary.primary_drug_id, "auc_fold_vs_healthy": auc
            }));
        }
        if primary_drug_id.is_none() {
            primary_drug_id = summary.primary_drug_id;
        }
        if let Some(a) = summary.primary_auc_fold {
            primary_aucs.push(a);
        }
        if let Some(o) = summary.primary_occupancy_pct {
            primary_occs.push(o);
        }
        if summary.any_renal_toxicity {
            renal_tox_count += 1;
        }
        if summary.any_hepatic_toxicity {
            hepatic_tox_count += 1;
        }
        if summary.any_renal_toxicity || summary.any_hepatic_toxicity {
            any_tox_count += 1;
        }
        if summary.any_bbb_excluded {
            bbb_excl_count += 1;
        }
        if let Some(v) = summary.ad_hippocampal_atrophy {
            ad_atrophies.push(v);
        }
        if let Some(v) = summary.pd_updrs_motor {
            pd_updrs.push(v);
        }
        if let Some(v) = summary.qtc_ms {
            qtc_vals.push(v);
        }
        if let Some(v) = summary.ards_pf_ratio {
            ards_pfs.push(v);
        }
        if let Some(v) = summary.anc_nadir {
            anc_nadirs.push(v);
        }
        if let Some(v) = summary.dka_arterial_ph {
            dka_phs.push(v);
        }
        if let Some(v) = summary.burn_map_mmhg {
            burn_maps.push(v);
        }
        if let Some(v) = summary.rhabdo_egfr_ml_min {
            rhabdo_egfrs.push(v);
        }
        if let Some(v) = summary.ddi_max_auc_fold {
            ddi_max_aucs.push(v);
        }
        if summary.ddi_major_alert {
            ddi_major_count += 1;
        }
        if let Some(v) = summary.trauma_map_mmhg {
            trauma_maps.push(v);
        }
        if let Some(v) = summary.trauma_icp_mmhg {
            trauma_icps.push(v);
        }
        if let Some(v) = summary.trauma_cpp_mmhg {
            trauma_cpps.push(v);
        }
        if let Some(v) = summary.trauma_blood_loss_ml {
            trauma_losses.push(v);
        }
        if let Some(ref cls) = summary.trauma_atls_class {
            *atls_counts.entry(cls.clone()).or_insert(0) += 1;
        }
        if let Some(v) = summary.fracture_healing_fraction {
            fracture_heals.push(v);
        }
        if let Some(frac) = summary.trauma_fractured {
            if frac {
                fracture_total += 1;
                if is_male {
                    fracture_m += 1;
                } else {
                    fracture_f += 1;
                }
            }
        }
        if let Some(inr) = summary.warfarin_inr {
            warfarin_inrs.push(inr);
            if inr > 4.0 {
                warfarin_supra_count += 1;
            }
            if inr < 1.5 {
                warfarin_sub_count += 1;
            }
        }
        if let Some(fold) = summary.clopidogrel_active_metabolite_fold {
            clop_folds.push(fold);
            if fold < 0.45 {
                clop_poor_count += 1;
            }
        }
        if let Some(base_seed) = stoch_base_seed {
            // Domain-separated ordered-pair independent seed hash (adjacent seeds 20261212/13/14
            // produce completely independent cohorts while matched arms preserve CRN for (base_seed, i)!)
            let pt_seed = splitmix64(
                splitmix64(base_seed).wrapping_add(
                    (i as u64)
                        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                        .wrapping_add(0xBF58_476D_1CE4_E5B9),
                ),
            );
            let st_ctx = build_stochastic_context(
                &req.base,
                pt_seed,
                is_male,
                smoking_py,
                baseline_egfr_scale,
                prep.is_cancer_active,
                prep.cancer_id.clone(),
                prep.cancer_organ.clone(),
                prep.cancer_solid,
            );
            let st = stochastic_biology::evaluate_stochastic_biology(&st_ctx);
            if st.cancer_active && st.primary_extinct {
                st_primary_extinct_count += 1;
            }
            if st.cancer_active && st.disease_free_extinct {
                st_disease_free_count += 1;
            }
            if st.cancer_active && st.has_viable_metastatic_disease {
                st_viable_met_count += 1;
            }
            if st.cancer_active && st.relapsed {
                st_relapse_count += 1;
                if let Some(rd) = st.relapse_day {
                    st_relapse_days.push(rd);
                }
            }
            if st.total_seeded_organs > 0 {
                st_met_count += 1;
            }
            if st.plaque_rupture_occurred {
                st_plaque_count += 1;
            }
            if st.tdp_occurred {
                st_tdp_count += 1;
            }
            if st.vte_occurred {
                st_vte_count += 1;
            }
            if st.ms_total_flares > 0 {
                st_ms_flare_count += 1;
            }
            if let Some(dom) = st.dominant_escape_clone {
                *st_dom_clone_counts.entry(dom).or_insert(0) += 1;
            }
            if let Some(ev_day) = st.earliest_event_day {
                st_efs_event_days.push(ev_day);
            }
        }
    }

    let mut clinical_endpoints_map = serde_json::Map::new();
    if !ad_atrophies.is_empty() {
        clinical_endpoints_map.insert(
            "ad_hippocampal_atrophy".into(),
            summarize_band(&mut ad_atrophies, true),
        );
    }
    if !pd_updrs.is_empty() {
        clinical_endpoints_map.insert("pd_updrs_motor".into(), summarize_band(&mut pd_updrs, false));
    }
    if !qtc_vals.is_empty() {
        clinical_endpoints_map.insert("qtc_ms".into(), summarize_band(&mut qtc_vals, false));
    }
    if !ards_pfs.is_empty() {
        clinical_endpoints_map.insert("ards_pf_ratio".into(), summarize_band(&mut ards_pfs, false));
    }
    if !anc_nadirs.is_empty() {
        clinical_endpoints_map.insert("anc_nadir".into(), summarize_band(&mut anc_nadirs, false));
    }
    if !dka_phs.is_empty() {
        clinical_endpoints_map.insert("dka_arterial_ph".into(), summarize_band(&mut dka_phs, false));
    }
    if !burn_maps.is_empty() {
        clinical_endpoints_map.insert("burn_map_mmhg".into(), summarize_band(&mut burn_maps, false));
    }
    if !rhabdo_egfrs.is_empty() {
        clinical_endpoints_map.insert(
            "rhabdo_egfr_ml_min".into(),
            summarize_band(&mut rhabdo_egfrs, false),
        );
    }
    if !ddi_max_aucs.is_empty() {
        clinical_endpoints_map.insert(
            "ddi_max_auc_fold".into(),
            summarize_band(&mut ddi_max_aucs, false),
        );
        clinical_endpoints_map.insert(
            "ddi_major_alert_fraction".into(),
            json!(round4((ddi_major_count as f64) / (n as f64))),
        );
    }
    if !trauma_maps.is_empty() {
        clinical_endpoints_map.insert(
            "trauma_map_mmhg".into(),
            summarize_band(&mut trauma_maps, false),
        );
    }
    if !trauma_icps.is_empty() {
        clinical_endpoints_map.insert(
            "trauma_icp_mmhg".into(),
            summarize_band(&mut trauma_icps, false),
        );
    }
    if !trauma_cpps.is_empty() {
        clinical_endpoints_map.insert(
            "trauma_cpp_mmhg".into(),
            summarize_band(&mut trauma_cpps, false),
        );
    }
    if !trauma_losses.is_empty() {
        clinical_endpoints_map.insert(
            "trauma_blood_loss_ml".into(),
            summarize_band(&mut trauma_losses, false),
        );
    }
    if !atls_counts.is_empty() {
        clinical_endpoints_map.insert("atls_shock_class_counts".into(), json!(atls_counts));
    }
    if !fracture_heals.is_empty() {
        clinical_endpoints_map.insert(
            "fracture_healing_fraction".into(),
            summarize_band(&mut fracture_heals, true),
        );
        let f_pct = if female_count > 0 {
            round3(100.0 * (fracture_f as f64) / (female_count as f64))
        } else {
            0.0
        };
        let m_pct = if male_count > 0 {
            round3(100.0 * (fracture_m as f64) / (male_count as f64))
        } else {
            0.0
        };
        clinical_endpoints_map.insert(
            "fracture_incidence_pct".into(),
            json!(round3(100.0 * (fracture_total as f64) / (n as f64))),
        );
        clinical_endpoints_map.insert(
            "fracture_incidence_by_sex".into(),
            json!({ "female_pct": f_pct, "male_pct": m_pct }),
        );
    }
    if !warfarin_inrs.is_empty() {
        let wn = warfarin_inrs.len() as f64;
        clinical_endpoints_map.insert(
            "warfarin_inr".into(),
            summarize_band(&mut warfarin_inrs, false),
        );
        clinical_endpoints_map.insert(
            "warfarin_supratherapeutic_inr_pct".into(),
            json!(round3(100.0 * (warfarin_supra_count as f64) / wn)),
        );
        clinical_endpoints_map.insert(
            "warfarin_subtherapeutic_inr_pct".into(),
            json!(round3(100.0 * (warfarin_sub_count as f64) / wn)),
        );
    }
    if !clop_folds.is_empty() {
        let cn = clop_folds.len() as f64;
        clinical_endpoints_map.insert(
            "clopidogrel_active_metabolite_fold".into(),
            summarize_band(&mut clop_folds, false),
        );
        clinical_endpoints_map.insert(
            "clopidogrel_poor_responder_pct".into(),
            json!(round3(100.0 * (clop_poor_count as f64) / cn)),
        );
    }
    if !gi_gastric_t50s.is_empty() {
        clinical_endpoints_map.insert(
            "gi_gastric_t50_min".into(),
            summarize_band(&mut gi_gastric_t50s, false),
        );
        clinical_endpoints_map.insert(
            "gi_oral_fa_modifier".into(),
            summarize_band(&mut gi_oral_fas, true),
        );
        clinical_endpoints_map.insert(
            "gi_portal_flow_fold".into(),
            summarize_band(&mut gi_portal_folds, true),
        );
        clinical_endpoints_map.insert(
            "gi_small_bowel_transit_h".into(),
            summarize_band(&mut gi_sb_hours, false),
        );
        clinical_endpoints_map.insert(
            "gi_colonic_transit_h".into(),
            summarize_band(&mut gi_col_hours, false),
        );
    }

    let nf = n as f64;
    let toxicity_incidence_pct = round3(100.0 * (any_tox_count as f64) / nf);
    let renal_tox_pct = round3(100.0 * (renal_tox_count as f64) / nf);
    let hepatic_tox_pct = round3(100.0 * (hepatic_tox_count as f64) / nf);
    let bbb_excl_pct = round3(100.0 * (bbb_excl_count as f64) / nf);

    let primary_drug_json = if let Some(ref did) = primary_drug_id {
        json!({
            "drug_id": did,
            "auc_fold_vs_healthy": summarize_band(&mut primary_aucs, false),
            "target_occupancy_pct": summarize_band(&mut primary_occs, false),
            "renal_toxicity_incidence_pct": renal_tox_pct,
            "hepatic_toxicity_incidence_pct": hepatic_tox_pct,
            "bbb_exclusion_incidence_pct": bbb_excl_pct,
            "toxicity_incidence_pct": toxicity_incidence_pct,
        })
    } else {
        Value::Null
    };

    let [hamp, fgf, urine, acid, tg, salt, cl, insulin, fev] = systems.map(|v| v / n as f64);
    let mut out = json!({
        "n_patients": n,
        "physiology_mean":{
            "n":n,"scope":"Cross-sectional rates at sampled host state and reference stores. Lipids share a matched sex trajectory.",
            "hepcidin_ng_ml":hamp,"intact_fgf23_pmol":fgf,
            "urine_ml_min":urine,"net_acid_meq_min":acid,
            "hepatic_tg_g":tg,"bsep_umol_min":salt,"tacrolimus_capacity_l_h":cl,
            "insulin_release_pmol_min":insulin,"fev1_l":fev
        },
        "exposure_draws": paired_exposures,
        "sampling_scope": "synthetic adult reference draws age 22-88; pair by draw_key within a common design",

        "seed": req.seed,
        "subject_mode": req.base.subject,
        "horizon_days": req.base.horizon_days,
        "sampling_method": "deterministic_scrambled_halton_quasi_monte_carlo",
        "pharmacogenomics_sampling": "population_resampled_cyp2d6_and_cyp3a4",
        "sex_counts": {
            "female": female_count,
            "male": male_count,
        },
        "cyp2d6_phenotype_counts": {
            "PM": cyp2d6_pm,
            "IM": cyp2d6_im,
            "EM": cyp2d6_em,
            "UM": cyp2d6_um,
        },
        "cyp2c19_phenotype_counts": {
            "PM": cyp2c19_pm,
            "IM": cyp2c19_im,
            "EM": cyp2c19_em,
            "UM": cyp2c19_um,
        },
        "cyp2c9_phenotype_counts": {
            "PM": cyp2c9_pm,
            "IM": cyp2c9_im,
            "EM": cyp2c9_em,
        },
        "vkorc1_sensitivity_counts": {
            "normal": vkorc1_normal,
            "intermediate": vkorc1_inter,
            "high": vkorc1_high,
        },
        "demographics": {
            "age_years": summarize_band(&mut ages, false),
            "bmi": summarize_band(&mut bmis, false),
        },
        "endpoints": {
            "pao2_mmhg": summarize_band(&mut pao2s, false),
            "sao2_pct": summarize_band(&mut sao2s, false),
            "dlco_ml_min_mmhg": summarize_band(&mut dlcos, false),
            "epo_mu_ml": summarize_band(&mut epos, false),
            "hct_fraction": summarize_band(&mut hcts, true),
            "fev1_proxy_pct": summarize_band(&mut fev1s, false),
            "lvef_proxy_pct": summarize_band(&mut lvefs, false),
            "egfr_ml_min": summarize_band(&mut egfrs, false),
            "albumin_g_dl": summarize_band(&mut albumins, false),
            "liver_fibrosis_scar": summarize_band(&mut liver_scars, true),
        },
        "clinical_endpoints": Value::Object(clinical_endpoints_map),
        "primary_drug": primary_drug_json,
        "toxicity_incidence_pct": toxicity_incidence_pct,
        "pmids": PK_BARRIER_PMIDS,
        "role": "illustrative_virtual_cohort_simulation",
        "scope": "Deterministic Halton virtual patient cohort varying sex, age, BMI, baseline eGFR, smoking pack-years, and tumour hypoxia, and ALWAYS resampling CYP2D6 phenotypes (7% PM / 30% IM / 58% EM / 5% UM), CYP3A4 activity, CYP2C19 (3% PM / 26% IM / 42% EM / 29% synthetic pooled RM+UM [*17 carrier] bucket — CPIC 2022 PMID 35034351 separates RM from UM), CYP2C9 (3% PM / 22% IM / 75% EM), and VKORC1 (16% high / 48% intermediate / 36% normal) across synthetic illustrative population distributions regardless of any fixed single-patient pharmacogenomics field in the base request. Illustrative population uncertainty bands — never clinical trial prognosis or dosing."
    });

    // Additive typed PGx export ONLY when `pgx_sampling_mode` is explicitly supplied (preserves 100% legacy byte parity when None!)
    if let Some(mode) = req.pgx_sampling_mode {
        if let Some(obj) = out.as_object_mut() {
            obj.insert("pgx_sampling_mode".into(), json!(mode));
            if mode != PgxSamplingMode::LegacySampled {
                obj.insert("pharmacogenomics_sampling".into(), json!(mode));
                obj.insert("scope".into(), json!("Illustrative host variation with supplied PGx profiles held fixed. No PGx resampling. Omitted unrelated pathways use legacy background defaults."));
                if mode == PgxSamplingMode::KeyedProfiles {
                    obj.insert(
                        "pgx_row_binding".into(),
                        json!(if person_ids.is_some() {
                            "person_id"
                        } else {
                            "array_position"
                        }),
                    );
                    if let Some(ids) = person_ids {
                        obj.insert("pgx_person_ids".into(), json!(ids));
                    }
                }
            }
            obj.insert(
                "cyp2c19_typed_phenotype_counts".into(),
                json!({
                    "PM": cyp2c19_pm,
                    "IM": cyp2c19_im,
                    "NM": cyp2c19_em,
                    "RM": cyp2c19_rm,
                    "UM": if mode == PgxSamplingMode::LegacySampled { 0 } else { cyp2c19_um },
                    "pooled_rm_um_legacy": cyp2c19_pooled_legacy,
                }),
            );
            if mode != PgxSamplingMode::LegacySampled {
                obj.insert(
                    "cyp2c19_phenotype_counts".into(),
                    json!({
                        "PM":cyp2c19_pm, "IM":cyp2c19_im, "EM":cyp2c19_em,
                        "RM":cyp2c19_rm, "UM":cyp2c19_um
                    }),
                );
            }
        }
    }

    if let Some(base_seed) = stoch_base_seed {
        let cond_median_relapse: Value = if st_relapse_days.is_empty() {
            Value::Null
        } else {
            st_relapse_days.sort_by(|a, b| a.total_cmp(b));
            json!(round3(quantile(&st_relapse_days, 0.50)))
        };

        // Exact Kaplan-Meier event-free survival product-limit curve on milestone + event grid
        st_efs_event_days.sort_by(|a, b| a.total_cmp(b));
        let mut km_points: Vec<Value> = Vec::new();
        let mut at_risk = n;
        let mut surv = 1.0_f64;
        let mut km_median_efs: Option<f64> = None;
        km_points.push(json!({
            "day": 0.0,
            "at_risk": at_risk,
            "events": 0,
            "survival_prob": 1.0,
        }));
        let mut idx = 0usize;
        while idx < st_efs_event_days.len() {
            let d = st_efs_event_days[idx];
            let mut count_at_d = 0usize;
            while idx < st_efs_event_days.len() && (st_efs_event_days[idx] - d).abs() <= 1e-6 {
                count_at_d += 1;
                idx += 1;
            }
            let risk_before = at_risk;
            if risk_before > 0 {
                surv *= 1.0 - (count_at_d as f64) / (risk_before as f64);
                at_risk = risk_before.saturating_sub(count_at_d);
            }
            let day_r = round3(d);
            if km_median_efs.is_none() && surv <= 0.5 + 1e-12 {
                km_median_efs = Some(day_r);
            }
            km_points.push(json!({
                "day": day_r,
                "at_risk": at_risk,
                "events": count_at_d,
                "survival_prob": round4(surv.clamp(0.0, 1.0)),
            }));
        }
        let horizon = round3(req.base.horizon_days);
        let last_day = km_points
            .last()
            .and_then(|p| p["day"].as_f64())
            .unwrap_or(0.0);
        if horizon > last_day + 1e-6 {
            km_points.push(json!({
                "day": horizon,
                "at_risk": at_risk,
                "events": 0,
                "survival_prob": round4(surv.clamp(0.0, 1.0)),
            }));
        }

        let df_rate = round4((st_disease_free_count as f64) / nf);
        if let Some(obj) = out.as_object_mut() {
            obj.insert(
                "stochastic_outcomes".into(),
                json!({
                    "stochastic_seed": base_seed,
                    "stochastic_cure_rate": df_rate,
                    "disease_free_extinction_rate": df_rate,
                    "primary_extinction_by_horizon_rate": round4((st_primary_extinct_count as f64) / nf),
                    "viable_metastatic_residual_rate": round4((st_viable_met_count as f64) / nf),
                    "clonal_relapse_rate": round4((st_relapse_count as f64) / nf),
                    "metastatic_event_rate": round4((st_met_count as f64) / nf),
                    "plaque_rupture_rate": round4((st_plaque_count as f64) / nf),
                    "tdp_event_rate": round4((st_tdp_count as f64) / nf),
                    "vte_event_rate": round4((st_vte_count as f64) / nf),
                    "ms_flare_rate": round4((st_ms_flare_count as f64) / nf),
                    "km_median_efs_days": km_median_efs,
                    "conditional_median_relapse_day_among_relapsers": cond_median_relapse,
                    "dominant_escape_clone_counts": st_dom_clone_counts,
                    "kaplan_meier_efs": km_points,
                    "pmids": stochastic_biology::STOCHASTIC_BIOLOGY_PMIDS,
                }),
            );
        }
    }

    // Preserve the legacy wire contract when none of its draws changed.
    if adult_boundary {
        out["sampling_scope"] = json!("synthetic adult reference draws age 18-85, pair by draw_key within a common design");
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn load_engine() -> ResearchEngine {
        let g = include_str!("../../../../data/routes/research/research_graph.json");
        let c = include_str!("../../../../data/routes/research/signatures_and_drugs.json");
        ResearchEngine::from_json(g, c).unwrap()
    }

    fn assert_band_monotonic(b: &Value, name: &str) {
        let p05 = b["p05"].as_f64().unwrap();
        let p25 = b["p25"].as_f64().unwrap();
        let med = b["median"].as_f64().unwrap();
        let p75 = b["p75"].as_f64().unwrap();
        let p95 = b["p95"].as_f64().unwrap();
        assert!(
            p05 <= p25 && p25 <= med && med <= p75 && p75 <= p95,
            "{name} band not monotonic: {p05}, {p25}, {med}, {p75}, {p95}"
        );
    }

    #[test]
    fn copula_reconstructs_prior_and_obeys_adult_bounds() {
        let l = cholesky(&LATENT).unwrap();
        for i in 0..DIM {
            for j in 0..DIM {
                let v: f64 = (0..DIM).map(|k| l[i][k] * l[j][k]).sum();
                assert!((v - LATENT[i][j]).abs() < 1e-13);
            }
        }
        let mut bad = LATENT;
        bad[0][1] = 2.;
        bad[1][0] = 2.;
        assert!(cholesky(&bad).is_err());
        for subject in ["female_ref", "male_ref"] {
            let mut q = AdultCopula {
                subject: subject.into(),
                n_patients: 800,
                seed: 1039,
                age_min_years: 18.,
                age_max_years: 85.,
            };
            let a = q.run().unwrap();
            assert_eq!(a, q.run().unwrap());
            let r = &a["correlation"];
            assert!(r[0][4].as_f64().unwrap() < -0.4);
            assert!(r[0][3].as_f64().unwrap() < 0.);
            assert!(r[2][3].as_f64().unwrap() > 0.4);
            assert!(r[2][5].as_f64().unwrap() > 0.4);
            q.seed += 1;
            assert_ne!(a["draws"][0], q.run().unwrap()["draws"][0]);
            q.age_min_years = 17.99;
            assert!(q.sample().is_err());
            q.age_min_years = 82.;
            q.age_max_years = 85.01;
            assert!(q.sample().is_err());
            q.age_max_years = 82.;
            assert!(q.run().unwrap()["correlation"][0][4].is_null());
            for p in q.sample().unwrap() {
                assert_eq!(p.age_years, 82.);
                assert!(p.bmi >= 18.5 || p.gfr_ml_min < 140.);
                assert!(p.lean_mass_kg < p.weight_kg);
                assert!(p.hepatic_flow_l_min < p.cardiac_output_l_min);
            }
        }
    }

    #[test]
    fn cohort_is_bit_deterministic_and_monotonic_for_same_seed() {
        let eng = load_engine();
        let req = r#"{"horizon_days":365,"n_patients":200,"seed":42,"exposures":{"smoking_pack_years":30,"active_smoker":true},"drugs":[{"id":"metoprolol"}]}"#;
        let a = run_cohort_json(&eng, req).unwrap();
        let b = run_cohort_json(&eng, req).unwrap();
        assert_eq!(a, b, "same seed must yield bit-identical cohort JSON");
        assert_eq!(a["n_patients"], 200);
        for key in [
            "pao2_mmhg",
            "sao2_pct",
            "dlco_ml_min_mmhg",
            "epo_mu_ml",
            "hct_fraction",
            "fev1_proxy_pct",
            "lvef_proxy_pct",
            "egfr_ml_min",
            "albumin_g_dl",
        ] {
            assert_band_monotonic(&a["endpoints"][key], key);
        }
        assert_band_monotonic(&a["primary_drug"]["auc_fold_vs_healthy"], "auc");
        assert_band_monotonic(&a["primary_drug"]["target_occupancy_pct"], "occ");
        // Verify realistic CYP2D6 distribution across 200 virtual patients
        let pm = a["cyp2d6_phenotype_counts"]["PM"].as_u64().unwrap();
        let em = a["cyp2d6_phenotype_counts"]["EM"].as_u64().unwrap();
        assert!((8..=22).contains(&pm), "expected ~7% PM (~14/200), got {pm}");
        assert!((100..=132).contains(&em), "expected ~58% EM (~116/200), got {em}");
    }

    #[test]
    fn cohort_different_seeds_vary_demographics_cleanly() {
        let eng = load_engine();
        let a = run_cohort_json(&eng, r#"{"horizon_days":30,"n_patients":40,"seed":1}"#).unwrap();
        let b = run_cohort_json(&eng, r#"{"horizon_days":30,"n_patients":40,"seed":999}"#).unwrap();
        assert_ne!(a["demographics"], b["demographics"]);
    }

    #[test]
    fn cohort_ckd_spikes_metformin_toxicity_incidence() {
        let eng = load_engine();
        let healthy = run_cohort_json(
            &eng,
            r#"{"horizon_days":365,"n_patients":50,"seed":7,"drugs":[{"id":"metformin"}]}"#,
        )
        .unwrap();
        let ckd = run_cohort_json(
            &eng,
            r#"{"horizon_days":3650,"n_patients":50,"seed":7,"exposures":{"chronic_hypertension_mmhg":195,"chronic_hyperglycemia_mmol_l":16},"drugs":[{"id":"metformin"}]}"#,
        )
        .unwrap();
        let tox_h = healthy["toxicity_incidence_pct"].as_f64().unwrap();
        let tox_c = ckd["toxicity_incidence_pct"].as_f64().unwrap();
        let auc_c = ckd["primary_drug"]["auc_fold_vs_healthy"]["median"]
            .as_f64()
            .unwrap();
        assert!(tox_h < 5.0, "healthy metformin renal toxicity should be ~0%, got {tox_h}%");
        assert!(tox_c > 50.0, "CKD cohort must show high metformin renal toxicity, got {tox_c}%");
        assert!(auc_c > 2.2, "CKD median metformin AUC fold must exceed 2.2x, got {auc_c}");
    }

    #[test]
    fn cohort_cirrhosis_elevates_sorafenib_auc_band() {
        let eng = load_engine();
        let cirrh = run_cohort_json(
            &eng,
            r#"{"horizon_days":1825,"n_patients":50,"seed":11,"exposures":{"alcohol_drinks_day":8,"masld_metabolic_load":0.85},"drugs":[{"id":"sorafenib"}]}"#,
        )
        .unwrap();
        let med_auc = cirrh["primary_drug"]["auc_fold_vs_healthy"]["median"]
            .as_f64()
            .unwrap();
        let med_alb = cirrh["endpoints"]["albumin_g_dl"]["median"].as_f64().unwrap();
        assert!(med_alb < 3.4, "cirrhosis cohort median albumin must fall (<3.4), got {med_alb}");
        assert!(med_auc > 1.8, "cirrhosis cohort median sorafenib unbound AUC must rise, got {med_auc}");
    }

    #[test]
    fn cohort_gbm_cetuximab_vs_temozolomide_occupancy_contrast() {
        let eng = load_engine();
        let cet = run_cohort_json(
            &eng,
            r#"{"horizon_days":365,"n_patients":40,"seed":5,"signature":"cancer_gbm","drugs":[{"id":"cetuximab"}]}"#,
        )
        .unwrap();
        let tmz = run_cohort_json(
            &eng,
            r#"{"horizon_days":365,"n_patients":40,"seed":5,"signature":"cancer_gbm","drugs":[{"id":"temozolomide"}]}"#,
        )
        .unwrap();
        assert_eq!(cet["primary_drug"]["bbb_exclusion_incidence_pct"], 100.0);
        assert!(cet["primary_drug"]["target_occupancy_pct"]["p95"].as_f64().unwrap() < 5.0);
        assert_eq!(tmz["primary_drug"]["bbb_exclusion_incidence_pct"], 0.0);
        assert!(tmz["primary_drug"]["target_occupancy_pct"]["median"].as_f64().unwrap() > 55.0);
    }

    #[test]
    fn cohort_custom_byo_drug_works_across_virtual_population() {
        let eng = load_engine();
        let out = run_cohort_json(
            &eng,
            r#"{"horizon_days":180,"n_patients":30,"seed":3,"signature":"cancer_gbm","custom_drug":{"name":"cns_lead_x","mw_da":310,"log_p":2.4,"fu_p":0.20,"f_renal":0.10,"cl_int_ml_min":1400,"cyp_pathway":"CYP2D6","ic50_um":0.08,"dose_mg":100,"pgp_efflux":false,"target_organ":"brain"}}"#,
        )
        .unwrap();
        assert_eq!(out["primary_drug"]["drug_id"], "cns_lead_x");
        assert_eq!(out["primary_drug"]["bbb_exclusion_incidence_pct"], 0.0);
        let p05 = out["primary_drug"]["auc_fold_vs_healthy"]["p05"].as_f64().unwrap();
        let p95 = out["primary_drug"]["auc_fold_vs_healthy"]["p95"].as_f64().unwrap();
        assert!(p95 > p05 * 2.0, "CYP2D6 cohort must spread BYO drug AUC (p05={p05}, p95={p95})");
    }

    #[test]
    fn cohort_rejects_out_of_bounds_n_patients_fail_closed() {
        let eng = load_engine();
        assert!(run_cohort_json(&eng, r#"{"n_patients":5}"#).is_err());
        assert!(run_cohort_json(&eng, r#"{"n_patients":501}"#).is_err());
    }

    #[test]
    fn cohort_single_sex_mode_respects_subject_selection() {
        let eng = load_engine();
        let fem = run_cohort_json(&eng, r#"{"subject":"female_ref","n_patients":20,"seed":9}"#)
            .unwrap();
        assert_eq!(fem["sex_counts"]["female"], 20);
        assert_eq!(fem["sex_counts"]["male"], 0);
        // Female baseline haematocrit ~0.40 < male ~0.44
        let mal = run_cohort_json(&eng, r#"{"subject":"male_ref","n_patients":20,"seed":9}"#)
            .unwrap();
        assert_eq!(mal["sex_counts"]["male"], 20);
        assert!(
            mal["endpoints"]["hct_fraction"]["median"].as_f64().unwrap()
                > fem["endpoints"]["hct_fraction"]["median"].as_f64().unwrap() + 0.03
        );
    }

    #[test]
    fn cohort_emits_additive_clinical_endpoints_for_active_section_c_and_d_tracks() {
        let eng = load_engine();
        let healthy = run_cohort_json(&eng, r#"{"horizon_days":30,"n_patients":20,"seed":4}"#).unwrap();
        assert!(healthy["clinical_endpoints"].as_object().unwrap().is_empty());

        let ckd_sot = run_cohort_json(
            &eng,
            r#"{"horizon_days":3650,"n_patients":40,"seed":7,"exposures":{"chronic_hypertension_mmhg":195,"chronic_hyperglycemia_mmol_l":16},"drugs":[{"id":"sotalol"}]}"#,
        )
        .unwrap();
        let qtc = &ckd_sot["clinical_endpoints"]["qtc_ms"];
        assert_band_monotonic(qtc, "qtc_ms");
        assert!(qtc["median"].as_f64().unwrap() > 475.0, "CKD+sotalol median QTc must be prolonged, got {qtc}");

        let ad = run_cohort_json(
            &eng,
            r#"{"horizon_days":3650,"n_patients":20,"seed":5,"neuro":{"preset":"alzheimers","apoe4_copies":2}}"#,
        )
        .unwrap();
        assert!(
            ad["clinical_endpoints"]["ad_hippocampal_atrophy"]["median"].as_f64().unwrap() > 0.10,
            "AD cohort must emit ad_hippocampal_atrophy band"
        );

        let multi = run_cohort_json(
            &eng,
            r#"{"horizon_days":7,"n_patients":30,"seed":9,"acute_clinical":{"viral_pneumonia_severity":0.85,"fio2_fraction":0.60,"chemo_cycle_day":10},"systemic_clinical":{"t1d_insulin_deficiency":1.0,"thermal_burn_tbsa_pct":45.0,"rhabdomyolysis_severity":0.90}}"#,
        )
        .unwrap();
        let ce = multi["clinical_endpoints"].as_object().unwrap();
        for key in ["qtc_ms", "ards_pf_ratio", "anc_nadir", "dka_arterial_ph", "burn_map_mmhg", "rhabdo_egfr_ml_min"] {
            assert!(ce.contains_key(key), "missing clinical_endpoint {key}");
            assert_band_monotonic(&ce[key], key);
        }
    }

    #[test]
    fn cohort_emits_ddi_and_section_e_trauma_fracture_distributions_with_real_variance() {
        let eng = load_engine();

        // 1. N=50 CYP2D6 DDI cohort (fluoxetine + metoprolol)
        let ddi = run_cohort_json(
            &eng,
            r#"{"horizon_days":30,"n_patients":50,"seed":11,"drugs":[{"id":"metoprolol"},{"id":"fluoxetine"}]}"#,
        )
        .unwrap();
        let ddi_ce = &ddi["clinical_endpoints"];
        assert_band_monotonic(&ddi_ce["ddi_max_auc_fold"], "ddi_max_auc_fold");
        assert!(
            ddi_ce["ddi_max_auc_fold"]["p95"].as_f64().unwrap()
                > ddi_ce["ddi_max_auc_fold"]["p05"].as_f64().unwrap(),
            "DDI cohort must exhibit inter-individual CYP2D6 variance: {}",
            ddi_ce["ddi_max_auc_fold"]
        );
        assert!(ddi_ce["ddi_major_alert_fraction"].as_f64().unwrap() > 0.80);

        // 2. N=50 femur blunt impact (330 J @ Day 42): sex-stratified fracture incidence + healing spread
        let fem = run_cohort_json(
            &eng,
            r#"{"horizon_days":42,"n_patients":50,"seed":13,"trauma":{"blunt_impact":{"site":"femur","energy_joules":330,"immobilized":true}}}"#,
        )
        .unwrap();
        let fem_ce = &fem["clinical_endpoints"];
        assert_band_monotonic(&fem_ce["fracture_healing_fraction"], "fracture_healing_fraction");
        assert!(
            fem_ce["fracture_healing_fraction"]["p95"].as_f64().unwrap()
                > fem_ce["fracture_healing_fraction"]["p05"].as_f64().unwrap(),
            "femur cohort must show healing variance: {}",
            fem_ce["fracture_healing_fraction"]
        );
        let f_inc = fem_ce["fracture_incidence_by_sex"]["female_pct"].as_f64().unwrap();
        let m_inc = fem_ce["fracture_incidence_by_sex"]["male_pct"].as_f64().unwrap();
        assert!(f_inc > m_inc, "female femur fracture incidence ({f_inc}%) must exceed male ({m_inc}%) at 330 J");

        // 3. N=50 liver penetrating haemorrhage: MAP / blood loss variance + ATLS class distribution
        let liv = run_cohort_json(
            &eng,
            r#"{"horizon_days":1,"n_patients":50,"seed":17,"trauma":{"penetrating":{"site":"liver","depth_mm":40,"length_mm":25,"elapsed_minutes":20}}}"#,
        )
        .unwrap();
        let liv_ce = &liv["clinical_endpoints"];
        for k in ["trauma_map_mmhg", "trauma_blood_loss_ml", "trauma_icp_mmhg", "trauma_cpp_mmhg"] {
            assert_band_monotonic(&liv_ce[k], k);
        }
        assert!(
            liv_ce["trauma_blood_loss_ml"]["p95"].as_f64().unwrap()
                > liv_ce["trauma_blood_loss_ml"]["p05"].as_f64().unwrap() + 100.0
        );
        assert!(
            liv_ce["trauma_map_mmhg"]["p95"].as_f64().unwrap()
                > liv_ce["trauma_map_mmhg"]["p05"].as_f64().unwrap()
        );
        let atls = liv_ce["atls_shock_class_counts"].as_object().unwrap();
        let total_atls: u64 = atls.values().filter_map(|v| v.as_u64()).sum();
        assert_eq!(total_atls, 50, "ATLS class counts must sum to N=50");
    }

    #[test]
    fn cohort_emits_warfarin_and_clopidogrel_pgx_tails() {
        let eng = load_engine();

        // N=100 warfarin cohort: real CYP2C9 + VKORC1 INR spread & supratherapeutic bleeding tail
        let warf = run_cohort_json(
            &eng,
            r#"{"horizon_days":30,"n_patients":100,"seed":21,"drugs":[{"id":"warfarin"}]}"#,
        )
        .unwrap();
        let wce = &warf["clinical_endpoints"];
        assert_band_monotonic(&wce["warfarin_inr"], "warfarin_inr");
        assert!(
            wce["warfarin_inr"]["p95"].as_f64().unwrap() > wce["warfarin_inr"]["p05"].as_f64().unwrap() + 1.5,
            "warfarin cohort must exhibit wide CYP2C9/VKORC1 INR spread: {}",
            wce["warfarin_inr"]
        );
        assert!(
            wce["warfarin_supratherapeutic_inr_pct"].as_f64().unwrap() > 10.0,
            "warfarin cohort must show >10% supratherapeutic INR>4 tail"
        );
        assert!(wce.get("clopidogrel_active_metabolite_fold").is_none());

        // N=100 clopidogrel cohort: real CYP2C19 prodrug activation spread & poor-responder tail
        let clop = run_cohort_json(
            &eng,
            r#"{"horizon_days":30,"n_patients":100,"seed":21,"drugs":[{"id":"clopidogrel"}]}"#,
        )
        .unwrap();
        let cce = &clop["clinical_endpoints"];
        assert_band_monotonic(
            &cce["clopidogrel_active_metabolite_fold"],
            "clopidogrel_active_metabolite_fold",
        );
        assert!(
            cce["clopidogrel_active_metabolite_fold"]["p95"].as_f64().unwrap()
                > cce["clopidogrel_active_metabolite_fold"]["p05"].as_f64().unwrap() + 0.5,
            "clopidogrel cohort must exhibit CYP2C19 active-metabolite variance: {}",
            cce["clopidogrel_active_metabolite_fold"]
        );
        assert!(
            cce["clopidogrel_poor_responder_pct"].as_f64().unwrap() >= 1.0,
            "clopidogrel cohort must capture CYP2C19 PM poor responders"
        );
        assert!(cce.get("warfarin_inr").is_none());
    }

    #[test]
    fn cohort_gi_transit_variance_and_zero_delta_when_inactive() {
        let eng = load_engine();

        // 1. When gi_transit is omitted, clinical_endpoints must omit all gi_* keys
        let base_inactive = run_cohort_json(&eng, r#"{"horizon_days":1,"n_patients":40,"seed":31}"#).unwrap();
        assert!(base_inactive["clinical_endpoints"].get("gi_gastric_t50_min").is_none());
        assert!(base_inactive["clinical_endpoints"].get("gi_oral_fa_modifier").is_none());
        assert!(base_inactive["clinical_endpoints"].get("gi_portal_flow_fold").is_none());

        // 2. Active mixed meal cohort emits monotonic p05..p95 GI transit bands
        let meal = run_cohort_json(
            &eng,
            r#"{"horizon_days":1,"n_patients":100,"seed":31,"gi_transit":{"active":true,"meal_kcal":650,"meal_solid_fraction":0.7,"meal_fiber_g":14,"oral_pill_attached":true,"oral_absorption_window":"upper_small_bowel","elapsed_minutes":90}}"#,
        )
        .unwrap();
        let mce = &meal["clinical_endpoints"];
        for k in ["gi_gastric_t50_min", "gi_oral_fa_modifier", "gi_portal_flow_fold"] {
            assert_band_monotonic(&mce[k], k);
        }
        let meal_t50_med = mce["gi_gastric_t50_min"]["median"].as_f64().unwrap();
        assert!(
            mce["gi_gastric_t50_min"]["p95"].as_f64().unwrap()
                > mce["gi_gastric_t50_min"]["p05"].as_f64().unwrap() + 25.0,
            "mixed-meal cohort must show gastric t50 variance: {}",
            mce["gi_gastric_t50_min"]
        );
        assert!(mce["gi_portal_flow_fold"]["median"].as_f64().unwrap() > 1.10);

        // 3. Semaglutide shifts cohort median gi_gastric_t50_min >= 2x!
        let sema = run_cohort_json(
            &eng,
            r#"{"horizon_days":1,"n_patients":100,"seed":31,"drugs":[{"id":"semaglutide","dose_scale":1.0}],"gi_transit":{"active":true,"meal_kcal":650,"meal_solid_fraction":0.7,"meal_fiber_g":14,"oral_pill_attached":true,"oral_absorption_window":"upper_small_bowel","elapsed_minutes":90}}"#,
        )
        .unwrap();
        let sce = &sema["clinical_endpoints"];
        assert_band_monotonic(&sce["gi_gastric_t50_min"], "sema_t50");
        let sema_t50_med = sce["gi_gastric_t50_min"]["median"].as_f64().unwrap();
        assert!(
            sema_t50_med > meal_t50_med * 2.0,
            "semaglutide cohort median t50 ({sema_t50_med}) must exceed 2x meal baseline ({meal_t50_med})"
        );
    }

    #[test]
    fn cohort_base_request_and_base_match_flat_bit_exact_and_vary_endpoints() {
        let eng = load_engine();

        // 1. Exact parity across flat, base_request, and base for female_ref, male_ref, and mixed-sex
        for subject in ["female_ref", "male_ref", "both"] {
            let flat = run_cohort_json(
                &eng,
                &format!(
                    r#"{{"subject":"{subject}","horizon_days":365,"exposures":{{"smoking_pack_years":30,"active_smoker":true}},"drugs":[{{"id":"metoprolol"}}],"n_patients":20,"seed":42}}"#
                ),
            )
            .unwrap();
            let nested_br = run_cohort_json(
                &eng,
                &format!(
                    r#"{{"base_request":{{"subject":"{subject}","horizon_days":365,"exposures":{{"smoking_pack_years":30,"active_smoker":true}},"drugs":[{{"id":"metoprolol"}}]}},"n_patients":20,"seed":42}}"#
                ),
            )
            .unwrap();
            let nested_b = run_cohort_json(
                &eng,
                &format!(
                    r#"{{"base":{{"subject":"{subject}","horizon_days":365,"exposures":{{"smoking_pack_years":30,"active_smoker":true}},"drugs":[{{"id":"metoprolol"}}]}},"n_patients":20,"seed":42}}"#
                ),
            )
            .unwrap();
            assert_eq!(flat, nested_br, "base_request must match flat bit-for-bit ({subject})");
            assert_eq!(flat, nested_b, "base must match flat bit-for-bit ({subject})");
        }

        // 2. Nested variation proof: base_request & base genuinely alter sex, PaO2, eGFR, and primary drug
        let fem = run_cohort_json(
            &eng,
            r#"{"base_request":{"subject":"female_ref","horizon_days":365,"exposures":{"smoking_pack_years":35,"active_smoker":true}},"n_patients":20,"seed":42}"#,
        )
        .unwrap();
        let mal = run_cohort_json(
            &eng,
            r#"{"base":{"subject":"male_ref","horizon_days":365,"exposures":{"smoking_pack_years":0,"active_smoker":false}},"n_patients":20,"seed":42}"#,
        )
        .unwrap();
        assert_eq!(fem["sex_counts"]["female"], 20);
        assert_eq!(fem["sex_counts"]["male"], 0);
        assert_eq!(mal["sex_counts"]["male"], 20);
        assert_eq!(mal["sex_counts"]["female"], 0);
        assert!(
            fem["endpoints"]["pao2_mmhg"]["median"].as_f64().unwrap()
                < mal["endpoints"]["pao2_mmhg"]["median"].as_f64().unwrap() - 5.0,
            "smoker nested base_request must lower median PaO2 vs nonsmoker"
        );

        let ckd_met = run_cohort_json(
            &eng,
            r#"{"base_request":{"subject":"female_ref","horizon_days":3650,"exposures":{"chronic_hypertension_mmhg":195,"chronic_hyperglycemia_mmol_l":16},"drugs":[{"id":"metformin"}]},"n_patients":20,"seed":7}"#,
        )
        .unwrap();
        let healthy_met = run_cohort_json(
            &eng,
            r#"{"base_request":{"subject":"female_ref","horizon_days":30,"drugs":[{"id":"metformin"}]},"n_patients":20,"seed":7}"#,
        )
        .unwrap();
        assert_eq!(ckd_met["primary_drug"]["drug_id"], "metformin");
        assert!(
            ckd_met["endpoints"]["egfr_ml_min"]["median"].as_f64().unwrap()
                < healthy_met["endpoints"]["egfr_ml_min"]["median"].as_f64().unwrap() - 40.0
        );
        assert!(
            ckd_met["primary_drug"]["auc_fold_vs_healthy"]["median"].as_f64().unwrap()
                > healthy_met["primary_drug"]["auc_fold_vs_healthy"]["median"].as_f64().unwrap() * 2.0
        );

        // 3. Empty nested wrapper & disabled population_lifespan parity controls
        let flat_def = run_cohort_json(&eng, r#"{"n_patients":20,"seed":13}"#).unwrap();
        let empty_br = run_cohort_json(&eng, r#"{"base_request":{},"n_patients":20,"seed":13}"#).unwrap();
        let empty_b = run_cohort_json(&eng, r#"{"base":{},"n_patients":20,"seed":13}"#).unwrap();
        let dis_pl = run_cohort_json(
            &eng,
            r#"{"base_request":{},"population_lifespan":null,"population_lifespan_mode":false,"n_patients":20,"seed":13}"#,
        )
        .unwrap();
        assert_eq!(flat_def, empty_br);
        assert_eq!(flat_def, empty_b);
        assert_eq!(flat_def, dis_pl);

        // 4. Fixed-profile PGx inside base_request/base works identically to flat
        let flat_pgx = run_cohort_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":30,"drugs":[{"id":"metoprolol"}],"pharmacogenomics":{"cyp2d6":"PM"},"pgx_sampling_mode":"fixed_profile","n_patients":12,"seed":5}"#,
        )
        .unwrap();
        let nested_pgx = run_cohort_json(
            &eng,
            r#"{"base_request":{"subject":"female_ref","horizon_days":30,"drugs":[{"id":"metoprolol"}],"pharmacogenomics":{"cyp2d6":"PM"}},"pgx_sampling_mode":"fixed_profile","n_patients":12,"seed":5}"#,
        )
        .unwrap();
        assert_eq!(flat_pgx, nested_pgx);
    }

    #[test]
    fn cohort_rejects_conflicting_mixed_malformed_and_unknown_routing() {
        let eng = load_engine();
        let bad_cases = [
            // Non-object top-level
            r#"[]"#,
            r#"null"#,
            // Both base_request and base simultaneously
            r#"{"base_request":{"horizon_days":30},"base":{"horizon_days":30},"n_patients":20}"#,
            // Non-object base_request / base
            r#"{"base_request":null,"n_patients":20}"#,
            r#"{"base_request":123,"n_patients":20}"#,
            r#"{"base_request":[],"n_patients":20}"#,
            r#"{"base":"female_ref","n_patients":20}"#,
            r#"{"base":true,"n_patients":20}"#,
            // Mixed flat + nested (conflicting duplicate OR disjoint host fields OR unknown top-level)
            r#"{"base_request":{"horizon_days":365},"horizon_days":30,"n_patients":20}"#,
            r#"{"base_request":{"horizon_days":365},"subject":"female_ref","n_patients":20}"#,
            r#"{"base":{"drugs":[{"id":"metformin"}]},"exposures":{"smoking_pack_years":10},"n_patients":20}"#,
            r#"{"base_request":{"horizon_days":30},"unexpected_extra":1,"n_patients":20}"#,
            // Cohort controls or routing keys nested inside base_request / base
            r#"{"base_request":{"n_patients":20,"horizon_days":30}}"#,
            r#"{"base_request":{"seed":42,"horizon_days":30},"n_patients":20}"#,
            r#"{"base_request":{"age_mean":60,"horizon_days":30},"n_patients":20}"#,
            r#"{"base_request":{"base":{"horizon_days":30}},"n_patients":20}"#,
            r#"{"base":{"base_request":{"horizon_days":30}},"n_patients":20}"#,
            r#"{"base_request":{"adult_copula":{"subject":"female_ref","n":20,"seed":1}},"n_patients":20}"#,
            r#"{"base_request":{"population_lifespan_mode":true},"n_patients":20}"#,
            r#"{"base":{"experiment":{"op":"identity"}},"n_patients":20}"#,
            // Invalid nested host fields that previously hid behind silent drop
            r#"{"base_request":{"subject":"female_ref","horizon_days":365,"exposures":{"smoking_pack_years":30,"smoking_active":true}},"n_patients":20}"#,
            r#"{"base_request":{"age":45,"horizon_days":30},"n_patients":20}"#,
            r#"{"base":{"age_min_years":30,"horizon_days":30},"n_patients":20}"#,
            r#"{"base_request":{"genetic_profile":{"person_id":"p1","subject":"female_ref"}},"n_patients":20}"#,
            // Conflicting mode routing at top level
            r#"{"adult_copula":{"subject":"female_ref","n":20,"seed":1},"base_request":{"horizon_days":30}}"#,
            r#"{"population_lifespan_mode":true,"base_request":{"horizon_days":30},"n_patients":20}"#,
            r#"{"population_lifespan":{"enabled":true},"base":{"horizon_days":30},"n_patients":20}"#,
            // Unknown cohort routing keys (flat & nested)
            r#"{"base_req":{"horizon_days":30},"n_patients":20}"#,
            r#"{"cohort_request":{"horizon_days":30},"n_patients":20}"#,
            r#"{"request":{"horizon_days":30},"n_patients":20}"#,
            r#"{"cohort":{"n_patients":20}}"#,
            r#"{"mode":"virtual","n_patients":20}"#,
            r#"{"copula":{"subject":"female_ref","n":20,"seed":1}}"#,
            r#"{"lifespan":{"enabled":true},"n_patients":20}"#,
        ];
        for raw in bad_cases {
            let res = run_cohort_json(&eng, raw);
            assert!(res.is_err(), "expected error for malformed/conflicting cohort payload: {raw}");
        }
    }
}
