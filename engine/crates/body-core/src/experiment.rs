//! kc-body-experiment/v1, dispatched through living_body_cohort.
//! The host measures its loaded bytes. The compiled library owns the revision,
//! input validation, canonical envelope and verification of both output streams.
//! SHA-256 provides integrity, not author authentication.
use crate::{living_body, pk_barrier::adult_pk, research::ResearchEngine, sha256::sha256_hex};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

const SCHEMA: &str = "kc-body-experiment/v1";
fn revision() -> &'static str {
    option_env!("KC_BODY_BUILD_GIT").unwrap_or("unversioned")
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    experiment: Command,
}
#[derive(Deserialize)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
enum Command {
    Identity,
    Export {
        build: Build,
        kind: Kind,
        input_json: String,
        control_json: Option<String>,
    },
    Import {
        build: Build,
        bundle_json: String,
    },
    Replay {
        build: Build,
        bundle_json: String,
    },
}
#[derive(Deserialize, Serialize, Clone, Copy)]
#[serde(rename_all = "snake_case")]
enum Kind {
    LivingBody,
    AdultPk,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Build {
    git_commit: String,
    wasm_sha256: String,
    bindings_sha256: String,
    graph_sha256: String,
    catalog_sha256: String,
    odes_sha256: String,
}
fn hex(s: &str, n: usize) -> bool {
    s.len() == n
        && s.bytes()
            .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
}
impl Build {
    fn validate(&self) -> Result<(), String> {
        if !hex(&self.git_commit, 40)
            || [
                &self.wasm_sha256,
                &self.bindings_sha256,
                &self.graph_sha256,
                &self.catalog_sha256,
                &self.odes_sha256,
            ]
            .iter()
            .any(|s| !hex(s, 64))
        {
            return Err("invalid revision or artifact digest".into());
        }
        Ok(())
    }
    fn current(&self) -> Result<(), String> {
        self.validate()?;
        if self.git_commit != revision() {
            return Err("host revision differs from compiled build".into());
        }
        Ok(())
    }
}
#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Bundle {
    schema: String,
    payload: Payload,
    sha256: String,
}
#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Payload {
    build: Build,
    kind: Kind,
    subject: String,
    intervention: Arm,
    control: Option<Arm>,
    provenance: Value,
}
#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Arm {
    input_json: String,
    seed: Option<String>,
    output_sha256: String,
    output_bytes: usize,
}

fn provenance(kind: Kind) -> Value {
    let measured = match kind {
        Kind::AdultPk => "Adult aggregate literature anchors listed in output",
        Kind::LivingBody => "No individual measurements asserted",
    };
    json!({"measured":measured,"calibrated":"Inherited model parameters only",
        "structural":"Engine equations and deterministic input protocol",
        "illustrative":"Synthetic simulations, including all response distributions"})
}
fn digest(p: &Payload) -> String {
    // serde_json::Value uses sorted keys. No floats in the manifest itself:
    // exact lexical requests (including checkpoints and u64 seeds) stay strings.
    sha256_hex(json!({"schema":SCHEMA,"payload":p}).to_string().as_bytes())
}
fn pregnancy_context(v: &Value) -> bool {
    let forbidden = |s: &str| {
        let name = s.to_ascii_lowercase();
        name.contains("pregnan") || name.contains("gestation")
    };
    match v {
        Value::Object(o) => o.iter().any(|(k, v)| forbidden(k) || pregnancy_context(v)),
        Value::Array(a) => a.iter().any(pregnancy_context),
        Value::String(s) => forbidden(s),
        _ => false,
    }
}
fn panel(raw: &str) -> Result<adult_pk::Panel, String> {
    serde_json::from_str(raw).map_err(|e| e.to_string())
}
fn inputs(kind: Kind, raw: &str) -> Result<(String, Option<String>), String> {
    if matches!(kind, Kind::AdultPk) {
        let q = panel(raw)?;
        q.validate()?;
        return Ok((q.subject, Some(q.seed.to_string())));
    }
    let v: Value = serde_json::from_str(raw).map_err(|e| e.to_string())?;
    let q: living_body::LivingBodyRequest = serde_json::from_str(raw).map_err(|e| e.to_string())?;
    let has_days = v.get("horizon_days").is_some();
    let has_seconds = v.get("elapsed_seconds").is_some();
    let d = q.elapsed_seconds.map_or(q.horizon_days, |s| s / 86400.);
    let age = v
        .pointer("/checkpoint/age_years")
        .and_then(Value::as_f64)
        .unwrap_or(q.ageing_senescence.baseline_age_years);
    if has_days == has_seconds
        || has_seconds != q.elapsed_seconds.is_some()
        || !matches!(v["subject"].as_str(), Some("female_ref" | "male_ref"))
        || !(0.0..=3650.).contains(&d)
        || !(18.0..=85.).contains(&age)
        || !(18.0..=85.).contains(&q.ageing_senescence.baseline_age_years)
        || age + d / 365.25 > 85.
        || pregnancy_context(&v)
    {
        return Err(
            "expected one adult subject, age 18..85 throughout, and one explicit horizon".into(),
        );
    }
    for k in v.as_object().ok_or("expected object")?.keys() {
        if !matches!(
            k.as_str(),
            "iron_v2"
                | "experimental_g3"
                | "reserve_v2"
                | "tumour_assay"
                | "tumour_marker_budget"
                | "subject"
                | "horizon_days"
                | "elapsed_seconds"
                | "genes"
                | "drugs"
                | "signature"
                | "microbiome_preset"
                | "diet_fiber_g_day"
                | "exposures"
                | "mi_events"
                | "stroke_events"
                | "pharmacogenomics"
                | "genetic_profile"
                | "extended_pk"
                | "custom_drug"
                | "neuro"
                | "acute_clinical"
                | "systemic_clinical"
                | "trauma"
                | "gi_transit"
                | "endocrine_axes"
                | "bone_mineral"
                | "iron_heme"
                | "coagulation"
                | "lymphatics"
                | "lipid_v2"
                | "excretion"
                | "humoral_immune"
                | "autonomic"
                | "biliary_and_hepatic_detox"
                | "systemic_homeostasis_t2"
                | "dense_oncology_grid"
                | "stochastic_seed"
                | "cancer_stage"
                | "ageing_senescence"
                | "checkpoint"
                | "emit_checkpoint"
                | "environment_exposure"
                | "single_owner_pgx"
                | "pgx_full_precision"
        ) {
            return Err(format!("unsupported experiment field {k}"));
        }
    }
    if let Some(subject) = v.pointer("/checkpoint/subject").and_then(Value::as_str) {
        if subject != q.subject {
            return Err("checkpoint subject mismatch".into());
        }
    }
    let seed = q.stochastic_seed.or_else(|| {
        v.pointer("/checkpoint/stochastic_seed")
            .and_then(Value::as_u64)
    });
    Ok((q.subject, seed.map(|x| x.to_string())))
}
fn run(eng: &ResearchEngine, kind: Kind, raw: &str) -> Result<String, String> {
    let output = match kind {
        Kind::AdultPk => adult_pk::run(&panel(raw)?)?,
        Kind::LivingBody => living_body::step_json(eng, raw)?,
    };
    serde_json::to_string(&output).map_err(|e| e.to_string())
}
fn record(
    eng: &ResearchEngine,
    kind: Kind,
    input_json: String,
    subject: &str,
) -> Result<Arm, String> {
    let (who, seed) = inputs(kind, &input_json)?;
    if who != subject {
        return Err("control subject mismatch".into());
    }
    let out = run(eng, kind, &input_json)?;
    Ok(Arm {
        seed,
        input_json,
        output_sha256: sha256_hex(out.as_bytes()),
        output_bytes: out.len(),
    })
}

fn read_bundle(text: &str) -> Result<Bundle, String> {
    let b: Bundle = serde_json::from_str(text).map_err(|e| e.to_string())?;
    let p = &b.payload;
    // Require explicit nulls. Optional fields omitted must not verify as null.
    if b.schema != SCHEMA
        || p.provenance != provenance(p.kind)
        || serde_json::from_str::<Value>(text).map_err(|e| e.to_string())? != json!(b)
    {
        return Err("invalid experiment schema or provenance".into());
    }
    if digest(p) != b.sha256 {
        return Err("experiment SHA-256 mismatch".into());
    }
    p.build.validate()?;
    for a in std::iter::once(&p.intervention).chain(p.control.iter()) {
        let (subject, seed) = inputs(p.kind, &a.input_json)?;
        if !hex(&a.output_sha256, 64)
            || a.output_bytes == 0
            || subject != p.subject
            || seed != a.seed
        {
            return Err("inconsistent experiment arm".into());
        }
    }
    Ok(b)
}

fn verify(eng: &ResearchEngine, build: Build, text: &str, replay: bool) -> Result<Value, String> {
    build.current()?;
    let b = read_bundle(text)?;
    let p = &b.payload;
    let old = json!(p.build);
    let now = json!(build);
    let diffs: Vec<_> = old
        .as_object()
        .unwrap()
        .keys()
        .filter(|k| old[*k] != now[*k])
        .collect();
    if !diffs.is_empty() {
        return Ok(json!({"status":"build_drift","differences":diffs,
        "expected":old,"actual":now,"replayed":false}));
    }
    if !replay {
        return Ok(json!({"status":"verified","bundle":b,"replayed":false}));
    }
    let mut answer = json!({"status":"exact","control_json":null,"replayed":true});
    for (key, a) in [
        ("intervention_json", Some(&p.intervention)),
        ("control_json", p.control.as_ref()),
    ] {
        if let Some(a) = a {
            let output = run(eng, p.kind, &a.input_json)?;
            let actual = sha256_hex(output.as_bytes());
            if actual != a.output_sha256 || output.len() != a.output_bytes {
                return Ok(
                    json!({"status":"result_drift","arm":key,"actual_sha256":actual,
                    "expected_sha256":a.output_sha256,"expected_bytes":a.output_bytes,"actual_bytes":output.len()}),
                );
            }
            answer[key] = Value::String(output);
        }
    }
    Ok(answer)
}

pub(crate) fn dispatch(eng: &ResearchEngine, raw: &str) -> Result<Value, String> {
    let r: Request = serde_json::from_str(raw).map_err(|e| e.to_string())?;
    match r.experiment {
        Command::Identity => Ok(json!({"schema":SCHEMA,"git_commit":revision()})),
        Command::Export {
            build,
            kind,
            input_json,
            control_json,
        } => {
            build.current()?;
            let (subject, _) = inputs(kind, &input_json)?;
            let intervention = record(eng, kind, input_json, &subject)?;
            let control = control_json
                .map(|c| record(eng, kind, c, &subject))
                .transpose()?;
            let payload = Payload {
                kind,
                build,
                subject,
                intervention,
                control,
                provenance: provenance(kind),
            };
            Ok(json!({"schema":SCHEMA,"sha256":digest(&payload),"payload":payload}))
        }
        Command::Import { build, bundle_json } => verify(eng, build, &bundle_json, false),
        Command::Replay { build, bundle_json } => verify(eng, build, &bundle_json, true),
    }
}
