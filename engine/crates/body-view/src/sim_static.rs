//! WASM entry points of the pure-Rust simulators: the Molecular Sandbox and whole-body homeostasis.
//! The page fetches the static routes once (`human1_core.json`, `gene_bridge.json`, `cascades_static.json`,
//! `turnover_kinetics.json`), hands them to `*_load`, and from then on every request is a function call here. There is
//! no HTTP API, no Python and no SciPy behind any of it. Requests and answers are the JSON of the old HTTP routes.
use body_core::homeostasis::Homeostasis;
use body_core::molecular::{parse_request, Molecular};
use body_core::research::ResearchEngine;
use serde_json::Value;
use std::cell::RefCell;
use wasm_bindgen::prelude::*;

thread_local! {
    static MOL: RefCell<Option<Molecular>> = const { RefCell::new(None) };
    static HOME: RefCell<Option<Homeostasis>> = const { RefCell::new(None) };
    static RESEARCH: RefCell<Option<ResearchEngine>> = const { RefCell::new(None) };
}

fn now_ms() -> f64 {
    web_sys::window().and_then(|w| w.performance()).map(|p| p.now()).unwrap_or(0.0)
}

fn to_json(v: Value) -> Result<String, String> {
    serde_json::to_string(&v).map_err(|e| e.to_string())
}

fn molecular<R>(f: impl FnOnce(&Molecular) -> Result<R, String>) -> Result<R, JsValue> {
    MOL.with(|m| match m.borrow().as_ref() {
        Some(m) => f(m).map_err(|e| JsValue::from_str(&e)),
        None => Err(JsValue::from_str("Molecular data not loaded (call molecular_load first)")),
    })
}

/// Load the three static molecular routes (human1_core.json, gene_bridge.json, cascades_static.json).
#[wasm_bindgen]
pub fn molecular_load(core: &str, bridge: &str, cascades: &str) -> Result<(), JsValue> {
    let m = Molecular::from_json(core, bridge, cascades).map_err(|e| JsValue::from_str(&e))?;
    MOL.with(|s| *s.borrow_mut() = Some(m));
    Ok(())
}

#[wasm_bindgen]
pub fn molecular_loaded() -> bool {
    MOL.with(|m| m.borrow().is_some())
}

/// the `molecular` `catalog` request as a JSON string.
#[wasm_bindgen]
pub fn molecular_catalog() -> Result<String, JsValue> {
    molecular(|m| to_json(m.catalog()))
}

/// the `molecular` `perturb` request: `{subject, organ, gene, fold}` -> the same JSON the Python route returned.
#[wasm_bindgen]
pub fn molecular_perturb(json: &str) -> Result<String, JsValue> {
    molecular(|m| parse_request(json).and_then(|v| m.perturb(&v)).and_then(to_json))
}

/// the `molecular` `tme` request: `{subject, organ, genotype, drug}` -> the 3D tumour profile.
#[wasm_bindgen]
pub fn molecular_tme(json: &str) -> Result<String, JsValue> {
    molecular(|m| parse_request(json).and_then(|v| m.tme(&v)).and_then(to_json))
}

/// Load the static homeostasis kinetics (turnover_kinetics.json).
#[wasm_bindgen]
pub fn homeostasis_load(kinetics: &str) -> Result<(), JsValue> {
    let h = Homeostasis::from_json(kinetics).map_err(|e| JsValue::from_str(&e))?;
    HOME.with(|s| *s.borrow_mut() = Some(h));
    Ok(())
}

#[wasm_bindgen]
pub fn homeostasis_loaded() -> bool {
    HOME.with(|h| h.borrow().is_some())
}

fn home(action: &str, json: Option<&str>) -> Result<String, JsValue> {
    HOME.with(|h| {
        let h = h.borrow();
        let Some(h) = h.as_ref() else { return Err(JsValue::from_str("Homeostasis data not loaded (call homeostasis_load first)")) };
        let t0 = now_ms();
        let r = (|| -> Result<Value, String> {
            if action == "catalog" {
                return h.catalog();
            }
            let obj: Value = serde_json::from_str(json.unwrap_or("{}")).map_err(|e| format!("malformed JSON: {e}"))?;
            MOL.with(|m| {
                let m = m.borrow();
                let mut v = h.dispatch(action, &obj, m.as_ref().and_then(|m| m.blood_life_days), m.as_ref())?;
                // like the Python route, report the compute time (a whole number of microseconds is plenty)
                if let Some(map) = v.as_object_mut() {
                    map.insert("elapsed_ms".into(), serde_json::json!(((now_ms() - t0) * 100.0).round() / 100.0));
                }
                Ok(v)
            })
        })();
        r.and_then(to_json).map_err(|e| JsValue::from_str(&e))
    })
}

/// the `homeostasis` `catalog` request
#[wasm_bindgen]
pub fn homeostasis_catalog() -> Result<String, JsValue> {
    home("catalog", None)
}
/// the `homeostasis` `turnover` request: whole-body cell and biomass turnover ledger.
#[wasm_bindgen]
pub fn homeostasis_turnover(json: &str) -> Result<String, JsValue> {
    home("turnover", Some(json))
}
/// the `homeostasis` `epidermis` request: four-compartment keratinocyte conveyor and barrier recovery.
#[wasm_bindgen]
pub fn homeostasis_epidermis(json: &str) -> Result<String, JsValue> {
    home("epidermis", Some(json))
}
/// the `homeostasis` `appendages` request: hair follicle cycle and nail growth.
#[wasm_bindgen]
pub fn homeostasis_appendages(json: &str) -> Result<String, JsValue> {
    home("appendages", Some(json))
}
/// the `homeostasis` `wound` request: nine-state wound repair and ECM turnover.
#[wasm_bindgen]
pub fn homeostasis_wound(json: &str) -> Result<String, JsValue> {
    home("wound", Some(json))
}

fn research<R>(f: impl FnOnce(&ResearchEngine) -> Result<R, String>) -> Result<R, JsValue> {
    RESEARCH.with(|r| match r.borrow().as_ref() {
        Some(eng) => f(eng).map_err(|e| JsValue::from_str(&e)),
        None => Err(JsValue::from_str("Research engine not loaded (call research_load first)")),
    })
}

/// Load the unified offline research routes (`research_graph.json`, `signatures_and_drugs.json`).
#[wasm_bindgen]
pub fn research_load(graph_json: &str, catalog_json: &str) -> Result<(), JsValue> {
    let eng = ResearchEngine::from_json(graph_json, catalog_json).map_err(|e| JsValue::from_str(&e))?;
    RESEARCH.with(|s| *s.borrow_mut() = Some(eng));
    Ok(())
}

/// Optionally attach the offline SciPy-baked multi-organ ODE bridges (`ode_bridges.json`) to the loaded research engine.
#[wasm_bindgen]
pub fn research_load_odes(ode_json: &str) -> Result<(), JsValue> {
    RESEARCH.with(|r| match r.borrow_mut().as_mut() {
        Some(eng) => eng.load_ode_bridges(ode_json).map_err(|e| JsValue::from_str(&e)),
        None => Err(JsValue::from_str("Research engine not loaded (call research_load first)")),
    })
}

#[wasm_bindgen]
pub fn research_has_odes() -> bool {
    RESEARCH.with(|r| r.borrow().as_ref().map(|e| e.has_ode_bridges()).unwrap_or(false))
}

#[wasm_bindgen]
pub fn research_loaded() -> bool {
    RESEARCH.with(|r| r.borrow().is_some())
}

#[wasm_bindgen]
pub fn research_catalog() -> Result<String, JsValue> {
    research(|eng| to_json(eng.catalog()))
}

#[wasm_bindgen]
pub fn research_run(req_json: &str) -> Result<String, JsValue> {
    research(|eng| eng.run_json_string(req_json))
}

#[wasm_bindgen]
pub fn research_sweep_2d(req_json: &str) -> Result<String, JsValue> {
    research(|eng| eng.sweep_2d_json(req_json).and_then(to_json))
}

/// Unified per-organ native tissue-microenvironment snapshot (fibroblasts/CAFs, ECM/LOX/BM,
/// vasculature/hypoxia, 4 immune shields, metastatic escape gates, and optional flora).
#[wasm_bindgen]
pub fn research_organ_microenv_state(req_json: &str, organ_id: &str) -> Result<String, JsValue> {
    research(|eng| eng.organ_microenv_state_json(req_json, organ_id).and_then(to_json))
}

/// Unified living-body cellular remodeling & organism-clock step (smoking/PM2.5 lung remodeling,
/// MI & recurrent-MI cardiac scar/remodeling, coupled oncology/stroma, circulating-cell vascular
/// transport manifest, and normalized [0..1] per-organ 3D cell-generator tile parameters).
#[wasm_bindgen]
pub fn living_body_step(req_json: &str) -> Result<String, JsValue> {
    research(|eng| body_core::living_body::step_string(eng, req_json))
}

/// Normalized [0..1] 3D cell-generator remodeling parameters for a single organ in the living body.
#[wasm_bindgen]
pub fn living_body_organ_tile_params(req_json: &str, organ_id: &str) -> Result<String, JsValue> {
    research(|eng| {
        body_core::living_body::organ_tile_params_json(eng, req_json, organ_id).and_then(to_json)
    })
}

/// Deterministic virtual patient cohort (N = 10..=500, default 200) outputting p05/p25/median/p75/p95/mean
/// clinical, closed-loop physiological, and PK/barrier/occupancy prediction bands.
#[wasm_bindgen]
pub fn living_body_cohort(req_json: &str) -> Result<String, JsValue> {
    research(|eng| body_core::cohort::run_cohort_json(eng, req_json).and_then(to_json))
}

/// Real clinical-unit (`mg/L`, `0-24 h`) microvascular PK time-course coupling living-body closed-loop
/// physiology directly into `body_core::gen::drugflow::{PkInput, DrugParams}`.
#[wasm_bindgen]
pub fn living_body_micro_pk_profile(req_json: &str, drug_id: &str) -> Result<String, JsValue> {
    research(|eng| {
        body_core::living_body::micro_pk_profile_json(eng, req_json, drug_id).and_then(to_json)
    })
}

/// Deterministic longitudinal patient replay (`kc_longitudinal_v3`) with integer microsecond clock,
/// 3-source SplitMix64 RNG separation, single primary residence enforcement, read-only sample
/// invariance, and legacy v1/v2 checkpoint migration without fabricating history.
#[wasm_bindgen]
pub fn longitudinal_replay_json(req_json: &str) -> Result<String, JsValue> {
    body_core::longitudinal::replay_longitudinal_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// Alternative timeline fork comparison (matched virtual twins sharing exact pre-fork prefix digest
/// and persistent personal RNG draws, diverging cleanly post-fork).
#[wasm_bindgen]
pub fn longitudinal_fork_compare_json(req_json: &str) -> Result<String, JsValue> {
    body_core::longitudinal::fork_compare_longitudinal_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// Validate a v3 longitudinal checkpoint (or migrate a legacy v1/v2 `LifeCheckpoint`) fail-closed.
#[wasm_bindgen]
pub fn longitudinal_checkpoint_validate_json(req_json: &str) -> Result<String, JsValue> {
    body_core::longitudinal::validate_checkpoint_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// Competing-risk follow-up accounting & Aalen-Johansen cumulative incidence reconciliation across
/// observed deaths, administrative cutoffs, and loss to follow-up.
#[wasm_bindgen]
pub fn longitudinal_followup_accounting_json(req_json: &str) -> Result<String, JsValue> {
    body_core::longitudinal::followup_accounting_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// B1: Pure recovery observation adapter, Halm stability evaluator, functional deficit projection,
/// structural floor deduplication & Herridge/Iwashyna outcome adapters.
#[wasm_bindgen]
pub fn recovery_evaluate_json(req_json: &str) -> Result<String, JsValue> {
    body_core::recovery::recovery_evaluate_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// B2: Ordinary illness across life classifier, VaricellaHistory (18th-birthday convention) &
/// opt-in versioned rate-table piecewise intensity generator.
#[wasm_bindgen]
pub fn lifetime_events_evaluate_json(req_json: &str) -> Result<String, JsValue> {
    body_core::lifetime_events::lifetime_events_evaluate_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// B3: Adult acute inpatient NHSN 2025 CAUTI/CLABSI surveillance, daily census denominator &
/// Staphylococcus cross-tabulation replay.
#[wasm_bindgen]
pub fn hospital_events_replay_json(req_json: &str) -> Result<String, JsValue> {
    body_core::hospital_events::hospital_events_replay_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// B4: DEFRA AURN frozen urban-background snapshot & manual air quality exposure resolver.
#[wasm_bindgen]
pub fn environment_exposure_resolve_json(req_json: &str) -> Result<String, JsValue> {
    body_core::environment_exposure::environment_exposure_resolve_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// C1: Inherited genetic profile CPIC v1 translation & four-namespace isolation.
#[wasm_bindgen]
pub fn genetic_profile_evaluate_json(req_json: &str) -> Result<String, JsValue> {
    body_core::genetic_profile::genetic_profile_evaluate_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// C1: 2x2 controlled paired virtual-twin PGx contrast (`G0 vs G1` x `M0 vs M1`) via single-owner PK.
#[wasm_bindgen]
pub fn genetic_profile_paired_contrast_json(req_json: &str) -> Result<String, JsValue> {
    research(|eng| {
        body_core::genetic_profile::genetic_profile_paired_contrast_json(eng, req_json)
            .and_then(to_json)
    })
}

/// C2: Append-only vaccination ledger `as_of` view & assay-specific laboratory observation summary.
#[wasm_bindgen]
pub fn immune_history_evaluate_json(req_json: &str) -> Result<String, JsValue> {
    body_core::immune_history::immune_history_evaluate_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// C3: Longitudinal 7-field immune ageing observation, same-person vs different-people intervals
/// & single-link residualised CRP forecast ablation.
#[wasm_bindgen]
pub fn immune_age_evaluate_json(req_json: &str) -> Result<String, JsValue> {
    body_core::immune_age::immune_age_evaluate_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// D1: 28-joint RA examination, exact CDAI scoring, longitudinal activity & structural damage.
#[wasm_bindgen]
pub fn arthritis_evaluate_json(req_json: &str) -> Result<String, JsValue> {
    body_core::arthritis::evaluate_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// D1: Subject-specific audited 28-joint anatomical binding map.
#[wasm_bindgen]
pub fn arthritis_joint_map_json(req_json: &str) -> Result<String, JsValue> {
    body_core::arthritis::joint_map_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}

/// D2: Opt-in ulcerative colitis longitudinal 3-track episode, relapse & ablation evaluator.
#[wasm_bindgen]
pub fn inflammation_course_evaluate_json(req_json: &str) -> Result<String, JsValue> {
    body_core::inflammation_course::evaluate_json(req_json)
        .and_then(to_json)
        .map_err(|e| JsValue::from_str(&e))
}
