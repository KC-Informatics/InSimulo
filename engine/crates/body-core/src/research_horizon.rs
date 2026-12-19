//! Scenario projections, separate from the independently sampled ODE curves.
//! All gains, combination rules, and time constants are illustrative. The
//! evidence IDs give time-scale context, never patient-specific effect sizes.
// Keep the graph solver independent of the timeline. The public API
// stays body_core::research::ResearchEngine, including in WASM builds.
#[path = "research.rs"]
pub mod network;
#[path = "research_oncology.rs"]
pub mod oncology;
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

const DAYS: [u32; 7] = [1, 7, 30, 180, 365, 1825, 3650];

#[derive(Debug, Clone, Deserialize)]
struct SignatureDef {
    id: String,
    organ: String,
    matched_drug: Option<String>,
    #[serde(default)]
    genes: BTreeMap<String, f64>,
}

#[derive(Debug, Clone, Deserialize, serde::Serialize)]
struct DrugInput {
    id: String,
    #[serde(default = "one")]
    dose_scale: f64,
    #[serde(default)]
    start_day: f64,
}

fn one() -> f64 {
    1.
}
#[derive(Debug, Clone, Deserialize, serde::Serialize)]
struct RunRequest {
    #[serde(default)]
    tumour_assay: Option<crate::functional_regulation::Assay>,
    #[serde(default)]
    tumour_memory: Option<crate::functional_regulation::Mixture>,
    #[serde(default = "one")]
    horizon_days: f64,
    // Added separately to keys that cannot split the timeline.
    #[serde(default, skip_serializing)]
    exact_horizon_days: Option<f64>,
    #[serde(default)]
    dense_oncology_grid: bool,
    #[serde(default)]
    genes: BTreeMap<String, f64>,
    #[serde(default)]
    drugs: Vec<DrugInput>,
    signature: Option<String>,
    // Keep every forwarded graph input, including subject, microbiome,
    // diet and physical state, in canonical order in the same parse.
    #[serde(flatten)]
    graph_inputs: BTreeMap<String, Value>,
}

#[derive(Debug, Clone)]
struct DrugMeta {
    class: String,
    targets: BTreeMap<String, f64>,
}

// The graph and bridge configuration are immutable within one generation.
// Clones can share it. A reload replaces the token, including on other threads.
use std::{cell::RefCell, collections::VecDeque, rc::Rc, sync::Arc};

struct ProjectionPlan {
    generation: Arc<()>,
    split: bool,
    key: Vec<u8>,
    graph: Arc<Value>,
    genes: BTreeMap<String, f64>,
    prefix: RefCell<Option<oncology::Prefix>>,
    last: RefCell<Option<(u64, Arc<Value>)>>,
}

thread_local! {
    static PLANS: RefCell<VecDeque<Rc<ProjectionPlan>>> = const { RefCell::new(VecDeque::new()) };
}

// The host borrows the large gene/assay arrays. Only the exact-day
// oncology projection changes between observations within a preset.
pub(crate) struct HostProjection {
    graph: Arc<Value>,
    timeline: Option<Arc<Value>>,
}

impl HostProjection {
    pub(crate) fn get(&self, key: &str) -> Option<&Value> {
        if key == "long_horizon" && self.timeline.is_some() {
            self.timeline.as_deref()
        } else {
            self.graph.get(key)
        }
    }
}

impl std::ops::Index<&str> for HostProjection {
    type Output = Value;
    fn index(&self, key: &str) -> &Value {
        self.get(key).unwrap_or(&Value::Null)
    }
}

#[derive(Clone, Debug)]
pub struct ResearchEngine {
    generation: Arc<()>,
    expanded: network::ResearchEngine,
    original: Option<Box<network::ResearchEngine>>,
    added: BTreeSet<String>,
    extra_drugs: BTreeSet<String>,
    cancers: BTreeMap<String, SignatureDef>,
    drug_meta: BTreeMap<String, DrugMeta>,
}

// Older engines have only the Value API. An engine with a native fast
// serializer takes precedence over this fallback in Rust method lookup.
#[allow(dead_code)]
trait SerializeRun {
    fn run_json_string(&self, raw: &str) -> Result<String, String>;
}
impl SerializeRun for network::ResearchEngine {
    fn run_json_string(&self, raw: &str) -> Result<String, String> {
        serde_json::to_string(&self.run_json(raw)?).map_err(|e| e.to_string())
    }
}

impl ResearchEngine {
    // Recover the original network once on load. Additional neighbours
    // change fan-out normalization even in existing single-day queries.
    // The graph passed through network::from_json is schema-checked.

    pub fn from_json(graph_json: &str, catalog_json: &str) -> Result<Self, String> {
        let expanded = network::ResearchEngine::from_json(graph_json, catalog_json)?;
        let mut graph: Value = serde_json::from_str(graph_json).map_err(|e| e.to_string())?;
        let mut catalog: Value = serde_json::from_str(catalog_json).map_err(|e| e.to_string())?;
        let added: BTreeSet<String> = graph
            .get("extension_symbols")
            .map(|v| serde_json::from_value(v.clone()))
            .transpose()
            .map_err(|e| e.to_string())?
            .unwrap_or_default();
        if added.iter().any(|g| graph["genes"].get(g).is_none()) {
            return Err("unknown extension gene".into());
        }
        let mut drug_meta = BTreeMap::new();
        for d in catalog["drugs"].as_array().unwrap() {
            if let Some(id) = d["id"].as_str() {
                let class = d["class"].as_str().unwrap_or("").to_owned();
                let mut targets = BTreeMap::new();
                if let Some(obj) = d["targets"].as_object() {
                    for (k, v) in obj {
                        if let Some(val) = v.as_f64() {
                            targets.insert(k.to_uppercase(), val);
                        }
                    }
                }
                drug_meta.insert(id.to_owned(), DrugMeta { class, targets });
            }
        }
        let mut extra_drugs = BTreeSet::new();
        let mut cancers = BTreeMap::new();
        for s in catalog["signatures"].as_array().unwrap() {
            if s["category"] == "cancer" {
                let info: SignatureDef =
                    serde_json::from_value(s.clone()).map_err(|e| e.to_string())?;
                if let Some(id) = &info.matched_drug {
                    if !catalog["drugs"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .any(|d| d["id"] == *id)
                    {
                        return Err("unknown matched drug".into());
                    }
                }
                cancers.insert(info.id.clone(), info);
            }
        }
        let original = if added.is_empty() {
            None
        } else {
            let mut linked = BTreeSet::new();
            graph["edges"].as_array_mut().unwrap().retain(|e| {
                let src = e["src"].as_str().unwrap();
                let dst = e["dst"].as_str().unwrap();
                if added.contains(src) || added.contains(dst) {
                    return false;
                }
                linked.insert(src.to_owned());
                linked.insert(dst.to_owned());
                true
            });
            graph["genes"].as_object_mut().unwrap().retain(|g, v| {
                if !linked.contains(g) && v["organ_hook"].is_null() {
                    v["evidence_tier"] = json!("read_only_hpa");
                }
                !added.contains(g)
            });
            catalog["signatures"]
                .as_array_mut()
                .unwrap()
                .retain(|s| s["category"] != "cancer");
            catalog["drugs"].as_array_mut().unwrap().retain(|d| {
                let extra = d["targets"]
                    .as_object()
                    .unwrap()
                    .keys()
                    .any(|g| added.contains(g));
                if extra {
                    extra_drugs.insert(d["id"].as_str().unwrap().to_owned());
                }
                !extra
            });
            Some(Box::new(network::ResearchEngine::from_json(
                &graph.to_string(),
                &catalog.to_string(),
            )?))
        };
        Ok(Self {
            generation: Default::default(),
            expanded,
            original,
            added,
            extra_drugs,
            cancers,
            drug_meta,
        })
    }
    pub fn from_json_with_odes(g: &str, c: &str, o: Option<&str>) -> Result<Self, String> {
        let mut e = Self::from_json(g, c)?;
        if let Some(doc) = o {
            e.load_ode_bridges(doc)?;
        }
        Ok(e)
    }
    pub fn load_ode_bridges(&mut self, doc: &str) -> Result<(), String> {
        self.generation = Default::default();
        if let Some(orig) = &mut self.original {
            orig.load_ode_bridges(doc)?;
        }
        self.expanded.load_ode_bridges(doc)
    }
    pub fn has_ode_bridges(&self) -> bool {
        self.expanded.has_ode_bridges()
    }
    pub fn catalog(&self) -> Value {
        self.expanded.catalog()
    }

    pub(crate) fn has_gene(&self, symbol: &str) -> bool {
        self.expanded.has_gene(symbol)
    }
    fn select_for_drugs(&self, q: &RunRequest, drug_ids: &[&str]) -> &network::ResearchEngine {
        if q.signature
            .as_ref()
            .is_some_and(|id| self.cancers.contains_key(id))
            || q.genes
                .keys()
                .any(|g| self.added.contains(&g.trim().to_uppercase()))
            || drug_ids.iter().any(|id| self.extra_drugs.contains(*id))
        {
            return &self.expanded;
        }
        self.original.as_deref().unwrap_or(&self.expanded)
    }
    fn select(&self, q: &RunRequest) -> &network::ResearchEngine {
        let ids: Vec<&str> = q.drugs.iter().map(|d| d.id.as_str()).collect();
        self.select_for_drugs(q, &ids)
    }
    // Only immediate single-subject cancer regimens can split graph and
    // timeline. Delayed stages blend gene values at the exact observation.
    fn plan(&self, raw: &str, q: &RunRequest, host: bool)
        -> Result<Option<Rc<ProjectionPlan>>, String>
    {
        if raw.len() > 8192 { return Ok(None); }
        let subject = q.graph_inputs.get("subject").and_then(Value::as_str);
        let split = matches!(subject, Some("female_ref" | "male_ref"))
            && q.signature.as_ref().is_some_and(|id| self.cancers.contains_key(id))
            && q.drugs.iter().all(|d| d.start_day == 0.);
        if !host && !split { return Ok(None); }
        let exact = if split { None } else { q.exact_horizon_days };
        let key = serde_json::to_vec(&(q, exact)).map_err(|e| e.to_string())?;
        if let Some(hit) = PLANS.with_borrow_mut(|lru| {
            let i = lru.iter().position(|p| Arc::ptr_eq(&self.generation, &p.generation)
                && p.key == key)?;
            let hit = lru.remove(i)?;
            lru.push_front(hit.clone());
            Some(hit)
        }) {
            return Ok(Some(hit));
        }
        // Unsplit plans are keyed by the entire exact host request.
        let mut graph = if split { self.select(q).run_json(raw)? } else { self.run_json(raw)? };
        let genes = if split { extract_gene_map_from_row(&graph) } else { BTreeMap::new() };
        if !split {
            let mut reduced = json!({});
            for key in ["propagated_genes", "flora_profile"] {
                reduced[key] = graph[key].take();
            }
            if graph["long_horizon"].get("oncology").is_some() {
                reduced["long_horizon"]["oncology"] = graph["long_horizon"]["oncology"].take();
            }
            if graph["microbiome_delta"].get("flora_profile").is_some() {
                reduced["microbiome_delta"]["flora_profile"] = graph["microbiome_delta"]["flora_profile"].take();
            }
            graph = reduced;
        }
        let plan = Rc::new(ProjectionPlan {
            generation: self.generation.clone(), split, key, graph: Arc::new(graph), genes,
            prefix: RefCell::new(None), last: RefCell::new(None),
        });
        PLANS.with_borrow_mut(|lru| {
            if lru.len() == 16 { lru.pop_back(); }
            lru.push_front(plan.clone());
        });
        Ok(Some(plan))
    }

    fn project_cancer(&self, q: &RunRequest, plan: &ProjectionPlan, row: &mut Value, host: bool)
        -> Result<(), String>
    {
        let inputs = q.genes.iter().map(|(g, f)| (g.trim().to_uppercase(), f.log2())).collect();
        apply(row, q, self.cancers.get(q.signature.as_ref().unwrap()), &self.drug_meta,
              &inputs, &|_, sym| plan.genes.get(sym).copied().unwrap_or(0.),
              host, Some(&mut plan.prefix.borrow_mut()))
    }

    pub(crate) fn host_projection(&self, request: &str) -> Result<HostProjection, String> {
        // These requests are canonical JSON produced by living_body.
        let q: RunRequest = serde_json::from_str(request).map_err(|e| e.to_string())?;
        if q.exact_horizon_days.is_some_and(|x| !(0.0..=3650.).contains(&x)) {
            return Err("exact_horizon_days must be finite and within 0..=3650".into());
        }
        let Some(plan) = self.plan(request, &q, true)? else {
            return Ok(HostProjection { graph: Arc::new(self.run_json(request)?), timeline: None });
        };
        let graph = plan.graph.clone();
        if !plan.split {
            return Ok(HostProjection { graph, timeline: None });
        }
        let t = q.exact_horizon_days.unwrap_or(q.horizon_days).to_bits();
        if let Some((_, hit)) = plan.last.borrow().as_ref().filter(|(k, _)| *k == t) {
            return Ok(HostProjection { graph, timeline: Some(hit.clone()) });
        }
        // Recycle the owned document only when the preceding caller has
        // released it. Never mutate an observation still held by a caller.
        let mut row = json!({"subject":graph["subject"], "organ_impacts":[]});
        if let Some(old) = plan.last.borrow_mut().take().and_then(|(_, v)| Arc::try_unwrap(v).ok()) {
            row["long_horizon"] = old;
        }
        self.project_cancer(&q, &plan, &mut row, true)?;
        let timeline = Arc::new(row["long_horizon"].take());
        *plan.last.borrow_mut() = Some((t, timeline.clone()));
        Ok(HostProjection { graph, timeline: Some(timeline) })
    }

    pub fn run_json(&self, raw: &str) -> Result<Value, String> {
        let q: RunRequest =
            serde_json::from_str(raw).map_err(|e| format!("invalid research_run JSON: {e}"))?;
        if q.tumour_assay.is_some() || q.tumour_memory.is_some() {
            crate::functional_regulation::Course::new(
                q.signature.as_deref(),
                q.tumour_assay,
                q.tumour_memory,
                q.drugs
                    .iter()
                    .map(|d| (d.id.as_str(), d.dose_scale, d.start_day)),
            )?;
        }
        for d in &q.drugs {
            if !d.start_day.is_finite() || !(0.0..=3650.0).contains(&d.start_day) {
                return Err(format!(
                    "drug '{}' start_day must be finite and within 0..=3650",
                    d.id
                ));
            }
        }
        if let Some(eh) = q.exact_horizon_days {
            if !eh.is_finite() || !(0.0..=3650.0).contains(&eh) {
                return Err("exact_horizon_days must be finite and within 0..=3650".into());
            }
        }
        let eval_horizon = q.exact_horizon_days.unwrap_or(q.horizon_days);
        if q.signature.as_ref().is_some_and(|id| self.cancers.contains_key(id))
            && q.drugs.iter().all(|d| d.start_day == 0.)
        {
            // Reject duplicate graph fields before canonicalizing external
            // JSON, even when the corresponding well-formed key is warm.
            serde_json::from_str::<network::RunRequest>(raw)
                .map_err(|e| format!("invalid research_run JSON: {e}"))?;
            if let Some(plan) = self.plan(raw, &q, false)? {
                let mut row = plan.graph.as_ref().clone();
                self.project_cancer(&q, &plan, &mut row, false)?;
                return Ok(row);
            }
        }
        let has_delayed = q.drugs.iter().any(|d| d.start_day > 0.0 && d.dose_scale > 0.0);
        let has_active_delayed = q
            .drugs
            .iter()
            .any(|d| d.start_day > 0.0 && d.start_day < eval_horizon && d.dose_scale > 0.0);

        let rewrite_drugs = |entries: &[(String, f64)]| -> Result<String, String> {
            let mut doc: Value =
                serde_json::from_str(raw).map_err(|e| format!("invalid research_run JSON: {e}"))?;
            if let Some(obj) = doc.as_object_mut() {
                obj.insert(
                    "drugs".into(),
                    json!(entries
                        .iter()
                        .map(|(id, sc)| json!({"id": id, "dose_scale": sc}))
                        .collect::<Vec<_>>()),
                );
            }
            Ok(doc.to_string())
        };

        let (mut r, stage_rows_owned): (Value, Vec<(f64, Vec<f64>, Value)>) = if !has_delayed {
            (self.select(&q).run_json(raw)?, Vec::new())
        } else {
            let base_entries: Vec<(String, f64)> = q
                .drugs
                .iter()
                .filter(|d| d.start_day <= 0.0 && d.dose_scale > 0.0)
                .map(|d| (d.id.clone(), d.dose_scale))
                .collect();
            let base_ids: Vec<&str> = base_entries.iter().map(|(id, _)| id.as_str()).collect();
            let raw_base = rewrite_drugs(&base_entries)?;
            let r_base = self.select_for_drugs(&q, &base_ids).run_json(&raw_base)?;

            if !has_active_delayed {
                (r_base, Vec::new())
            } else {
                // Split multi-drug delayed timelines at every distinct active start_day breakpoint
                // strictly < eval_horizon so:
                //   (a) an earlier drug's onset NEVER activates a later drug's genes early, and
                //   (b) terminal propagated_genes blend smoothly from M_0 -> M_1 -> ... -> M_k without
                //       triggering research.rs's 1e-6 pinned_seed graph-membership cliff at +0.00001 d!
                let mut breakpoints: Vec<f64> = q
                    .drugs
                    .iter()
                    .filter(|d| d.dose_scale > 0.0 && d.start_day > 0.0 && d.start_day < eval_horizon)
                    .map(|d| d.start_day)
                    .collect();
                breakpoints.sort_by(|a, b| a.total_cmp(b));
                breakpoints.dedup_by(|a, b| (*a - *b).abs() <= 1e-9);

                let mut stages: Vec<(f64, Vec<f64>, Value)> = Vec::with_capacity(breakpoints.len());
                for s_j in breakpoints {
                    let entries_j: Vec<(String, f64)> = q
                        .drugs
                        .iter()
                        .filter(|d| d.dose_scale > 0.0 && d.start_day <= s_j + 1e-9)
                        .map(|d| (d.id.clone(), d.dose_scale))
                        .collect();
                    let ids_j: Vec<&str> = entries_j.iter().map(|(id, _)| id.as_str()).collect();
                    let raw_j = rewrite_drugs(&entries_j)?;
                    let r_j = self.select_for_drugs(&q, &ids_j).run_json(&raw_j)?;
                    let taus_j: Vec<f64> = q
                        .drugs
                        .iter()
                        .filter(|d| d.dose_scale > 0.0 && (d.start_day - s_j).abs() <= 1e-9)
                        .map(|d| oncology::drug_pd_onset_tau_days(&d.id))
                        .collect();
                    stages.push((s_j, taus_j, r_j));
                }

                let mut blended = r_base.clone();
                if blended["subject"] == "both" {
                    let f_stages: Vec<(f64, &[f64], &Value)> = stages
                        .iter()
                        .map(|(s, ts, v)| (*s, ts.as_slice(), &v["female_ref"]))
                        .collect();
                    let m_stages: Vec<(f64, &[f64], &Value)> = stages
                        .iter()
                        .map(|(s, ts, v)| (*s, ts.as_slice(), &v["male_ref"]))
                        .collect();
                    blend_delayed_subject_row(&mut blended["female_ref"], &f_stages, eval_horizon);
                    blend_delayed_subject_row(&mut blended["male_ref"], &m_stages, eval_horizon);
                } else {
                    let s_refs: Vec<(f64, &[f64], &Value)> = stages
                        .iter()
                        .map(|(s, ts, v)| (*s, ts.as_slice(), v))
                        .collect();
                    blend_delayed_subject_row(&mut blended, &s_refs, eval_horizon);
                }
                // Keep r_base as stage 0 reference inside stage_rows_owned? Better: pass r_base alongside!
                let mut all_rows = Vec::with_capacity(stages.len() + 1);
                all_rows.push((0.0_f64, Vec::new(), r_base));
                all_rows.extend(stages);
                (blended, all_rows)
            }
        };

        let c = q.signature.as_ref().and_then(|id| self.cancers.get(id));
        if q.horizon_days == 1. && c.is_none() && q.exact_horizon_days.is_none() {
            return Ok(r);
        }
        let annotate = |row: &mut Value, subject_key: Option<&str>| {
            let v_row = extract_gene_map_from_row(row);
            let (base_map, stage_maps): (
                BTreeMap<String, f64>,
                Vec<(f64, Vec<f64>, BTreeMap<String, f64>)>,
            ) = if stage_rows_owned.is_empty() {
                (v_row, Vec::new())
            } else {
                fn pick_subject<'a>(v: &'a Value, subject_key: Option<&str>) -> &'a Value {
                    match subject_key {
                        Some(k) => &v[k],
                        None => v,
                    }
                }
                let b_map = extract_gene_map_from_row(pick_subject(&stage_rows_owned[0].2, subject_key));
                let s_maps = stage_rows_owned[1..]
                    .iter()
                    .map(|(s_j, taus_j, v)| {
                        (
                            *s_j,
                            taus_j.clone(),
                            extract_gene_map_from_row(pick_subject(v, subject_key)),
                        )
                    })
                    .collect();
                (b_map, s_maps)
            };
            let x_at = |t_day: f64, sym: &str| -> f64 {
                let mut val = base_map.get(sym).copied().unwrap_or(0.0);
                if stage_maps.is_empty() {
                    return val;
                }
                let mut prev = val;
                for (s_j, taus_j, map_j) in &stage_maps {
                    if t_day <= *s_j {
                        break;
                    }
                    let cur = map_j.get(sym).copied().unwrap_or(0.0);
                    let w = taus_j
                        .iter()
                        .map(|&tau| oncology::drug_onset_factor(t_day, *s_j, tau))
                        .fold(0.0_f64, f64::max);
                    val += w * (cur - prev);
                    prev = cur;
                }
                val
            };
            let inputs = q
                .genes
                .iter()
                .map(|(g, f)| (g.trim().to_uppercase(), f.log2()))
                .collect();
            apply(
                row,
                &q,
                c,
                &self.drug_meta,
                &inputs,
                &x_at,
                false,
                None,
            )
        };
        if r["subject"] == "both" {
            annotate(&mut r["female_ref"], Some("female_ref"))?;
            annotate(&mut r["male_ref"], Some("male_ref"))?;
        } else {
            annotate(&mut r, None)?;
        }
        Ok(r)
    }
    pub fn run_json_string(&self, raw: &str) -> Result<String, String> {
        let req: RunRequest =
            serde_json::from_str(raw).map_err(|e| format!("invalid research_run JSON: {e}"))?;
        if req.horizon_days == 1.
            && req.tumour_assay.is_none()
            && req.tumour_memory.is_none()
            && !req
                .signature
                .as_ref()
                .is_some_and(|id| self.cancers.contains_key(id))
        {
            return self.select(&req).run_json_string(raw);
        }
        serde_json::to_string(&self.run_json(raw)?).map_err(|e| e.to_string())
    }
    pub fn sweep_2d_json(&self, raw: &str) -> Result<Value, String> {
        let doc: Value =
            serde_json::from_str(raw).map_err(|e| format!("invalid research_sweep_2d JSON: {e}"))?;
        let req: RunRequest = serde_json::from_value(if doc["base"].is_null() {
            json!({})
        } else {
            doc["base"].clone()
        })
        .map_err(|e| e.to_string())?;
        if !DAYS.iter().any(|&d| f64::from(d) == req.horizon_days) {
            return Err("invalid base horizon_days".into());
        }
        let ext = ["axis_x", "axis_y"].iter().any(|k| {
            doc[*k]["id"].as_str().is_some_and(|id| {
                self.added.contains(&id.to_uppercase()) || self.extra_drugs.contains(id)
            })
        });
        let solver = if ext {
            &self.expanded
        } else {
            self.select(&req)
        };
        solver.sweep_2d_json(raw)
    }

    /// Unified per-organ native microenvironment snapshot (fibroblasts/CAFs, ECM/LOX/BM,
    /// vasculature/hypoxia, 4 immune shields, metastatic escape gates, and optional flora)
    /// for ANY valid organ in the subject's anatomical registry (primary tumour, distant
    /// metastatic niche, fibrotic/inflamed, or healthy homeostatic tissue).
    pub fn organ_microenv_state_json(&self, raw: &str, organ_id: &str) -> Result<Value, String> {
        let target = organ_id.trim().to_lowercase();
        if target.is_empty() {
            return Err("organ_id must not be empty".into());
        }
        validate_known_organ(&target)?;
        let raw_val: Value =
            serde_json::from_str(raw).map_err(|e| format!("invalid research_run JSON: {e}"))?;
        let q: RunRequest =
            serde_json::from_value(raw_val.clone()).map_err(|e| format!("invalid research_run JSON: {e}"))?;
        let subj = raw_val
            .get("subject")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .trim()
            .to_ascii_lowercase();
        if subj == "female_ref" || subj == "male_ref" {
            validate_organ_present_for_subject(&target, &subj)?;
        }
        let r = self.run_json(raw)?;
        if r["subject"] == "both" {
            let f = if organ_present_for_subject(&target, "female_ref") {
                extract_organ_snapshot(&r["female_ref"], &q, &target)
            } else {
                Value::Null
            };
            let m = if organ_present_for_subject(&target, "male_ref") {
                extract_organ_snapshot(&r["male_ref"], &q, &target)
            } else {
                Value::Null
            };
            Ok(json!({
                "subject": "both",
                "organ_id": target,
                "horizon_days": q.horizon_days,
                "female_ref": f,
                "male_ref": m,
            }))
        } else {
            let resolved_subj = r["subject"].as_str().unwrap_or(subj.as_str());
            validate_organ_present_for_subject(&target, resolved_subj)?;
            Ok(extract_organ_snapshot(&r, &q, &target))
        }
    }
}

const SHARED_REGISTRY_ORGANS: &[&str] = &[
    "adipose",
    "adrenal",
    "bone",
    "bone_marrow",
    "brain",
    "breast",
    "colon",
    "eye",
    "gut",
    "heart",
    "kidney",
    "liver",
    "lungs",
    "lymph_nodes",
    "pancreas",
    "skeletal_muscle",
    "skin",
    "spleen",
    "stomach",
    "thyroid",
    "vessels",
];
const MALE_ONLY_REGISTRY_ORGANS: &[&str] = &["prostate", "testis"];
const FEMALE_ONLY_REGISTRY_ORGANS: &[&str] = &["ovary", "uterus", "vagina"];

fn validate_known_organ(organ: &str) -> Result<(), String> {
    if SHARED_REGISTRY_ORGANS.contains(&organ)
        || MALE_ONLY_REGISTRY_ORGANS.contains(&organ)
        || FEMALE_ONLY_REGISTRY_ORGANS.contains(&organ)
    {
        Ok(())
    } else {
        Err(format!(
            "Unknown organ_id '{organ}': not in the reference anatomy registry"
        ))
    }
}

fn organ_present_for_subject(organ: &str, subject: &str) -> bool {
    if SHARED_REGISTRY_ORGANS.contains(&organ) {
        return true;
    }
    match subject {
        "male_ref" => MALE_ONLY_REGISTRY_ORGANS.contains(&organ),
        "female_ref" => FEMALE_ONLY_REGISTRY_ORGANS.contains(&organ),
        _ => false,
    }
}

fn validate_organ_present_for_subject(organ: &str, subject: &str) -> Result<(), String> {
    validate_known_organ(organ)?;
    if organ_present_for_subject(organ, subject) {
        Ok(())
    } else {
        Err(format!(
            "Organ '{organ}' is anatomically absent in subject '{subject}'"
        ))
    }
}

fn last_f64(arr: &Value) -> f64 {
    arr.as_array()
        .and_then(|a| a.last())
        .and_then(|v| v.as_f64())
        .unwrap_or(0.0)
}

fn extract_organ_snapshot(row: &Value, q: &RunRequest, target: &str) -> Value {
    let v: BTreeMap<String, f64> = row["propagated_genes"]
        .as_array()
        .map(|arr| {
            arr.iter()
                .filter_map(|x| {
                    Some((
                        x["symbol"].as_str()?.to_owned(),
                        x["log2_fc"].as_f64()?,
                    ))
                })
                .collect()
        })
        .unwrap_or_default();
    // The graph already respects delayed starts. Native and distant snapshots
    // also receive a direct drug drive, evaluated at the same observation day.
    let day = q.exact_horizon_days.unwrap_or(q.horizon_days);
    let mut seen_drugs = BTreeSet::new();
    let all_drug_scales: Vec<(&str, f64)> = q
        .drugs
        .iter()
        .filter_map(|d| {
            let tau = oncology::drug_pd_onset_tau_days(&d.id);
            let scale = d.dose_scale * oncology::drug_onset_factor(day, d.start_day, tau);
            (scale > 0.0 && seen_drugs.insert(d.id.as_str())).then_some((d.id.as_str(), scale))
        })
        .collect();
    // Normalize gut <-> colon alias BEFORE matching organ_impacts so both keys return identical impacts!
    let canonical_target = if target == "gut" { "colon" } else { target };
    let organ_delta_pct = row["organ_impacts"]
        .as_array()
        .and_then(|arr| {
            let find_id = |id: &str| {
                arr.iter()
                    .find(|x| x["organ_id"].as_str() == Some(id))
                    .and_then(|x| x["delta_pct"].as_f64())
            };
            if canonical_target == "colon" {
                match (find_id("colon"), find_id("gut")) {
                    (Some(c), Some(g)) => Some(if c.abs() >= g.abs() { c } else { g }),
                    (Some(c), None) => Some(c),
                    (None, Some(g)) => Some(g),
                    (None, None) => None,
                }
            } else {
                find_id(canonical_target)
            }
        })
        .unwrap_or(0.0);

    let onc = &row["long_horizon"]["oncology"];

    let mut snap = if onc.is_object() && onc["organ"].as_str() == Some(canonical_target) {
        let tm = &onc["tissue_microenv"];
        let cr = &onc["clonal_relapse"];
        let mt = &onc["metastatic_tropism"];
        json!({
            "organ_id": target,
            "context": "primary_tumour_microenvironment",
            "organ_impact_delta_pct": round3(organ_delta_pct),
            "fibroblasts": {
                "fibroblast_activity": last_f64(&tm["fibroblast_activity"]),
                "caf_activation": last_f64(&tm["caf_activation"]),
                "ecm_collagen": last_f64(&tm["ecm_collagen"]),
                "ecm_stiffness": last_f64(&tm["ecm_stiffness"]),
                "bm_integrity": last_f64(&tm["bm_integrity"]),
            },
            "vasculature": {
                "vessel_density": last_f64(&tm["vessel_density"]),
                "vascular_leakiness": last_f64(&tm["vascular_leakiness"]),
                "hypoxia_index": last_f64(&tm["hypoxia_index"]),
                "angiogenic_switch_day": tm["angiogenic_switch_day"].clone(),
            },
            "immune": {
                "t_cell_effector": last_f64(&tm["t_cell_effector"]),
                "t_cell_infiltration": last_f64(&tm["t_cell_infiltration"]),
                "immune_evasion_index": last_f64(&tm["immune_evasion_index"]),
                "immune_kill_rate": tm["immune_kill_rate"].clone(),
                "shields": tm["shields"].clone(),
            },
            "metastatic_escape": {
                "ctc_flux": last_f64(&tm["ctc_flux"]),
                "drug_penetration_barrier_factor": tm["drug_penetration_barrier_factor"].clone(),
                "gates": tm["escape_gates"].clone(),
                "metastatic_sites_count": mt["sites"].as_array().map_or(0, |s| s.len()),
            },
            "clonal_relapse": {
                "nadir_day": cr["nadir_day"].clone(),
                "nadir_fraction": cr["nadir_fraction"].clone(),
                "relapse_day": cr["relapse_day"].clone(),
                "effective_mutation_rate": cr["effective_mutation_rate"].clone(),
                "end_burden": last_f64(&cr["total_burden_fraction"]),
                "end_resistant": last_f64(&cr["resistant_fraction"]),
            },
            "pmids": crate::tissue_microenv::TME_PMIDS,
            "role": "illustrative_mechanistic_tissue_microenvironment",
        })
    } else if let Some(site) = onc["metastatic_tropism"]["sites"]
        .as_array()
        .and_then(|sites| sites.iter().find(|s| s["organ_id"].as_str() == Some(canonical_target)))
    {
        crate::tissue_microenv::evaluate_distant_metastatic_snapshot_scaled(
            target,
            onc["organ"].as_str().unwrap_or("unspecified"),
            &all_drug_scales,
            organ_delta_pct,
            q.horizon_days,
            site["end_burden"].as_f64().unwrap_or(0.0),
            site["tropism_weight"].as_f64().unwrap_or(0.0),
            site["relapse_driven"].as_bool().unwrap_or(false),
            site["pmid"].as_str().unwrap_or(""),
            &|k| v.get(k).copied().unwrap_or_default(),
        )
    } else {
        crate::tissue_microenv::evaluate_native_organ_snapshot_scaled(
            target,
            &all_drug_scales,
            organ_delta_pct,
            q.horizon_days,
            &|k| v.get(k).copied().unwrap_or_default(),
        )
    };

    if let Some(obj) = snap.as_object_mut() {
        obj.insert("subject".into(), row["subject"].clone());
        obj.insert("horizon_days".into(), json!(q.horizon_days));
        if matches!(target, "colon" | "gut" | "skin") {
            if let Some(flora) = row
                .get("microbiome_delta")
                .and_then(|m| m.get("flora_profile"))
                .or_else(|| row.get("flora_profile"))
            {
                if !flora.is_null() {
                    obj.insert("flora_profile".into(), flora.clone());
                }
            }
        }
    }
    snap
}
fn extract_gene_map_from_row(row: &Value) -> BTreeMap<String, f64> {
    row["propagated_genes"]
        .as_array()
        .map(|arr| {
            arr.iter()
                .filter_map(|x| {
                    Some((
                        x["symbol"].as_str()?.to_owned(),
                        x["log2_fc"].as_f64()?,
                    ))
                })
                .collect()
        })
        .unwrap_or_default()
}

fn round4(x: f64) -> f64 {
    (x * 10000.).round() / 10000.
}

/// Smoothly blend a single-subject `ResearchEngine` row across causal drug-start breakpoints
/// `M_0 -> M_1 -> ... -> M_k` at `eval_horizon` so terminal `propagated_genes` and `organ_impacts`
/// remain strictly C0/C1-continuous across every `start_day` boundary without triggering
/// `research.rs`'s `1e-6` `pinned_seed` graph-membership cliff.
fn blend_delayed_subject_row(
    out: &mut Value,
    stages: &[(f64, &[f64], &Value)],
    eval_horizon: f64,
) {
    if stages.is_empty() {
        return;
    }
    let weights: Vec<f64> = stages
        .iter()
        .map(|(s_j, taus_j, _)| {
            taus_j
                .iter()
                .map(|&tau| oncology::drug_onset_factor(eval_horizon, *s_j, tau))
                .fold(0.0_f64, f64::max)
        })
        .collect();
    if weights.iter().all(|&w| w <= 0.0) {
        return;
    }

    let base_map = extract_gene_map_from_row(out);
    let stage_maps: Vec<BTreeMap<String, f64>> = stages
        .iter()
        .map(|(_, _, row)| extract_gene_map_from_row(row))
        .collect();

    let mut all_syms: BTreeSet<String> = base_map.keys().cloned().collect();
    for m in &stage_maps {
        for k in m.keys() {
            all_syms.insert(k.clone());
        }
    }
    let mut blended_l2: BTreeMap<String, f64> = BTreeMap::new();
    for sym in &all_syms {
        let mut val = base_map.get(sym).copied().unwrap_or(0.0);
        let mut prev = val;
        for (idx, m) in stage_maps.iter().enumerate() {
            let cur = m.get(sym).copied().unwrap_or(0.0);
            val += weights[idx] * (cur - prev);
            prev = cur;
        }
        blended_l2.insert(sym.clone(), val);
    }

    let mut seen_syms = BTreeSet::new();
    if let Some(arr) = out["propagated_genes"].as_array_mut() {
        for entry in arr.iter_mut() {
            if let Some(sym) = entry["symbol"].as_str().map(str::to_owned) {
                seen_syms.insert(sym.clone());
                if let Some(&v) = blended_l2.get(&sym) {
                    entry["log2_fc"] = json!(round4(v));
                    entry["fold_change"] = json!(round4(2.0_f64.powf(v)));
                }
            }
        }
        for (_, _, row) in stages {
            if let Some(s_arr) = row["propagated_genes"].as_array() {
                for entry in s_arr {
                    if let Some(sym) = entry["symbol"].as_str() {
                        if seen_syms.contains(sym) {
                            continue;
                        }
                        let v = blended_l2.get(sym).copied().unwrap_or(0.0);
                        if v.abs() >= 1e-6 {
                            seen_syms.insert(sym.to_owned());
                            let mut cloned = entry.clone();
                            cloned["log2_fc"] = json!(round4(v));
                            cloned["fold_change"] = json!(round4(2.0_f64.powf(v)));
                            arr.push(cloned);
                        }
                    }
                }
            }
        }
    }

    // Blend acute organ_impacts delta_pct smoothly across stages
    let extract_impacts = |row: &Value| -> BTreeMap<String, f64> {
        row["organ_impacts"]
            .as_array()
            .map(|arr| {
                arr.iter()
                    .filter_map(|o| Some((o["organ_id"].as_str()?.to_owned(), o["delta_pct"].as_f64()?)))
                    .collect()
            })
            .unwrap_or_default()
    };
    let base_imp = extract_impacts(out);
    let stage_imps: Vec<BTreeMap<String, f64>> =
        stages.iter().map(|(_, _, row)| extract_impacts(row)).collect();
    let mut seen_organs = BTreeSet::new();
    if let Some(arr) = out["organ_impacts"].as_array_mut() {
        for entry in arr.iter_mut() {
            if let Some(oid) = entry["organ_id"].as_str().map(str::to_owned) {
                seen_organs.insert(oid.clone());
                let mut val = base_imp.get(&oid).copied().unwrap_or(0.0);
                let mut prev = val;
                for (idx, m) in stage_imps.iter().enumerate() {
                    let cur = m.get(&oid).copied().unwrap_or(0.0);
                    val += weights[idx] * (cur - prev);
                    prev = cur;
                }
                let score = round2(val.clamp(-95.0, 95.0));
                entry["delta_pct"] = json!(score);
                entry["direction"] = json!(if score >= 0.0 { "up" } else { "down" });
                entry["label"] = json!(format!("{} ({:+.1} pts)", oid.replace('_', " "), score));
            }
        }
        for (_, _, row) in stages {
            if let Some(s_arr) = row["organ_impacts"].as_array() {
                for entry in s_arr {
                    if let Some(oid) = entry["organ_id"].as_str() {
                        if seen_organs.contains(oid) {
                            continue;
                        }
                        let mut val = base_imp.get(oid).copied().unwrap_or(0.0);
                        let mut prev = val;
                        for (idx, m) in stage_imps.iter().enumerate() {
                            let cur = m.get(oid).copied().unwrap_or(0.0);
                            val += weights[idx] * (cur - prev);
                            prev = cur;
                        }
                        if val.abs() >= 0.8 {
                            seen_organs.insert(oid.to_owned());
                            let score = round2(val.clamp(-95.0, 95.0));
                            let mut cloned = entry.clone();
                            cloned["delta_pct"] = json!(score);
                            cloned["direction"] = json!(if score >= 0.0 { "up" } else { "down" });
                            cloned["label"] =
                                json!(format!("{} ({:+.1} pts)", oid.replace('_', " "), score));
                            arr.push(cloned);
                        }
                    }
                }
            }
        }
    }
}

fn round2(x: f64) -> f64 {
    (x * 100.).round() / 100.
}
fn round3(x: f64) -> f64 {
    (x * 1000.).round() / 1000.
}

fn relax(t: f64, tau: f64) -> f64 {
    -(-t / tau).exp_m1()
}

// Unitless fractional capacity. Identical initial seed for every solid
// scenario. Never treat the value as tumour volume or a survival estimate.
fn burden(t: f64, rate: f64) -> f64 {
    (0.01_f64.ln() * (-t * rate).exp()).exp()
}

fn blend(impacts: &mut Vec<Value>, organ: &str, change: f64, driver: &str) {
    if change.abs() < 0.005 {
        return;
    }
    let row = if let Some(i) = impacts.iter().position(|v| v["organ_id"] == organ) {
        &mut impacts[i]
    } else {
        impacts.push(json!({"organ_id":organ, "unit":"model points","top_genes":[]}));
        impacts.last_mut().unwrap()
    };
    let score = round2((row["delta_pct"].as_f64().unwrap_or_default() + change).clamp(-95., 95.));
    row["delta_pct"] = json!(score);
    row["direction"] = json!(if score >= 0. { "up" } else { "down" });
    row["label"] = json!(format!("{} ({:+.1} pts)", organ.replace('_', " "), score));
    row["primary_driver"] = json!(driver);
    row["driver_tier"] = json!("illustrative_long_horizon_projection");
    row["evidence_tier"] = row["driver_tier"].clone();
}

#[allow(clippy::too_many_arguments)]
fn apply(
    result: &mut Value,
    req: &RunRequest,
    cancer: Option<&SignatureDef>,
    drug_meta: &BTreeMap<String, DrugMeta>,
    inputs: &BTreeMap<String, f64>,
    x_at: &impl Fn(f64, &str) -> f64,
    host_only: bool,
    prefix: Option<&mut Option<oncology::Prefix>>,
) -> Result<(), String> {
    let x_base = |sym: &str| -> f64 { x_at(0.0, sym) };
    let male = result["subject"] == "male_ref";
    let horizon = req.horizon_days;
    if !DAYS.iter().any(|&d| f64::from(d) == horizon) {
        return Err("horizon_days must be one of 1, 7, 30, 180, 365, 1825 or 3650".into());
    }
    let eval_horizon = req.exact_horizon_days.unwrap_or(horizon);
    if horizon == 1. && cancer.is_none() && req.exact_horizon_days.is_none() {
        return Ok(());
    }
    let mut days: Vec<f64> = [
        0., 1., 7., 14., 30., 60., 90., 120., 180., 270., 365., 540., 730., 1095., 1460., 1825.,
        2190., 2555., 2920., 3285., 3650.,
    ]
    .into_iter()
    .take_while(|&t| t <= eval_horizon)
    .collect();
    if days.last().copied().unwrap_or(-1.0) + 1e-9 < eval_horizon {
        days.push(eval_horizon);
    }
    // Optional 30-day sampling grid for smooth 3D timelapse playback (zero effect when false/omitted)
    let mut inserted_midcourse = false;
    if req.dense_oncology_grid && eval_horizon > 30.0 {
        let mut d = 30.0_f64;
        while d < eval_horizon - 1e-6 {
            days.push(d);
            inserted_midcourse = true;
            d += 30.0;
        }
    }
    // Insert fine mid-course transition checkpoints ONLY when a delayed drug actually starts < eval_horizon
    for d in &req.drugs {
        if d.dose_scale > 0.0 && d.start_day > 0.0 && d.start_day < eval_horizon {
            for &off in &[0.0, 3.0, 7.0, 14.0, 30.0, 60.0, 90.0, 120.0, 180.0] {
                let t = d.start_day + off;
                if t > 0.0 && t < eval_horizon {
                    days.push(t);
                    inserted_midcourse = true;
                }
            }
        }
    }
    if inserted_midcourse {
        days.sort_by(|a, b| a.total_cmp(b));
        let mut dedup: Vec<f64> = Vec::with_capacity(days.len());
        for t in days {
            if dedup.last().is_none_or(|&prev| (t - prev).abs() > 1e-6) {
                dedup.push(t);
            }
        }
        days = dedup;
    }
    let organ = cancer.map_or("unspecified", |s| s.organ.as_str());
    let missing = organ == "prostate" && !male;
    // A custom scenario requires explicit gain AND loss. Propagated noise
    // or an isolated growth input cannot silently introduce a tumour.
    let gain = ["KRAS", "BRAF", "MYC", "EGFR", "ERBB2", "FLT3"];
    let loss = ["TP53", "PTEN", "VHL", "APC", "CDKN2A", "BRCA1"];
    let stack = gain.iter().any(|g| inputs.get(*g).is_some_and(|v| *v > 0.))
        && loss.iter().any(|g| inputs.get(*g).is_some_and(|v| *v < 0.));
    let active = !missing && (cancer.is_some() || stack);
    let paired = cancer.and_then(|c| c.matched_drug.as_deref());
    let paired_drug = req
        .drugs
        .iter()
        .find(|d| Some(d.id.as_str()) == paired && d.dose_scale > 0.0);
    let dose = paired_drug.map_or(0., |d| {
        let tau = oncology::drug_pd_onset_tau_days(&d.id);
        d.dose_scale * oncology::drug_onset_factor(eval_horizon, d.start_day, tau)
    });
    let drive = gain.iter().map(|g| x_base(g).max(0.)).sum::<f64>()
        + loss.iter().map(|g| (-x_base(g)).max(0.)).sum::<f64>();
    let base_rate = (1. + 0.35 * (drive / 4.).tanh()) / 730.;
    let rate = base_rate / (1. + dose);
    // Exact analytical causal Gompertz integral I(t) = ∫_0^t (base_rate / (1 + d(u))) du:
    // - When paired drug starts at Day 0 (or is absent): exact legacy `burden(t, rate)`.
    // - When paired drug starts at s_p > 0: strictly untouched untreated burden for ALL t <= s_p,
    //   then C1-smooth exact closed-form integral for t > s_p (zero historical prefix rewriting!).
    let burden_at = |t: f64| -> f64 {
        if let Some(d) = paired_drug {
            if d.start_day > 0.0 {
                if t <= d.start_day {
                    return burden(t, base_rate);
                }
                let tau = oncology::drug_pd_onset_tau_days(&d.id).max(1.0);
                let z = (t - d.start_day) / tau;
                let a = 1.0 + d.dose_scale;
                let int_post = (base_rate * tau / a) * (z + (a - d.dose_scale * (-z).exp()).ln());
                let integral = base_rate * d.start_day + int_post;
                return (0.01_f64.ln() * (-integral).exp()).exp();
            }
        }
        burden(t, rate)
    };
    let solid = organ != "bone_marrow";
    let waste_at = |t: f64| -> f64 {
        let infl = (0.45 * x_at(t, "IL6") + 0.4 * x_at(t, "TNF") + 0.15 * x_at(t, "MSTN")).tanh();
        (0.45 + 0.35 * infl).max(0.)
    };
    let anaemia_at = |t: f64| -> f64 {
        0.4 + 0.3 * (x_at(t, "HAMP") + x_at(t, "IL6")).tanh()
    };
    // For immediate regimens, all samples before the terminal date are
    // identical if the entire preceding date grid matches. Only reuse that
    // prefix; the new endpoint and all event-dependent fields are recomputed.
    let mut prior = if host_only {
        result["long_horizon"]["oncology"].take()
    } else { Value::Null };
    let tail = days.len() - 1;
    let reuse = prior.get("days").and_then(Value::as_array).is_some_and(|old| {
        old.len() == days.len() && old[..tail].iter().zip(&days)
            .all(|(a,b)| a.as_f64() == Some(*b))
    });
    let mut curves = Vec::new();
    let impacts = result["organ_impacts"]
        .as_array_mut()
        .expect("organ impact list");
    let mut add = |id: &str,
                   label: &str,
                   target: &str,
                   tau: f64,
                   signal_fn: &dyn Fn(f64) -> f64,
                   penalty_fn: &dyn Fn(f64) -> f64,
                   pmid: &str| {
        if host_only { return; }
        let series: Vec<f64> = days
            .iter()
            .map(|&day| {
                let systemic = if active {
                    penalty_fn(day) * burden_at(day)
                } else {
                    0.
                };
                round3(55. * relax(day, tau) * (signal_fn(day) - systemic).tanh())
            })
            .collect();
        let end = *series.last().unwrap();
        // Preserve the acute map at day one. Add only accumulated change,
        // with shared targets partitioned between the two linked tissues.
        let scale = if matches!(target, "bone" | "skin") {
            0.5
        } else {
            1.
        };
        let day1_val = series.get(1).copied().unwrap_or(series[0]);
        blend(impacts, target, scale * (end - day1_val), label);
        curves.push(
            json!({"id":id,"label":label,"organ":target,"tau_days":tau,"pmid":pmid,
        "unit":"model points","values":series,"end":end}),
        );
    };
    let zero_fn = |_: f64| 0.;
    let muscle_fn = |t: f64| {
        0.32 * x_at(t, "IGF1") + 0.18 * x_at(t, "GH1") + 0.18 * x_at(t, "MTOR")
            - 0.32 * x_at(t, "MSTN")
    };
    let bone_fn = |t: f64| {
        0.23 * x_at(t, "ESR1")
            - 0.15 * x_at(t, "PTH")
            - 0.18 * x_at(t, "SOST")
            - 0.21 * x_at(t, "TNFSF11")
            + 0.16 * x_at(t, "VDR")
            + 0.07 * x_at(t, "IGF1")
    };
    add(
        "lean",
        "Lean muscle",
        "skeletal_muscle",
        84.,
        &muscle_fn,
        &waste_at,
        "29683914",
    );
    add(
        "trabecular",
        "Trabecular bone",
        "bone",
        180.,
        &bone_fn,
        &zero_fn,
        "10710002",
    );
    add(
        "cortical",
        "Cortical bone",
        "bone",
        730.,
        &bone_fn,
        &zero_fn,
        "10710002",
    );
    let epidermis_fn =
        |t: f64| 0.55 * x_at(t, "EGF") + 0.3 * x_at(t, "FGF7") + 0.15 * x_at(t, "TERT");
    add(
        "epidermis",
        "Epidermal renewal",
        "skin",
        39.,
        &epidermis_fn,
        &zero_fn,
        "6725985",
    );
    let collagen_fn =
        |t: f64| 0.52 * x_at(t, "COL1A1") + 0.28 * x_at(t, "TGFB1") + 0.2 * x_at(t, "LMNA");
    add(
        "collagen",
        "Dermal collagen",
        "skin",
        3650. / 2_f64.ln(),
        &collagen_fn,
        &zero_fn,
        "40716529",
    );
    let hair_fn = |t: f64| 0.5 * x_at(t, "FGF7") + 0.25 * x_at(t, "TERT") + 0.25 * x_at(t, "EGF");
    add(
        "hair",
        "Hair density",
        "skin",
        1095.,
        &hair_fn,
        &zero_fn,
        "29797270",
    );
    let fibrosis_fn = |t: f64| {
        0.35 * x_at(t, "TGFB1") + 0.25 * x_at(t, "CCN2") + 0.2 * x_at(t, "LOX") + 0.2 * x_at(t, "FN1")
    };
    add(
        "fibrosis",
        "Fibrotic response",
        "liver",
        365.,
        &fibrosis_fn,
        &zero_fn,
        "28544769",
    );
    let vascular_fn = |t: f64| {
        0.22 * x_at(t, "REN") + 0.2 * x_at(t, "ACE") + 0.2 * x_at(t, "SCNN1A")
            + 0.2 * x_at(t, "EDN1")
            - 0.18 * x_at(t, "NOS3")
    };
    add(
        "vascular",
        "Vascular load",
        "vessels",
        180.,
        &vascular_fn,
        &zero_fn,
        "40895421",
    );
    add(
        "cardiac",
        "Cardiac adaptation",
        "heart",
        365.,
        &vascular_fn,
        &zero_fn,
        "40895421",
    );
    let marrow_fn = |t: f64| 0.35 * x_at(t, "EPO") - 0.35 * x_at(t, "HAMP") + 0.3 * x_at(t, "TERT");
    add(
        "marrow",
        "Iron & marrow reserve",
        "bone_marrow",
        120.,
        &marrow_fn,
        &anaemia_at,
        "25668261",
    );
    if active {
        add(
            "adipose",
            "Adipose reserve",
            "adipose",
            120.,
            &zero_fn,
            &waste_at,
            "21296615",
        );
    }
    let oncology = if active {
        let end = round3(burden_at(days[tail]));
        if !host_only && organ != "unspecified" && !(organ == "breast" && male) {
            blend(impacts, organ, 80. * end, "Illustrative burden");
        }
        // Resolve distinct active therapeutic agents for clonal evolution & relapse ODE
        // Potency scales continuously to 0 as dose_scale -> 0 AND respects causal start_day!
        let mut seen_drugs = BTreeSet::new();
        let mut scheduled_drug_scales: Vec<(&str, f64, f64, f64)> = Vec::new();
        let mut active_drugs: Vec<oncology::ActiveDrug> = Vec::new();
        for d in &req.drugs {
            if d.dose_scale <= 0.0 || !seen_drugs.insert(d.id.clone()) {
                continue;
            }
            // Strict pre-start_day causality: ignore drugs scheduled at or after eval_horizon
            if d.start_day > 0.0 && d.start_day >= eval_horizon {
                continue;
            }
            let tau = oncology::drug_pd_onset_tau_days(&d.id);
            scheduled_drug_scales.push((d.id.as_str(), d.dose_scale, d.start_day, tau));
            let is_matched = Some(d.id.as_str()) == paired;
            if is_matched {
                active_drugs.push(oncology::ActiveDrug {
                    id: d.id.clone(),
                    is_matched: true,
                    potency: 1.0 * d.dose_scale.clamp(0.0, 1.8),
                    start_day: d.start_day,
                    tau_onset_days: tau,
                });
                continue;
            }
            if let Some(meta) = drug_meta.get(&d.id) {
                let is_biomarker_targeted = matches!(
                    d.id.as_str(),
                    "vemurafenib"
                        | "sotorasib"
                        | "olaparib"
                        | "enzalutamide"
                        | "imatinib"
                        | "venetoclax"
                        | "osimertinib"
                        | "erlotinib"
                        | "cetuximab"
                        | "trastuzumab"
                        | "palbociclib"
                );
                let is_anti_angiogenic = matches!(
                    d.id.as_str(),
                    "bevacizumab" | "sunitinib" | "sorafenib" | "belzutifan"
                );
                let is_checkpoint = matches!(
                    d.id.as_str(),
                    "pembrolizumab" | "nivolumab" | "atezolizumab" | "ipilimumab"
                );
                let immutable_driver_up = |g: &str| -> bool {
                    inputs.get(g).is_some_and(|&v| v > 0.25)
                        || cancer
                            .is_some_and(|c| c.genes.get(g).is_some_and(|&v| v > 1.25))
                };
                let immutable_driver_down = |g: &str| -> bool {
                    inputs.get(g).is_some_and(|&v| v < -0.25)
                        || cancer
                            .is_some_and(|c| c.genes.get(g).is_some_and(|&v| v > 0.0 && v < 0.80))
                };
                let hits_immutable_driver = meta.targets.iter().any(|(g, &scale)| {
                    (scale < 1.0 && immutable_driver_up(g))
                        || (scale > 1.0
                            && (matches!(g.as_str(), "TP53" | "CASP3" | "IFNG" | "RB1" | "ATM")
                                || immutable_driver_down(g)))
                }) || (d.id == "olaparib"
                    && (immutable_driver_down("BRCA1") || immutable_driver_down("BRCA2")));
                let driver_up = |g: &str| -> bool {
                    immutable_driver_up(g) || x_base(g) > 0.25
                };
                let driver_down = |g: &str| -> bool {
                    immutable_driver_down(g) || x_base(g) < -0.25
                };
                let hits_driver = meta.targets.iter().any(|(g, &scale)| {
                    (scale < 1.0 && driver_up(g))
                        || (scale > 1.0
                            && (matches!(g.as_str(), "TP53" | "CASP3" | "IFNG" | "RB1" | "ATM")
                                || driver_down(g)))
                }) || (d.id == "olaparib" && (driver_down("BRCA1") || driver_down("BRCA2")));
                if meta.class == "oncology" {
                    // Strictly mechanistic potency assignment — ZERO generic non-mechanistic combo bonus:
                    // - Biomarker-restricted targeted drugs (BRAF/KRAS/ERBB2/EGFR/AR/PARP/BCL2/ABL1/CDK4)
                    //   have 0.0 potency unless matched to the tumour or hitting an IMMUTABLE lesion/user
                    //   driver (NEVER propagated downstream drug-signalling x_base(g)!).
                    // - Anti-angiogenic drugs act on solid tumour neovasculature (0.0 on unmatched liquid AML).
                    // - Checkpoint blockade acts through live CD8+ T-cell infiltration (gated in research_oncology.rs).
                    // - Broad cytotoxic chemotherapies retain cell-cycle / DNA-damage cytotoxicity.
                    let base_pot = if is_biomarker_targeted {
                        if hits_immutable_driver { 0.72 } else { 0.0 }
                    } else if is_anti_angiogenic {
                        if solid {
                            if hits_driver { 0.72 } else { 0.45 }
                        } else if hits_driver {
                            0.55
                        } else {
                            0.0
                        }
                    } else if is_checkpoint {
                        0.68
                    } else if hits_driver {
                        0.72
                    } else {
                        0.45
                    };
                    if base_pot > 0.0 {
                        active_drugs.push(oncology::ActiveDrug {
                            id: d.id.clone(),
                            is_matched: false,
                            potency: base_pot * d.dose_scale.clamp(0.0, 1.6),
                            start_day: d.start_day,
                            tau_onset_days: tau,
                        });
                    }
                } else if meta
                    .targets
                    .iter()
                    .any(|(g, &scale)| scale < 0.6 && x_base(g) > 0.4)
                {
                    active_drugs.push(oncology::ActiveDrug {
                        id: d.id.clone(),
                        is_matched: false,
                        potency: 0.35 * d.dose_scale.clamp(0.0, 1.5),
                        start_day: d.start_day,
                        tau_onset_days: tau,
                    });
                }
            }
        }
        let course = crate::functional_regulation::Course::new(
            cancer.map(|c| c.id.as_str()),
            req.tumour_assay,
            req.tumour_memory,
            req.drugs
                .iter()
                .map(|d| (d.id.as_str(), d.dose_scale, d.start_day)),
        )?;
        let evo = oncology::evolve(
            course,
            cancer.map(|c| c.id.as_str()),
            organ,
            solid,
            eval_horizon,
            &days,
            &active_drugs,
            &scheduled_drug_scales,
            drive,
            &x_base,
            x_at,
            prefix,
            reuse.then_some(&mut prior),
        );
        if reuse {
            let t = days[tail];
            prior["days"][tail] = json!(t);
            prior["burden_fraction"][tail] = json!(end);
            if solid {
                prior["core_fraction"][tail] = json!(round3((1. - 0.32 / end.cbrt()).max(0.).powi(3)));
            }
            for (field, factor) in [("cachexia_points", waste_at(t)), ("anaemia_points", anaemia_at(t))] {
                prior[field][tail] = json!(round3(55. * relax(t, 120.) * (factor * burden_at(t)).tanh()));
            }
            prior["clonal_relapse"] = evo.clonal_relapse;
            prior["metastatic_tropism"] = evo.metastatic_tropism;
            prior["tissue_microenv"] = evo.tissue_microenv;
            result["long_horizon"]["oncology"] = prior;
            return Ok(());
        }
        let loads: Vec<_> = days.iter().map(|&t| round3(burden_at(t))).collect();
        for (site_organ, pts, driver) in &evo.distant_organ_blends {
            if site_organ != organ {
                blend(impacts, site_organ, *pts, driver);
            }
        }
        // Spherical diffusion-limited core proxy, not a solved oxygen field.
        let core: Option<Vec<_>> = solid.then(|| {
            loads
                .iter()
                .map(|v| round3((1. - 0.32 / v.cbrt()).max(0.).powi(3)))
                .collect()
        });
        let loss = |factor_fn: &dyn Fn(f64) -> f64| {
            days.iter()
                .map(|&t| round3(55. * relax(t, 120.) * (factor_fn(t) * burden_at(t)).tanh()))
                .collect::<Vec<_>>()
        };
        let mut result = json!({"organ":organ,"solid":solid,"days":days,"matched_intervention":paired,"scenario_scale":dose,
            "burden_fraction":loads,"core_fraction":core,"cachexia_points":loss(&waste_at),
            "anaemia_points":loss(&anaemia_at),"rate_per_day":rate,"pmid":"3191483"});
        result["clonal_relapse"] = evo.clonal_relapse;
        result["metastatic_tropism"] = evo.metastatic_tropism;
        result["tissue_microenv"] = evo.tissue_microenv;
        result
    } else {
        Value::Null
    };
    if host_only {
        result["long_horizon"]["oncology"] = oncology;
        return Ok(());
    }
    impacts.retain(|a| a["delta_pct"].as_f64().unwrap_or_default().abs() >= 0.8);
    impacts.sort_by(|a, b| {
        b["delta_pct"]
            .as_f64()
            .unwrap()
            .abs()
            .total_cmp(&a["delta_pct"].as_f64().unwrap().abs())
            .then_with(|| a["organ_id"].as_str().cmp(&b["organ_id"].as_str()))
    });
    result["long_horizon"] = json!({"horizon_days":horizon,"days":days,"curves":curves,"oncology":oncology,
        "role":"illustrative_long_horizon_projection",
        "site_note":if missing {"No prostate in this reference. Only systemic gene effects shown."}
          else if organ=="breast" && male {"Breast site unavailable on this mesh. Systemic effects only."}else{""},
        "scope":"Constant inputs. Time constants and gains are assumptions. Model points and illustrative capacity fractions have no clinical units or prognostic interpretation."});
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn load() -> ResearchEngine {
        let g = include_str!("../../../../data/routes/research/research_graph.json");
        let c = include_str!("../../../../data/routes/research/signatures_and_drugs.json");
        ResearchEngine::from_json(g, c).unwrap()
    }
    #[test]
    fn plans_are_lru_canonical_and_bound_to_graph_generation() {
        let mut e = load();
        let lookup = |eng: &ResearchEngine, raw: &str| {
            let q = serde_json::from_str(raw).unwrap();
            eng.plan(raw, &q, true).unwrap().unwrap()
        };
        PLANS.with_borrow_mut(|lru| lru.clear());
        let req = |i| json!({"subject":"female_ref", "signature":"cancer_gbm",
            "horizon_days":365,"genes":{"TP53":i as f64 / 2.}}).to_string();
        let first = lookup(&e, &req(1));
        let second = lookup(&e, &req(2));
        for i in 3..=16 { lookup(&e, &req(i)); }
        let reordered = r#"{"genes":{"TP53":0.5}, "exact_horizon_days":364.8,"signature":"cancer_gbm","subject":"female_ref","horizon_days":365}"#;
        assert!(Rc::ptr_eq(&first, &lookup(&e, reordered)));
        lookup(&e, &req(17));
        assert!(Rc::ptr_eq(&first, &lookup(&e, &req(1))));
        assert!(!Rc::ptr_eq(&second, &lookup(&e, &req(2))));
        PLANS.with_borrow(|lru| assert_eq!(lru.len(),16));
        let clone = e.clone();
        e.load_ode_bridges(include_str!("../../../../data/routes/research/ode_bridges.json")).unwrap();
        assert!(!Rc::ptr_eq(&first, &lookup(&e, &req(1))));
        assert!(Rc::ptr_eq(&first, &lookup(&clone, &req(1))));
        assert!(!Rc::ptr_eq(&first, &lookup(&load(), &req(1))));
    }

    #[test]
    fn fractional_host_projection_matches_uncached_timeline() {
        let e = load();
        for (sig, drug) in [("cancer_gbm","temozolomide"),("cancer_luad","osimertinib")] {
            for subject in ["female_ref","male_ref"] {
                for day in [365.,364.999,364.991,364.,360.125,300.3,364.5,365.] {
                    let raw = json!({"subject":subject,"signature":sig,"horizon_days":365.,
                        "exact_horizon_days":day,"drugs":[{"id":drug}]}).to_string();
                    let a = e.host_projection(&raw).unwrap();
                    // Whitespace exceeds the bounded LRU admission size.
                    let b = e.run_json(&format!("{raw:>8300}")).unwrap();
                    assert_eq!(a["propagated_genes"], b["propagated_genes"]);
                    assert_eq!(a["long_horizon"]["oncology"],b["long_horizon"]["oncology"]);
                    assert_eq!(e.run_json(&raw).unwrap(),b);
                }
            }
        }
    }

    #[test]
    fn no_implicit_time_effect_or_invalid_preset() {
        let e = load();
        for mut q in [
            json!({}),
            json!({"subject":"both","genes":{"IGF1":0.2,"TERT":0.25}}),
            json!({"signature":"cancer_pdac"}),
        ] {
            let a = e.run_json(&q.to_string()).unwrap();
            q["horizon_days"] = json!(1.0);
            assert_eq!(
                a.to_string(),
                e.run_json(&q.to_string()).unwrap().to_string()
            );
        }
        for t in [-1., 0., 1.5, 731., 3651.] {
            assert!(e.run_json(&json!({"horizon_days":t}).to_string()).is_err())
        }
        let baseline = e.run_json(r#"{"horizon_days":3650}"#).unwrap();
        assert!(baseline["organ_impacts"].as_array().unwrap().is_empty());
        assert!(baseline["long_horizon"]["oncology"].is_null());
    }
    #[test]
    fn preset_prefixes_unchanged_both_bodies_and_bounded() {
        let e = load();
        for subject in ["female_ref", "male_ref"] {
            for sig in e.cancers.values() {
                let mut last = 0.;
                for horizon in DAYS {
                    let input =
                        json!({"signature":sig.id,"subject":subject,"horizon_days":horizon});
                    let a = e.run_json(&input.to_string()).unwrap();
                    let h = &a["long_horizon"];
                    assert_eq!(
                        h["days"].as_array().unwrap().last().unwrap().as_f64(),
                        Some(horizon as f64)
                    );
                    for curve in h["curves"].as_array().unwrap() {
                        assert!(curve["values"].as_array().unwrap().iter().all(|x| x
                            .as_f64()
                            .unwrap()
                            .abs()
                            <= 55.));
                    }
                    let ca = &h["oncology"];
                    if subject == "female_ref" && sig.organ == "prostate" {
                        assert!(ca.is_null());
                        continue;
                    }
                    let load = ca["burden_fraction"]
                        .as_array()
                        .unwrap()
                        .last()
                        .unwrap()
                        .as_f64()
                        .unwrap();
                    assert!((last..=1.).contains(&load));
                    last = load;
                    assert_eq!(ca["core_fraction"].is_null(), sig.organ == "bone_marrow");
                    if let Some(id) = &sig.matched_drug {
                        let mut q = input.clone();
                        q["drugs"] = json!([{"id":id}]);
                        let b = e.run_json(&q.to_string()).unwrap();
                        let y = b["long_horizon"]["oncology"]["burden_fraction"]
                            .as_array()
                            .unwrap()
                            .last()
                            .unwrap()
                            .as_f64()
                            .unwrap();
                        assert!(y <= load);
                    }
                }
            }
        }
    }
    #[test]
    fn custom_stack_and_longitudinal_consistency() {
        let e = load();
        let score = |t: u32| {
            e.run_json(&json!({"genes":{"KRAS":3.0,"TP53":0.3},"horizon_days":t}).to_string())
                .unwrap()
        };
        let early = score(365);
        let late = score(3650);
        let a = early["long_horizon"]["oncology"]["burden_fraction"]
            .as_array()
            .unwrap();
        let b = late["long_horizon"]["oncology"]["burden_fraction"]
            .as_array()
            .unwrap();
        assert_eq!(a, &b[..a.len()]);
        assert_ne!(early["organ_impacts"], late["organ_impacts"]);
    }

    #[test]
    fn clonal_untreated_vs_monotherapy_nadir_relapse_vs_combo_suppression() {
        let e = load();
        // 1. Untreated LUAD over 5 years: monotonic growth, no treatment nadir or relapse
        let unt = e
            .run_json(r#"{"signature":"cancer_luad","subject":"male_ref","horizon_days":1825}"#)
            .unwrap();
        let cu = &unt["long_horizon"]["oncology"]["clonal_relapse"];
        assert_eq!(cu["active_drug_count"], 0);
        assert!(cu["nadir_day"].is_null());
        assert!(cu["relapse_day"].is_null());
        let tu = cu["total_burden_fraction"].as_array().unwrap();
        assert!(tu.last().unwrap().as_f64().unwrap() > 0.70);

        // 2. Monotherapy (osimertinib): drops to deep MRD nadir, then resistant clone rebounds -> relapse!
        let mono = e
            .run_json(
                r#"{"signature":"cancer_luad","subject":"male_ref","drugs":[{"id":"osimertinib"}],"horizon_days":1825}"#,
            )
            .unwrap();
        let cm = &mono["long_horizon"]["oncology"]["clonal_relapse"];
        assert_eq!(cm["active_drug_count"], 1);
        let nadir_m = cm["nadir_fraction"].as_f64().unwrap();
        let nadir_day_m = cm["nadir_day"].as_f64().unwrap();
        let relapse_m = cm["relapse_day"].as_f64().expect("monotherapy should relapse within 5 yr");
        assert!(nadir_m < 0.05, "monotherapy MRD nadir should be deep (<0.05), got {nadir_m}");
        assert!(relapse_m > nadir_day_m, "relapse must follow nadir");
        assert!(
            relapse_m >= 120.0 && relapse_m <= 1500.0,
            "LUAD osimertinib monotherapy relapse_day={relapse_m} outside realistic multi-month/year band"
        );
        let res_end = cm["resistant_fraction"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let sens_end = cm["sensitive_fraction"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        assert!(res_end > sens_end * 5.0, "post-relapse burden must be resistant-clone dominated");

        // 3. Combination therapy (osimertinib + bevacizumab): suppresses R1 -> deeper nadir & delayed/prevented relapse
        let combo = e
            .run_json(
                r#"{"signature":"cancer_luad","subject":"male_ref","drugs":[{"id":"osimertinib"},{"id":"bevacizumab"}],"horizon_days":1825}"#,
            )
            .unwrap();
        let cc = &combo["long_horizon"]["oncology"]["clonal_relapse"];
        assert_eq!(cc["active_drug_count"], 2);
        let nadir_c = cc["nadir_fraction"].as_f64().unwrap();
        assert!(nadir_c < nadir_m, "combo nadir ({nadir_c}) must be deeper than monotherapy ({nadir_m})");
        if let Some(relapse_c) = cc["relapse_day"].as_f64() {
            assert!(
                relapse_c > relapse_m + 300.0,
                "combo relapse ({relapse_c}) must be dramatically delayed vs mono ({relapse_m})"
            );
        }
        let end_c = cc["total_burden_fraction"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let end_m = cm["total_burden_fraction"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        assert!(end_c < end_m * 0.25, "combo Year-5 burden ({end_c}) must be far below mono relapse ({end_m})");
    }

    #[test]
    fn duplicate_drug_is_rejected_and_cannot_fake_combination_therapy() {
        let e = load();
        let dup = e.run_json(
            r#"{"signature":"cancer_melanoma","subject":"male_ref","drugs":[{"id":"vemurafenib"},{"id":"vemurafenib"}],"horizon_days":1825}"#,
        );
        assert!(dup.is_err(), "duplicate drug must be rejected fail-closed");
    }

    #[test]
    fn tp53_and_brca1_loss_raise_mutation_rate_and_accelerate_relapse() {
        let e = load();
        // Intact TP53/BRCA1/MLH1 in melanoma vs knocked-down TP53 + MLH1 hypermutator
        let base = e
            .run_json(
                r#"{"signature":"cancer_melanoma","subject":"female_ref","drugs":[{"id":"vemurafenib"}],"horizon_days":1825}"#,
            )
            .unwrap();
        let instab = e
            .run_json(
                r#"{"signature":"cancer_melanoma","subject":"female_ref","genes":{"TP53":0.2,"BRCA1":0.2,"MLH1":0.2},"drugs":[{"id":"vemurafenib"}],"horizon_days":1825}"#,
            )
            .unwrap();
        let cb = &base["long_horizon"]["oncology"]["clonal_relapse"];
        let ci = &instab["long_horizon"]["oncology"]["clonal_relapse"];
        let mu_b = cb["effective_mutation_rate"].as_f64().unwrap();
        let mu_i = ci["effective_mutation_rate"].as_f64().unwrap();
        let g_b = cb["genomic_instability_multiplier"].as_f64().unwrap();
        let g_i = ci["genomic_instability_multiplier"].as_f64().unwrap();
        assert!(g_i > g_b * 1.5, "DDR loss must boost genomic_instability_multiplier ({g_b} -> {g_i})");
        assert!(mu_i > mu_b * 1.5, "DDR loss must raise effective_mutation_rate ({mu_b} -> {mu_i})");
        let r_b = cb["relapse_day"].as_f64().unwrap();
        let r_i = ci["relapse_day"].as_f64().unwrap();
        assert!(r_i < r_b, "higher genomic instability must accelerate relapse ({r_i} < {r_b})");
    }

    #[test]
    fn organ_specific_metastatic_tropism_top_sites_across_cancers() {
        let e = load();
        // CRC -> liver #1; PDAC -> liver #1; Prostate -> bone #1; LUAD -> brain/bone/liver/adrenal; AML -> spleen/liver/brain
        let cases: [(&str, &str, &str); 5] = [
            ("cancer_crc", "female_ref", "liver"),
            ("cancer_pdac", "male_ref", "liver"),
            ("cancer_prostate", "male_ref", "bone"),
            ("cancer_luad", "female_ref", "brain"),
            ("cancer_aml", "female_ref", "spleen"),
        ];
        for (sig, subj, top_organ) in cases {
            let out = e
                .run_json(&json!({"signature": sig, "subject": subj, "horizon_days": 1825}).to_string())
                .unwrap();
            let met = &out["long_horizon"]["oncology"]["metastatic_tropism"];
            assert!(met["ctc_shedding_index"].as_f64().unwrap() > 0.3);
            let sites = met["sites"].as_array().unwrap();
            assert!(!sites.is_empty(), "{sig} should have metastatic tropism sites");
            assert_eq!(sites[0]["organ_id"], top_organ, "{sig} top site should be {top_organ}");
            assert!(sites[0]["end_burden"].as_f64().unwrap() > 0.05);
            // Distant site should appear inside organ_impacts at Year 5 (>= 180 d)
            let impacts = out["organ_impacts"].as_array().unwrap();
            assert!(
                impacts.iter().any(|x| x["organ_id"] == top_organ),
                "{sig} Year-5 organ_impacts should reflect distant {top_organ} seeding"
            );
        }
    }

    #[test]
    fn gbm_negative_control_zero_extracranial_metastasis() {
        let e = load();
        let out = e
            .run_json(r#"{"signature":"cancer_gbm","subject":"male_ref","horizon_days":1825}"#)
            .unwrap();
        let met = &out["long_horizon"]["oncology"]["metastatic_tropism"];
        assert_eq!(met["extracranial_seeding_scale"].as_f64().unwrap(), 0.0);
        assert_eq!(met["ctc_shedding_index"].as_f64().unwrap(), 0.0);
        assert!(met["sites"].as_array().unwrap().is_empty());
        assert!(met["local_recurrence_note"].as_str().unwrap().contains("42872786"));
    }

    #[test]
    fn distant_resistant_reemergence_under_monotherapy_suppressed_by_combo() {
        let e = load();
        let mono = e
            .run_json(
                r#"{"signature":"cancer_prostate","subject":"male_ref","drugs":[{"id":"enzalutamide"}],"horizon_days":1825}"#,
            )
            .unwrap();
        let combo = e
            .run_json(
                r#"{"signature":"cancer_prostate","subject":"male_ref","drugs":[{"id":"enzalutamide"},{"id":"doxorubicin"}],"horizon_days":1825}"#,
            )
            .unwrap();
        let m_bone = &mono["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0];
        let c_bone = &combo["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0];
        assert_eq!(m_bone["organ_id"], "bone");
        assert_eq!(m_bone["relapse_driven"], true);
        let m_end = m_bone["end_burden"].as_f64().unwrap();
        let c_end = c_bone["end_burden"].as_f64().unwrap();
        assert!(m_end > 0.05, "monotherapy distant bone re-emergence should rebound, got {m_end}");
        assert!(c_end < m_end * 0.25, "combo therapy must suppress distant bone re-emergence ({c_end} vs {m_end})");
    }

    #[test]
    fn day1_non_cancer_bit_exact_and_cancer_day1_no_metastatic_organ_blend() {
        let e = load();
        // Non-cancer Day 1 has no long_horizon key at all
        let nc = e.run_json(r#"{"signature":"heart_failure_hfref","subject":"female_ref","horizon_days":1}"#).unwrap();
        assert!(nc.get("long_horizon").is_none());

        // Cancer Day 1 attaches oncology metadata cleanly without injecting distant metastatic organ_impacts
        let c1 = e.run_json(r#"{"signature":"cancer_prostate","subject":"male_ref","horizon_days":1}"#).unwrap();
        let impacts = c1["organ_impacts"].as_array().unwrap();
        assert!(
            !impacts.iter().any(|x| x["primary_driver"]
                .as_str()
                .is_some_and(|s| s.contains("Metastatic seeding") || s.contains("re-emergence"))),
            "Day-1 organ_impacts must remain untouched by long-horizon metastatic blends"
        );
    }

    #[test]
    fn clonal_and_metastatic_longitudinal_prefix_and_determinism() {
        let e = load();
        let q1 = r#"{"signature":"cancer_crc","subject":"female_ref","drugs":[{"id":"cetuximab"}],"horizon_days":365}"#;
        let q2 = r#"{"signature":"cancer_crc","subject":"female_ref","drugs":[{"id":"cetuximab"}],"horizon_days":1825}"#;
        let a1 = e.run_json(q1).unwrap();
        let a2 = e.run_json(q1).unwrap();
        assert_eq!(a1, a2, "evolutionary ODE must be 100% deterministic");

        let b = e.run_json(q2).unwrap();
        let s_short = a1["long_horizon"]["oncology"]["clonal_relapse"]["total_burden_fraction"].as_array().unwrap();
        let s_long = b["long_horizon"]["oncology"]["clonal_relapse"]["total_burden_fraction"].as_array().unwrap();
        assert_eq!(s_short, &s_long[..s_short.len()], "clonal_relapse series must be prefix-consistent across horizons");

        let m_short = a1["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["seeded_burden_series"].as_array().unwrap();
        let m_long = b["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["seeded_burden_series"].as_array().unwrap();
        assert_eq!(m_short, &m_long[..m_short.len()], "metastatic_tropism series must be prefix-consistent across horizons");
    }

    #[test]
    fn all_12_cancers_present_in_embedded_tropism_catalog_with_valid_schema() {
        let e = load();
        let cat = oncology::tropism_catalog();
        assert_eq!(e.cancers.len(), 12);
        for (id, sig) in &e.cancers {
            let spec = cat.cancers.get(id).unwrap_or_else(|| panic!("missing tropism entry for {id}"));
            assert_eq!(spec.primary_organ, sig.organ);
            assert!(spec.clonal_kinetics.base_growth_per_day > 0.0);
            assert!(spec.clonal_kinetics.base_mutation_rate > 0.0);
            assert!(!spec.clonal_kinetics.resistance_pmids.is_empty());
            if id == "cancer_gbm" {
                assert_eq!(spec.extracranial_seeding_scale, 0.0);
                assert!(spec.organ_tropism.is_empty());
            } else {
                assert!(spec.extracranial_seeding_scale > 0.0);
                assert!(!spec.organ_tropism.is_empty());
            }
        }
    }

    #[test]
    fn custom_oncogene_tsg_stack_gets_evolution_and_tropism() {
        let e = load();
        let out = e
            .run_json(
                r#"{"genes":{"KRAS":3.0,"TP53":0.25},"drugs":[{"id":"sotorasib"}],"subject":"male_ref","horizon_days":1825}"#,
            )
            .unwrap();
        let cr = &out["long_horizon"]["oncology"]["clonal_relapse"];
        assert_eq!(cr["active_drug_count"], 1);
        assert!(cr["genomic_instability_multiplier"].as_f64().unwrap() > 1.5);
        assert!(cr["nadir_day"].as_f64().is_some());
    }

    #[test]
    fn tme_avascular_to_angiogenic_switch_and_anti_vegf_suppression() {
        let e = load();
        let unt = e
            .run_json(r#"{"signature":"cancer_luad","subject":"male_ref","horizon_days":1825}"#)
            .unwrap();
        let bev = e
            .run_json(
                r#"{"signature":"cancer_luad","subject":"male_ref","drugs":[{"id":"bevacizumab"}],"horizon_days":1825}"#,
            )
            .unwrap();
        let vegf_kd = e
            .run_json(
                r#"{"signature":"cancer_luad","subject":"male_ref","genes":{"VEGFA":0.15,"HIF1A":0.15},"horizon_days":1825}"#,
            )
            .unwrap();

        let tu = &unt["long_horizon"]["oncology"]["tissue_microenv"];
        let tb = &bev["long_horizon"]["oncology"]["tissue_microenv"];
        let tk = &vegf_kd["long_horizon"]["oncology"]["tissue_microenv"];

        // Starts avascular (~0.15) and flips past angiogenic switch (0.45) in untreated solid tumour
        let v_init = tu["vessel_density"].as_array().unwrap()[0].as_f64().unwrap();
        let v_end = tu["vessel_density"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        assert!((v_init - 0.15).abs() < 0.02, "solid tumour must start avascular (~0.15), got {v_init}");
        assert!(v_end > 0.55, "untreated solid tumour must complete angiogenic switch, got {v_end}");
        let sw_u = tu["angiogenic_switch_day"].as_f64().expect("untreated LUAD must hit angiogenic switch");

        // Bevacizumab delays or suppresses the angiogenic switch, lowers vessel_density, ctc_flux & metastasis
        let v_bev = tb["vessel_density"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        assert!(v_bev < v_end * 0.70, "bevacizumab must lower vessel_density ({v_bev} vs {v_end})");
        if let Some(sw_b) = tb["angiogenic_switch_day"].as_f64() {
            assert!(sw_b > sw_u + 30.0, "bevacizumab must delay angiogenic_switch_day ({sw_b} vs {sw_u})");
        }
        let ctc_u = tu["ctc_flux"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let ctc_b = tb["ctc_flux"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        assert!(ctc_b < ctc_u * 0.50, "bevacizumab must cut ctc_flux ({ctc_b} vs {ctc_u})");
        let met_u = unt["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["end_burden"].as_f64().unwrap();
        let met_b = bev["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["end_burden"].as_f64().unwrap();
        assert!(met_b < met_u * 0.65, "bevacizumab must reduce distant metastasis ({met_b} vs {met_u})");

        // VEGFA/HIF1A knockdown also suppresses vessel_density, ctc_flux & distant metastasis
        let v_kd = tk["vessel_density"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let ctc_kd = tk["ctc_flux"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let met_kd = vegf_kd["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["end_burden"].as_f64().unwrap();
        assert!(v_kd < v_end * 0.70, "VEGFA/HIF1A knockdown must lower vessel_density ({v_kd} vs {v_end})");
        assert!(ctc_kd < ctc_u * 0.55, "VEGFA/HIF1A knockdown must cut ctc_flux ({ctc_kd} vs {ctc_u})");
        assert!(met_kd < met_u * 0.75, "VEGFA/HIF1A knockdown must cut distant metastasis ({met_kd} vs {met_u})");
    }

    #[test]
    fn tme_working_cafs_mmp9_timp1_basement_membrane_gate() {
        let e = load();
        let base = e
            .run_json(r#"{"signature":"cancer_crc","subject":"female_ref","horizon_days":1825}"#)
            .unwrap();
        let timp_up = e
            .run_json(
                r#"{"signature":"cancer_crc","subject":"female_ref","genes":{"TIMP1":4.0,"MMP9":0.25},"horizon_days":1825}"#,
            )
            .unwrap();

        let tb = &base["long_horizon"]["oncology"]["tissue_microenv"];
        let tt = &timp_up["long_horizon"]["oncology"]["tissue_microenv"];

        let bm_b = tb["bm_integrity"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let bm_t = tt["bm_integrity"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        assert!(bm_t > bm_b + 0.25, "TIMP1 up / MMP9 down must preserve bm_integrity ({bm_t} vs {bm_b})");

        let ctc_b = tb["ctc_flux"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let ctc_t = tt["ctc_flux"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        assert!(ctc_t < ctc_b * 0.65, "BM preservation must cut ctc_flux ({ctc_t} vs {ctc_b})");

        let met_b = base["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["end_burden"].as_f64().unwrap();
        let met_t = timp_up["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["end_burden"].as_f64().unwrap();
        assert!(met_t < met_b, "BM preservation must reduce distant liver metastasis ({met_t} vs {met_b})");
    }

    #[test]
    fn tme_lox_tgfb1_acta2_caf_stiffness_wall_and_drug_tcell_access() {
        let e = load();
        let stiff = e
            .run_json(
                r#"{"signature":"cancer_pdac","subject":"male_ref","genes":{"TGFB1":3.0,"LOX":3.0,"ACTA2":3.0},"horizon_days":1825}"#,
            )
            .unwrap();
        let soft = e
            .run_json(
                r#"{"signature":"cancer_pdac","subject":"male_ref","genes":{"TGFB1":0.2,"LOX":0.2,"ACTA2":0.2},"horizon_days":1825}"#,
            )
            .unwrap();

        let ts = &stiff["long_horizon"]["oncology"]["tissue_microenv"];
        let tl = &soft["long_horizon"]["oncology"]["tissue_microenv"];

        let caf_s = ts["caf_activation"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let caf_l = tl["caf_activation"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let es_s = ts["ecm_stiffness"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let es_l = tl["ecm_stiffness"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let inf_s = ts["t_cell_infiltration"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let inf_l = tl["t_cell_infiltration"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let pen_s = ts["drug_penetration_barrier_factor"].as_f64().unwrap();
        let pen_l = tl["drug_penetration_barrier_factor"].as_f64().unwrap();

        assert!(caf_l < caf_s - 0.15, "LOX/TGFB1/ACTA2 reduction must lower caf_activation ({caf_l} vs {caf_s})");
        assert!(es_l < es_s - 0.40, "LOX/TGFB1/ACTA2 reduction must soften ecm_stiffness ({es_l} vs {es_s})");
        assert!(inf_l > inf_s + 0.10, "Softer CAF/ECM wall must raise t_cell_infiltration ({inf_l} vs {inf_s})");
        assert!(pen_l > pen_s + 0.10, "Softer CAF/ECM wall must raise drug_penetration_barrier_factor ({pen_l} vs {pen_s})");
    }

    #[test]
    fn tme_multi_mechanism_immune_evasion_and_pembrolizumab_blockade() {
        let e = load();
        let unt = e
            .run_json(r#"{"signature":"cancer_melanoma","subject":"male_ref","horizon_days":1825}"#)
            .unwrap();
        let pembro = e
            .run_json(
                r#"{"signature":"cancer_melanoma","subject":"male_ref","drugs":[{"id":"pembrolizumab"}],"horizon_days":1825}"#,
            )
            .unwrap();
        let evasive = e
            .run_json(
                r#"{"signature":"cancer_melanoma","subject":"male_ref","genes":{"CD274":4.0,"FOXP3":4.0,"TGFB1":3.0},"horizon_days":1825}"#,
            )
            .unwrap();

        let tu = &unt["long_horizon"]["oncology"]["tissue_microenv"];
        let tp = &pembro["long_horizon"]["oncology"]["tissue_microenv"];
        let te = &evasive["long_horizon"]["oncology"]["tissue_microenv"];

        // Pembrolizumab collapses checkpoint shield, boosts T-cell effector & immune_kill_rate, cuts burden & metastasis
        let cp_u = tu["shields"]["checkpoint"].as_f64().unwrap();
        let cp_p = tp["shields"]["checkpoint"].as_f64().unwrap();
        assert!(cp_p < cp_u * 0.35, "pembrolizumab must drop checkpoint shield ({cp_p} vs {cp_u})");

        let teff_u = tu["t_cell_effector"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let teff_p = tp["t_cell_effector"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        assert!(teff_p > teff_u * 1.4, "pembrolizumab must boost t_cell_effector ({teff_p} vs {teff_u})");

        let ik_u = tu["immune_kill_rate"].as_f64().unwrap();
        let ik_p = tp["immune_kill_rate"].as_f64().unwrap();
        assert!(ik_p > ik_u * 2.0, "pembrolizumab must multiply immune_kill_rate ({ik_p} vs {ik_u})");

        let b_u = unt["long_horizon"]["oncology"]["clonal_relapse"]["total_burden_fraction"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let b_p = pembro["long_horizon"]["oncology"]["clonal_relapse"]["total_burden_fraction"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let met_u = unt["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["end_burden"].as_f64().unwrap();
        let met_p = pembro["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["end_burden"].as_f64().unwrap();
        assert!(b_p < b_u, "pembrolizumab must reduce Year-5 tumour burden ({b_p} vs {b_u})");
        assert!(met_p < met_u, "pembrolizumab must reduce Year-5 distant metastasis ({met_p} vs {met_u})");

        // CD274/FOXP3/TGFB1 upregulation raises immune_evasion_index & reduces immune_kill_rate
        let ev_u = tu["immune_evasion_index"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let ev_e = te["immune_evasion_index"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let ik_e = te["immune_kill_rate"].as_f64().unwrap();
        assert!(ev_e > ev_u + 0.05, "CD274/FOXP3/TGFB1 up must raise immune_evasion_index ({ev_e} vs {ev_u})");
        assert!(ik_e < ik_u, "higher immune evasion must suppress immune_kill_rate ({ik_e} vs {ik_u})");
    }

    #[test]
    fn tme_cdh1_emt_gate_controls_ctc_flux_and_metastasis() {
        let e = load();
        let base = e
            .run_json(r#"{"signature":"cancer_tnbc","subject":"female_ref","horizon_days":1825}"#)
            .unwrap();
        let cdh1_up = e
            .run_json(
                r#"{"signature":"cancer_tnbc","subject":"female_ref","genes":{"CDH1":4.0},"horizon_days":1825}"#,
            )
            .unwrap();

        let tb = &base["long_horizon"]["oncology"]["tissue_microenv"];
        let tc = &cdh1_up["long_horizon"]["oncology"]["tissue_microenv"];

        let emt_b = tb["escape_gates"]["emt"].as_f64().unwrap();
        let emt_c = tc["escape_gates"]["emt"].as_f64().unwrap();
        let ctc_b = tb["ctc_flux"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let ctc_c = tc["ctc_flux"].as_array().unwrap().last().unwrap().as_f64().unwrap();
        let met_b = base["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["end_burden"].as_f64().unwrap();
        let met_c = cdh1_up["long_horizon"]["oncology"]["metastatic_tropism"]["sites"][0]["end_burden"].as_f64().unwrap();

        assert!(emt_c < emt_b * 0.55, "CDH1 up must close EMT gate ({emt_c} vs {emt_b})");
        assert!(ctc_c < ctc_b * 0.55, "CDH1 up must cut ctc_flux ({ctc_c} vs {ctc_b})");
        assert!(met_c < met_b, "CDH1 up must reduce distant metastasis ({met_c} vs {met_b})");
    }

    #[test]
    fn vegfa_niche_respects_the_drug_observation_clock() {
        let e = load();
        for subject in ["female_ref", "male_ref"] {
            let input = json!({"subject":subject,"signature":"cancer_luad",
                "genes":{"VEGFA":4.0},"horizon_days":1825,"exact_horizon_days":1824.75});
            let niche = |q: &Value| e.organ_microenv_state_json(&q.to_string(), "brain").unwrap();
            let untreated = niche(&input);
            assert_eq!(untreated["context"], "distant_metastatic_niche");
            let treated = |start: f64, dose: f64| {
                let mut q = input.clone();
                q["drugs"] = json!([{"id":"bevacizumab","dose_scale":dose,"start_day":start}]);
                niche(&q)
            };
            assert_eq!(treated(0., 0.), untreated);
            assert_eq!(treated(1824.875, 1.), untreated);
            assert_eq!(treated(1824.75, 1.), untreated);
            let density = |v: &Value| v["vasculature"]["vessel_density"].as_f64().unwrap();
            let early = density(&treated(1824.7499, 1.));
            let active = density(&treated(0., 1.));
            assert!(active < density(&untreated));
            assert!((early - density(&untreated)).abs() < (early - active).abs());
        }
    }

    #[test]
    fn tme_organ_microenv_state_unified_across_primary_distant_fibrotic_and_healthy() {
        let e = load();
        // 1. Primary tumour organ (lungs in LUAD)
        let q_luad = r#"{"signature":"cancer_luad","subject":"male_ref","horizon_days":1825}"#;
        let prim = e.organ_microenv_state_json(q_luad, "lungs").unwrap();
        assert_eq!(prim["context"], "primary_tumour_microenvironment");
        assert!(prim["fibroblasts"]["caf_activation"].as_f64().unwrap() > 0.30);
        assert!(prim["vasculature"]["angiogenic_switch_day"].as_f64().is_some());

        // 2. Distant metastatic niche organ (brain in LUAD)
        let dist = e.organ_microenv_state_json(q_luad, "brain").unwrap();
        assert_eq!(dist["context"], "distant_metastatic_niche");
        assert_eq!(dist["primary_organ"], "lungs");
        assert!(dist["metastatic_site"]["end_burden"].as_f64().unwrap() > 0.05);
        assert!(dist["fibroblasts"]["caf_activation"].as_f64().unwrap() > 0.15);

        // 3. Inflamed / fibrotic non-cancer organ (liver with TGFB1/CCN2/LOX up)
        let fib = e
            .organ_microenv_state_json(
                r#"{"genes":{"TGFB1":4.0,"CCN2":3.0,"LOX":3.0},"subject":"female_ref","horizon_days":365}"#,
                "liver",
            )
            .unwrap();
        assert_eq!(fib["context"], "remodeling_or_inflammatory_tissue");
        assert_eq!(fib["fibroblasts"]["caf_activation"].as_f64().unwrap(), 0.0);

        // 4. PEER_CORE_MODULES_R2: distant metastatic niche dose continuity (bevacizumab 0 vs 1e-12 vs 1.0)
        for subj in ["female_ref", "male_ref"] {
            let m0 = e
                .organ_microenv_state_json(
                    &format!(r#"{{"signature":"cancer_luad","subject":"{subj}","horizon_days":1825,"drugs":[{{"id":"bevacizumab","dose_scale":0.0}}]}}"#),
                    "liver",
                )
                .unwrap();
            let me = e
                .organ_microenv_state_json(
                    &format!(r#"{{"signature":"cancer_luad","subject":"{subj}","horizon_days":1825,"drugs":[{{"id":"bevacizumab","dose_scale":1e-12}}]}}"#),
                    "liver",
                )
                .unwrap();
            let mf = e
                .organ_microenv_state_json(
                    &format!(r#"{{"signature":"cancer_luad","subject":"{subj}","horizon_days":1825,"drugs":[{{"id":"bevacizumab","dose_scale":1.0}}]}}"#),
                    "liver",
                )
                .unwrap();
            assert!((me["vasculature"]["vessel_density"].as_f64().unwrap() - m0["vasculature"]["vessel_density"].as_f64().unwrap()).abs() < 1e-6);
            assert!((me["vasculature"]["hypoxia_index"].as_f64().unwrap() - m0["vasculature"]["hypoxia_index"].as_f64().unwrap()).abs() < 1e-6);
            assert!(mf["vasculature"]["vessel_density"].as_f64().unwrap() < m0["vasculature"]["vessel_density"].as_f64().unwrap() - 0.05);
        }
        assert!(fib["fibroblasts"]["fibroblast_activity"].as_f64().unwrap() > 0.30);
        assert!(fib["fibroblasts"]["ecm_stiffness"].as_f64().unwrap() > 1.25);

        // 4. Healthy basal organ (zero gene perturbation) -> exact homeostatic fixed point
        let healthy = e
            .organ_microenv_state_json(r#"{"subject":"female_ref","horizon_days":365}"#, "liver")
            .unwrap();
        assert_eq!(healthy["context"], "healthy_homeostatic_tissue");
        assert_eq!(healthy["fibroblasts"]["caf_activation"].as_f64().unwrap(), 0.0);
        assert_eq!(healthy["fibroblasts"]["bm_integrity"].as_f64().unwrap(), 1.0);
        assert_eq!(healthy["vasculature"]["hypoxia_index"].as_f64().unwrap(), 0.0);
        assert_eq!(healthy["vasculature"]["vessel_density"].as_f64().unwrap(), 1.0);

        // 5. subject="both" wrapper works cleanly
        let both = e
            .organ_microenv_state_json(r#"{"signature":"cancer_crc","subject":"both","horizon_days":1825}"#, "colon")
            .unwrap();
        assert_eq!(both["subject"], "both");
        assert_eq!(both["female_ref"]["context"], "primary_tumour_microenvironment");
        assert_eq!(both["male_ref"]["context"], "primary_tumour_microenvironment");
    }

    #[test]
    fn tme_longitudinal_prefix_consistency_and_determinism() {
        let e = load();
        let a = e
            .run_json(r#"{"signature":"cancer_luad","subject":"male_ref","drugs":[{"id":"osimertinib"}],"horizon_days":365}"#)
            .unwrap();
        let b = e
            .run_json(r#"{"signature":"cancer_luad","subject":"male_ref","drugs":[{"id":"osimertinib"}],"horizon_days":1825}"#)
            .unwrap();
        for key in ["vessel_density", "caf_activation", "ecm_stiffness", "bm_integrity", "immune_evasion_index", "ctc_flux"] {
            let s1 = a["long_horizon"]["oncology"]["tissue_microenv"][key].as_array().unwrap();
            let s2 = b["long_horizon"]["oncology"]["tissue_microenv"][key].as_array().unwrap();
            assert_eq!(s1, &s2[..s1.len()], "tissue_microenv.{key} must be prefix-consistent across horizons");
        }
    }

    #[test]
    fn oncology_dose_scale_is_continuous_near_zero_across_all_23_pairs_and_combos() {
        let e = load();
        let cancers: [(&str, &str); 12] = [
            ("cancer_luad", "osimertinib"),
            ("cancer_luminal", "palbociclib"),
            ("cancer_her2", "trastuzumab"),
            ("cancer_tnbc", "olaparib"),
            ("cancer_crc", "cetuximab"),
            ("cancer_ccrcc", "sunitinib"),
            ("cancer_pdac", "sotorasib"),
            ("cancer_gbm", "temozolomide"),
            ("cancer_melanoma", "vemurafenib"),
            ("cancer_hcc", "sorafenib"),
            ("cancer_prostate", "enzalutamide"),
            ("cancer_aml", "venetoclax"),
        ];
        let mut checked = 0usize;
        for subject in ["female_ref", "male_ref"] {
            for &(sig, drug) in &cancers {
                if sig == "cancer_prostate" && subject == "female_ref" {
                    continue;
                }
                let r0 = e
                    .run_json(&json!({"signature":sig,"subject":subject,"drugs":[{"id":drug,"dose_scale":0.0}],"horizon_days":365}).to_string())
                    .unwrap();
                let reps = e
                    .run_json(&json!({"signature":sig,"subject":subject,"drugs":[{"id":drug,"dose_scale":1e-9}],"horizon_days":365}).to_string())
                    .unwrap();
                let b0 = r0["long_horizon"]["oncology"]["clonal_relapse"]["total_burden_fraction"]
                    .as_array()
                    .unwrap()
                    .last()
                    .unwrap()
                    .as_f64()
                    .unwrap();
                let be = reps["long_horizon"]["oncology"]["clonal_relapse"]["total_burden_fraction"]
                    .as_array()
                    .unwrap()
                    .last()
                    .unwrap()
                    .as_f64()
                    .unwrap();
                assert!(
                    (be - b0).abs() < 1e-4,
                    "{subject} {sig} {drug}: discontinuous jump at 1e-9 ({b0} -> {be})"
                );
                assert_eq!(
                    r0["long_horizon"]["oncology"]["clonal_relapse"]["relapse_day"],
                    reps["long_horizon"]["oncology"]["clonal_relapse"]["relapse_day"],
                    "{subject} {sig} {drug}: relapse_day jumped at 1e-9"
                );
                checked += 1;
            }
            // Exact Astra #2 combo counterexample: 5-year LUAD osimertinib x1 + bevacizumab x 0 vs 1e-12
            let c0 = e
                .run_json(&json!({"signature":"cancer_luad","subject":subject,"drugs":[{"id":"osimertinib","dose_scale":1.0},{"id":"bevacizumab","dose_scale":0.0}],"horizon_days":1825}).to_string())
                .unwrap();
            let ce = e
                .run_json(&json!({"signature":"cancer_luad","subject":subject,"drugs":[{"id":"osimertinib","dose_scale":1.0},{"id":"bevacizumab","dose_scale":1e-12}],"horizon_days":1825}).to_string())
                .unwrap();
            let cb0 = c0["long_horizon"]["oncology"]["clonal_relapse"]["total_burden_fraction"]
                .as_array()
                .unwrap()
                .last()
                .unwrap()
                .as_f64()
                .unwrap();
            let cbe = ce["long_horizon"]["oncology"]["clonal_relapse"]["total_burden_fraction"]
                .as_array()
                .unwrap()
                .last()
                .unwrap()
                .as_f64()
                .unwrap();
            assert!(
                (cbe - cb0).abs() < 1e-4,
                "{subject} LUAD combo cliff at bevacizumab=1e-12 ({cb0} -> {cbe})"
            );
            assert_eq!(
                c0["long_horizon"]["oncology"]["clonal_relapse"]["relapse_day"],
                ce["long_horizon"]["oncology"]["clonal_relapse"]["relapse_day"],
                "{subject} LUAD combo relapse_day cliff at bevacizumab=1e-12"
            );
        }
        assert_eq!(checked, 23, "must verify all 23 eligible subject-cancer pairs");
    }

    #[test]
    fn organ_microenv_registry_alias_and_nested_flora_profile_checks() {
        let e = load();
        // 1. Unknown organ keys must be rejected cleanly (never fabricated as healthy tissue)
        assert!(e.organ_microenv_state_json(r#"{"subject":"female_ref","horizon_days":365}"#, "madeup").is_err());
        assert!(e.organ_microenv_state_json(r#"{"subject":"both","horizon_days":365}"#, "madeup").is_err());

        // 2. Sex-specific absent anatomy must be rejected on single subject and null on "both"
        assert!(e.organ_microenv_state_json(r#"{"subject":"female_ref","horizon_days":365}"#, "prostate").is_err());
        assert!(e.organ_microenv_state_json(r#"{"subject":"female_ref","horizon_days":365}"#, "testis").is_err());
        assert!(e.organ_microenv_state_json(r#"{"subject":"male_ref","horizon_days":365}"#, "ovary").is_err());
        assert!(e.organ_microenv_state_json(r#"{"subject":"male_ref","horizon_days":365}"#, "vagina").is_err());
        assert!(e.organ_microenv_state_json(r#"{"subject":"male_ref","horizon_days":365}"#, "prostate").is_ok());
        assert!(e.organ_microenv_state_json(r#"{"subject":"female_ref","horizon_days":365}"#, "ovary").is_ok());
        let both_prostate = e.organ_microenv_state_json(r#"{"subject":"both","horizon_days":365}"#, "prostate").unwrap();
        assert!(both_prostate["female_ref"].is_null());
        assert!(both_prostate["male_ref"].is_object());

        // 3. gut <-> colon alias parity AND nested microbiome_delta.flora_profile propagation
        for sig in ["ibs_d_bile_dysbiosis", "cancer_crc"] {
            for subject in ["female_ref", "male_ref"] {
                let q = json!({"signature": sig, "subject": subject, "horizon_days": 30}).to_string();
                let run = e.run_json(&q).unwrap();
                let parent_flora = &run["microbiome_delta"]["flora_profile"];
                assert!(parent_flora.is_object(), "{sig}/{subject} parent flora_profile must exist");
                let c = e.organ_microenv_state_json(&q, "colon").unwrap();
                let g = e.organ_microenv_state_json(&q, "gut").unwrap();
                assert_eq!(c["organ_impact_delta_pct"], g["organ_impact_delta_pct"], "{sig}/{subject} colon vs gut impact");
                assert_eq!(c["context"], g["context"], "{sig}/{subject} colon vs gut context");
                assert_eq!(&c["flora_profile"], parent_flora, "{sig}/{subject} colon flora_profile must match parent");
                assert_eq!(&g["flora_profile"], parent_flora, "{sig}/{subject} gut flora_profile must match parent");
                let sk = e.organ_microenv_state_json(&q, "skin").unwrap();
                assert_eq!(&sk["flora_profile"], parent_flora, "{sig}/{subject} skin flora_profile must match parent");
            }
        }
    }
}
