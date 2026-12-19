//! Molecular Sandbox in pure Rust: the 100-reaction Human1 metabolism core, the signed gene graph, the 3D tumour
//! microenvironment and the ten ODE-bridged organ cascades (served from a pre-baked static table).
//!
//! This is a line-for-line port of `sim/molecular/{metabolism_core,gene_bridge,tme}.py` and the adapter
//! `engine/molecular_api.py`, so the viewer needs no Python, SciPy or HTTP API. The three data files it reads are
//! static routes the page fetches once: `human1_core.json`, `gene_bridge.json` and `cascades_static.json`
//! (written at build time by `tools/bake_molecular_cascades.py`, which is where SciPy is used).
//!
//! Numbers follow Python's `round(x, n)` (correctly rounded decimal) so the JSON equals the Python output.
pub mod bioenergetics;
mod cancer;
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, BTreeSet, HashMap};

pub const SUBJECTS: [&str; 2] = ["female_ref", "male_ref"];
pub const DRUGS: [&str; 4] = ["doxorubicin", "methotrexate", "metformin", "5-FU"];
pub const TME_ORGANS: [&str; 3] = ["liver", "kidney", "lung"];
const LOCAL: [&str; 5] = ["warburg_index", "warburg_lactate_flux", "total_atp_flux", "glycolysis_flux", "oxphos_atp_flux"];
const REQUIRED: [&str; 36] = [
    "MAR05029", "MAR05029_SLC2A4", "MAR04394", "MAR04394_HK2", "MAR04394_GCK", "MAR04379", "MAR04304", "MAR09517",
    "MAR06921", "MAR04652_ETC", "MAR06918", "MAR06914", "MAR06916", "MAR04926", "MAR08746", "MAR04388", "MAR06048",
    "MAR05308", "MAR03892", "MAR00216", "MAR02626", "MAR03115", "MAR04145", "MAR03957", "MAR06413", "MAR04652",
    "MAR13080", "MAR04149", "MAR07673", "MAR02182", "MAR04101", "MAR04377", "MAR04521", "MAR04655", "MAR04644",
    "MAR04575",
];
const REQUIRED_MORE: [&str; 7] = ["MAR04621", "MAR04806", "MAR04034", "MAR08654", "MAR03809", "MAR03811", "MAR03816"];

// ---------------------------------------------------------------------------------------------------------------
// Python-compatible number helpers
// ---------------------------------------------------------------------------------------------------------------

/// Python `round(x, nd)`: the correctly rounded decimal of the exact binary value.
///
/// Fast path: scale by 10^nd, take the nearest integer k and return k / 10^nd. That quotient is correctly rounded by IEEE
/// division, so it is the double nearest to the decimal k * 10^-nd, which is exactly what Python returns. It is only used
/// when x * 10^nd is not within a safe margin of a .5 tie (where the scaling error could pick the wrong neighbour);
/// ties and huge values take the exact decimal formatting path.
pub fn pyround(x: f64, nd: usize) -> f64 {
    if !x.is_finite() {
        return x;
    }
    if nd <= 15 {
        const P: [f64; 16] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15];
        let p = P[nd];
        let y = x * p;
        if y.abs() < 1.0e9 {
            let f = y.floor();
            let frac = y - f;
            // x * p carries a relative error of 2^-53, i.e. under 1.2e-7 here, so 1e-6 from the tie is safe
            if (frac - 0.5).abs() > 1e-6 {
                let k = if frac > 0.5 { f + 1.0 } else { f };
                let r = k / p;
                // keep the sign of a rounded-to-zero negative, like Python (-0.0)
                return if r == 0.0 && x.is_sign_negative() { -0.0 } else { r };
            }
        }
    }
    format!("{:.*}", nd, x).parse().unwrap_or(x)
}

/// Python `format(x, "g")`: six significant digits, trailing zeros removed.
pub fn fmt_g(x: f64) -> String {
    if x == 0.0 {
        return "0".into();
    }
    if !x.is_finite() {
        return if x.is_nan() { "nan".into() } else if x > 0.0 { "inf".into() } else { "-inf".into() };
    }
    let s = format!("{:.5e}", x);
    let (mant, exp) = s.split_once('e').unwrap_or((&s, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let trim = |t: String| -> String {
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t
        }
    };
    if exp < -4 || exp >= 6 {
        format!("{}e{}{:02}", trim(mant.to_string()), if exp < 0 { '-' } else { '+' }, exp.abs())
    } else {
        trim(format!("{:.*}", (5 - exp).max(0) as usize, x))
    }
}

fn num(v: &Value, k: &str) -> Result<f64, String> {
    v.get(k).and_then(Value::as_f64).ok_or_else(|| format!("missing number '{k}'"))
}
fn text(v: &Value, k: &str) -> Result<String, String> {
    v.get(k).and_then(Value::as_str).map(str::to_string).ok_or_else(|| format!("missing text '{k}'"))
}
fn arr<'a>(v: &'a Value, k: &str) -> Result<&'a Vec<Value>, String> {
    v.get(k).and_then(Value::as_array).ok_or_else(|| format!("missing array '{k}'"))
}
fn obj<'a>(v: &'a Value, k: &str) -> Result<&'a Map<String, Value>, String> {
    v.get(k).and_then(Value::as_object).ok_or_else(|| format!("missing object '{k}'"))
}

/// Parse a request body like the Python adapter: at most 1 KiB, well-formed JSON, no duplicated object key.
pub fn parse_request(body: &str) -> Result<Value, String> {
    use serde::de::{self, Deserialize, Deserializer, MapAccess, SeqAccess, Visitor};
    struct Strict(Value);
    struct V;
    impl<'de> Visitor<'de> for V {
        type Value = Value;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("JSON")
        }
        fn visit_bool<E>(self, v: bool) -> Result<Value, E> {
            Ok(Value::Bool(v))
        }
        fn visit_i64<E>(self, v: i64) -> Result<Value, E> {
            Ok(json!(v))
        }
        fn visit_u64<E>(self, v: u64) -> Result<Value, E> {
            Ok(json!(v))
        }
        fn visit_f64<E>(self, v: f64) -> Result<Value, E> {
            Ok(json!(v))
        }
        fn visit_str<E>(self, v: &str) -> Result<Value, E> {
            Ok(Value::String(v.to_string()))
        }
        fn visit_unit<E>(self) -> Result<Value, E> {
            Ok(Value::Null)
        }
        fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Value, A::Error> {
            let mut out = vec![];
            while let Some(Strict(v)) = seq.next_element()? {
                out.push(v);
            }
            Ok(Value::Array(out))
        }
        fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Value, A::Error> {
            let mut out = Map::new();
            while let Some((k, Strict(v))) = map.next_entry::<String, Strict>()? {
                if out.insert(k, v).is_some() {
                    return Err(de::Error::custom("Duplicate JSON key"));
                }
            }
            Ok(Value::Object(out))
        }
    }
    impl<'de> Deserialize<'de> for Strict {
        fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
            d.deserialize_any(V).map(Strict)
        }
    }
    if body.len() > 1024 {
        return Err("Body too large".into());
    }
    serde_json::from_str::<Strict>(body).map(|s| s.0).map_err(|e| {
        if e.to_string().contains("Duplicate JSON key") { "Duplicate JSON key".into() } else { "Malformed JSON".into() }
    })
}

// ---------------------------------------------------------------------------------------------------------------
// Data
// ---------------------------------------------------------------------------------------------------------------

struct Reaction {
    id: String,
    pathway: String,
    genes: Vec<String>,
    pools: Vec<Vec<String>>,
    vmax: f64,
}

struct DrugKi {
    target: String,
    ki: f64,
    hill: f64,
    imax: f64,
}

struct BridgeGene {
    tier: String,
    ntpm: BTreeMap<String, f64>,
}

struct Edge {
    source: String,
    target: String,
    sign: f64,
    weight: f64,
    pmid: String,
    tier: String,
}

struct Cascade {
    kind: String,
    origin: String,
    target: String,
    references: Vec<i64>,
    subject_specific: bool,
    compound: Option<String>,
    reciprocal: Vec<String>,
    baseline: HashMap<String, Map<String, Value>>,
    fields: HashMap<String, Vec<String>>,
    rows: HashMap<String, Vec<Vec<Option<f64>>>>,
}

#[derive(Clone, Copy)]
struct Host {
    krogh_k: f64,
    km: f64,
    vo2: f64,
    flow: f64,
}

pub struct Molecular {
    tissues: Vec<String>,
    drug_ki: BTreeMap<String, DrugKi>,
    reactions: Vec<Reaction>,
    /// per-gene HPA tissue values of the core (gene -> tissue name -> nTPM)
    core_ntpm: HashMap<String, BTreeMap<String, f64>>,
    /// gene -> per-tissue enzyme scale (indexed like `tissues`)
    scale: HashMap<String, Vec<f64>>,
    /// per tissue and reaction: the isozyme-mean enzyme scale with no gene perturbation (the common case, cached)
    base_mean: Vec<Vec<f64>>,
    /// gene -> indices of the reactions it catalyses
    gene_rxns: HashMap<String, Vec<usize>>,
    rxn_ix: HashMap<String, usize>,
    bridge_genes: BTreeMap<String, BridgeGene>,
    edges: Vec<Edge>,
    panel: BTreeMap<String, Vec<Option<f64>>>,
    grid: Vec<f64>,
    cascades: BTreeMap<String, Cascade>,
    host: HashMap<(String, String), Host>,
    pub blood_life_days: Option<f64>,
}

fn tissue_alias(key: &str) -> Option<&'static str> {
    Some(match key.trim().to_lowercase().as_str() {
        "liver" | "hepatic" => "liver",
        "kidney" | "renal" => "kidney",
        "muscle" | "skeletal_muscle" | "skeletal muscle" => "skeletal muscle",
        "heart" | "heart_muscle" | "heart muscle" => "heart muscle",
        "lung" => "lung",
        "brain" | "cerebral cortex" => "cerebral cortex",
        "adipose" | "adipose tissue" => "adipose tissue",
        "pancreas" => "pancreas",
        "bone_marrow" | "bone marrow" => "bone marrow",
        "colon" => "colon",
        _ => return None,
    })
}

/// Everything `classify_gene` reports.
pub struct GeneInfo {
    pub gene: String,
    pub tier: String,
    pub ntpm: BTreeMap<String, f64>,
}

pub struct Propagation {
    pub inputs: BTreeMap<String, f64>,
    pub log2_activity: BTreeMap<String, f64>,
    pub fold_activity: BTreeMap<String, f64>,
    pub activated_edges: Vec<Value>,
    pub evidence_tiers: BTreeMap<String, String>,
}

#[derive(Clone)]
pub struct Env {
    pub tissue: String,
    pub po2_mmhg: f64,
    pub glucose_mm: f64,
    pub insulin_rel: f64,
    pub glutamine_mm: f64,
    pub fatty_acid_mm: f64,
    pub drugs_um: Vec<(String, f64)>,
    pub gene_multipliers: Vec<(String, f64)>,
    pub tumour_mode: bool,
}

impl Default for Env {
    fn default() -> Self {
        Env {
            tissue: "liver".into(),
            po2_mmhg: 35.0,
            glucose_mm: 5.0,
            insulin_rel: 1.0,
            glutamine_mm: 0.6,
            fatty_acid_mm: 0.5,
            drugs_um: vec![],
            gene_multipliers: vec![],
            tumour_mode: false,
        }
    }
}

/// `MetabolicState` of the Python core (already rounded exactly like it).
pub struct Metab {
    pub tissue: String,
    pub po2_mmhg: f64,
    pub glucose_mm: f64,
    pub hif1a_activity: f64,
    pub glycolysis_flux: f64,
    pub warburg_lactate_flux: f64,
    pub pdh_flux: f64,
    pub tca_flux: f64,
    pub oxphos_atp_flux: f64,
    pub glycolytic_atp_flux: f64,
    pub total_atp_flux: f64,
    pub warburg_index: f64,
    pub o2_consumption_mmol_l_min: f64,
    pub vo2_per_vol_s_inv: f64,
    pub ppp_flux: f64,
    pub glutaminolysis_flux: f64,
    pub beta_oxidation_flux: f64,
    pub lipogenesis_flux: f64,
    pub gluconeogenesis_flux: f64,
    pub nucleotide_flux: f64,
    pub urea_flux: f64,
    pub proliferation_index: f64,
    pub drug_inhibition: BTreeMap<String, f64>,
    pub reaction_fluxes: BTreeMap<String, f64>,
}

impl Propagation {
    /// The same JSON object the Python `PropagationResult` serialises to.
    pub fn to_value(&self) -> Value {
        json!({"inputs": self.inputs, "log2_activity": self.log2_activity, "fold_activity": self.fold_activity,
               "activated_edges": self.activated_edges, "evidence_tiers": self.evidence_tiers})
    }
}

impl Metab {
    /// The same JSON object as `dataclasses.asdict(MetabolicState)`.
    pub fn to_value(&self) -> Value {
        json!({"tissue": self.tissue, "po2_mmhg": self.po2_mmhg, "glucose_mM": self.glucose_mm,
               "hif1a_activity": self.hif1a_activity, "glycolysis_flux": self.glycolysis_flux,
               "warburg_lactate_flux": self.warburg_lactate_flux, "pdh_flux": self.pdh_flux, "tca_flux": self.tca_flux,
               "oxphos_atp_flux": self.oxphos_atp_flux, "glycolytic_atp_flux": self.glycolytic_atp_flux,
               "total_atp_flux": self.total_atp_flux, "warburg_index": self.warburg_index,
               "o2_consumption_mmol_L_min": self.o2_consumption_mmol_l_min,
               "vo2_per_vol_s_inv": self.vo2_per_vol_s_inv, "ppp_flux": self.ppp_flux,
               "glutaminolysis_flux": self.glutaminolysis_flux, "beta_oxidation_flux": self.beta_oxidation_flux,
               "lipogenesis_flux": self.lipogenesis_flux, "gluconeogenesis_flux": self.gluconeogenesis_flux,
               "nucleotide_flux": self.nucleotide_flux, "urea_flux": self.urea_flux,
               "proliferation_index": self.proliferation_index, "drug_inhibition": self.drug_inhibition,
               "reaction_fluxes": self.reaction_fluxes})
    }

    pub fn get(&self, name: &str) -> Option<f64> {
        Some(match name {
            "warburg_index" => self.warburg_index,
            "warburg_lactate_flux" => self.warburg_lactate_flux,
            "total_atp_flux" => self.total_atp_flux,
            "glycolysis_flux" => self.glycolysis_flux,
            "oxphos_atp_flux" => self.oxphos_atp_flux,
            "hif1a_activity" => self.hif1a_activity,
            "pdh_flux" => self.pdh_flux,
            "tca_flux" => self.tca_flux,
            "glycolytic_atp_flux" => self.glycolytic_atp_flux,
            "o2_consumption_mmol_L_min" => self.o2_consumption_mmol_l_min,
            "vo2_per_vol_s_inv" => self.vo2_per_vol_s_inv,
            "ppp_flux" => self.ppp_flux,
            "glutaminolysis_flux" => self.glutaminolysis_flux,
            "beta_oxidation_flux" => self.beta_oxidation_flux,
            "lipogenesis_flux" => self.lipogenesis_flux,
            "gluconeogenesis_flux" => self.gluconeogenesis_flux,
            "nucleotide_flux" => self.nucleotide_flux,
            "urea_flux" => self.urea_flux,
            "proliferation_index" => self.proliferation_index,
            _ => return None,
        })
    }
}

impl Molecular {
    pub fn from_json(core: &str, bridge: &str, cascades: &str) -> Result<Self, String> {
        let core: Value = serde_json::from_str(core).map_err(|e| format!("human1_core.json: {e}"))?;
        let bridge: Value = serde_json::from_str(bridge).map_err(|e| format!("gene_bridge.json: {e}"))?;
        let casc: Value = serde_json::from_str(cascades).map_err(|e| format!("cascades_static.json: {e}"))?;

        let tissues: Vec<String> = arr(&core, "tissues")?.iter().filter_map(|v| v.as_str().map(str::to_string)).collect();
        let mut drug_ki = BTreeMap::new();
        for (k, v) in obj(&core, "drug_ki")? {
            drug_ki.insert(
                k.clone(),
                DrugKi {
                    target: text(v, "target_reaction")?,
                    ki: num(v, "ki_uM")?,
                    hill: v.get("hill_n").and_then(Value::as_f64).unwrap_or(1.0),
                    imax: v.get("max_inhibition").and_then(Value::as_f64).unwrap_or(0.95),
                },
            );
        }
        let mut reactions = Vec::new();
        for r in arr(&core, "reactions")? {
            let lane: Vec<String> = serde_json::from_value(r.get("reference_lane").unwrap_or(&r["genes"]).clone())
                .map_err(|_| "invalid reaction lane")?;
            let pools: Vec<Vec<String>> = match r.get("required_pools") {
                Some(v) => serde_json::from_value(v.clone()).map_err(|_| "invalid required pools")?,
                None => vec![lane.clone()],
            };
            if lane.is_empty() || pools.is_empty() || pools.iter().any(|p| p.is_empty()
                || p.iter().any(|g| !arr(r, "genes").is_ok_and(|a| a.iter().any(|v| v == g)))) {
                return Err("empty or unknown reaction members".into());
            }
            reactions.push(Reaction {
                id: text(r, "id")?,
                pathway: text(r, "pathway")?,
                genes: lane,
                pools,
                vmax: num(r, "vmax_base_mmol_L_min")?,
            });
        }
        for id in REQUIRED.iter().chain(REQUIRED_MORE.iter()) {
            if !reactions.iter().any(|r| r.id == *id) {
                return Err(format!("human1_core.json lacks reaction {id}"));
            }
        }
        let mut core_ntpm = HashMap::new();
        for (g, rec) in obj(&core, "hpa_v26_ntpm")? {
            let mut t = BTreeMap::new();
            if let Some(m) = rec.get("tissues").and_then(Value::as_object) {
                for (k, v) in m {
                    if let Some(x) = v.as_f64() {
                        t.insert(k.clone(), x);
                    }
                }
            }
            core_ntpm.insert(g.clone(), t);
        }
        // hpa_enzyme_scale for every (gene, tissue)
        let mut scale = HashMap::new();
        for (g, tv) in &core_ntpm {
            let mut pos: Vec<f64> = tv.values().copied().filter(|v| *v > 0.1).collect();
            pos.sort_by(f64::total_cmp);
            let reference = if pos.is_empty() { 0.0 } else { pos[pos.len() / 2] };
            let per: Vec<f64> = tissues
                .iter()
                .map(|t| {
                    if pos.is_empty() {
                        return 0.1;
                    }
                    let val = tv.get(t).copied().unwrap_or(0.0);
                    ((val + 0.05) / (reference + 0.05)).sqrt().clamp(0.05, 4.0)
                })
                .collect();
            scale.insert(g.clone(), per);
        }

        let rxn_ix: HashMap<String, usize> = reactions.iter().enumerate().map(|(i, r)| (r.id.clone(), i)).collect();
        let mut gene_rxns: HashMap<String, Vec<usize>> = HashMap::new();
        for (i, r) in reactions.iter().enumerate() {
            for g in r.pools.iter().flatten().collect::<BTreeSet<_>>() {
                gene_rxns.entry(g.clone()).or_default().push(i);
            }
        }
        let base_mean: Vec<Vec<f64>> = (0..tissues.len())
            .map(|ti| {
                reactions
                    .iter()
                    .map(|r| {
                        let mut sum = 0.0;
                        for g in &r.genes {
                            sum += scale.get(g).map(|v| v[ti]).unwrap_or(1.0) * 1.0;
                        }
                        sum / (r.genes.len().max(1) as f64)
                    })
                    .collect()
            })
            .collect();

        let mut bridge_genes = BTreeMap::new();
        for (g, v) in obj(&bridge, "genes")? {
            let mut ntpm = BTreeMap::new();
            if let Some(m) = v.get("hpa_v26_ntpm").and_then(Value::as_object) {
                for (k, x) in m {
                    if let Some(x) = x.as_f64() {
                        ntpm.insert(k.clone(), x);
                    }
                }
            }
            bridge_genes.insert(g.clone(), BridgeGene { tier: text(v, "evidence_tier")?, ntpm });
        }
        let mut edges = Vec::new();
        for e in arr(&bridge, "edges")? {
            edges.push(Edge {
                source: text(e, "source")?,
                target: text(e, "target")?,
                sign: num(e, "sign")?,
                weight: num(e, "weight")?,
                pmid: text(e, "pmid")?,
                tier: text(e, "evidence_tier")?,
            });
        }

        let grid: Vec<f64> = arr(&casc, "grid")?.iter().filter_map(Value::as_f64).collect();
        let mut panel = BTreeMap::new();
        for (g, v) in obj(&casc, "panel_genes")? {
            panel.insert(g.clone(), v.as_array().map(|a| a.iter().map(Value::as_f64).collect()).unwrap_or_default());
        }
        let mut cascades_out = BTreeMap::new();
        for (gene, c) in obj(&casc, "cascades")? {
            let mut baseline = HashMap::new();
            let mut fields = HashMap::new();
            let mut rows = HashMap::new();
            for (k, b) in obj(c, "baseline")? {
                baseline.insert(k.clone(), b.as_object().cloned().unwrap_or_default());
            }
            for (k, ch) in obj(c, "changed")? {
                fields.insert(k.clone(), arr(ch, "fields")?.iter().filter_map(|f| f.as_str().map(str::to_string)).collect());
                rows.insert(
                    k.clone(),
                    arr(ch, "rows")?
                        .iter()
                        .map(|r| r.as_array().map(|a| a.iter().map(Value::as_f64).collect()).unwrap_or_default())
                        .collect(),
                );
            }
            cascades_out.insert(
                gene.clone(),
                Cascade {
                    kind: text(c, "kind")?,
                    origin: text(c, "origin")?,
                    target: text(c, "target")?,
                    references: arr(c, "references")?.iter().filter_map(Value::as_i64).collect(),
                    subject_specific: c.get("subject_specific").and_then(Value::as_bool).unwrap_or(false),
                    compound: c.get("compound").and_then(Value::as_str).map(str::to_string),
                    reciprocal: c
                        .get("reciprocal")
                        .and_then(Value::as_array)
                        .map(|a| a.iter().filter_map(|x| x.as_str().map(str::to_string)).collect())
                        .unwrap_or_default(),
                    baseline,
                    fields,
                    rows,
                },
            );
        }
        let mut host = HashMap::new();
        for (organ, per) in obj(&casc, "tme_host")? {
            for (subject, h) in per.as_object().ok_or("tme_host")? {
                host.insert(
                    (organ.clone(), subject.clone()),
                    Host {
                        krogh_k: num(h, "krogh_k")?,
                        km: num(h, "mm_km_mmhg")?,
                        vo2: num(h, "vo2_per_vol")?,
                        flow: num(h, "bed_flow_per_vol")?,
                    },
                );
            }
        }
        // panel-only genes carry their values per core tissue (same order as `tissues`)
        let panel_tissues: Vec<String> = arr(&casc, "panel_tissues")?.iter().filter_map(|v| v.as_str().map(str::to_string)).collect();
        if panel_tissues != tissues {
            return Err("cascades_static.json panel_tissues do not match human1_core tissues".into());
        }
        Ok(Molecular {
            tissues,
            drug_ki,
            reactions,
            core_ntpm,
            scale,
            base_mean,
            gene_rxns,
            rxn_ix,
            bridge_genes,
            edges,
            panel,
            grid,
            cascades: cascades_out,
            host,
            blood_life_days: casc.get("blood_erythrocyte_life_days").and_then(Value::as_f64),
        })
    }

    fn tissue_index(&self, name: &str) -> Option<usize> {
        self.tissues.iter().position(|t| t == name)
    }

    // -----------------------------------------------------------------------------------------------------------
    // gene_bridge: classification and signed propagation
    // -----------------------------------------------------------------------------------------------------------

    pub fn classify(&self, symbol: &str) -> GeneInfo {
        let sym = symbol.trim().to_uppercase();
        if let Some(g) = self.bridge_genes.get(&sym) {
            return GeneInfo { gene: sym, tier: g.tier.clone(), ntpm: g.ntpm.clone() };
        }
        if let Some(t) = self.core_ntpm.get(&sym) {
            let tier = if t.is_empty() && !self.gene_rxns.contains_key(&sym) { "read_only_hpa" } else { "direct_ode" };
            return GeneInfo { gene: sym, tier: tier.into(), ntpm: t.clone() };
        }
        if let Some(vals) = self.panel.get(&sym) {
            let mut m = BTreeMap::new();
            for (i, t) in self.tissues.iter().enumerate() {
                if let Some(Some(x)) = vals.get(i) {
                    m.insert(t.clone(), *x);
                }
            }
            return GeneInfo { gene: sym, tier: "read_only_hpa".into(), ntpm: m };
        }
        GeneInfo { gene: sym, tier: "read_only_hpa".into(), ntpm: BTreeMap::new() }
    }

    pub fn propagate(&self, gene_multipliers: &[(String, f64)]) -> Propagation {
        const STEPS: usize = 4;
        const DAMPING: f64 = 0.85;
        const MAX_LOG2: f64 = 2.5;
        let mut norm_in: BTreeMap<String, f64> = BTreeMap::new();
        for (k, v) in gene_multipliers {
            norm_in.insert(k.trim().to_uppercase(), v.max(0.0));
        }
        let mut pinned: BTreeMap<String, f64> = BTreeMap::new();
        for (g, m) in &norm_in {
            pinned.insert(g.clone(), if *m <= 1e-4 { -MAX_LOG2 } else { m.log2().clamp(-MAX_LOG2, MAX_LOG2) });
        }
        let mut nodes: BTreeSet<String> = self.bridge_genes.keys().cloned().collect();
        nodes.extend(pinned.keys().cloned());
        for e in &self.edges {
            nodes.insert(e.source.clone());
            nodes.insert(e.target.clone());
        }
        let mut in_edges: HashMap<&str, Vec<&Edge>> = HashMap::new();
        for e in &self.edges {
            in_edges.entry(e.target.as_str()).or_default().push(e);
        }
        let mut state: BTreeMap<String, f64> = nodes.iter().map(|n| (n.clone(), pinned.get(n).copied().unwrap_or(0.0))).collect();
        for _ in 0..STEPS {
            let mut nxt = state.clone();
            for n in &nodes {
                if let Some(p) = pinned.get(n) {
                    nxt.insert(n.clone(), *p);
                    continue;
                }
                let Some(inc) = in_edges.get(n.as_str()) else { continue };
                let mut drive = 0.0;
                for e in inc {
                    let src = state.get(&e.source).copied().unwrap_or(0.0);
                    if src.abs() > 1e-9 {
                        drive += e.sign * e.weight * DAMPING * src;
                    }
                }
                nxt.insert(n.clone(), MAX_LOG2 * (drive / MAX_LOG2).tanh());
            }
            state = nxt;
        }
        let mut fold: BTreeMap<String, f64> = state.iter().map(|(n, v)| (n.clone(), pyround(2f64.powf(*v), 4))).collect();
        for (g, m) in &norm_in {
            if *m == 0.0 {
                fold.insert(g.clone(), 0.0);
            }
        }
        let activated_edges = self
            .edges
            .iter()
            .filter(|e| state.get(&e.source).copied().unwrap_or(0.0).abs() > 0.05)
            .map(|e| {
                json!({"source": e.source, "target": e.target, "sign": e.sign as i64, "pmid": e.pmid,
                       "evidence_tier": e.tier, "source_fold": fold[&e.source], "target_fold": fold[&e.target]})
            })
            .collect();
        let evidence_tiers = nodes.iter().map(|n| (n.clone(), self.classify(n).tier)).collect();
        Propagation {
            inputs: norm_in,
            log2_activity: state.iter().map(|(k, v)| (k.clone(), pyround(*v, 4))).collect(),
            fold_activity: fold,
            activated_edges,
            evidence_tiers,
        }
    }

    // -----------------------------------------------------------------------------------------------------------
    // metabolism_core
    // -----------------------------------------------------------------------------------------------------------

    fn drug_factor(&self, name: &str, conc: f64) -> f64 {
        let Some(spec) = self.drug_ki.get(name) else { return 1.0 };
        if conc <= 0.0 {
            return 1.0;
        }
        let inh = spec.imax * conc.powf(spec.hill) / (conc.powf(spec.hill) + spec.ki.powf(spec.hill));
        (1.0 - inh).max(1e-4)
    }

    // CNF over Human-GEM gene products. OR pools share the lane in proportion
    // to sqrt(nTPM). No expression evidence means no inferred rescue or loss.
    // Single structural subunits are obligatory regardless of RNA coverage.
    fn capacity(&self, r: &Reaction, tissue: &str, folds: &HashMap<String, f64>) -> f64 {
        r.pools.iter().map(|pool| {
            let activity = |g: &String| folds.get(g).copied().unwrap_or(1.0);
            if pool.len() == 1 {
                return activity(&pool[0]);
            }
            let (mut den, mut num) = (0.0, 0.0);
            for g in pool {
                let w = self.core_ntpm.get(g).and_then(|e| e.get(tissue)).copied().unwrap_or(0.0).sqrt();
                den += w;
                num += w * activity(g);
            }
            if den > 0.0 { num / den } else { 1.0 }
        }).fold(f64::INFINITY, f64::min)
    }

    pub fn solve_metabolism(&self, env: &Env) -> Result<Metab, String> {
        self.solve_metabolism_with(env, true)
    }

    /// `with_fluxes = false` skips the 100-entry per-reaction flux map (the tumour shells and local metrics never read it).
    pub fn solve_metabolism_with(&self, env: &Env, with_fluxes: bool) -> Result<Metab, String> {
        let tname = tissue_alias(&env.tissue).ok_or_else(|| format!("Unknown tissue {:?}", env.tissue))?;
        let ti = self.tissue_index(tname).ok_or("tissue is not in the core")?;
        let mut gmult: HashMap<String, f64> = HashMap::new();
        for (k, v) in &env.gene_multipliers {
            gmult.insert(k.to_uppercase(), v.max(0.0));
        }

        let po2 = env.po2_mmhg.max(0.0);
        let f_o2 = po2 / (po2 + 1.0);
        let hif_hypoxia = 1.0 + 3.0 * 49.0 / (po2 * po2 + 49.0);
        let mut hif1a_act = hif_hypoxia * gmult.get("HIF1A").copied().unwrap_or(1.0);
        if env.tumour_mode {
            hif1a_act *= 1.35;
        }
        let hif_boost = hif1a_act.max(0.4).min(4.5);
        let mut eff_g = HashMap::new();
        for (g, sens) in [("SLC2A1", 0.70), ("HK2", 0.65), ("LDHA", 0.75), ("SLC16A3", 0.70), ("PDK1", 0.80)] {
            eff_g.insert(g.to_string(), 1.0 + sens * (hif_boost - 1.0).max(0.0));
        }

        let mut rxn_drug: HashMap<&str, f64> = HashMap::new();
        let mut drug_report: BTreeMap<String, f64> = BTreeMap::new();
        for (dname, conc) in &env.drugs_um {
            if let Some(spec) = self.drug_ki.get(dname) {
                let rem = self.drug_factor(dname, *conc);
                let e = rxn_drug.entry(spec.target.as_str()).or_insert(1.0);
                *e *= rem;
                drug_report.insert(dname.clone(), pyround(1.0 - rem, 4));
            }
        }

        // Keep calibrated WT tissue and HIF gains separate from genotype.
        let mut enz: Vec<f64> = self.base_mean[ti].clone();
        let mut touched = vec![false; self.reactions.len()];
        for g in eff_g.keys().chain(gmult.keys()) {
            if let Some(list) = self.gene_rxns.get(g) {
                for &ri in list {
                    touched[ri] = true;
                }
            }
        }
        for (ri, r) in self.reactions.iter().enumerate() {
            if touched[ri] {
                let mut sum = 0.0;
                for g in &r.genes {
                    let s = self.scale.get(g).map(|v| v[ti]).unwrap_or(1.0);
                    sum += s * eff_g.get(g).copied().unwrap_or(1.0);
                }
                enz[ri] = sum / r.genes.len() as f64 * self.capacity(r, tname, &gmult);
            }
        }
        let vmax: Vec<f64> = self
            .reactions
            .iter()
            .enumerate()
            .map(|(ri, r)| r.vmax * enz[ri] * rxn_drug.get(r.id.as_str()).copied().unwrap_or(1.0))
            .collect();
        let v = |id: &str| -> f64 { vmax[self.rxn_ix[id]] };

        let glc = env.glucose_mm.max(0.0);
        let gln = env.glutamine_mm.max(0.0);
        let fa = env.fatty_acid_mm.max(0.0);
        let ins = env.insulin_rel.max(0.05);
        let tum = env.tumour_mode;

        let v_glut1 = v("MAR05029") * glc / (glc + 3.0);
        let ins_glut4 = 0.15 + 0.85 * (ins / (ins + 1.0));
        let v_glut4 = v("MAR05029_SLC2A4") * ins_glut4 * glc / (glc + 5.0);
        let v_glc_in = v_glut1 + v_glut4;
        let v_hk = v("MAR04394") * glc / (glc + 0.1) + v("MAR04394_HK2") * glc / (glc + 0.2) + v("MAR04394_GCK") * glc / (glc + 8.0);
        let pasteur = 1.0 + 1.2 * (1.0 - f_o2);
        let v_pfk = v("MAR04379") * pasteur * (glc / (glc + 1.0));
        let glycolysis_cap = v_glc_in.min(v_hk).min(v_pfk * if tum { 1.4 } else { 1.0 });

        let ppp_raw = v("MAR04304") * (glc / (glc + 1.0)) * if tum { 1.5 } else { 0.45 };
        let ppp_flux = ppp_raw.min(0.35 * glycolysis_cap);
        let net_glyc = (glycolysis_cap - ppp_flux).max(0.0);
        let pyr_from_glyc = 2.0 * net_glyc;

        let pdk1_brake = 1.0 / (1.0 + 0.25 * (v("MAR09517") / 1.0));
        let c1 = v("MAR06921");
        let c2 = v("MAR04652_ETC");
        let c3 = v("MAR06918");
        let c4 = v("MAR06914") * f_o2;
        let c5 = v("MAR06916");
        let etc_cap = (c1 + 0.4 * c2).min(c3).min(c4).min(c5 / 2.2);

        let pdh_cap = v("MAR04926").min(v("MAR08746") * 2.2 * pdk1_brake) * (etc_cap / (etc_cap + 0.25).max(1e-9));
        let ldh_cap = v("MAR04388").min(v("MAR06048")) * (0.35 + 0.65 * (1.0 - f_o2) + 0.25 * (hif_boost - 1.0).max(0.0));

        let total_pyr_pull = (2.2 * pdh_cap + ldh_cap).max(1e-9);
        let pdh_flux = pdh_cap.min(pyr_from_glyc * (2.2 * pdh_cap / total_pyr_pull));
        let pyr_rem = (pyr_from_glyc - pdh_flux).max(0.0);
        let warburg_lactate = ldh_cap.min(pyr_rem);
        let warburg_index = warburg_lactate / (warburg_lactate + pdh_flux).max(1e-9);

        let gln_cap = v("MAR05308").min(v("MAR03892")) * (gln / (gln + 0.3));
        let glutaminolysis = gln_cap * if tum { 1.35 } else { 0.55 };

        let malonyl = 1.0 / (1.0 + 0.6 * ins);
        let beta_gate = |id: &str| self.capacity(&self.reactions[self.rxn_ix[id]], tname, &gmult);
        let beta_cap = beta_gate("MAR03160").min(beta_gate("MAR03166")).min(1.0) * v("MAR00216").min(v("MAR02626")).min(v("MAR03115")) * malonyl;
        let beta_ox = beta_cap * (fa / (fa + 0.2)) * f_o2 * if tum { 0.45 } else { 1.0 };

        let tca_substrate = pdh_flux + 0.5 * glutaminolysis + 2.0 * beta_ox;
        let tca_enz = v("MAR04145").min(v("MAR03957")).min(v("MAR06413")).min(v("MAR04652"));
        let tca_flux = tca_substrate.min(tca_enz).min(etc_cap * 0.75);

        let nadh = c1.min(3.0 * tca_flux + pdh_flux);
        let fadh2 = c2.min(1.0 * tca_flux + 0.5 * beta_ox);
        let o2_demand = 0.5 * (nadh + fadh2);
        // Bound residual electron entry (including beta oxidation) by the
        // fraction of intact complex III, keeping the reference chain unchanged.
        let bc1 = self.capacity(&self.reactions[self.rxn_ix["MAR06918"]], tname, &gmult);
        let o2_cons = o2_demand.min(0.5 * c4).min(0.5 * (c1 + c2) * bc1);
        let leak = 0.25f64.min(v("MAR13080") / c5.max(0.5));
        let oxphos_atp = c5.min(o2_cons * 4.4 * (1.0 - leak));
        let glycolytic_atp = 2.0 * net_glyc;
        let total_atp = oxphos_atp + glycolytic_atp;

        let vo2 = o2_cons * 22.414e-3 * 0.75 / 60.0;

        let lip_enz = v("MAR04149").min(v("MAR07673")).min(v("MAR02182"));
        let atp_ok = total_atp / (total_atp + 1.0).max(1e-9);
        let lipogenesis = lip_enz * atp_ok * (ins / (ins + 0.8)) * if tum { 1.4 } else { 0.7 };

        let gng_enz = v("MAR04101").min(v("MAR04377")).min(v("MAR04521"));
        let ins_gng = 1.0 / (1.0 + 1.2 * ins);
        let gng_atp = oxphos_atp / (oxphos_atp + 1.5).max(1e-9);
        let gluconeogenesis = gng_enz * ins_gng * gng_atp;

        let dhfr = v("MAR04655");
        let tyms = v("MAR04644");
        let dhodh = v("MAR04575") * (etc_cap / (etc_cap + 0.25).max(1e-9));
        let rrm1 = v("MAR04621");
        let nuc_bottleneck = dhfr.min(tyms).min(dhodh).min(rrm1).min(v("MAR04806")).min(v("MAR04034"));
        let ppp_supply = ppp_flux / (ppp_flux + 0.08).max(1e-9);
        let gln_supply = glutaminolysis / (glutaminolysis + 0.12).max(1e-9);
        let nucleotide = nuc_bottleneck * ppp_supply * gln_supply * atp_ok;

        let urea_enz = v("MAR08654").min(v("MAR03809")).min(v("MAR03811")).min(v("MAR03816"));
        let urea = urea_enz * atp_ok;

        let prolif_raw = (nucleotide / 0.12) * (total_atp / (total_atp + 2.0).max(1e-9));
        let proliferation = prolif_raw.min(3.0).max(0.0);

        let pw = |p: &str| -> f64 {
            match p {
                "glycolysis" => net_glyc,
                "warburg_lactate" => warburg_lactate,
                "tca" => tca_flux,
                "oxphos" => o2_cons,
                "ppp" => ppp_flux,
                "glutaminolysis" => glutaminolysis,
                "beta_oxidation" => beta_ox,
                "lipogenesis" => lipogenesis,
                "gluconeogenesis" => gluconeogenesis,
                "glycogen" => 0.25 * net_glyc,
                "nucleotide" => nucleotide,
                "urea_redox" => urea,
                _ => 0.1,
            }
        };
        let mut reaction_fluxes = BTreeMap::new();
        for r in self.reactions.iter().filter(|_| with_fluxes) {
            let fl = match r.id.as_str() {
                "MAR05029" => v_glut1,
                "MAR05029_SLC2A4" => v_glut4,
                "MAR04388" | "MAR06048" => warburg_lactate,
                "MAR08746" => pdh_flux,
                "MAR06921" => nadh,
                "MAR04652_ETC" => fadh2,
                "MAR06914" => o2_cons,
                "MAR06916" => oxphos_atp,
                "MAR04655" | "MAR04644" | "MAR04621" => nucleotide,
                _ => v(&r.id).min(pw(&r.pathway)),
            };
            reaction_fluxes.insert(r.id.clone(), pyround(fl, 6));
        }

        Ok(Metab {
            tissue: tname.to_string(),
            po2_mmhg: pyround(po2, 3),
            glucose_mm: pyround(glc, 3),
            hif1a_activity: pyround(hif1a_act, 4),
            glycolysis_flux: pyround(net_glyc, 5),
            warburg_lactate_flux: pyround(warburg_lactate, 5),
            pdh_flux: pyround(pdh_flux, 5),
            tca_flux: pyround(tca_flux, 5),
            oxphos_atp_flux: pyround(oxphos_atp, 5),
            glycolytic_atp_flux: pyround(glycolytic_atp, 5),
            total_atp_flux: pyround(total_atp, 5),
            warburg_index: pyround(warburg_index, 4),
            o2_consumption_mmol_l_min: pyround(o2_cons, 5),
            vo2_per_vol_s_inv: pyround(vo2, 7),
            ppp_flux: pyround(ppp_flux, 5),
            glutaminolysis_flux: pyround(glutaminolysis, 5),
            beta_oxidation_flux: pyround(beta_ox, 5),
            lipogenesis_flux: pyround(lipogenesis, 5),
            gluconeogenesis_flux: pyround(gluconeogenesis, 5),
            nucleotide_flux: pyround(nucleotide, 5),
            urea_flux: pyround(urea, 5),
            proliferation_index: pyround(proliferation, 4),
            drug_inhibition: drug_report,
            reaction_fluxes,
        })
    }

    // -----------------------------------------------------------------------------------------------------------
    // Cascades (pre-baked ODE bridges, interpolated over the fold slider)
    // -----------------------------------------------------------------------------------------------------------

    pub fn cascade_genes(&self) -> impl Iterator<Item = (&String, &str)> {
        self.cascades.iter().map(|(g, c)| (g, c.kind.as_str()))
    }

    /// Value of one baked field at `fold`: exact on a grid position, monotone cubic (Fritsch-Carlson) between grid
    /// positions. Exposure fields (AUC, half-life) are interpolated as 1/x because they scale with 1/clearance.
    fn interp_field(&self, rows: &[Vec<Option<f64>>], col: usize, fold: f64, reciprocal: bool) -> Option<f64> {
        let g = &self.grid;
        let n = g.len();
        let at = |i: usize| rows[i].get(col).copied().flatten();
        let guess = ((fold - g[0]) / (g[1] - g[0])).round();
        if guess >= 0.0 && (guess as usize) < n && (g[guess as usize] - fold).abs() < 1e-9 {
            return at(guess as usize);
        }
        let hi = g.iter().position(|x| *x > fold).unwrap_or(n - 1).max(1);
        let lo = hi - 1;
        // value in the interpolation space (1/x for exposure fields); None when unavailable
        let y = |i: usize| -> Option<f64> { at(i).filter(|v| !reciprocal || *v > 0.0).map(|v| if reciprocal { 1.0 / v } else { v }) };
        let back = |v: f64| -> Option<f64> {
            if reciprocal {
                if v > 0.0 { Some(1.0 / v) } else { None }
            } else {
                Some(v)
            }
        };
        match (y(lo), y(hi)) {
            (Some(a), Some(b)) => {
                let h = g[hi] - g[lo];
                let tangent = |k: usize, yk: f64| -> f64 {
                    let left = if k > 0 { y(k - 1).map(|v| (yk - v) / (g[k] - g[k - 1])) } else { None };
                    let right = if k + 1 < n { y(k + 1).map(|v| (v - yk) / (g[k + 1] - g[k])) } else { None };
                    match (left, right) {
                        (Some(l), Some(r)) => if l * r <= 0.0 { 0.0 } else { 2.0 * l * r / (l + r) },
                        (Some(l), None) => l,
                        (None, Some(r)) => r,
                        _ => 0.0,
                    }
                };
                let (m0, m1) = (tangent(lo, a), tangent(hi, b));
                let t = (fold - g[lo]) / h;
                let (t2, t3) = (t * t, t * t * t);
                let v = (2.0 * t3 - 3.0 * t2 + 1.0) * a + (t3 - 2.0 * t2 + t) * h * m0 + (-2.0 * t3 + 3.0 * t2) * b + (t3 - t2) * h * m1;
                back(v)
            }
            (None, Some(b)) if reciprocal && hi + 1 < n => {
                // exposure at zero clearance is undefined: carry the straight line of 1/value from the next two positions
                let c = y(hi + 1)?;
                back(b + (c - b) * (fold - g[hi]) / (g[hi + 1] - g[hi]))
            }
            _ => None,
        }
    }

    fn cascade(&self, gene: &str, fold: f64, subject: &str) -> Option<Value> {
        let c = self.cascades.get(gene)?;
        let key = if c.subject_specific { subject } else { "shared" };
        let fields = c.fields.get(key)?;
        let rows = c.rows.get(key)?;
        let mut changed = Map::new();
        for (i, f) in fields.iter().enumerate() {
            let rec = c.reciprocal.iter().any(|r| r == f);
            changed.insert(f.clone(), self.interp_field(rows, i, fold, rec).map_or(Value::Null, |x| json!(x)));
        }
        let note = match c.kind.as_str() {
            "marrow" => "45 days. EPO drive uses a bounded proxy for oxygen sensing. The bridge changes acclimation below 0.5×. Viscosity uses a 10 µm vessel.".to_string(),
            "glucose" => "75 g meal, 4 h. Shared reference. Glucose disposal is limited to 0.05–2×. Kidney output uses peak glucose.".to_string(),
            "pk" => {
                let comp = c.compound.clone().unwrap_or_default();
                let mut cap = comp.chars();
                let cap = match cap.next() {
                    Some(f) => f.to_uppercase().collect::<String>() + &cap.as_str().to_lowercase(),
                    None => String::new(),
                };
                format!(
                    "{} preset. Activity scales {}. Undefined exposure at zero clearance is shown as unavailable.",
                    cap,
                    if c.origin == "kidney" { "renal secretion" } else { "total hepatic intrinsic clearance" }
                )
            }
            _ => format!("180 min. Shared reference. Transport input limited to 0.02–2×. Applied {}×.", fmt_g(fold.max(0.02).min(2.0))),
        };
        Some(json!({"kind": c.kind, "origin": c.origin, "target": c.target,
                    "baseline": c.baseline.get(key).cloned().unwrap_or_default(), "changed": changed,
                    "subject_specific": c.subject_specific, "note": note, "references": c.references}))
    }

    // -----------------------------------------------------------------------------------------------------------
    // Adapter surface (engine/molecular_api.py)
    // -----------------------------------------------------------------------------------------------------------

    pub fn catalog(&self) -> Value {
        let mut names: BTreeSet<&String> = self.bridge_genes.keys().collect();
        names.extend(self.core_ntpm.keys());
        names.extend(self.panel.keys());
        let mut genes = Map::new();
        for g in names {
            let route = self.cascades.get(g).map(|c| json!(c.kind)).unwrap_or(Value::Null);
            genes.insert(g.clone(), json!({"tier": self.classify(g).tier, "route": route}));
        }
        json!({"subjects": SUBJECTS, "organs": self.tissues, "genes": genes,
               "tme": {"organs": TME_ORGANS, "drugs": DRUGS,
                       "genotypes": {"KRAS_TP53": {"KRAS": 3.0, "TP53": 0.0}, "VHL": {"VHL": 0.0}}}})
    }

    fn check_request(&self, action: &str, v: &Value) -> Result<(), String> {
        let Some(map) = v.as_object() else { return Err("Expected a JSON object".into()) };
        let fields: [&str; 4] = if action == "perturb" { ["subject", "organ", "gene", "fold"] } else { ["subject", "organ", "genotype", "drug"] };
        if map.len() != 4 || fields.iter().any(|f| !map.contains_key(*f)) {
            return Err(format!("Expected {}", fields.join(", ")));
        }
        for key in fields {
            let value = &map[key];
            if key == "fold" {
                match value {
                    Value::Number(n) if n.as_f64().map_or(false, |x| x.is_finite() && (0.0..=3.0).contains(&x)) => {}
                    _ => return Err("Fold must be a number from 0 to 3".into()),
                }
                continue;
            }
            let s = value.as_str();
            let ok = match (key, s) {
                (_, None) => false,
                ("subject", Some(s)) => SUBJECTS.contains(&s),
                ("organ", Some(s)) => {
                    if action == "perturb" { self.tissues.iter().any(|t| t == s) } else { TME_ORGANS.contains(&s) }
                }
                ("gene", Some(s)) => self.has_gene(s),
                ("genotype", Some(s)) => s == "KRAS_TP53" || s == "VHL",
                ("drug", Some(s)) => DRUGS.contains(&s),
                _ => false,
            };
            if !ok {
                return Err(format!("Unknown {key}"));
            }
        }
        Ok(())
    }

    /// True for the genes of the signed signalling graph (`gene_bridge.json`).
    pub fn has_bridge_gene(&self, g: &str) -> bool {
        self.bridge_genes.contains_key(g)
    }

    fn has_gene(&self, g: &str) -> bool {
        self.bridge_genes.contains_key(g) || self.core_ntpm.contains_key(g) || self.panel.contains_key(g)
    }

    /// `POST /api/molecular/perturb`
    pub fn perturb(&self, req: &Value) -> Result<Value, String> {
        // Opt in to the conserved cell solver. The legacy four-field
        // perturbation path and its Python parity vectors stay unchanged.
        if let Some(challenge) = req.get("bioenergetics") {
            let input = serde_json::from_value(challenge.clone()).map_err(|e| e.to_string())?;
            let fields = req.as_object().ok_or("expected molecular request")?;
            let gene = match (fields.get("gene"), fields.get("fold")) {
                (None, None) if fields.len() == 3 => None,
                (Some(_), Some(_)) if fields.len() == 5 => Some((req["gene"].as_str().ok_or("expected gene")?, num(req, "fold")?)),
                _ => return Err("expected subject, organ, bioenergetics and optional gene/fold".into()),
            };
            return self.bioenergetics(&text(req, "subject")?, &text(req, "organ")?, input, gene);
        }
        self.check_request("perturb", req)?;
        let subject = req["subject"].as_str().unwrap_or_default();
        let organ = req["organ"].as_str().unwrap_or_default();
        let gene = req["gene"].as_str().unwrap_or_default();
        let fold_value = req["fold"].clone();
        let fold = fold_value.as_f64().unwrap_or(1.0);
        let info = self.classify(gene);
        let mut result = json!({"organ": organ, "gene": gene, "subject": subject, "tier": info.tier,
                                "ntpm": info.ntpm.get(organ).map_or(Value::Null, |x| json!(x)), "fold": fold_value,
                                "cascade": null, "local": null, "references": []});
        if info.tier == "read_only_hpa" || info.tier == "perturb_prior" {
            return Ok(result);
        }
        let prop = self.propagate(&[(gene.to_string(), fold)]);
        let metrics = |factors: &[(String, f64)]| -> Result<Value, String> {
            let st = self.solve_metabolism_with(&Env { tissue: organ.to_string(), gene_multipliers: factors.to_vec(), ..Env::default() }, false)?;
            let mut m = Map::new();
            for k in LOCAL {
                m.insert(k.to_string(), json!(st.get(k).unwrap_or(f64::NAN)));
            }
            Ok(Value::Object(m))
        };
        let changed_factors: Vec<(String, f64)> = prop.fold_activity.iter().map(|(k, v)| (k.clone(), *v)).collect();
        let local = json!({"baseline": metrics(&[])?, "changed": metrics(&changed_factors)?,
                           "applied": prop.fold_activity.get(gene).copied().unwrap_or(1.0)});
        if let Some(indices) = self.gene_rxns.get(gene) {
            let folds = changed_factors.iter().cloned().collect();
            let state = self.solve_metabolism(&Env {
                tissue: organ.to_string(), gene_multipliers: changed_factors, ..Env::default()
            })?;
            let mut paths = Map::new();
            for &ri in indices {
                let r = &self.reactions[ri];
                paths.insert(r.id.clone(), json!({
                    "pathway": r.pathway,
                    "gpr_capacity_fold": pyround(self.capacity(r, organ, &folds), 8),
                    "flux_proxy_mmol_l_min": state.reaction_fluxes[&r.id],
                }));
            }
            result["pathways"] = Value::Object(paths);
        }
        result["local"] = local;
        result["cascade"] = self.cascade(gene, fold, subject).unwrap_or(Value::Null);
        result["references"] = json!([32209698]);
        Ok(result)
    }

    /// `POST /api/molecular/tme`
    pub fn tme(&self, req: &Value) -> Result<Value, String> {
        if req.get("cancer_id").is_some() || (req.get("horizon_days").is_some() && req.get("genotype").is_none()) {
            return cancer::run(req);
        }
        // A timed legacy request still drives the original signed gene graph.
        // Only the radius changes. Leave untimed requests on their original path.
        let days = if let Some(h) = req.get("horizon_days") {
            let days = cancer::days(h)?;
            let mut input = req.clone();
            input.as_object_mut().unwrap().remove("horizon_days");
            self.check_request("tme", &input)?;
            Some(days)
        } else {
            self.check_request("tme", req)?;
            None
        };
        let subject = req["subject"].as_str().unwrap_or_default();
        let organ = req["organ"].as_str().unwrap_or_default();
        let genotype_name = req["genotype"].as_str().unwrap_or_default();
        let drug = req["drug"].as_str().unwrap_or_default();
        let genotype: Vec<(String, f64)> = if genotype_name == "VHL" {
            vec![("VHL".into(), 0.0)]
        } else {
            vec![("KRAS".into(), 3.0), ("TP53".into(), 0.0)]
        };
        let spec = TumourSpec { lesion_radius_um: days.map(cancer::radius).unwrap_or(240.0), host_organ: organ.into(), subject: subject.into(), genotype, plasma_drug_um: vec![(drug.to_string(), 2.0)], ..TumourSpec::default() };
        let out = self.simulate_tumour(&spec)?;
        let dp = &out["drug_penetration"][drug];
        let mut refs = vec![5660132i64, 16862189];
        if drug == "doxorubicin" {
            refs.push(16361566);
        }
        let shells = out["radial_shells"].as_array().cloned().unwrap_or_default();
        Ok(json!({"organ": organ, "subject": subject, "genotype": genotype_name, "drug": drug,
                  "boundary_uM": 2.0, "radius_um": out["lesion_radius_um"], "zones": out["zone_volume_fractions_3d"],
                  "voxels": out["voxel_count_inside"],
                  "r_um": shells.iter().map(|s| s["r_um"].clone()).collect::<Vec<_>>(),
                  "po2": shells.iter().map(|s| s["po2_mmhg"].clone()).collect::<Vec<_>>(),
                  "concentration": dp["conc_uM_by_r"], "half_um": dp["penetration_half_distance_um"],
                  "core_rim": dp["core_to_rim_ratio"], "references": refs}))
    }

    // -----------------------------------------------------------------------------------------------------------
    // tme.py
    // -----------------------------------------------------------------------------------------------------------

    pub fn simulate_tumour(&self, spec: &TumourSpec) -> Result<Value, String> {
        let organ = spec.host_organ.trim().to_lowercase();
        let (po2_rim, flow_default, boost, tissue_name) = match organ.as_str() {
            "liver" => (42.0, 0.0085, 2.4, "liver"),
            "kidney" => (48.0, 0.0140, 2.5, "kidney"),
            "lung" => (52.0, 0.0110, 2.5, "lung"),
            _ => return Err(format!("Unsupported host_organ {:?}; supported: ['kidney', 'liver', 'lung']", organ)),
        };
        let mut krogh_k = 7.23e-14;
        let mut km = 1.0;
        let mut base_vo2 = 5.0e-4;
        let mut q_v = flow_default;
        if organ != "lung" {
            let h = self.host.get(&(organ.clone(), spec.subject.clone())).ok_or_else(|| format!("no host parameters for {organ}/{}", spec.subject))?;
            krogh_k = h.krogh_k;
            km = h.km;
            base_vo2 = h.vo2;
            q_v = h.flow * 0.65;
        }
        let gene_mults: Vec<(String, f64)> = if spec.genotype.is_empty() {
            vec![]
        } else {
            self.propagate(&spec.genotype).fold_activity.into_iter().collect()
        };
        let rim = self.solve_metabolism_with(&Env {
            tissue: tissue_name.into(),
            po2_mmhg: po2_rim,
            glucose_mm: spec.plasma_glucose_mm,
            gene_multipliers: gene_mults.clone(),
            tumour_mode: true,
            ..Env::default()
        }, false)?;
        let vo2_tumour = (base_vo2 * boost).max(rim.vo2_per_vol_s_inv * 2.2);

        let n = spec.n_radial;
        let r_um = linspace(0.0, spec.lesion_radius_um, n);
        let depth: Vec<f64> = r_um.iter().map(|r| spec.lesion_radius_um - r).collect();
        let po2 = solve_spherical_po2(&r_um, po2_rim, vo2_tumour, krogh_k, km);
        let psi_100 = krogh_psi(100e-6, 4.0e-6, 120e-6, krogh_k, 1.8);

        let glc_profile: Vec<f64> = depth.iter().map(|d| spec.plasma_glucose_mm * (-d / 240.0).exp()).collect();

        let mut drug_profiles = Map::new();
        let mut conc_by_drug: Vec<(String, Vec<f64>)> = vec![];
        for (dname, c_plasma) in &spec.plasma_drug_um {
            let Some(dp) = tme_drug(dname) else { continue };
            if *c_plasma <= 0.0 {
                continue;
            }
            let e_cap = renkin_crone(dp.ps, q_v);
            let c_peri = c_plasma * (0.35 + 0.65 * e_cap);
            let c_r: Vec<f64> = depth.iter().map(|d| c_peri * (-d / dp.length).exp()).collect();
            let kill: Vec<f64> = c_r.iter().map(|c| c / (c + dp.ic50)).collect();
            drug_profiles.insert(
                dname.clone(),
                json!({"renkin_crone_extraction": pyround(e_cap, 4), "penetration_length_um": dp.length,
                       "penetration_half_distance_um": pyround(std::f64::consts::LN_2 * dp.length, 1),
                       "perivascular_conc_uM": pyround(c_peri, 4), "core_conc_uM": pyround(c_r[0], 5),
                       "core_to_rim_ratio": pyround(c_r[0] / c_r[n - 1].max(1e-12), 4),
                       "conc_uM_by_r": c_r.iter().map(|x| pyround(*x, 5)).collect::<Vec<_>>(),
                       "target_engagement_by_r": kill.iter().map(|x| pyround(*x, 4)).collect::<Vec<_>>(),
                       "pmid": dp.pmid}),
            );
            conc_by_drug.push((dname.clone(), c_r.iter().map(|x| pyround(*x, 5)).collect()));
        }

        let mut shells = Vec::with_capacity(n);
        for i in 0..n {
            let p_i = po2[i];
            let g_i = glc_profile[i];
            let mut local_drugs = vec![];
            for (dname, conc) in &conc_by_drug {
                if let Some(mk) = tme_drug(dname).and_then(|d| d.metabolic_key) {
                    local_drugs.push((mk.to_string(), conc[i]));
                }
            }
            let m = self.solve_metabolism_with(&Env {
                tissue: tissue_name.into(),
                po2_mmhg: p_i,
                glucose_mm: g_i,
                drugs_um: local_drugs,
                gene_multipliers: gene_mults.clone(),
                tumour_mode: true,
                ..Env::default()
            }, false)?;
            let zone = if p_i < 5.0 {
                "necrotic_core"
            } else if p_i <= 10.0 {
                "hypoxic_hif1a_rim"
            } else {
                "normoxic_proliferating_shell"
            };
            shells.push(json!({"r_um": pyround(r_um[i], 1), "depth_from_vessel_um": pyround(depth[i], 1),
                               "po2_mmhg": pyround(p_i, 2), "glucose_mM": pyround(g_i, 2), "zone": zone,
                               "hif1a_activity": m.hif1a_activity, "warburg_index": m.warburg_index,
                               "lactate_efflux_mmol_L_min": m.warburg_lactate_flux, "total_atp_flux": m.total_atp_flux,
                               "oxphos_atp_flux": m.oxphos_atp_flux, "nucleotide_flux": m.nucleotide_flux,
                               "proliferation_index": m.proliferation_index}));
        }

        // 3D voxel field: fractions of the lesion volume by oxygen zone
        let gn = spec.grid_n;
        let coords = linspace(-spec.lesion_radius_um, spec.lesion_radius_um, gn);
        let (mut necrotic, mut rim_zone, mut normoxic, mut inside) = (0usize, 0usize, 0usize, 0usize);
        for x in &coords {
            for y in &coords {
                for z in &coords {
                    let rr = (x * x + y * y + z * z).sqrt();
                    if rr <= spec.lesion_radius_um {
                        inside += 1;
                        let p = np_interp(rr, &r_um, &po2);
                        if p < 5.0 {
                            necrotic += 1;
                        }
                        if (5.0..=10.0).contains(&p) {
                            rim_zone += 1;
                        }
                        if p > 10.0 {
                            normoxic += 1;
                        }
                    }
                }
            }
        }
        let n_in = inside.max(1) as f64;
        Ok(json!({
            "host_organ": organ, "subject": spec.subject, "lesion_radius_um": spec.lesion_radius_um,
            "capillary_po2_mmhg": po2_rim, "tumour_vo2_per_vol_s_inv": pyround(vo2_tumour, 6),
            "krogh_psi_100um_ref": pyround(psi_100, 4), "core_po2_mmhg": pyround(po2[0], 2),
            "rim_po2_mmhg": pyround(po2[n - 1], 2),
            "zone_volume_fractions_3d": {
                "necrotic_core_lt5_mmHg": pyround(necrotic as f64 / n_in, 4),
                "hypoxic_hif1a_rim_5_10_mmHg": pyround(rim_zone as f64 / n_in, 4),
                "normoxic_shell_gt10_mmHg": pyround(normoxic as f64 / n_in, 4)},
            "radial_shells": shells, "drug_penetration": drug_profiles, "voxel_count_inside": inside,
            "citations": {
                "oxygen_diffusion_limit": "Tannock 1968 Br J Cancer 22:258 (PMID 5660132)",
                "hypoxia_zones": "Hockel & Vaupel 2001 J Natl Cancer Inst 93:266 (PMID 11181773)",
                "doxorubicin_penetration": "Primeau et al. 2005 Clin Cancer Res 11:8782 (PMID 16361566)",
                "solid_tumour_drug_transport": "Minchinton & Tannock 2006 Nat Rev Cancer 6:583 (PMID 16862189)"},
        }))
    }
}

pub struct TumourSpec {
    pub host_organ: String,
    pub subject: String,
    pub lesion_radius_um: f64,
    pub plasma_glucose_mm: f64,
    pub plasma_drug_um: Vec<(String, f64)>,
    pub genotype: Vec<(String, f64)>,
    pub n_radial: usize,
    pub grid_n: usize,
}

impl Default for TumourSpec {
    fn default() -> Self {
        TumourSpec {
            host_organ: "liver".into(),
            subject: "male_ref".into(),
            lesion_radius_um: 240.0,
            plasma_glucose_mm: 5.2,
            plasma_drug_um: vec![("doxorubicin".into(), 2.0)],
            genotype: vec![],
            n_radial: 25,
            grid_n: 13,
        }
    }
}

struct TmeDrug {
    ps: f64,
    length: f64,
    ic50: f64,
    metabolic_key: Option<&'static str>,
    pmid: &'static str,
}

fn tme_drug(name: &str) -> Option<TmeDrug> {
    Some(match name {
        "doxorubicin" => TmeDrug { ps: 0.018, length: 65.0, ic50: 0.50, metabolic_key: None, pmid: "16361566" },
        "methotrexate" => TmeDrug { ps: 0.012, length: 95.0, ic50: 0.05, metabolic_key: Some("methotrexate"), pmid: "3292526" },
        "5-FU" => TmeDrug { ps: 0.025, length: 130.0, ic50: 1.50, metabolic_key: Some("5-FU"), pmid: "12802789" },
        "metformin" => TmeDrug { ps: 0.015, length: 110.0, ic50: 150.0, metabolic_key: Some("metformin"), pmid: "10839993" },
        _ => return None,
    })
}

fn renkin_crone(ps: f64, q: f64) -> f64 {
    if ps <= 0.0 || q <= 0.0 {
        0.0
    } else {
        1.0 - (-ps / q).exp()
    }
}

fn krogh_psi(d: f64, r_c: f64, r_k: f64, krogh_k: f64, nu: f64) -> f64 {
    let rc = r_c.max(1e-6);
    let rk = r_k.max(rc * 1.15);
    let r = d.max(rc);
    let psi_iv = (rk * rk - rc * rc).max(0.0) / (2.0 * krogh_k * nu.max(0.2));
    let rk_eff = rk.max(r);
    let psi_ext = (2.0 * rk_eff * rk_eff * (r / rc).ln() - (r * r - rc * rc)).max(0.0) / (4.0 * krogh_k);
    psi_iv + psi_ext
}

/// `numpy.linspace(a, b, n)`
pub fn linspace(a: f64, b: f64, n: usize) -> Vec<f64> {
    if n == 1 {
        return vec![a];
    }
    let step = (b - a) / (n as f64 - 1.0);
    let mut v: Vec<f64> = (0..n).map(|i| a + i as f64 * step).collect();
    v[n - 1] = b;
    v
}

/// `numpy.interp(x, xp, fp)` for ascending `xp` and `x` inside the range.
pub fn np_interp(x: f64, xp: &[f64], fp: &[f64]) -> f64 {
    let n = xp.len();
    if x <= xp[0] {
        return fp[0];
    }
    if x >= xp[n - 1] {
        return fp[n - 1];
    }
    let j = xp.partition_point(|v| *v <= x) - 1;
    let slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
    slope * (x - xp[j]) + fp[j]
}

/// Steady-state Michaelis-Menten O2 diffusion in a sphere: damped Picard iterations of a tridiagonal system.
fn solve_spherical_po2(r_um: &[f64], p_rim: f64, vo2_max: f64, krogh_k: f64, km: f64) -> Vec<f64> {
    let n = r_um.len();
    let r_m: Vec<f64> = r_um.iter().map(|r| r * 1e-6).collect();
    let dr = r_m[1] - r_m[0];
    let mut p = linspace((0.05 * p_rim).max(0.5), p_rim, n);
    let alpha = vo2_max / krogh_k.max(1e-18);
    let (mut lo, mut di, mut up, mut rhs) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    let inv = 1.0 / (dr * dr);
    for _ in 0..80 {
        let sink0 = alpha / (p[0].max(0.0) + km);
        di[0] = -6.0 * inv - sink0;
        up[0] = 6.0 * inv;
        lo[0] = 0.0;
        rhs[0] = 0.0;
        for i in 1..n - 1 {
            let ri = r_m[i];
            lo[i] = (1.0 - dr / ri) / (dr * dr);
            up[i] = (1.0 + dr / ri) / (dr * dr);
            di[i] = -2.0 / (dr * dr) - alpha / (p[i].max(0.0) + km);
            rhs[i] = 0.0;
        }
        lo[n - 1] = 0.0;
        di[n - 1] = 1.0;
        up[n - 1] = 0.0;
        rhs[n - 1] = p_rim;
        let sol = thomas(&lo, &di, &up, &rhs);
        let mut diff = 0.0f64;
        let mut p_new = vec![0.0; n];
        for i in 0..n {
            p_new[i] = sol[i].max(0.0);
            diff = diff.max((p_new[i] - p[i]).abs());
        }
        for i in 0..n {
            p[i] = 0.6 * p_new[i] + 0.4 * p[i];
        }
        if diff < 1e-5 {
            break;
        }
    }
    p
}

/// Tridiagonal solve (Thomas algorithm). `lo[i]`/`up[i]` are the sub-/super-diagonal entries of row i.
fn thomas(lo: &[f64], di: &[f64], up: &[f64], rhs: &[f64]) -> Vec<f64> {
    let n = di.len();
    let mut c = vec![0.0; n];
    let mut d = vec![0.0; n];
    c[0] = up[0] / di[0];
    d[0] = rhs[0] / di[0];
    for i in 1..n {
        let m = di[i] - lo[i] * c[i - 1];
        c[i] = up[i] / m;
        d[i] = (rhs[i] - lo[i] * d[i - 1]) / m;
    }
    let mut x = vec![0.0; n];
    x[n - 1] = d[n - 1];
    for i in (0..n - 1).rev() {
        x[i] = d[i] - c[i] * x[i + 1];
    }
    x
}
