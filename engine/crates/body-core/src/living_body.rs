//! Unified living-body cellular remodeling & organism-clock engine (pure Rust, zero RNG, zero runtime APIs).
//!
//! Eliminates organ/tab silos by running continuous native cellular remodeling across the whole body:
//! 1. Smoking & PM2.5 air pollution -> airway ciliary shortening, goblet/mucus hyperplasia, pigmented
//!    alveolar macrophages, neutrophil elastase / MMP9-vs-TIMP1 irreversible emphysema, partial
//!    post-cessation airway recovery vs permanent alveolar loss, and lung somatic mutation pressure.
//! 2. Myocardial infarction (MI) & recurrent MI -> Reimer-Jennings wavefront reperfusion salvage,
//!    3-phase cellular infarct healing (neutrophils -> M1/M2 macrophages -> ACTA2 myofibroblasts ->
//!    permanent COL1A1/COL3A1/LOX collagen scar), border-zone hypertrophy, ventricular dilation,
//!    LVEF proxy decline, compounded recurrent MI, and ACEi/ARB/beta-blocker/MRA attenuation of
//!    adverse dilation & remote fibrosis (without falsely regenerating dead cardiomyocytes).
//! 3. Circulating-cell vascular transit manifest (`vascular_cell_transport`) ready for 3D vessel
//!    particle transport (`flow.rs`): cancer CTC routes, coronary occlusion + leukocyte homing,
//!    and pulmonary neutrophil recruitment.
//! 4. Normalized `[0..1]` per-organ 3D cell-generator remodeling parameters (`organ_tile_remodeling`)
//!    with exact healthy basal defaults (`0.0` damage / `1.0` integrity) for zero-regression tile coupling.
//!
//! Live NCBI PubMed XML-verified mixed-evidence biological grounding (human clinical trials,
//! observational cohorts, review syntheses, and classic experimental/preclinical models — e.g.
//! Reimer et al. 1977 canine wavefront ischaemia):
//! - Hogg et al. 2004 N Engl J Med (PMID 15215480): Small-airway obstruction, mucus & inflammation in COPD.
//! - Leopold et al. 2009 PLoS One (PMID 20016779): Smoking is associated with shortened airway cilia.
//! - Barnes et al. 2015 Nat Rev Dis Primers (PMID 27189863) & Barnes 2008 Nat Rev Immunol (PMID 18274560):
//!   COPD macrophages, neutrophil elastase, and MMP9/TIMP1 emphysema.
//! - Brook et al. 2010 Circulation (PMID 20458016) & Pope et al. 2002 JAMA (PMID 11879110):
//!   PM2.5 cardiopulmonary toxicity and lung cancer mortality.
//! - Anthonisen et al. 2002 Am J Respir Crit Care Med (PMID 12204864) & Doll et al. 2004 BMJ (PMID 15213107):
//!   Smoking cessation trajectory vs irreversible emphysematous loss.
//! - Alexandrov et al. 2016 Science (PMID 27811275): Tobacco smoking somatic mutational signatures.
//! - Reimer, Lowe & Rasmussen 1977 Circulation (PMID 912839): Wavefront phenomenon of ischemic cell death.
//! - Frangogiannis 2014 Nat Rev Cardiol (PMID 24663091) & Prabhu & Frangogiannis 2016 Circ Res (PMID 27340270):
//!   Phased post-MI cardiac repair (neutrophils, M1/M2 macrophages, myofibroblasts, permanent collagen scar).
//! - Pfeffer & Braunwald 1990 Circulation (PMID 2138525): Post-MI ventricular remodeling.
//! - Pfeffer et al. 1992 NEJM (PMID 1386652, SAVE), SOLVD 1991 NEJM (PMID 2057034),
//!   Dargie et al. 2001 Lancet (PMID 11356434, CAPRICORN): ACEi & beta-blocker attenuation of remodeling.
//! - Friedman 2008 Physiol Rev (PMID 18195085), Kisseleva & Brenner 2021 Nat Rev Gastroenterol Hepatol (PMID 33128017),
//!   Kleiner et al. 2005 Hepatology (PMID 15915461), Sanyal et al. 2010 NEJM (PMID 20427778, PIVENS),
//!   Seitz et al. 2018 Nat Rev Dis Primers (PMID 30115921): Hepatic stellate cell fibrosis, regression vs cirrhosis.
//! - Humphreys 2018 Annu Rev Physiol (PMID 29068765), Duffield 2014 J Clin Invest (PMID 24892703),
//!   Lewis et al. 1993 NEJM (PMID 8413456), Perkovic et al. 2019 NEJM (PMID 30990260, CREDENCE),
//!   Heerspink et al. 2020 NEJM (PMID 32970396, DAPA-CKD), Herrington et al. 2023 NEJM (PMID 36331190, EMPA-KIDNEY):
//!   Renal myofibroblast fibrosis, nephron loss, and ACEi/SGLT2i nephroprotection.
//!
//! Scope: Illustrative mechanistic cellular-remodeling ODEs grounded in mixed human clinical,
//! observational, review, and experimental pathology. Unitless fractions and proxy metrics
//! (FEV1 proxy, LVEF proxy, F0-F4 stage proxy, eGFR proxy) have no clinical diagnostic or
//! patient-specific prognostic interpretation.

use crate::acute_clinical;
use crate::ageing_senescence;
use crate::autonomic;
use crate::biliary_and_hepatic_detox;
use crate::bone_mineral;
use crate::brain_neuro;
use crate::coagulation;
use crate::endocrine_axes;
use crate::endocrine_respiratory as u5;
use crate::environment_exposure;
use crate::excretion;
use crate::gi_transit;
use crate::humoral_immune;
use crate::iron_heme;
use crate::life_checkpoint;
#[path = "tumour_spatial.rs"]
pub mod tumour_spatial;

#[cfg(test)]
thread_local! {
    // Short native differential tests alone can request the old prefix oracle.
    static CHECK_GROWTH_PREFIX: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}
use crate::lymphatics;
use crate::lipoprotein_tg;
use crate::microbiome;
#[path = "liver_lobule.rs"]
pub(crate) mod liver_lobule;
#[path = "microbiome_exchange.rs"]
pub mod microbiome_exchange;
use crate::pk_barrier;
use crate::research::oncology as research_oncology;
use crate::research::ResearchEngine;
use crate::stochastic_biology;
use crate::systemic_clinical;
use crate::systemic_homeostasis_t2;
use crate::tissue_microenv as tme;
use crate::trauma_biomech;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;

pub const LUNG_PMIDS: [&str; 9] = [
    "15215480", // Hogg 2004 NEJM
    "20016779", // Leopold 2009 PLoS One (cilia)
    "27189863", // Barnes 2015 Nat Rev Dis Primers
    "18274560", // Barnes 2008 Nat Rev Immunol
    "20458016", // Brook 2010 Circulation (PM2.5)
    "11879110", // Pope 2002 JAMA (PM2.5)
    "12204864", // Anthonisen 2002 Lung Health Study
    "15213107", // Doll 2004 BMJ
    "27811275", // Alexandrov 2016 Science (smoking mutations)
];

pub const HEART_MI_PMIDS: [&str; 7] = [
    "912839",   // Reimer & Jennings 1977 Circulation (wavefront)
    "24663091", // Frangogiannis 2014 Nat Rev Cardiol
    "27340270", // Prabhu & Frangogiannis 2016 Circ Res
    "2138525",  // Pfeffer & Braunwald 1990 Circulation
    "1386652",  // Pfeffer 1992 NEJM (SAVE)
    "2057034",  // SOLVD 1991 NEJM
    "11356434", // Dargie 2001 Lancet (CAPRICORN)
];

pub const LIVER_PMIDS: [&str; 5] = [
    "18195085", // Friedman 2008 Physiol Rev (hepatic stellate cells)
    "33128017", // Kisseleva & Brenner 2021 Nat Rev Gastroenterol Hepatol (regression vs cirrhosis)
    "15915461", // Kleiner et al. 2005 Hepatology (NAFLD F0-F4 histology)
    "20427778", // Sanyal et al. 2010 NEJM (PIVENS pioglitazone)
    "30115921", // Seitz et al. 2018 Nat Rev Dis Primers (alcoholic liver disease)
];

pub const KIDNEY_PMIDS: [&str; 6] = [
    "29068765", // Humphreys 2018 Annu Rev Physiol (renal fibrosis)
    "24892703", // Duffield 2014 J Clin Invest (kidney myofibroblasts)
    "8413456",  // Lewis et al. 1993 NEJM (ACEi in diabetic nephropathy)
    "30990260", // Perkovic et al. 2019 NEJM (CREDENCE)
    "32970396", // Heerspink et al. 2020 NEJM (DAPA-CKD)
    "36331190", // Herrington et al. 2023 NEJM (EMPA-KIDNEY)
];

pub const CASCADE_PMIDS: [&str; 8] = [
    "19007588", // Ronco et al. 2008 JACC (Cardiorenal syndrome Types 1-5)
    "18978137", // Chaouat et al. 2008 Eur Respir J (Pulmonary hypertension in COPD)
    "12527688", // Weitzenblum 2003 Heart (Chronic cor pulmonale)
    "31420554", // Libby et al. 2019 Nat Rev Dis Primers (Atherosclerosis)
    "9887164",  // Ross 1999 NEJM (Atherosclerosis as inflammatory disease)
    "21067804", // CTT / Baigent et al. 2010 Lancet (Statin LDL lowering)
    "18997196", // Ridker et al. 2008 NEJM (JUPITER statin + CRP)
    "33479224", // Llovet et al. 2021 Nat Rev Dis Primers (Cirrhosis -> HCC)
];

pub const STROKE_PMIDS: [&str; 6] = [
    "16339467", // Saver 2006 Stroke (Time is brain - quantified)
    "6272455",  // Astrup, Siesjo & Symon 1981 Stroke (Ischemic penumbra)
    "7477192",  // NINDS rt-PA Stroke Study Group 1995 NEJM
    "25517348", // Berkhemer et al. 2015 NEJM (MR CLEAN thrombectomy)
    "24462092", // Burda & Sofroniew 2014 Neuron (Reactive gliosis / glial scar)
    "19782411", // Sofroniew 2009 Trends Neurosci (Astrogliosis & glial scar)
];

pub const GUT_LIVER_PMIDS: [&str; 3] = [
    "29748586", // Tripathi, Debelius, Brenner 2018 Nat Rev Gastroenterol Hepatol
    "24440671", // Schnabl & Brenner 2014 Gastroenterology
    "30349083", // Palleja et al. 2018 Nat Microbiol (Antibiotic dysbiosis)
];

const LIVING_BODY_NATIVE_DRUGS: [&str; 48] = [
    "furosemide", "verapamil", "quinidine",
    "propofol", "remifentanil",
    "mercaptopurine", "tacrolimus", "efavirenz", "hydralazine",
    "midazolam_iv", "simvastatin", "itraconazole",
    "midazolam", "fluvastatin", "digoxin", "caffeine_oral", "ketoconazole",
    "diltiazem", "paroxetine", "fluconazole", "fluvoxamine", "rifampicin_iv",
    "caffeine", "antipyrine", "diclofenac",
    "metoprolol",
    "carvedilol",
    "bisoprolol",
    "pioglitazone",
    "levodopa",
    "alteplase",
    "diazepam",
    "fluoxetine",
    "lecanemab",
    "acetaminophen",
    "nac",
    "albuterol",
    "filgrastim",
    "sotalol",
    "amiodarone",
    "insulin",
    "clarithromycin",
    "rifampicin",
    "clopidogrel",
    "omeprazole",
    "warfarin",
    "aspirin",
    "semaglutide",
];

const RESEARCH_PRESET_DAYS: [f64; 7] = [1.0, 7.0, 30.0, 180.0, 365.0, 1825.0, 3650.0];

const CORE_ORGANS: [&str; 10] = [
    "heart",
    "lungs",
    "liver",
    "colon",
    "skin",
    "brain",
    "bone",
    "kidney",
    "bone_marrow",
    "vessels",
];

fn default_one() -> f64 {
    1.0
}
fn default_subject() -> String {
    "female_ref".to_owned()
}
fn default_territory() -> String {
    "lad_anterior".to_owned()
}
fn default_occlusion() -> f64 {
    1.0
}
fn default_reperf_hours() -> f64 {
    6.0
}

fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

fn default_bp_mmhg() -> f64 {
    120.0
}
fn default_glucose_mmol() -> f64 {
    5.0
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ExposuresInput {
    // Derived once from the optional typed challenge, never caller-set.
    #[serde(skip)]
    protection: u5::Protection,
    #[serde(skip)]
    prior_liver: Option<LiverState>,
    #[serde(default)]
    pub smoking_pack_years: f64,
    #[serde(default)]
    pub active_smoker: bool,
    #[serde(default)]
    pub quit_day: Option<f64>,
    #[serde(default)]
    pub pm25_ug_m3: f64,
    #[serde(default)]
    pub alcohol_drinks_day: f64,
    #[serde(default)]
    pub alcohol_quit_day: Option<f64>,
    #[serde(default)]
    pub masld_metabolic_load: f64,
    #[serde(default = "default_bp_mmhg")]
    pub chronic_hypertension_mmhg: f64,
    #[serde(default = "default_glucose_mmol")]
    pub chronic_hyperglycemia_mmol_l: f64,
}

impl Default for ExposuresInput {
    fn default() -> Self {
        Self {
            protection: Default::default(),
            prior_liver: None,
            smoking_pack_years: 0.0,
            active_smoker: false,
            quit_day: None,
            pm25_ug_m3: 0.0,
            alcohol_drinks_day: 0.0,
            alcohol_quit_day: None,
            masld_metabolic_load: 0.0,
            chronic_hypertension_mmhg: 120.0,
            chronic_hyperglycemia_mmol_l: 5.0,
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MiEventInput {
    pub day: f64,
    // The shipped rhythm scenario uses artery and severity. Serde rejects
    // duplicate spellings so a caller cannot silently override either value.
    #[serde(default = "default_territory", alias = "artery")]
    pub territory: String,
    #[serde(default = "default_occlusion", alias = "severity")]
    pub occlusion_fraction: f64,
    #[serde(default = "default_reperf_hours")]
    pub reperfusion_delay_hours: f64,
}

fn default_stroke_territory() -> String {
    "mca_left".to_owned()
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StrokeEventInput {
    pub day: f64,
    #[serde(default = "default_stroke_territory")]
    pub territory: String, // "mca_left" | "mca_right" | "pca"
    #[serde(default = "default_occlusion")]
    pub occlusion_fraction: f64,
    #[serde(default = "default_reperf_hours")]
    pub reperfusion_delay_hours: f64,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LivingDrugInput {
    pub id: String,
    #[serde(default = "default_one")]
    pub dose_scale: f64,
    /// Positive dates use the absolute prescription clock. Omitted/zero
    /// keeps the established comparator, except when a known marrow
    /// history shows a new or restarted course at a checkpoint.
    #[serde(default)]
    pub start_day: f64,
    /// Number of scheduled administrations for the finite CNS course.
    /// Omission continues at the catalog interval until the observation.
    #[serde(default)]
    pub dose_count: Option<u32>,
    /// Rectangular infusion for the IV effect-site challenge only.
    #[serde(default)]
    pub infusion_minutes:f64,
}

pub(crate) fn effective_drug_scale_at(d: &LivingDrugInput, horizon_days: f64) -> f64 {
    let dose = scheduled_scale_at(d, horizon_days);
    if dose > 0. && d.start_day > 0. && pk_barrier::BETA_IDS.contains(&d.id.as_str()) {
        // The receptor comparator must start continuously. The analytic
        // metoprolol train takes the full dose separately (see beta::at).
        return dose * pk_barrier::beta_loading(&d.id, horizon_days - d.start_day);
    }
    dose
}

fn scheduled_scale_at(d: &LivingDrugInput, horizon_days: f64) -> f64 {
    if d.dose_scale <= 0.0 {
        return 0.0;
    }
    if pk_barrier::cns_drug(&d.id) {
        let interval = pk_barrier::lookup_drug_biophysics(&d.id).unwrap().dosing_interval_days;
        if horizon_days < d.start_day || d.dose_count.is_some_and(|n|
            horizon_days >= d.start_day + interval*f64::from(n)) { return 0.0; }
        return d.dose_scale;
    }
    if d.start_day == 0. {
        return d.dose_scale;
    }
    if horizon_days <= d.start_day {
        return 0.;
    }
    // A prescription supplies the dose, not the terminal fraction of an
    // oncology response. Pulse trains, enzyme turnover, factor turnover and
    // mitochondrial exposure each resolve their own elapsed time.
    let id = d.id.as_str();
    let native_oral = LIVING_BODY_NATIVE_DRUGS.contains(&id)
        && !matches!(id, "mercaptopurine" | "acetaminophen")
        && pk_barrier::lookup_drug_biophysics(id).is_some_and(|bp| bp.is_oral_route());
    if native_oral || pk_barrier::dynamic::supported(id) || pk_barrier::is_iv_probe(id)
        || matches!(id, "rifampicin_iv" | "furosemide" | "metformin" | "lisinopril"
            | "empagliflozin" | "atorvastatin" | "losartan" | "spironolactone" | "levothyroxine")
    {
        return d.dose_scale;
    }
    // Retain the disease-specific PD convention for other protocols.
    let tau = crate::research::oncology::drug_pd_onset_tau_days(&d.id);
    d.dose_scale * crate::research::oncology::drug_onset_factor(horizon_days, d.start_day, tau)
}

fn ddi_drive(d:&LivingDrugInput, day:f64, exposure:f64)->f64 {
    pk_barrier::enzyme_onset(&d.id, d.dose_scale, d.start_day, day).unwrap_or(exposure)
}

// The host clock is absolute, the independent research projection starts
// at the left edge of its own evaluation window. Do not feed it an absolute
// date beyond its horizon or reset the host's effect-site or DDI clocks.
fn local_catalog(catalog: &[Value], origin: f64) -> std::borrow::Cow<'_, [Value]> {
    if origin <= 0. || !catalog.iter().any(|d| d["start_day"].is_number()) {
        return std::borrow::Cow::Borrowed(catalog);
    }
    let mut local = catalog.to_vec();
    for d in &mut local {
        if let Some(day) = d["start_day"].as_f64() {
            d["start_day"] = json!((day - origin).max(0.));
        }
    }
    std::borrow::Cow::Owned(local)
}

fn build_forwarded_drug_lists(
    drugs: &[LivingDrugInput],
    horizon_days: f64,
) -> (Vec<Value>, Vec<String>) {
    let mut catalog_drugs = Vec::new();
    let mut all_drug_ids_owned = Vec::new();
    for d in drugs {
        if effective_drug_scale_at(d, horizon_days) <= 0.0 {
            continue;
        }
        all_drug_ids_owned.push(d.id.clone());
        if !LIVING_BODY_NATIVE_DRUGS.contains(&d.id.as_str()) {
            if d.start_day > 0.0 {
                catalog_drugs.push(json!({
                    "id": d.id,
                    "dose_scale": d.dose_scale,
                    "start_day": d.start_day,
                }));
            } else {
                catalog_drugs.push(json!({"id": d.id, "dose_scale": d.dose_scale}));
            }
        }
    }
    (catalog_drugs, all_drug_ids_owned)
}

/// Extra state is optional so v1, old v2 and unseeded checkpoints remain readable.
/// Keep the exact primary-organ integrator state separate from the monotone
/// *reported* irreversible floors (which include secondary cardio-renal effects).
///
/// # Restoring inherited QT profiles
/// Checkpoint schema 1/2 identifies the ageing format only. Neither version
/// records which spelling or classification supplied a canonical channel
/// token. An old explicit LQT call and a current annotation-only call can
/// produce identical saves. Never infer the episode's QT rule from the
/// current request, a saved RR interval, or an untagged digest. Preserve the
/// original save and resume it with its original profile and engine, or omit
/// the checkpoint to start a new episode with the current rule.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LivingCheckpoint {
    #[serde(default)]
    daily_clock: Option<daily::Saved>,
    #[serde(default)]
    nutrient_checkpoint: Option<Box<crate::gi_transit::nutrients::NutrientCheckpoint>>,
    #[serde(default)]
    conservation_bus: Option<Box<crate::conservation_bus::BusCheckpoint>>,
    #[serde(default)]
    stage1: Option<Box<crate::conservation_bus::active::Saved>>,
    // The same restart for a diet-only host with no coupled circulation.
    #[serde(default)]
    basal_immune: Option<crate::basal_immune_axis::Saved>,
    // A prescription can predate the coupled stock ledger.
    #[serde(default)]
    pending_haemorrhage: Option<trauma_biomech::exchange::Course>,
    #[serde(default)]
    pending_renal_origin_us: Option<u64>,
    #[serde(default)]
    external_loss_origin_us: Option<u64>,
    #[serde(default)]
    external_loss_protocol: Option<trauma_biomech::PenetratingInput>,
    #[serde(default)]
    independent_volume_history: bool,
    #[serde(default)]
    axes_age_us: Option<u64>,
    #[serde(default)]
    hpa_age_us: Option<u64>,
    #[serde(default)]
    bone_turnover: Option<bone_mineral::Turnover>,
    #[serde(default)]
    iron_assay: Option<iron_heme::AssayHistory>,
    #[serde(default)]
    smoking_exposure: Option<SmokingExposure>,
    #[serde(default)]
    cardiac_sites: pk_barrier::Sites,
    #[serde(default)]
    mi_pump: Option<mi_history::Hold>,
    #[serde(default)]
    tumour_domain: Option<tumour_spatial::Memory>,
    #[serde(default)]
    spine: Option<SpineRestart>,
    #[serde(default)]
    iron_v2: Option<iron_heme::flux::Checkpoint>,
    #[serde(default)]
    hematopoiesis: Option<Box<hematopoiesis::Memory>>,
    #[serde(default)]
    lipid_v2: Option<lipoprotein_tg::Saved>,
    #[serde(default)]
    reserve_restart: Option<ReserveRestart>,
    #[serde(default)]
    continuation: Option<OrganMemory>,
    #[serde(default)]
    ms_event_history: Option<stochastic_biology::MsHistory>,
    #[serde(default)]
    cytokine_history: Option<humoral_immune::HostHistory>,
    // V2 has continuation.chemo_onsets. On V1 an empty calendar explicitly
    // records no active courses. None denotes a legacy save without evidence.
    #[serde(default)]
    v1_marrow_onsets_us: Option<BTreeMap<String, u64>>,
    #[serde(default)]
    // A consistency check over functional classes. Treat the saved digest as sensitive.
    genetics_digest: Option<String>,
    #[serde(default)]
    // Keep the original decimal inputs lossless across JSON save/load cycles.
    terminal_request: Option<String>,
    #[serde(default)]
    exact_stocks: BTreeMap<String, String>,
    #[serde(flatten)]
    saved: life_checkpoint::LifeCheckpoint,
}

// The build uses serde_json's fast decimal parser. A saved f64 can come
// back one ULP away, and the nonlinear solver amplifies that over many
// steps. Keep a shortest-roundtrip spelling only for affected v2 stocks.
// Numeric checkpoint fields stay authoritative and legacy saves still load.
fn record_precision(value: &Value, path: &str, exact: &mut BTreeMap<String, String>) {
    match value {
        Value::Object(fields) => {
            for (key, val) in fields {
                record_precision(val, &format!("{path}/{key}"), exact);
            }
        }
        Value::Array(items) => {
            for (i, val) in items.iter().enumerate() {
                record_precision(val, &format!("{path}/{i}"), exact);
            }
        }
        Value::Number(n) if n.is_f64() => {
            let decimal = n.to_string();
            if serde_json::from_str::<f64>(&decimal).ok() != n.as_f64() {
                exact.insert(path.to_owned(), decimal);
            }
        }
        _ => {}
    }
}

// A native caller can parse step_string into Value, then re-encode the
// checkpoint in its next request. The fast decimal reader isn't idempotent
// for all exponents. Match that one exact intermediate JSON round trip,
// without an epsilon or an open-ended chain of adjacent floats.
fn stock_matches_wire(x: f64, precise: f64, decimal: &str) -> bool {
    if !precise.is_finite() || !x.is_finite() {
        return false;
    }
    if x == precise {
        return true;
    }
    let Ok(first) = serde_json::from_str::<f64>(decimal) else { return false };
    x == first || (json!(precise).to_string() == decimal
        && serde_json::from_str::<f64>(&json!(first).to_string()).ok() == Some(x))
}

impl LivingCheckpoint {
    pub(crate) fn into_history(mut self) -> Result<life_checkpoint::LifeCheckpoint, String> {
        self.restore_precision()?;
        if let Some(spine) = &self.spine {
            if spine.subject != self.saved.subject || spine.digest() != spine.checksum {
                return Err("invalid legacy_checkpoint: integrated protocol mismatch".into());
            }
        }
        if let Some(ref digest) = self.genetics_digest {
            if !valid_genetics_digest(digest) {
                return Err("invalid legacy_checkpoint: malformed genetics_digest".into());
            }
        }
        Ok(self.saved)
    }

    fn lv_floor(&self) -> f64 {
        let stored = self.irreversible_state.lv_scar_fraction;
        // Older saves restored the organ exactly but used the fast JSON
        // reader for the redundant floor. Match only that exact round trip.
        if let Some(heart) = self.continuation.as_ref().and_then(|m| m.heart) {
            let scar = heart.total_scar_fraction();
            if scar != stored && !self.exact_stocks.contains_key("/lv_floor")
                && serde_json::from_str::<f64>(&scar.to_string()).ok() == Some(stored)
            {
                return scar;
            }
        }
        stored
    }

    // Forward simulation needs the components. A scalar cannot identify
    // infarct territory, cumulative necrosis or remote fibrosis.
    fn validate_heart_history(&self) -> Result<(), String> {
        let memory = self.continuation.as_ref();
        let heart = memory.and_then(|m| m.heart);
        let seeded = self.schema_version == 2 && self.stochastic_seed.is_some();
        if let Some(risk) = memory.and_then(|m| m.risk_heart) {
            if !seeded || heart.is_none() || !mi_history::valid_heart(&risk) {
                return Err("invalid saved risk heart state".into());
            }
        }
        if heart.as_ref().is_some_and(|h| !mi_history::valid_heart(h)) {
            return Err("invalid saved heart state".into());
        }
        let floor = self.lv_floor();
        if let Some(h) = heart {
            // Older seeded saves could contain only the daily risk heart.
            // A disagreement in either direction cannot recover the coupled LV.
            if seeded && floor != h.total_scar_fraction() {
                return Err("inconsistent seeded LV scar history; replay from original inputs".into());
            }
            if floor > h.total_scar_fraction() {
                return Err("LV scar floor exceeds saved heart scar".into());
            }
        } else if floor > 0.0 {
            return Err("aggregate LV scar requires detailed heart history for replay".into());
        }
        Ok(())
    }

    fn restore_precision(&mut self) -> Result<(), String> {
        if self.exact_stocks.is_empty() {
            return Ok(());
        }
        let mut state = json!({"ageing": self.saved.ageing_v2, "organs": self.continuation, "iron_v2": self.iron_v2});
        state["lv_floor"] = json!(self.saved.irreversible_state.lv_scar_fraction);
        state["hematopoiesis"] = json!(self.hematopoiesis);
        if let Some(hold) = self.mi_pump {
            state["mi_pump"] = json!(hold);
        }
        if let Some(lipid) = &self.lipid_v2 {
            state["lipid_v2"] = json!(lipid);
        }
        if let Some(m) = &self.saved.regulatory_memory {
            state["regulatory_memory"] = json!(m);
        }
        for (path, decimal) in &self.exact_stocks {
            let slot = state.pointer_mut(path).ok_or("unknown checkpoint stock")?;
            let x = slot.as_f64().ok_or("invalid checkpoint stock")?;
            let precise = decimal.parse::<f64>().map_err(|_| "invalid stock precision")?;
            if !stock_matches_wire(x, precise, decimal) {
                return Err("checkpoint stock precision mismatch".into());
            }
            *slot = json!(precise);
        }
        if self.saved.regulatory_memory.is_some() {
            self.saved.regulatory_memory = Some(serde_json::from_value(
                state["regulatory_memory"].take(),
            ).map_err(|e| e.to_string())?);
        }
        self.saved.irreversible_state.lv_scar_fraction = state["lv_floor"].as_f64().ok_or("invalid cardiac floor")?;
        self.hematopoiesis = serde_json::from_value(state["hematopoiesis"].take()).map_err(|e| e.to_string())?;
        self.iron_v2 = serde_json::from_value(state["iron_v2"].take()).map_err(|e| e.to_string())?;
        if self.mi_pump.is_some() {
            self.mi_pump = serde_json::from_value(state["mi_pump"].take()).map_err(|e| e.to_string())?;
        }
        self.saved.ageing_v2 = serde_json::from_value(state["ageing"].take()).map_err(|e| e.to_string())?;
        self.continuation = serde_json::from_value(state["organs"].take()).map_err(|e| e.to_string())?;
        if self.lipid_v2.is_some() {
            self.lipid_v2 = Some(serde_json::from_value(state["lipid_v2"].take()).map_err(|e| e.to_string())?);
        }
        Ok(())
    }
}

impl std::ops::Deref for LivingCheckpoint {
    type Target = life_checkpoint::LifeCheckpoint;
    fn deref(&self) -> &Self::Target {
        &self.saved
    }
}

#[derive(Default, Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct OrganMemory {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    bladder: Option<excretion::BladderState>,
    /// Unrounded irreversible dropout. Older saves contain no retinal history.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    retinal_pericyte_loss: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    retinal_window: Option<systemic_clinical::RetinalWindow>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    exchange_clock: Option<ExchangeClock>,
    // At rest there is no work ledger to own the respiratory window.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    resting_pneumonia: Option<ReflexWindow>,
    /// Cohort-free, uninterrupted pressure-load course originating at healthy rest.
    /// A change of inputs irrevocably closes the course.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    load_course: Option<String>,
    lung: Option<LungState>,
    heart: Option<HeartState>,
    // Only when the daily primary-insult trajectory differs from the coupled LV.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    risk_heart: Option<HeartState>,
    liver: Option<LiverState>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    liver_window: Option<liver_history::Window>,
    // Paired neutral-LPS history for the cumulative fibrosis contrast only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    neutral_liver: Option<LiverState>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    neutral_window: Option<liver_history::Window>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    factor_course: Option<coagulation::FactorCourse>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    hepatic_recovery: bool,
    kidney: Option<KidneyState>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    renal_window: Option<renal_history::Window>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    wall_pressure: Option<renal_history::PressureHold>,
    vessel: Option<VesselState>,
    plaque_vulnerability: Option<f64>,
    // The unfinished vascular step also serves the scalar ageing signal.
    // Plaque hazard and lung anchors remain specific to the PM calendar.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pending_plaque: Option<stochastic_biology::PendingPlaque>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pending_lung: Option<PmStep<LungState>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pending_vessel: Option<PmStep<VesselState>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    left_instability: Option<f64>,
    prior_vascular_event: bool,
    chemo_onsets: BTreeMap<String, f64>,
}

/// Persist the physical trajectory as its forcing and exact posture boundaries.
/// Replaying that initial-value problem carries tc, the regional skin bed,
/// secretion, work and water together, without rounding an endpoint or
/// committing a partial 30-s tick just because it was observed.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ExchangeClock {
    us: u64,
    stimulus: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    posture_prefix: Vec<systemic_homeostasis_t2::PostureSpan>,
    // A fixed observation can have the same duration as a later host
    // interval by coincidence. Matching increments cannot change its origin.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    independent_work: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    drink_source: Option<systemic_homeostasis_t2::drink::Source>,
    // Age of the concurrent respiratory challenge within this workload.
    // A new challenge must not rewind the mechanical work ledger.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    reflex: Option<ReflexWindow>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ReflexWindow {
    us: u64,
    asthma: f64,
    ards: f64,
    fio2: f64,
}

// At most one change per nominal cell on average in a 24-hour scalar window.
const MAX_POSTURE_SWITCHES: usize = 24 * 120;

impl ExchangeClock {
    // Only a scalar geometry change continues the previous protocol.
    // Compare every other byte, including absent vs prescribed challenges.
    // Signed histories express all posture changes through Period.posture.
    fn continued_postures(
        &self,
        stimulus: &str,
        mut forcing: systemic_homeostasis_t2::HeatLossInput,
    ) -> Option<Vec<systemic_homeostasis_t2::PostureSpan>> {
        if self.stimulus == stimulus {
            return Some(self.posture_prefix.clone());
        }
        if self.drink_source.is_some() || !forcing.history.is_empty() {
            return None;
        }
        let saved: Value = serde_json::from_str(&self.stimulus).ok()?;
        let to = forcing.posture.unwrap_or_default();
        forcing.posture = serde_json::from_value(saved["posture"].clone()).ok()?;
        if serde_json::to_string(&forcing).ok()? != self.stimulus {
            return None;
        }
        let from = forcing.posture.unwrap_or_default();
        let mut spans = self.posture_prefix.clone();
        if from != to && self.us != 0 {
            if let Some(last) = spans.last().filter(|s| s.until_us == self.us) {
                // A second edit at the same instant replaces the pending
                // pose. Cancelling it must not manufacture a time knot.
                if last.posture == to {
                    spans.pop();
                }
            } else {
                spans.push(systemic_homeostasis_t2::PostureSpan { until_us: self.us, posture: from });
            }
        }
        Some(spans)
    }
}

// Return the accepted local start with the new clock. Skin, drink and
// pump sampling must all use the same origin, including posture changes.
fn exchange_clock(req: &LivingBodyRequest) -> Result<(Option<ExchangeClock>, u64), String> {
    let h = &req.systemic_homeostasis_t2.heat_loss;
    if !h.physical_request() || (h.fluid_replacement_ml > 0. && h.drink_duration_min.is_none()) {
        // Legacy replacement is a total IV amount throughout one window.
        // A second duration cannot be inferred without prescribing a rate.
        return Ok((None, 0));
    }
    let mut forcing = h.clone();
    forcing.elapsed_min = 0.;
    forcing.enabled = false;
    let stimulus = serde_json::to_string(&forcing).map_err(|e| e.to_string())?;
    let prev = req
        .checkpoint
        .as_ref()
        .and_then(|cp| cp.continuation.as_ref())
        .and_then(|m| m.exchange_clock.as_ref());
    let prefix = prev.and_then(|p| p.continued_postures(&stimulus, forcing));
    let prev = prev.filter(|_| prefix.is_some());
    let posture_prefix = prefix.unwrap_or_default();
    if posture_prefix.len() > MAX_POSTURE_SWITCHES {
        return Err("excessive thermal posture changes".into());
    }
    // A checkpoint read must not consume the default hour, including
    // when installing a new schedule at the current host instant. An
    // explicit local assay can still run independently of the host.
    let reading = req.interval().duration_us == 0 && !req.explicit_heat_window
        && (prev.is_some() || (req.checkpoint.is_some() && !h.history.is_empty()));
    // A heat duration inherited from the saved input is not a fresh
    // independent observation. Keep the scheduled source on host time
    // whether the caller advances in seconds or days.
    let inherited_drink = !req.explicit_heat_window
        && prev.is_some_and(|p| p.drink_source.is_some());
    let local_duration = !reading && !inherited_drink && !h.history.is_empty() && req.elapsed_seconds.is_none()
        && (req.horizon_days == 0. || h.elapsed_min != 60.);
    let delta = if local_duration {
        h.elapsed_min * 60.
    } else {
        req.horizon_days * 86_400.
    };
    if !reading && h.history.is_empty() && (delta > 86_400.
        || ((h.elapsed_min * 60. - delta).abs() > 1e-6
            && !(h.elapsed_min == 60. && req.elapsed_seconds.is_some())))
    {
        return Ok((None, 0));
    }
    let limit = if h.history.is_empty() { 86_400_000_000 } else { 604_800_000_000 };
    let start = prev.map_or(0, |p| p.us);
    let increment = if local_duration { req.window_ticks(h.elapsed_min) } else { req.interval().duration_us };
    let us = start
        .checked_add(increment)
        .filter(|v| *v <= limit)
        .ok_or("physical exchange exceeds protocol window")?;
    let mut reflex = None;
    let synced_history = !h.history.is_empty() && us - start == req.interval().duration_us
        && us <= req.interval().end_us();
    if (synced_history || h.mechanical_power_w > 0. || h.excess_metabolic_w > 0.)
        && req.automatic_work_reflex && !req.systemic_homeostasis_t2.acid_base.enabled
        && req.reserve_v2.is_none()
    {
        let lung = req.conservation_bus.unwrap_or_default().lung_circulation;
        let asthma = req.acute_clinical.asthma_exacerbation_severity;
        let ards = req.acute_clinical.viral_pneumonia_severity.max(lung.ards);
        let fio2 = req.acute_clinical.fio2_fraction.max(lung.fio2);
        if asthma > 0. || ards > 0. {
            let age = prev.and_then(|p| p.reflex.as_ref())
                .filter(|r| r.asthma == asthma && r.ards == ards && r.fio2 == fio2)
                .map_or(0, |r| r.us);
            reflex = Some(ReflexWindow { us: age + (us - start), asthma, ards, fio2 });
        }
    }
    let drink_source = prev.and_then(|p| p.drink_source.clone());
    let independent_work = h.has_scheduled_work()
        && (!synced_history || prev.is_some_and(|p| p.independent_work));
    Ok((Some(ExchangeClock { us, stimulus, posture_prefix, independent_work, reflex, drink_source }), start))
}

/// The one unfinished daily RK step. A save is not an exposure knot:
/// consolidate it on resume iff every coefficient of the derivative agrees.
/// A move, a change of treatment or a quit boundary retains the integrated
/// prefix as-is. No future forcing is saved.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct PmStep<T> {
    left: T,
    phase: f64,
    forcing: String,
}

fn pm_step<T: Copy>(
    pending: &mut Option<PmStep<T>>,
    offset: f64,
    t: &mut f64,
    step: f64,
    state: &mut T,
    coefficients: &[f64],
) -> f64 {
    let end = *t + step;
    let partial = (offset + end).fract() > 1e-12;
    if pending.is_none() && !partial {
        return step;
    }
    let forcing = format!("{coefficients:?}");
    let mut phase = (offset + *t).fract();
    if let Some(prev) = pending.take() {
        if *t == 0.0 && prev.phase < phase && prev.forcing == forcing {
            *state = prev.left;
            *t = prev.phase - phase;
            phase = prev.phase;
        }
    }
    if partial {
        *pending = Some(PmStep { left: *state, phase, forcing });
    }
    end - *t
}

struct LifeGrid {
    offset: f64,
    memory: OrganMemory,
    days: Vec<stochastic_biology::DailyInjury>,
    // Left-endpoint (plaque + IL6 inflammatory drive, TERT log2 fold).
    signals: Vec<(f64, f64)>,
    // Untimed scalar inputs only. A change at the save starts a new step.
    scalar_inputs: Option<[f64; 11]>,
    replayed_scalar_day: bool,
}

impl LifeGrid {
    fn new(req: &LivingBodyRequest, offset: f64) -> Self {
        let extra = if req.environment_exposure.is_some() {
            offset.fract()
        } else { 0.0 };
        let n = (req.horizon_days + extra).ceil() as usize + 1;
        let mut memory = req.checkpoint.as_ref().and_then(|c| c.continuation.clone()).unwrap_or_default();
        if let Some(risk) = memory.risk_heart.take() {
            memory.heart = Some(risk);
        }
        Self {
            offset,
            memory,
            days: vec![stochastic_biology::DailyInjury::default(); n],
            signals: vec![(0.0, 0.0); n],
            scalar_inputs: None,
            replayed_scalar_day: false,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ReserveRestart {
    clock: u5::Clock,
    lung: LungState,
    liver: LiverState,
}

impl LivingBodyRequest {
    // Alternative declarations of one fractional loss. Its effect must
    // agree across the shared fluxes and every constitutive readout.
    pub(crate) fn insulin_deficiency(&self) -> f64 {
        self.systemic_clinical.t1d_insulin_deficiency.max(
            self.conservation_bus.map_or(0., |b| b.metabolism.insulin_deficiency),
        )
    }

    fn reserve_exposures(&self) -> std::borrow::Cow<'_, ExposuresInput> {
        let mut exp = std::borrow::Cow::Borrowed(&self.exposures);
        if let Some(u) = &self.reserve_v2 {
            let out = exp.to_mut();
            out.protection = u.protection();
            if let Some(p) = self.checkpoint.as_ref().and_then(|cp| cp.reserve_restart.as_ref()) {
                out.protection.offset_days = p.clock.elapsed_us as f64 / 86_400_000_000.0;
                out.prior_liver = Some(p.liver);
            }
        }
        exp
    }
    fn interval(&self) -> crate::life_clock::Interval {
        use crate::life_clock::{ticks, Interval};
        let start_us = self.checkpoint.as_ref().and_then(|cp| cp.regional_brain.as_ref())
            .map_or_else(|| ticks(self.elapsed_at_start()), |b| b.elapsed_us);
        Interval { start_us, duration_us: ticks(self.horizon_days) }
    }

    // Resolve both collection aliases from the decoded minutes. A window
    // identical to the host inherits its integer duration even at a half
    // microsecond tie, where a second unit conversion can flip rounding.
    fn window_ticks(&self, minutes: f64) -> u64 {
        let host_min = self.elapsed_seconds.map_or(self.horizon_days * 1440., |s| s / 60.);
        if minutes == host_min {
            self.interval().duration_us
        } else {
            crate::life_clock::ticks(minutes / 1440.)
        }
    }

    // Course times are absolute. A checkpoint shortens the integration
    // interval but must not reset drug onset or enzyme induction.
    fn observation_day(&self) -> f64 {
        if self.checkpoint.is_none() { return self.horizon_days; }
        self.interval().end_us() as f64 / crate::life_clock::DAY_US as f64
    }
    // A coupled challenge first requested on resume starts at the left
    // boundary. Replays retain that origin even after a
    // shorter explicit assay window. Sepsis has its own episode clock.
    fn humoral_origin_us(&self) -> Option<u64> {
        if !self.humoral_immune.couple_host_context
            || self.acute_clinical.bacterial_sepsis_inoculum > 0.
        {
            return None;
        }
        let Some(cp) = &self.checkpoint else { return Some(0); };
        if let Some(spine) = &cp.spine {
            if let Some(origin) = spine.humoral_origin_us {
                return Some(origin);
            }
            // Older saves only recorded the protocol. An already coupled
            // assay used the host epoch in those saves.
            if serde_json::from_str::<Value>(&spine.inputs)
                .is_ok_and(|v| v["humoral_immune"]["couple_host_context"] == true)
            {
                return Some(0);
            }
        }
        Some(cp.regional_brain.as_ref().map_or_else(
            || (self.elapsed_at_start() * 86_400_000_000.).round() as u64, |c| c.elapsed_us))
    }

    fn elapsed_at_start(&self) -> f64 {
        self.checkpoint.as_ref().map_or(0.0, |c| {
            c.ageing_v2.as_ref().map_or(c.lived_days, |a| a.elapsed_days)
        })
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct LivingBodyRequest {
    /// Uncontrolled fresh individual runs select discrete living days through
    /// 31 days. Longer projections use the legacy background. Specify enabled
    /// and nutrition ("standard") up front for a longer discrete schedule.
    /// Saved clocks retain their original regime across continuation.
    #[serde(default)]
    pub(crate) daily_life: Option<daily::Input>,
    /// Adult morphometry. No override means the unchanged reference subject.
    pub bmi: Option<f64>,
    pub weight_kg: Option<f64>,
    pub height_cm: Option<f64>,
    pub bsa_m2: Option<f64>,
    /// Opt-in shadow observations only. Omission also resumes an opted-in save.
    #[serde(default, deserialize_with = "crate::conservation_bus::decode_options")]
    pub conservation_bus: Option<crate::conservation_bus::BusOptions>,
    #[serde(default)]
    pub cardiovascular: crate::cardiovascular::Input,
    #[serde(default)]
    pub ecg: crate::ecg_synthesis::Input,
    #[serde(default, deserialize_with = "iron_heme::flux::decode")]
    pub iron_v2: Option<Box<iron_heme::flux::Input>>,
    /// Separate from expression edits and the existing clinical PGx inputs.
    #[serde(default)]
    pub experimental_g3: Option<Box<crate::genetic_profile::g3::Experiment>>,
    #[serde(skip)]
    pub(crate) bound_genetics: Vec<String>,
    #[serde(default, deserialize_with = "u5::decode")]
    pub reserve_v2: Option<u5::Reserve>,
    /// Observations for the primary tumour only. Omission retains unknown
    /// methylation status. Core/rim delivery and tolerance run automatically.
    #[serde(default)]
    pub tumour_assay: Option<crate::functional_regulation::Assay>,
    /// Boundary conditions, not an activation switch. Every matched primary
    /// receives a spatial solve even with no assay or random seed.
    #[serde(default)]
    pub tumour_spatial: Option<tumour_spatial::Input>,
    /// Rendering sample ceiling, never used in a disease equation or RNG.
    #[serde(default)]
    pub tumour_marker_budget: Option<u16>,
    #[serde(default = "default_subject")]
    pub subject: String,
    #[serde(default = "default_one")]
    pub horizon_days: f64,
    /// Optional real-time clock override in continuous seconds (`0.0..=315_576_000.0`, down to
    /// sub-second slow-motion `0.1 s` / `0.25 s`). Omitted = 100% bit-exact legacy behavior.
    #[serde(default)]
    pub elapsed_seconds: Option<f64>,
    #[serde(default)]
    pub genes: BTreeMap<String, f64>,
    #[serde(default)]
    pub drugs: Vec<LivingDrugInput>,
    #[serde(default)]
    pub signature: Option<String>,
    #[serde(default)]
    pub microbiome_preset: Option<String>,
    #[serde(default)]
    pub diet_fiber_g_day: Option<f64>,
    #[serde(default)]
    pub microbiome_exchange: microbiome_exchange::Input,
    #[serde(default)]
    pub exposures: ExposuresInput,
    #[serde(default)]
    pub nephron_segments: crate::nephron_segments::Challenge,
    #[serde(default)]
    pub arterial_stenosis: crate::arterial_flow::Stenosis,
    #[serde(default)]
    pub mi_events: Vec<MiEventInput>,
    #[serde(default)]
    pub stroke_events: Vec<StrokeEventInput>,
    #[serde(default)]
    pub pharmacogenomics: pk_barrier::PharmacogenomicsInput,
    /// Reviewed laboratory calls for this person, mutually exclusive with
    /// hand-entered phenotype fields. Never infer them from gene expression.
    #[serde(default)]
    pub genetic_profile: Option<crate::genetic_profile::GeneticProfile>,
    #[serde(skip)]
    inherited_qtc: Option<crate::genetic_profile::InheritedQtc>,
    #[serde(skip)]
    inherited_cortical: Option<crate::genetic_profile::CorticalThreshold>,
    #[serde(default)]
    pub extended_pk: Option<pk_barrier::ExtendedPkInput>,
    #[serde(default)]
    pub custom_drug: Option<pk_barrier::CustomDrugSpec>,
    #[serde(default)]
    pub neuro: brain_neuro::NeuroInput,
    #[serde(default)]
    pub acute_clinical: acute_clinical::AcuteClinicalInput,
    #[serde(default)]
    pub systemic_clinical: systemic_clinical::SystemicClinicalInput,
    #[serde(default)]
    pub trauma: trauma_biomech::TraumaBiomechInput,
    #[serde(default)]
    pub gi_transit: gi_transit::GiTransitInput,
    #[serde(default)]
    pub endocrine_axes: endocrine_axes::EndocrineAxesInput,
    #[serde(default)]
    pub bone_mineral: bone_mineral::BoneMineralInput,
    #[serde(default)]
    pub iron_heme: iron_heme::IronHemeInput,
    #[serde(default)]
    pub coagulation: coagulation::CoagulationInput,
    #[serde(default)]
    pub lymphatics: lymphatics::LymphaticsInput,
    #[serde(default, deserialize_with = "lipoprotein_tg::decode")]
    pub lipid_v2: Option<lipoprotein_tg::Input>,
    #[serde(default)]
    pub excretion: excretion::ExcretionInput,
    #[serde(skip)]
    explicit_excretion_window: bool,
    #[serde(skip)]
    prescribed_bladder_opening: bool,
    #[serde(default)]
    pub humoral_immune: humoral_immune::HumoralImmuneInput,
    #[serde(default)]
    pub autonomic: autonomic::AutonomicInput,
    // Normalization enables a resting sample. Remember that the user did
    // not prescribe an independent controller before setting enabled=true.
    #[serde(skip)]
    automatic_work_reflex: bool,
    // Presence matters even for an explicitly prescribed resting value.
    #[serde(skip)]
    prescribed_vco2: bool,
    // Only a local duration in this call overrides an unchanged zero read.
    #[serde(skip)]
    explicit_heat_window: bool,
    #[serde(default)]
    pub biliary_and_hepatic_detox: biliary_and_hepatic_detox::BiliaryHepaticInput,
    #[serde(default)]
    pub systemic_homeostasis_t2: systemic_homeostasis_t2::SystemicHomeostasisT2Input,
    #[serde(default)]
    pub dense_oncology_grid: bool,
    #[serde(default)]
    pub stochastic_seed: Option<u64>,
    #[serde(default)]
    pub cancer_stage: Option<u8>,
    #[serde(default)]
    pub ageing_senescence: ageing_senescence::AgeingSenescenceInput,
    #[serde(default)]
    pub checkpoint: Option<LivingCheckpoint>,
    #[serde(default)]
    pub emit_checkpoint: bool,
    /// Report only the renal transfers committed by this call. This
    /// observation neither starts a shared ledger nor persists in a save.
    #[serde(default)]
    pub report_renal_interval: bool,
    /// Optional single-owner DEFRA AURN / manual air-quality exposure timeline (`environment_exposure.rs`).
    /// Strictly zero overhead and 100% byte-identical legacy behavior when `None`.
    #[serde(default)]
    pub environment_exposure: Option<environment_exposure::LivingBodyExposureConfig>,
    /// Optional Wave C Table 3 single-owner PGx flag: removes divergent pre-PK trauma phenotype
    /// multipliers so `pk_barrier.rs` is the sole owner of PGx scaling (false = legacy byte-identical).
    #[serde(default)]
    pub single_owner_pgx: bool,
    /// Retain native activation precision for paired PGx contrasts only.
    #[serde(default)]
    pub pgx_full_precision: bool,
    // The cohort dispatch envelope flattens a base request into its own
    // map. Any key left unclaimed here is rejected fail-closed by `normalize_request`.
    #[serde(flatten)]
    unclaimed: BTreeMap<String, Value>,
}

#[derive(Debug, Clone, Serialize)]
struct ValidatedMiEvent {
    day: f64,
    territory_idx: usize, // 0 = lad_anterior, 1 = lcx_lateral, 2 = rca_inferior
    territory_name: &'static str,
    occlusion_fraction: f64,
    reperfusion_delay_hours: f64,
}

#[derive(Debug, Clone)]
struct ValidatedStrokeEvent {
    day: f64,
    territory_idx: usize, // 0 = mca_left, 1 = mca_right, 2 = pca
    territory_name: &'static str,
    occlusion_fraction: f64,
    reperfusion_delay_hours: f64,
}

fn parse_stroke_territory(s: &str) -> Result<(usize, &'static str), String> {
    match s.trim().to_lowercase().as_str() {
        "mca_left" | "left_mca" | "mca" => Ok((0, "mca_left")),
        "mca_right" | "right_mca" => Ok((1, "mca_right")),
        "pca" | "posterior" => Ok((2, "pca")),
        other => Err(format!(
            "unknown cerebral territory '{other}' (expected mca_left, mca_right, or pca)"
        )),
    }
}

const STROKE_TERRITORY_SHARES: [f64; 3] = [0.38, 0.38, 0.24];
const STROKE_TERRITORY_NAMES: [&str; 3] = ["mca_left", "mca_right", "pca"];

fn parse_territory(s: &str) -> Result<(usize, &'static str), String> {
    match s.trim().to_lowercase().as_str() {
        "lad" | "lad_anterior" | "anterior" => Ok((0, "lad_anterior")),
        "lcx" | "lcx_lateral" | "lateral" => Ok((1, "lcx_lateral")),
        "rca" | "rca_inferior" | "inferior" => Ok((2, "rca_inferior")),
        other => Err(format!(
            "unknown coronary territory '{other}' (expected lad_anterior, lcx_lateral, or rca_inferior)"
        )),
    }
}

fn selection_context(req: &LivingBodyRequest) -> Option<String> {
    if req.drugs.iter().any(|d| d.start_day != 0. || d.dose_count.is_some()) {
        return None;
    }
    let doses: BTreeMap<_, _> = req.drugs.iter().map(|d| (&d.id, d.dose_scale)).collect();
    let key = json!([req.signature, req.genes, doses, req.microbiome_preset, req.diet_fiber_g_day]);
    Some(crate::sha256::sha256_hex(key.to_string().as_bytes()))
}

// Only tumour selection can replay a scheduled course. Keep the separate
// constant-load (heart) key and all existing day-zero checksums unchanged.
fn tumour_context(req: &LivingBodyRequest) -> Option<String> {
    if !req.drugs.iter().any(|d| d.start_day > 0.) {
        return selection_context(req);
    }
    if req.drugs.iter().any(|d| d.dose_count.is_some()) {
        return None;
    }
    let plan: BTreeMap<_, _> = req.drugs.iter()
        .map(|d| (&d.id, (d.dose_scale, d.start_day))).collect();
    let key = json!([req.signature, req.genes, plan, req.microbiome_preset, req.diet_fiber_g_day]);
    Some(crate::sha256::sha256_hex(key.to_string().as_bytes()))
}

fn regulatory_course(
    req: &LivingBodyRequest,
) -> Result<Option<crate::functional_regulation::Course>, String> {
    let memory = req
        .checkpoint
        .as_ref()
        .and_then(|c| c.regulatory_memory.as_ref());
    let id = req.signature.as_deref().or_else(|| {
        req.checkpoint
            .as_ref()
            .and_then(|c| c.cancer_state.as_ref())
            .map(|c| c.cancer_id.as_str())
    });
    let course = crate::functional_regulation::Course::new(
        id,
        req.tumour_assay,
        memory.and_then(|m| m.primary),
        req.drugs
            .iter()
            .map(|d| (d.id.as_str(), d.dose_scale, d.start_day)),
    )?;
    Ok(course.map(|c| {
        let anchor = memory.and_then(|m| m.selection_anchor.as_ref());
        let c = match anchor {
            Some(a) if tumour_context(req).as_ref() == Some(&a.context) => c.continuing(a),
            _ => c,
        };
        c.on_host_clock(req.elapsed_at_start())
    }))
}

fn forward_assay(req: &LivingBodyRequest, doc: &mut Value) {
    if let Some(a) = req.tumour_assay {
        doc["tumour_assay"] = json!(a);
    }
    if let Some(s) = req
        .checkpoint
        .as_ref()
        .and_then(|c| c.regulatory_memory.as_ref())
        .and_then(|m| m.primary)
    {
        doc["tumour_memory"] = json!(s);
    }
}

/// Illustrative coronary territory myocardial mass shares summing to 1.0 (context: Pfeffer & Braunwald 1990 PMID 2138525).
const TERRITORY_SHARES: [f64; 3] = [0.42, 0.28, 0.30];
const TERRITORY_NAMES: [&str; 3] = ["lad_anterior", "lcx_lateral", "rca_inferior"];

fn translate_profile(req: &mut LivingBodyRequest, raw: &str) -> Result<Vec<String>, String> {
    let mut extra_tokens = Vec::new();
    if let Some(profile) = &req.genetic_profile {
        if req.subject != profile.subject {
            return Err("genetic_profile requires the same single subject".into());
        }
        if !serde_json::from_str::<Value>(raw).map_err(|e| e.to_string())?["pharmacogenomics"]
            .is_null()
        {
            return Err("use either genetic_profile or pharmacogenomics".into());
        }
        let translated = crate::genetic_profile::resolve(profile)?;
        req.pharmacogenomics = crate::genetic_profile::as_pgx(&translated, &[])?;
        req.inherited_qtc = crate::genetic_profile::inherited_qtc(profile, &translated);
        req.inherited_cortical = crate::genetic_profile::cortical_threshold(profile, &translated);
        if let Some(c) = req.inherited_cortical {
            // Always bind eligibility, even on a pre-challenge save. Do not
            // reconstruct the multiplier from an untrusted saved impact.
            extra_tokens.push(cortical_route_token(c));
        }
        req.coagulation.inherited_ix = crate::genetic_profile::inherited_ix(&translated);
        if let Some(ix) = req.coagulation.inherited_ix {
            // Earlier annotation-only saves lack this binding. Do not
            // silently change the intrinsic assay on continuation.
            extra_tokens.push(ix_route_token(ix));
        }
        // Keep the original allele tokens below and bind routing too. A
        // second reference call must not silently disable QT on a saved body.
        if let Some(qt) = req.inherited_qtc {
            extra_tokens.push(qtc_route_token(qt.gene));
        }
        if let Some(t)=translated.genes.get("UGT1A1"){
            let u=&mut req.biliary_and_hepatic_detox.ugt1a1_diplotype;
            if !matches!(u.as_str(),"unknown"|""){return Err("duplicate UGT1A1 sources".into());}
            // Functional bins use the existing reduced-function rate classes.
            *u=t.canonical_diplotype.clone().ok_or("missing UGT1A1 diplotype")?;
        }
        for (gene, tr) in &translated.genes {
            if !tr.resolved || crate::genetic_profile::profile_route(gene) != "annotation_only" {
                continue;
            }
            let label = tr
                .canonical_diplotype
                .as_deref()
                .or(tr.phenotype.as_deref())
                .unwrap_or("")
                .trim()
                .to_ascii_lowercase();
            if matches!(
                label.as_str(),
                "" | "ref" | "normal" | "nm" | "em" | "*1/*1" | "g0/g0" | "wildtype" | "reference"
            ) {
                continue;
            }
            extra_tokens.push(format!("gp:{gene}={label}"));
        }
    }
    Ok(extra_tokens)
}

// The active flag gates the optional challenge only. Physiology has no off switch.
pub(crate) fn challenge_default() -> bool { true }

fn reject_unclaimed_fields(req: &LivingBodyRequest) -> Result<(), String> {
    if let Some(key) = req.unclaimed.keys().next() {
        return match key.as_str() {
            "age_years" => Err(
                "unknown field 'age_years' in living_body request: top-level age_years does not drive physiology; use ageing_senescence.baseline_age_years"
                    .into(),
            ),
            "start_day" => Err(
                "unknown field 'start_day' in living_body request: top-level start_day does not drive physiology; use drugs[].start_day or checkpoint"
                    .into(),
            ),
            _ => Err(format!("unknown field '{key}' in living_body request")),
        };
    }
    Ok(())
}

pub(crate) fn normalize_request(req: &mut LivingBodyRequest) -> Result<(), String> {
    reject_unclaimed_fields(req)?;
    if !req.horizon_days.is_finite() || !(0.0..=3650.0).contains(&req.horizon_days) {
        return Err("horizon_days must be finite and within 0..=3650".into());
    }
    // The committed external loss is a single persistent course. An empty
    // continuation must not refund it, silently reset the panel, or re-apply
    // a new prescription to the previously elapsed interval.
    if let Some(cp) = &req.checkpoint {
        if let Some(trace) = &cp.cytokine_history {
            trace.validate(req.interval().start_us,
                cp.stage1.as_ref().and_then(|s| s.episodes.infection))?;
        }
        if cp.external_loss_protocol.is_some() && cp.fracture_history.is_some() {
            return Err("checkpoint cannot combine external loss protocol and fracture history".into());
        }
        if let Some(p) = &cp.external_loss_protocol {
            if cp.external_loss_origin_us.is_none() || cp.stage1.is_none() {
                return Err("external loss protocol requires an origin and circulating stocks".into());
            }
            if req.trauma.haemorrhage.is_some() || req.trauma.blunt_impact.is_some()
                || req.trauma.penetrating.as_ref().is_some_and(|change| change != p) {
                return Err("new or retroactive external loss protocol requires a separate episode".into());
            }
            req.trauma.penetrating = Some(p.clone());
        }
        if let Some(fh) = &cp.fracture_history {
            if matches!(cp.subject.as_str(), "female_ref" | "male_ref") {
                fh.validate(cp.subject == "male_ref", req.inherited_cortical)?;
            }
            if let Some(incoming) = &req.trauma.blunt_impact {
                if incoming.elapsed_minutes.is_some() {
                    return Err(
                        "resumed fracture healing owns its clock; omit trauma.blunt_impact.elapsed_minutes"
                            .into(),
                    );
                }
                if !fh.matches_request(incoming) {
                    return Err("fracture impact changed across checkpoint".into());
                }
            }
            req.trauma.blunt_impact = Some(fh.impact.clone());
        }
    }
    // Terminal checkpoint replay can normalize the same input twice.
    // First bind the inherited class. Only the stimulus is optional.
    if let Some(experiment) = req.experimental_g3.take() {
        experiment.bind(req)?;
    }
    if req.iron_v2.as_ref().is_some_and(|u| !u.active) {
        req.iron_v2 = None;
    }
    // Normalize before either the circulation selector or the nephron
    // solver sees a new episode. An existing recovery still owns its
    // original insult and rejects a conflicting replacement, including zero.
    if req.checkpoint.as_ref().and_then(|cp| cp.nephron_recovery).is_none() {
        req.nephron_segments.discard_inert_onset();
    }
    // Check supplied durations *before* selecting a shorter resting window.
    req.cardiovascular.validate()?;
    req.autonomic.validate()?;
    if req.checkpoint.is_some() {
        req.coagulation.validate_at(req.elapsed_at_start())?;
    } else {
        req.coagulation.validate()?;
    }
    req.humoral_immune.validate()?;
    req.systemic_homeostasis_t2.validate()?;
    // Resting observations have no imposed antigen, injury, tilt or aerosol.
    // A one-minute rate sample keeps their native pools and feedback alive
    // without replaying a day-long challenge during every camera update.
    if !req.coagulation.is_engaged() {
        req.coagulation.enabled = true;
        req.coagulation.elapsed_min = req.coagulation.elapsed_min.min(1.);
    }
    if !req.humoral_immune.is_engaged() {
        req.humoral_immune.enabled = true;
        req.humoral_immune.elapsed_min = req.humoral_immune.elapsed_min.min(1.);
    }
    if !req.autonomic.is_engaged() {
        req.automatic_work_reflex = true;
        req.autonomic.enabled = true;
        req.autonomic.elapsed_min = req.autonomic.elapsed_min.min(1.);
    }
    let airway = &mut req.systemic_homeostasis_t2.airway_clearance;
    if !airway.enabled {
        airway.enabled = true;
        if airway.device_emitted_dose_ug == 0. && airway.ambient_pm_ug_m3 == 0.
            && airway.initial_proximal_ug + airway.initial_distal_ug + airway.initial_alveolar_ug == 0. {
            airway.elapsed_min = airway.elapsed_min.min(1.);
        }
    }
    if let Some(cp) = req.checkpoint.as_mut() {
        cp.restore_precision()?;
        if let Some(m) = cp.regulatory_memory.as_ref().and_then(|m| m.primary) {
            if req.signature.is_none() {
                req.signature = Some(m.assay.marker.cancer().to_string());
            }
        }
    }
    if let Some(s) = req.elapsed_seconds {
        if !s.is_finite() || !(0.0..=315_576_000.0).contains(&s) {
            return Err("elapsed_seconds must be finite and within 0..=315576000".into());
        }
        req.horizon_days = (s / 86_400.0).min(3650.0);
    }
    regimen::resolve_marrow(req)?;
    Ok(())
}

fn validate_request(
    req: &LivingBodyRequest,
) -> Result<(Vec<ValidatedMiEvent>, Vec<ValidatedStrokeEvent>), String> {
    req.microbiome_exchange.check()?;
    let course = regulatory_course(req)?;
    if let Some(params) = req.tumour_spatial {
        if course.is_none() { return Err("tumour_spatial requires GBM, TNBC or LUAD".into()); }
        params.check()?;
    }
    if let Some(cp) = req.checkpoint.as_ref().and_then(|cp| cp.tumour_domain) {
        cp.validate(course.ok_or("missing tumour_spatial primary")?.state(0.).assay.marker)?;
    }
    if req.tumour_marker_budget.is_some_and(|n| n > 4096) {
        return Err("tumour_marker_budget exceeds 4096".into());
    }
    if let Some(s) = req.elapsed_seconds {
        if !s.is_finite() || !(0.0..=315_576_000.0).contains(&s) {
            return Err("elapsed_seconds must be finite and within 0..=315576000".into());
        }
    }
    if !req.horizon_days.is_finite() || !(0.0..=3650.0).contains(&req.horizon_days) {
        return Err("horizon_days must be finite and within 0..=3650".into());
    }
    if !matches!(req.subject.as_str(), "female_ref" | "male_ref" | "both") {
        return Err(format!(
            "unknown subject '{}' (expected female_ref, male_ref, or both)",
            req.subject
        ));
    }
    for key in req.genes.keys() {
        if crate::genetic_profile::blocked_alias(key) {
            return Err(format!("ambiguous raw alias {key}"));
        }
    }
    if let Some(u) = &req.reserve_v2 {
        u.validate(req)?;
        if let Some(prev) = req.checkpoint.as_ref().and_then(|c| c.reserve_restart.as_ref()) {
            let l = prev.lung;
            let h = prev.liver;
            if ![l.cilia_integrity, l.mucus_hyperplasia, l.macrophage_pigment_load,
                l.neutrophil_elastase, l.alveolar_integrity, l.airway_fibrosis,
                h.steatosis_fraction, h.stellate_caf_activation, h.reversible_fibrosis,
                h.irreversible_cirrhosis_scar].iter().all(|x| (0.0..=1.0).contains(x)) {
                return Err("reserve_v2: invalid saved tissue state".into());
            }
        }
    } else if req.checkpoint.as_ref().is_some_and(|c| c.reserve_restart.is_some()) {
        return Err("reserve_v2 checkpoint requires matching protocol".into());
    }
    if !req.exposures.smoking_pack_years.is_finite() || req.exposures.smoking_pack_years < 0.0 {
        return Err("exposures.smoking_pack_years must be >= 0".into());
    }
    if !req.exposures.pm25_ug_m3.is_finite() || req.exposures.pm25_ug_m3 < 0.0 {
        return Err("exposures.pm25_ug_m3 must be >= 0".into());
    }
    if let Some(qd) = req.exposures.quit_day {
        if !qd.is_finite() || qd < 0.0 {
            return Err("exposures.quit_day must be >= 0".into());
        }
    }
    if !req.exposures.alcohol_drinks_day.is_finite()
        || !(0.0..=15.0).contains(&req.exposures.alcohol_drinks_day)
    {
        return Err("exposures.alcohol_drinks_day must be within 0..=15".into());
    }
    if let Some(aqd) = req.exposures.alcohol_quit_day {
        if !aqd.is_finite() || aqd < 0.0 {
            return Err("exposures.alcohol_quit_day must be >= 0".into());
        }
    }
    if !req.exposures.masld_metabolic_load.is_finite()
        || !(0.0..=1.0).contains(&req.exposures.masld_metabolic_load)
    {
        return Err("exposures.masld_metabolic_load must be within 0..=1".into());
    }
    if !req.exposures.chronic_hypertension_mmhg.is_finite()
        || !(90.0..=220.0).contains(&req.exposures.chronic_hypertension_mmhg)
    {
        return Err("exposures.chronic_hypertension_mmhg must be within 90..=220".into());
    }
    if !req.exposures.chronic_hyperglycemia_mmol_l.is_finite()
        || !(4.0..=20.0).contains(&req.exposures.chronic_hyperglycemia_mmol_l)
    {
        return Err("exposures.chronic_hyperglycemia_mmol_l must be within 4..=20".into());
    }
    let mut seen_drugs = BTreeSet::new();
    for d in &req.drugs {
        if !d.dose_scale.is_finite() || !(0.0..=10.0).contains(&d.dose_scale) {
            return Err(format!("invalid dose_scale (expected 0..=10) for drug '{}'", d.id));
        }
        // The ten-year bound limits the scheduling window. Dates themselves
        // share the absolute prescription clock across checkpoints.
        let latest = req.elapsed_at_start() + 3650.;
        if !d.start_day.is_finite() || !(0.0..=latest).contains(&d.start_day) {
            return Err(format!(
                "drug '{}' start_day must be finite and within 0..={latest}",
                d.id
            ));
        }
        if !(0.0..=1440.).contains(&d.infusion_minutes) || (d.infusion_minutes>0. &&
            !matches!(d.id.as_str(),"propofol"|"remifentanil"|"midazolam_iv")) {
            return Err("infusion_minutes requires a supported IV effect-site probe and 0..1440 minutes".into());
        }
        if d.dose_count.is_some_and(|n| !pk_barrier::cns_drug(&d.id) || !(1..=3651).contains(&n)) {
            return Err("dose_count requires a CNS course with 1..=3651 administrations".into());
        }
        if !seen_drugs.insert(d.id.clone()) {
            return Err(format!("duplicate drug '{}'", d.id));
        }
    }
    let mut events = Vec::with_capacity(req.mi_events.len());
    for ev in &req.mi_events {
        if !ev.day.is_finite() || !(0.0..=3650.0).contains(&ev.day) {
            return Err("mi_events[].day must be within 0..=3650".into());
        }
        if !ev.occlusion_fraction.is_finite() || !(0.0..=1.0).contains(&ev.occlusion_fraction) {
            return Err("mi_events[].occlusion_fraction must be within 0..=1".into());
        }
        if !ev.reperfusion_delay_hours.is_finite()
            || !(0.0..=72.0).contains(&ev.reperfusion_delay_hours)
        {
            return Err("mi_events[].reperfusion_delay_hours must be within 0..=72".into());
        }
        let (territory_idx, territory_name) = parse_territory(&ev.territory)?;
        events.push(ValidatedMiEvent {
            day: ev.day,
            territory_idx,
            territory_name,
            occlusion_fraction: ev.occlusion_fraction,
            reperfusion_delay_hours: ev.reperfusion_delay_hours,
        });
    }
    events.sort_by(|a, b| a.day.total_cmp(&b.day));
    let mut strokes = Vec::with_capacity(req.stroke_events.len());
    for ev in &req.stroke_events {
        if !ev.day.is_finite() || !(0.0..=3650.0).contains(&ev.day) {
            return Err("stroke_events[].day must be within 0..=3650".into());
        }
        if !ev.occlusion_fraction.is_finite() || !(0.0..=1.0).contains(&ev.occlusion_fraction) {
            return Err("stroke_events[].occlusion_fraction must be within 0..=1".into());
        }
        if !ev.reperfusion_delay_hours.is_finite()
            || !(0.0..=72.0).contains(&ev.reperfusion_delay_hours)
        {
            return Err("stroke_events[].reperfusion_delay_hours must be within 0..=72".into());
        }
        let (territory_idx, territory_name) = parse_stroke_territory(&ev.territory)?;
        strokes.push(ValidatedStrokeEvent {
            day: ev.day,
            territory_idx,
            territory_name,
            occlusion_fraction: ev.occlusion_fraction,
            reperfusion_delay_hours: ev.reperfusion_delay_hours,
        });
    }
    strokes.sort_by(|a, b| a.day.total_cmp(&b.day));
    req.pharmacogenomics.validate_probe_activity()?;
    req.pharmacogenomics.cyp2d6_scale()?;
    req.pharmacogenomics.metoprolol_scale()?;
    req.pharmacogenomics.cyp2c19_scale()?;
    req.pharmacogenomics.cyp2c9_scale()?;
    req.pharmacogenomics.vkorc1_ic50_mult()?;
    if !req.pharmacogenomics.cyp3a4_activity.is_finite()
        || !(0.20..=2.50).contains(&req.pharmacogenomics.cyp3a4_activity)
    {
        return Err("pharmacogenomics.cyp3a4_activity must be within 0.20..=2.50".into());
    }
    if let Some(ref cd) = req.custom_drug {
        cd.validate()?;
    }
    req.neuro.validate()?;
    req.acute_clinical.validate()?;
    req.systemic_clinical.validate()?;
    req.trauma.validate()?;
    let heat = &req.systemic_homeostasis_t2.heat_loss;
    if heat.whole_blood_loss_ml > 0. && (req.cardiovascular.venous_recruitment_ml != 0.
        || req.conservation_bus.is_some_and(|b| b.liver_coag_brain.gi_bleed_l_h > 0.)) {
        return Err("whole blood withdrawal conflicts with GI bleed or manual venous recruitment".into());
    }
    if (heat.mechanical_power_w > 0. || heat.excess_metabolic_w > 0. || heat.has_scheduled_work())
        && req.autonomic.exercise_drive > 0. {
        return Err("prescribe work or autonomic exercise drive, not both".into());
    }
    if heat.whole_blood_loss_ml > 0.
        && (req.iron_heme.donation_ml > 0. || req.trauma.penetrating.is_some() || req.trauma.blunt_impact.is_some()) {
        return Err("whole blood withdrawal cannot duplicate a donation or trauma".into());
    }
    if req.trauma.penetrating.is_some() && (req.trauma.haemorrhage.is_some()
        || req.conservation_bus.is_some_and(|b| b.liver_coag_brain.gi_bleed_l_h > 0.)) {
        return Err("conflicting whole-blood loss protocols".into());
    }
    req.gi_transit.validate()?;
    req.endocrine_axes.validate()?;
    req.bone_mineral.validate()?;
    req.iron_heme.validate()?;
    if let Some(u) = &req.iron_v2 {
        u.validate(req)?;
    }
    if req.checkpoint.is_some() {
        req.coagulation.validate_at(req.elapsed_at_start())?;
    } else {
        req.coagulation.validate()?;
    }
    req.lymphatics.validate()?;
    req.excretion.validate()?;
    req.nephron_segments.validate()?;
    req.arterial_stenosis.validate()?;
    crate::renal_tubular::validate_host(req)?;
    req.humoral_immune.validate()?;
    req.autonomic.validate()?;
    req.biliary_and_hepatic_detox.validate()?;
    let transport = req.biliary_and_hepatic_detox.active_transport();
    let probe = req.extended_pk.as_ref().filter(|p| p.active);
    if let Some(input) = probe {
        input.validate(req.horizon_days)?;
        if let Some(c) = req.checkpoint.as_ref().and_then(|cp| cp.spine.as_ref()) {
            input.validate(c.tracer_days(req.horizon_days)?)?;
        }
    }
    if let Some(t) = transport {
        if t.mdr3_context == biliary_and_hepatic_detox::Mdr3Context::IcpPregnancy
            && req.subject != "female_ref" {
            return Err("icp_pregnancy requires a female_ref pregnancy context".into());
        }
    }
    req.systemic_homeostasis_t2.validate()?;
    if let Some(st) = req.cancer_stage {
        if !(1..=4).contains(&st) {
            return Err(format!("cancer_stage must be 1, 2, 3, or 4 (got {st})"));
        }
    }
    if let Some(ref cp) = req.checkpoint {
        cp.validate_with_cortical(&req.subject, req.inherited_cortical)?;
        if let Some(history) = cp.ms_event_history {
            history.validate(req.interval().start_us, cp.stochastic_seed.is_some())?;
        }
        cp.validate_heart_history()?;
        if let Some(m) = &cp.continuation {
            let mut prior = m.clone();
            if let Some(bladder) = prior.bladder.take() {
                if !bladder.valid(req.interval().start_us)
                    || cp.stage1.as_ref().is_none_or(|s| s.acid_only || s.duct_only)
                {
                    return Err("invalid live bladder checkpoint".into());
                }
            }
            // Plaque burden is nondecreasing. A replay anchor cannot carry
            // more plaque than its own endpoint.
            if m.pending_vessel.as_ref().is_some_and(|step| m.vessel.as_ref()
                .is_none_or(|v| step.left.athero_plaque_burden > v.athero_plaque_burden))
            {
                return Err("inconsistent vascular replay anchor".into());
            }
            if m.load_course.as_ref().is_some_and(|key| key.len()!=64 || !key.bytes().all(|b| b.is_ascii_hexdigit())) {
                return Err("invalid pressure-load course".into());
            }
            if let Some(clock)=prior.exchange_clock.take() {
                if let Some(source) = &clock.drink_source {
                    source.check(&clock.stimulus, cp.subject == "male_ref", req.interval().start_us, clock.us)?;
                }
                // A signed oral source belongs to a seven-day schedule even
                // when the new request switches to a scalar window.
                let schedule = clock.drink_source.is_some()
                    || !req.systemic_homeostasis_t2.heat_loss.history.is_empty();
                let (limit, size) = if schedule { (604_800_000_000, 65536) } else { (86_400_000_000, 4096) };
                let spans = &clock.posture_prefix;
                if clock.us>limit || clock.stimulus.len()>size
                    || spans.len() > MAX_POSTURE_SWITCHES
                    || (!spans.is_empty() && clock.drink_source.is_some())
                    || spans.iter().any(|p| p.until_us == 0 || p.until_us > clock.us)
                    || spans.windows(2).any(|s| s[0].until_us >= s[1].until_us
                        || s[0].posture == s[1].posture)
                    || clock.reflex.as_ref().is_some_and(|r| r.us > clock.us
                        || [r.asthma, r.ards, r.fio2].iter().any(|v| !(0.0..=1.0).contains(v)))
                    || serde_json::from_str::<Value>(&clock.stimulus).ok().is_none_or(|v| {
                        !v.is_object() || !systemic_homeostasis_t2::PostureSpan::valid_tail(spans, &v)
                    }) {
                    return Err("invalid physical exchange checkpoint".into());
                }
            }
            if let Some(r) = prior.resting_pneumonia.take() {
                let at = cp.regional_brain.as_ref().map_or_else(
                    || (req.elapsed_at_start() * 86_400_000_000.).round() as u64, |b| b.elapsed_us);
                if r.us > at || m.exchange_clock.is_some() || r.asthma != 0.
                    || !(r.ards > 0. && r.ards <= 1.) || !(0.0..=1.0).contains(&r.fio2)
                {
                    return Err("invalid resting pneumonia clock".into());
                }
            }
            if prior.hepatic_recovery && cp.stage1.is_none() {
                return Err("hepatic recovery requires saved liver stocks".into());
            }
            prior.hepatic_recovery = false;
            if let Some(p) = prior.wall_pressure.take() {
                if m.lung.is_none() || m.heart.is_none() || m.kidney.is_none() || !p.valid() {
                    return Err("invalid pulmonary wall cursor".into());
                }
            }
            if prior.neutral_liver.take().is_some_and(|l| m.liver.is_none() || l.irreversible_cirrhosis_scar > 0.92)
                || (m.neutral_window.is_some() && m.neutral_liver.is_none())
            {
                return Err("invalid neutral liver continuation".into());
            }
            for window in [prior.liver_window.take(), prior.neutral_window.take()].into_iter().flatten() {
                let at = cp.regional_brain.as_ref().map_or_else(
                    || (req.elapsed_at_start() * 86_400_000_000.).round() as u64, |r| r.elapsed_us);
                if m.liver.is_none() || !window.valid(at) {
                    return Err("invalid liver window".into());
                }
            }
            if let Some(window) = prior.renal_window.take() {
                let at = cp.regional_brain.as_ref().map_or_else(
                    || (req.elapsed_at_start() * 86_400_000_000.).round() as u64, |r| r.elapsed_us);
                if m.kidney.is_none() || !window.valid(at) {
                    return Err("invalid renal window".into());
                }
            }
            if let Some(course) = prior.factor_course.take() {
                let origin = cp.regional_brain.as_ref().map_or_else(
                    || (req.elapsed_at_start() * 86_400_000_000.).round() as u64,
                    |r| r.elapsed_us,
                );
                course.validate(origin)?;
            }
            if let Some(window) = prior.retinal_window.take() {
                if !window.valid(req.interval().start_us, prior.retinal_pericyte_loss) {
                    return Err("invalid retinal window in checkpoint".into());
                }
            }
            if let Some(loss) = prior.retinal_pericyte_loss.take() {
                if !(0.0..=0.75).contains(&loss) || (loss > 0.0 && req.interval().start_us == 0) {
                    return Err("invalid retinal pericyte loss in checkpoint".into());
                }
            }
            // V1 also admits a complete set of deterministic organs. Keep
            // the old exchange-only encoding; never accept partial sets
            // or LifeGrid-only stochastic metadata on a V1 checkpoint.
            let complete = prior.lung.is_some() && prior.heart.is_some() && prior.liver.is_some()
                && prior.kidney.is_some() && prior.vessel.is_some();
            if cp.schema_version != 2 && complete {
                prior.lung = None;
                prior.heart = None;
                prior.liver = None;
                prior.kidney = None;
                prior.vessel = None;
            }
            if (cp.schema_version != 2 && ((!complete && m.exchange_clock.is_none()) || json!(prior)!=json!(OrganMemory::default())))
                || m.chemo_onsets.iter().any(|(id, d)| {
                !regimen::marrow_drug(id) || !(0.0..=req.elapsed_at_start()).contains(d)
            }) {
                return Err("invalid life checkpoint continuation".into());
            }
            // Acute cardiac activation indices can reach 1.5, all other
            // coordinates are bounded fractions.
            fn valid(v: &Value) -> bool {
                match v {
                    Value::Number(n) => n.as_f64().is_some_and(|x| (0.0..=1.0).contains(&x)),
                    Value::Object(o) => o.iter().all(|(key, x)| match key.as_str() {
                        "acute_neutrophils" | "m1_macrophages" | "m2_macrophages" | "cardiac_myofibroblasts" =>
                            x.as_f64().is_some_and(|n| (0.0..=1.5).contains(&n)),
                        _ => valid(x),
                    }),
                    Value::Array(a) => a.iter().all(valid),
                    _ => true,
                }
            }
            let mut raw = serde_json::to_value(m).map_err(|e| e.to_string())?;
            raw.as_object_mut().unwrap().remove("chemo_onsets");
            raw.as_object_mut().unwrap().remove("bladder");
            raw.as_object_mut().unwrap().remove("exchange_clock");
            raw.as_object_mut().unwrap().remove("resting_pneumonia");
            raw.as_object_mut().unwrap().remove("factor_course");
            // RetinalWindow::valid already checked its clock, drive, opening
            // loss and exact endpoint. The clock and drive are not fractions.
            raw.as_object_mut().unwrap().remove("retinal_window");
            for key in ["liver_window", "neutral_window"] {
                if let Some(window) = raw.get_mut(key).and_then(Value::as_object_mut) {
                    window.remove("span_us"); // clock validated separately
                }
            }
            if let Some(window) = raw.get_mut("renal_window").and_then(Value::as_object_mut) {
                window.remove("span_us"); // clock checked separately, still validate the four stocks
            }
            if !valid(&raw) {
                return Err("out-of-range organ continuation".into());
            }
        }
    }
    let init_age_override = req.checkpoint.as_ref().map(|c| {
        c.ageing_v2
            .as_ref()
            .map(|v2| v2.age_origin_years + v2.elapsed_days / 365.25)
            .unwrap_or(c.age_years)
    });
    req.ageing_senescence
        .validate_with_horizon(req.horizon_days, init_age_override)?;
    Ok((events, strokes))
}

fn snap_research_horizon(horizon_days: f64) -> f64 {
    for &d in &RESEARCH_PRESET_DAYS {
        if horizon_days <= d {
            return d;
        }
    }
    3650.0
}

fn build_time_grid(
    horizon_days: f64,
    mi_events: &[ValidatedMiEvent],
    stroke_events: &[ValidatedStrokeEvent],
    quit_day: Option<f64>,
    alcohol_quit_day: Option<f64>,
) -> Vec<f64> {
    let mut pts: Vec<f64> = vec![0.0];
    for &m in &[
        1.0, 7.0, 14.0, 30.0, 60.0, 90.0, 120.0, 180.0, 270.0, 365.0, 540.0, 730.0, 1095.0,
        1460.0, 1825.0, 2555.0, 3650.0,
    ] {
        if m <= horizon_days {
            pts.push(m);
        }
    }
    for q in [quit_day, alcohol_quit_day].into_iter().flatten() {
        for &off in &[0.0, 30.0, 90.0, 180.0, 365.0, 730.0] {
            let t = q + off;
            if t >= 0.0 && t <= horizon_days {
                pts.push(t);
            }
        }
    }
    for ev in mi_events {
        if ev.day <= horizon_days {
            for &off in &[0.0, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 14.0, 21.0, 30.0, 60.0, 90.0] {
                let t = ev.day + off;
                if t >= 0.0 && t <= horizon_days {
                    pts.push(t);
                }
            }
        }
    }
    for ev in stroke_events {
        if ev.day <= horizon_days {
            for &off in &[0.0, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 14.0, 21.0, 30.0, 60.0] {
                let t = ev.day + off;
                if t >= 0.0 && t <= horizon_days {
                    pts.push(t);
                }
            }
        }
    }
    pts.push(horizon_days);
    pts.sort_by(|a, b| a.total_cmp(b));
    let mut dedup: Vec<f64> = Vec::with_capacity(pts.len());
    for p in pts {
        if dedup.last().map_or(true, |&prev| (p - prev).abs() > 1e-12) {
            dedup.push(p);
        }
    }
    dedup
}

// ============================================================================
// 1. LUNG SMOKING & PM2.5 AIRWAY / ALVEOLAR CELLULAR REMODELING SOLVER
// ============================================================================

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct LungState {
    cilia_integrity: f64,
    mucus_hyperplasia: f64,
    macrophage_pigment_load: f64,
    neutrophil_elastase: f64,
    alveolar_integrity: f64, // Monotonically non-increasing (irreversible emphysema)
    airway_fibrosis: f64,
}

impl LungState {
    fn healthy() -> Self {
        Self {
            cilia_integrity: 1.0,
            mucus_hyperplasia: 0.0,
            macrophage_pigment_load: 0.0,
            neutrophil_elastase: 0.0,
            alveolar_integrity: 1.0,
            airway_fibrosis: 0.0,
        }
    }

    fn fev1_proxy_pct(&self) -> f64 {
        (100.0
            * (0.58 * self.alveolar_integrity
                + 0.22 * (1.0 - self.airway_fibrosis)
                + 0.12 * (1.0 - self.mucus_hyperplasia)
                + 0.08 * self.cilia_integrity))
            .clamp(18.0, 100.0)
    }
}

// Only full, unrounded RK4 knot states can be reused. Never retain a host
// request, a JSON result or a fractional preview as the start of a new step.
// MI knots precede the event at that day so the normal event handler can
// rebuild the event ledger and apply each injury exactly once.
struct Integral<S> {
    inputs: Vec<u8>,
    genes: Vec<(String, u64)>,
    knots: Vec<(f64, S)>,
}

type Recent<S> = std::cell::RefCell<std::collections::VecDeque<Integral<S>>>;

fn reuse_integral<S: Copy + 'static, T>(
    recent: &'static std::thread::LocalKey<Recent<S>>,
    inputs: impl Serialize,
    days: &[f64],
    gene: &impl Fn(&str) -> f64,
    solve: impl FnOnce(&dyn Fn(&str) -> f64, &mut Vec<(f64, S)>) -> T,
) -> T {
    let inputs = serde_json::to_vec(&inputs).expect("validated organ boundaries");
    recent.with(|cache| {
        let mut items = cache.borrow_mut();
        if let Some(hit) = items.iter_mut().find(|item| {
            item.inputs == inputs &&
            item.genes.iter().all(|(id, value)| gene(id).to_bits() == *value)
        }) {
            // Exact grid prefix only. A previous observation between two
            // milestones must not change the integration step partition.
            let keep = hit.knots.iter().zip(&days[1..])
                .take_while(|((time, _), day)| time.to_bits() == day.to_bits()).count();
            hit.knots.truncate(keep);
            return solve(gene, &mut hit.knots);
        }
        // All gene reads are pre-integration modifiers, independent of time.
        let reads = std::cell::RefCell::new(Vec::new());
        let mut knots = Vec::with_capacity(days.len());
        let result = solve(&|id| {
            let v = gene(id);
            reads.borrow_mut().push((id.to_owned(), v.to_bits()));
            v
        }, &mut knots);
        if items.len() == 12 { items.pop_front(); }
        items.push_back(Integral { inputs, genes: reads.into_inner(), knots });
        result
    })
}

/// Cumulative exposure is a history, separate from the baseline intensity
/// used by the lung and vessel integrators. Repeating the baseline is not
/// another exposure. A higher recorded starting total supersedes that prefix.
#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct SmokingExposure {
    baseline: f64,
    active_us: u64,
}

impl SmokingExposure {
    fn total(self) -> f64 {
        self.baseline + self.active_us as f64 / 86_400_000_000. / 365.
    }

    fn advance(prev: Option<Self>, exp: &ExposuresInput, start: u64, dt: u64) -> Result<Self, String> {
        let baseline = exp.smoking_pack_years.min(150.);
        let mut prior = prev.unwrap_or(Self { baseline, active_us: 0 });
        if prior.active_us > start || !(0.0..=150.).contains(&prior.baseline) {
            return Err("invalid cumulative smoking exposure".into());
        }
        if baseline > prior.total() {
            prior = Self { baseline, active_us: 0 };
        }
        if exp.active_smoker {
            let active = exp.quit_day.map_or(dt, |d| dt.min((d * 86_400_000_000.).round() as u64));
            prior.active_us = prior.active_us.checked_add(active).ok_or("smoking exposure overflow")?;
        }
        Ok(prior)
    }
}

fn exposure_multiplier(years: f64, pm25_excess: f64) -> f64 {
    round3(1.0 + 1.85 * (years / 30.0).tanh() + 0.35 * (pm25_excess / 100.0).tanh())
}

#[derive(Clone)]
struct LungSimOutput {
    initial: LungState,
    json: Value,
    end_state: LungState,
    smoking_mutation_multiplier: f64,
    pm25_excess: f64,
}

fn simulate_lungs(
    exp: &ExposuresInput,
    days: &[f64],
    x: &impl Fn(&str) -> f64,
    pm25_series: Option<&environment_exposure::Pm25Series>,
    saved_state: Option<LungState>,
) -> LungSimOutput {
    if days.last().copied().unwrap_or(0.) < 30. || pm25_series.is_some() || saved_state.is_some() {
        return integrate_lungs(exp, days, x, None, pm25_series, saved_state, None);
    }
    thread_local! {
        static RECENT: Recent<LungState> = const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
    }
    reuse_integral(&RECENT, (exp, exp.protection, exp.prior_liver), days, x, |read, knots| {
        integrate_lungs(exp, days, &read, None, pm25_series, saved_state, Some(knots))
    })
}

fn integrate_lungs(
    exp: &ExposuresInput,
    days: &[f64],
    x: &impl Fn(&str) -> f64,
    mut grid: Option<&mut LifeGrid>,
    pm25_series: Option<&environment_exposure::Pm25Series>,
    saved_state: Option<LungState>,
    mut knots: Option<&mut Vec<(f64, LungState)>>,
) -> LungSimOutput {
    let py = exp.smoking_pack_years.clamp(0.0, 150.0);
    let max_day = days.last().copied().unwrap_or(0.0);
    let pm25_obs = pm25_series
        .map(|s| s.raw_at_day(max_day))
        .unwrap_or(exp.pm25_ug_m3)
        .clamp(0.0, 500.0);
    let pm25_max = pm25_series
        .map(|s| s.max_raw())
        .unwrap_or(exp.pm25_ug_m3)
        .clamp(0.0, 500.0);
    // WHO clean-air guideline ~5 ug/m3 (Brook 2010 PMID 20458016; Pope 2002 PMID 11879110)
    let pm25_intensity_for = |raw_p: f64| -> f64 {
        let ex = (raw_p.clamp(0.0, 500.0) - 5.0).max(0.0);
        0.65 * (ex / 100.0).tanh()
    };
    let pm25_excess = (pm25_obs - 5.0).max(0.0);
    let max_pm25_excess = (pm25_max - 5.0).max(0.0);
    let max_pm25_intensity = pm25_intensity_for(pm25_max);

    // Native gene modifiers from the 350-gene graph
    let mmp9_mult = (1.0 + 0.85 * x("MMP9").tanh()).clamp(0.20, 2.50);
    let timp1_mult = (1.0 + 0.85 * x("TIMP1").tanh()).clamp(0.20, 2.80);
    let protease_ratio = (mmp9_mult / timp1_mult).clamp(0.08, 6.0);
    let tgfb_mult = (1.0 + 0.65 * x("TGFB1").tanh()).clamp(0.30, 2.20);
    let infl_mult = (1.0 + 0.55 * (0.55 * x("IL6") + 0.45 * x("TNF")).tanh()).clamp(0.35, 2.20);

    // Pre-existing cumulative smoking damage at t = 0
    let mut st = LungState::healthy();
    let has_smoking_history = py > 0.0 || exp.active_smoker;
    if py > 0.0 {
        let py_frac = (py / 35.0).tanh();
        // Pre-existing irreversible emphysema modulated by host MMP9/TIMP1 balance
        st.alveolar_integrity =
            (1.0 - 0.30 * py_frac * protease_ratio.powf(0.45)).clamp(0.22, 1.0);
        st.airway_fibrosis = (0.24 * py_frac * tgfb_mult).clamp(0.0, 0.85);
        // If actively smoking at t = 0 (or quitting later at quit_day > 0), airway is actively inflamed
        let smoking_at_t0 = exp.active_smoker && exp.quit_day.map_or(true, |qd| qd > 0.0);
        if smoking_at_t0 {
            st.cilia_integrity = (1.0 - 0.46 * py_frac).clamp(0.20, 1.0);
            st.mucus_hyperplasia = (0.44 * py_frac * infl_mult.sqrt()).clamp(0.0, 0.92);
            st.macrophage_pigment_load = (0.56 * py_frac).clamp(0.0, 0.95);
            st.neutrophil_elastase = (0.34 * py_frac * infl_mult).clamp(0.0, 0.90);
        } else {
            // Already quit before t = 0: residual macrophage pigment + mild baseline airway change
            st.macrophage_pigment_load = (0.20 * py_frac).clamp(0.0, 0.60);
            st.cilia_integrity = (1.0 - 0.08 * py_frac).clamp(0.80, 1.0);
        }
    }

    if let Some(saved) = grid.as_ref().and_then(|g| g.memory.lung).or(saved_state) {
        st = saved;
    }
    let initial = st;
    let smoke_intensity_active = if exp.active_smoker {
        (0.58 + 0.42 * (py.max(10.0) / 30.0).min(1.5)).clamp(0.0, 1.25)
    } else {
        0.0
    };

    let insult_at = |t: f64, step_pm25_int: f64| -> f64 {
        let smoke_t = if exp.active_smoker && exp.quit_day.map_or(true, |qd| t < qd) {
            smoke_intensity_active
        } else {
            0.0
        };
        (smoke_t + step_pm25_int).clamp(0.0, 1.50)
    };

    let deriv_lung = |s: &LungState, t: f64, step_pm25_int: f64| -> LungState {
        let ins = insult_at(t, step_pm25_int);
        if !exp.protection.deficient() && ins <= 1e-9
            && (s.cilia_integrity - 1.0).abs() < 1e-9
            && s.mucus_hyperplasia < 1e-9
            && s.macrophage_pigment_load < 1e-9
            && s.neutrophil_elastase < 1e-9
        {
            return LungState {
                cilia_integrity: 0.0,
                mucus_hyperplasia: 0.0,
                macrophage_pigment_load: 0.0,
                neutrophil_elastase: 0.0,
                alveolar_integrity: 0.0,
                airway_fibrosis: 0.0,
            };
        }

        // Cilia shortening (context: Leopold 2009 PMID 20016779); illustrative ~60-90 d post-cessation recovery timescale
        let cilia_target = (1.0 - 0.62 * ins.tanh()).clamp(0.18, 1.0);
        let d_cilia = (if cilia_target < s.cilia_integrity {
            0.018
        } else {
            0.015
        }) * (cilia_target - s.cilia_integrity);

        // Goblet-cell / mucus hyperplasia (Hogg 2004 PMID 15215480); recovers post-cessation
        let mucus_target = (0.85 * (0.90 * ins * infl_mult).tanh()).clamp(0.0, 0.95);
        let d_mucus = 0.018 * (mucus_target - s.mucus_hyperplasia);

        // Pigmented alveolar macrophages (Barnes 2015 PMID 27189863); slow post-quit clearance
        let mac_target = (0.92 * (1.10 * ins).tanh()).clamp(0.0, 0.98);
        let d_mac = (if mac_target > s.macrophage_pigment_load {
            0.022
        } else {
            0.006
        }) * (mac_target - s.macrophage_pigment_load);

        // Neutrophil elastase influx (Barnes 2008 PMID 18274560); drops rapidly after quitting
        let neut_target = (0.88 * (0.95 * ins * infl_mult).tanh()).clamp(0.0, 0.95);
        let d_neut = (if neut_target > s.neutrophil_elastase {
            0.045
        } else {
            0.038
        }) * (neut_target - s.neutrophil_elastase);

        // Irreversible emphysematous alveolar wall destruction: STRICTLY <= 0.0!
        // Driven by neutrophil elastase + macrophage MMP9 exceeding TIMP1 antiprotease shield.
        let elastase_load = exp.protection.elastase(s.neutrophil_elastase) + 0.35 * s.macrophage_pigment_load;
        let antiprotease = 0.10 * timp1_mult;
        let net_proteolysis = (elastase_load * protease_ratio - antiprotease).max(0.0);
        let d_alveolar = if s.alveolar_integrity > 0.15 {
            -0.00048 * net_proteolysis * s.alveolar_integrity
        } else {
            0.0
        };

        // Small-airway wall fibrosis (slowly accumulates under chronic insult + TGFB1, minimal reversal)
        let fib_target = (0.72 * (0.85 * ins * tgfb_mult).tanh()).clamp(0.0, 0.85);
        let d_fib = if fib_target > s.airway_fibrosis {
            0.00055 * (fib_target - s.airway_fibrosis)
        } else {
            0.0
        };

        LungState {
            cilia_integrity: d_cilia,
            mucus_hyperplasia: d_mucus,
            macrophage_pigment_load: d_mac,
            neutrophil_elastase: d_neut,
            alveolar_integrity: d_alveolar,
            airway_fibrosis: d_fib,
        }
    };

    let add_lung = |a: &LungState, k: &LungState, h: f64| -> LungState {
        LungState {
            cilia_integrity: (a.cilia_integrity + h * k.cilia_integrity).clamp(0.10, 1.0),
            mucus_hyperplasia: (a.mucus_hyperplasia + h * k.mucus_hyperplasia).clamp(0.0, 1.0),
            macrophage_pigment_load: (a.macrophage_pigment_load + h * k.macrophage_pigment_load)
                .clamp(0.0, 1.0),
            neutrophil_elastase: (a.neutrophil_elastase + h * k.neutrophil_elastase)
                .clamp(0.0, 1.0),
            // Enforce irreversible monotonicity at every substep
            alveolar_integrity: (a.alveolar_integrity + h * k.alveolar_integrity.min(0.0))
                .clamp(0.15, a.alveolar_integrity),
            airway_fibrosis: (a.airway_fibrosis + h * k.airway_fibrosis.max(0.0))
                .clamp(a.airway_fibrosis, 0.90),
        }
    };

    let mut cilia_s = Vec::with_capacity(days.len());
    let mut mucus_s = Vec::with_capacity(days.len());
    let mut mac_s = Vec::with_capacity(days.len());
    let mut neut_s = Vec::with_capacity(days.len());
    let mut alv_s = Vec::with_capacity(days.len());
    let mut fib_s = Vec::with_capacity(days.len());
    let mut fev1_s = Vec::with_capacity(days.len());

    let mut push_pt = |s: &LungState| {
        cilia_s.push(round4(s.cilia_integrity));
        mucus_s.push(round4(s.mucus_hyperplasia));
        mac_s.push(round4(s.macrophage_pigment_load));
        neut_s.push(round4(s.neutrophil_elastase));
        alv_s.push(round4(s.alveolar_integrity));
        fib_s.push(round4(s.airway_fibrosis));
        fev1_s.push(round3(s.fev1_proxy_pct()));
    };

    let record = |trace: &mut LifeGrid, i: usize, st: &LungState| {
        trace.days[i].alveolar = 1.0 - st.alveolar_integrity;
    };
    if let Some(trace) = grid.as_deref_mut() {
        if days[0].fract() == 0.0 {
            record(trace, days[0] as usize, &st);
        }
    }
    push_pt(&st);
    if !exp.protection.deficient() && !has_smoking_history && max_pm25_intensity <= 1e-9 && st == LungState::healthy() {
        for _ in 1..days.len() {
            push_pt(&st);
        }
    } else {
        let mut t = days[0];
        let mut next_idx = 1usize;
        if let Some(prefix) = knots.as_deref() {
            for &(day, state) in prefix.iter() {
                t = day;
                st = state;
                push_pt(&st);
                next_idx += 1;
            }
        }
        let dt_max: f64 = 2.0;

        while t < max_day - 1e-6 && next_idx < days.len() {
            let mut target = days[next_idx];
            if let Some(qd) = exp.quit_day {
                if qd > t + 1e-6 && qd < target {
                    target = qd;
                }
            }
            if let Some(ser) = pm25_series {
                if let Some(k) = ser.next_knot_between(t, target) {
                    target = k;
                }
            }
            let target = if let Some(trace) = grid.as_ref() {
                if trace.offset.fract().abs() <= 1e-12 {
                    target.min(t.floor() + 1.0)
                } else {
                    let next_abs = (trace.offset + t + 1e-9).floor() + 1.0;
                    target.min((next_abs - trace.offset).max(t + 1e-6))
                }
            } else {
                target
            };
            let h = dt_max.min((target - t).max(1e-6));
            // Hold outgoing PM2.5 value through final k4 derivative evaluation before committing next interval!
            let step_pm25_int = match pm25_series {
                Some(ser) => pm25_intensity_for(ser.outgoing_on_step(t)),
                None => max_pm25_intensity,
            };
            let h = if let (Some(trace), Some(_)) = (grid.as_deref_mut(), pm25_series) {
                let drive = insult_at(t, step_pm25_int);
                pm_step(&mut trace.memory.pending_lung, trace.offset,
                    &mut t, h, &mut st, &[drive, infl_mult, protease_ratio, timp1_mult, tgfb_mult])
            } else { h };
            let k1 = deriv_lung(&st, t, step_pm25_int);
            let k2 = deriv_lung(&add_lung(&st, &k1, 0.5 * h), t + 0.5 * h, step_pm25_int);
            let k3 = deriv_lung(&add_lung(&st, &k2, 0.5 * h), t + 0.5 * h, step_pm25_int);
            let k4 = deriv_lung(&add_lung(&st, &k3, h), t + h, step_pm25_int);
            let avg = LungState {
                cilia_integrity: (k1.cilia_integrity
                    + 2.0 * k2.cilia_integrity
                    + 2.0 * k3.cilia_integrity
                    + k4.cilia_integrity)
                    / 6.0,
                mucus_hyperplasia: (k1.mucus_hyperplasia
                    + 2.0 * k2.mucus_hyperplasia
                    + 2.0 * k3.mucus_hyperplasia
                    + k4.mucus_hyperplasia)
                    / 6.0,
                macrophage_pigment_load: (k1.macrophage_pigment_load
                    + 2.0 * k2.macrophage_pigment_load
                    + 2.0 * k3.macrophage_pigment_load
                    + k4.macrophage_pigment_load)
                    / 6.0,
                neutrophil_elastase: (k1.neutrophil_elastase
                    + 2.0 * k2.neutrophil_elastase
                    + 2.0 * k3.neutrophil_elastase
                    + k4.neutrophil_elastase)
                    / 6.0,
                alveolar_integrity: (k1.alveolar_integrity
                    + 2.0 * k2.alveolar_integrity
                    + 2.0 * k3.alveolar_integrity
                    + k4.alveolar_integrity)
                    / 6.0,
                airway_fibrosis: (k1.airway_fibrosis
                    + 2.0 * k2.airway_fibrosis
                    + 2.0 * k3.airway_fibrosis
                    + k4.airway_fibrosis)
                    / 6.0,
            };
            st = add_lung(&st, &avg, h);
            t += h;
            if let Some(path) = knots.as_deref_mut() {
                if t == days[next_idx] && path.len() + 1 == next_idx {
                    path.push((t, st));
                }
            }
            if let Some(trace) = grid.as_deref_mut() {
                if trace.offset.fract().abs() <= 1e-12 {
                    if (t - t.round()).abs() < 1e-8 {
                        record(trace, t.round() as usize, &st);
                    }
                } else {
                    let abs_t = trace.offset + t;
                    if (abs_t - abs_t.round()).abs() < 1e-8 {
                        let idx = (t.ceil() as usize).min(trace.days.len().saturating_sub(1));
                        record(trace, idx, &st);
                    }
                }
            }
            while next_idx < days.len() && t + 1e-6 >= days[next_idx] {
                push_pt(&st);
                next_idx += 1;
            }
        }
        // A sub-step prescription boundary still owns an observation.
        if t >= max_day - 1e-6 {
            for _ in next_idx..days.len() {
                push_pt(&st);
            }
        }
    }

    // Cumulative somatic mutation multiplier (Alexandrov et al. 2016 Science PMID 27811275)
    let active_days = if exp.active_smoker {
        exp.quit_day.map_or(max_day, |qd| qd.min(max_day))
    } else {
        0.0
    };
    let eff_pack_years = py + active_days / 365.0;
    let smoking_mutation_multiplier = if has_smoking_history || max_pm25_excess > 0.0 {
        exposure_multiplier(eff_pack_years, pm25_excess)
    } else {
        1.0
    };
    let pulmonary_inflammation_index =
        round4((0.55 * st.neutrophil_elastase + 0.45 * st.macrophage_pigment_load).clamp(0.0, 1.0));

    let json = json!({
        "exposures": {
            "smoking_pack_years": round3(py),
            "effective_pack_years": round3(eff_pack_years),
            "active_smoker": exp.active_smoker,
            "quit_day": exp.quit_day,
            "pm25_ug_m3": round3(pm25_obs),
        },
        "series": {
            "cilia_integrity": cilia_s,
            "mucus_hyperplasia": mucus_s,
            "macrophage_pigment_load": mac_s,
            "neutrophil_elastase": neut_s,
            "alveolar_integrity": alv_s,
            "airway_fibrosis": fib_s,
            "fev1_proxy_pct": fev1_s,
        },
        "current": {
            "cilia_integrity": round4(st.cilia_integrity),
            "mucus_hyperplasia": round4(st.mucus_hyperplasia),
            "macrophage_pigment_load": round4(st.macrophage_pigment_load),
            "neutrophil_elastase": round4(st.neutrophil_elastase),
            "alveolar_integrity": round4(st.alveolar_integrity),
            "alveolar_destruction": round4((1.0 - st.alveolar_integrity).clamp(0.0, 1.0)),
            "airway_fibrosis": round4(st.airway_fibrosis),
            "fev1_proxy_pct": round3(st.fev1_proxy_pct()),
            "pulmonary_inflammation_index": pulmonary_inflammation_index,
            "smoking_mutation_multiplier": smoking_mutation_multiplier,
            "protease_antiprotease_ratio": round3(protease_ratio),
        },
        "pmids": LUNG_PMIDS,
        "role": "illustrative_mechanistic_living_body_model",
    });

    if let Some(trace) = grid {
        trace.memory.lung = Some(st);
    }
    LungSimOutput {
        initial,
        json,
        end_state: st,
        smoking_mutation_multiplier,
        pm25_excess,
    }
}

// ============================================================================
// 2. MYOCARDIAL INFARCTION (MI) & RECURRENT MI CELLULAR REMODELING SOLVER
// ============================================================================

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct HeartState {
    territory_viable: [f64; 3], // remaining viable myocardial fraction of LV per territory (sums to 1.0 healthy)
    territory_scar: [f64; 3],   // replacement collagen scar per territory
    necrotic_debris: f64,
    necrotic_cumulative_loss: f64,
    acute_neutrophils: f64,
    m1_macrophages: f64,
    m2_macrophages: f64,
    cardiac_myofibroblasts: f64,
    replacement_scar: f64, // Permanent scar replacing dead myocytes (NEVER decreases!)
    remote_fibrosis: f64,  // Wall-stress-driven reactive interstitial fibrosis (attenuated by ACEi/BB/MRA)
    border_zone_hypertrophy: f64,
    ventricular_dilation_index: f64,
}

impl HeartState {
    fn healthy() -> Self {
        Self {
            territory_viable: TERRITORY_SHARES,
            territory_scar: [0.0; 3],
            necrotic_debris: 0.0,
            necrotic_cumulative_loss: 0.0,
            acute_neutrophils: 0.0,
            m1_macrophages: 0.0,
            m2_macrophages: 0.0,
            cardiac_myofibroblasts: 0.0,
            replacement_scar: 0.0,
            remote_fibrosis: 0.0,
            border_zone_hypertrophy: 0.0,
            ventricular_dilation_index: 0.0,
        }
    }

    fn viable_myocyte_fraction(&self) -> f64 {
        (self.territory_viable[0] + self.territory_viable[1] + self.territory_viable[2])
            .clamp(0.05, 1.0)
    }

    fn total_scar_fraction(&self) -> f64 {
        (self.replacement_scar + self.remote_fibrosis).clamp(0.0, 0.92)
    }

    fn acute_phase(&self) -> bool {
        self.necrotic_debris > 0.005 || self.acute_neutrophils > 0.01
    }

    fn lvef_proxy_pct(&self) -> f64 {
        (60.0 * self.viable_myocyte_fraction()
            - 10.0 * self.necrotic_debris
            - 16.0 * self.ventricular_dilation_index)
            .clamp(12.0, 60.0)
    }
}

#[derive(Clone)]
struct HeartSimOutput {
    json: Value,
    end_state: HeartState,
    pump_lv: Vec<f64>,
    dominant_territory: String,
    active_occlusion_territory: Option<String>,
}

fn simulate_heart(
    events: &[ValidatedMiEvent],
    days: &[f64],
    all_drug_ids: &[&str],
    extra_cardiac_load: f64,
    x: &impl Fn(&str) -> f64,
    saved_state: Option<HeartState>,
) -> HeartSimOutput {
    if days.last().copied().unwrap_or(0.) < 30. || saved_state.is_some() {
        return integrate_heart(events, days, all_drug_ids, extra_cardiac_load, x, None, saved_state, None);
    }
    thread_local! {
        static RECENT: Recent<HeartState> = const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
    }
    reuse_integral(&RECENT, (events, all_drug_ids, extra_cardiac_load), days, x, |read, knots| {
        integrate_heart(events, days, all_drug_ids, extra_cardiac_load, &read, None, saved_state, Some(knots))
    })
}

/// No infarct: only two linear relaxations and their scalar forced response
/// remain. The exponential of a constant coefficient on the existing RK4
/// mesh is its fourth-order stability polynomial. Use the same stage values
/// for the nonlinear remote-scar contribution to dilation.
#[derive(Clone, Copy)]
struct WallLoad {
    fibrosis: f64,
    hypertrophy: f64,
    stress: f64,
    remodel: f64,
}
impl WallLoad {
    fn new(load: f64, fib_drive: f64, attenuation: f64) -> Self {
        Self {
            fibrosis: (0.14 * load * fib_drive * (1. - attenuation)).min(0.25),
            hypertrophy: (0.35 * load * (1. - 0.45 * attenuation)).min(0.85),
            stress: 0.48 * load,
            remodel: 1. - 0.55 * attenuation,
        }
    }
    #[inline]
    fn advance(self, state: &mut HeartState, h: f64) {
        let relaxation = |rate: f64| {
            let x = rate * h;
            x * (1. - x * (0.5 - x * (1. / 6. - x / 24.)))
        };
        let f = state.remote_fibrosis;
        let gap = (self.fibrosis - f).max(0.);
        let z = 0.015 * h;
        let mid = f + 0.5 * z * gap;
        let mid2 = f + 0.5 * z * gap * (1. - 0.5 * z);
        let end = f + z * gap * (1. - 0.5 * z * (1. - 0.5 * z));
        let target = |scar: f64| {
            let load = if scar > 0. { 1.50 * scar.powf(1.22) } else { 0. };
            ((load + self.stress) * self.remodel).min(1.)
        };
        let d = state.ventricular_dilation_index;
        let u = 0.018 * h;
        let k1 = target(f) - d;
        let k2 = target(mid) - (d + u * 0.5 * k1);
        let k3 = target(mid2) - (d + u * 0.5 * k2);
        let k4 = target(end) - (d + u * k3);
        state.ventricular_dilation_index += u * (k1 + 2. * (k2+k3) + k4) / 6.;
        state.remote_fibrosis += gap * relaxation(0.015);
        state.border_zone_hypertrophy += (self.hypertrophy-state.border_zone_hypertrophy)*relaxation(0.022);
    }
}

// Four protocol-independent basis coefficients, never patient or request
// data. In an uninjured heart F(t)=F_target*f(t), hence F^1.22 scales as
// F_target^1.22. Dilation is the sum of this forcing and the direct load.
// The clipping ceiling cannot activate here: 1.5*0.25^1.22 + 0.48 < 1.
// Generate the unit responses once from the published solver grid, with
// identical fractional stages and monotone convention to the RK4 fallback.
fn wall_basis() -> &'static [(f64, [f64; 4])] {
    static BASIS: std::sync::OnceLock<Vec<(f64, [f64; 4])>> = std::sync::OnceLock::new();
    BASIS.get_or_init(|| {
        let nonlinear = WallLoad { fibrosis: 1., hypertrophy: 1., stress: 0., remodel: 1. / 1.50 };
        let direct = WallLoad { fibrosis: 0., hypertrophy: 0., stress: 1., remodel: 1. };
        let mut a = HeartState::healthy();
        let mut b = HeartState::healthy();
        let mut t = 0.;
        build_time_grid(3650., &[], &[], None, None).into_iter().map(|target| {
            while t < target {
                let h = (target - t).min(4.);
                nonlinear.advance(&mut a, h);
                direct.advance(&mut b, h);
                t += h;
            }
            (target, [a.remote_fibrosis, a.border_zone_hypertrophy,
                a.ventricular_dilation_index, b.ventricular_dilation_index])
        }).collect()
    })
}

fn integrate_heart(
    events: &[ValidatedMiEvent],
    days: &[f64],
    all_drug_ids: &[&str],
    extra_cardiac_load: f64,
    x: &impl Fn(&str) -> f64,
    grid: Option<&mut LifeGrid>,
    saved_state: Option<HeartState>,
    knots: Option<&mut Vec<(f64, HeartState)>>,
) -> HeartSimOutput {
    integrate_heart_course(events, days, all_drug_ids, extra_cardiac_load, x, grid, saved_state, knots, None)
}

fn heart_step_days(st: &HeartState) -> f64 {
    if st.necrotic_debris > 0.002 || st.acute_neutrophils > 0.005 { 0.25 } else { 4.0 }
}

fn renal_wall_load(gfr: f64) -> f64 {
    0.45 * ((65.0 - gfr).max(0.0) / 50.0).clamp(0.0, 1.0)
}

fn integrate_heart_course(
    events: &[ValidatedMiEvent],
    days: &[f64],
    all_drug_ids: &[&str],
    extra_cardiac_load: f64,
    x: &impl Fn(&str) -> f64,
    grid: Option<&mut LifeGrid>,
    saved_state: Option<HeartState>,
    knots: Option<&mut Vec<(f64, HeartState)>>,
    wall_course: Option<&mut renal_history::WallPath<'_, '_>>,
) -> HeartSimOutput {
    heart_with_mi_course(events, days, all_drug_ids, extra_cardiac_load, x, grid,
        saved_state, knots, wall_course, None, None)
}

#[allow(clippy::too_many_arguments)]
fn heart_with_mi_course(
    events: &[ValidatedMiEvent],
    days: &[f64],
    all_drug_ids: &[&str],
    extra_cardiac_load: f64,
    x: &impl Fn(&str) -> f64,
    mut grid: Option<&mut LifeGrid>,
    saved_state: Option<HeartState>,
    mut knots: Option<&mut Vec<(f64, HeartState)>>,
    wall_course: Option<&mut renal_history::WallPath<'_, '_>>,
    mi_course: Option<&mut mi_history::Course<'_>>,
    comparator: Option<(u64, &renal_history::Schedule)>,
) -> HeartSimOutput {
    let remodel_attenuation = renal_history::wall_block(all_drug_ids);

    // Native gene modulation of cardiac fibroblast & ECM collagen/LOX kinetics
    let fib_drive = (1.0
        + 0.45
            * (0.40 * x("TGFB1") + 0.30 * x("ACTA2") + 0.30 * x("CCN2")).tanh())
    .clamp(0.45, 1.85);
    let col_lox_drive = (1.0
        + 0.40
            * (0.40 * x("COL1A1") + 0.30 * x("COL3A1") + 0.30 * x("LOX")).tanh())
    .clamp(0.50, 1.80);

    let mut st = HeartState::healthy();
    if let Some(saved) = grid.as_ref().and_then(|g| g.memory.heart).or(saved_state) {
        st = saved;
    }
    let mut fired = vec![false; events.len()];
    let mut event_summaries: Vec<Value> = Vec::new();
    let mut last_territory: Option<&'static str> = None;

    let mut apply_mi_events_at = |t_now: f64, s: &mut HeartState| {
        for (i, ev) in events.iter().enumerate() {
            if !fired[i] && ev.day <= t_now {
                fired[i] = true;
                // Reimer-Jennings wavefront salvage curve (PMID 912839):
                // 1h PCI -> ~27% of territory at risk necroses (~73% salvaged);
                // 12h delayed/unreperfused -> ~98% transmural necrosis.
                let wavefront_necrosis =
                    (1.0 - (-ev.reperfusion_delay_hours / 3.2).exp()).clamp(0.05, 0.98);
                // Prior scar elevates ventricular wall stress -> recurrent MI compounds injury
                let recurrent_stress_mult = 1.0 + 0.25 * s.total_scar_fraction();
                let avail = s.territory_viable[ev.territory_idx];
                let raw_kill =
                    avail * ev.occlusion_fraction * wavefront_necrosis * recurrent_stress_mult;
                let delta_necrosis = raw_kill.min((avail - 0.015).max(0.0)).max(0.0);

                s.territory_viable[ev.territory_idx] -= delta_necrosis;
                s.necrotic_debris += delta_necrosis;
                s.necrotic_cumulative_loss += delta_necrosis;
                last_territory = Some(ev.territory_name);

                event_summaries.push(json!({
                    "event_index": event_summaries.len() + 1,
                    "day": ev.day,
                    "territory": ev.territory_name,
                    "occlusion_fraction": round3(ev.occlusion_fraction),
                    "reperfusion_delay_hours": round3(ev.reperfusion_delay_hours),
                    "wavefront_necrosis_fraction": round4(wavefront_necrosis),
                    "salvaged_territory_fraction": round4((1.0 - wavefront_necrosis).clamp(0.0, 1.0)),
                    "acute_lv_myocyte_loss": round4(delta_necrosis),
                    "is_recurrent": event_summaries.len() >= 1,
                }));
            }
        }
    };

    let extra_load = extra_cardiac_load.clamp(0.0, 1.0);
    let deriv_heart = |s: &HeartState, extra_load: f64, remodel_attenuation: f64| -> (f64, f64, f64, f64, f64, f64, f64, f64, f64) {
        if s.necrotic_cumulative_loss <= 1e-9
            && s.necrotic_debris <= 1e-9
            && extra_load <= 1e-9
        {
            return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        }
        // Phase 1: Acute neutrophil burst (peaks days 1-3, clears days 5-10)
        let d_neut = 1.65 * s.necrotic_debris - 0.58 * s.acute_neutrophils;
        // Phase 2: M1 pro-inflammatory -> M2 reparative macrophage transition (peaks days 3-10)
        let d_m1 = 0.65 * s.necrotic_debris + 0.28 * s.acute_neutrophils - 0.34 * s.m1_macrophages;
        let d_m2 = 0.28 * s.m1_macrophages - 0.14 * s.m2_macrophages;
        // Phagocytic clearance of necrotic cardiomyocyte debris
        let d_nec = -(0.14 + 0.65 * s.m1_macrophages + 0.40 * s.m2_macrophages) * s.necrotic_debris;
        // Phase 3: Native cardiac myofibroblast activation (ACTA2/TGFB1, peaks days 7-21)
        let scar_deficit = (s.necrotic_cumulative_loss - s.replacement_scar).max(0.0);
        let d_myofib =
            0.35 * (s.m2_macrophages + 0.70 * scar_deficit) * fib_drive - 0.09 * s.cardiac_myofibroblasts;
        // Permanent replacement collagen scar maturation (stabilizes ~days 60-90; NEVER reverts!)
        let d_rep_scar =
            0.16 * (0.18 + s.cardiac_myofibroblasts) * scar_deficit * (0.85 + 0.25 * col_lox_drive);
        // Wall-stress-driven remote interstitial fibrosis (MI wall stress + optional CRS Type 4 / RV strain)
        let remote_target = ((0.32
            * s.necrotic_cumulative_loss
            * (1.0 + 0.90 * s.necrotic_cumulative_loss)
            + 0.14 * extra_load)
            * fib_drive
            * (1.0 - remodel_attenuation))
            .clamp(0.0, 0.25);
        let d_rem_fib = 0.015 * (remote_target - s.remote_fibrosis).max(0.0);
        // Border-zone / pressure-overload compensatory hypertrophy
        let hyp_target = ((1.20 * s.necrotic_cumulative_loss + 0.35 * extra_load)
            * (1.0 - 0.45 * remodel_attenuation))
            .clamp(0.0, 0.85);
        let d_hyp = 0.022 * (hyp_target - s.border_zone_hypertrophy);
        // Eccentric ventricular dilation (Pfeffer & Braunwald 1990 PMID 2138525; Ronco 2008 PMID 19007588)
        let scar_tot = s.total_scar_fraction();
        let scar_load = if scar_tot > 0. { 1.50 * scar_tot.powf(1.22) } else { 0. };
        let dil_target = ((scar_load + 0.48 * extra_load)
            * (1.0 - 0.55 * remodel_attenuation))
            .clamp(0.0, 1.0);
        let d_dil = 0.018 * (dil_target - s.ventricular_dilation_index);

        (
            d_nec, d_neut, d_m1, d_m2, d_myofib, d_rep_scar, d_rem_fib, d_hyp, d_dil,
        )
    };

    let apply_heart_delta = |s: &HeartState,
                             k: (f64, f64, f64, f64, f64, f64, f64, f64, f64),
                             h: f64|
     -> HeartState {
        let mut out = *s;
        out.necrotic_debris = (s.necrotic_debris + h * k.0).clamp(0.0, 1.0);
        out.acute_neutrophils = (s.acute_neutrophils + h * k.1).clamp(0.0, 1.5);
        out.m1_macrophages = (s.m1_macrophages + h * k.2).clamp(0.0, 1.5);
        out.m2_macrophages = (s.m2_macrophages + h * k.3).clamp(0.0, 1.5);
        out.cardiac_myofibroblasts = (s.cardiac_myofibroblasts + h * k.4).clamp(0.0, 1.5);
        // Permanent replacement scar is strictly monotonic non-decreasing up to cumulative necrosis!
        let new_rep = (s.replacement_scar + h * k.5.max(0.0))
            .clamp(s.replacement_scar, s.necrotic_cumulative_loss);
        let delta_rep = new_rep - s.replacement_scar;
        out.replacement_scar = new_rep;
        if delta_rep > 0.0 {
            let mut deficits = [0.0; 3];
            let mut sum_def = 0.0;
            for i in 0..3 {
                let lost = (TERRITORY_SHARES[i] - s.territory_viable[i]).max(0.0);
                deficits[i] = (lost - s.territory_scar[i]).max(0.0);
                sum_def += deficits[i];
            }
            if sum_def > 1e-12 {
                for i in 0..3 {
                    out.territory_scar[i] += delta_rep * (deficits[i] / sum_def);
                }
            }
        }
        out.remote_fibrosis = (s.remote_fibrosis + h * k.6.max(0.0)).clamp(s.remote_fibrosis, 0.25);
        out.border_zone_hypertrophy = (s.border_zone_hypertrophy + h * k.7).clamp(0.0, 1.0);
        out.ventricular_dilation_index = (s.ventricular_dilation_index + h * k.8).clamp(0.0, 1.0);
        out
    };

    let rk = |st: &HeartState, h: f64, load: f64, attenuation: f64| {
        let k1 = deriv_heart(st, load, attenuation);
        let k2 = deriv_heart(&apply_heart_delta(st, k1, 0.5 * h), load, attenuation);
        let k3 = deriv_heart(&apply_heart_delta(st, k2, 0.5 * h), load, attenuation);
        let k4 = deriv_heart(&apply_heart_delta(st, k3, h), load, attenuation);
        let avg = (
            (k1.0 + 2.0 * k2.0 + 2.0 * k3.0 + k4.0) / 6.0,
            (k1.1 + 2.0 * k2.1 + 2.0 * k3.1 + k4.1) / 6.0,
            (k1.2 + 2.0 * k2.2 + 2.0 * k3.2 + k4.2) / 6.0,
            (k1.3 + 2.0 * k2.3 + 2.0 * k3.3 + k4.3) / 6.0,
            (k1.4 + 2.0 * k2.4 + 2.0 * k3.4 + k4.4) / 6.0,
            (k1.5 + 2.0 * k2.5 + 2.0 * k3.5 + k4.5) / 6.0,
            (k1.6 + 2.0 * k2.6 + 2.0 * k3.6 + k4.6) / 6.0,
            (k1.7 + 2.0 * k2.7 + 2.0 * k3.7 + k4.7) / 6.0,
            (k1.8 + 2.0 * k2.8 + 2.0 * k3.8 + k4.8) / 6.0,
        );
        apply_heart_delta(st, avg, h)
    };

    let mut viable_s = Vec::with_capacity(days.len());
    let mut nec_s = Vec::with_capacity(days.len());
    let mut neut_s = Vec::with_capacity(days.len());
    let mut m1_s = Vec::with_capacity(days.len());
    let mut m2_s = Vec::with_capacity(days.len());
    let mut myofib_s = Vec::with_capacity(days.len());
    let mut scar_s = Vec::with_capacity(days.len());
    let mut hyp_s = Vec::with_capacity(days.len());
    let mut dil_s = Vec::with_capacity(days.len());
    let mut lvef_s = Vec::with_capacity(days.len());

    let record_pump = !events.is_empty() || st.necrotic_cumulative_loss > 0.;
    let mut pump_lv = Vec::new();
    let mut push_pt = |s: &HeartState| {
        if record_pump { pump_lv.push(s.lvef_proxy_pct()); }
        viable_s.push(round4(s.viable_myocyte_fraction()));
        nec_s.push(round4(s.necrotic_debris));
        neut_s.push(round4(s.acute_neutrophils));
        m1_s.push(round4(s.m1_macrophages));
        m2_s.push(round4(s.m2_macrophages));
        myofib_s.push(round4(s.cardiac_myofibroblasts));
        scar_s.push(round4(s.total_scar_fraction()));
        hyp_s.push(round4(s.border_zone_hypertrophy));
        dil_s.push(round4(s.ventricular_dilation_index));
        lvef_s.push(round3(s.lvef_proxy_pct()));
    };

    apply_mi_events_at(days[0], &mut st);
    let record = |trace: &mut LifeGrid, i: usize, st: &HeartState| {
        trace.days[i].lv = st.total_scar_fraction();
    };
    if let Some(trace) = grid.as_deref_mut() {
        if days[0].fract() == 0.0 {
            record(trace, days[0] as usize, &st);
        }
    }
    push_pt(&st);

    let max_day = days.last().copied().unwrap_or(0.0);
    if let Some(course) = mi_course {
        st = course.advance(st, days, all_drug_ids, x, fib_drive, remodel_attenuation,
            rk, &mut apply_mi_events_at, &mut push_pt);
    } else if let Some(path) = wall_course {
        st = path.advance(st, days, fib_drive, remodel_attenuation, &mut push_pt);
    } else if events.is_empty() && extra_load <= 1e-9
        && st == HeartState::healthy()
    {
        for _ in 1..days.len() {
            push_pt(&st);
        }
    } else {
        let mut t = days[0];
        let mut next_idx = 1usize;
        if let Some(prefix) = knots.as_deref() {
            for &(day, state) in prefix.iter() {
                t = day;
                st = state;
                apply_mi_events_at(t, &mut st);
                push_pt(&st);
                next_idx += 1;
            }
        }

        let wall = (events.is_empty() && extra_load > 1e-9
            && st.necrotic_cumulative_loss == 0. && st.necrotic_debris == 0.
            && st.replacement_scar == 0. && st.acute_neutrophils == 0.
            && st.m1_macrophages == 0. && st.m2_macrophages == 0.
            && st.cardiac_myofibroblasts == 0.)
            .then(|| WallLoad::new(extra_load, fib_drive, remodel_attenuation));
        // Exact separability requires the zero initial state and the
        // same knot partition. After any extra knot use the scalar stages.
        if let Some(load) = wall.filter(|_| saved_state.is_none() && grid.is_none() && next_idx == 1) {
            let basis = wall_basis();
            let scar = if load.fibrosis > 0. { 1.50 * load.fibrosis.powf(1.22) } else { 0. };
            while next_idx < days.len() && next_idx < basis.len() &&
                days[next_idx] == basis[next_idx].0 && days[next_idx-1] == basis[next_idx-1].0 {
                let (day, [f, h, indirect, direct]) = basis[next_idx];
                st.remote_fibrosis = load.fibrosis * f;
                st.border_zone_hypertrophy = load.hypertrophy * h;
                st.ventricular_dilation_index = load.remodel * (scar * indirect + load.stress * direct);
                t = day;
                if let Some(path) = knots.as_deref_mut() { path.push((t,st)); }
                push_pt(&st);
                next_idx += 1;
            }
        }
        while t < max_day && next_idx < days.len() {
            let mut target = days[next_idx];
            for ev in events {
                if ev.day > t && ev.day < target {
                    target = ev.day;
                }
            }
            // Fine substep (0.25 d) during acute post-MI cascade, 4.0 d chronically (RK4 error < 1e-6)
            let mut attenuation = remodel_attenuation;
            if let Some((origin, clock)) = comparator {
                let now = origin + (t * 86_400_000_000.).round() as u64;
                attenuation = clock.wall_at(now);
                if let Some(edge) = clock.next_change(now) {
                    target = target.min((edge - origin) as f64 / 86_400_000_000.);
                }
            }
            let dt_cap = heart_step_days(&st);
            let target = if grid.is_some() { target.min(t.floor() + 1.0) } else { target };
            let h = dt_cap.min(target - t);

            if let Some(load) = wall {
                load.advance(&mut st, h);
            } else {
                st = rk(&st, h, extra_load, attenuation);
            }
            t = if h == target - t { target } else { t + h };
            if let Some(path) = knots.as_deref_mut() {
                if t == days[next_idx] && path.len() + 1 == next_idx {
                    path.push((t, st));
                }
            }
            apply_mi_events_at(t, &mut st);
            if let Some(trace) = grid.as_deref_mut() {
                if (t - t.round()).abs() < 1e-8 {
                    record(trace, t.round() as usize, &st);
                }
            }
            while next_idx < days.len() && t >= days[next_idx] {
                push_pt(&st);
                next_idx += 1;
            }
        }
    }

    // Determine dominant affected territory (highest regional scar)
    let mut dom_idx = 0usize;
    let mut dom_scar = -1.0_f64;
    for i in 0..3 {
        if st.territory_scar[i] > dom_scar {
            dom_scar = st.territory_scar[i];
            dom_idx = i;
        }
    }
    let dominant_territory = if st.necrotic_cumulative_loss > 0.0 {
        last_territory.unwrap_or(TERRITORY_NAMES[dom_idx]).to_owned()
    } else {
        "none".to_owned()
    };
    let active_occlusion_territory = if st.acute_phase() {
        last_territory.map(|s| s.to_owned())
    } else {
        None
    };

    let territories_json = json!({
        "lad_anterior": {
            "mass_share": TERRITORY_SHARES[0],
            "viable_fraction": round4(st.territory_viable[0]),
            "scar_fraction": round4(st.territory_scar[0]),
            "regional_scar_pct": round3((st.territory_scar[0] / TERRITORY_SHARES[0] * 100.0).clamp(0.0, 100.0)),
        },
        "lcx_lateral": {
            "mass_share": TERRITORY_SHARES[1],
            "viable_fraction": round4(st.territory_viable[1]),
            "scar_fraction": round4(st.territory_scar[1]),
            "regional_scar_pct": round3((st.territory_scar[1] / TERRITORY_SHARES[1] * 100.0).clamp(0.0, 100.0)),
        },
        "rca_inferior": {
            "mass_share": TERRITORY_SHARES[2],
            "viable_fraction": round4(st.territory_viable[2]),
            "scar_fraction": round4(st.territory_scar[2]),
            "regional_scar_pct": round3((st.territory_scar[2] / TERRITORY_SHARES[2] * 100.0).clamp(0.0, 100.0)),
        }
    });

    let json = json!({
        "mi_event_count": event_summaries.len(),
        "recurrent_mi": event_summaries.len() >= 2,
        "events": event_summaries,
        "cardioprotective_remodeling_attenuation": round3(remodel_attenuation),
        "territories": territories_json,
        "series": {
            "viable_myocyte_fraction": viable_s,
            "necrotic_debris": nec_s,
            "acute_neutrophils": neut_s,
            "m1_macrophages": m1_s,
            "m2_macrophages": m2_s,
            "cardiac_myofibroblasts": myofib_s,
            "scar_fraction": scar_s,
            "border_zone_hypertrophy": hyp_s,
            "ventricular_dilation_index": dil_s,
            "lvef_proxy_pct": lvef_s,
        },
        "current": {
            "viable_myocyte_fraction": round4(st.viable_myocyte_fraction()),
            "necrotic_debris": round4(st.necrotic_debris),
            "acute_neutrophils": round4(st.acute_neutrophils),
            "m1_macrophages": round4(st.m1_macrophages),
            "m2_macrophages": round4(st.m2_macrophages),
            "cardiac_myofibroblasts": round4(st.cardiac_myofibroblasts),
            "replacement_scar_fraction": round4(st.replacement_scar),
            "remote_fibrosis_fraction": round4(st.remote_fibrosis),
            "scar_fraction": round4(st.total_scar_fraction()),
            "border_zone_hypertrophy": round4(st.border_zone_hypertrophy),
            "ventricular_dilation_index": round4(st.ventricular_dilation_index),
            "lvef_proxy_pct": round3(st.lvef_proxy_pct()),
            "dominant_territory": dominant_territory,
        },
        "pmids": HEART_MI_PMIDS,
        "role": "illustrative_mechanistic_living_body_model",
    });

    if let Some(trace) = grid {
        trace.memory.heart = Some(st);
    }
    HeartSimOutput {
        json,
        pump_lv,
        end_state: st,
        dominant_territory,
        active_occlusion_territory,
    }
}

// ============================================================================
// 2B. LIVER FIBROSIS / CIRRHOSIS (ALCOHOL & MASLD) STELLATE-CELL REMODELING
// ============================================================================

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct LiverState {
    steatosis_fraction: f64,
    stellate_caf_activation: f64,
    reversible_fibrosis: f64,         // Early F1-F2 collagen, MMP9/TIMP1-resolvable after cessation
    irreversible_cirrhosis_scar: f64, // LOX-crosslinked F3-F4 bridging scar (strictly non-decreasing!)
}

impl LiverState {
    fn healthy() -> Self {
        Self {
            steatosis_fraction: 0.0,
            stellate_caf_activation: 0.0,
            reversible_fibrosis: 0.0,
            irreversible_cirrhosis_scar: 0.0,
        }
    }

    fn total_fibrosis_scar(&self) -> f64 {
        (self.reversible_fibrosis + self.irreversible_cirrhosis_scar).clamp(0.0, 1.0)
    }

    fn fibrosis_stage_numeric(&self) -> f64 {
        (4.0 * self.total_fibrosis_scar().powf(0.85)).clamp(0.0, 4.0)
    }

    fn fibrosis_stage_label(&self) -> &'static str {
        let f = self.total_fibrosis_scar();
        if f < 0.08 {
            "F0"
        } else if f < 0.25 {
            "F1"
        } else if f < 0.48 {
            "F2"
        } else if f < 0.70 {
            "F3"
        } else {
            "F4"
        }
    }

    fn sinusoid_capillarization(&self) -> f64 {
        (0.85 * self.total_fibrosis_scar() + 0.15 * self.stellate_caf_activation).clamp(0.0, 1.0)
    }

    fn portal_hypertension_index(&self) -> f64 {
        (1.15 * self.total_fibrosis_scar().powf(1.35)).clamp(0.0, 1.0)
    }
}

#[derive(Clone)]
struct LiverSimOutput {
    json: Value,
    end_state: LiverState,
    window: Option<liver_history::Window>,
    // Unrounded structural openings for earlier drug administrations.
    pk_scar: Vec<(u64, f64)>,
}

fn simulate_liver(
    exp: &ExposuresInput,
    days: &[f64],
    all_drug_ids: &[&str],
    portal_lps_fold: f64,
    x: &impl Fn(&str) -> f64,
    saved_state: Option<LiverState>,
    course: Option<&liver_history::Course>,
) -> LiverSimOutput {
    // A terminal drug list cannot key a dated trajectory.
    if course.is_some() || days.last().copied().unwrap_or(0.) < 30. || saved_state.is_some() {
        return integrate_liver(exp, days, all_drug_ids, portal_lps_fold, x, None, saved_state, None, course);
    }
    thread_local! {
        static RECENT: Recent<LiverState> = const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
    }
    reuse_integral(&RECENT, (exp, exp.protection, exp.prior_liver, all_drug_ids, portal_lps_fold), days, x, |read, knots| {
        integrate_liver(exp, days, all_drug_ids, portal_lps_fold, &read, None, saved_state, Some(knots), None)
    })
}

fn integrate_liver(
    exp: &ExposuresInput,
    days: &[f64],
    all_drug_ids: &[&str],
    portal_lps_fold: f64,
    x: &impl Fn(&str) -> f64,
    mut grid: Option<&mut LifeGrid>,
    saved_state: Option<LiverState>,
    mut knots: Option<&mut Vec<(f64, LiverState)>>,
    course: Option<&liver_history::Course>,
) -> LiverSimOutput {
    let has = |id: &str| all_drug_ids.contains(&id);

    // Metabolic/anti-fibrotic modulation (PIVENS pioglitazone PMID 20427778; GLP-1/SGLT2)
    let metabolic_attenuation = liver_history::attenuation(has);

    // Host gene coupling via shared stroma/ECM genes already in research_graph.json
    let tgfb_col_drive = (1.0
        + 0.55
            * (0.40 * x("TGFB1") + 0.30 * x("COL1A1") + 0.15 * x("ACTA2") + 0.15 * x("CCN2"))
                .tanh())
    .clamp(0.35, 2.20);
    let lox_drive = (1.0 + 0.75 * x("LOX").tanh()).clamp(0.25, 2.40);
    let mmp9_mult = (1.0 + 0.80 * x("MMP9").tanh()).clamp(0.20, 2.40);
    let timp1_mult = (1.0 + 0.80 * x("TIMP1").tanh()).clamp(0.20, 2.60);
    let mmp_clear_ratio = (mmp9_mult / timp1_mult).clamp(0.15, 4.0);

    let alc = exp.alcohol_drinks_day.clamp(0.0, 15.0);
    let masld = |block: f64| (exp.masld_metabolic_load.clamp(0.0, 1.0) * (1.0 - block))
        .clamp(0.0, 1.0);

    // Gut-liver portal LPS endotoxin coupling (Tripathi 2018 PMID 29748586; Schnabl & Brenner 2014 PMID 24440671)
    // Strictly 1.0 / 0.0 at healthy microbiome baseline so single-organ tests stay bit-exact!
    let lps_terms = |fold: f64| {
        let delta = fold - 1.;
        let mult = (1. + 0.45 * delta).clamp(0.65, 2.25);
        let insult = if delta > 0.10 { (0.16 * delta.tanh()).clamp(0., 0.25) } else { 0. };
        (mult, insult)
    };

    let insult_at = |t: f64, block: f64, lps_kupffer_insult: f64| -> f64 {
        let alc_now = if alc > 0.0 && exp.alcohol_quit_day.map_or(true, |qd| t < qd) {
            (alc / 6.0).tanh()
        } else {
            0.0
        };
        (alc_now + 0.85 * masld(block) + lps_kupffer_insult).clamp(0.0, 1.60)
    };

    let derivative = |s: &LiverState, t: f64, metabolic_attenuation: f64, (lps_hsc_mult, kupffer): (f64, f64)| -> LiverState {
        let ins = insult_at(t, metabolic_attenuation, kupffer);
        if !exp.protection.retains() && ins <= 1e-9
            && s.steatosis_fraction < 1e-9
            && s.stellate_caf_activation < 1e-9
            && s.reversible_fibrosis < 1e-9
        {
            return LiverState::healthy();
        }
        // Hepatocellular steatosis (rapid onset, reversible after alcohol/metabolic cessation)
        let steat_target = (0.88 * ins.tanh()).clamp(0.0, 0.92);
        let d_steat = (if steat_target > s.steatosis_fraction {
            0.028
        } else {
            0.022
        }) * (steat_target - s.steatosis_fraction);

        // Hepatic stellate cell (HSC) activation into myofibroblasts (Friedman 2008 PMID 18195085)
        // Separate ER retention from steatosis and from lung antiprotease activity.
        let hsc_target = (0.95
            * (0.80 * ins + 0.40 * s.steatosis_fraction).tanh()
            * tgfb_col_drive
            * lps_hsc_mult
            * (1.0 - 0.35 * metabolic_attenuation))
            .clamp(0.0, 0.98);
        let hsc_target = if exp.protection.retains() {
            hsc_target + (1.0 - hsc_target) * exp.protection.stress(t)
        } else { hsc_target };
        let d_hsc = (if hsc_target > s.stellate_caf_activation {
            0.018
        } else {
            0.015
        }) * (hsc_target - s.stellate_caf_activation);

        // Early non-crosslinked fibrosis (F1-F2) vs LOX-crosslinked irreversible cirrhosis (F3-F4)
        // (Kisseleva & Brenner 2021 Nat Rev Gastroenterol Hepatol PMID 33128017)
        let room = (1.0 - s.total_fibrosis_scar()).max(0.0);
        let fib_syn = 0.0018 * s.stellate_caf_activation * tgfb_col_drive * lps_hsc_mult.sqrt() * room;
        let fib_clear =
            0.0022 * mmp_clear_ratio * (1.0 - 0.65 * s.stellate_caf_activation) * s.reversible_fibrosis;
        // LOX cross-linking matures prolonged high reversible fibrosis (>0.26) into permanent bridging cirrhosis
        let excess_for_crosslink = (s.reversible_fibrosis - 0.26).max(0.0);
        let crosslink = 0.0032
            * lox_drive
            * (0.40 + 0.60 * s.stellate_caf_activation)
            * excess_for_crosslink
            * (1.0 - s.irreversible_cirrhosis_scar).max(0.0);

        let d_rev = fib_syn - fib_clear - crosslink;
        let d_irrev = crosslink.max(0.0);

        LiverState {
            steatosis_fraction: d_steat,
            stellate_caf_activation: d_hsc,
            reversible_fibrosis: d_rev,
            irreversible_cirrhosis_scar: d_irrev,
        }
    };

    let add_liver = |a: &LiverState, k: &LiverState, h: f64| -> LiverState {
        let irrev = (a.irreversible_cirrhosis_scar + h * k.irreversible_cirrhosis_scar.max(0.0))
            .clamp(a.irreversible_cirrhosis_scar, 0.92);
        let rev = (a.reversible_fibrosis + h * k.reversible_fibrosis)
            .clamp(0.0, (1.0 - irrev).max(0.0));
        LiverState {
            steatosis_fraction: (a.steatosis_fraction + h * k.steatosis_fraction).clamp(0.0, 1.0),
            stellate_caf_activation: (a.stellate_caf_activation + h * k.stellate_caf_activation)
                .clamp(0.0, 1.0),
            reversible_fibrosis: rev,
            irreversible_cirrhosis_scar: irrev,
        }
    };

    let mut st = LiverState::healthy();
    if let Some(saved) = grid.as_ref().and_then(|g| g.memory.liver).or(saved_state).or(exp.prior_liver) {
        st = saved;
    }
    let mut steat_s = Vec::with_capacity(days.len());
    let mut hsc_s = Vec::with_capacity(days.len());
    let mut rev_s = Vec::with_capacity(days.len());
    let mut irrev_s = Vec::with_capacity(days.len());
    let mut tot_s = Vec::with_capacity(days.len());
    let mut stage_s = Vec::with_capacity(days.len());
    let mut portal_s = Vec::with_capacity(days.len());

    let mut push_pt = |s: &LiverState| {
        steat_s.push(round4(s.steatosis_fraction));
        hsc_s.push(round4(s.stellate_caf_activation));
        rev_s.push(round4(s.reversible_fibrosis));
        irrev_s.push(round4(s.irreversible_cirrhosis_scar));
        tot_s.push(round4(s.total_fibrosis_scar()));
        stage_s.push(round3(s.fibrosis_stage_numeric()));
        portal_s.push(round4(s.portal_hypertension_index()));
    };

    let record = |trace: &mut LifeGrid, i: usize, st: &LiverState| {
        trace.days[i].liver = st.irreversible_cirrhosis_scar;
    };
    if let Some(trace) = grid.as_deref_mut() {
        if days[0].fract() == 0.0 {
            record(trace, days[0] as usize, &st);
        }
    }
    push_pt(&st);
    let max_day = days.last().copied().unwrap_or(0.0);
    let advance = |st: LiverState, t: f64, h: f64, block: f64| {
        // Hold the opening exposure through k4, even exactly on a new gut or drug edge.
        let terms = lps_terms(course.and_then(|c| c.portal_at(t)).unwrap_or(portal_lps_fold));
        let deriv_liver = |s: &LiverState, at, b| derivative(s, at, b, terms);
        let k1 = deriv_liver(&st, t, block);
        let k2 = deriv_liver(&add_liver(&st, &k1, 0.5 * h), t + 0.5 * h, block);
        let k3 = deriv_liver(&add_liver(&st, &k2, 0.5 * h), t + 0.5 * h, block);
        let k4 = deriv_liver(&add_liver(&st, &k3, h), t + h, block);
        let avg = LiverState {
            steatosis_fraction: (k1.steatosis_fraction
                + 2.0 * k2.steatosis_fraction
                + 2.0 * k3.steatosis_fraction
                + k4.steatosis_fraction)
                / 6.0,
            stellate_caf_activation: (k1.stellate_caf_activation
                + 2.0 * k2.stellate_caf_activation
                + 2.0 * k3.stellate_caf_activation
                + k4.stellate_caf_activation)
                / 6.0,
            reversible_fibrosis: (k1.reversible_fibrosis
                + 2.0 * k2.reversible_fibrosis
                + 2.0 * k3.reversible_fibrosis
                + k4.reversible_fibrosis)
                / 6.0,
            irreversible_cirrhosis_scar: (k1.irreversible_cirrhosis_scar
                + 2.0 * k2.irreversible_cirrhosis_scar
                + 2.0 * k3.irreversible_cirrhosis_scar
                + k4.irreversible_cirrhosis_scar)
                / 6.0,
        };
        add_liver(&st, &avg, h)
    };
    let mut window = None;
    let mut pk_scar = Vec::new();
    if let Some(history) = course.filter(|_| grid.is_none()) {
        (st, window) = history.advance(st, days, advance, &mut push_pt, |at, state| {
            if !all_drug_ids.is_empty() {
                pk_scar.push((at, state.total_fibrosis_scar()));
            }
        });
    } else if !exp.protection.retains() && alc <= 1e-9 && masld(metabolic_attenuation) <= 1e-9 && lps_terms(portal_lps_fold).1 <= 1e-9
        && course.and_then(|c| c.portal_at(0.)).is_none()
        && st == LiverState::healthy()
    {
        for _ in 1..days.len() {
            push_pt(&st);
        }
    } else {
        let mut t = days[0];
        let mut next_idx = 1usize;
        if let Some(prefix) = knots.as_deref() {
            for &(day, state) in prefix.iter() {
                t = day;
                st = state;
                push_pt(&st);
                next_idx += 1;
            }
        }
        while t < max_day - 1e-6 && next_idx < days.len() {
            // Once scar constrains factor supply the reciprocal PT readout
            // amplifies RK4 truncation on fractional restarts. Subdivide the
            // daily grid here only. No rounding of saved synthetic capacity.
            let dt_max = liver_history::step_days(st);
            let mut target = days[next_idx];
            if let Some(aqd) = exp.alcohol_quit_day {
                if aqd > t + 1e-6 && aqd < target {
                    target = aqd;
                }
            }
            let target = if grid.is_some() { target.min(t.floor() + 1.0) } else { target };
            // Daily hazard grids already have their own outer partitions.
            let (block, target) = course.map_or((metabolic_attenuation, target), |c| c.daily_drive(t, target));
            let h = if course.is_some() { dt_max.min(target - t) } else { dt_max.min((target - t).max(1e-6)) };
            st = advance(st, t, h, block);
            t += h;
            if let Some(path) = knots.as_deref_mut() {
                if t == days[next_idx] && path.len() + 1 == next_idx {
                    path.push((t, st));
                }
            }
            if let Some(trace) = grid.as_deref_mut() {
                if (t - t.round()).abs() < 1e-8 {
                    record(trace, t.round() as usize, &st);
                }
            }
            while next_idx < days.len() && t + 1e-6 >= days[next_idx] {
                push_pt(&st);
                next_idx += 1;
            }
        }
    }

    let json = json!({
        "exposures": {
            "alcohol_drinks_day": round3(alc),
            "alcohol_quit_day": exp.alcohol_quit_day,
            "masld_metabolic_load": round3(exp.masld_metabolic_load),
            "metabolic_drug_attenuation": round3(metabolic_attenuation),
        },
        "series": {
            "steatosis_fraction": steat_s,
            "stellate_caf_activation": hsc_s,
            "reversible_fibrosis": rev_s,
            "irreversible_cirrhosis_scar": irrev_s,
            "total_fibrosis_scar": tot_s,
            "fibrosis_stage_proxy": stage_s,
            "portal_hypertension_index": portal_s,
        },
        "current": {
            "steatosis_fraction": round4(st.steatosis_fraction),
            "stellate_caf_activation": round4(st.stellate_caf_activation),
            "reversible_fibrosis": round4(st.reversible_fibrosis),
            "irreversible_cirrhosis_scar": round4(st.irreversible_cirrhosis_scar),
            "total_fibrosis_scar": round4(st.total_fibrosis_scar()),
            "fibrosis_stage_proxy": round3(st.fibrosis_stage_numeric()),
            "fibrosis_stage_label": st.fibrosis_stage_label(),
            "sinusoid_capillarization": round4(st.sinusoid_capillarization()),
            "portal_hypertension_index": round4(st.portal_hypertension_index()),
        },
        "pmids": LIVER_PMIDS,
        "role": "illustrative_mechanistic_living_body_model",
    });

    if let Some(trace) = grid {
        trace.memory.liver = Some(st);
    }
    LiverSimOutput {
        pk_scar,
        json,
        window,
        end_state: st,
    }
}

// ============================================================================
// 2C. KIDNEY GLOMERULOSCLEROSIS & CKD (HYPERTENSION / HYPERGLYCEMIA) SOLVER
// ============================================================================

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct KidneyState {
    glomerular_hyperfiltration: f64,
    mesangial_matrix_expansion: f64,
    interstitial_fibrosis: f64,
    nephron_loss_fraction: f64, // Monotonically non-decreasing (lost nephrons never regenerate!)
}

impl KidneyState {
    fn healthy() -> Self {
        Self {
            glomerular_hyperfiltration: 0.0,
            mesangial_matrix_expansion: 0.0,
            interstitial_fibrosis: 0.0,
            nephron_loss_fraction: 0.0,
        }
    }

    fn tubular_atrophy(&self) -> f64 {
        (0.70 * self.interstitial_fibrosis + 0.30 * self.nephron_loss_fraction).clamp(0.0, 1.0)
    }

    fn egfr_proxy_ml_min(&self) -> f64 {
        (105.0 * (1.0 - self.nephron_loss_fraction) * (1.0 - 0.18 * self.interstitial_fibrosis))
            .clamp(8.0, 105.0)
    }
}

#[derive(Clone)]
struct KidneySimOutput {
    json: Value,
    end_state: KidneyState,
}

fn simulate_kidney(
    exp: &ExposuresInput,
    days: &[f64],
    all_drug_ids: &[&str],
    extra_renal_hypoperfusion: f64,
    x: &impl Fn(&str) -> f64,
    saved_state: Option<KidneyState>,
) -> KidneySimOutput {
    if days.last().copied().unwrap_or(0.) < 30. || saved_state.is_some() {
        return integrate_kidney(exp, days, all_drug_ids, extra_renal_hypoperfusion, x, None, saved_state, None);
    }
    thread_local! {
        static RECENT: Recent<KidneyState> = const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
    }
    reuse_integral(&RECENT, (exp, exp.protection, exp.prior_liver, all_drug_ids, extra_renal_hypoperfusion), days, x, |read, knots| {
        integrate_kidney(exp, days, all_drug_ids, extra_renal_hypoperfusion, &read, None, saved_state, Some(knots))
    })
}

fn integrate_kidney(
    exp: &ExposuresInput,
    days: &[f64],
    all_drug_ids: &[&str],
    extra_renal_hypoperfusion: f64,
    x: &impl Fn(&str) -> f64,
    grid: Option<&mut LifeGrid>,
    saved_state: Option<KidneyState>,
    knots: Option<&mut Vec<(f64, KidneyState)>>,
) -> KidneySimOutput {
    integrate_kidney_timed(exp, days, all_drug_ids, extra_renal_hypoperfusion,
        x, grid, saved_state, knots, None)
}

#[allow(clippy::too_many_arguments)]
fn integrate_kidney_timed(
    exp: &ExposuresInput,
    days: &[f64],
    all_drug_ids: &[&str],
    extra_renal_hypoperfusion: f64,
    x: &impl Fn(&str) -> f64,
    grid: Option<&mut LifeGrid>,
    saved_state: Option<KidneyState>,
    knots: Option<&mut Vec<(f64, KidneyState)>>,
    history: Option<&mut renal_history::History<'_>>,
) -> KidneySimOutput {
    kidney_course(exp, days, all_drug_ids, extra_renal_hypoperfusion, x, grid,
        saved_state, knots, history, None)
}

// Iron needs the original daily knots, not a rounded chart or an
// interpolation of the four-day wall history. Share every RK decision.
#[allow(clippy::too_many_arguments)]
fn kidney_course(
    exp: &ExposuresInput,
    days: &[f64],
    all_drug_ids: &[&str],
    extra_renal_hypoperfusion: f64,
    x: &impl Fn(&str) -> f64,
    mut grid: Option<&mut LifeGrid>,
    saved_state: Option<KidneyState>,
    mut knots: Option<&mut Vec<(f64, KidneyState)>>,
    history: Option<&mut renal_history::History<'_>>,
    mut dense: Option<&mut Vec<f64>>,
) -> KidneySimOutput {
    let nephro_attenuation = renal_history::kidney_block(all_drug_ids);

    let fib_drive = (1.0
        + 0.50
            * (0.35 * x("TGFB1") + 0.25 * x("CCN2") + 0.20 * x("COL1A1") + 0.20 * x("LOX"))
                .tanh())
    .clamp(0.40, 2.10);

    let bp = exp.chronic_hypertension_mmhg.clamp(90.0, 220.0);
    let gluc = exp.chronic_hyperglycemia_mmol_l.clamp(4.0, 20.0);
    let bp_excess = ((bp - 125.0).max(0.0) / 55.0).clamp(0.0, 1.5);
    let gluc_excess = ((gluc - 5.8).max(0.0) / 8.0).clamp(0.0, 1.5);
    let crs2_hypo = extra_renal_hypoperfusion.clamp(0.0, 1.0);
    let raw_stress = 0.55 * bp_excess + 0.45 * gluc_excess + crs2_hypo;
    let deriv_kidney = |s: &KidneyState, raw_stress: f64, nephro_attenuation: f64| -> KidneyState {
        let eff_stress = raw_stress * (1.0 - 0.58 * nephro_attenuation);
        if raw_stress <= 1e-9
            && s.glomerular_hyperfiltration < 1e-9
            && s.mesangial_matrix_expansion < 1e-9
            && s.interstitial_fibrosis < 1e-9
        {
            return KidneyState::healthy();
        }
        // Surviving nephrons experience compensatory hyperfiltration as nephron mass drops
        let comp_load = 1.0 + 0.65 * s.nephron_loss_fraction;
        let hyper_target = (0.90 * (eff_stress * comp_load).tanh()).clamp(0.0, 0.95);
        let d_hyper = 0.025 * (hyper_target - s.glomerular_hyperfiltration);

        let mes_target = (0.92
            * ((0.65 * s.glomerular_hyperfiltration + 0.55 * gluc_excess * (1.0 - 0.45 * nephro_attenuation))
                * fib_drive)
                .tanh())
        .clamp(0.0, 0.95);
        let d_mes = 0.0022 * (mes_target - s.mesangial_matrix_expansion).max(0.0);

        // Renal myofibroblast interstitial fibrosis (Humphreys 2018 PMID 29068765; Duffield 2014 PMID 24892703)
        let ifib_drive = (0.50 * s.mesangial_matrix_expansion + 0.50 * s.glomerular_hyperfiltration)
            * fib_drive
            * (1.0 - 0.45 * nephro_attenuation);
        let d_ifib = 0.00095 * ifib_drive * (1.0 - s.interstitial_fibrosis).max(0.0);

        // Permanent nephron loss (strictly >= 0.0 — lost glomeruli never regenerate!)
        let loss_drive = 0.40 * s.glomerular_hyperfiltration
            + 0.40 * s.mesangial_matrix_expansion
            + 0.35 * s.interstitial_fibrosis;
        let d_loss = 0.00048
            * loss_drive
            * (1.0 - 0.35 * nephro_attenuation)
            * (0.92 - s.nephron_loss_fraction).max(0.0);

        KidneyState {
            glomerular_hyperfiltration: d_hyper,
            mesangial_matrix_expansion: d_mes,
            interstitial_fibrosis: d_ifib.max(0.0),
            nephron_loss_fraction: d_loss.max(0.0),
        }
    };

    let add_kidney = |a: &KidneyState, k: &KidneyState, h: f64| -> KidneyState {
        KidneyState {
            glomerular_hyperfiltration: (a.glomerular_hyperfiltration
                + h * k.glomerular_hyperfiltration)
                .clamp(0.0, 1.0),
            mesangial_matrix_expansion: (a.mesangial_matrix_expansion
                + h * k.mesangial_matrix_expansion.max(0.0))
                .clamp(a.mesangial_matrix_expansion, 1.0),
            interstitial_fibrosis: (a.interstitial_fibrosis + h * k.interstitial_fibrosis.max(0.0))
                .clamp(a.interstitial_fibrosis, 0.95),
            nephron_loss_fraction: (a.nephron_loss_fraction + h * k.nephron_loss_fraction.max(0.0))
                .clamp(a.nephron_loss_fraction, 0.92),
        }
    };

    let advance = |st: KidneyState, h: f64, hypo: f64, attenuation: f64| {
        let stress = 0.55 * bp_excess + 0.45 * gluc_excess + hypo;
        let k1 = deriv_kidney(&st, stress, attenuation);
        let k2 = deriv_kidney(&add_kidney(&st, &k1, 0.5 * h), stress, attenuation);
        let k3 = deriv_kidney(&add_kidney(&st, &k2, 0.5 * h), stress, attenuation);
        let k4 = deriv_kidney(&add_kidney(&st, &k3, h), stress, attenuation);
        let avg = KidneyState {
            glomerular_hyperfiltration: (k1.glomerular_hyperfiltration
                + 2.0 * k2.glomerular_hyperfiltration
                + 2.0 * k3.glomerular_hyperfiltration
                + k4.glomerular_hyperfiltration)
                / 6.0,
            mesangial_matrix_expansion: (k1.mesangial_matrix_expansion
                + 2.0 * k2.mesangial_matrix_expansion
                + 2.0 * k3.mesangial_matrix_expansion
                + k4.mesangial_matrix_expansion)
                / 6.0,
            interstitial_fibrosis: (k1.interstitial_fibrosis
                + 2.0 * k2.interstitial_fibrosis
                + 2.0 * k3.interstitial_fibrosis
                + k4.interstitial_fibrosis)
                / 6.0,
            nephron_loss_fraction: (k1.nephron_loss_fraction
                + 2.0 * k2.nephron_loss_fraction
                + 2.0 * k3.nephron_loss_fraction
                + k4.nephron_loss_fraction)
                / 6.0,
        };
        add_kidney(&st, &avg, h)
    };

    let mut st = KidneyState::healthy();
    if let Some(saved) = grid.as_ref().and_then(|g| g.memory.kidney).or(saved_state) {
        st = saved;
    }
    let report = dense.is_none();
    let chart_len = if report { days.len() } else { 0 };
    let mut hyp_s = Vec::with_capacity(chart_len);
    let mut mes_s = Vec::with_capacity(chart_len);
    let mut ifib_s = Vec::with_capacity(chart_len);
    let mut loss_s = Vec::with_capacity(chart_len);
    let mut egfr_s = Vec::with_capacity(chart_len);

    let mut push_pt = |s: &KidneyState| {
        if !report { return; }
        hyp_s.push(round4(s.glomerular_hyperfiltration));
        mes_s.push(round4(s.mesangial_matrix_expansion));
        ifib_s.push(round4(s.interstitial_fibrosis));
        loss_s.push(round4(s.nephron_loss_fraction));
        egfr_s.push(round3(s.egfr_proxy_ml_min()));
    };

    let record = |trace: &mut LifeGrid, i: usize, st: &KidneyState| {
        trace.days[i].nephron = st.nephron_loss_fraction;
    };
    if let Some(trace) = grid.as_deref_mut() {
        if days[0].fract() == 0.0 {
            record(trace, days[0] as usize, &st);
        }
    }
    push_pt(&st);
    let max_day = days.last().copied().unwrap_or(0.0);
    if let Some(history) = history {
        st = history.integrate(days, st, crs2_hypo, nephro_attenuation, advance, push_pt);
    } else if raw_stress <= 1e-9
        && st == KidneyState::healthy()
    {
        for _ in 1..days.len() {
            push_pt(&st);
        }
    } else {
        let mut t = days[0];
        let mut next_idx = 1usize;
        if let Some(prefix) = knots.as_deref() {
            for &(day, state) in prefix.iter() {
                t = day;
                st = state;
                push_pt(&st);
                next_idx += 1;
            }
        }
        let dt_max: f64 = 4.0;

        while t < max_day - 1e-6 && next_idx < days.len() {
            let target = days[next_idx];
            let target = if grid.is_some() { target.min(t.floor() + 1.0) } else { target };
            let h = dt_max.min((target - t).max(1e-6));
            st = advance(st, h, crs2_hypo, nephro_attenuation);
            // A chart time is an exact boundary when this step reaches it.
            // Adding (target-t) can land one ULP short and lose a sample.
            t = if target - t <= dt_max { target } else { t + h };
            if let Some(dst) = dense.as_deref_mut() {
                if t == days[next_idx] && dst.len() + 1 == next_idx {
                    dst.push(st.egfr_proxy_ml_min());
                }
            }
            if let Some(path) = knots.as_deref_mut() {
                if t == days[next_idx] && path.len() + 1 == next_idx {
                    path.push((t, st));
                }
            }
            if let Some(trace) = grid.as_deref_mut() {
                if (t - t.round()).abs() < 1e-8 {
                    record(trace, t.round() as usize, &st);
                }
            }
            while next_idx < days.len() && t + 1e-6 >= days[next_idx] {
                push_pt(&st);
                next_idx += 1;
            }
        }
    }

    if !report {
        return KidneySimOutput { json: Value::Null, end_state: st };
    }

    let json = json!({
        "exposures": {
            "chronic_hypertension_mmhg": round3(bp),
            "chronic_hyperglycemia_mmol_l": round3(gluc),
            "nephroprotective_attenuation": round3(nephro_attenuation),
        },
        "series": {
            "glomerular_hyperfiltration": hyp_s,
            "mesangial_matrix_expansion": mes_s,
            "interstitial_fibrosis": ifib_s,
            "nephron_loss_fraction": loss_s,
            "egfr_proxy_ml_min": egfr_s,
        },
        "current": {
            "glomerular_hyperfiltration": round4(st.glomerular_hyperfiltration),
            "mesangial_matrix_expansion": round4(st.mesangial_matrix_expansion),
            "interstitial_fibrosis": round4(st.interstitial_fibrosis),
            "tubular_atrophy": round4(st.tubular_atrophy()),
            "nephron_loss_fraction": round4(st.nephron_loss_fraction),
            "egfr_proxy_ml_min": round3(st.egfr_proxy_ml_min()),
        },
        "pmids": KIDNEY_PMIDS,
        "role": "illustrative_mechanistic_living_body_model",
    });

    if let Some(trace) = grid {
        trace.memory.kidney = Some(st);
    }
    KidneySimOutput {
        json,
        end_state: st,
    }
}

// ============================================================================
// 2D. ARTERIAL ENDOTHELIAL DYSFUNCTION & ATHEROSCLEROTIC PLAQUE SOLVER
// ============================================================================

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct VesselState {
    endothelial_integrity: f64,    // 1.0 healthy -> 0.20 severe dysfunction
    athero_plaque_burden: f64,     // 0.0 healthy -> 1.0 advanced obstructive plaque (non-decreasing)
    plaque_instability_index: f64, // 0.0 stable -> 1.0 rupture-prone thin-cap fibroatheroma
}

impl VesselState {
    fn healthy() -> Self {
        Self {
            endothelial_integrity: 1.0,
            athero_plaque_burden: 0.0,
            plaque_instability_index: 0.0,
        }
    }

    fn coronary_event_risk_index(&self) -> f64 {
        (0.50 * self.athero_plaque_burden + 0.50 * self.plaque_instability_index).clamp(0.0, 1.0)
    }
}

#[derive(Clone)]
struct VesselSimOutput {
    json: Value,
    end_state: VesselState,
}

fn simulate_vessels(
    exp: &ExposuresInput,
    days: &[f64],
    all_drug_ids: &[&str],
    x: &impl Fn(&str) -> f64,
    pm25_series: Option<&environment_exposure::Pm25Series>,
    saved_state: Option<VesselState>,
) -> VesselSimOutput {
    if days.last().copied().unwrap_or(0.) < 30. || pm25_series.is_some() || saved_state.is_some() {
        return integrate_vessels(exp, days, all_drug_ids, x, None, pm25_series, saved_state, None);
    }
    thread_local! {
        static RECENT: Recent<VesselState> = const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
    }
    reuse_integral(&RECENT, (exp, exp.protection, exp.prior_liver, all_drug_ids), days, x, |read, knots| {
        integrate_vessels(exp, days, all_drug_ids, &read, None, pm25_series, saved_state, Some(knots))
    })
}

fn integrate_vessels(
    exp: &ExposuresInput,
    days: &[f64],
    all_drug_ids: &[&str],
    x: &impl Fn(&str) -> f64,
    mut grid: Option<&mut LifeGrid>,
    pm25_series: Option<&environment_exposure::Pm25Series>,
    saved_state: Option<VesselState>,
    mut knots: Option<&mut Vec<(f64, VesselState)>>,
) -> VesselSimOutput {
    let has = |id: &str| all_drug_ids.contains(&id);

    // Statin + ACEi vascular protection (Libby 2019 PMID 31420554; CTT 2010 PMID 21067804; JUPITER PMID 18997196)
    let statin_active = has("atorvastatin");
    let acei_active = has("lisinopril") || has("losartan");
    let sglt2_glp1 = has("empagliflozin") || has("semaglutide");

    let plaque_slow_factor = (1.0_f64
        - if statin_active { 0.54 } else { 0.0 }
        - if acei_active { 0.16 } else { 0.0 }
        - if sglt2_glp1 { 0.08 } else { 0.0 })
        .clamp(0.24, 1.0);
    let cap_stabilize_factor = (1.0_f64
        - if statin_active { 0.50 } else { 0.0 }
        - if acei_active { 0.18 } else { 0.0 })
        .clamp(0.30, 1.0);

    // Verified graph lipid, endothelial, & vascular inflammatory genes:
    // LDLR, PCSK9, HMGCR, NOS3, EDN1, ACE, IL6, TNF, CRP, NFKB1, MMP9, TIMP1
    let lipid_gene_excess =
        (-0.45 * x("LDLR") + 0.35 * x("PCSK9") + 0.20 * x("HMGCR")).max(0.0);
    let lipid_mult = (1.0 + 1.15 * lipid_gene_excess.tanh()).clamp(0.50, 2.25);
    let endo_gene_stress =
        (-0.45 * x("NOS3") + 0.30 * x("EDN1") + 0.25 * x("ACE")).max(0.0).tanh();
    let infl_gene_stress =
        (0.35 * x("IL6") + 0.25 * x("TNF") + 0.25 * x("CRP") + 0.15 * x("NFKB1"))
            .max(0.0)
            .tanh();
    let mmp_cap_ratio = ((1.0 + 0.70 * x("MMP9").tanh()) / (1.0 + 0.70 * x("TIMP1").tanh()))
        .clamp(0.30, 3.0);

    let py = exp.smoking_pack_years.clamp(0.0, 150.0);
    let pm25_stress_for = |raw_p: f64| -> f64 {
        let ex = (raw_p.clamp(0.0, 500.0) - 5.0).max(0.0);
        0.45 * (ex / 100.0).tanh()
    };
    let pm25_max_raw = pm25_series
        .map(|s| s.max_raw())
        .unwrap_or(exp.pm25_ug_m3);
    let max_pm25_stress = pm25_stress_for(pm25_max_raw);
    let bp_excess = ((exp.chronic_hypertension_mmhg.clamp(90.0, 220.0) - 125.0).max(0.0) / 55.0)
        .clamp(0.0, 1.5);
    let gluc_excess = ((exp.chronic_hyperglycemia_mmol_l.clamp(4.0, 20.0) - 5.8).max(0.0) / 8.0)
        .clamp(0.0, 1.5);

    // Pre-existing plaque from prior pack-years at t = 0
    let mut st = VesselState::healthy();
    if py > 0.0 {
        let py_f = (py / 40.0).tanh();
        st.athero_plaque_burden = (0.34 * py_f * lipid_mult.sqrt()).clamp(0.0, 0.75);
        if exp.active_smoker && exp.quit_day.map_or(true, |qd| qd > 0.0) {
            st.endothelial_integrity = (1.0 - 0.38 * py_f).clamp(0.30, 1.0);
            st.plaque_instability_index =
                (0.40 * py_f * cap_stabilize_factor).clamp(0.0, 0.80);
        }
    }

    if let Some(saved) = grid.as_ref().and_then(|g| g.memory.vessel).or(saved_state) {
        st = saved;
    }
    let smoke_intensity = if exp.active_smoker {
        (0.55 + 0.45 * (py.max(10.0) / 30.0).min(1.5)).clamp(0.0, 1.2)
    } else {
        0.0
    };

    let vasc_insult_at = |t: f64, step_pm25_stress: f64| -> f64 {
        let smoke_t = if exp.active_smoker && exp.quit_day.map_or(true, |qd| t < qd) {
            smoke_intensity
        } else {
            0.0
        };
        (0.55 * smoke_t
            + step_pm25_stress
            + 0.45 * bp_excess
            + 0.40 * gluc_excess
            + 0.45 * lipid_gene_excess.tanh()
            + 0.35 * endo_gene_stress
            + 0.35 * infl_gene_stress)
            .clamp(0.0, 2.0)
    };

    let deriv_vessels = |s: &VesselState, t: f64, step_pm25_stress: f64| -> VesselState {
        let ins = vasc_insult_at(t, step_pm25_stress);
        if ins <= 1e-9
            && (s.endothelial_integrity - 1.0).abs() < 1e-9
            && s.athero_plaque_burden < 1e-9
            && s.plaque_instability_index < 1e-9
        {
            return VesselState {
                endothelial_integrity: 0.0,
                athero_plaque_burden: 0.0,
                plaque_instability_index: 0.0,
            };
        }
        let endo_protect = if statin_active { 0.25 } else { 0.0 }
            + if acei_active { 0.25 } else { 0.0 };
        let endo_target = (1.0 - 0.72 * (ins * (1.0 - endo_protect)).tanh()).clamp(0.20, 1.0);
        let d_endo = 0.018 * (endo_target - s.endothelial_integrity);

        // Plaque progression (Ross 1999 NEJM PMID 9887164; Libby 2019 PMID 31420554)
        let endo_loss = (1.0 - s.endothelial_integrity).max(0.0);
        let plaque_drive =
            (0.60 * ins + 0.65 * endo_loss) * lipid_mult * plaque_slow_factor;
        let d_plaque = 0.00042 * plaque_drive * (0.95 - s.athero_plaque_burden).max(0.0);

        // Thin-cap plaque instability (stabilized by statins, ACEi, & smoking cessation!)
        let instab_target = (1.05
            * (if s.athero_plaque_burden > 0. { s.athero_plaque_burden.powf(0.65) } else { 0. })
            * (0.25 + 0.75 * (ins + endo_loss).tanh())
            * mmp_cap_ratio.sqrt()
            * cap_stabilize_factor)
            .clamp(0.0, 0.96);
        let d_instab = 0.014 * (instab_target - s.plaque_instability_index);

        VesselState {
            endothelial_integrity: d_endo,
            athero_plaque_burden: d_plaque.max(0.0),
            plaque_instability_index: d_instab,
        }
    };

    let add_vessels = |a: &VesselState, k: &VesselState, h: f64| -> VesselState {
        VesselState {
            endothelial_integrity: (a.endothelial_integrity + h * k.endothelial_integrity)
                .clamp(0.20, 1.0),
            athero_plaque_burden: (a.athero_plaque_burden + h * k.athero_plaque_burden.max(0.0))
                .clamp(a.athero_plaque_burden, 0.96),
            plaque_instability_index: (a.plaque_instability_index + h * k.plaque_instability_index)
                .clamp(0.0, 0.96),
        }
    };

    let mut endo_s = Vec::with_capacity(days.len());
    let mut plaque_s = Vec::with_capacity(days.len());
    let mut instab_s = Vec::with_capacity(days.len());
    let mut risk_s = Vec::with_capacity(days.len());

    let mut push_pt = |s: &VesselState| {
        endo_s.push(round4(s.endothelial_integrity));
        plaque_s.push(round4(s.athero_plaque_burden));
        instab_s.push(round4(s.plaque_instability_index));
        risk_s.push(round4(s.coronary_event_risk_index()));
    };

    let record = |trace: &mut LifeGrid, i: usize, st: &VesselState| {
        let mut left = st.plaque_instability_index;
        if pm25_series.is_some() {
            if i == 0 && trace.offset.fract() > 0.0 {
                left = trace.memory.left_instability.unwrap_or(left);
            }
            trace.memory.left_instability = Some(left);
        }
        trace.signals[i].0 += 0.30 * left;
    };
    let opening_signal = grid.as_ref().map(|trace| trace.signals[0]);
    if let Some(trace) = grid.as_deref_mut() {
        // The previous span already contributed its right endpoint. The
        // signal array is now filled once before the vascular pass.
        if days[0] == 0.0 {
            record(trace, 0, &st);
        }
    }
    push_pt(&st);
    let max_day = days.last().copied().unwrap_or(0.0);
    if py <= 1e-9
        && !exp.active_smoker
        && max_pm25_stress <= 1e-9
        && bp_excess <= 1e-9
        && gluc_excess <= 1e-9
        && lipid_gene_excess <= 1e-9
        && endo_gene_stress <= 1e-9
        && infl_gene_stress <= 1e-9
        && st == VesselState::healthy()
    {
        for _ in 1..days.len() {
            push_pt(&st);
        }
    } else {
        let mut t = days[0];
        let mut next_idx = 1usize;
        if let Some(prefix) = knots.as_deref() {
            for &(day, state) in prefix.iter() {
                t = day;
                st = state;
                push_pt(&st);
                next_idx += 1;
            }
        }
        // Use the same daily maximum as the ageing pass. Integer chart
        // samples and whole-day saves must not repartition a four-day step.
        let dt_max: f64 = 1.0;

        while t < max_day - 1e-6 && next_idx < days.len() {
            let mut target = days[next_idx];
            if let Some(qd) = exp.quit_day {
                if qd > t + 1e-6 && qd < target {
                    target = qd;
                }
            }
            if let Some(ser) = pm25_series {
                if let Some(k) = ser.next_knot_between(t, target) {
                    target = k;
                }
            }
            let target = if let Some(trace) = grid.as_ref() {
                if trace.offset.fract().abs() <= 1e-12 {
                    target.min(t.floor() + 1.0)
                } else {
                    let next_abs = (trace.offset + t + 1e-9).floor() + 1.0;
                    target.min((next_abs - trace.offset).max(t + 1e-6))
                }
            } else {
                target
            };
            let h = dt_max.min((target - t).max(1e-6));
            let step_pm25_stress = match pm25_series {
                Some(ser) => pm25_stress_for(ser.outgoing_on_step(t)),
                None => max_pm25_stress,
            };
            let h = if let Some(trace) = grid.as_deref_mut()
                .filter(|g| pm25_series.is_some() || g.scalar_inputs.is_some())
            {
                let drive = vasc_insult_at(t, step_pm25_stress);
                let vessel = [drive, lipid_mult, plaque_slow_factor, cap_stabilize_factor,
                    mmp_cap_ratio, statin_active as u8 as f64, acei_active as u8 as f64];
                let full;
                let coefficients: &[f64] = if let Some(age) = trace.scalar_inputs {
                    // Keep the original PM signature byte-identical and distinct.
                    full = {
                        let mut all = [0.; 18];
                        all[..vessel.len()].copy_from_slice(&vessel);
                        all[vessel.len()..].copy_from_slice(&age);
                        all
                    };
                    &full
                } else {
                    &vessel
                };
                let dt = pm_step(&mut trace.memory.pending_vessel, trace.offset,
                    &mut t, h, &mut st, coefficients);
                if trace.scalar_inputs.is_some() && t < 0.0 && t == -trace.offset.fract() {
                    // pm_step verified the forcing and restored the absolute day's
                    // left state. Replace the provisional fractional observation.
                    trace.signals[0] = opening_signal.unwrap();
                    record(trace, 0, &st);
                    trace.replayed_scalar_day = true;
                }
                dt
            } else { h };
            let k1 = deriv_vessels(&st, t, step_pm25_stress);
            let k2 = deriv_vessels(&add_vessels(&st, &k1, 0.5 * h), t + 0.5 * h, step_pm25_stress);
            let k3 = deriv_vessels(&add_vessels(&st, &k2, 0.5 * h), t + 0.5 * h, step_pm25_stress);
            let k4 = deriv_vessels(&add_vessels(&st, &k3, h), t + h, step_pm25_stress);
            let avg = VesselState {
                endothelial_integrity: (k1.endothelial_integrity
                    + 2.0 * k2.endothelial_integrity
                    + 2.0 * k3.endothelial_integrity
                    + k4.endothelial_integrity)
                    / 6.0,
                athero_plaque_burden: (k1.athero_plaque_burden
                    + 2.0 * k2.athero_plaque_burden
                    + 2.0 * k3.athero_plaque_burden
                    + k4.athero_plaque_burden)
                    / 6.0,
                plaque_instability_index: (k1.plaque_instability_index
                    + 2.0 * k2.plaque_instability_index
                    + 2.0 * k3.plaque_instability_index
                    + k4.plaque_instability_index)
                    / 6.0,
            };
            st = add_vessels(&st, &avg, h);
            t += h;
            if let Some(path) = knots.as_deref_mut() {
                if t == days[next_idx] && path.len() + 1 == next_idx {
                    path.push((t, st));
                }
            }
            if let Some(trace) = grid.as_deref_mut() {
                if trace.offset.fract().abs() <= 1e-12 {
                    if (t - t.round()).abs() < 1e-8 {
                        record(trace, t.round() as usize, &st);
                    }
                } else {
                    let abs_t = trace.offset + t;
                    if (abs_t - abs_t.round()).abs() < 1e-8 {
                        let idx = (t.ceil() as usize).min(trace.signals.len().saturating_sub(1));
                        record(trace, idx, &st);
                    }
                }
            }
            while next_idx < days.len() && t + 1e-6 >= days[next_idx] {
                push_pt(&st);
                next_idx += 1;
            }
        }
        // A prescription boundary can leave a window shorter than the existing
        // time resolution. No RK step ran, but the caller still owns its sample.
        if t >= max_day - 1e-6 {
            for _ in next_idx..days.len() {
                push_pt(&st);
            }
        }
    }

    let json = json!({
        "statin_active": statin_active,
        "acei_arb_active": acei_active,
        "lipid_atherogenic_multiplier": round3(lipid_mult),
        "series": {
            "endothelial_integrity": endo_s,
            "athero_plaque_burden": plaque_s,
            "plaque_instability_index": instab_s,
            "coronary_event_risk_index": risk_s,
        },
        "current": {
            "endothelial_integrity": round4(st.endothelial_integrity),
            "athero_plaque_burden": round4(st.athero_plaque_burden),
            "plaque_instability_index": round4(st.plaque_instability_index),
            "coronary_event_risk_index": round4(st.coronary_event_risk_index()),
        },
        "pmids": ["31420554", "9887164", "21067804", "18997196"],
        "role": "illustrative_mechanistic_living_body_model",
    });

    if let Some(trace) = grid {
        trace.memory.vessel = Some(st);
    }
    VesselSimOutput {
        json,
        end_state: st,
    }
}

// ============================================================================
// 2E. ISCHAEMIC STROKE & RECURRENT STROKE (PENUMBRA SALVAGE + GLIAL SCAR)
// ============================================================================

#[derive(Debug, Clone, Copy)]
struct BrainState {
    territory_viable: [f64; 3], // mca_left, mca_right, pca (sums to 1.0 healthy)
    territory_scar: [f64; 3],
    ischemic_debris: f64,
    cumulative_neuronal_loss: f64,
    microglia_activation: f64,
    bbb_permeability: f64,
    glial_scar_fraction: f64, // Permanent reactive astrogliosis scar (strictly non-decreasing!)
}

impl BrainState {
    fn healthy() -> Self {
        Self {
            territory_viable: STROKE_TERRITORY_SHARES,
            territory_scar: [0.0; 3],
            ischemic_debris: 0.0,
            cumulative_neuronal_loss: 0.0,
            microglia_activation: 0.0,
            bbb_permeability: 0.0,
            glial_scar_fraction: 0.0,
        }
    }

    fn viable_neuron_fraction(&self) -> f64 {
        (self.territory_viable[0] + self.territory_viable[1] + self.territory_viable[2])
            .clamp(0.05, 1.0)
    }

    fn neurologic_reserve_pct(&self) -> f64 {
        (100.0 * self.viable_neuron_fraction()
            - 18.0 * self.bbb_permeability
            - 12.0 * self.microglia_activation)
            .clamp(10.0, 100.0)
    }
}

struct BrainSimOutput {
    json: Value,
    end_state: BrainState,
    dominant_territory: String,
    active_stroke_territory: Option<String>,
}

fn simulate_brain(
    events: &[ValidatedStrokeEvent],
    days: &[f64],
    vessels: &VesselSimOutput,
) -> BrainSimOutput {
    let mut st = BrainState::healthy();
    let mut fired = vec![false; events.len()];
    let mut event_summaries: Vec<Value> = Vec::new();
    let mut last_territory: Option<&'static str> = None;

    let mut apply_strokes_at = |t_now: f64, s: &mut BrainState| {
        for (i, ev) in events.iter().enumerate() {
            if !fired[i] && ev.day <= t_now + 1e-6 {
                fired[i] = true;
                // Saver 2006 (PMID 16339467) & Astrup 1981 (PMID 6272455) penumbra decay curve:
                // 1.5h rapid tPA/thrombectomy salvages ~67% of penumbra vs 12h delayed ~96% core infarct.
                let infarct_core_fraction =
                    (1.0 - (-ev.reperfusion_delay_hours / 3.8).exp()).clamp(0.06, 0.98);
                let recurrent_vuln = 1.0 + 0.20 * s.glial_scar_fraction;
                let avail = s.territory_viable[ev.territory_idx];
                let raw_loss =
                    avail * ev.occlusion_fraction * infarct_core_fraction * recurrent_vuln;
                let delta_loss = raw_loss.min((avail - 0.01).max(0.0)).max(0.0);

                s.territory_viable[ev.territory_idx] -= delta_loss;
                s.ischemic_debris += delta_loss;
                s.cumulative_neuronal_loss += delta_loss;
                last_territory = Some(ev.territory_name);

                event_summaries.push(json!({
                    "event_index": event_summaries.len() + 1,
                    "day": ev.day,
                    "territory": ev.territory_name,
                    "occlusion_fraction": round3(ev.occlusion_fraction),
                    "reperfusion_delay_hours": round3(ev.reperfusion_delay_hours),
                    "infarct_core_fraction": round4(infarct_core_fraction),
                    "penumbra_salvaged_fraction": round4((1.0 - infarct_core_fraction).clamp(0.0, 1.0)),
                    "acute_neuronal_loss": round4(delta_loss),
                    "is_recurrent": event_summaries.len() >= 1,
                }));
            }
        }
    };

    let deriv_brain = |s: &BrainState| -> (f64, f64, f64, f64) {
        if s.cumulative_neuronal_loss <= 1e-9 && s.ischemic_debris <= 1e-9 {
            return (0.0, 0.0, 0.0, 0.0);
        }
        // Microglia activation peaks days 2-7 (Burda & Sofroniew 2014 PMID 24462092)
        let d_mic = 1.25 * s.ischemic_debris - 0.28 * s.microglia_activation;
        // BBB permeability spike days 1-14
        let d_bbb = 1.45 * s.ischemic_debris + 0.16 * s.microglia_activation - 0.24 * s.bbb_permeability;
        // Phagocytic clearance of necrotic neural debris
        let d_deb = -(0.14 + 0.55 * s.microglia_activation) * s.ischemic_debris;
        // Permanent reactive astrogliosis glial scar (Sofroniew 2009 PMID 19782411; NEVER reverts!)
        let scar_def = (s.cumulative_neuronal_loss - s.glial_scar_fraction).max(0.0);
        let d_scar = 0.14 * (0.20 + s.microglia_activation) * scar_def;
        (d_deb, d_mic, d_bbb, d_scar)
    };

    let apply_brain_delta = |s: &BrainState, k: (f64, f64, f64, f64), h: f64| -> BrainState {
        let mut out = *s;
        out.ischemic_debris = (s.ischemic_debris + h * k.0).clamp(0.0, 1.0);
        out.microglia_activation = (s.microglia_activation + h * k.1).clamp(0.0, 1.0);
        out.bbb_permeability = (s.bbb_permeability + h * k.2).clamp(0.0, 1.0);
        let new_scar = (s.glial_scar_fraction + h * k.3.max(0.0))
            .clamp(s.glial_scar_fraction, s.cumulative_neuronal_loss);
        let d_scar = new_scar - s.glial_scar_fraction;
        out.glial_scar_fraction = new_scar;
        if d_scar > 0.0 {
            let mut defs = [0.0; 3];
            let mut sum_d = 0.0;
            for i in 0..3 {
                let lost = (STROKE_TERRITORY_SHARES[i] - s.territory_viable[i]).max(0.0);
                defs[i] = (lost - s.territory_scar[i]).max(0.0);
                sum_d += defs[i];
            }
            if sum_d > 1e-12 {
                for i in 0..3 {
                    out.territory_scar[i] += d_scar * (defs[i] / sum_d);
                }
            }
        }
        out
    };

    let mut viable_s = Vec::with_capacity(days.len());
    let mut mic_s = Vec::with_capacity(days.len());
    let mut bbb_s = Vec::with_capacity(days.len());
    let mut scar_s = Vec::with_capacity(days.len());
    let mut reserve_s = Vec::with_capacity(days.len());

    let mut push_pt = |s: &BrainState| {
        viable_s.push(round4(s.viable_neuron_fraction()));
        mic_s.push(round4(s.microglia_activation));
        bbb_s.push(round4(s.bbb_permeability));
        scar_s.push(round4(s.glial_scar_fraction));
        reserve_s.push(round3(s.neurologic_reserve_pct()));
    };

    apply_strokes_at(0.0, &mut st);
    push_pt(&st);

    let max_day = days.last().copied().unwrap_or(0.0);
    if events.is_empty() {
        for _ in 1..days.len() {
            push_pt(&st);
        }
    } else {
        let mut t = 0.0;
        let mut next_idx = 1usize;

        while t < max_day - 1e-6 && next_idx < days.len() {
            let mut target = days[next_idx];
            for ev in events {
                if ev.day > t + 1e-6 && ev.day < target {
                    target = ev.day;
                }
            }
            let near_acute = st.ischemic_debris > 0.002 || st.microglia_activation > 0.005;
            let dt_cap: f64 = if near_acute { 0.25 } else { 4.0 };
            let h = dt_cap.min((target - t).max(1e-6));
            let k1 = deriv_brain(&st);
            let k2 = deriv_brain(&apply_brain_delta(&st, k1, 0.5 * h));
            let k3 = deriv_brain(&apply_brain_delta(&st, k2, 0.5 * h));
            let k4 = deriv_brain(&apply_brain_delta(&st, k3, h));
            let avg = (
                (k1.0 + 2.0 * k2.0 + 2.0 * k3.0 + k4.0) / 6.0,
                (k1.1 + 2.0 * k2.1 + 2.0 * k3.1 + k4.1) / 6.0,
                (k1.2 + 2.0 * k2.2 + 2.0 * k3.2 + k4.2) / 6.0,
                (k1.3 + 2.0 * k2.3 + 2.0 * k3.3 + k4.3) / 6.0,
            );
            st = apply_brain_delta(&st, avg, h);
            t += h;
            apply_strokes_at(t, &mut st);
            while next_idx < days.len() && t + 1e-6 >= days[next_idx] {
                push_pt(&st);
                next_idx += 1;
            }
        }
    }

    let dominant_territory = if st.cumulative_neuronal_loss > 0.0 {
        last_territory.unwrap_or(STROKE_TERRITORY_NAMES[0]).to_owned()
    } else {
        "none".to_owned()
    };
    let active_stroke_territory = if st.ischemic_debris > 0.005 || st.microglia_activation > 0.02 {
        last_territory.map(|s| s.to_owned())
    } else {
        None
    };

    // Secondary cerebrovascular event risk tracks underlying arterial plaque instability & prior stroke
    let recurrent_cerebrovascular_risk = (0.65 * vessels.end_state.plaque_instability_index
        + 0.35 * (if event_summaries.is_empty() { 0.0 } else { 0.35 + 0.45 * st.glial_scar_fraction }))
    .clamp(0.0, 1.0);

    let json = json!({
        "stroke_event_count": event_summaries.len(),
        "recurrent_stroke": event_summaries.len() >= 2,
        "events": event_summaries,
        "territories": {
            "mca_left": {
                "mass_share": STROKE_TERRITORY_SHARES[0],
                "viable_fraction": round4(st.territory_viable[0]),
                "glial_scar_fraction": round4(st.territory_scar[0]),
            },
            "mca_right": {
                "mass_share": STROKE_TERRITORY_SHARES[1],
                "viable_fraction": round4(st.territory_viable[1]),
                "glial_scar_fraction": round4(st.territory_scar[1]),
            },
            "pca": {
                "mass_share": STROKE_TERRITORY_SHARES[2],
                "viable_fraction": round4(st.territory_viable[2]),
                "glial_scar_fraction": round4(st.territory_scar[2]),
            },
        },
        "series": {
            "viable_neuron_fraction": viable_s,
            "microglia_activation": mic_s,
            "bbb_permeability": bbb_s,
            "glial_scar_fraction": scar_s,
            "neurologic_reserve_pct": reserve_s,
        },
        "current": {
            "viable_neuron_fraction": round4(st.viable_neuron_fraction()),
            "neuronal_loss_fraction": round4((1.0 - st.viable_neuron_fraction()).clamp(0.0, 1.0)),
            "microglia_activation": round4(st.microglia_activation),
            "bbb_permeability": round4(st.bbb_permeability),
            "glial_scar_fraction": round4(st.glial_scar_fraction),
            "neurologic_reserve_pct": round3(st.neurologic_reserve_pct()),
            "dominant_territory": dominant_territory,
            "recurrent_cerebrovascular_risk_index": round4(recurrent_cerebrovascular_risk),
        },
        "pmids": STROKE_PMIDS,
        "role": "illustrative_mechanistic_living_body_model",
    });

    BrainSimOutput {
        json,
        end_state: st,
        dominant_territory,
        active_stroke_territory,
    }
}

// ============================================================================
// 2F. LIVE MICROBIOME -> GUT-LIVER-IMMUNE AXIS (PORTAL LPS / BUTYRATE)
// ============================================================================

// The adult host already owns these external drives. No independent
// sepsis challenge is added for the same infection. The T-cell assay is
// used only as a target concentration, never as instant circulating IL-6.
fn innate_course(
    req: &LivingBodyRequest,
    male: bool,
    start: u64,
    dt: u64,
    portal: f64,
    fat_ratio: f64,
    origin_age: f64,
) -> Result<Option<crate::basal_immune_axis::Course>, String> {
    use crate::basal_immune_axis::{Course, Targets};
    let old = req.checkpoint.as_ref();
    let ledger = old.and_then(|c| c.stage1.as_deref());
    if ledger.is_some() && old.is_some_and(|c| c.basal_immune.is_some()) {
        return Err("duplicate immune checkpoint".into());
    }
    let prior = ledger
        .and_then(|s| s.basal_immune)
        .or_else(|| old.and_then(|c| c.basal_immune));
    let opts = req.conservation_bus.unwrap_or_default();
    let a = &req.acute_clinical;
    let h = &req.humoral_immune;
    let sepsis = opts
        .lung_circulation
        .sepsis
        .max(a.bacterial_sepsis_inoculum);
    let infection = ledger.and_then(|s| s.episodes.infection).unwrap_or(start);
    let abx = a
        .sepsis_antibiotic_delay_hours
        .map(|h| infection.saturating_add((h * 3.6e9).round() as u64))
        .or_else(|| {
            req.drugs
                .iter()
                .filter(|v| v.id == "broad_spectrum_antibiotic" && v.dose_scale > 0.)
                .map(|d| (d.start_day * 86_400_000_000.).round() as u64)
                .min()
        });
    let crs = if h.t_cell_activation_drive > 0. {
        let assay = humoral_immune::HumoralImmuneInput {
            t_cell_activation_drive: h.t_cell_activation_drive,
            steroid_suppression: h.steroid_suppression,
            ..Default::default()
        };
        humoral_immune::evaluate_humoral_immune(
            &assay,
            humoral_immune::HumoralContext {
                is_male: male,
                plasma_volume_l: if male { 3.1 } else { 2.6 },
                host_sepsis_drive: 0.,
                host_tocilizumab_occ: 0.,
                host_glucocorticoid_suppression: 0.,
            },
        )
        .il6_free_pg_ml
    } else {
        0.
    };
    // Tonic age stratum, anchored to the adult trajectory origin. Never
    // use the final senescent burden as an input to the preceding interval.
    let sasp = ageing_senescence::basal_sasp(origin_age, &req.ageing_senescence);
    let liver = opts.liver_coag_brain;
    let reserve = if liver.cirrhosis_at_h == 0. {
        1. - liver.fibrosis_frac
    } else {
        1.
    };
    let targets = |severity: f64| {
        Targets::new(
            portal,
            fat_ratio,
            sasp,
            severity.max(h.sepsis_inflammation_drive),
            crs,
            reserve,
        )
    };
    let therapy = abx.filter(|_| sepsis > 0.).map(|at| {
        let residual = 1. - (-(at.saturating_sub(infection) as f64) / (12. * 3.6e9)).exp();
        (at, targets(sepsis * residual))
    });
    Course::resume(prior, male, start, dt, targets(sepsis), therapy)
}

struct GutLiverAxisOutput {
    community: microbiome_exchange::Community,
    portal_lps_endotoxin_fold: f64,
    butyrate_mmol_day: f64,
    barrier_integrity: f64,
    enterobacteriaceae_rel: f64,
    preset_used: String,
    diet_fiber_g_day: f64,
}

type GutReference = (f64, f64, f64, f64, microbiome_exchange::Community);
static HEALTHY_GUT_F: OnceLock<GutReference> = OnceLock::new();
static HEALTHY_GUT_M: OnceLock<GutReference> = OnceLock::new();

fn cached_healthy_gut_baseline(subject: &str) -> Result<GutReference, String> {
    let slot = if subject == "male_ref" {
        &HEALTHY_GUT_M
    } else {
        &HEALTHY_GUT_F
    };
    if let Some(&vals) = slot.get() {
        return Ok(vals);
    }
    let base = microbiome::preset("healthy", subject)?;
    let vals = (
        base.host.colonocyte_and_barrier.barrier_integrity.max(0.05),
        base.host.colonocyte_and_barrier.butyrate_mmol_day.max(0.05),
        base.guilds
            .get("enterobacteriaceae")
            .map(|g| g.relative_abundance)
            .unwrap_or(1.0)
            .max(1e-4),
        base.inputs.diet_fiber_g_day,
        microbiome_exchange::Community::from(&base),
    );
    let _ = slot.set(vals);
    Ok(vals)
}

fn evaluate_gut_liver_axis(
    subject: &str,
    microbiome_preset: Option<&str>,
    diet_fiber_g_day: Option<f64>,
    exchange: microbiome_exchange::Input,
    unified: bool,
) -> Result<GutLiverAxisOutput, String> {
    let (base_bar, base_but, base_ent, base_fiber, community) = cached_healthy_gut_baseline(subject)?;

    // No fermentable substrate is an input to the exchange model, not
    // a request to extrapolate the guild atlas below its 5 g/day domain.
    let zero = diet_fiber_g_day == Some(0.);
    let diet_fiber_g_day = diet_fiber_g_day.filter(|_| !zero);
    // Match the healthy community throughout the reference fibre band:
    // the legacy atlas has 20 g/day, the adult reference extends to 30.
    // Outside it hold the nearest reference, so the dose response extends
    // continuously into depletion and fortification. Never normalize out an
    // actual guild perturbation, antibiotic exposure or cross-feeding defect.
    let matched = diet_fiber_g_day.unwrap_or(base_fiber).clamp(base_fiber, 30.);
    let (ref_flux, base_ent) = if matched == base_fiber {
        (community.butyrate(base_fiber, Default::default()), base_ent)
    } else {
        let healthy = microbiome::preset("healthy", subject)?;
        let reference = microbiome::perturb(&microbiome::PerturbRequest {
            subject: subject.to_owned(), diet_fiber_g_day: matched,
            gene_scales: healthy.inputs.gene_scales, guild_scales: healthy.inputs.guild_scales,
            mouthwash: healthy.inputs.mouthwash,
        })?;
        let flux = microbiome_exchange::Community::from(&reference).butyrate(matched, Default::default());
        (flux, reference.guilds["enterobacteriaceae"].relative_abundance.max(1e-4))
    };
    let barrier = |c:microbiome_exchange::Community, fiber, ent| {
        if unified {
            // The meal bus advances the barrier. Never project the terminal
            // fermentation rate backward through a chronic liver interval.
            (base_bar, 1.)
        } else {
            crate::basal_immune_axis::barrier(base_bar, c.butyrate(fiber, exchange), ref_flux, ent)
        }
    };
    if microbiome_preset.is_none() && diet_fiber_g_day.is_none() {
        let fiber = if zero { 0. } else { base_fiber };
        let (integrity, fold) = barrier(community, fiber, 1.);
        return Ok(GutLiverAxisOutput {
            community,
            portal_lps_endotoxin_fold: fold,
            butyrate_mmol_day: if zero { 0. } else { base_but },
            barrier_integrity: integrity,
            enterobacteriaceae_rel: base_ent,
            preset_used: "healthy".to_owned(),
            diet_fiber_g_day: fiber,
        });
    }

    let preset_label = microbiome_preset
        .map(|s| s.trim().to_ascii_lowercase())
        .unwrap_or_else(|| "healthy".to_owned());

    let cur = if preset_label == "antibiotic_day4" || preset_label == "antibiotic" {
        let fib = diet_fiber_g_day.unwrap_or(20.0);
        let course = microbiome::antibiotic_course(subject, 14, fib)?;
        course
            .snapshots
            .get("4")
            .cloned()
            .ok_or_else(|| "missing day-4 antibiotic snapshot".to_owned())?
    } else if microbiome_preset.is_some() && diet_fiber_g_day.is_none() {
        microbiome::preset(&preset_label, subject)?
    } else {
        // Explicit diet_fiber_g_day (with optional preset baseline)
        let seed = microbiome::preset(&preset_label, subject)?;
        let req = microbiome::PerturbRequest {
            subject: subject.to_owned(),
            gene_scales: seed.inputs.gene_scales,
            guild_scales: seed.inputs.guild_scales,
            diet_fiber_g_day: diet_fiber_g_day.unwrap_or(seed.inputs.diet_fiber_g_day),
            mouthwash: seed.inputs.mouthwash,
        };
        microbiome::perturb(&req)?
    };

    let cur_but = cur.host.colonocyte_and_barrier.butyrate_mmol_day.max(0.05);
    let cur_ent = cur
        .guilds
        .get("enterobacteriaceae")
        .map(|g| g.relative_abundance)
        .unwrap_or(1.0)
        .max(1e-4);

    let community = microbiome_exchange::Community::from(&cur);
    let fiber = if zero { 0. } else { cur.inputs.diet_fiber_g_day };
    let (barrier_integrity, portal_lps_endotoxin_fold) = barrier(community, fiber, cur_ent/base_ent);
    Ok(GutLiverAxisOutput {
        community,
        portal_lps_endotoxin_fold,
        butyrate_mmol_day: if zero { 0. } else { cur_but },
        barrier_integrity,
        enterobacteriaceae_rel: cur_ent,
        preset_used: preset_label,
        diet_fiber_g_day: fiber,
    })
}

// ============================================================================
// 3. CIRCULATING-CELL VASCULAR ROUTE MANIFEST (READY FOR 3D flow.rs)
// ============================================================================

fn ctc_waypoints(primary: &str, target: &str) -> Vec<&'static str> {
    match (primary, target) {
        ("colon", "liver") => vec!["mesenteric_vein", "portal_vein", "hepatic_sinusoids"],
        ("colon", "lungs") => vec![
            "mesenteric_vein",
            "portal_vein",
            "hepatic_vein",
            "inferior_vena_cava",
            "right_heart",
            "pulmonary_artery",
        ],
        ("pancreas", "liver") => vec!["splenic_vein", "portal_vein", "hepatic_sinusoids"],
        ("lungs", "brain") => vec![
            "pulmonary_vein",
            "left_heart",
            "aortic_arch",
            "internal_carotid_artery",
            "cerebral_capillaries",
        ],
        ("lungs", "bone") => vec![
            "pulmonary_vein",
            "left_heart",
            "descending_aorta",
            "intercostal_arteries",
            "bone_marrow_sinusoids",
        ],
        ("lungs", "liver") => vec![
            "pulmonary_vein",
            "left_heart",
            "descending_aorta",
            "celiac_trunk",
            "hepatic_artery",
        ],
        ("lungs", "adrenal") => vec![
            "pulmonary_vein",
            "left_heart",
            "descending_aorta",
            "suprarenal_artery",
        ],
        ("prostate", "bone") => vec![
            "prostatic_venous_plexus",
            "internal_iliac_vein",
            "batson_vertebral_venous_plexus",
            "vertebral_marrow_sinusoids",
        ],
        ("breast", "bone") => vec![
            "internal_thoracic_vein",
            "superior_vena_cava",
            "right_heart",
            "pulmonary_circuit",
            "left_heart",
            "descending_aorta",
            "bone_marrow_sinusoids",
        ],
        ("breast", "liver") | ("skin", "liver") | ("kidney", "liver") => vec![
            "systemic_vein",
            "vena_cava",
            "right_heart",
            "pulmonary_circuit",
            "left_heart",
            "celiac_trunk",
            "hepatic_artery",
        ],
        ("breast", "brain") | ("skin", "brain") | ("kidney", "brain") | ("colon", "brain") => vec![
            "systemic_vein",
            "vena_cava",
            "right_heart",
            "pulmonary_circuit",
            "left_heart",
            "aortic_arch",
            "internal_carotid_artery",
        ],
        (_, "lungs") => vec![
            "organ_venous_drainage",
            "vena_cava",
            "right_heart",
            "pulmonary_artery",
            "pulmonary_capillaries",
        ],
        ("bone_marrow", "spleen") => vec!["marrow_sinusoids", "systemic_circulation", "splenic_artery"],
        ("bone_marrow", "liver") => vec!["marrow_sinusoids", "systemic_circulation", "hepatic_artery"],
        ("bone_marrow", "brain") => vec![
            "marrow_sinusoids",
            "systemic_circulation",
            "internal_carotid_artery",
        ],
        _ => vec![
            "venous_drainage",
            "vena_cava",
            "right_heart",
            "pulmonary_circuit",
            "left_heart",
            "aorta",
            "target_arterioles",
        ],
    }
}

fn build_vascular_cell_transport(
    onc: &Value,
    heart: &HeartSimOutput,
    lungs: &LungSimOutput,
    vessels: &VesselSimOutput,
    brain: &BrainSimOutput,
) -> Vec<Value> {
    let mut routes = Vec::new();

    // 1. Cancer circulating tumour cells (CTCs) gated strictly by live 4-gate tissue_microenv.ctc_flux
    if onc.is_object() {
        let primary = onc["organ"].as_str().unwrap_or("unspecified");
        let ctc_flux = onc["tissue_microenv"]["ctc_flux"]
            .as_array()
            .and_then(|a| a.last())
            .and_then(|v| v.as_f64())
            .unwrap_or(0.0);
        let seeding_scale = onc["metastatic_tropism"]["extracranial_seeding_scale"]
            .as_f64()
            .unwrap_or(0.0);
        if ctc_flux > 1e-4 && seeding_scale > 0.0 {
            if let Some(sites) = onc["metastatic_tropism"]["sites"].as_array() {
                for site in sites {
                    let target = site["organ_id"].as_str().unwrap_or("");
                    let w = site["tropism_weight"].as_f64().unwrap_or(0.0);
                    let flux_intensity = (ctc_flux * w).clamp(0.0, 1.5);
                    if !target.is_empty() && flux_intensity > 1e-4 {
                        routes.push(json!({
                            "route_id": format!("ctc_{primary}_to_{target}"),
                            "cell_type": "ctc",
                            "source_organ": primary,
                            "target_organ": target,
                            "vessel_waypoints": ctc_waypoints(primary, target),
                            "flux_intensity": round4(flux_intensity),
                            "speed_scale": round3(0.85 + 0.30 * w),
                            "arrest_probability": round3(w),
                            "occlusion_territory": Value::Null,
                        }));
                    }
                }
            }
        }
    }

    // 2. Acute coronary occlusion + cardiac neutrophil / monocyte homing during MI repair
    if let Some(ref terr) = heart.active_occlusion_territory {
        let vessel_chain: Vec<&str> = match terr.as_str() {
            "rca_inferior" => vec!["aortic_root", "right_coronary_artery", "rca_inferior"],
            "lcx_lateral" => vec!["aortic_root", "left_main_coronary", "lcx_lateral"],
            _ => vec!["aortic_root", "left_main_coronary", "lad_anterior"],
        };
        if heart.end_state.acute_neutrophils > 0.01 {
            routes.push(json!({
                "route_id": format!("mi_neutrophil_homing_{terr}"),
                "cell_type": "neutrophil",
                "source_organ": "bone_marrow",
                "target_organ": "heart",
                "vessel_waypoints": [
                    "marrow_sinusoids",
                    "vena_cava",
                    "right_heart",
                    "pulmonary_circuit",
                    "left_heart",
                    vessel_chain[0],
                    vessel_chain[1],
                    vessel_chain[2],
                ],
                "flux_intensity": round4(heart.end_state.acute_neutrophils.min(1.0)),
                "speed_scale": 1.15,
                "arrest_probability": 0.85,
                "occlusion_territory": terr,
            }));
        }
        let mono_load = heart.end_state.m1_macrophages + heart.end_state.m2_macrophages;
        if mono_load > 0.01 {
            routes.push(json!({
                "route_id": format!("mi_monocyte_homing_{terr}"),
                "cell_type": "monocyte",
                "source_organ": "bone_marrow",
                "target_organ": "heart",
                "vessel_waypoints": [
                    "marrow_sinusoids",
                    "vena_cava",
                    "right_heart",
                    "pulmonary_circuit",
                    "left_heart",
                    vessel_chain[0],
                    vessel_chain[1],
                    vessel_chain[2],
                ],
                "flux_intensity": round4(mono_load.min(1.0)),
                "speed_scale": 0.95,
                "arrest_probability": 0.80,
                "occlusion_territory": terr,
            }));
        }
    }

    // 3. Pulmonary neutrophil recruitment under active smoking or high PM2.5 inflammation
    if lungs.end_state.neutrophil_elastase > 0.08 {
        routes.push(json!({
            "route_id": "pulmonary_neutrophil_recruitment",
            "cell_type": "neutrophil",
            "source_organ": "bone_marrow",
            "target_organ": "lungs",
            "vessel_waypoints": [
                "marrow_sinusoids",
                "vena_cava",
                "right_heart",
                "pulmonary_artery",
                "pulmonary_capillaries",
            ],
            "flux_intensity": round4(lungs.end_state.neutrophil_elastase.min(1.0)),
            "speed_scale": 1.05,
            "arrest_probability": 0.72,
            "occlusion_territory": Value::Null,
        }));
    }

    // 4. Vascular endothelial inflammation & monocyte plaque recruitment (Libby 2019 PMID 31420554)
    if vessels.end_state.plaque_instability_index > 0.40 {
        routes.push(json!({
            "route_id": "athero_endothelial_inflammation",
            "cell_type": "monocyte",
            "source_organ": "bone_marrow",
            "target_organ": "vessels",
            "vessel_waypoints": [
                "marrow_sinusoids",
                "vena_cava",
                "right_heart",
                "pulmonary_circuit",
                "left_heart",
                "aortic_arch",
                "coronary_arteries",
            ],
            "flux_intensity": round4(vessels.end_state.plaque_instability_index.min(1.0)),
            "speed_scale": 0.90,
            "arrest_probability": 0.78,
            "occlusion_territory": Value::Null,
        }));
    }

    // 5. Acute ischaemic stroke cerebral artery occlusion & leukocyte homing (Burda & Sofroniew 2014)
    if let Some(ref terr) = brain.active_stroke_territory {
        let cerebral_chain: Vec<&str> = match terr.as_str() {
            "pca" => vec!["aortic_arch", "vertebral_basilar_artery", "pca"],
            "mca_right" => vec!["aortic_arch", "right_internal_carotid_artery", "mca_right"],
            _ => vec!["aortic_arch", "left_internal_carotid_artery", "mca_left"],
        };
        routes.push(json!({
            "route_id": format!("stroke_leukocyte_homing_{terr}"),
            "cell_type": "neutrophil",
            "source_organ": "bone_marrow",
            "target_organ": "brain",
            "vessel_waypoints": [
                "marrow_sinusoids",
                "vena_cava",
                "right_heart",
                "pulmonary_circuit",
                "left_heart",
                cerebral_chain[0],
                cerebral_chain[1],
                cerebral_chain[2],
            ],
            "flux_intensity": round4(brain.end_state.microglia_activation.max(brain.end_state.bbb_permeability).min(1.0)),
            "speed_scale": 1.10,
            "arrest_probability": 0.82,
            "occlusion_territory": terr,
        }));
    }

    routes
}

// ============================================================================
// 4. NORMALIZED [0..1] PER-ORGAN 3D CELL-GENERATOR REMODELING PARAMETERS
// ============================================================================

fn normalize_stiffness_01(stiffness: f64) -> f64 {
    // 1.0 = normal compliant ECM -> 0.0 remodeling; 3.5 = maximal fibrotic desmoplasia -> 1.0
    ((stiffness - 1.0) / 2.5).clamp(0.0, 1.0)
}

#[allow(clippy::too_many_arguments)]
fn build_organ_tile_remodeling(
    horizon_days: f64,
    active_drug_scales: &[(&str, f64)],
    x: &impl Fn(&str) -> f64,
    heart: &HeartSimOutput,
    lungs: &LungSimOutput,
    liver: &LiverSimOutput,
    kidney: &KidneySimOutput,
    vessels: &VesselSimOutput,
    brain: &BrainSimOutput,
    cirrhosis_hcc_caf_boost: f64,
    onc: &Value,
    ad_plaque_norm: f64,
    ad_hippocampal_atrophy: f64,
    ms_demyelination: f64,
    dili_zone3_necrosis: f64,
    dr_pericyte_loss: f64,
    dr_retinal_neovasc: f64,
    ards_shunt: f64,
    alveolar_edema: f64,
    marrow_neutropenia: f64,
    fracture_callus: f64,
    incision_wound: f64,
    pneumothorax_collapse: f64,
    sepsis_cytokine_peak: f64,
    viral_ards_severity: f64,
) -> BTreeMap<String, wire::Tile> {
    let mut map = BTreeMap::new();
    let onc_primary = onc["organ"].as_str().unwrap_or("");
    let onc_sites = onc["metastatic_tropism"]["sites"].as_array();

    // Compute basal/non-tumour native organ stroma snapshot ONCE (identical across non-tumour organs)
    let (native, reading, remodeling) = tme::native_state(active_drug_scales, horizon_days, x);
    let basal = tme::tile_readout(&native, &reading);

    for &organ in &CORE_ORGANS {
        let (caf, stiff_raw, bm, vd, leak, tinf, micro_colony, resistant_raw, is_healthy) =
            if onc.is_object() && onc_primary == organ {
                let tm = &onc["tissue_microenv"];
                let last_or = |v: &Value, def: f64| {
                    v.as_array()
                        .and_then(|a| a.last())
                        .and_then(|n| n.as_f64())
                        .unwrap_or(def)
                };
                (
                    last_or(&tm["caf_activation"], 0.0),
                    last_or(&tm["ecm_stiffness"], 1.0),
                    last_or(&tm["bm_integrity"], 1.0),
                    last_or(&tm["vessel_density"], 1.0),
                    last_or(&tm["vascular_leakiness"], 0.05),
                    last_or(&tm["t_cell_infiltration"], 1.0),
                    last_or(&onc["clonal_relapse"]["total_burden_fraction"], 0.0),
                    last_or(&onc["clonal_relapse"]["resistant_fraction"], 0.0),
                    false,
                )
            } else if let Some(site) = onc_sites
                .and_then(|sites| sites.iter().find(|s| s["organ_id"].as_str() == Some(organ)))
            {
                let sb = site["end_burden"].as_f64().unwrap_or(0.0);
                let site_res = site["resistant_reemergence_series"]
                    .as_array()
                    .and_then(|a| a.last())
                    .and_then(|n| n.as_f64())
                    .unwrap_or(0.0);
                let (st, ro, _) = tme::distant_state(active_drug_scales, horizon_days, sb, x);
                let [caf, stiff, bm, vd, leak, tinf] = tme::tile_readout(&st, &ro);
                (caf, stiff, bm, vd, leak, tinf, sb, site_res, false)
            } else {
                let [caf, stiff, bm, vd, leak, tinf] = basal;
                (caf, stiff, bm, vd, leak, tinf, 0., 0., !remodeling)
            };

        let ecm_stiff_01 = if is_healthy {
            0.0
        } else {
            round4(normalize_stiffness_01(stiff_raw))
        };
        let v_leak_base = if is_healthy { 0.0 } else { round4(leak.clamp(0.0, 1.0)) };
        let v_leak = if sepsis_cytokine_peak > 1e-9 {
            round4(v_leak_base.max(0.55 * sepsis_cytokine_peak).clamp(0.0, 1.0))
        } else {
            v_leak_base
        };
        let lung_v_leak = if sepsis_cytokine_peak > 1e-9 || viral_ards_severity > 1e-9 {
            round4(
                v_leak_base
                    .max(0.70 * viral_ards_severity)
                    .max(0.65 * sepsis_cytokine_peak)
                    .clamp(0.0, 1.0),
            )
        } else {
            v_leak_base
        };
        let lung_neutrophil_inf = if sepsis_cytokine_peak > 1e-9 || viral_ards_severity > 1e-9 {
            round4(
                lungs
                    .end_state
                    .neutrophil_elastase
                    .max(0.75 * viral_ards_severity)
                    .max(0.65 * sepsis_cytokine_peak)
                    .clamp(0.0, 1.0),
            )
        } else {
            round4(lungs.end_state.neutrophil_elastase)
        };
        let t_inf = if is_healthy { 1.0 } else { round4(tinf.clamp(0.0, 1.0)) };
        let micro_colony_01 = round4(micro_colony.clamp(0.0, 1.0));
        let resistant_fraction_01 = if is_healthy || micro_colony <= 1e-6 {
            0.0
        } else {
            round4((resistant_raw / micro_colony).clamp(0.0, 1.0))
        };
        let mitotic_phase_01 = if is_healthy || micro_colony_01 <= 0.0 {
            0.0
        } else {
            round4((horizon_days.max(0.0) / 18.0).fract().clamp(0.0, 1.0))
        };

        let entry = match organ {
            "heart" => wire::tile!({
                "organ_id": "heart",
                "scar_fraction": round4(heart.end_state.total_scar_fraction()),
                "viable_myocyte_fraction": round4(heart.end_state.viable_myocyte_fraction()),
                "territory": heart.dominant_territory,
                "border_hypertrophy": round4(heart.end_state.border_zone_hypertrophy),
                "acute_neutrophils": round4(heart.end_state.acute_neutrophils.min(1.0)),
                "acute_macrophages": round4((heart.end_state.m1_macrophages + heart.end_state.m2_macrophages).min(1.0)),
                "ventricular_dilation_index": round4(heart.end_state.ventricular_dilation_index),
                "caf_activation": round4(caf.clamp(0.0, 1.0)),
                "ecm_stiffness": round4(ecm_stiff_01.max(heart.end_state.total_scar_fraction())),
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": v_leak,
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
            "lungs" => wire::tile!({
                "organ_id": "lungs",
                "cilia_integrity": round4(lungs.end_state.cilia_integrity),
                "mucus_hyperplasia": round4(lungs.end_state.mucus_hyperplasia),
                "alveolar_destruction": round4((1.0 - lungs.end_state.alveolar_integrity).clamp(0.0, 1.0)),
                "macrophage_pigment_load": round4(lungs.end_state.macrophage_pigment_load),
                "neutrophil_infiltrate": lung_neutrophil_inf,
                "airway_fibrosis": round4(lungs.end_state.airway_fibrosis),
                "ards_shunt": round4(ards_shunt.clamp(0.0, 1.0)),
                "alveolar_edema": round4(alveolar_edema.clamp(0.0, 1.0)),
                "pneumothorax_collapse": round4(pneumothorax_collapse.clamp(0.0, 1.0)),
                "caf_activation": round4(caf.clamp(0.0, 1.0)),
                "ecm_stiffness": round4(ecm_stiff_01.max(lungs.end_state.airway_fibrosis)),
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": lung_v_leak,
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
            "liver" => wire::tile!({
                "organ_id": "liver",
                "steatosis_fraction": round4(liver.end_state.steatosis_fraction),
                "stellate_activation": round4(liver.end_state.stellate_caf_activation),
                "fibrosis_scar": round4(liver.end_state.total_fibrosis_scar()),
                "sinusoid_capillarization": round4(liver.end_state.sinusoid_capillarization()),
                "zone3_necrosis": round4(dili_zone3_necrosis.clamp(0.0, 1.0)),
                "caf_activation": round4((caf + cirrhosis_hcc_caf_boost).clamp(0.0, 1.0)),
                "ecm_stiffness": round4(ecm_stiff_01.max(liver.end_state.total_fibrosis_scar())),
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": v_leak,
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
            "kidney" => wire::tile!({
                "organ_id": "kidney",
                "glomerulosclerosis": round4(kidney.end_state.mesangial_matrix_expansion),
                "interstitial_fibrosis": round4(kidney.end_state.interstitial_fibrosis),
                "tubular_atrophy": round4(kidney.end_state.tubular_atrophy()),
                "nephron_loss": round4(kidney.end_state.nephron_loss_fraction),
                "caf_activation": round4(caf.clamp(0.0, 1.0)),
                "ecm_stiffness": round4(ecm_stiff_01.max(kidney.end_state.interstitial_fibrosis)),
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": v_leak,
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
            "vessels" => wire::tile!({
                "organ_id": "vessels",
                "endothelial_integrity": round4(vessels.end_state.endothelial_integrity),
                "athero_plaque_burden": round4(vessels.end_state.athero_plaque_burden),
                "plaque_instability": round4(vessels.end_state.plaque_instability_index),
                "coronary_event_risk_index": round4(vessels.end_state.coronary_event_risk_index()),
                "caf_activation": round4(caf.clamp(0.0, 1.0)),
                "ecm_stiffness": round4(ecm_stiff_01.max(vessels.end_state.athero_plaque_burden)),
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": v_leak,
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
            "brain" => wire::tile!({
                "organ_id": "brain",
                "glial_scar": round4(brain.end_state.glial_scar_fraction),
                "neuronal_loss": round4((1.0 - brain.end_state.viable_neuron_fraction()).clamp(0.0, 1.0)),
                "microglia_activation": round4(brain.end_state.microglia_activation),
                "bbb_leakiness": round4(brain.end_state.bbb_permeability),
                "amyloid_plaque": round4(ad_plaque_norm.clamp(0.0, 1.0)),
                "hippocampal_atrophy": round4(ad_hippocampal_atrophy.clamp(0.0, 1.0)),
                "demyelination": round4(ms_demyelination.clamp(0.0, 1.0)),
                "territory": brain.dominant_territory,
                "caf_activation": round4(caf.clamp(0.0, 1.0)),
                "ecm_stiffness": round4(ecm_stiff_01.max(brain.end_state.glial_scar_fraction)),
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": round4(v_leak.max(brain.end_state.bbb_permeability)),
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
            "bone" => wire::tile!({
                "organ_id": "bone",
                "fracture_callus": round4(fracture_callus.clamp(0.0, 1.0)),
                "caf_activation": round4(caf.clamp(0.0, 1.0)),
                "ecm_stiffness": ecm_stiff_01,
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": v_leak,
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
            "skin" => wire::tile!({
                "organ_id": "skin",
                "incision_wound": round4(incision_wound.clamp(0.0, 1.0)),
                "caf_activation": round4(caf.clamp(0.0, 1.0)),
                "ecm_stiffness": ecm_stiff_01,
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": v_leak,
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
            "bone_marrow" => wire::tile!({
                "organ_id": "bone_marrow",
                "marrow_neutropenia": round4(marrow_neutropenia.clamp(0.0, 1.0)),
                "caf_activation": round4(caf.clamp(0.0, 1.0)),
                "ecm_stiffness": ecm_stiff_01,
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": v_leak,
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
            _ => wire::tile!({
                "organ_id": organ,
                "caf_activation": round4(caf.clamp(0.0, 1.0)),
                "ecm_stiffness": ecm_stiff_01,
                "bm_integrity": round4(bm.clamp(0.0, 1.0)),
                "vessel_density": round4(vd.clamp(0.0, 1.0)),
                "vascular_leakiness": v_leak,
                "t_cell_infiltration": t_inf,
                "micro_colony_burden": micro_colony_01,
                "resistant_fraction": resistant_fraction_01,
                "mitotic_phase": mitotic_phase_01,
            }),
        };
        map.insert(organ.to_owned(), entry);
    }

    // Include extra metastatic organs ONLY if accepted by tissue_remodel::Profile::parse (e.g. adrenal;
    // keeps unsupported sites like AML spleen in metastatic_tropism & vascular_cell_transport so 24/24
    // cancer organ_tile_remodeling payloads parse cleanly in W.set_tissue_remodeling!).
    if let Some(sites) = onc_sites {
        for s in sites {
            if let Some(oid) = s["organ_id"].as_str() {
                let supported_3d_organ = matches!(
                    oid,
                    "heart"
                        | "lungs"
                        | "liver"
                        | "kidney"
                        | "adrenal"
                        | "colon"
                        | "brain"
                        | "vessels"
                        | "retina"
                        | "bone"
                        | "bone_marrow"
                        | "prostate"
                        | "skin"
                );
                if supported_3d_organ && !map.contains_key(oid) {
                    let burden = s["end_burden"].as_f64().unwrap_or(0.0).clamp(0.0, 1.0);
                    let res_abs = s["resistant_reemergence_series"]
                        .as_array()
                        .and_then(|a| a.last())
                        .and_then(|n| n.as_f64())
                        .unwrap_or(0.0);
                    let burden_01 = round4(burden);
                    let res_01 = if burden <= 1e-6 {
                        0.0
                    } else {
                        round4((res_abs / burden).clamp(0.0, 1.0))
                    };
                    let phase_01 = if burden_01 <= 0.0 {
                        0.0
                    } else {
                        round4((horizon_days.max(0.0) / 18.0).fract().clamp(0.0, 1.0))
                    };
                    map.insert(
                        oid.to_owned(),
                        wire::tile!({
                            "organ_id": oid,
                            "caf_activation": round4((0.55 * burden).clamp(0.0, 1.0)),
                            "ecm_stiffness": round4((0.40 * burden).clamp(0.0, 1.0)),
                            "bm_integrity": round4((1.0 - 0.50 * burden).clamp(0.2, 1.0)),
                            "vessel_density": round4((0.45 + 0.45 * burden).clamp(0.15, 1.0)),
                            "vascular_leakiness": round4((0.35 * burden).clamp(0.0, 1.0)),
                            "t_cell_infiltration": round4((1.0 - 0.40 * burden).clamp(0.1, 1.0)),
                            "micro_colony_burden": burden_01,
                            "resistant_fraction": res_01,
                            "mitotic_phase": phase_01,
                        }),
                    );
                }
            }
        }
    }

    // Direct native-to-3D retina L4 remodeling (strictly only keys accepted by tissue_remodel::Profile::parse!)
    map.insert(
        "retina".to_owned(),
        wire::tile!({
            "organ_id": "retina",
            "pericyte_loss": round4(dr_pericyte_loss.clamp(0.0, 1.0)),
            "retinal_neovasc": round4(dr_retinal_neovasc.clamp(0.0, 1.0)),
        }),
    );

    map
}

// ============================================================================
// 5. PUBLIC ENTRYPOINTS (PURE RUST + WASM)
// ============================================================================

// Illustrative pre-injury response adapter. Hold the pre-trauma host snapshot
// fixed, sample existing medication courses at the injury boundary and never
// use blood loss or the post-trauma PK output as a cause of the same injury.
fn trauma_impairment(
    req: &LivingBodyRequest,
    pgx: &pk_barrier::PharmacogenomicsInput,
    pre_injury: &pk_barrier::ClosedLoopClinicalState,
) -> Result<(f64, f64), String> {
    let elapsed = req
        .trauma
        .penetrating
        .as_ref()
        .map(|p| p.elapsed_minutes)
        .into_iter()
        .chain(req.trauma.blunt_impact.as_ref().map(|p| p.elapsed_minutes))
        .map(|t| t.unwrap_or(req.horizon_days * 1440.))
        .reduce(f64::max);
    let boundary = if req.single_owner_pgx {
        let Some(minutes) = elapsed else {
            return Ok((0., 0.));
        };
        (req.horizon_days - minutes / 1440.).max(0.)
    } else {
        req.horizon_days
    };
    let active: Vec<_> = if req.single_owner_pgx {
        req.drugs
            .iter()
            .map(|d| (d.id.as_str(), ddi_drive(d, boundary, effective_drug_scale_at(d, boundary))))
            .filter(|(_, eff)| *eff > 0.)
            .collect()
    } else {
        Vec::new()
    };
    let response = |drug: &str, dose| -> Result<pk_barrier::DrugPkPdResult, String> {
        let bp = pk_barrier::lookup_drug_biophysics(drug).ok_or("missing trauma PK route")?;
        let (ddi, _) = pk_barrier::compute_ddi_for_victim_at(
            bp.id,
            bp.cyp_pathway,
            bp.pgp_efflux,
            bp.is_oral_route(),
            &active,
            (&req.drugs, boundary),
        );
        let gut = pk_barrier::GutFirstPassInput {
            gut_cyp3a4_scale: req.systemic_clinical.gut_cyp3a4_scale,
            gut_pgp_scale: req.systemic_clinical.gut_pgp_scale,
            microbiome_drug_metab_scale: req.systemic_clinical.microbiome_drug_metab_scale,
            // The post-injury meal state is not a pre-injury observation.
            ..Default::default()
        };
        pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
            drug, dose, "liver", pre_injury, pgx, 0., 1., gut, ddi,
        )?
        .ok_or_else(|| "unsupported pre-injury response".into())
    };
    // Compute continuous anticoagulation & antiplatelet haemostasis impairment (exact 0.0 when no
    // anticoagulant/antiplatelet drug or coagulation inhibitor is active -> 100% bit-exact legacy!).
    let mut u_warf = 0.0_f64;
    let mut u_clop = 0.0_f64;
    let mut u_asp = 0.0_f64;
    for d in &req.drugs {
        let eff = effective_drug_scale_at(d, boundary);
        if eff <= 0.0 {
            continue;
        }
        match d.id.as_str() {
            "warfarin" => {
                if req.single_owner_pgx {
                    // Invert the PK model's INR = 1 / residual clotting activity.
                    let inr = response(&d.id, eff)?
                        .warfarin_inr
                        .ok_or("missing pre-injury INR")?;
                    u_warf = (1. - 1. / inr).clamp(0., 1.);
                    continue;
                }
                let (cyp2c9_mult, vkor_mult) = {
                    let c9 = match req.pharmacogenomics.cyp2c9_phenotype.trim().to_ascii_uppercase().as_str() {
                        "PM" => 1.45,
                        "IM" => 1.18,
                        _ => 1.0,
                    };
                    let vk = match req.pharmacogenomics.vkorc1_sensitivity.trim().to_ascii_uppercase().as_str() {
                        "HIGH" | "SENSITIVE" | "AA" => 1.30,
                        "INTERMEDIATE" | "AG" | "GA" => 1.12,
                        _ => 1.0,
                    };
                    (c9, vk)
                };
                let drive = eff * cyp2c9_mult * vkor_mult;
                u_warf = u_warf.max((drive / (0.45 + drive)).clamp(0.0, 0.96));
            }
            "clopidogrel" => {
                if req.single_owner_pgx {
                    // P2Y12 occupancy already includes genotype, dose and perpetrator effects.
                    u_clop = (response(&d.id, eff)?.target_occupancy_pct / 100.).clamp(0., 1.);
                    continue;
                }
                let cyp2c19_mult = {
                    match req.pharmacogenomics.cyp2c19_phenotype.trim().to_ascii_uppercase().as_str() {
                        "PM" => 0.22,
                        "IM" => 0.68,
                        "UM" => 1.15,
                        _ => 1.0,
                    }
                };
                let drive = eff * cyp2c19_mult;
                u_clop = u_clop.max((0.68 * drive / (0.40 + drive)).clamp(0.0, 0.85));
            }
            "aspirin" => {
                u_asp = u_asp.max((0.45 * eff / (0.35 + eff)).clamp(0.0, 0.60));
            }
            _ => {}
        }
    }
    let (u_xa, u_iia, u_hep) = if req.coagulation.enabled {
        (
            req.coagulation.xa_inhibitor_occupancy.clamp(0.0, 1.0),
            req.coagulation.thrombin_inhibitor_occupancy.clamp(0.0, 1.0),
            req.coagulation.heparin_effect.clamp(0.0, 1.0),
        )
    } else {
        (0.0, 0.0, 0.0)
    };
    let anticoag_impairment_01 = (1.0
        - (1.0 - u_warf) * (1.0 - 0.85 * u_xa) * (1.0 - 0.85 * u_iia) * (1.0 - 0.80 * u_hep))
        .clamp(0.0, 1.0);
    let antiplatelet_impairment_01 = (1.0 - (1.0 - u_clop) * (1.0 - u_asp)).clamp(0.0, 1.0);

    Ok((anticoag_impairment_01, antiplatelet_impairment_01))
}

#[allow(clippy::too_many_arguments)]
fn clinical_background(
    req: &LivingBodyRequest,
    is_male: bool,
    alv: f64,
    afib: f64,
    lvef: f64,
    lscar: f64,
    egfr: f64,
    age_mod: Option<ageing_senescence::AgeingClinicalModifiers>,
) -> pk_barrier::ClosedLoopClinicalState {
    let mut closed_loop = pk_barrier::ClosedLoopClinicalState::evaluate_with_ageing(
        is_male, alv, afib, lvef, lscar, egfr, 1.0, 1.0, age_mod,
    );
    let fio2 = req.acute_clinical.fio2_fraction.clamp(0.21, 1.0);
    if req.acute_clinical.viral_pneumonia_severity > 0.0 || (fio2 - 0.21).abs() > 1e-9 {
        let (ards_target_pao2, _, _, _) = acute_clinical::compute_ards_target_pao2_mmhg(
            req.acute_clinical.viral_pneumonia_severity,
            fio2,
        );
        closed_loop.apply_ards_target_pao2(ards_target_pao2);
    }
    let sys_deltas = systemic_clinical::compute_systemic_physio_deltas(&req.systemic_clinical);
    closed_loop.apply_systemic_deltas(
        sys_deltas.albumin_drop_g_dl,
        sys_deltas.hct_delta,
        sys_deltas.egfr_drop_ml_min,
    );
    let (mut menstrual_temp_d, mut menstrual_pv_d) =
        systemic_clinical::compute_menstrual_coupling(&req.systemic_clinical, is_male);
    if let Some(m) = age_mod {
        if !is_male {
            let taper = (1.0 - m.menopause_drive).clamp(0.0, 1.0);
            menstrual_temp_d *= taper;
            menstrual_pv_d *= taper;
        }
    }
    closed_loop.apply_menstrual_coupling(menstrual_temp_d, menstrual_pv_d);
    closed_loop
}

fn apply_trauma_deltas(
    closed_loop: &mut pk_barrier::ClosedLoopClinicalState,
    trauma_out: &trauma_biomech::TraumaBiomechOutput,
) {
    if trauma_out.pao2_drop_mmhg > 1e-6 {
        closed_loop.apply_pao2_drop(trauma_out.pao2_drop_mmhg);
    }
    if trauma_out.egfr_drop_ml_min.abs() > 1e-9 || trauma_out.hct_delta.abs() > 1e-9 {
        closed_loop.apply_systemic_deltas(0.0, trauma_out.hct_delta, trauma_out.egfr_drop_ml_min);
    }
}

#[allow(clippy::too_many_arguments)]
fn evaluate_closed_loop_and_trauma(
    req: &LivingBodyRequest,
    observed_bleed: Option<trauma_biomech::Haemorrhage>,
    is_male: bool,
    alv: f64,
    afib: f64,
    lvef: f64,
    lscar: f64,
    egfr: f64,
    age_mod: Option<ageing_senescence::AgeingClinicalModifiers>,
) -> Result<
    (
        pk_barrier::ClosedLoopClinicalState,
        trauma_biomech::TraumaBiomechOutput,
        Option<trauma_biomech::FractureHistory>,
    ),
    String,
> {
    let mut closed_loop = clinical_background(req, is_male, alv, afib, lvef, lscar, egfr, age_mod);
    let (anticoag_impairment_01, antiplatelet_impairment_01) =
        trauma_impairment(req, &req.pharmacogenomics, &closed_loop)?;
    // Baseline host modifiers only. Do not use later simulated physiology
    // or apply a second independent hazard to the same fracture.
    let mut trauma = req.trauma.clone();
    let supported = trauma.blunt_impact.is_none() && trauma.penetrating.as_ref()
        .is_some_and(|p| !p.intervention.trim().eq_ignore_ascii_case("fluids_blood"));
    let start = req.checkpoint.as_ref().and_then(|c| c.regional_brain.as_ref())
        .map_or_else(|| (req.elapsed_at_start()*86_400_000_000.).round() as u64, |c|c.elapsed_us);
    let origin = req.checkpoint.as_ref().and_then(|c|c.external_loss_origin_us).unwrap_or(start);
    if origin > start { return Err("external loss clock is in the future".into()); }
    if supported {
        let elapsed = ((start-origin) as f64 + (req.horizon_days * 86_400_000_000.).round()) / 60_000_000.;
        if let Some(p) = &mut trauma.penetrating {
            p.elapsed_minutes = Some(p.elapsed_minutes.unwrap_or(elapsed).min(elapsed));
        }
    }
    if observed_bleed.is_some() { trauma.haemorrhage = observed_bleed; }
    let saved_fracture = req.checkpoint.as_ref().and_then(|c| c.fracture_history.as_ref());
    let dt_us = (req.horizon_days * 86_400_000_000.0).round() as u64;
    let fracture_history = if let Some(b) = trauma.blunt_impact.as_mut() {
        let next_fh = if let Some(prev) = saved_fracture {
            let advanced = prev.advance(dt_us)?;
            b.elapsed_minutes = Some(advanced.elapsed_us as f64 / 60_000_000.0);
            Some(advanced)
        } else if trauma_biomech::is_fractured(b, is_male, req.inherited_cortical) {
            let initial_us = match b.elapsed_minutes {
                Some(em) => (em.clamp(0.0, 5_256_000.0) * 60_000_000.0).round() as u64,
                None => dt_us,
            };
            let smoker_at_entry =
                req.exposures.active_smoker && req.exposures.quit_day.map_or(true, |d| d > 0.0);
            let glycaemic_burden =
                ((req.exposures.chronic_hyperglycemia_mmol_l - 7.0) / 7.0).clamp(0.0, 1.0);
            Some(trauma_biomech::FractureHistory::new(
                b,
                initial_us,
                smoker_at_entry,
                glycaemic_burden,
            ))
        } else {
            None
        };
        if matches!(b.site.trim().to_ascii_lowercase().as_str(), "tibia" | "femur") {
            let ctx = b.fracture_context.get_or_insert_with(Default::default);
            if let Some(ref fh) = next_fh {
                ctx.smoker_at_entry = fh.smoker_at_entry;
                ctx.glycaemic_burden = fh.glycaemic_burden;
            } else {
                ctx.smoker_at_entry =
                    req.exposures.active_smoker && req.exposures.quit_day.map_or(true, |d| d > 0.0);
                ctx.glycaemic_burden =
                    ((req.exposures.chronic_hyperglycemia_mmol_l - 7.0) / 7.0).clamp(0.0, 1.0);
            }
        }
        next_fh
    } else {
        None
    };
    let mut trauma_out = trauma_biomech::evaluate_individual(
        &trauma,
        is_male,
        req.horizon_days,
        closed_loop.pao2_mmhg,
        anticoag_impairment_01,
        antiplatelet_impairment_01,
        req.elapsed_seconds.is_some(),
        req.inherited_cortical,
    );
    if req.single_owner_pgx
        && (req.trauma.penetrating.is_some() || req.trauma.blunt_impact.is_some())
    {
        trauma_out.json["pgx_adapter"] = json!({
            "evidence":"illustrative_pre_trauma_host_snapshot_at_first_injury_drug_schedule",
            "anticoagulation":anticoag_impairment_01,"antiplatelet":antiplatelet_impairment_01
        });
    }
    if supported {
        for (a,b,_) in &mut trauma_out.loss_intervals {
            *a += origin;
            *b += origin;
        }
        if !trauma_out.loss_intervals.is_empty() {
            // The shared volume solver now owns filtration and haematocrit.
            // Preserve the local estimate for comparison, never debit twice.
            trauma_out.hct_delta = 0.;
            trauma_out.egfr_drop_ml_min = 0.;
            trauma_out.json["circulation_scope"] = json!({
                "loss":"prescribed from local course into conserved blood compartments",
                "local_pressure_and_pulse":"isolated estimates, no feedback from combined circulation",
                "combined":"conservation_bus.snapshot.derived"
            });
        }
    } else {
        trauma_out.loss_intervals.clear();
        if trauma.penetrating.is_some() {
            trauma_out.json["circulation_scope"] = json!({
                "loss":"local only, combined injuries or fluid replacement are outside this transfer"
            });
        }
    }
    if observed_bleed.is_some() {
        // The live solver owns pressure-dependent filtration and concentration.
        trauma_out.egfr_drop_ml_min = 0.;
        trauma_out.hct_delta = 0.;
        trauma_out.json["haemorrhage"]["host_scope"] = json!(
            "External components only. Internal refill, Hct and pressure are local assay readouts. Replacement solutes are unspecified and unsupported."
        );
    } else if trauma.haemorrhage.is_some() {
        trauma_out.json["haemorrhage"]["host_scope"] = json!("standalone observation");
    }
    apply_trauma_deltas(&mut closed_loop, &trauma_out);
    Ok((closed_loop, trauma_out, fracture_history))
}

mod wire;
pub(crate) mod daily;
mod beta;
mod loops;
#[path = "hematopoiesis_turnover.rs"]
pub(crate) mod hematopoiesis;
mod mi_history;
mod liver_history;
mod renal_history;
mod regimen;
use regimen::{vascular_switch, RegimenWindows};

/// Scale a sex-specific reference rather than replacing its calibrated
/// cardiac index or clearance with a second population model.
#[derive(Clone, Copy)]
struct AdultSize {
    area: f64,
    mass: f64,
    lean: f64,
    adipose: f64,
}
impl AdultSize {
    fn from_request(req: &LivingBodyRequest, male: bool) -> Result<Self, String> {
        let (h0, m0): (f64, f64) = if male { (175., 73.) } else { (165., 60.) };
        let prior = req.checkpoint.as_ref().and_then(|c| c.ageing_v2.as_ref());
        let age = &req.ageing_senescence;
        let height = req.height_cm.or(age.adult_height_cm)
            .or_else(|| prior.and_then(|c| c.adult_height_cm)).unwrap_or(h0);
        let bsa = req.bsa_m2.or(age.bsa_m2).or_else(|| prior.and_then(|c| c.bsa_m2));
        if !(120. ..=230.).contains(&height) || bsa.is_some_and(|x| !(1. ..=3.2).contains(&x))
            || req.bmi.is_some_and(|x| !(12. ..=70.).contains(&x))
            || req.weight_kg.is_some_and(|x| !(30. ..=260.).contains(&x))
            || req.height_cm.zip(age.adult_height_cm).is_some_and(|(x,y)| x != y)
            || req.bsa_m2.zip(age.bsa_m2).is_some_and(|(x,y)| x != y) {
            return Err("invalid or conflicting adult anthropometry".into());
        }
        // Mosteller area (PMID 3657876) and Janmahasatian lean mass
        // (PMID 16176118), as in the adult cohort. One mass, never a
        // product of independent BMI, BSA and body-weight multipliers.
        let from_bmi = req.bmi.map(|x| x * (height * 0.01).powi(2));
        let mass = req.weight_kg.or(from_bmi)
            .or_else(|| bsa.map(|x| x * x * 3600. / height)).unwrap_or(m0);
        let area = (mass * height / 3600.).sqrt();
        if from_bmi.is_some_and(|x| (x - mass).abs() > 0.5)
            || bsa.is_some_and(|x| (x - area).abs() > 0.01)
            || !(1. ..=3.2).contains(&area)
            || !(12. ..=70.).contains(&(mass/(height * 0.01).powi(2))) {
            return Err("inconsistent adult BMI, BSA or weight".into());
        }
        let lean = |m:f64, h:f64| {
            let bmi = m / (0.01*h).powi(2);
            9270.*m / if male { 6680. + 216.*bmi } else { 8780. + 244.*bmi }
        };
        let relative = |x:f64| if (x-1.).abs() < 1e-12 { 1. } else { x };
        Ok(Self {
            area: relative(area / (m0*h0/3600.).sqrt()),
            lean: relative(lean(mass,height)/lean(m0,h0)),
            adipose: relative((mass-lean(mass,height))/(m0-lean(m0,h0))),
            mass: relative(mass/m0),
        })
    }

    fn apply(self, host: &mut pk_barrier::ClosedLoopClinicalState, bmr: f64) {
        // De-index filtration once. Thyroid flow affects digoxin via GFR
        // (PMC1674491), never via another drug-specific AUC multiplier.
        host.lean_ratio = self.lean;
        host.mass_ratio = self.mass;
        host.thyroid_turnover = bmr;
        host.gfr_ml_min *= self.area * bmr;
        host.cl_renal_scale *= self.area * bmr;
        let liver = self.lean.powf(0.75);
        host.portal_flow_ml_min *= liver;
        host.hepatic_blood_flow_ml_min *= liver;
        host.cl_hepatic_scale *= liver;
        host.demand_scale *= bmr;
    }
}
pub(crate) use wire::compact::to_string as encode_report;

fn run_single_subject_with_closed_loop(
    wire_out: &mut wire::Fields,
    eng: &ResearchEngine,
    req: &LivingBodyRequest,
    events: &[ValidatedMiEvent],
    strokes: &[ValidatedStrokeEvent],
    subject: &str,
    catalog_drugs: &[Value],
    all_drug_ids: &[&str],
) -> Result<(Value, pk_barrier::ClosedLoopClinicalState, Value), String> {
    let routine = daily::Clock::resolve(req,subject)?;
    let days = build_time_grid(
        req.horizon_days,
        events,
        strokes,
        req.exposures.quit_day,
        req.exposures.alcohol_quit_day,
    );
    let course = regulatory_course(req)?;
    // Only replay the tumour projection, never redeliver systemic doses.
    // A different prescription re-anchors at the saved mixture.
    let origin = course.and_then(|c| c.projection_origin());
    let projection_days = course.filter(|_| origin.is_some())
        .map_or(req.horizon_days, |c| c.course_days(req.horizon_days).min(3650.));
    let research_horizon = snap_research_horizon(projection_days);

    let (graph_genes, neuro_gene_overrides) = split_expression_inputs(eng, &req.genes)?;

    // Build forwarded ResearchEngine request (supports all 350 genes, 37 catalog drugs, signatures, microbiome)
    let mut r_obj = json!({
        "subject": subject,
        "horizon_days": research_horizon,
        "genes": graph_genes,
        "drugs": local_catalog(catalog_drugs, req.observation_day() - projection_days),
    });
    if (projection_days - research_horizon).abs() > 1e-9
        && (req.signature.is_some() || req.drugs.iter().any(|d| d.start_day > 0.0))
    {
        r_obj["exact_horizon_days"] = json!(projection_days);
    }
    forward_assay(req, &mut r_obj);
    if let Some(mix) = origin {
        r_obj["tumour_memory"] = json!(mix);
    }
    if req.dense_oncology_grid {
        r_obj["dense_oncology_grid"] = json!(true);
    }
    if let Some(ref sig) = req.signature {
        r_obj["signature"] = json!(sig);
    }
    if let Some(ref mp) = req.microbiome_preset {
        r_obj["microbiome_preset"] = json!(mp);
    }
    if let Some(fib) = req.diet_fiber_g_day.filter(|x| *x != 0.) {
        r_obj["diet_fiber_g_day"] = json!(fib);
    }
    let research_req_str = r_obj.to_string();
    let res = eng.host_projection(&research_req_str)?;

    // Extract propagated 350-gene log2 fold-changes + merge neuro-native overrides
    let mut gene_map: BTreeMap<&str, f64> = res["propagated_genes"]
        .as_array()
        .map(|arr| {
            arr.iter()
                .filter_map(|g| Some((g["symbol"].as_str()?, g["log2_fc"].as_f64()?)))
                .collect()
        })
        .unwrap_or_default();
    for (k, &v) in &neuro_gene_overrides {
        gene_map.insert(k, v);
    }
    let x = |sym: &str| -> f64 { gene_map.get(sym).copied().unwrap_or(0.0) };

    // Apply early-window (<4.5 h) alteplase reperfusion salvage to stroke events without affecting non-alteplase runs
    let has_alteplase = all_drug_ids.contains(&"alteplase");
    let effective_strokes: Vec<ValidatedStrokeEvent> = if has_alteplase && !strokes.is_empty() {
        strokes
            .iter()
            .map(|ev| {
                let mut e = ev.clone();
                e.reperfusion_delay_hours = brain_neuro::alteplase_effective_reperfusion_hours(
                    ev.reperfusion_delay_hours,
                    true,
                    req.neuro.alteplase_delay_hours,
                );
                e
            })
            .collect()
    } else {
        strokes.to_vec()
    };

    // Resolve optional single-owner environment_exposure PM2.5 timeline once (zero overhead when None!)
    let cp_lived_days = req.checkpoint.as_ref().map(|_| req.elapsed_at_start());
    let resolved_env = match req.environment_exposure {
        Some(ref cfg) => Some(cfg.resolve_for_horizon_at(req.horizon_days, cp_lived_days)?),
        None => None,
    };
    let pm25_series = resolved_env.as_ref().map(|x| &x.1);
    let restart = req.checkpoint.as_ref().and_then(|c| c.reserve_restart.as_ref());
    let reserve_clock = req.reserve_v2.as_ref().map(|u|
        u.clock(restart.map(|p| &p.clock), req.horizon_days, subject)).transpose()?;
    let reserve_exp = req.reserve_exposures();
    let saved = req.checkpoint.as_ref().and_then(|c| c.continuation.as_ref());
    let saved_lung_disp = restart.map(|p| p.lung).or_else(|| saved.and_then(|m| m.lung));
    let saved_vessel_disp = saved.and_then(|m| m.vessel);
    let saved_heart = saved.and_then(|m| m.heart);
    let saved_liver = saved.and_then(|m| m.liver);
    let saved_kidney = saved.and_then(|m| m.kidney);

    // 1. Pass-1 independent organ solves + live gut-liver microbiome axis
    let interval = req.interval();
    let start_us = interval.start_us;
    let dt_us = interval.duration_us;
    let observed = req.observation_day();
    let delayed = |d: &LivingDrugInput| dt_us > 0 && d.start_day > 0.
        && d.start_day < observed && d.dose_scale > 0.;
    // Co-medication can change the graph after an immediate prescription.
    let dated_vascular = req.drugs.iter().any(delayed)
        && req.drugs.iter().any(|d| vascular_switch(&d.id)
            && effective_drug_scale_at(d, observed) > 0.);
    let dated_graph = req.drugs.iter().any(|d| delayed(d)
        && !LIVING_BODY_NATIVE_DRUGS.contains(&d.id.as_str()));
    let regimen = (dated_graph || dated_vascular || req.ageing_senescence.enabled)
        .then(|| RegimenWindows::new(req, eng, &r_obj, pm25_series, interval)).transpose()?;
    let lung_plan = regimen.as_ref().filter(|plan| dated_graph && plan.changes_lung_drive());
    let mut lung_out = if let Some(plan) = lung_plan {
        plan.lungs(&reserve_exp, &days, &x, pm25_series, saved_lung_disp)?
    } else {
        simulate_lungs(&reserve_exp, &days, &x, pm25_series, saved_lung_disp)
    };
    let liver_course = liver_history::Course::new(req, events, strokes);
    let liver_base = simulate_liver(&reserve_exp, &days, all_drug_ids, 1.0, &x, saved_liver, liver_course.as_ref());
    let smoking = SmokingExposure::advance(req.checkpoint.as_ref().and_then(|cp| cp.smoking_exposure),
        &reserve_exp, start_us, dt_us)?;
    if smoking.total() > 0. {
        lung_out.smoking_mutation_multiplier = exposure_multiplier(smoking.total(), lung_out.pm25_excess);
        lung_out.json["exposures"]["effective_pack_years"] = json!(round3(smoking.total()));
        lung_out.json["current"]["smoking_mutation_multiplier"] = json!(lung_out.smoking_mutation_multiplier);
    }
    if reserve_exp.smoking_pack_years > 150. {
        lung_out.json["exposures"]["smoking_history_limit"] = json!({
            "requested_pack_years": reserve_exp.smoking_pack_years,
            "baseline_cap_pack_years": 150.
        });
    }
    let prior_mi = req.checkpoint.as_ref().and_then(|cp| cp.mi_pump);
    let deterministic = strokes.is_empty() && req.stochastic_seed.is_none()
        && req.checkpoint.as_ref().is_none_or(|cp| cp.stochastic_seed.is_none()
            && cp.regional_brain.as_ref().is_none_or(|b| b.lesions.is_empty()));
    // Decide from opening disease and exposure, never from terminal filtration.
    // Leave the separate no-infarct pressure course and its clock intact.
    let renal_mi_domain = deterministic && !reserve_exp.active_smoker
        && reserve_exp.smoking_pack_years == 0. && reserve_exp.pm25_ug_m3 <= 5.
        && !reserve_exp.protection.deficient() && pm25_series.is_none()
        && renal_history::pulmonary(lung_out.end_state).1 == 0.
        && req.checkpoint.as_ref().is_none_or(|cp| cp.irreversible_state.alveolar_loss_fraction <= 0.15);
    let events = if renal_mi_domain {
        &events[..events.partition_point(|e| e.day <= req.horizon_days)]
    } else { events };
    let coupled_mi = renal_mi_domain && (prior_mi.is_some()
        || events.iter().any(|e| e.occlusion_fraction > 0.));
    let event_free = deterministic && events.is_empty() && prior_mi.is_none()
        && saved_heart.is_none_or(|h| h.necrotic_cumulative_loss == 0. && h.replacement_scar == 0.);
    let schedule = if event_free || coupled_mi {
        renal_history::Schedule::new(&req.drugs, start_us, start_us + dt_us)
    } else { None };
    // The no-renal-load comparator also sees only drugs already started.
    let heart_base = if let Some(clock) = schedule.as_ref().filter(|_| coupled_mi) {
        heart_with_mi_course(events, &days, all_drug_ids, 0., &x, None, saved_heart,
            None, None, None, Some((start_us, clock)))
    } else {
        simulate_heart(events, &days, all_drug_ids, 0., &x, saved_heart)
    };
    let independent = mi_history::History::wall(start_us + dt_us, heart_base.end_state.lvef_proxy_pct(), Vec::new());
    let mut first = renal_history::History {
        start: start_us, end: start_us + dt_us, pump: &independent, schedule,
        pending: saved.and_then(|m| m.renal_window), samples: Vec::new(),
    };
    let mut kidney_base = if first.schedule.is_some() {
        integrate_kidney_timed(&req.exposures, &days, all_drug_ids, 0., &x, None,
            saved_kidney, None, Some(&mut first))
    } else {
        simulate_kidney(&req.exposures, &days, all_drug_ids, 0.0, &x, saved_kidney)
    };
    let vessel_out = if let Some(plan) = regimen.as_ref().filter(|_| dated_vascular) {
        plan.vessels(&req.exposures, &days, &x, pm25_series, saved_vessel_disp)?
    } else {
        simulate_vessels(&req.exposures, &days, all_drug_ids, &x, pm25_series, saved_vessel_disp)
    };
    // Incoming stroke dates use the local interval. Recover previous
    // events only from the validated regional ledger. Project the same
    // cumulative injury into both the organ and the neurophysiology.
    let past = req.checkpoint.as_ref().and_then(|cp| cp.regional_brain.as_ref())
        .filter(|cp| !cp.lesions.is_empty());
    let offset = past.map_or(0., |cp| cp.elapsed_us as f64 / 86_400_000_000.);
    let mut stroke_history = Vec::new();
    if let Some(cp) = past {
        cp.validate()?;
        for e in &cp.lesions {
            stroke_history.push(ValidatedStrokeEvent {
                day: (e.onset_ms as f64 / 86_400_000.).min(offset),
                territory_idx: e.territory,
                territory_name: *STROKE_TERRITORY_NAMES.get(e.territory).ok_or("invalid stroke territory")?,
                occlusion_fraction: e.occlusion,
                reperfusion_delay_hours: e.release_ms.checked_sub(e.onset_ms)
                    .ok_or("invalid stroke interval")? as f64 / 3_600_000.,
            });
        }
    }
    stroke_history.extend(effective_strokes.iter().filter(|e| e.day <= req.horizon_days)
        .cloned().map(|mut e| { e.day += offset; e }));
    stroke_history.sort_by(|a,b|a.day.total_cmp(&b.day));
    let brain_out = if past.is_some() {
        // Include requested observation times exactly, then expose just
        // this segment's series. Do not send old events back to the ledger.
        let mut times = build_time_grid(offset, &[], &stroke_history, None, None);
        times.pop();
        let prefix = times.len();
        times.extend(days.iter().map(|t| t + offset));
        let mut result = simulate_brain(&stroke_history, &times, &vessel_out);
        if let Some(series) = result.json["series"].as_object_mut() {
            for values in series.values_mut().filter_map(Value::as_array_mut) {
                if values.len() != times.len() { return Err("incomplete stroke history".into()); }
                values.drain(..prefix);
            }
        }
        result
    } else {
        simulate_brain(&stroke_history, &days, &vessel_out)
    };
    let mut gut_axis = evaluate_gut_liver_axis(
        subject,
        req.microbiome_preset.as_deref(),
        req.diet_fiber_g_day,
        req.microbiome_exchange,
        routine.as_ref().is_some_and(|c| c.unified_nutrition()),
    )?;
    let but = gut_axis.community.butyrate(gut_axis.diet_fiber_g_day,req.microbiome_exchange);
    // Pass-2 gut -> liver LPS coupling ONLY when portal LPS deviates from healthy 1.0
    let base_liver_scar = liver_base.end_state.total_fibrosis_scar();
    let mut liver_out = if (gut_axis.portal_lps_endotoxin_fold - 1.0).abs() > 1e-4 {
        simulate_liver(
            &reserve_exp,
            &days,
            all_drug_ids,
            gut_axis.portal_lps_endotoxin_fold,
            &x,
            saved_liver,
            liver_course.as_ref(),
        )
    } else {
        liver_base
    };
    let mut gut_to_liver_fibrosis_delta =
        round4(liver_out.end_state.total_fibrosis_scar() - base_liver_scar);

    // Optional stateful LifeCheckpoint monotone irreversible organ floors (zero overhead when None!)
    let cp_irrev = req.checkpoint.as_ref().map(|c| &c.irreversible_state);
    let lv_floor = req.checkpoint.as_ref().map_or(0., LivingCheckpoint::lv_floor);
    let apply_kidney_floor = |k: &mut KidneySimOutput, min_neph: f64| {
        let floor = min_neph.clamp(0.0, 1.0);
        if floor > 0.0 && k.end_state.nephron_loss_fraction < floor {
            k.end_state.nephron_loss_fraction = floor;
            if let Some(cur) = k.json.get_mut("current").and_then(|v| v.as_object_mut()) {
                cur.insert(
                    "nephron_loss_fraction".into(),
                    json!(round4(k.end_state.nephron_loss_fraction)),
                );
                cur.insert("tubular_atrophy".into(), json!(round4(k.end_state.tubular_atrophy())));
                cur.insert("egfr_proxy_ml_min".into(), json!(round3(k.end_state.egfr_proxy_ml_min())));
            }
        }
    };
    if let Some(ir) = cp_irrev {
        let max_alv = (1.0 - ir.alveolar_loss_fraction).clamp(0.15, 1.0);
        if lung_out.end_state.alveolar_integrity > max_alv {
            lung_out.end_state.alveolar_integrity = max_alv;
            if let Some(cur) = lung_out.json.get_mut("current").and_then(|v| v.as_object_mut()) {
                cur.insert("alveolar_integrity".into(), json!(round4(max_alv)));
                cur.insert(
                    "alveolar_destruction".into(),
                    json!(round4((1.0 - max_alv).clamp(0.0, 1.0))),
                );
                cur.insert("fev1_proxy_pct".into(), json!(round3(lung_out.end_state.fev1_proxy_pct())));
            }
        }
        apply_kidney_floor(&mut kidney_base, ir.nephron_loss_fraction);
    }
    let apply_liver_floor = |liver_out: &mut LiverSimOutput| {
        let Some(ir) = cp_irrev else { return; };
        let min_f4 = ir.liver_fibrosis_f4.clamp(0.0, 1.0);
        if min_f4 > 0.0 && liver_out.end_state.irreversible_cirrhosis_scar < min_f4 {
            liver_out.end_state.irreversible_cirrhosis_scar = min_f4;
            if let Some(cur) = liver_out.json.get_mut("current").and_then(|v| v.as_object_mut()) {
                cur.insert(
                    "irreversible_cirrhosis_scar".into(),
                    json!(round4(liver_out.end_state.irreversible_cirrhosis_scar)),
                );
                cur.insert(
                    "total_fibrosis_scar".into(),
                    json!(round4(liver_out.end_state.total_fibrosis_scar())),
                );
                cur.insert(
                    "fibrosis_stage_numeric".into(),
                    json!(round3(liver_out.end_state.fibrosis_stage_numeric())),
                );
                cur.insert(
                    "fibrosis_stage_label".into(),
                    json!(liver_out.end_state.fibrosis_stage_label()),
                );
                cur.insert(
                    "sinusoid_capillarization".into(),
                    json!(round4(liver_out.end_state.sinusoid_capillarization())),
                );
                cur.insert(
                    "portal_hypertension_index".into(),
                    json!(round4(liver_out.end_state.portal_hypertension_index())),
                );
            }
        }
    };
    apply_liver_floor(&mut liver_out);

    // 2. Cross-organ emergent feedback cascades (strictly zero at healthy baseline!)
    // (A) Cardiopulmonary / Cor Pulmonale (Chaouat 2008 PMID 18978137; Weitzenblum 2003 PMID 12527688)
    let (pvr_fold, rv_strain_index) = renal_history::pulmonary(lung_out.end_state);
    let cor_pulmonale_risk = rv_strain_index >= 0.35;

    // (B) Bidirectional Cardiorenal Syndrome (Ronco et al. 2008 JACC PMID 19007588):
    //   - CRS Type 2 (Heart -> Kidney): chronic low LVEF (<50%) drives renal hypoperfusion/congestion.
    //   - CRS Type 4 (Kidney -> Heart): chronic CKD (eGFR <65) drives volume/uremic wall stress.
    let base_lvef = heart_base.end_state.lvef_proxy_pct();
    let base_egfr = kidney_base.end_state.egfr_proxy_ml_min();
    let base_dil = heart_base.end_state.ventricular_dilation_index;

    let crs2_hypoperfusion = renal_history::hypoperfusion(base_lvef);

    let crs4_cardiac_load = renal_wall_load(base_egfr);
    let cp_cardiac_load = 0.22 * rv_strain_index;

    // Pass-2 coupled solves ONLY when cross-organ drive is nonzero (zero overhead + bit-exact when uncoupled!)
    // The chronic model specifies the wall-load coefficient at observation
    // time. Saving a preview must not turn that observation into a change
    // of therapy. Reconstruct the left state for the updated coefficient on
    // an unchanged, deterministic, event-free course only. An MI, new
    // exposure, treatment change or legacy save uses the actual saved state.
    let load_course = if req.ageing_senescence.enabled && events.is_empty()
        && req.stochastic_seed.is_none() && req.environment_exposure.is_none()
        && req.exposures.quit_day.is_none() && req.exposures.alcohol_quit_day.is_none()
        && (req.emit_checkpoint || saved.is_some()) {
        selection_context(req).map(|key| crate::sha256::sha256_hex(
            format!("{key}:{:?}", req.exposures).as_bytes()
        )).filter(|key| req.checkpoint.is_none() || saved.and_then(|m| m.load_course.as_ref()) == Some(key))
    } else { None };
    let load_origin = |load| {
        // Even without an open wall step, reconstructing an old prefix on a
        // different knot partition can change scar on a zero-duration read.
        if req.horizon_days == 0. {
            return saved_heart;
        }
        if load_course.is_some() && saved_heart.is_some() && req.elapsed_at_start() > 0. {
            let prefix = build_time_grid(req.elapsed_at_start(), &[], &[], None, None);
            Some(simulate_heart(&[], &prefix, all_drug_ids, load, &x, None).end_state)
        } else { saved_heart }
    };
    let mut mi_course = if coupled_mi {
        Some(mi_history::Course::new(start_us, dt_us, events, prior_mi, saved, &req.exposures, first.schedule.clone())?)
    } else { None };
    let heart_crs4_only = if let Some(path) = mi_course.as_mut() {
        let mut local = events.to_vec();
        for e in &mut local {
            e.day = (e.day * 86_400_000_000.).round() / 86_400_000_000.;
        }
        Some(heart_with_mi_course(&local, &days, all_drug_ids, 0., &x,
            None, saved_heart, None, None, Some(path), None))
    } else if crs4_cardiac_load > 1e-9 {
        Some(simulate_heart(events, &days, all_drug_ids, crs4_cardiac_load, &x, load_origin(crs4_cardiac_load)))
    } else {
        None
    };
    let mut crs4_dil_val = heart_crs4_only
        .as_ref()
        .map(|h| h.end_state.ventricular_dilation_index)
        .unwrap_or(base_dil);
    let total_extra_heart_load = crs4_cardiac_load + cp_cardiac_load;
    let mut heart_out = if coupled_mi || total_extra_heart_load > 1e-9 {
        if cp_cardiac_load <= 1e-9 {
            heart_crs4_only.unwrap()
        } else {
            simulate_heart(events, &days, all_drug_ids, total_extra_heart_load, &x, load_origin(total_extra_heart_load))
        }
    } else {
        heart_base
    };

    if let Some(hold) = prior_mi {
        hold.resume(&mut heart_out)?;
    }

    let endpoint_wall = mi_course.as_ref().and_then(|c| c.endpoint_wall)
        .filter(|_| crs4_cardiac_load > 1e-9);
    let mi_pump = if let Some(course) = mi_course {
        course.history
    } else {
        mi_history::History::sample(
            start_us, dt_us, prior_mi, saved_heart,
            heart_out.end_state.lvef_proxy_pct(), events, all_drug_ids, total_extra_heart_load, &x,
        )?
    };

    // Use the same infarct and recovery dates as the pressure-volume
    // adapter. The LV at observation is not the prior renal insult.
    let reuse = !coupled_mi && first.schedule.is_some() && crs2_hypoperfusion <= 1e-9;
    // At onset the observation still owns the pre-event renal preview.
    // Close it only on the first positive interval under the new pump.
    let new_pump = coupled_mi && dt_us > 0 && (prior_mi.is_some_and(|p| p.pump_edge(start_us))
        || events.iter().any(|e| e.occlusion_fraction > 0. && (e.day * 86_400_000_000.).round() == 0.));
    let mut renal_course = if reuse {
        first
    } else {
        renal_history::History {
            start: start_us, end: start_us + dt_us, pump: &mi_pump, schedule: first.schedule,
            pending: saved.and_then(|m| m.renal_window).filter(|_| !new_pump), samples: Vec::new(),
        }
    };
    let mut kidney_out = if reuse {
        kidney_base
    } else if !mi_pump.knots.is_empty()
        || kidney_base.end_state != saved_kidney.unwrap_or_else(KidneyState::healthy)
        || renal_course.pending.is_some() || crs2_hypoperfusion > 1e-9 {
        integrate_kidney_timed(&req.exposures, &days, all_drug_ids, crs2_hypoperfusion,
            &x, None, saved_kidney, None, Some(&mut renal_course))
    } else {
        kidney_base
    };
    if let Some(ir) = cp_irrev {
        apply_kidney_floor(&mut kidney_out, ir.nephron_loss_fraction);
    }
    // A pulmonary load must not send the final kidney state back to admission.
    // Sample both inputs from the first interval, even before either threshold.
    let mut wall_pressure = saved.and_then(|m| m.wall_pressure.clone()).filter(|_| dt_us == 0);
    let pulmonary_path = cp_cardiac_load > 1e-9 || reserve_exp.active_smoker
        || reserve_exp.smoking_pack_years > 0. || reserve_exp.pm25_ug_m3 > 5.
        || reserve_exp.protection.deficient() || pm25_series.is_some();
    let wall_pump = if (crs4_cardiac_load > 1e-9 || pulmonary_path)
        && (!pulmonary_path || req.checkpoint.as_ref().is_none_or(|cp| cp.stochastic_seed.is_none()))
        && events.is_empty() && prior_mi.is_none() && !renal_course.samples.is_empty()
        && saved_heart.is_none_or(|h| h.necrotic_cumulative_loss == 0. && h.replacement_scar == 0.)
        && heart_out.end_state.replacement_scar == 0. && req.stochastic_seed.is_none() {
        let pulmonary_loads = if pulmonary_path {
            let (loads, hold) = renal_history::pressure_trace(
                &renal_course, &reserve_exp, &x, lung_out.initial, pm25_series, saved,
            );
            if dt_us > 0 { wall_pressure = hold; }
            loads
        } else { Vec::new() };
        let mut path = renal_history::WallPath {
            kidney: &mut renal_course, prior: saved.and_then(|m| m.renal_window), lv: Vec::new(),
            pulmonary_loads, renal_dilation: base_dil,
        };
        heart_out = integrate_heart_course(events, &days, all_drug_ids, crs4_cardiac_load,
            &x, None, saved_heart, None, Some(&mut path));
        crs4_dil_val = path.renal_dilation;
        Some(mi_history::History::wall(start_us + dt_us, heart_out.end_state.lvef_proxy_pct(), path.lv))
    } else { None };
    // Check the actual final trajectory, including the wall-pressure pass.
    // Never synthesize replacement scar or consume viable muscle to fit a floor.
    if heart_out.end_state.total_scar_fraction() < lv_floor {
        return Err("projected LV scar below saved floor".into());
    }
    let mi_pump = wall_pump.as_ref().unwrap_or(&mi_pump);
    let heart_to_kidney_egfr_delta = round3(kidney_out.end_state.egfr_proxy_ml_min() - base_egfr);
    let kidney_to_heart_dilation_delta = if crs4_cardiac_load > 1e-9 {
        round4((crs4_dil_val - base_dil).max(0.0))
    } else {
        0.0
    };
    let cp_to_heart_dilation_delta = if cp_cardiac_load > 1e-9 {
        round4((heart_out.end_state.ventricular_dilation_index - base_dil - kidney_to_heart_dilation_delta).max(0.0))
    } else {
        0.0
    };

    // Preliminary clinical drive cannot use future epithelial exposures.
    let liver_scar = liver_out.end_state.total_fibrosis_scar();

    // 5. Closed-loop clinical physiology, Section E trauma & GI Peristalsis / Gastric Breakdown
    // Compute cheap immutable age-only clinical modifiers UPSTREAM when ageing is enabled
    // (None when disabled -> 100% bit-exact legacy physiology, PK, micro-PK, and tiles!).
    let migration_day = start_us as f64 / 86_400_000_000.;
    let migration_origin = req.checkpoint.as_ref()
        .filter(|c| req.ageing_senescence.enabled && c.ageing_v2.is_none())
        .map(|c| c.age_years - migration_day / 365.25);
    if migration_origin.is_some_and(|a| !(18.0..=100.0).contains(&a)) {
        return Err("V1 history cannot be represented on the adult V2 age timeline".into());
    }
    let age_mod_end = if req.ageing_senescence.enabled {
        let start_age = req
            .checkpoint
            .as_ref()
            .map(|c| {
                c.ageing_v2
                    .as_ref()
                    .map(|v2| v2.age_origin_years + v2.elapsed_days / 365.25)
                    .unwrap_or(c.age_years)
            })
            .unwrap_or(req.ageing_senescence.baseline_age_years);
        // During scheduled heat replay, derive age once from the absolute
        // microsecond clock. Adding a fractional day to a rounded age at
        // each save changes the last bits of GFR and filtered volume.
        let end_age = if req.systemic_homeostasis_t2.heat_loss.history.is_empty() {
            start_age + req.horizon_days / 365.25
        } else {
            const US_DAY: f64 = 86_400_000_000.;
            let (origin, prior_days) = req.checkpoint.as_ref()
                .and_then(|c| c.ageing_v2.as_ref())
                .map_or((start_age, 0.), |v| (v.age_origin_years, v.elapsed_days));
            let us = (prior_days * US_DAY).round() + (req.horizon_days * US_DAY).round();
            origin + us / US_DAY / 365.25
        }.clamp(18.0, 100.0);
        let fmp_opt = req
            .ageing_senescence
            .final_menstrual_period_age_years
            .or_else(|| {
                req.checkpoint
                    .as_ref()
                    .and_then(|c| c.ageing_v2.as_ref().and_then(|v2| v2.fmp_age_years))
            });
        Some(ageing_senescence::age_clinical_modifiers_at(
            end_age,
            subject == "male_ref",
            fmp_opt,
        ))
    } else {
        None
    };

    let explicit_bleed = loops::explicit_course(req, start_us, dt_us)?;
    let (mut closed_loop, trauma_out, fracture_history) = evaluate_closed_loop_and_trauma(
        req,
        explicit_bleed.map(|course| course.observed(start_us + dt_us)),
        subject == "male_ref",
        lung_out.end_state.alveolar_integrity,
        lung_out.end_state.airway_fibrosis,
        heart_out.end_state.lvef_proxy_pct(),
        liver_scar,
        kidney_out.end_state.egfr_proxy_ml_min(),
        age_mod_end,
    )?;
    let semaglutide = req.drugs.iter().find(|d| d.id == "semaglutide");
    let ibs_d_active = req
        .microbiome_preset
        .as_deref()
        .map(|p| p.eq_ignore_ascii_case("ibs_d"))
        .unwrap_or(false);
    // Replay the single GI challenge on its physical microsecond clock.
    // Fixed elapsed_minutes is an observation time, never a repeated bolus.
    let male = subject == "male_ref";
    let size = AdultSize::from_request(req, male)?;
    let origin_age = req.checkpoint.as_ref().and_then(|c| c.ageing_v2.as_ref())
        .map_or(migration_origin.unwrap_or(req.ageing_senescence.baseline_age_years), |v| v.age_origin_years);
    let innate = innate_course(req, male, start_us, dt_us, gut_axis.portal_lps_endotoxin_fold,
        size.adipose, origin_age)?;
    let trauma_ext_blood_loss_ml = trauma_out.json["penetrating"]["cumulative_blood_loss_ml"]
        .as_f64()
        .unwrap_or(0.0)
        .max(0.0);
    let trauma_fracture_blood_loss_ml = trauma_out.json["blunt_impact"]["fracture_compartment_blood_loss_ml"]
        .as_f64()
        .unwrap_or(0.0)
        .max(0.0);
    let trauma_gross_blood_loss_ml = trauma_out.json["total_gross_blood_loss_ml"]
        .as_f64()
        .unwrap_or(trauma_ext_blood_loss_ml + trauma_fracture_blood_loss_ml)
        .max(0.0);
    // U1 does not model dated red-cell boundaries. Check delivered amounts,
    // including a course inherited from the checkpoint, not a pending order.
    if req.iron_v2.is_some() {
        let h = &trauma_out.json["haemorrhage"];
        if h["whole_blood_loss_ml"].as_f64().unwrap_or(0.) > 0.
            || h["packed_rbc_infused_ml"].as_f64().unwrap_or(0.) > 0.
        {
            return Err("U1 needs an exposure history for acute bleeding or packed red cells".into());
        }
    }
    let trauma_icp_excess = ((trauma_out.json["blunt_impact"]["cranial_tbi"]["icp_mmhg"]
        .as_f64()
        .unwrap_or(10.0)
        - 15.0)
        .max(0.0)
        / 30.0)
        .clamp(0.0, 1.0);
    let trauma_stress = ((trauma_gross_blood_loss_ml / 2000.0).clamp(0.0, 1.0))
        .max(trauma_icp_excess)
        .clamp(0.0, 1.0);
    let adrenal = match (&req.reserve_v2, &reserve_clock) {
        (Some(u), Some(clock)) => u.adrenal(clock.elapsed_us)?,
        _ => None,
    };
    let elapsed_us = start_us + dt_us;
    // The caller may supply the exposure age for a standalone window.
    // On resume it is a cross-check, never an additional elapsed interval.
    // HPT (thyroid) and HPA (adrenal) keep separate saved ages so a late
    // adrenal challenge under pre-existing thyroid is never backdated.
    let saved_hpt = req.checkpoint.as_ref().and_then(|c| c.axes_age_us);
    let saved_hpa = req.checkpoint.as_ref().and_then(|c| c.hpa_age_us);
    let mut axis_input = req.endocrine_axes.clone();
    let explicit_age = axis_input.elapsed_us_at_start;
    let max_saved_age = start_us.saturating_add(3650 * 86_400_000_000);
    if saved_hpt.is_some_and(|age| age > max_saved_age)
        || saved_hpa.is_some_and(|age| age > max_saved_age)
    {
        return Err("invalid saved exposure age".into());
    }
    if explicit_age != 0
        && (saved_hpt.is_some_and(|age| age != explicit_age)
            || saved_hpa.is_some_and(|age| age != explicit_age))
    {
        return Err("endocrine age conflicts with saved exposure clock".into());
    }
    let has_saved_clock = saved_hpt.is_some() || saved_hpa.is_some();
    let age_at_entry = saved_hpt.unwrap_or(if has_saved_clock { 0 } else { explicit_age });
    let hpa_at_entry = saved_hpa.unwrap_or(if has_saved_clock { 0 } else { explicit_age });
    let age_end = age_at_entry.checked_add(dt_us).ok_or("axis clock overflow")?;
    let hpa_end = hpa_at_entry.checked_add(dt_us).ok_or("axis clock overflow")?;
    if age_at_entry > max_saved_age || hpa_at_entry > max_saved_age {
        return Err("invalid saved exposure age".into());
    }
    axis_input.elapsed_us_at_start = 0;
    let axes_at = |sepsis_sev, us: u64, reserve: Option<&u5::AdrenalResult>| endocrine_axes::evaluate_with_reserve(
        &axis_input,
        endocrine_axes::EndocrineContext {
            is_male: subject == "male_ref",
            horizon_days: age_end.saturating_sub(elapsed_us.saturating_sub(us)) as f64 / 86_400_000_000.,
            sepsis_severity: sepsis_sev,
            trauma_stress,
        },
        Some(hpa_end.saturating_sub(elapsed_us.saturating_sub(us)) as f64 / 86_400_000_000.),
        reserve,
    );
    // Resolve the untreated input before clearance and the PV beat. If
    // antibiotics alter the sepsis trajectory, re-evaluate after the acute
    // challenge for downstream immune readouts.
    let initial_sepsis = req.acute_clinical.bacterial_sepsis_inoculum;
    let early_axes = axes_at(initial_sepsis, elapsed_us, adrenal.as_ref());
    let axes_active = early_axes.active;
    let axes = &req.endocrine_axes;
    let thyroid = axes.hypothyroid_severity + axes.hyperthyroid_severity
        + axes.levothyroxine_load + axes.methimazole_load > 0.;
    let bmr = if thyroid { early_axes.bmr_fold } else { 1. };
    // An indexed filtration challenge sets capacity once. Its own BSA
    // converts to absolute clearance; never rescale it by the adult-size
    // adjustment. The active solver can subsequently reduce this capacity.
    let indexed_capacity = req.excretion.renal().and_then(|r|r.indexed_gfr)
        .map(|g|g.ml_min_per_1_73m2 * g.bsa_m2 / 1.73);
    let reference_gfr = indexed_capacity.unwrap_or(closed_loop.gfr_ml_min * size.area);
    // Keep the structural history even without an infarct. Endpoint
    // filtration belongs to the readout, never to earlier fluid transfers.
    // Apply the existing clinical modifiers to each structural GFR.
    // The active bus owns the age clock and any timed thyroid change.
    for (_, gfr) in &mut renal_course.samples {
        let mut host = clinical_background(req, male, lung_out.end_state.alveolar_integrity,
            lung_out.end_state.airway_fibrosis, heart_out.end_state.lvef_proxy_pct(),
            liver_scar, *gfr, age_mod_end);
        apply_trauma_deltas(&mut host, &trauma_out);
        *gfr = host.gfr_ml_min * size.area;
    }
    size.apply(&mut closed_loop, bmr);
    if let Some(gfr) = indexed_capacity {
        closed_loop.gfr_ml_min = gfr;
        closed_loop.cl_renal_scale = gfr / 105.;
    }
    let liver_scale = size.lean.powf(0.75);
    let filtration_before_acute = closed_loop.cl_renal_scale;
    let mut lobular_memory = liver_lobule::Memory::load(req);
    let q_liver = (closed_loop.hepatic_blood_flow_ml_min - closed_loop.portal_flow_ml_min)
        * req.biliary_and_hepatic_detox.hepatic_arterial_flow_scale
        + closed_loop.portal_flow_ml_min * (1.-req.biliary_and_hepatic_detox.portosystemic_shunt_fraction);
    let apap = lobular_memory.acute(req, subject=="male_ref", q_liver, all_drug_ids)?;
    let apap_episode=lobular_memory.apap_drive(start_us+dt_us);
    let prior_clinical=closed_loop;
    let (mut local_clock, prior_heat_us) = exchange_clock(req)?;
    // Only a synchronized heat prescription can transfer a timed drink.
    // A separate assay may already have covered time outside this life.
    let heat_order = &req.systemic_homeostasis_t2.heat_loss;
    // Separate local assays have no authority over circulating fuel. Build
    // one history on the host time axis, including for intermediate solves.
    let bouts = match &local_clock {
        Some(clock) if !clock.independent_work && clock.us <= elapsed_us =>
            heat_order.cycling_bouts(elapsed_us - clock.us, male),
        _ => Vec::new(),
    };
    let automatic = !bouts.is_empty() || routine.as_ref().is_some_and(daily::Clock::has_contractions);
    let meal_effort = req.gi_transit.elapsed_minutes.is_none() && req.gi_transit.exercise_pct_vo2max > 0.;
    let manual = req.conservation_bus.is_some_and(|b| b.metabolism.exercise > 0.);
    if (automatic && (manual || meal_effort)) || (manual && meal_effort) {
        return Err("conflicting exercise inputs: choose timed activity, metabolism.exercise or gi_transit.exercise_pct_vo2max".into());
    }
    let fluid = req.conservation_bus.and_then(|b| b.fluid_closure).filter(|c| c.enabled);
    let skin = if fluid.is_some() && heat_order.physical_request() {
        let clock = local_clock.as_ref().filter(|c| c.us <= elapsed_us
            && c.us.checked_sub(prior_heat_us) == Some(dt_us))
            .ok_or("fluid_closure requires a synchronized thermal window")?;
        let ctx = systemic_homeostasis_t2::SystemicHomeostasisT2Context {
            is_male: male, gfr_ml_min: prior_clinical.gfr_ml_min, albumin_g_dl: prior_clinical.albumin_g_dl,
            sweat_capacity_rel: age_mod_end.map_or(1., |m| m.sweat_capacity_rel),
            sleep_phase_advance_min: 0., sleep_mel_amp_rel: 1., airway_mucociliary_vel_scale: 1.,
        };
        Some(systemic_homeostasis_t2::drink::SkinTrace::new(
            heat_order, elapsed_us - clock.us, clock.us, ctx, &clock.stimulus, &clock.posture_prefix)?)
    } else { None };
    let mut drink = None;
    if let (Some(clock), Some(first)) = (&mut local_clock, heat_order.first_drink_us()) {
        if clock.us <= elapsed_us && clock.us.checked_sub(prior_heat_us) == Some(dt_us) {
            if clock.drink_source.is_none() && prior_heat_us <= first {
                clock.drink_source = Some(systemic_homeostasis_t2::drink::Source::new(
                    elapsed_us-clock.us, prior_clinical.gfr_ml_min,
                    age_mod_end.map_or(1., |m| m.sweat_capacity_rel), &clock.stimulus, male,
                ));
            }
            if let Some(source) = clock.drink_source.as_ref().filter(|_| clock.us > first) {
                drink = Some(systemic_homeostasis_t2::drink::Trace::new(
                    heat_order, source, clock.us, male,
                )?);
            }
        } else {
            clock.drink_source = None;
        }
    }
    if let Some(old) = saved.and_then(|m| m.exchange_clock.as_ref()) {
        // A newly signed source cannot vouch for the previous inventory.
        let same = local_clock.as_ref().filter(|c| c.stimulus == old.stimulus);
        let replacing = same.is_none() && !heat_order.history.is_empty();
        let detaching = old.drink_source.as_ref()
            .filter(|_| same.is_none_or(|c| c.drink_source.is_none()));
        if replacing || detaching.is_some() {
            let prior = systemic_homeostasis_t2::HeatLossInput::saved_protocol(&old.stimulus)?;
            if let Some(source) = detaching {
                source.check_detach(&prior, old.us, male)?;
            }
            // A scalar restriction has no scheduled inventory. Keep unfinished
            // periods immutable. Without a signed source we cannot prove
            // previous oral water and electrolytes have emptied.
            if replacing && (!prior.schedule_ended(old.us) || prior.fluid_replacement_ml > 0.
                || (prior.first_drink_us().is_some() && old.drink_source.is_none()))
            {
                return Err("cannot replace heat history during continuation".into());
            }
        }
    }
    // Synchronized work and its automatic airway controller share one age.
    // Independent assay windows and explicit controllers keep their clocks.
    let reflex_age = local_clock.as_ref().and_then(|c| c.reflex.as_ref()).map(|r| r.us);
    // Continue only the same automatic resting pneumonia challenge. The
    // host's age includes any healthy prelude. Withdrawal ends this episode.
    let acute = &req.acute_clinical;
    let lung = req.conservation_bus.unwrap_or_default().lung_circulation;
    let resting_pneumonia = if req.automatic_work_reflex
        && !req.systemic_homeostasis_t2.heat_loss.physical_request()
        && !req.systemic_homeostasis_t2.acid_base.enabled && req.reserve_v2.is_none()
        && acute.viral_pneumonia_severity > 0. && acute.asthma_exacerbation_severity == 0.
        && acute.bacterial_sepsis_inoculum == 0. && lung.sepsis == 0.
        && !all_drug_ids.contains(&"albuterol")
    {
        let ards = acute.viral_pneumonia_severity.max(lung.ards);
        let fio2 = acute.fio2_fraction.max(lung.fio2);
        let age = saved.and_then(|m| m.resting_pneumonia.as_ref())
            .filter(|r| r.ards == ards && r.fio2 == fio2).map_or(0, |r| r.us);
        Some(ReflexWindow { us: age + dt_us, asthma: 0., ards, fio2 })
    } else { None };
    let reflex_hours = reflex_age.or_else(|| resting_pneumonia.as_ref().map(|r| r.us))
        .map_or(req.horizon_days * 24., |age| age as f64 / 3.6e9);
    let airway_window = |us: u64| {
        let age = reflex_age.map_or(us, |age| age.saturating_sub(elapsed_us.saturating_sub(us)));
        (age as f64 / 60e6).clamp(1., 15.)
    };
    // Resolve the absorption window once for both the pre-PK source
    // and the later catalog readout. Project bus glucose only after solve.
    let prev=req.checkpoint.as_ref().and_then(|c|c.spine.as_ref());
    let recovery = lobular_memory.remaining_injury();
    let [fxr,tgr5]=gut_axis.community.signals(req.microbiome_exchange);
    let mut gi=req.gi_transit.clone();
    gi.tgr5_gain=tgr5;
    gi.gng_reserve = 1.-(1.-apap.reserve([1.55,1.,0.45]))*recovery;
    let onset = if !gi.is_engaged() {
        start_us+dt_us
    } else if gi.elapsed_minutes.is_some() {
        // A standalone, explicitly timed observation always uses the
        // provided protocol origin, regardless of checkpoint splits.
        0
    } else {
        let prior=prev.map_or(0, |p|p.meal_us);
        let total=prior.checked_add(dt_us).ok_or("invalid meal clock")?;
        gi.elapsed_minutes=Some(total.min(259_200_000_000) as f64/60_000_000.);
        start_us.checked_sub(prior).ok_or("meal clock predates subject")?
    };
    let origin_hour=(req.neuro.circadian_hour+(onset%86_400_000_000) as f64/3_600_000_000.)%24.;
    // A clocked assay is a separate observation. Only the evolving
    // host meal supplies an interval transfer to active circulation.
    let motor = meal_motor(req, start_us)?;
    let gastric = if req.gi_transit.elapsed_minutes.is_some() {
        // Explicit observations retain their fixed host loading.
        gi_transit::GastricDrive::Fixed(semaglutide
            .map_or(0., |d| effective_drug_scale_at(d, req.observation_day())))
    } else {
        gi_transit::GastricDrive::Meal { history: &motor, origin_us: onset }
    };
    let mut meal_source = gi_transit::MealTrace::new(
        &req.gi_transit, onset, subject == "male_ref", &motor,
        age_mod_end.map_or(1., |m| m.gi_liquid_emptying_scale),
    );
    if let Some(source) = meal_source.as_mut() {
        let stage = req.checkpoint.as_ref().and_then(|cp| cp.stage1.as_deref());
        if loops::glucose_model(req, Some(source), elapsed_us)? == Some(crate::bus_metabolism_acidbase::GlucoseModel::TwoPoolLinear) {
            if onset < start_us && !stage.is_some_and(|s| s.linear_meal_controller) {
                return Err("select two_pool_linear before starting the meal".into());
            }
            source.use_live_liquid(stage);
        } else if let Some(stage) = stage {
            source.continue_gastric_law(stage);
        }
    }
    let mut gi_transit_out = gi_transit::evaluate_traced(
        &gi,
        subject == "male_ref",
        gastric,
        ibs_d_active,
        age_mod_end.map(|m| m.gi_liquid_emptying_scale).unwrap_or(1.0),
        origin_hour,
        meal_source.as_mut(),
    );
    if gi.is_engaged() && req.gi_transit.elapsed_minutes.is_none() {
        gi_transit_out.json["exchange"]["window_us"]=json!(start_us+dt_us-onset);
    }
    let gut_fp = pk_barrier::GutFirstPassInput {
        gut_cyp3a4_scale: req.systemic_clinical.gut_cyp3a4_scale,
        gut_pgp_scale: req.systemic_clinical.gut_pgp_scale,
        microbiome_drug_metab_scale: req.systemic_clinical.microbiome_drug_metab_scale,
        oral_fa_scale: if gi_transit_out.active {
            gi_transit_out.oral_drug_fa_modifier
        } else {
            1.0
        },
    };
    // Host boundary for both the pre-PK pump and its later waveform.
    // A reserve assay is optional. The same timed drug response is used
    // when the prescription or asthma challenge is supplied alone.
    let original = req;
    let beta_at = |us, filtration: Option<f64>| {
        let mut host = prior_clinical;
        if let Some(gfr) = filtration {
            host.cl_renal_scale = gfr / 105.;
            host.gfr_ml_min = gfr;
        }
        beta::at(original, &host, gut_fp, us)
    };
    const PHYS_DAY: u64 = 86_400_000_000;
    let meal_clock = gi_transit_out.active && req.gi_transit.elapsed_minutes.is_none();
    let meal_at = |at_us: u64| {
        let mut input = gi.clone();
        input.elapsed_minutes = Some(at_us.saturating_sub(onset).min(3 * PHYS_DAY) as f64 / 60_000_000.);
        gi_transit::evaluate_traced(
            &input, subject == "male_ref", gastric, ibs_d_active,
            age_mod_end.map_or(1., |m| m.gi_liquid_emptying_scale), origin_hour, None,
        )
    };
    let with_portal = |mut host: pk_barrier::ClosedLoopClinicalState, fold: f64| {
        let q_art = 400.0 * age_mod_end.map(|m| m.hepatic_flow_q_rel).unwrap_or(1.0) * liver_scale;
        let p_floor = if age_mod_end.is_some() { 320.0 } else { 400.0 };
        host.portal_flow_ml_min = (host.portal_flow_ml_min * fold).clamp(p_floor*liver_scale, 2200.0*liver_scale);
        host.hepatic_blood_flow_ml_min = host.portal_flow_ml_min + q_art;
        host
    };
    // Bind each administration once, before the pump and its final waveform.
    // Neither an observation at the end of a segment nor a checkpoint is a dose.
    let mut sites = req.checkpoint.as_ref().map(|cp| cp.cardiac_sites.clone()).unwrap_or_default();
    let varying = thyroid || meal_clock || req.drugs.iter().any(|d| d.id != "metoprolol" && d.start_day > 0.);
    let metoprolol = sites.metoprolol(req, start_us, elapsed_us, varying, |at| {
        let mut host = prior_clinical;
        if thyroid && indexed_capacity.is_none() {
            let reserve = req.reserve_v2.as_ref().map(|u| u.adrenal(at)).transpose()?.flatten();
            let bmr_at = axes_at(initial_sepsis, at, reserve.as_ref()).bmr_fold;
            host.gfr_ml_min = reference_gfr * bmr_at;
            host.cl_renal_scale = host.gfr_ml_min / 105.;
            host.thyroid_turnover = bmr_at;
        }
        let mut fp = gut_fp;
        if meal_clock {
            let sample = meal_at(at);
            fp.oral_fa_scale = sample.oral_drug_fa_modifier;
            host = with_portal(host, sample.portal_flow_fold);
        }
        beta::metoprolol_pulse(req, &host, fp, at)
    })?;
    let metoprolol_rate = |at| metoprolol.as_ref()
        .map_or(1., |term| term.rate(elapsed_us.saturating_sub(at)));
    let beta = beta_at(elapsed_us, None)?;
    let airway_at = |us, block| u5::host_airway(
        req, us, lung_out.end_state.alveolar_integrity, lung_out.end_state.airway_fibrosis, block,
    );
    let airway = airway_at(elapsed_us, beta.airway)?;
    let adrenal_loss = axes.adrenal_insufficiency_severity > 0.;
    let demand = bmr * size.lean.powf(0.75);
    let apply_drive = |us: u64, a: &mut autonomic::AutonomicInput,
                       cv: &mut crate::cardiovascular::Input,
                       axes: &endocrine_axes::EndocrineAxesOutput,
                       airway: Option<u5::Bronchodilation>| {
        let bmr = if thyroid { axes.bmr_fold } else { 1. };
        let demand = bmr * size.lean.powf(0.75);
        let obstruction = airway.map_or(0., |a| (1. - a.fev1_pct_predicted / 100.).max(0.));
        let resting = a.baseline_hr_bpm.unwrap_or(if male { 66. } else { 72. });
        let thyroid_hr = if thyroid { axes.resting_hr_delta_bpm } else { 0. };
        // Finite sinus slowing reserve as the diastolic interval lengthens.
        let sinus = thyroid_hr / (1. + (-thyroid_hr).max(0.) / resting);
        let pulse = airway.map_or(0., |d| d.delta_hr_bpm);
        let rate = (resting + sinus + pulse).clamp(35., 140.);
        a.baseline_hr_bpm = Some(rate);
        a.vco2_stpd_l_min *= demand;
        cv.adult_scale = size.area;
        // The autonomic reference already sets SVR inversely with sinus
        // rate. Allow partial pressure compensation, plus direct HPT tone.
        cv.systemic_resistance_scale *= (rate / resting).sqrt() / size.area;
        if thyroid {
            cv.systemic_resistance_scale *= axes.svr_log_delta.exp();
        }
        if adrenal_loss {
            cv.systemic_resistance_scale *= axes.vasopressor_sensitivity_index;
        }
        if obstruction > 0. {
            // Tidal ventilation is less flow limited than maximal expiration.
            // Patchy airway closure adds a separate V/Q gradient. CO2 still
            // evolves via the controller's carbon store, never a CO2 clamp.
            a.airway_obstruction_fraction = 1. - (1. - a.airway_obstruction_fraction)
                * (1. - obstruction).sqrt();
            a.airway_aa_mmhg = 40. * obstruction;
            let available_min = airway_window(us);
            if a.elapsed_min == 1. && available_min > 1. {
                a.elapsed_min = available_min;
            }
        }
        bmr
    };
    // Evaluate only on canonical, absolute protocol knots. A fractional
    // observation may sample the instantaneous heart, never force its
    // endpoint backwards over the previously integrated renal interval.
    let drive_at = |us, filtration: Option<f64>| {
        let mut a = req.autonomic.clone();
        let mut cv = req.cardiovascular;
        let reserve = match &req.reserve_v2 {
            Some(u) => u.adrenal(us)?,
            None => None,
        };
        let axes = axes_at(initial_sepsis, us, reserve.as_ref());
        // A historical inhaler knot must not see the observation's thyroid clearance.
        let knot_gfr = (thyroid && indexed_capacity.is_none()).then_some(reference_gfr * axes.bmr_fold);
        let sample = beta_at(us, filtration.or(knot_gfr))?;
        a.beta1_blockade_occ = a.beta1_blockade_occ.max(sample.cardiac);
        let bmr = apply_drive(us, &mut a, &mut cv, &axes, airway_at(us, sample.airway)?);
        Ok((a, cv, reference_gfr * bmr))
    };
    // A prescription at or after observation must not switch an ongoing
    // exercise interval to a different pump integration path.
    let pulse = req.drugs.iter().any(|d| d.id == "albuterol" && d.dose_scale > 0.
        && (reflex_age.is_none() || ((d.start_day * PHYS_DAY as f64).round() as u64) < elapsed_us));
    let timed = (thyroid || adrenal_loss || pulse || beta.all > 0.).then_some(&drive_at as &loops::TimedPump<'_>);
    let mut driven;
    let req = if beta.cardiac > 0. || airway.is_some() || bmr != 1. || adrenal_loss || size.area != 1. || demand != 1. {
        driven = req.clone();
        driven.autonomic.beta1_blockade_occ = driven.autonomic.beta1_blockade_occ.max(beta.cardiac);
        apply_drive(elapsed_us, &mut driven.autonomic, &mut driven.cardiovascular, &early_axes, airway);
        &driven
    } else { req };
    // When a second domain owns the pressure boundary (e.g. heart
    // failure), supply the workload BEFORE solving that boundary. This
    // isolated oxygen preview does not book a fluid transfer or a dose.
    let heat = &req.systemic_homeostasis_t2.heat_loss;
    let mut work: Vec<loops::WorkKnot> = Vec::new();
    let mut pump_heat = None;
    let mut preview = if heat.pump_challenge() && (req.cardiovascular != Default::default()
        || loops::requests_ledger(req) || req.nephron_segments.injury.is_some()
        || req.checkpoint.as_ref().is_some_and(|cp| cp.stage1.is_some())
        || req.drugs.iter().any(|d| matches!(d.id.as_str(), "lisinopril"|"empagliflozin"|"spironolactone"|"diclofenac"|"furosemide"))
        || req.acute_clinical.bacterial_sepsis_inoculum > 0.
        || req.acute_clinical.viral_pneumonia_severity > 0.
        || req.systemic_clinical.t1d_insulin_deficiency > 0.) {
        let mut q = req.clone();
        let h = &mut q.systemic_homeostasis_t2.heat_loss;
        if let Some(clock) = &local_clock {
            h.elapsed_min = clock.us as f64 / 60_000_000.;
            h.posture_prefix.clone_from(&clock.posture_prefix);
        }
        let ctx = systemic_homeostasis_t2::SystemicHomeostasisT2Context {
            is_male: subject == "male_ref", gfr_ml_min: closed_loop.gfr_ml_min,
            albumin_g_dl: closed_loop.albumin_g_dl,
            sweat_capacity_rel: age_mod_end.map(|m| m.sweat_capacity_rel).unwrap_or(1.),
            sleep_phase_advance_min: 0., sleep_mel_amp_rel: 1., airway_mucociliary_vel_scale: 1.,
        };
        let (boundary, strain) = h.pump_preview(ctx);
        // Preserve the exact endpoint preview for observation. The committed
        // circulation needs the work at each physical knot, including recovery.
        // Keep independently timed dosing/assays on their existing schedules.
        let scalar = h.history.is_empty() && (h.mechanical_power_w > 0. || h.excess_metabolic_w > 0.)
            && (timed.is_none() || beta.all > 0. || (pulse && reflex_age.is_some()))
            && (airway.is_none() || reflex_age.is_some());
        // Only a synchronized schedule can supply historical pump knots.
        // An independent collection window may predate the host.
        if let Some(clock) = local_clock.as_ref().filter(|clock| {
            // Keep the same airway timeline through rest, before a first
            // effort, and through recovery. Future work contributes no load.
            let scheduled = !h.history.is_empty() && !clock.independent_work
                && (h.has_elapsed_work() || reflex_age.is_some())
                && clock.us <= elapsed_us
                && clock.us.checked_sub(prior_heat_us) == Some(dt_us);
            (scalar || scheduled) && h.whole_blood_loss_ml == 0. && h.isotonic_volume_loss_ml == 0.
        })
        {
            let origin = elapsed_us.checked_sub(clock.us).ok_or("work clock exceeds host age")?;
            let mut last_heat = systemic_homeostasis_t2::ExerciseHeat::default();
            for (offset, reserve) in h.work_samples(ctx, clock.us) {
                let at = origin + offset;
                let minutes = if q.autonomic.airway_aa_mmhg > 0. && original.autonomic.elapsed_min == 1. {
                    airway_window(at)
                } else { q.autonomic.elapsed_min };
                let heat = strain.at(offset);
                if last_heat != heat || work.last().is_none_or(|p| p.reserve != reserve || p.minutes != minutes) {
                    // Use the same competing drive rule as the endpoint preview.
                    // The thermal reserve itself belongs to mechanical work only.
                    let exercise_drive = original.autonomic.exercise_drive.max(reserve);
                    work.push(loops::WorkKnot { at, reserve, exercise_drive, minutes });
                    last_heat = heat;
                }
            }
        }
        q.autonomic.exercise_drive = q.autonomic.exercise_drive.max(boundary.vo2_reserve_frac);
        // Only a synchronized history can force earlier pump cells.
        if !work.is_empty() {
            q.autonomic.exercise_heat = strain.end;
            pump_heat = Some(strain);
        }
        q.cardiovascular.thermal = boundary;
        Some(q)
    } else { None };
    if let Some(clock)=&routine {
        let q=preview.get_or_insert_with(||req.clone());
        let reserve=clock.drive(elapsed_us);
        q.autonomic.exercise_drive=reserve;
        q.cardiovascular.thermal.vo2_reserve_frac=reserve;
    }
    if original.autonomic.beta1_blockade_occ > 0.
        && (preview.is_some() || original.autonomic.exercise_drive > 0.)
    {
        // The manual receptor setting is constant over the prescribed leg.
        // Keep it in both the held pump and the observation. A drug level
        // evaluated at the endpoint cannot be backdated over the leg.
        // A manual exercise drive also reaches the pump without heat input.
        let q = preview.get_or_insert_with(|| req.clone());
        q.cardiovascular.thermal.beta_block = original.autonomic.beta1_blockade_occ;
    }
    let mut growth_samples = Vec::new();
    let growth_times = course.as_ref().map(|_| tumour_spatial::growth_times(req, start_us, dt_us))
        .unwrap_or_default();
    let mut oxygen = crate::conservation_bus::active::OxygenSamples {
        times: &growth_times, values: Vec::with_capacity(growth_times.len()),
    };
    // The infection owns this history, even if the first request for the
    // coupled readout comes after the checkpoint.
    let sample_host = initial_sepsis > 1e-9 && (req.humoral_immune.couple_host_context
        || req.emit_checkpoint || req.checkpoint.is_some());
    let mut volume_samples = Vec::new();
    let ref_stocks = if sample_host {
        Some(crate::conservation_bus::CompartmentState::reference(
            crate::conservation_bus::Subject::parse(subject)?))
    } else { None };
    let previous_infection = req.checkpoint.as_ref().and_then(|c| c.stage1.as_ref())
        .and_then(|s| s.episodes.infection).unwrap_or(start_us);
    let mut volume_at = |at: u64, stocks: &crate::conservation_bus::CompartmentState| {
        if at.saturating_sub(previous_infection) >= humoral_immune::MAX_WINDOW_US { return; }
        let Some(reference) = &ref_stocks else { return; };
        let hct = humoral_immune::blood_fraction(prior_clinical.hct_fraction, stocks, reference);
        volume_samples.push((at, humoral_immune::plasma_l(subject == "male_ref", hct)));
    };
    let mut lobular_o2 = liver_lobule::Exposure::start(req, male, start_us, &lobular_memory);
    let sample_lobule = !gi.is_engaged() && age_mod_end.is_none()
        && trauma_out.pao2_drop_mmhg == 0. && lobular_o2.fixed(&prior_clinical);
    let intake = routine.as_ref().map(|c| c.intake(
        req, subject, gut_axis.community.daily_guild(req.microbiome_exchange),
        gut_axis.enterobacteriaceae_rel, interval.end_us(),
    )).transpose()?.flatten();
    let circadian_age = (
        age_mod_end.map_or(0.0, |m| m.sleep_phase_advance_min),
        age_mod_end.map_or(1.0, |m| m.sleep_mel_amp_rel),
    );
    let mut daily_pumps = loops::DailyPumps::default();
    let mut portal_lps = Vec::new();
    let committed = loops::solve(
        preview.as_ref().unwrap_or(req), subject, start_us, dt_us, &mi_pump, &renal_course, &apap, apap_episode, &mut closed_loop, timed, &work, pump_heat.as_ref(), &bouts, routine.as_ref(), intake.as_ref(), gut_fp, meal_source.as_ref(), &metoprolol_rate, &trauma_out.loss_intervals, explicit_bleed,
        course.is_some().then_some(&mut growth_samples), &mut oxygen,
        if sample_host { Some(&mut volume_at) } else { None },
        sample_lobule.then_some(&mut lobular_o2),
        drink.as_ref(), skin.as_ref(), size.area,
        circadian_age,
        innate,
        &mut daily_pumps,
        &mut portal_lps,
    )?;

    // Replay only the structural liver ODE, never the coupled bus. Keep the
    // neutral comparison on its own clock so a checkpoint cannot reset delta.
    let mut liver_course = liver_course;
    let mut neutral = None;
    let prior_neutral = saved.and_then(|m| m.neutral_liver);
    if !portal_lps.is_empty() || prior_neutral.is_some() {
        let control = liver_history::Course::with_portal(req, events, strokes, Vec::new(), true);
        let baseline = simulate_liver(&reserve_exp, &days, all_drug_ids, 1., &x,
            prior_neutral.or(saved_liver), control.as_ref());
        if !portal_lps.is_empty() {
            liver_course = liver_history::Course::with_portal(req, events, strokes, portal_lps, false);
            liver_out = simulate_liver(&reserve_exp, &days, all_drug_ids, 1., &x,
                saved_liver, liver_course.as_ref());
            apply_liver_floor(&mut liver_out);
        } else if dt_us == 0 {
            liver_out.window = saved.and_then(|m| m.liver_window);
        }
        gut_to_liver_fibrosis_delta = round4(liver_out.end_state.total_fibrosis_scar()
            - baseline.end_state.total_fibrosis_scar());
        neutral = Some((baseline.end_state, baseline.window));
    }

    // Refresh only scar-dependent endpoint fields. Do not change the
    // accepted haemodynamics, filtration, prior doses or blood losses.
    let observed_scar = liver_out.end_state.total_fibrosis_scar();
    let hepatic_host = |scar| {
        let mut host = clinical_background(req, male, lung_out.end_state.alveolar_integrity,
            lung_out.end_state.airway_fibrosis, heart_out.end_state.lvef_proxy_pct(),
            scar, kidney_out.end_state.egfr_proxy_ml_min(), age_mod_end);
        apply_trauma_deltas(&mut host, &trauma_out);
        size.apply(&mut host, bmr);
        host
    };
    if observed_scar != liver_scar {
        let host = hepatic_host(observed_scar);
        closed_loop.cl_hepatic_scale = host.cl_hepatic_scale;
        closed_loop.albumin_g_dl = host.albumin_g_dl;
        closed_loop.portal_flow_ml_min = host.portal_flow_ml_min;
        closed_loop.hepatic_blood_flow_ml_min = host.hepatic_blood_flow_ml_min;
    }

    // 3. Couple smoking mutation pressure & liver cirrhosis into oncology & stroma when cancer is active
    let onc_raw = &res["long_horizon"]["oncology"];
    let liver_scar = liver_out.end_state.total_fibrosis_scar();
    let liver_stage_num = liver_out.end_state.fibrosis_stage_numeric();
    let is_hcc_active = onc_raw.is_object() && onc_raw["organ"].as_str() == Some("liver");
    let cirrhosis_hcc_caf_boost = if is_hcc_active && liver_stage_num >= 2.0 {
        round4((0.35 * liver_scar).clamp(0.0, 0.35))
    } else {
        0.0
    };
    let cirrhosis_hcc_stiffness_add = if is_hcc_active && liver_stage_num >= 2.0 {
        round4((1.15 * liver_scar).clamp(0.0, 1.15))
    } else {
        0.0
    };
    let cirrhosis_hcc_growth_mult = if is_hcc_active && liver_stage_num >= 2.0 {
        round3((1.0 + 0.25 * liver_scar).clamp(1.0, 1.25))
    } else {
        1.0
    };

    let oncology_and_stroma = if onc_raw.is_object() {
        let mut onc = onc_raw.clone();
        if let Some(cr) = onc.get_mut("clonal_relapse").and_then(|v| v.as_object_mut()) {
            let base_mu = cr
                .get("effective_mutation_rate")
                .and_then(|v| v.as_f64())
                .unwrap_or(0.0);
            let is_lung_or_systemic = onc_raw["organ"].as_str() == Some("lungs")
                || smoking.total() > 0.0
                || req.exposures.active_smoker;
            let mult = if is_lung_or_systemic {
                lung_out.smoking_mutation_multiplier
            } else {
                1.0
            };
            cr.insert("smoking_mutation_multiplier".into(), json!(mult));
            cr.insert(
                "smoking_coupled_mutation_rate".into(),
                json!(base_mu * mult),
            );
        }
        if is_hcc_active && cirrhosis_hcc_caf_boost > 0.0 {
            if let Some(tm) = onc.get_mut("tissue_microenv").and_then(|v| v.as_object_mut()) {
                let base_caf = tm
                    .get("caf_activation")
                    .and_then(|v| v.as_array())
                    .and_then(|a| a.last())
                    .and_then(|n| n.as_f64())
                    .unwrap_or(0.0);
                let base_stiff = tm
                    .get("ecm_stiffness")
                    .and_then(|v| v.as_array())
                    .and_then(|a| a.last())
                    .and_then(|n| n.as_f64())
                    .unwrap_or(1.0);
                tm.insert(
                    "cirrhosis_coupled_caf_activation".into(),
                    json!(round4((base_caf + cirrhosis_hcc_caf_boost).clamp(0.0, 1.0))),
                );
                tm.insert(
                    "cirrhosis_coupled_ecm_stiffness".into(),
                    json!(round4((base_stiff + cirrhosis_hcc_stiffness_add).clamp(1.0, 4.5))),
                );
                tm.insert(
                    "cirrhosis_hcc_growth_multiplier".into(),
                    json!(cirrhosis_hcc_growth_mult),
                );
            }
        }
        onc
    } else {
        Value::Null
    };

    let cross_organ_feedback = json!({
        "cardiorenal": {
            "crs_type2_active": crs2_hypoperfusion > 1e-9,
            "crs_type4_active": crs4_cardiac_load > 1e-9,
            "heart_to_kidney_egfr_delta": heart_to_kidney_egfr_delta,
            "kidney_to_heart_dilation_delta": kidney_to_heart_dilation_delta,
            "pmid": "19007588",
        },
        "cardiopulmonary": {
            "pulmonary_vascular_resistance_fold": round3(pvr_fold),
            "rv_strain_index": round4(rv_strain_index),
            "cor_pulmonale_risk": cor_pulmonale_risk,
            "cardiopulmonary_to_heart_dilation_delta": cp_to_heart_dilation_delta,
            "pmids": ["18978137", "12527688"],
        },
        "chronic_to_oncology": {
            "cirrhosis_hcc_active": is_hcc_active && cirrhosis_hcc_caf_boost > 0.0,
            "cirrhosis_hcc_caf_boost": cirrhosis_hcc_caf_boost,
            "cirrhosis_hcc_stiffness_add": cirrhosis_hcc_stiffness_add,
            "cirrhosis_hcc_growth_multiplier": cirrhosis_hcc_growth_mult,
            "smoking_luad_mutation_multiplier": if onc_raw.is_object() && onc_raw["organ"].as_str() == Some("lungs") {
                lung_out.smoking_mutation_multiplier
            } else {
                1.0
            },
            "pulmonary_inflammatory_tme_boost": if onc_raw.is_object() && onc_raw["organ"].as_str() == Some("lungs") {
                round4((0.55 * lung_out.end_state.neutrophil_elastase + 0.45 * lung_out.end_state.macrophage_pigment_load).clamp(0.0, 1.0))
            } else {
                0.0
            },
            "pmids": ["33479224", "27811275"],
        },
        "role": "illustrative_mechanistic_living_body_model",
        "scope": "Illustrative cross-organ feedback couplings (CRS Types 2 & 4, COPD cor pulmonale RV strain, cirrhosis->HCC stroma, smoking->LUAD mutation pressure). Zero at healthy baseline; never patient-specific prognosis."
    });

    let gut_liver_axis_json = json!({
        "microbiome_preset": gut_axis.preset_used,
        "diet_fiber_g_day": round3(gut_axis.diet_fiber_g_day),
        "butyrate_mmol_day": round3(but),
        "legacy_guild_potential_mmol_day": round3(gut_axis.butyrate_mmol_day),
        "colon_barrier_integrity": round4(gut_axis.barrier_integrity),
        "enterobacteriaceae_rel": round4(gut_axis.enterobacteriaceae_rel),
        "portal_lps_endotoxin_fold": gut_axis.portal_lps_endotoxin_fold,
        "gut_to_liver_fibrosis_delta": gut_to_liver_fibrosis_delta,
        "pmids": GUT_LIVER_PMIDS,
        "role": "illustrative_mechanistic_living_body_model",
    });

    // 4. Build circulating-cell vascular route manifest ready for 3D flow.rs
    let mut vascular_cell_transport = build_vascular_cell_transport(
        &oncology_and_stroma,
        &heart_out,
        &lung_out,
        &vessel_out,
        &brain_out,
    );
    let endo_state = if let Some((bus, _, _)) = committed.as_ref() {
        bus.circadian_endocrine
    } else if let Some(clock) = &routine {
        crate::circadian_endocrine::CircadianEndocrineState::from_daily_clock(
            clock.origin_us(),
            elapsed_us,
            clock.sleep_hours_24h(),
            |t| clock.circadian_sample(t, circadian_age.0, circadian_age.1),
        )
    } else {
        crate::circadian_endocrine::CircadianEndocrineState::REST
    };
    let end_circ_clock = routine.as_ref().map_or_else(
        crate::circadian_endocrine::ClockSample::default,
        |c| c.circadian_sample(elapsed_us, circadian_age.0, circadian_age.1),
    );
    let circ_mod = endo_state.modulation(
        crate::conservation_bus::Subject::parse(subject)?,
        end_circ_clock,
    );
    let active_bus = committed.as_ref().map(|(out, _, _)| out);
    // A pending prescription is metadata, not a circulating blood boundary.
    let active_bleed = committed.as_ref().is_some_and(|(_, saved, _)| saved.haemorrhage.is_some());
    // A requested checkpoint changes serialization only. An active acid
    // trajectory owns its sampled physiology at every filtration level.
    let acid_bus = active_bus.filter(|o| !o.duct_only || o.metformin_mmol != 0.);
    let live = active_bus.filter(|o| !o.duct_only && !o.acid_only);
    // These assays own their own external transfers. Until all component
    // amounts can be transferred, a restart must not silently refill them.
    let binding_base = closed_loop.albumin_g_dl;
    let independent_volume = heat.whole_blood_loss_ml > 0. || heat.isotonic_volume_loss_ml > 0.
        || heat.fluid_replacement_ml > 0. || heat.hypertonic_na_load_mmol > 0.
        || req.checkpoint.as_ref().is_some_and(|c| c.independent_volume_history);
    if let Some(bus) = live {
        if independent_volume {
            return Err("thermal withdrawal or replacement cannot share an active circulation ledger; use the explicit haemorrhage protocol".into());
        }
        // A future bag is not an intervention. Use actual compartment
        // changes, independent of how the current protocol was entered.
        let s = bus.snapshot.stocks;
        let r = crate::conservation_bus::CompartmentState::reference(bus.snapshot.subject);
        if s.rbc_volume_l != r.rbc_volume_l || s.plasma_volume_l != r.plasma_volume_l {
            // Transport the *relative* cell/plasma change so a chronic
            // host offset is not erased by activating the shared ledger.
            closed_loop.set_blood_fraction(humoral_immune::blood_fraction(closed_loop.hct_fraction, &s, &r));
            let base = r.albumin_plasma_g / (10. * r.plasma_volume_l);
            closed_loop.albumin_g_dl *= bus.snapshot.pk.albumin_g_dl / base;
        }
    }
    // An explicit established scar can exceed the chronic trajectory. Use
    // the same hepatic capacity law once, preserving age and the subsequent
    // APAP modifier. Do not erase separate burn/trauma albumin losses.
    let mut hepatic_scar = liver_scar;
    if let (Some(bus), Some(options)) = (live.filter(|b| b.liver_active), req.conservation_bus) {
        let liver = options.liver_coag_brain;
        if bus.snapshot.time_h > liver.cirrhosis_at_h && liver.fibrosis_frac > liver_scar {
            hepatic_scar = liver.fibrosis_frac;
            closed_loop.cl_hepatic_scale = pk_barrier::ClosedLoopClinicalState::evaluate_with_ageing(
                subject=="male_ref", lung_out.end_state.alveolar_integrity, lung_out.end_state.airway_fibrosis,
                heart_out.end_state.lvef_proxy_pct(), hepatic_scar, kidney_out.end_state.egfr_proxy_ml_min(),
                1., 1., age_mod_end,
            ).cl_hepatic_scale * liver_scale;
            closed_loop.albumin_g_dl = closed_loop.albumin_g_dl.min(bus.snapshot.pk.albumin_g_dl);
        }
    }
    let apap_scale = 1.-(1.-apap.reserve([0.35,0.85,1.8]))*recovery;
    closed_loop.cl_hepatic_scale *= apap_scale;
    // The metoprolol train above owns each administration boundary.
    // Competitive maintenance binding observes current filtration instead.
    let mut resolved;
    let (req, beta, airway) = if live.is_some() && beta.all > 0. {
        // Sample competition with the same terminal albumin, hepatic
        // reserve and filtration used by the catalog. Past pulses stay fixed.
        let sample = beta::at(original, &closed_loop, gut_fp, elapsed_us)?;
        let airway = airway_at(elapsed_us, sample.airway)?;
        resolved = original.clone();
        resolved.autonomic.beta1_blockade_occ = resolved.autonomic.beta1_blockade_occ.max(sample.cardiac);
        apply_drive(elapsed_us, &mut resolved.autonomic, &mut resolved.cardiovascular, &early_axes, airway);
        (&resolved, sample, airway)
    } else { (req, beta, airway) };
    let obstruction = airway.map_or(0., |a| (1. - a.fev1_pct_predicted / 100.).max(0.));
    let mut chronic_o2 = closed_loop.pao2_mmhg;
    if let Some(bus) = live.filter(|b| b.supplies_oxygen()) {
        // Rebase on the chronic gas boundary. Never apply the old ARDS
        // decrement or traumatic O2 drop on top of itself.
        let rest = pk_barrier::ClosedLoopClinicalState::evaluate_with_ageing(
            subject=="male_ref",lung_out.end_state.alveolar_integrity,lung_out.end_state.airway_fibrosis,
            heart_out.end_state.lvef_proxy_pct(),liver_scar,kidney_out.end_state.egfr_proxy_ml_min(),
            1.,1.,age_mod_end);
        chronic_o2=rest.pao2_mmhg;
        closed_loop.pao2_mmhg=chronic_o2;
        closed_loop.apply_ards_target_pao2(bus.snapshot.stocks.pao2_mmhg);
        if trauma_out.pao2_drop_mmhg > 1e-6 {
            closed_loop.apply_pao2_drop(trauma_out.pao2_drop_mmhg);
        }
    }
    let pre_airway_o2 = closed_loop.pao2_mmhg;
    if obstruction > 0. {
        let a = req.autonomic.at_host(
            reflex_hours, &req.systemic_homeostasis_t2.acid_base, male,
            closed_loop.gfr_ml_min, closed_loop.albumin_g_dl, pre_airway_o2);
        let ventilation = autonomic::evaluate_autonomic(&a, autonomic::AutonomicContext {
            is_male: male, host_beta_blocker_occ: 0., host_acei_occ: 0.,
            host_pao2_mmhg: pre_airway_o2,
            age_brs_scale: age_mod_end.map_or(1., |m| m.brs_rel_to_35),
            age_hr_max_bpm: age_mod_end.map(|m| m.hr_max_bpm),
        });
        if let Some(o2) = ventilation.pao2_mmhg {
            closed_loop.apply_pao2_drop(pre_airway_o2 - o2);
        }
    }
    let meal_exchange_glucose = gi_transit_out.json["exchange"]["glucose_mg_dl"].as_f64().ok_or("missing meal glucose")?;
    if let Some(bus) = live.filter(|_| req.gi_transit.elapsed_minutes.is_some()) {
        // This assay can be hours ahead of (or behind) the host. Keep
        // the assay pair intact and identify the distinct host sample.
        let exchange = &mut gi_transit_out.json["exchange"];
        loops::project(bus, exchange);
        exchange["host_observation"] = json!({
            "at_us": start_us + dt_us, "glucose_mg_dl": bus.snapshot.derived.glucose_mg_dl,
            "insulin_pmol_l": bus.snapshot.stocks.insulin_plasma_pmol / bus.snapshot.stocks.plasma_volume_l,
            "scope": "Explicit GI clock. The assay delivers no glucose or insulin to circulation."
        });
        exchange["glucose_mg_dl"] = json!(meal_exchange_glucose);
        exchange["glucose_mmol_l"] = json!(meal_exchange_glucose / 18.016);
    } else if let Some(bus) = live {
        let exchange = &mut gi_transit_out.json["exchange"];
        if let Some(meal) = &meal_source {
            let until = start_us + dt_us;
            let from = bus.meal_start_us.unwrap_or(until);
            let mut transfer = json!({
                "from_us": from, "through_us": until,
                "amounts": meal.receipt(from, until)
            });
            // Cumulative oral dose includes a meal at zero-time reads and
            // excludes IV-only traces even when a transfer exists.
            if exchange["carb_mg"]["dose"].as_f64().is_some_and(|mg| mg > 0.) {
                let stocks = &bus.snapshot.stocks;
                transfer["endpoint_stocks"] = json!({
                    "liver_glycogen_mmol": stocks.liver_glycogen_mmol,
                    "muscle_glycogen_mmol": stocks.muscle_glycogen_mmol
                });
                transfer["scope"] = json!(concat!(
                    "amounts are interval inputs. endpoint_stocks are totals at through_us from conservation_bus.snapshot.stocks. ",
                    "Exchange glucose and insulin are live. GI dynamics, glycogen_mg, disposal and insulin peak are tracer estimates. ",
                    "Glucose peak is the larger of tracer peak and live endpoint. Neither peak tracks host history."
                ));
            } else {
                transfer["scope"] = json!("Interval exogenous inputs. Live metabolism owns circulating glucose and insulin. GI dynamics and disposal are tracer estimates. The glucose peak also includes the live endpoint.");
            }
            exchange["host_transfer"] = transfer;
        }
        loops::project(bus, exchange);
        exchange["insulin_pmol_l"] = json!(bus.snapshot.stocks.insulin_plasma_pmol/bus.snapshot.stocks.plasma_volume_l);
        if exchange["glucose_peak_mg_dl"].as_f64().unwrap_or(0.) < bus.snapshot.derived.glucose_mg_dl {
            exchange["glucose_peak_mg_dl"] = exchange["glucose_mg_dl"].clone();
            exchange["glucose_peak_min"] = json!(bus.snapshot.time_h*60.);
        }
    }
    // A standalone GI clock must neither replace circulating glucose in
    // the host beta-cell sensor nor be overwritten by a different clock.
    let exchange_glucose = live.map_or(meal_exchange_glucose, |b| b.snapshot.derived.glucose_mg_dl);
    let delta_glucose = (exchange_glucose-91.76)/18.016;
    // A snapshot at the read time must not drive a whole preceding dose
    // train or tumour day. Sample the existing GI solver at the left edge
    // of the relevant physical interval, without consuming a second meal.
    let pre_meal = closed_loop;
    // Instantaneous PK uses the final scar. A historical dose can only
    // observe a structural opening at or before its own clock.
    let scar_at = |at: u64| {
        let i = liver_out.pk_scar.partition_point(|&(t, _)| t <= at);
        i.checked_sub(1).map(|i| liver_out.pk_scar[i].1)
            .or_else(|| (!liver_out.pk_scar.is_empty()).then(|| saved_liver.unwrap_or_else(LiverState::healthy).total_fibrosis_scar()))
    };
    let dose_host = |at: u64| {
        let mut phys = pre_meal;
        if let Some(scar) = scar_at(at) {
            let past = hepatic_host(scar);
            phys.portal_flow_ml_min = past.portal_flow_ml_min;
            phys.hepatic_blood_flow_ml_min = past.hepatic_blood_flow_ml_min;
            phys.albumin_g_dl = past.albumin_g_dl;
            if hepatic_scar == liver_scar {
                phys.cl_hepatic_scale = past.cl_hepatic_scale * apap_scale;
            }
        }
        phys
    };
    if gi_transit_out.active {
        closed_loop = with_portal(pre_meal, gi_transit_out.portal_flow_fold);
    }
    let gut_liver_axis_json = if gi_transit_out.active {
        let mut g = gut_liver_axis_json;
        if let Some(obj) = g.as_object_mut() {
            obj.insert(
                "butyrate_mmol_day".into(),
                json!(round3(but * gi_transit_out.colon_fiber_scfa_scale)),
            );
            obj.insert(
                "gi_colon_fiber_scfa_scale".into(),
                json!(round4(gi_transit_out.colon_fiber_scfa_scale)),
            );
        }
        g
    } else {
        gut_liver_axis_json
    };
    let injury = &brain_out.end_state;
    // 6b. Section C Brain & Neurophysiology Track (coupled to live lung PaO2, stroke, glycaemia & CNS drugs)
    let stroke_neuro_ctx = brain_neuro::StrokeNeuroContext {
        has_stroke: !stroke_history.is_empty(),
        stroke_count: stroke_history.len(),
        first_reperfusion_delay_hours: stroke_history
            .first()
            .map(|s| s.reperfusion_delay_hours)
            .unwrap_or(0.0),
        glial_scar_fraction: injury.glial_scar_fraction,
        viable_neuron_fraction: injury.viable_neuron_fraction(),
        bbb_permeability: injury.bbb_permeability,
    };
    let has_cns_drug = all_drug_ids.iter().any(|d| {
        matches!(
            *d,
            "levodopa" | "alteplase" | "diazepam" | "fluoxetine" | "lecanemab"
        )
    });
    let primary_target_organ = if (req.neuro.preset.is_some() || has_cns_drug) && !onc_raw.is_object() {
        "brain"
    } else {
        infer_primary_target_organ(
            onc_raw.is_object(),
            onc_raw["organ"].as_str(),
            !stroke_history.is_empty(),
            events.iter().any(|e| e.day <= req.horizon_days),
            liver_scar,
            kidney_out.end_state.egfr_proxy_ml_min(),
            lung_out.end_state.alveolar_integrity,
            req.exposures.smoking_pack_years,
        )
    };
    let stroma_pen = extract_stroma_penetration(&oncology_and_stroma);
    let bbb_leakiness = brain_out
        .end_state
        .bbb_permeability
        .max(if primary_target_organ == "brain" && onc_raw.is_object() {
            0.45
        } else {
            0.0
        });
    let regional_cp = req.checkpoint.as_ref().and_then(|c| c.regional_brain.as_ref());
    let offset_us = regional_cp.map_or_else(
        || (req.elapsed_at_start() * 86_400_000_000.0).round() as u64,
        |cp| cp.elapsed_us,
    );
    // Preserve the V1 age curves, systemic, trauma and portal adjustments.
    // Sample age at the course boundary. Other host stresses are snapshots
    // for this call, so changes must be supplied on their actual interval.
    let age_at = |day: f64| {
        let us = (day * PHYS_DAY as f64).round() as u64;
        let fold = if meal_clock {
            if us < onset { 1. } else { meal_at(us).portal_flow_fold }
        } else {
            gi_transit_out.portal_flow_fold
        };
        if age_mod_end.is_none() {
            return with_portal(dose_host(us), fold);
        }
        let ag = req.checkpoint.as_ref().and_then(|cp| cp.ageing_v2.as_ref());
        let origin = ag.map_or(migration_origin.unwrap_or(req.ageing_senescence.baseline_age_years),
            |a| a.age_origin_years);
        let fmp = req.ageing_senescence.final_menstrual_period_age_years.or_else(|| ag.and_then(|a| a.fmp_age_years));
        let m = ageing_senescence::age_clinical_modifiers_at(
            (origin + day / 365.25).clamp(18., 100.), subject == "male_ref", fmp,
        );
        let mut host = clinical_background(
            req, subject == "male_ref", lung_out.end_state.alveolar_integrity,
            lung_out.end_state.airway_fibrosis, heart_out.end_state.lvef_proxy_pct(),
            scar_at(us).unwrap_or(liver_scar), kidney_out.end_state.egfr_proxy_ml_min(), Some(m),
        );
        apply_trauma_deltas(&mut host, &trauma_out);
        size.apply(&mut host, bmr);
        if gi_transit_out.active {
            host.portal_flow_ml_min = (host.portal_flow_ml_min * fold).clamp(320.*liver_scale, 2200.*liver_scale);
            host.hepatic_blood_flow_ml_min = host.portal_flow_ml_min + 400. * m.hepatic_flow_q_rel * liver_scale;
        }
        host
    };
    let exposure = pk_barrier::regional_exposure(
        &req.drugs, offset_us, req.horizon_days, &closed_loop, &req.pharmacogenomics,
        // CNS treatment targets parenchyma, not the intratumoural matrix.
        // Never apply the end-of-window tumour barrier to a previous CNS dose.
        bbb_leakiness, 1., gut_fp, regional_cp.and_then(|cp| cp.slow.exposure.as_ref()),
        if age_mod_end.is_some() || meal_clock || !liver_out.pk_scar.is_empty() { Some(&age_at) } else { None },
    )?;
    let mut phased;
    let brain_input = if let Some(clock)=&routine {
        phased=req.neuro.clone();
        phased.circadian_hour=clock.hour(elapsed_us);
        &phased
    }else{ &req.neuro };
    let mut brain_neuro_out = brain_neuro::simulate_from_checkpoint(
        regional_cp,
        offset_us,
        brain_input,
        &days,
        all_drug_ids,
        &exposure,
        closed_loop.pao2_mmhg,
        req.exposures.chronic_hyperglycemia_mmol_l,
        &stroke_neuro_ctx,
        &x,
    );
    if let Some(ir) = cp_irrev {
        // A regional save already owns hippocampal damage. A generic scar
        // floor is only a fallback for pre-regional saves.
        let min_br = if regional_cp.is_some() { 0.0 } else { ir.brain_atrophy_fraction.clamp(0.0, 1.0) };
        if min_br > 0.0 && brain_neuro_out.hippocampal_atrophy_fraction < min_br {
            brain_neuro_out.hippocampal_atrophy_fraction = min_br;
            brain_neuro_out.report.alzheimers.hippocampal_atrophy_fraction = round4(min_br);
        }
    }
    let active_scale = |d: &LivingDrugInput| {
        if pk_barrier::cns_drug(&d.id) {
            exposure.active_scale(d, offset_us + (req.horizon_days * 86_400_000_000.).round() as u64)
        } else {
            effective_drug_scale_at(d, req.observation_day())
        }
    };
    let active_drug_scales: Vec<(&str, f64)> = req
        .drugs
        .iter()
        .filter_map(|d| {
            let eff = active_scale(d);
            (eff > 0.0).then_some((d.id.as_str(), eff))
        })
        .collect();
    let ddi_scales: Vec<(&str, f64)> = req
        .drugs
        .iter()
        .filter_map(|d| {
            let eff = active_scale(d);
            (eff > 0.0).then(|| (d.id.as_str(), ddi_drive(d, req.observation_day(), eff)))
        })
        .collect();
    let mut site_drives = BTreeMap::new();
    // Alongside a dated companion the matched drug can have a different
    // interaction at each growth knot, even with no meal or active bus.
    let dated_growth_ddi = course.is_some_and(|c| req.drugs.iter().any(|d|
        d.id != c.drug() && d.dose_scale > 0. && d.start_day > 0.));
    let mut meal_drugs = Vec::new();
    let mut matched = tumour_spatial::Exposure::default();
    let mut pd1 = tumour_spatial::Exposure::default();
    // Daily steady-state clearance uses the last complete 24 h. Keep
    // instantaneous organ, pulse and renal feedback on the live snapshot.
    let mut steady_pk = closed_loop;
    // An unlisted profile probe uses the same host history as a listed drug.
    let window = committed.as_ref().and_then(|(_, s, _)| s.daily_pk(elapsed_us));
    let mut binding_averaged = false;
    if let Some((gfr, binding)) = window {
        steady_pk.gfr_ml_min = gfr;
        steady_pk.cl_renal_scale = gfr / 105.;
        // Replace only the volume-dependent ratio, preserving the chronic
        // host and any separately imposed hepatic albumin limit.
        if let Some(ratio) = binding.filter(|_| hepatic_scar == liver_scar) {
            steady_pk.albumin_g_dl = binding_base * ratio;
            binding_averaged = true;
        }
    }
    // Legacy filtration cells can support mean GFR without mean binding.
    // Report the two inputs independently and leave the live host instantaneous.
    let pk_window = json!({
        "gfr_basis": if window.is_some() { "trailing_24h" } else { "endpoint" },
        "binding_basis": if binding_averaged { "trailing_24h" } else { "endpoint" },
        "gfr_ml_min": steady_pk.gfr_ml_min,
        "albumin_g_dl": steady_pk.albumin_g_dl,
    });
    let mut drug_pk_pd: Vec<Value> = Vec::new();
    let mut ddi_alerts: Vec<Value> = Vec::new();
    let mut sotalol_auc_fold: Option<f64> = None;
    let mut amiodarone_auc_fold: Option<f64> = None;
    let mut other_herg_auc_fold = 0.0_f64;
    let mut clopidogrel_active = false;
    let mut clopidogrel_active_metabolite_fold = 0.0_f64;
    let mut clopidogrel_p2y12_inhibition_pct = 0.0_f64;
    let mut clopidogrel_poor_responder = false;
    let mut aspirin_active = false;
    let mut aspirin_cox1_inhibition_pct = 0.0_f64;
    let mut warfarin_active = false;
    let mut warfarin_inr = 1.0_f64;
    let mut warfarin_bleeding_risk_index = 0.0_f64;
    let mut warfarin_major_bleeding_risk = false;
    let mut warfarin_thromboembolic_failure_risk = false;
    for d in &req.drugs {
        let eff_dose_scale = active_scale(d);
        if eff_dose_scale <= 0.0 {
            continue;
        }
        let absolute;
        let (victim_day, victim_scales) = if pk_barrier::BETA_IDS.contains(&d.id.as_str()) {
            let day = elapsed_us as f64 / 86_400_000_000.;
            absolute = beta::scales(req, day);
            (day, &absolute)
        } else {
            (req.observation_day(), &ddi_scales)
        };
        let (bp_opt, ddi, active_perps) = if let Some(bp) = pk_barrier::lookup_drug_biophysics(&d.id) {
            let is_oral = bp.is_oral_route();
            let (m, perps) = pk_barrier::compute_ddi_for_victim_at(
                bp.id,
                bp.cyp_pathway,
                bp.pgp_efflux,
                is_oral,
                victim_scales,
                (&req.drugs, victim_day),
            );
            (Some((bp, is_oral)), m, perps)
        } else {
            (None, pk_barrier::DdiModulation::none(), Vec::new())
        };
        if let Some(res_pk) = pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
            &d.id,
            eff_dose_scale,
            primary_target_organ,
            &steady_pk,
            &req.pharmacogenomics,
            bbb_leakiness,
            stroma_pen,
            gut_fp,
            ddi,
        )? {
            if !active_perps.is_empty() {
                let mono_auc = pk_barrier::evaluate_catalog_drug_pk_pd_with_fg(
                    &d.id,
                    eff_dose_scale,
                    primary_target_organ,
                    &steady_pk,
                    &req.pharmacogenomics,
                    bbb_leakiness,
                    stroma_pen,
                    gut_fp,
                )?
                .map(|m| m.unbound_auc_fold)
                .unwrap_or(1.0)
                .max(1e-6);
                let net_ratio = res_pk.unbound_auc_fold / mono_auc;
                for perp in &active_perps {
                    let marginal_ratio = if let Some((bp, is_oral)) = bp_opt {
                        let without_p = pk_barrier::compute_ddi_excluding_perpetrator_at(
                            bp.id,
                            bp.cyp_pathway,
                            bp.pgp_efflux,
                            is_oral,
                            victim_scales,
                            perp.perpetrator,
                            (&req.drugs, victim_day),
                        );
                        if without_p.is_neutral() {
                            net_ratio
                        } else {
                            let without_p_auc = pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
                                &d.id,
                                eff_dose_scale,
                                primary_target_organ,
                                &steady_pk,
                                &req.pharmacogenomics,
                                bbb_leakiness,
                                stroma_pen,
                                gut_fp,
                                without_p,
                            )?
                            .map(|m| m.unbound_auc_fold)
                            .unwrap_or(mono_auc)
                            .max(1e-6);
                            res_pk.unbound_auc_fold / without_p_auc
                        }
                    } else {
                        net_ratio
                    };
                    if (marginal_ratio - 1.0).abs() >= pk_barrier::DDI_ALERT_MIN_SHIFT {
                        ddi_alerts.push(pk_barrier::format_ddi_alert_with_marginal(
                            perp,
                            &res_pk.drug_id,
                            net_ratio,
                            marginal_ratio,
                        ));
                    }
                }
            }
            let dose_scaled_exp = res_pk.unbound_auc_fold * eff_dose_scale;
            match d.id.as_str() {
                "sotalol" => {
                    sotalol_auc_fold = Some(sotalol_auc_fold.unwrap_or(0.0) + dose_scaled_exp);
                }
                "amiodarone" => {
                    amiodarone_auc_fold = Some(amiodarone_auc_fold.unwrap_or(0.0) + dose_scaled_exp);
                }
                "osimertinib" | "sunitinib" => other_herg_auc_fold += 0.14 * dose_scaled_exp,
                "clopidogrel" => {
                    clopidogrel_active = true;
                    clopidogrel_active_metabolite_fold = res_pk.active_metabolite_fold.unwrap_or(0.0);
                    clopidogrel_p2y12_inhibition_pct = res_pk.target_occupancy_pct;
                    clopidogrel_poor_responder = res_pk.prodrug_activation_failure_flag;
                }
                "aspirin" => {
                    aspirin_active = true;
                    aspirin_cox1_inhibition_pct = res_pk.target_occupancy_pct;
                }
                "warfarin" => {
                    warfarin_active = true;
                    warfarin_inr = res_pk.warfarin_inr.unwrap_or(1.0);
                    warfarin_bleeding_risk_index = res_pk.bleeding_risk_index.unwrap_or(0.0);
                    warfarin_major_bleeding_risk = res_pk.major_bleeding_risk.unwrap_or(false);
                    warfarin_thromboembolic_failure_risk =
                        res_pk.thromboembolic_failure_risk.unwrap_or(false);
                }
                _ => {}
            }
            let cardiac = pk_barrier::dynamic::supported(&d.id);
            if cardiac && d.id != "metoprolol" {
                // As in meal_pk, drive an existing pulse from its left boundary.
                // The instantaneous drug row still uses committed filtration.
                let site_pk = if live.is_some() && !meal_clock {
                    let mut phys = if liver_out.pk_scar.is_empty() {
                        closed_loop
                    } else {
                        let host = dose_host(start_us.max((d.start_day * PHYS_DAY as f64).round() as u64));
                        if gi_transit_out.active { with_portal(host, gi_transit_out.portal_flow_fold) } else { host }
                    };
                    phys.cl_renal_scale = filtration_before_acute;
                    phys.gfr_ml_min = 105. * filtration_before_acute;
                    // A later plasma shift must not rebind an existing cardiac
                    // pulse or restart its clock at a fractional save.
                    if liver_out.pk_scar.is_empty() { phys.albumin_g_dl = prior_clinical.albumin_g_dl; }
                    pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
                        &d.id, eff_dose_scale, primary_target_organ, &phys,
                        &req.pharmacogenomics, bbb_leakiness, stroma_pen, gut_fp, ddi,
                    )?
                } else { None };
                let drive_pk = site_pk.as_ref().unwrap_or(&res_pk);
                let target = (drive_pk.cu_plasma_um, drive_pk.cl_patient_ml_min);
                site_drives.insert(d.id.as_str(), target);
            }
            if (meal_clock && cardiac) || ((meal_clock || live.is_some() || dated_growth_ddi)
                && course.is_some_and(|c| d.id == c.drug() || d.id == "pembrolizumab")) {
                meal_drugs.push((d, ddi, cardiac));
            }
            if let Some(c) = course.filter(|c| d.id == c.drug() || d.id == "pembrolizumab") {
                // The observation PK includes the onset ramp. Ask its owner
                // for the scheduled steady boundary for delayed starts only,
                // avoiding division through an arbitrarily small first dose.
                let steady = if d.start_day > 0. {
                    pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
                        &d.id, d.dose_scale, primary_target_organ, &closed_loop,
                        &req.pharmacogenomics, bbb_leakiness, stroma_pen, gut_fp, ddi,
                    )?
                } else { None };
                let exposure = tumour_spatial::Exposure::from_pk_at(
                    steady.as_ref().unwrap_or(&res_pk), d.start_day, start_us,
                );
                if d.id == c.drug() { matched = exposure; } else { pd1 = exposure; }
            }
            let mut row = res_pk.to_json();
            if req.pgx_full_precision {
                if let Some(fold) = res_pk.active_metabolite_fold {
                    row["activation_unrounded"] = json!(fold);
                }
            }
            drug_pk_pd.push(row);
        }
    }
    let acute_filtration = live.is_some();
    let meal_pk = |d: &LivingDrugInput, ddi, sample: Option<&gi_transit::GiTransitOutput>,
                   at: u64, growth: bool| {
        let host = dose_host(at);
        let mut phys = sample.map_or(host, |s| with_portal(host, s.portal_flow_fold));
        let albumin = if liver_out.pk_scar.is_empty() { prior_clinical.albumin_g_dl } else { host.albumin_g_dl };
        // A past oral dose uses its left-boundary clearance, never the
        // acute endpoint sampled at a later save. Instantaneous drug rows
        // above always use current committed filtration.
        if growth && acute_filtration {
            // Holding the *endpoint* PK for a prior tumour day lets a drug
            // started this afternoon alter this morning's growth. Reuse the
            // unrounded circulation history, including the passive prelude.
            let i = growth_samples.partition_point(|r| r.0 <= at);
            let point = i.checked_sub(1).and_then(|i| growth_samples.get(i))
                .filter(|r| at < r.1).map(|r| r.2);
            phys.gfr_ml_min = point.map_or(prior_clinical.gfr_ml_min, |p| p.gfr_ml_min);
            phys.cl_renal_scale = phys.gfr_ml_min / 105.;
            phys.albumin_g_dl = albumin * point.map_or(1., |p| p.albumin_ratio);
        } else if acute_filtration {
            phys.cl_renal_scale = filtration_before_acute;
            phys.gfr_ml_min = 105.*filtration_before_acute;
            if live.is_some() && pk_barrier::dynamic::supported(&d.id) {
                phys.albumin_g_dl = albumin;
            }
        }
        pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
            &d.id, d.dose_scale, primary_target_organ, &phys, &req.pharmacogenomics,
            bbb_leakiness, stroma_pen, gut_fp, ddi,
        )?.ok_or_else(|| "missing scheduled meal PK".to_string())
    };
    // Hold the left-boundary target for a treatment day; after the 72 h
    // meal cap there is no further change. Ce carries over at every knot.
    // For the valve reflex, sample beta blockade at the same treatment-day
    // boundary as the cardiac drive. End-of-request gut occupancy would
    // retroactively change the pressure history on each fractional save.
    let mut meal_beta = None;
    let mut cursor = start_us;
    let cardiac_drive = loop {
        let mut stop = start_us + dt_us;
        if meal_clock && (!site_drives.is_empty() || metoprolol.is_some()) {
            let day = (cursor - onset) / PHYS_DAY;
            let sample;
            let boundary = if day < 3 {
                let anchor = onset + day * PHYS_DAY;
                stop = stop.min(anchor + PHYS_DAY);
                sample = meal_at(anchor);
                &sample
            } else {
                // At the 72 h cap use the final sample even if this call
                // also integrated earlier days before reaching the cap.
                &gi_transit_out
            };
            for &(d, ddi, cardiac) in &meal_drugs {
                if cardiac {
                    let patient = meal_pk(d, ddi, Some(boundary), cursor, false)?;
                    if d.id == "metoprolol" && d.start_day == 0. {
                        meal_beta = Some((patient.target_occupancy_pct / 100.).clamp(0., 1.));
                    }
                    site_drives.insert(
                        d.id.as_str(),
                        (patient.cu_plasma_um, patient.cl_patient_ml_min),
                    );
                }
            }
        }
        let rate = sites.advance(&mut drug_pk_pd, &site_drives, &req.drugs,
            // All other site trains also use absolute prescription dates.
            cursor, stop - cursor, beta::autonomic_owns_met(req),
            if stop == elapsed_us { metoprolol.clone() } else { None })?;
        if stop == start_us + dt_us { break rate; }
        cursor = stop;
    };
    if let Some(ref cd) = req.custom_drug {
        let is_oral = cd.is_oral_route();
        let (ddi, active_perps) = pk_barrier::compute_ddi_for_victim_at(
            &cd.name,
            &cd.cyp_pathway,
            cd.pgp_efflux,
            is_oral,
            &ddi_scales,
            (&req.drugs, req.observation_day()),
        );
        let res_cd = pk_barrier::evaluate_custom_drug_pk_pd_with_ddi(
            cd,
            primary_target_organ,
            &steady_pk,
            &req.pharmacogenomics,
            bbb_leakiness,
            stroma_pen,
            gut_fp,
            ddi,
        )?;
        if !active_perps.is_empty() {
            let mono_auc = pk_barrier::evaluate_custom_drug_pk_pd_with_fg(
                cd,
                primary_target_organ,
                &steady_pk,
                &req.pharmacogenomics,
                bbb_leakiness,
                stroma_pen,
                gut_fp,
            )?
            .unbound_auc_fold
            .max(1e-6);
            let net_ratio = res_cd.unbound_auc_fold / mono_auc;
            for perp in &active_perps {
                let without_p = pk_barrier::compute_ddi_excluding_perpetrator_at(
                    &cd.name,
                    &cd.cyp_pathway,
                    cd.pgp_efflux,
                    is_oral,
                    &ddi_scales,
                    perp.perpetrator,
                    (&req.drugs, req.observation_day()),
                );
                let marginal_ratio = if without_p.is_neutral() {
                    net_ratio
                } else {
                    let without_p_auc = pk_barrier::evaluate_custom_drug_pk_pd_with_ddi(
                        cd,
                        primary_target_organ,
                        &steady_pk,
                        &req.pharmacogenomics,
                        bbb_leakiness,
                        stroma_pen,
                        gut_fp,
                        without_p,
                    )?
                    .unbound_auc_fold
                    .max(1e-6);
                    res_cd.unbound_auc_fold / without_p_auc
                };
                if (marginal_ratio - 1.0).abs() >= pk_barrier::DDI_ALERT_MIN_SHIFT {
                    ddi_alerts.push(pk_barrier::format_ddi_alert_with_marginal(
                        perp,
                        &res_cd.drug_id,
                        net_ratio,
                        marginal_ratio,
                    ));
                }
            }
        }
        drug_pk_pd.push(res_cd.to_json());
    }
    for row in &mut drug_pk_pd {
        row["pk_window"] = pk_window.clone();
    }

    // Active trajectories have already booked every mitochondrial exchange.
    // A stand-alone T2 assay cannot charge a second endpoint dose.
    if let Some(bus) = acid_bus {
        if let Some(row) = drug_pk_pd.iter_mut().find(|r| r["drug_id"] == "metformin") {
            row["mala"] = json!({
                "role":"conserved_incremental_cell_export",
                "lactate_elevation_mmol_l":bus.metformin_mmol / bus.snapshot.stocks.ecf_l(),
                "lactate_mmol_l":bus.snapshot.derived.lactate_mmol_l,
                // Net stock can converge or cross as clearance and ECF change.
                // The integral is a readout only, never a second acid charge.
                "tagged_mmol":bus.metformin_mmol,
                "cumulative_excess_export_mmol":bus.metformin_export_mmol,
            });
        }
    }

    // 6d. Section D (Batch 2) Systemic Clinical Depth (DKA, retinopathy, burn, rhabdo, gut F_g, female menstrual)
    let mut systemic_input = req.systemic_clinical.clone();
    if live.is_some() {
        systemic_input.t1d_insulin_deficiency = req.insulin_deficiency();
    }
    let (mut systemic_out, retinal_loss, retinal_window) = systemic_clinical::evaluate_with_retinal_history(
        &systemic_input,
        subject == "male_ref",
        req.horizon_days,
        req.exposures.chronic_hyperglycemia_mmol_l,
        closed_loop.albumin_g_dl,
        closed_loop.hct_fraction,
        closed_loop.gfr_ml_min,
        all_drug_ids,
        saved.and_then(|m| m.retinal_pericyte_loss).unwrap_or_default(),
        Some((interval, saved.and_then(|m| m.retinal_window))),
    );

    if let Some(bus) = live {
        let dka = &mut systemic_out.json["dka_acid_base"];
        loops::project(bus, dka);
        let loss = systemic_input.t1d_insulin_deficiency;
        if loss > 0. {
            dka["active"] = json!(true);
            dka["t1d_insulin_deficiency"] = json!(loss);
            // Keep legacy two_pool descriptive. For linear, a fluids-only
            // label claiming persistent acidosis needs the same live pH
            // criterion as the insulin branch below, not just arm identity.
            use crate::bus_metabolism_acidbase::GlucoseModel;
            let linear = bus.glucose_model == Some(GlucoseModel::TwoPoolLinear);
            if linear && elapsed_us == 0 {
                dka["insulin_given"] = json!(false);
            }
            if bus.glucose_model == Some(GlucoseModel::TwoPool)
                || (linear && dka["insulin_given"] == false && bus.snapshot.derived.arterial_ph >= 7.30)
                || dka["status"] == "normal"
                || (dka["insulin_given"] == false && dka["fluids_given"] == false)
            {
                dka["status"] = json!("insulin_deficiency_challenge");
            }
            if bus.snapshot.derived.arterial_ph < 7.30 && dka["insulin_given"] == true {
                dka["status"] = json!("insulin_started_acidosis_persists");
            }
        }
        let baseline = crate::conservation_bus::CompartmentState::reference(bus.snapshot.subject);
        let deficit = (-bus.pv_change_ml()/1000./baseline.plasma_volume_l).max(0.);
        // The legacy boolean is support at observation, not a simulated
        // infusion schedule. Report the remaining unsupported deficit
        // separately. Do not debit this loss again from the actual stocks.
        dka["unreplaced_volume_loss_fraction"] = json!(deficit);
        dka["plasma_volume_loss_fraction"] = json!(if req.systemic_clinical.dka_fluids_given{0.22*deficit} else {deficit});
        systemic_out.dka_arterial_ph = bus.snapshot.derived.arterial_ph;
    }
    // Compute time-local effective cytotoxic chemotherapy dose & elapsed cycle days (prevents
    // instantaneous Day-12 nadir on 1e-9 doses or delayed mid-course starts at 900.00001!).
    let mut chemo_eff_dose = 0.0_f64;
    let mut chemo_min_elapsed: Option<f64> = None;
    let mut any_chemo_req = false;
    for d in &req.drugs {
        if regimen::marrow_drug(&d.id) && d.dose_scale > 0.0 {
            any_chemo_req = true;
            let eff = active_scale(d)*req.pharmacogenomics.marrow_scale(&d.id);
            if eff > chemo_eff_dose {
                chemo_eff_dose = eff;
            }
            if eff > 0.0 && (d.start_day > 0.0 || req.observation_day() < 13.0) {
                let el = (req.observation_day() - d.start_day).max(0.0);
                chemo_min_elapsed = Some(chemo_min_elapsed.map_or(el, |cur| cur.min(el)));
            }
        }
    }
    let chemo_effective_dose = if any_chemo_req {
        Some(chemo_eff_dose)
    } else if req.acute_clinical.chemo_cycle_day.is_some() {
        Some(1.0)
    } else {
        Some(0.0)
    };

    // 6c. Section D (Batch 1) Acute Clinical Organ-Disease Depth (APAP DILI, hERG QTc/plaque rupture, ARDS/asthma, sepsis/neutropenia)
    let acute_ctx = acute_clinical::AcuteClinicalContext {
        is_male: subject == "male_ref",
        horizon_days: req.horizon_days,
        alcohol_drinks_day: req.exposures.alcohol_drinks_day,
        liver_albumin_g_dl: closed_loop.albumin_g_dl,
        heart_scar_fraction: heart_out.end_state.total_scar_fraction(),
        lung_alveolar_integrity: lung_out.end_state.alveolar_integrity,
        lung_fev1_proxy_pct: lung_out.end_state.fev1_proxy_pct(),
        live_pao2_mmhg: closed_loop.pao2_mmhg,
        vessel_plaque_burden: vessel_out.end_state.athero_plaque_burden,
        vessel_plaque_instability: vessel_out.end_state.plaque_instability_index,
        vessel_endothelial_integrity: vessel_out.end_state.endothelial_integrity,
        kidney_egfr_ml_min: closed_loop.gfr_ml_min,
        sotalol_auc_fold,
        amiodarone_auc_fold,
        other_herg_auc_fold,
        rhabdo_k_delta_meq_l: systemic_out.hyperkalemia_delta_meq_l,
        dka_arterial_ph: systemic_out.dka_arterial_ph,
        chemo_effective_dose,
        chemo_elapsed_days: chemo_min_elapsed,
    };
    let mut acute_input = req.acute_clinical.clone();
    // Same origin and precedence as loops::solve. A new infection after a
    // healthy checkpoint does not inherit the subject's age as time infected.
    let infection_us = committed.as_ref().and_then(|(_, s, _)| s.episodes.infection)
        .unwrap_or(start_us);
    const US_PER_H: u64 = 3_600_000_000;
    let antibiotic_us = acute_input.sepsis_antibiotic_delay_hours
        .map(|h| infection_us.saturating_add((h * US_PER_H as f64).round() as u64))
        .or_else(|| req.drugs.iter()
            .filter(|d| d.id == "broad_spectrum_antibiotic" && d.dose_scale > 0.)
            .map(|d| (d.start_day * 86_400_000_000.).round() as u64).min());
    if let Some(at) = antibiotic_us.filter(|&us| us < elapsed_us
        && acute_input.sepsis_antibiotic_delay_hours.is_none()
        && acute_input.bacterial_sepsis_inoculum > 0.)
    {
        acute_input.sepsis_antibiotic_delay_hours =
            Some(at.saturating_sub(infection_us) as f64 / US_PER_H as f64);
    }
    // A supplied acute measurement owns K. Otherwise an explicit airway
    // baseline can define the initial challenge, including a no-dose arm.
    if acute_input.serum_potassium_mmol_l == 4.2 {
        if let Some(k) = req.reserve_v2.as_ref().and_then(u5::Reserve::airway_potassium) {
            acute_input.serum_potassium_mmol_l = k;
        }
    }
    if let Some(bus) = live {
        acute_input.serum_potassium_mmol_l += bus.snapshot.derived.serum_k_mmol_l-4.2;
    }
    // Analytic redistribution relative to the untreated endpoint. Never
    // integrate a second dose on resume or charge a urinary potassium loss.
    let potassium_shift = airway.filter(|a| a.delta_k_mmol_l < 0.).map(|a| {
        // Preserve the validated airway assay's distribution volumes for
        // isolated challenges. If coupled, use the actual water and K pools.
        let (ecf, icf_k) = if let Some(bus) = live {
            let s = bus.snapshot.stocks;
            (s.ecf_l(), s.potassium_icf_mmol)
        } else {
            let volume = if male { 14. } else { 12. };
            let cell_water = if male { 28. } else { 20.8 };
            (volume * size.lean, 140. * cell_water * size.lean)
        };
        let prior = acute_input.serum_potassium_mmol_l;
        let transfer = (-a.delta_k_mmol_l).min((prior - 2.).max(0.)) * ecf;
        acute_input.serum_potassium_mmol_l = (prior * ecf - transfer) / ecf;
        (ecf, prior, icf_k, transfer)
    });
    // The standardized challenge is a post-dose manoeuvre. A drug
    // order exactly at observation time cannot have acted yet.
    let mut post_dose = Vec::new();
    let mut acute_ids = all_drug_ids;
    if req.drugs.iter().any(|v| matches!(v.id.as_str(), "albuterol" | "dexamethasone")
        && (v.start_day * 86_400_000_000.).round() as u64 == elapsed_us) {
        post_dose.extend(all_drug_ids.iter().copied().filter(|&id| {
            !matches!(id, "albuterol" | "dexamethasone") || req.drugs.iter().any(|d|
                d.id == id && d.dose_scale > 0.
                    && ((d.start_day * 86_400_000_000.).round() as u64) < elapsed_us)
        }));
        acute_ids = &post_dose;
    }
    let mut acute_out = acute_clinical::evaluate_with_trace_at_marrow_day(
        &acute_input, acute_ids, &acute_ctx, apap, req.observation_day(), req.inherited_qtc);
    if regimen::legacy_marrow_assumption(req) {
        acute_out.json["immune_sepsis_and_marrow"]["course_history_scope"] = json!(
            "Earlier treatment history is unavailable. Undated chemotherapy assumes maintenance from day zero. For a new course supply the absolute start day."
        );
    }

    // Couple active antiplatelet inhibition (clopidogrel P2Y12 active metabolite & CYP2C19-independent aspirin COX-1)
    // into arterial plaque-rupture thrombus risk (strict no-op when neither drug is active).
    let base_coronary_thrombus = acute_out.json["heart_arrhythmia_and_thrombus"]
        ["coronary_thrombus_risk_index"]
        .as_f64()
        .unwrap_or(0.0);
    let base_cerebral_thrombus = acute_out.json["heart_arrhythmia_and_thrombus"]
        ["cerebral_thrombus_risk_index"]
        .as_f64()
        .unwrap_or(0.0);
    let antiplatelet_retention = if clopidogrel_active || aspirin_active {
        let clop_frac = (clopidogrel_p2y12_inhibition_pct / 100.0).clamp(0.0, 1.0);
        let asp_frac = (aspirin_cox1_inhibition_pct / 100.0).clamp(0.0, 1.0);
        ((1.0 - 0.65 * clop_frac) * (1.0 - 0.35 * asp_frac)).clamp(0.20, 1.0)
    } else {
        1.0
    };
    let plaque_rupture_thrombus_risk = (base_coronary_thrombus * antiplatelet_retention).clamp(0.0, 1.0);
    if clopidogrel_active || aspirin_active {
        if let Some(ht) = acute_out
            .json
            .get_mut("heart_arrhythmia_and_thrombus")
            .and_then(|v| v.as_object_mut())
        {
            ht.insert(
                "coronary_thrombus_risk_index".into(),
                json!(round4(plaque_rupture_thrombus_risk)),
            );
            ht.insert(
                "cerebral_thrombus_risk_index".into(),
                json!(round4((base_cerebral_thrombus * antiplatelet_retention).clamp(0.0, 1.0))),
            );
        }
    }
    let pgx_anticoagulant_antiplatelet = json!({
        "warfarin_active": warfarin_active,
        "warfarin_inr": round3(warfarin_inr),
        "bleeding_risk_index": round4(warfarin_bleeding_risk_index),
        "major_bleeding_risk": warfarin_major_bleeding_risk,
        "thromboembolic_failure_risk": warfarin_thromboembolic_failure_risk,
        "clopidogrel_active": clopidogrel_active,
        "clopidogrel_active_metabolite_fold": round3(clopidogrel_active_metabolite_fold),
        "clopidogrel_p2y12_inhibition_pct": round3(clopidogrel_p2y12_inhibition_pct),
        "clopidogrel_poor_responder": clopidogrel_poor_responder,
        "plaque_rupture_thrombus_risk": round4(plaque_rupture_thrombus_risk),
        "pmids": pk_barrier::PGX_PRODRUG_WARFARIN_PMIDS,
        "role": "illustrative_pgx_prodrug_and_anticoagulant_model",
    });

    // Additive Section C & D 3D tile remodeling handoff (separate from `organ_tile_remodeling` so
    // `tissue_remodel.rs::Profile::parse` strict unknown-field guard remains 100% compatible!)
    let ad_plaque_norm = (brain_neuro_out.report.alzheimers.amyloid_plaque_centiloid / 120.0)
        .clamp(0.0, 1.0);
    let dili_zone3_nec = acute_out.json["liver_dili"]["peak_zone3_necrosis_fraction"]
        .as_f64()
        .unwrap_or(0.0)
        .clamp(0.0, 1.0);
    let dr_pericyte_loss = systemic_out.json["diabetic_retinopathy"]["pericyte_loss_fraction"]
        .as_f64()
        .unwrap_or(0.0)
        .clamp(0.0, 1.0);
    let dr_neovasc = systemic_out.json["diabetic_retinopathy"]["neovascularization_index"]
        .as_f64()
        .unwrap_or(0.0)
        .clamp(0.0, 1.0);
    let dr_oedema = systemic_out.json["diabetic_retinopathy"]["macular_oedema_index"]
        .as_f64()
        .unwrap_or(0.0)
        .clamp(0.0, 1.0);
    // ARDS shunt excess & alveolar oedema (exact 0.0 when viral_pneumonia_severity <= 0.0)
    let ards_shunt = if req.acute_clinical.viral_pneumonia_severity > 0.0 {
        let raw_shunt = acute_out.json["lungs_ards_and_asthma"]["intrapulmonary_shunt_fraction"]
            .as_f64()
            .unwrap_or(0.03);
        ((raw_shunt - 0.03).max(0.0) / 0.42).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let alveolar_edema = if let Some(bus)=live.filter(|b|b.lung_active) {
        let baseline=crate::conservation_bus::CompartmentState::reference(bus.snapshot.subject);
        let water=bus.snapshot.stocks.extravascular_lung_water_l;
        let excess=(water/baseline.extravascular_lung_water_l-1.).clamp(0.,1.);
        let lung=&mut acute_out.json["lungs_ards_and_asthma"];
        lung["extravascular_lung_water_index"]=json!(excess);
        lung["alveolar_edema"]=json!(excess);
        lung["extravascular_lung_water_l"]=json!(water);
        lung["pao2_mmhg"]=json!(closed_loop.pao2_mmhg);
        lung["paco2_mmhg"]=json!(bus.snapshot.stocks.paco2_mmhg);
        let immune=&mut acute_out.json["immune_sepsis_and_marrow"];
        immune["current_map_mmhg"]=json!(bus.snapshot.derived.map_mmhg);
        immune["current_lactate_mmol_l"]=json!(bus.snapshot.derived.lactate_mmol_l);
        if let Some(window) = bus.sepsis {
            window.publish(immune, elapsed_us);
        }
        excess
    } else if req.acute_clinical.viral_pneumonia_severity > 0.0 {
        acute_out.json["lungs_ards_and_asthma"]["extravascular_lung_water_index"]
            .as_f64()
            .unwrap_or(0.0)
            .clamp(0.0, 1.0)
    } else {
        0.0
    };
    // Hypocellular marrow neutropenia severity [0, 1] (exact 0.0 when no chemo / ANC >= 4.2)
    let marrow_neutropenia = if acute_out.json["immune_sepsis_and_marrow"]["chemo_neutropenia_active"]
        .as_bool()
        .unwrap_or(false)
    {
        let anc_eff = if acute_out.json["immune_sepsis_and_marrow"]["chemo_cycle_day_evaluated"].is_number() {
            acute_out.json["immune_sepsis_and_marrow"]["anc_at_evaluated_day_1e9_l"]
                .as_f64()
                .unwrap_or(4.2)
        } else {
            acute_out.json["immune_sepsis_and_marrow"]["anc_nadir_1e9_l"]
                .as_f64()
                .unwrap_or(4.2)
        };
        (1.0 - (anc_eff / 4.2).clamp(0.0, 1.0)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    // Section E Trauma markers wired directly into tissue_remodel::Profile::parse (exact 0.0 when inactive)
    let fracture_callus = if trauma_out.json["blunt_impact"]["fractured"].as_bool().unwrap_or(false) {
        let shaft=&trauma_out.json["blunt_impact"]["repair"];
        if shaft.is_object() {
            // A haematoma is not mineralized callus. No permanent bright marker
            // once alignment, bridging and cortical remodelling have recovered.
            let bridge=trauma_out.json["blunt_impact"]["union_fraction"].as_f64().unwrap_or(0.0);
            (1.0-bridge).max(shaft["soft_callus_01"].as_f64().unwrap_or(0.0))
                .max(shaft["woven_callus_01"].as_f64().unwrap_or(0.0))
                .max(if shaft["malaligned"]==true {0.25} else {0.0})
        } else {0.0}
    } else {
        0.0
    };
    let pen_incision_wound = if trauma_out.json["penetrating"]["active"].as_bool().unwrap_or(false) {
        let tensile = trauma_out.json["penetrating"]["cutaneous_repair"]["collagen_tensile_strength_fraction"]
            .as_f64()
            .unwrap_or(1.0)
            .clamp(0.0, 1.0);
        (1.0 - tensile).clamp(0.0, 1.0)
    } else {
        0.0
    };
    // An intact bruise can have extensive dermal bleeding without an incision.
    let skin_tile_wound = pen_incision_wound;
    let pneumothorax_collapse = if trauma_out.json["penetrating"]["tension_pneumothorax"]["active"]
        .as_bool()
        .unwrap_or(false)
    {
        trauma_out.json["penetrating"]["tension_pneumothorax"]["ipsilateral_lung_collapse_fraction"]
            .as_f64()
            .unwrap_or(0.0)
            .clamp(0.0, 1.0)
    } else {
        0.0
    };
    // Live acute infection cascade metrics for downstream cross-system handoffs (exact 0 when inactive!)
    let raw_sepsis_inoc = req.acute_clinical.bacterial_sepsis_inoculum.clamp(0.0, 1.0);
    // Use only completed assay hours for live consumers, never the forecast.
    // Pre-treatment severity stays at the original inoculum. Preserve a
    // dated list of subsequent drive changes for systemic factor turnover.
    let mut sepsis_cytokine_peak = 0.0;
    let mut treated = Vec::new();
    if let Some(prefix) = &acute_out.cytokine_prefix {
        let last = (elapsed_us.saturating_sub(infection_us) / US_PER_H).min(72) as usize;
        sepsis_cytokine_peak = prefix[last];
        if let Some(at) = antibiotic_us.filter(|&us| us < elapsed_us) {
            let onset = at.max(infection_us);
            let first = ((onset - infection_us) / US_PER_H).min(72) as usize;
            for (hour, peak) in prefix.iter().enumerate().take(last + 1).skip(first) {
                let edge = onset.max(infection_us + hour as u64 * US_PER_H);
                let drive = raw_sepsis_inoc.min(*peak);
                if edge < elapsed_us && treated.last().map(|&(_, v)| v) != Some(drive) {
                    treated.push((edge, drive));
                }
            }
        }
    }
    let sepsis_peak_lactate = acute_out.json["immune_sepsis_and_marrow"]["sepsis_peak_lactate_mmol_l"]
        .as_f64()
        .unwrap_or(1.0);
    let sepsis_min_map = acute_out.json["immune_sepsis_and_marrow"]["sepsis_min_map_mmhg"]
        .as_f64()
        .unwrap_or(90.0);
    let viral_ards_sev = req.acute_clinical.viral_pneumonia_severity.clamp(0.0, 1.0);
    // Append innate neutrophil mobilization routes for active bacterial sepsis or viral ARDS
    if sepsis_cytokine_peak > 0.05 {
        vascular_cell_transport.push(json!({
            "route_id": "sepsis_neutrophil_mobilization",
            "cell_type": "neutrophil",
            "source_organ": "bone_marrow",
            "target_organ": "lungs",
            "vessel_waypoints": [
                "marrow_sinusoids",
                "vena_cava",
                "right_heart",
                "pulmonary_artery",
                "pulmonary_capillaries",
            ],
            "flux_intensity": round4(sepsis_cytokine_peak.min(1.0)),
            "speed_scale": 1.20,
            "arrest_probability": 0.78,
            "occlusion_territory": Value::Null,
        }));
    }
    if viral_ards_sev > 0.05 {
        vascular_cell_transport.push(json!({
            "route_id": "ards_pulmonary_neutrophil_recruitment",
            "cell_type": "neutrophil",
            "source_organ": "bone_marrow",
            "target_organ": "lungs",
            "vessel_waypoints": [
                "marrow_sinusoids",
                "vena_cava",
                "right_heart",
                "pulmonary_artery",
                "pulmonary_capillaries",
            ],
            "flux_intensity": round4((0.85 * viral_ards_sev).min(1.0)),
            "speed_scale": 1.15,
            "arrest_probability": 0.80,
            "occlusion_territory": Value::Null,
        }));
    }
    if trauma_out.skin_neutrophil_drive_01 > 0.01 {
        vascular_cell_transport.push(json!({
            "route_id": "skin_trauma_neutrophil_mobilization",
            "cell_type": "neutrophil",
            "source_organ": "bone_marrow",
            "target_organ": "skin",
            "vessel_waypoints": [
                "marrow_sinusoids",
                "vena_cava",
                "right_heart",
                "left_heart",
                "aorta",
                "cutaneous_capillaries",
            ],
            "flux_intensity": round4(trauma_out.skin_neutrophil_drive_01.clamp(0.0, 1.0)),
            "speed_scale": 1.10,
            "arrest_probability": 0.76,
            "occlusion_territory": Value::Null,
        }));
    }

    // Normalized [0..1] per-organ 3D cell-generator remodeling parameters (directly wired to tissue_remodel::Profile::parse!)
    let mut organ_tile_remodeling = build_organ_tile_remodeling(
        req.horizon_days,
        &active_drug_scales,
        &x,
        &heart_out,
        &lung_out,
        &liver_out,
        &kidney_out,
        &vessel_out,
        &brain_out,
        cirrhosis_hcc_caf_boost,
        &oncology_and_stroma,
        ad_plaque_norm,
        brain_neuro_out.hippocampal_atrophy_fraction.clamp(0.0, 1.0),
        (1.0 - brain_neuro_out.myelin_integrity).clamp(0.0, 1.0),
        dili_zone3_nec,
        dr_pericyte_loss,
        dr_neovasc,
        ards_shunt,
        alveolar_edema,
        marrow_neutropenia,
        fracture_callus,
        skin_tile_wound,
        pneumothorax_collapse,
        sepsis_cytokine_peak,
        viral_ards_sev,
    );
    let extended_organ_tile_remodeling = json!({
        "brain": {
            "organ_id": "brain",
            "amyloid_plaque": round4(ad_plaque_norm),
            "hippocampal_atrophy": round4(brain_neuro_out.hippocampal_atrophy_fraction.clamp(0.0, 1.0)),
            "demyelination": round4((1.0 - brain_neuro_out.myelin_integrity).clamp(0.0, 1.0)),
            "glial_scar": round4(brain_out.end_state.glial_scar_fraction.clamp(0.0, 1.0)),
            "neuronal_loss": round4((1.0 - brain_out.end_state.viable_neuron_fraction()).clamp(0.0, 1.0)),
            "microglia_activation": round4(brain_out.end_state.microglia_activation.clamp(0.0, 1.0)),
        },
        "liver": {
            "organ_id": "liver",
            "zone3_necrosis": round4(dili_zone3_nec),
            "steatosis_fraction": round4(liver_out.end_state.steatosis_fraction.clamp(0.0, 1.0)),
            "fibrosis_scar": round4(liver_out.end_state.total_fibrosis_scar().clamp(0.0, 1.0)),
        },
        "eye": {
            "organ_id": "eye",
            "pericyte_loss": round4(dr_pericyte_loss),
            "retinal_neovasc": round4(dr_neovasc),
            "macular_oedema": round4(dr_oedema),
        },
    });

    // Tier 1 Batch 2: Thyroid/Adrenal (HPT/HPA), Bone/Mineral (PTH/VitD/Ca/PO4), Iron/Hepcidin/Erythropoiesis
    // Strictly additive outputs — zero mutation of existing organ/PK/DDI/GI/oncology fields when omitted!
    let sepsis_sev = if raw_sepsis_inoc <= 1e-9 {
        0.0
    } else {
        treated.last().map_or(raw_sepsis_inoc, |&(_, drive)| drive)
    };
    let mut endocrine_out = if (endo_state.d1_starv - 1.0).abs() > 1e-12 {
        endocrine_axes::evaluate_with_starvation(
            &axis_input,
            endocrine_axes::EndocrineContext {
                is_male: subject == "male_ref",
                horizon_days: age_end as f64 / 86_400_000_000.,
                sepsis_severity: sepsis_sev,
                trauma_stress,
            },
            Some(hpa_end as f64 / 86_400_000_000.),
            adrenal.as_ref(),
            endo_state.d1_starv,
        )
    } else if sepsis_sev == initial_sepsis {
        early_axes
    } else {
        axes_at(sepsis_sev, elapsed_us, adrenal.as_ref())
    };
    if (endo_state.d1_starv - 1.0).abs() > 1e-12 {
        closed_loop.thyroid_turnover = endocrine_out.bmr_fold;
    }
    endocrine_out.json["active"] = json!(true);
    let bone_metastasis_burden = oncology_and_stroma["metastatic_tropism"]["sites"]
        .as_array()
        .and_then(|sites| {
            sites
                .iter()
                .find(|s| s["organ_id"].as_str() == Some("bone"))
                .and_then(|s| s["end_burden"].as_f64())
        })
        .unwrap_or(0.0)
        .clamp(0.0, 1.0);
    let bone_in_aged = if let Some(m) = age_mod_end {
        if subject != "male_ref"
            && m.menopause_drive > 0.0
            && req.bone_mineral.is_engaged_for_sex(false)
        {
            let mut bm = req.bone_mineral.clone();
            bm.postmenopausal_estrogen_loss = bm.postmenopausal_estrogen_loss.max(m.menopause_drive);
            Some(bm)
        } else {
            None
        }
    } else {
        None
    };
    let bone = bone_in_aged.as_ref().unwrap_or(&req.bone_mineral);
    // Bind the cofactor before either endocrine pathway is evaluated.
    // A post-hoc change to the urinary report misses endogenous signalling.
    let mut gated;
    let bone = if let Some(r) = req.excretion.renal().filter(|r| r.kl_activity != 1.) {
        if bone.renal_challenge.renal_membrane_klotho_competence != 1. {
            return Err("duplicate renal Klotho activity".into());
        }
        gated = bone.clone();
        gated.renal_challenge.renal_membrane_klotho_competence = r.kl_activity;
        &gated
    } else { bone };
    // Preserve the indexed comparison for chronic response curves. The
    // actual endpoint, including any acute loss, still drives clearance and
    // the filtered mass budget in mL/min. NIDDK, Determining Drug Dosing
    // in Adults with Chronic Kidney Disease, body surface area section.
    let index = req.excretion.renal().and_then(|r| r.indexed_gfr);
    let normalize = |flow: f64| index.map_or(flow, |g| flow * (1.73 / g.bsa_m2));
    let comparison = normalize(closed_loop.gfr_ml_min);
    let bc = bone_mineral::BoneMineralContext {
        is_male: subject == "male_ref",
        horizon_days: req.horizon_days,
        gfr_ml_min: comparison,
        bone_metastasis_burden,
        glucocorticoid_excess: endocrine_out.total_glucocorticoid_excess,
        endocrine_input: Some(&req.endocrine_axes),
        sepsis_severity: sepsis_sev,
        trauma_stress,
    };
    let terminal_cancer_burden = oncology_and_stroma["clonal_relapse"]["total_burden_fraction"]
        .as_array()
        .and_then(|a| a.last())
        .and_then(|v| v.as_f64())
        .unwrap_or(0.0)
        .clamp(0.0, 1.0);
    let ic = iron_heme::IronHemeContext {
        is_male: subject == "male_ref",
        horizon_days: req.horizon_days,
        gfr_ml_min: comparison,
        epo_mu_ml: closed_loop.epo_mu_ml,
        sepsis_severity: sepsis_sev,
        cancer_burden: terminal_cancer_burden,
        il6_gene_l2: x("IL6"),
        chemo_myelosuppression: marrow_neutropenia,
        trauma_blood_loss_ml: trauma_ext_blood_loss_ml,
        trauma_fracture_hematoma_ml: trauma_fracture_blood_loss_ml,
    };
    // Keep legacy bone-first evaluation. U1 advances Fe and separate FGF pools
    // before evaluating renal chemistry. Never replay a late Fe endpoint into BMD.
    // A terminal observation is not a dated history. Never extrapolate a
    // bleed, shock, terminal tumour burden or relative (unitless) treatment
    // across the preceding years of a conserved mg ledger.
    let mut background = ic;
    // Scheduled oral replacement belongs to the recovery solver during a
    // donation/altitude study. Do not credit it to a second Hb response.
    let mut background_iron = req.iron_heme.clone();
    if background_iron.recovery_requested() {
        background_iron.oral_iron_load = 0.;
    }
    let sampled = ic.trauma_blood_loss_ml > 0. || ic.trauma_fracture_hematoma_ml > 0.
        || ic.sepsis_severity > 0. || ic.cancer_burden > 0. || ic.chemo_myelosuppression > 0.
        || (req.iron_v2.is_none() && (background_iron.oral_iron_load > 0.
            || req.iron_heme.iv_iron_load > 0. || req.iron_heme.inflammation_il6_load > 0.
            || req.iron_heme.chronic_blood_loss_ml_day > 0.));
    if sampled && req.iron_v2.is_none() {
        background.trauma_blood_loss_ml = 0.;
        background.trauma_fracture_hematoma_ml = 0.;
        background.sepsis_severity = 0.;
        background.cancer_burden = 0.;
        background.chemo_myelosuppression = 0.;
    }
    let baseline = iron_heme::flux::Input::basal();
    let u = req.iron_v2.as_deref().unwrap_or(&baseline);
    let opening_kidney = saved_kidney.unwrap_or_else(KidneyState::healthy);
    let renal_path = if let Some(bus) = live {
        let mut samples = committed.as_ref().map(|(_,save,_)| save.iron_samples.clone()).unwrap_or_default();
        if index.is_some() {
            for (_, _, value) in &mut samples { *value = normalize(*value); }
        }
        iron_heme::flux::RenalCourse::acute(start_us, samples, normalize(bus.snapshot.derived.gfr_ml_min))
    } else if indexed_capacity.is_some() {
        None
    } else {
        let origin = age_mod_end.map(|_| {
            let saved = req.checkpoint.as_ref().and_then(|p| p.ageing_v2.as_ref());
            saved.map_or(migration_origin.unwrap_or(req.ageing_senescence.baseline_age_years),
                |v| v.age_origin_years)
        });
        let systemic = systemic_clinical::compute_systemic_physio_deltas(&req.systemic_clinical);
        let systemic_active = !(systemic.albumin_drop_g_dl.abs() <= 1e-9
            && systemic.hct_delta.abs() <= 1e-9 && systemic.egfr_drop_ml_min.abs() <= 1e-9);
        let trauma_active = trauma_out.egfr_drop_ml_min.abs() > 1e-9 || trauma_out.hct_delta.abs() > 1e-9;
        iron_heme::flux::RenalCourse::chronic(
            start_us, dt_us, opening_kidney.egfr_proxy_ml_min(), kidney_out.end_state.egfr_proxy_ml_min(),
            |grid| {
                if kidney_out.end_state == opening_kidney {
                    return vec![opening_kidney.egfr_proxy_ml_min(); grid.len() - 1];
                }
                let mut path = Vec::with_capacity(grid.len() - 1);
                kidney_course(&req.exposures, grid, all_drug_ids, crs2_hypoperfusion,
                    &x, None, saved_kidney, None, None, Some(&mut path));
                path
            },
            |us, gfr| {
                if kidney_out.end_state == opening_kidney {
                    return age_at(us as f64 / PHYS_DAY as f64).gfr_ml_min;
                }
                // GFR-only projection of clinical_background, trauma and
                // BodySize::apply. Preserve the two separate lower clamps.
                let aged = origin.map_or(gfr, |y| {
                    let age = (y + us as f64 / PHYS_DAY as f64 / 365.25).clamp(18., 100.);
                    gfr * ageing_senescence::gfr_rel_ratio(age, male)
                });
                let mut projected = (aged * 1.0).clamp(8., 130.);
                if systemic_active {
                    projected = (projected - systemic.egfr_drop_ml_min).clamp(6., 130.);
                }
                if trauma_active {
                    projected = (projected - trauma_out.egfr_drop_ml_min).clamp(6., 130.);
                }
                projected * (size.area * bmr)
            },
        )
    };
    let mut course_bone = bone.clone();
    course_bone.acute = live.map(|bus| {
        let unified = intake.as_ref().is_some_and(|day| day.unified);
        (bus.snapshot.derived.minerals, bus.mineral_rates(unified))
    });
    let turnover = course_bone.resume(
        req.checkpoint.as_ref().and_then(|c| c.bone_turnover.as_ref()), bc,
        start_us, dt_us, hpa_at_entry,
        adrenal.is_some() || initial_sepsis > 0. || bone_in_aged.is_some(),
    )?;
    let marrow = committed.as_ref().and_then(|(_,saved,_)| saved.marrow.as_deref());
    let cells = match marrow {
        Some(m) => Some(m.memory.clone()),
        None => hematopoiesis::standalone(req,start_us,dt_us,hematopoiesis::phase(routine.as_ref(),start_us))?,
    };
    // The shared path already committed iron and FGF. Project it at the
    // endpoint without backdating the terminal GFR or advancing U1 twice.
    let (prior_iron, path) = if let Some(m) = marrow {
        background.horizon_days = 0.;
        (Some(&m.iron), None)
    } else {
        (req.checkpoint.as_ref().and_then(|cp| cp.iron_v2.as_ref()), renal_path)
    };
    let mut state = iron_heme::flux::evaluate_with_meals(u, &background_iron, background, &course_bone, bc,
        prior_iron, path, intake.as_ref().filter(|i|i.unified), innate)?;
    let mut bone_mineral_out = state.bone;
    let bone_turnover = turnover.map(|p| p.finish(male, &bone_mineral_out));
    bone_mineral_out.json["active"] = json!(true);
    let iron_checkpoint = Some(state.checkpoint);
    // Read before the optional undated assay and donation/altitude overlay.
    let stock_hb_g_dl = state.iron.hb_g_dl;
    let iron_assay = if req.iron_v2.is_none() {
        iron_heme::AssayHistory::advance(&background_iron,
            req.checkpoint.as_ref().and_then(|cp| cp.iron_assay), start_us, dt_us)?
    } else { None };
    let mut iron_heme_out = if sampled && marrow.is_none() {
        let mut obs = iron_heme::evaluate_assay(&background_iron, ic, iron_assay);
        obs.json["iron_v2"] = state.iron.json["iron_v2"].take();
        obs.json["iron_v2"]["scope"] = json!("background stocks only, undated acute exposures sampled separately");
        bone_mineral_out.json["fgf23_v2"]["iron_as_of"] = json!({
            "ferritin_ng_ml":obs.ferritin_ng_ml, "hepcidin_ng_ml":obs.hepcidin_ng_ml,
            "transferrin_sat_pct":obs.transferrin_sat_pct
        });
        obs
    } else { state.iron };
    if let Some(bus) = live.filter(|_| marrow.is_some()) {
        // U1 stores Fe and Hb at reference blood volume. A simultaneous
        // loss of cells and plasma must not masquerade as immediate dilution.
        let s = &bus.snapshot.stocks;
        let r = crate::conservation_bus::CompartmentState::reference(bus.snapshot.subject);
        let volume = s.rbc_volume_l + s.plasma_volume_l;
        let hb_mass_g = stock_hb_g_dl * 10. * (r.rbc_volume_l + r.plasma_volume_l);
        iron_heme_out.hb_g_dl = hb_mass_g / (10. * volume);
        iron_heme_out.json["hb_g_dl"] = json!(round3(iron_heme_out.hb_g_dl));
        iron_heme_out.json["iron_v2"]["hb_mass_g"] = json!(hb_mass_g);
    }
    if req.iron_heme.recovery_requested() {
        let mut ctx = ic;
        if let Some(cp) = req.checkpoint.as_ref().and_then(|c| c.spine.as_ref()) {
            ctx.horizon_days += cp.recovery_us as f64 / 86_400_000_000.;
        }
        if marrow.is_some() && req.iron_heme.donation_ml == 0. {
            iron_heme_out.attach_recovery_reference(&req.iron_heme, ctx);
        } else {
            iron_heme_out.apply_recovery(&req.iron_heme, ctx);
        }
    }

    if index.is_some() {
        for report in [&mut bone_mineral_out.json, &mut iron_heme_out.json] {
            report["coupled_gfr_ml_min"] = json!(closed_loop.gfr_ml_min);
            report["gfr_ml_min_per_1_73m2"] = json!(comparison);
            report["filtration_scope"] = json!("Indexed sensitivity at the supplied body area. A single measurement cannot establish chronicity.");
        }
    }
    let lookup_pk_occ = |drug_id: &str| -> f64 {
        drug_pk_pd
            .iter()
            .find(|r| r["drug_id"].as_str() == Some(drug_id))
            .and_then(|r| r["target_occupancy_pct"].as_f64())
            .map(|pct| (pct / 100.0).clamp(0.0, 1.0))
            .unwrap_or(0.0)
    };
    let lookup_active_scale = |drug_id: &str| -> f64 {
        active_drug_scales
            .iter()
            .find(|&&(id, _)| id == drug_id)
            .map(|&(_, sc)| sc.max(0.0))
            .unwrap_or(0.0)
    };
    let warfarin_inr_proxy = warfarin_active.then_some(warfarin_inr);
    let aspirin_cox_inhibition = if aspirin_active {
        (aspirin_cox1_inhibition_pct / 100.0).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let alt_sc = lookup_active_scale("alteplase");
    let alteplase_drive = if alt_sc > 0.0 {
        (alt_sc / (0.25 + alt_sc)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let coag_input_rt = if let Some(s) = req.elapsed_seconds {
        if req.coagulation.enabled && (req.coagulation.elapsed_min - 60.0).abs() < 1e-12 {
            let mut c = req.coagulation.clone();
            c.elapsed_min = (s / 60.0).clamp(0.0, 1440.0);
            Some(c)
        } else {
            None
        }
    } else {
        None
    };
    let hepatic_bus=live.filter(|b|b.liver_active);
    let mut hepatic = coagulation::HepaticSupply::new(
        liver_out.end_state.irreversible_cirrhosis_scar, hepatic_bus,
    );
    if live.is_some() || cells.is_some() {
        let c = cells.as_ref().map_or(hematopoiesis::Cells::REST, |m|m.current);
        hepatic.platelets = c.platelets;
        let reserve = live.map_or(1.,|b|b.snapshot.stocks.hepatic_synthetic_reserve);
        iron_heme_out.json["hematopoiesis"] = c.report(reserve);
    }
    let warfarin = req.drugs.iter().find(|d| d.id == "warfarin" && d.dose_scale > 0.);
    let mut coagulation_out = coagulation::evaluate_with_reserve(
        coag_input_rt.as_ref().unwrap_or(&req.coagulation),
        coagulation::CoagulationContext {
            is_male: subject == "male_ref",
            horizon_days: req.horizon_days,
            hct_fraction: closed_loop.hct_fraction,
            warfarin_vk_inhibition: lookup_pk_occ("warfarin"),
            warfarin_inr_proxy,
            clopidogrel_p2y12_inhibition: if clopidogrel_active {
                (clopidogrel_p2y12_inhibition_pct / 100.0).clamp(0.0, 1.0)
            } else {
                0.0
            },
            aspirin_cox_inhibition,
            alteplase_drive,
            // The cutaneous tensile deficit can persist long after bleeding.
            // Only actual penetrating loss exposes a local platelet pool.
            trauma_wound_drive: trauma_out.json["penetrating"]["blood_volume_baseline_ml"]
                .as_f64().filter(|&v| v > 0.0)
                .map_or(0.0, |v| (trauma_ext_blood_loss_ml / v).clamp(0.0, 1.0)),
            trauma_blood_loss_ml: trauma_gross_blood_loss_ml,
            // The anchor key describes the underlying infection, not
            // the most recent hourly sample of its treatment response.
            sepsis_drive: if treated.is_empty() { sepsis_sev } else { raw_sepsis_inoc },
            plaque_instability_drive: vessel_out.end_state.plaque_instability_index.clamp(0.0, 1.0),
            cancer_burden_drive: terminal_cancer_burden,
        },
        hepatic,
        saved.and_then(|m| m.factor_course),
        warfarin,
        start_us, dt_us, &treated,
    )?;
    hepatic.publish(&mut coagulation_out, &mut acute_out.json["liver_dili"], hepatic_bus);
    let primary_cancer_organ_static: Option<&'static str> = match oncology_and_stroma["organ"].as_str() {
        Some("breast") => Some("breast"),
        Some("lungs") => Some("lungs"),
        Some("colon") => Some("colon"),
        Some("gut") => Some("gut"),
        Some("skin") => Some("skin"),
        Some("prostate") => Some("prostate"),
        Some("brain") => Some("brain"),
        Some("liver") => Some("liver"),
        Some("pancreas") => Some("pancreas"),
        Some("kidney") => Some("kidney"),
        Some("bone_marrow") => Some("bone_marrow"),
        _ => None,
    };
    let lymph_ctx = lymphatics::LymphaticsContext {
        is_male: subject == "male_ref",
        hct_fraction: closed_loop.hct_fraction,
        albumin_g_dl: closed_loop.albumin_g_dl,
        portal_flow_ml_min: closed_loop.portal_flow_ml_min,
        liver_fibrosis_scar: hepatic_scar,
        lvef_pct: heart_out.end_state.lvef_proxy_pct(),
        primary_cancer_organ: primary_cancer_organ_static,
        cancer_burden: terminal_cancer_burden,
    };
    let prior = req.checkpoint.as_ref().and_then(|cp| cp.lipid_v2.as_ref());
    let basal_lipid = lipoprotein_tg::Input::basal(req);
    let (lymphatics_out, mut lipids) = lipoprotein_tg::evaluate(req, subject,
        req.lipid_v2.as_ref().unwrap_or(&basal_lipid), prior, lymph_ctx)?;
    if let Some(bus)=live {
        let x=bus.snapshot.stocks;
        lipids.report.add_dietary_tg(x.chylomicron_tg_plasma_delta_mmol,x.plasma_volume_l);
    }
    let lipid = Some(lipids);
    let gi_col_transit_h = if gi_transit_out.active {
        gi_transit_out.json["colonic_transit_h"]
            .as_f64()
            .unwrap_or(32.0)
    } else if ibs_d_active {
        11.4901
    } else {
        32.0
    };
    // Final Tier 1 + Tier 2 Physiology Wave: Humoral/FcRn/Complement/CRS, Autonomic/HRV/Chemoreflex,
    // Biliary/CCK/Urea/UGT1A1, and Systemic Homeostasis T2 (Heat/Sleep/Airway/Acid-Base).
    // Strictly additive outputs — zero mutation of existing fields when omitted or disabled!
    let plasma_vol_l = humoral_immune::plasma_l(subject == "male_ref", closed_loop.hct_fraction);
    let mut humoral = req.humoral_immune.at_host(req.horizon_days, lookup_pk_occ("tacrolimus"));
    let immune_origin = if humoral.couple_host_context && raw_sepsis_inoc > 0. {
        infection_us
    } else {
        let origin = req.humoral_origin_us().unwrap_or(0);
        if origin > start_us {
            return Err("humoral challenge origin is in the future".into());
        }
        origin
    };
    // Keep independent fixed-window assays. In a live cytokine challenge
    // the assay may end earlier, but never beyond the cumulative host cursor.
    let timed_host = req.elapsed_seconds.is_some() || req.checkpoint.is_some() || elapsed_us > 0;
    if timed_host && (humoral.couple_host_context || humoral.t_cell_activation_drive > 0.
        || humoral.sepsis_inflammation_drive > 0.)
    {
        let host_min = elapsed_us.saturating_sub(immune_origin) as f64 / 60_000_000.;
        humoral.elapsed_min = humoral.elapsed_min.min(host_min);
    }
    let catalog_start_min = req.drugs.iter()
        .filter(|d| d.id == "tocilizumab" && d.dose_scale > 0.)
        .map(|d| (d.start_day * 86_400_000_000.).round() as u64).min()
        .unwrap_or(0).saturating_sub(immune_origin) as f64 / 60_000_000.;
    let cytokine_history = if sample_host && live.is_some() {
        let previous = req.checkpoint.as_ref().and_then(|c| c.cytokine_history.as_ref());
        humoral_immune::HostHistory::advance(previous, infection_us, elapsed_us,
            &volume_samples, raw_sepsis_inoc, &treated, |at, drive| {
            let ago = elapsed_us.saturating_sub(at);
            let excess = if let (Some(reserve), Some(clock), Some(_)) =
                (&req.reserve_v2, &reserve_clock, &adrenal) {
                let boundary = reserve.adrenal(clock.elapsed_us.saturating_sub(ago))?;
                axes_at(drive, at, boundary.as_ref()).total_glucocorticoid_excess
            } else {
                endocrine_axes::glucocorticoid_excess_at_day(&axis_input, drive, trauma_stress,
                    hpa_end.saturating_sub(ago) as f64 / PHYS_DAY as f64)
            };
            Ok(excess.clamp(0., 0.85))
        })?
    } else { None };
    let coupled = cytokine_history.as_ref().filter(|_| humoral.couple_host_context);
    let mut immune_edges = Vec::new();
    if let Some(trace) = coupled {
        immune_edges.extend(trace.edges());
    } else if humoral.couple_host_context {
        immune_edges.extend(treated.iter().map(|&(us, v)| {
            (us.saturating_sub(immune_origin) as f64 / 60_000_000., v)
        }));
    }
    let mut humoral_immune_out = humoral_immune::evaluate_at(
        &humoral,
        humoral_immune::HumoralContext {
            is_male: subject == "male_ref",
            plasma_volume_l: plasma_vol_l,
            host_sepsis_drive: if treated.is_empty() { sepsis_sev } else { raw_sepsis_inoc },
            host_tocilizumab_occ: lookup_pk_occ("tocilizumab"),
            host_glucocorticoid_suppression: endocrine_out
                .total_glucocorticoid_excess
                .clamp(0.0, 0.85),
        },
        catalog_start_min,
        &immune_edges,
        coupled,
    );
    if sample_host && humoral.couple_host_context && elapsed_us > immune_origin {
        humoral_immune_out.json["cytokine_storm"]["host_history_scope"] = json!(
            if cytokine_history.is_some() {
                "Plasma volume and endogenous suppression use the beginning of each circulation step. The infection signal follows its recorded treatment times."
            } else {
                "Earlier host inputs unavailable. The assay uses endpoint plasma volume and suppression. Historical peak continuity is unverified."
            }
        );
    }
    let host_il6r_block = if !humoral.couple_host_context && catalog_start_min < humoral.elapsed_min {
        // A standalone challenge ignores catalog PK internally. Preserve
        // its separate host-only blockade after the catalog start.
        humoral_immune_out.effective_blockade.max(lookup_pk_occ("tocilizumab"))
    } else {
        humoral_immune_out.effective_blockade
    };
    let host_effective_il6_pg_ml = if humoral_immune_out.active {
        (humoral_immune_out.il6_free_pg_ml * (1.0 - host_il6r_block)).clamp(0.0, 5000.0)
    } else {
        0.0
    };
    let host_pyrogenic_active = raw_sepsis_inoc > 1e-6 || host_effective_il6_pg_ml > 2.0;
    let host_antipyretic_block = aspirin_cox_inhibition
        .max(lookup_pk_occ("acetaminophen"))
        .max(lookup_pk_occ("ibuprofen"))
        .clamp(0.0, 1.0);
    let need_acid_base_wire = req.systemic_homeostasis_t2.acid_base.enabled
        && raw_sepsis_inoc > 1e-6
        && sepsis_peak_lactate > 1.0;
    let need_heat_fever_wire =
        req.systemic_homeostasis_t2.heat_loss.physical_request() && host_pyrogenic_active;
    let heat_context = systemic_homeostasis_t2::SystemicHomeostasisT2Context {
        is_male: subject == "male_ref",
        gfr_ml_min: closed_loop.gfr_ml_min,
        albumin_g_dl: closed_loop.albumin_g_dl,
        sweat_capacity_rel: age_mod_end.map(|m| m.sweat_capacity_rel).unwrap_or(1.),
        sleep_phase_advance_min: age_mod_end.map(|m| m.sleep_phase_advance_min).unwrap_or(0.),
        sleep_mel_amp_rel: age_mod_end.map(|m| m.sleep_mel_amp_rel).unwrap_or(1.),
        airway_mucociliary_vel_scale: age_mod_end.map(|m| m.mucociliary_vel_scale).unwrap_or(1.),
    };
    let other_bb = beta.cardiac;
    let host_bb_occ = beta.all;
    let autonomic_in = if req.autonomic.enabled && req.autonomic.couple_host_context {
        let mut a = req.autonomic.clone();
        if raw_sepsis_inoc > 1e-6 && sepsis_min_map < 85.0 {
            let sepsis_symp_drive = ((85.0 - sepsis_min_map) / 45.0).clamp(0.0, 1.2);
            a.non_exercise_sympathetic_drive = a
                .non_exercise_sympathetic_drive
                .max(sepsis_symp_drive);
        }
        Some(a)
    } else {
        None
    };
    let reflex = &autonomic_in.as_ref().unwrap_or(&req.autonomic).at_host(
        reflex_hours, &req.systemic_homeostasis_t2.acid_base, subject == "male_ref",
        closed_loop.gfr_ml_min, closed_loop.albumin_g_dl, pre_airway_o2);
    // Match the pressure solver's ACE site. A later PK readout must not
    // supply a second, different exposure to the same active circulation.
    let shared_ace = live.map(|_| loops::ace_target(req, elapsed_us));
    let reflex_ctx=autonomic::AutonomicContext {
            is_male: subject == "male_ref",
            host_beta_blocker_occ: host_bb_occ,
            host_acei_occ: shared_ace.unwrap_or_else(|| lookup_pk_occ("lisinopril")),
            host_pao2_mmhg: pre_airway_o2,
            age_brs_scale: age_mod_end.map(|m| m.brs_rel_to_35).unwrap_or(1.0),
            age_hr_max_bpm: age_mod_end.map(|m| m.hr_max_bpm),
        };
    // One reference filtrate. Resolve segment transport before the
    // pressure-volume, heat and acid-base steps so the new stocks are
    // physiological inputs. A measured bladder inflow remains sovereign.
    let mut ex = req.excretion.clone();
    let male = subject == "male_ref";
    let collection = ex.is_urinary_engaged_for_sex(male);
    if let Some(r) = ex.renal_v2.as_mut().filter(|r| r.active) {
        if live.is_some() {
            // Keep the caller's capacity on req, while this private
            // collection uses the endpoint filtration that drives PK.
            if let Some(g) = &mut r.indexed_gfr {
                g.ml_min_per_1_73m2 = closed_loop.gfr_ml_min * 1.73 / g.bsa_m2;
            }
        }
        if live.is_some() {
            // Keep the isolated challenge's counterfactual chemistry local
            // to its collection. It cannot overwrite a committed blood sample.
            let mut assay = bone_mineral_out.clone();
            crate::renal_tubular::couple_challenge(r, &mut assay, closed_loop.gfr_ml_min, bone)?;
        } else {
            crate::renal_tubular::couple_challenge(r, &mut bone_mineral_out, closed_loop.gfr_ml_min, bone)?;
        }
    }
    let reference = ex
        .renal()
        .cloned()
        .unwrap_or_else(|| crate::renal_tubular::RenalInput::resting(&bone_mineral_out));
    let mut sample =
        crate::renal_tubular::Collection::new(&reference, male, closed_loop.gfr_ml_min, 1.);
    let volume = sample.advance(0., 60., 0., 0.);
    let mut reference_sample = sample.finish(volume);
    // The regional clock retains the unrounded fractional interval across saves.
    let cardiac_time = offset_us + dt_us;
    let reflex_gain = if req.autonomic.freeze_baroreflex {
        0.
    } else {
        age_mod_end.map_or(1., |m| m.brs_rel_to_35.min(1.))
            * (1. - meal_beta.unwrap_or(host_bb_occ).max(other_bb))
    };
    let beat = |pump_input, us, autonomic_out: &autonomic::AutonomicOutput| {
        crate::cardiovascular::evaluate(
            autonomic::postural_preload(pump_input, autonomic_out, routine.is_some(), male),
            subject == "male_ref",
            autonomic_out,
            heart_out.end_state.lvef_proxy_pct() / 60.,
            us,
            (req.exposures.chronic_hypertension_mmhg / 120.0).max(1.0),
            cardiac_drive.rate(cardiac_time.saturating_sub(us)),
            reflex_gain,
        )
    };
    // Feed the PV boundary back only when stenosis limits perfusion.
    // Each trial starts from the same checkpoint, so no second collection
    // or additional elapsed time is booked during the fixed-point solve.
    let mut renal_flow = 1.;
    let mut passes = 0;
    let (segments, nephron_recovery, renal_delta, pump_input, (pv, forward_co, wave),
        mut autonomic_out, controller, systemic_t2_in, mut systemic_homeostasis_t2_out, mut physical_exchange, boundary) = loop {
        let (segments, recovery, delta) =
            crate::nephron_segments::evaluate(req, male, &reference_sample, renal_flow, live)?;
        let renal_delta = delta;
        let systemic_t2_in = if routine.is_some() || need_acid_base_wire || need_heat_fever_wire || local_clock.is_some() || renal_delta.active() {
            let mut t2 = req.systemic_homeostasis_t2.clone();
            t2.heat_loss.daily=routine.as_ref().map(|clock|clock.oxygen(elapsed_us));
            if renal_delta.active() {
                t2.heat_loss.renal_delta = renal_delta;
                let ab = &mut t2.acid_base;
                ab.initial_hco3_mmol_l += renal_delta.delta_base;
                ab.initial_k_mmol_l += renal_delta.delta_k;
                ab.initial_cl_mmol_l += renal_delta.delta_k - renal_delta.delta_base;
                t2.validate()?;
            }
            if let Some(clock) = &local_clock {
                t2.heat_loss.elapsed_min = clock.us as f64 / 60_000_000.;
                t2.heat_loss.posture_prefix.clone_from(&clock.posture_prefix);
            }
            if need_acid_base_wire {
                let live_lac_drive = ((sepsis_peak_lactate - 1.0) / 7.0).clamp(0.0, 1.0);
                t2.acid_base.sepsis_lactate_drive =
                    t2.acid_base.sepsis_lactate_drive.max(live_lac_drive);
            }
            if need_heat_fever_wire {
                if sepsis_sev > 0.0 {
                    t2.heat_loss.sepsis_severity_01 = Some(
                        t2.heat_loss
                            .sepsis_severity_01
                            .unwrap_or(0.0)
                            .max(sepsis_sev),
                    );
                }
                let cyto_drive = sepsis_cytokine_peak.clamp(0.0, 1.0);
                if cyto_drive > 0.0 {
                    t2.heat_loss.pyrogenic_il1b_tnf_01 = Some(
                        t2.heat_loss
                            .pyrogenic_il1b_tnf_01
                            .unwrap_or(0.0)
                            .max(cyto_drive),
                    );
                }
                if host_effective_il6_pg_ml > 2.0 {
                    t2.heat_loss.pyrogenic_il6_pg_ml = Some(
                        t2.heat_loss
                            .pyrogenic_il6_pg_ml
                            .unwrap_or(0.0)
                            .max(host_effective_il6_pg_ml),
                    );
                }
                if host_antipyretic_block > 0.0 {
                    t2.heat_loss.antipyretic_block_01 = Some(
                        t2.heat_loss
                            .antipyretic_block_01
                            .unwrap_or(0.0)
                            .max(host_antipyretic_block),
                    );
                }
            }
            Some(t2)
        } else {
            None
        };
        // The signed gut course owns absorption once admitted. Recomputing
        // it here using the terminal GFR can rewrite earlier deliveries.
        let mut systemic_homeostasis_t2_out = systemic_homeostasis_t2::evaluate_host(
            systemic_t2_in.as_ref().unwrap_or(&req.systemic_homeostasis_t2),
            heat_context,
            drink.as_ref().filter(|_| live.is_some()),
        )?;
        let physical_exchange = systemic_homeostasis_t2_out.heat_loss
            .as_object_mut().and_then(|m| m.remove("exchange")).unwrap_or(Value::Null);
        let heat = &systemic_t2_in.as_ref().unwrap_or(&req.systemic_homeostasis_t2).heat_loss;
        let mut boundary = heat.pump_boundary(heat_context, &physical_exchange);
        if let Some(clock)=&routine {
            boundary.vo2_reserve_frac=clock.drive(elapsed_us);
        }
        let mut controller = reflex.clone();
        controller.exercise_heat = systemic_homeostasis_t2_out.work_heat.end;
        if routine.is_some() {
            controller.circadian_svr_log_delta = circ_mod.svr_dip_log;
            controller.circadian_hr_delta_bpm = circ_mod.hr_dip_bpm;
        }
        if let Some(clock)=&routine {
            controller.daily_posture(clock.posture(elapsed_us));
        }
        // No terminal cranial observation may drive previous circulatory
        // cells. Apply only to the independent, current beat if uncommitted.
        if live.is_none() {
            controller.intracranial_mmhg=crate::cerebral_autoreg::pressure(
                trauma_out.trauma_icp_mmhg,brain_neuro_out.cerebral_oedema_index,
                0.,controller.isocapnic_paco2_mmhg.unwrap_or(40.));
        }
        if let Some(ace) = shared_ace {
            controller.ace_inhibition_fraction = controller.ace_inhibition_fraction.max(ace);
        }
        if boundary.vo2_reserve_frac > 0. {
            controller.exercise_drive = boundary.vo2_reserve_frac;
        }
        if controller.exercise_drive > 0. || boundary.blood_volume_delta_ml != 0. {
            controller.beta1_blockade_occ = controller.beta1_blockade_occ.max(host_bb_occ);
            boundary.beta_block = controller.beta1_blockade_occ;
        }
        let autonomic_out = if cardiac_drive.respiratory {
            autonomic::with_sedation(&controller,reflex_ctx,&cardiac_drive,start_us+dt_us)
        } else {autonomic::evaluate_autonomic(&controller,reflex_ctx)};
        let mut input = req.cardiovascular;
        input.thermal = boundary;
        if let Some(bus) = live {
            input.venous_recruitment_ml = (input.venous_recruitment_ml+0.2*bus.pv_change_ml()).clamp(-120., 240.);
        } else if delta.active() {
            input.venous_recruitment_ml =
                (input.venous_recruitment_ml - 0.2 * delta.plasma_ml).max(-120.);
        }
        // Reuse the periodic beat resolved before renal/PK projection.
        // Only genuinely new post-PK cardiac forcing needs a new waveform.
        let result = if let Some((bus, _, base)) = committed.as_ref().filter(|(b, _, _)| !b.duct_only && !b.acid_only) {
            let refresh = cardiac_drive.active() || host_bb_occ > 0.
                || (reflex_gain < 1. && !req.autonomic.freeze_baroreflex)
                || req.exposures.chronic_hypertension_mmhg > 120.
                || circ_mod.svr_dip_log != 0.0
                || circ_mod.hr_dip_bpm != 0.0;
            // New forcing can change the waveform, never the already
            // committed flow/pressure used for renal perfusion and PK.
            let (mut pv, _, wave) = if refresh { beat(input, cardiac_time, &autonomic_out) } else { base.clone() };
            // During a committed volume exchange the shared pump already owns
            // preload and pressure, even with a nonzero sleep-debt correction.
            if active_bleed || (circ_mod.svr_dip_log == 0.0 && circ_mod.hr_dip_bpm == 0.0) {
                pv.project(bus, cardiac_time, req.autonomic.freeze_baroreflex);
            } else {
                // Sleep modulates the pressure waveform, never the choice
                // of blood pool. Use the same inventory even before loss.
                pv.project_volume(bus);
            }
            let delivery = Some(pv.forward_co_l_min);
            (pv, delivery, wave)
        } else {
            beat(input, cardiac_time, &autonomic_out)
        };
        let next = req.arterial_stenosis.renal_fraction(
            male,
            closed_loop.blood_viscosity_mpa_s,
            result.0.forward_co_l_min,
            result.0.map_mmhg,
        );
        if live.is_some() || (renal_flow - next).abs() < 1e-12 {
            break (segments, recovery, delta, input, result, autonomic_out, controller, systemic_t2_in,
                systemic_homeostasis_t2_out, physical_exchange, boundary);
        }
        passes += 1;
        if passes > 20 {
            return Err("cardiorenal perfusion failed to converge".into());
        }
        renal_flow = next;
    };
    // The exercise and daily solvers already include uptake kinetics and
    // recovery. Sample the excess once, before a reporting mass override.
    // A fixed independent observation has no matching host respiratory age.
    let synchronized_work = local_clock.as_ref().is_some_and(|c| !c.independent_work)
        && (heat_order.mechanical_power_w > 0. || heat_order.excess_metabolic_w > 0.
            || heat_order.has_scheduled_work());
    let work_oxygen = if !req.prescribed_vco2 && (routine.is_some() || synchronized_work) {
        let kg = physical_exchange["body_mass_kg"].as_f64().unwrap_or(0.);
        let extra = physical_exchange["vo2_ml_min"].as_f64().unwrap_or(0.) - 3.5 * kg;
        let scale = if live.is_none() && !heat_order.pump_challenge() { demand } else { 1. };
        (kg > 0. && extra > 0.).then_some(extra * scale)
    } else { None };
    // The endpoint preload is not the preload at every previous
    // millisecond. Use the protocol pump for historical neural forcing.
    let history_input = if live.is_some() {req.cardiovascular} else {pump_input};
    if explicit_bleed.is_some() && boundary.venous_hct_override.is_some() {
        return Err("explicit haemorrhage conflicts with thermal volume boundary".into());
    }
    // Full circulation already applied its cell/plasma change to the
    // chronic host. A second thermal projection would dilute the host
    // twice and also charge local sweat outside the shared ledger.
    if live.is_none() {
        boundary.project_venous_hct(
            &mut closed_loop, male, &req.systemic_homeostasis_t2.heat_loss, &physical_exchange,
        );
    }
    // Keep a fixed-volume paired observation separate from the Hct owner.
    // An endpoint cannot supply historical O2 to liver injury or prescribe
    // exercise VO2. Neither this calculation nor its result changes a stock.
    let iron_o2 = pk_barrier::iron_reference_oxygen(male, closed_loop.pao2_mmhg, stock_hb_g_dl);
    let pump = |us| beat(history_input, us, &autonomic_out);
    if renal_delta.active() {
        let mut acute = acute_input.clone();
        acute.serum_potassium_mmol_l =
            (acute.serum_potassium_mmol_l + renal_delta.delta_k).clamp(2., 9.);
        let mut corrected =
            acute_clinical::evaluate_with_qtc(&acute, all_drug_ids, &acute_ctx, req.inherited_qtc);
        acute_out.json["heart_arrhythmia_and_thrombus"] =
            corrected.json["heart_arrhythmia_and_thrombus"].take();
    }
    if let Some((ecf, prior, icf_k, transfer)) = potassium_shift {
        let h = &mut acute_out.json["heart_arrhythmia_and_thrombus"];
        h["beta2_redistribution"] = json!({
            "ecf_l":ecf, "before_mmol_l":prior,
            "ecf_change_mmol":-transfer, "icf_change_mmol":transfer,
            "ecf_before_mmol":prior * ecf, "icf_before_mmol":icf_k,
            "ecf_after_mmol":acute_input.serum_potassium_mmol_l * ecf,
            "icf_after_mmol":icf_k + transfer,
            "role":"reversible_effect_at_observation"
        });
        physical_exchange["serum_potassium_mmol_l"] = h["effective_serum_k_mmol_l"].clone();
    }
    // Keep the gas used to compute arterial pH authoritative. The isolated
    // obstructive ventilation estimate cannot retroactively alter CO2 stores.
    let arterial_co2 = live.map_or(autonomic_out.paco2_mmhg, |o| o.snapshot.stocks.paco2_mmhg);
    if let Some(a) = airway {
        let lung = &mut acute_out.json["lungs_ards_and_asthma"];
        if let Some(block) = a.beta_antagonism {
            block.adjust_challenge(lung);
        }
        lung["live_fev1_pct_predicted"] = json!(a.fev1_pct_predicted);
        lung["beta2_hr_drive_bpm"] = json!(a.delta_hr_bpm);
        if obstruction > 0. {
            lung["va_l_min_btps"] = json!(autonomic_out.va_l_min);
            lung["pao2_mmhg"] = json!(closed_loop.pao2_mmhg);
            lung["paco2_mmhg"] = json!(arterial_co2);
            if let Some(bus) = live {
                lung["airway_boundary"] = json!({
                    "arterial_co2_owner":"conservation_bus",
                    "isolated_ventilation_paco2_mmhg":autonomic_out.paco2_mmhg,
                    "pre_airway_pao2_mmhg":pre_airway_o2,
                    "combined_pao2_mmhg":closed_loop.pao2_mmhg,
                    "upstream_pao2_mmhg":bus.snapshot.stocks.pao2_mmhg,
                    "scope":"Airway oxygen adjustment at observation only. The isolated ventilation estimate does not drive coupled acid balance."
                });
            }
            let fio2 = if live.is_some_and(|o|o.lung_active) {
                req.acute_clinical.fio2_fraction.max(req.conservation_bus.unwrap_or_default().lung_circulation.fio2)
            } else { req.autonomic.fio2 };
            lung["pao2_fio2_ratio"] = json!(closed_loop.pao2_mmhg / fio2);
            lung["pa_mean_mmhg"] = json!(pv.pulmonary_arterial_mean_mmhg);
            physical_exchange["pao2_mmhg"] = json!(closed_loop.pao2_mmhg);
            physical_exchange["paco2_mmhg"] = json!(arterial_co2);
            physical_exchange["pa_mean_mmhg"] = json!(pv.pulmonary_arterial_mean_mmhg);
        }
    }
    // The exercise/haemorrhage solver owns non-resting work and the
    // conservation bus owns its committed flows. At rest, close the Fick
    // balance on the scaled PV output and basal metabolic demand. Keep
    // relative bed fractions and the original oxygen extraction units.
    if live.is_none() && !heat.pump_challenge() && (demand != 1. || adrenal_loss || airway.is_some()) {
        let value = |key: &str| physical_exchange[key].as_f64().unwrap_or(0.);
        let q0 = value("required_cardiac_output_l_min");
        let q = pv.forward_co_l_min;
        let vo2 = value("vo2_ml_min") * demand;
        if q0 > 0. && q > 0. && vo2 > 0. {
            let av = vo2 / (10. * q);
            let leg = value("left_leg_l_min") * q / q0;
            let renal = value("renal_flow_l_min") * q / q0;
            physical_exchange["left_leg_l_min"] = json!(leg);
            physical_exchange["right_leg_l_min"] = json!(leg);
            physical_exchange["renal_flow_l_min"] = json!(renal);
            physical_exchange["other_flow_l_min"] = json!(q - renal - 2. * leg);
            physical_exchange["vo2_ml_min"] = json!(vo2);
            physical_exchange["peak_vo2_ml_min"] = if routine.is_some() {
                json!(physical_exchange["peak_vo2_ml_min"].as_f64().unwrap_or(0.)*demand)
            } else {json!(vo2)};
            physical_exchange["required_cardiac_output_l_min"] = json!(q);
            physical_exchange["av_o2_ml_dl"] = json!(av);
            physical_exchange["leg_av_o2_ml_dl"] = json!(av);
            physical_exchange["map_mmhg"] = json!(pv.map_mmhg);
            physical_exchange["svr_mmhg_min_l"] = json!(pv.svr_mmhg_min_l);
        }
    }
    if size.mass != 1. && !heat.pump_challenge() {
        physical_exchange["body_mass_kg"] = json!(size.mass * if male { 73. } else { 60. });
    }
    if axes.is_engaged() && endocrine_out.stress_hyperglycemia_mmol_l_delta > 0. {
        // Same additive increment as the beta-cell sensor. Do not debit
        // the gut tracer or add a second endogenous glucose source.
        let stress = physical_exchange["stress_glucose_mmol_l"].as_f64().unwrap_or(0.);
        physical_exchange["stress_glucose_mmol_l"] =
            json!(stress + endocrine_out.stress_hyperglycemia_mmol_l_delta);
    }
    let flow_at = |ms: u64| pump(ms * 1000).1;
    let pump_regime = cardiac_drive.active().then(|| {
        format!(
            "{:?}/{:?}/{:?}/{}",
            history_input,
            autonomic_out.hr_bpm,
            heart_out.end_state.lvef_proxy_pct(),
            cardiac_drive.regime(cardiac_time)
        )
    });
    // A single cerebral budget, shared with systemic oxygen content and
    // cardiac flow. The exact regional clock also survives v1 day rounding.
    let lesions = effective_strokes
        .iter()
        .filter(|ev| ev.day <= req.horizon_days)
        .map(|ev| crate::brain_regional::Lesion::new(
            ev.territory_idx, ev.occlusion_fraction, ev.day, ev.reperfusion_delay_hours, offset_us,
        ))
        .collect();
    let brain_map=req.neuro.regional.map_mmhg.unwrap_or(pv.map_mmhg);
    let minutes=controller.horizon_hours.map_or(controller.elapsed_min,|h|controller.elapsed_min.min(60.*h));
    let angle=controller.tilt_at(minutes);
    let po2=controller.prescribed_pao2_mmhg.unwrap_or(closed_loop.pao2_mmhg);
    let co2=original.autonomic.isocapnic_paco2_mmhg.unwrap_or(arterial_co2);
    let glucose=brain_neuro_out.regional_signals.glucose;
    let clamped=brain_input.blood_glucose_mmol_l.is_some() || brain_input.preset.as_ref()
        .is_some_and(|s| matches!(s.trim().to_ascii_lowercase().as_str(),"hypoglycaemia"|"hypoglycemia"));
    // Passive legacy requests keep their frozen, independently parameterised
    // atlas reference. No extra field, opt-in flag or checkpoint writer.
    if routine.is_some() || live.is_some() || angle>0. || clamped
        || req.neuro.regional.map_mmhg.is_some() || trauma_out.trauma_icp_mmhg>10.
        || brain_neuro_out.cerebral_oedema_index>0. || pv.mean_ra_mmhg>10.
        || !(65. ..=160.).contains(&brain_map) || po2<60.
        || !(38. ..=42.).contains(&co2)
        || original.autonomic.isocapnic_paco2_mmhg.is_some()
        || original.autonomic.prescribed_pao2_mmhg.is_some() {
        brain_neuro_out.observe_perfusion(crate::cerebral_autoreg::Sample {
            map:brain_map, cvp:pv.mean_ra_mmhg, trauma_icp:trauma_out.trauma_icp_mmhg,
            oedema:brain_neuro_out.cerebral_oedema_index, tilt_deg:angle, gravity:controller.gravity_m_s2,
            po2, pco2:co2, relative_hb:closed_loop.hct_fraction/if male {0.44}else{0.40},
            glucose:if clamped {glucose}else{live.map_or(glucose, |b|b.snapshot.derived.glucose_mg_dl/18.016)},
            bhb:live.map_or(0.1,|b|b.snapshot.derived.ketone_mmol_l),
            // Phase 3B supplies the transport fold here. Never infer it from duration.
            mct1_brain:circ_mod.mct1_brain,
        });
    }
    let (regional, regional_save) = crate::brain_regional::simulate(
        crate::brain_regional::Host {
            hepatic: crate::bus_liver_coag_brain::encephalopathy_effect(hepatic_bus.map_or(0.,|b|{
                let h=b.snapshot.stocks; h.ammonia_plasma_umol/h.plasma_volume_l
            })),
            brain: &brain_neuro_out,
            subject,
            // The exchange uses the host's exported arterial concentration.
            oxygen_ml_dl: round3(closed_loop.arterial_o2_content_ml_dl),
            flow_scale: closed_loop.flow_scale,
            autonomic_co_l_min: forward_co,
            pump_at_ms: pump_regime.as_ref().map(|_| &flow_at as &dyn Fn(u64) -> Option<f64>),
            pump_regime,
        },
        &crate::brain_regional::Input { map_mmhg: req.neuro.regional.map_mmhg.or(Some(pv.map_mmhg)), ..req.neuro.regional.clone() },
        req.horizon_days, offset_us, regional_cp, lesions,
        req.emit_checkpoint || req.checkpoint.is_some(),
    )?;
    let mut biliary = req.biliary_and_hepatic_detox.clone();
    biliary.bind_host_hours(24. * req.horizon_days);
    if biliary.is_engaged() || lookup_pk_occ("cholestyramine") > 0.
        || biliary.bile_synthesis_scale != 1. || biliary.initial_unconj_bilirubin_umol.is_some()
        || biliary.heme_bilirubin_prod_umol_min != 0.35 {
        if biliary.active_transport().is_none() {
            biliary.transport_v2 = Some(Default::default());
        }
    }
    biliary.bile_synthesis_scale *= fxr;
    let mut biliary_and_hepatic_detox_out = biliary_and_hepatic_detox::evaluate_biliary_and_hepatic_detox(
        &biliary,
        biliary_and_hepatic_detox::BiliaryHepaticContext {
            is_male: subject == "male_ref",
            plasma_volume_l: plasma_vol_l,
            portal_flow_ml_min: closed_loop.portal_flow_ml_min,
            liver_fibrosis_scar: liver_scar,
            host_cholestyramine_occ: lookup_pk_occ("cholestyramine"),
        },
    );
    if !biliary_and_hepatic_detox_out.active {
        biliary_and_hepatic_detox_out.json = biliary_and_hepatic_detox::resting(
            subject == "male_ref", liver_scar, plasma_vol_l);
    }
    if let Some(bus) = live {
        let v = bus.snapshot.derived;
        let target = &mut biliary_and_hepatic_detox_out.json["hepatic_detox"];
        target["urea_owner"] = json!("conservation_bus");
        target["urea_mmol_l"] = json!(v.serum_urea_mmol_l);
        target["bun_mg_dl"] = json!(v.bun_mg_dl);
        // An explicitly clocked assay has a separate input and collection
        // length. It never initializes, credits or clears the shared stock.
        if req.biliary_and_hepatic_detox.hepatic_detox_enabled {
            target["nitrogen_and_ammonia"]["urea_scope"] = json!("independent_local_assay");
        } else {
            target["nitrogen_and_ammonia"]["urea_mmol_l"] = json!(v.serum_urea_mmol_l);
            target["nitrogen_and_ammonia"]["urea_scope"] = json!("conservation_bus");
        }
    }
    if let Some(bus)=active_bus.filter(|o|o.liver_active) {
        loops::project_hepatic(bus,&mut biliary_and_hepatic_detox_out.json["hepatic_detox"]);
    }
    if let Some(bus) = acid_bus {
        loops::project_acid(bus, &mut systemic_homeostasis_t2_out.acid_base);
        if live.is_none() {
            for dst in [
                &mut physical_exchange,
                &mut systemic_out.json["dka_acid_base"],
                &mut gi_transit_out.json["exchange"],
            ] {
                let v = bus.snapshot.derived;
                dst["ph"] = json!(v.arterial_ph);
                dst["arterial_ph"] = json!(v.arterial_ph);
                dst["lactate_mmol_l"] = json!(v.lactate_mmol_l);
                dst["hco3_mmol_l"] = json!(bus.snapshot.stocks.hco3_ecf_mmol / bus.snapshot.stocks.ecf_l());
            }
        }
    }
    if let Some(bus) = live {
        loops::project(bus, &mut physical_exchange);
        if let Some((ecf, prior, _, transfer)) = potassium_shift {
            // The conserved baseline is saved. Report the transient
            // redistribution consistently on the sampled exchange only.
            let baseline = bus.snapshot.derived.serum_k_mmol_l;
            let effective = physical_exchange["serum_potassium_mmol_l"].clone();
            physical_exchange["serum_k_mmol_l"] = effective.clone();
            physical_exchange["k_mmol_l"] = effective;
            physical_exchange["potassium_observation"] = json!({
                "conserved_mmol_l":baseline, "baseline_adjustment_mmol_l":prior-baseline,
                "ecf_to_icf_mmol":transfer, "ecf_l":ecf,
                "scope":"Reversible sampled shift. Saved stocks and renal clearance exclude this shift."
            });
        }
        if active_bleed {
            let h = &trauma_out.json["haemorrhage"];
            physical_exchange["blood_withdrawn_ml"] = h["whole_blood_loss_ml"].clone();
            physical_exchange["rbc_withdrawn_ml"] = h["rbc_lost_ml"].clone();
            physical_exchange["plasma_withdrawn_ml"] = h["plasma_lost_ml"].clone();
            physical_exchange["rbc_stock_ml"] = json!(1000. * bus.snapshot.stocks.rbc_volume_l);
        }
        let v = bus.snapshot.derived;
        let s = bus.snapshot.stocks;
        if fluid.is_some_and(|cfg| cfg.sweat_coupling) && heat_order.physical_request() {
            let h = &mut systemic_homeostasis_t2_out.heat_loss;
            h["ecf_owner"] = json!("conservation_bus");
            h["ecf_l"] = json!(s.ecf_l());
            h["ecf_volume_l"] = json!(s.ecf_l());
            h["icf_volume_l"] = json!(s.intracellular_volume_l);
            h["plasma_volume_l"] = json!(s.plasma_volume_l);
            h["serum_na_mmol_l"] = json!(v.serum_na_mmol_l);
            h["plasma_na_mmol_l"] = json!(v.serum_na_mmol_l);
            h["plasma_k_mmol_l"] = json!(v.serum_k_mmol_l);
            h["osmolality_mosm_kg"] = json!(v.plasma_osmolality_mosm_kg);
            h["hematocrit_frac"] = json!(v.hematocrit_frac);
            h["hct_fraction"] = json!(v.hematocrit_frac);
            h["urine_rate_ml_min"] = json!(bus.renal.urine_flow_ml_min);
            h["gfr_screening_ml_min"] = json!(bus.renal.gfr_ml_min);
            h["exchange"]["plasma_volume_ml"] = json!(1000. * s.plasma_volume_l);
            h["exchange"]["interstitial_ml"] = json!(1000. * s.interstitial_volume_l);
            h["exchange"]["venous_hct"] = json!(v.hematocrit_frac);
            h["internal_assay_scope"] = json!("Shared plasma, tissue volumes, ions, osmolality and Hct come from the bus. The thermal assay retains its local ADH, osmolarity estimate, refill and residuals. Only secretion and scheduled gut absorption cross the boundary.");
        }
        physical_exchange["interstitial_ml"] = json!(1000.*s.interstitial_volume_l);
        let reference = crate::conservation_bus::CompartmentState::reference(bus.snapshot.subject);
        let opening = 1000. * (reference.plasma_volume_l + reference.rbc_volume_l);
        let delta = 1000. * (s.rbc_volume_l - reference.rbc_volume_l) + bus.pv_change_ml();
        physical_exchange["circulating_deficit_ml"] = json!((-delta).max(0.));
        if active_bleed || !trauma_out.loss_intervals.is_empty()
            || s.rbc_volume_l != reference.rbc_volume_l {
            physical_exchange["blood_volume_basis"] = json!({
                "owner":"conservation_bus",
                "reference_ml":opening,
                "change_from_reference_ml":delta,
                "current_ml":1000.*(s.rbc_volume_l + s.plasma_volume_l),
                "scope":"Compare like-for-like active runs. Passive, thermal and local injury models use separate reference volumes."
            });
        }
        if !trauma_out.loss_intervals.is_empty() {
            physical_exchange["blood_withdrawn_ml"] = json!(trauma_ext_blood_loss_ml);
            physical_exchange["rbc_stock_ml"] = json!(1000.*s.rbc_volume_l);
            physical_exchange["withdrawal_scope"] = json!("Cumulative local course. The conserved boundary records this interval only.");
        }
        physical_exchange["venous_hct"] = json!(v.hematocrit_frac);
        // The exchange beds and their residual share one protocol Q.
        // Substituting only the committed renal flow breaks that identity.
        // Keep MAP live, retaining its protocol counterpart for the SVR law.
        let protocol_map = physical_exchange["map_mmhg"].clone();
        physical_exchange["flow_basis"] = json!({
            "scope": "Leg, renal and other flows, flow residual and SVR refer to required cardiac output. MAP is live.",
            "protocol_map_mmhg": protocol_map,
            "committed": {
                "source": "conservation_bus.snapshot.derived",
                "cardiac_output_l_min": v.co_l_min,
                "renal_flow_l_min": v.renal_blood_flow_l_min,
                "renal_oxygen": bus.renal.oxygen_delivery(&v, round3(closed_loop.arterial_o2_content_ml_dl)),
                "renal_oxygen_scope": "Endpoint. Shared blood fractions and renal sodium rates, with host arterial oxygen content. Uptake, extraction and tissue injury cannot be inferred from delivery alone.",
                "bed_residual_l_min": null,
                "scope": "No committed leg and other-bed partition is available."
            }
        });
        physical_exchange["map_mmhg"] = json!(v.map_mmhg);
        physical_exchange["pao2_mmhg"] = json!(closed_loop.pao2_mmhg);
        physical_exchange["pa_mean_mmhg"] = json!(v.pa_mean_mmhg);
        physical_exchange["extravascular_lung_water_l"] = json!(s.extravascular_lung_water_l);
        physical_exchange["serum_hco3_mmol_l"] = physical_exchange["hco3_mmol_l"].clone();
    }
    if let Some(hct) = boundary.venous_hct_override {
        if live.is_some() {
            physical_exchange["thermal_venous_hct"] = json!(hct);
            physical_exchange["hct_scope"] = json!("venous_hct is the shared cell fraction. thermal_venous_hct belongs to the local heat and sweat calculation. Host oxygen uses the shared volume change applied once to its own initial fraction.");
        } else {
            physical_exchange["venous_hct"] = json!(hct);
        }
    }
    if !systemic_homeostasis_t2_out.active {
        systemic_homeostasis_t2_out.heat_loss = Value::Null;
    }
    // An exhausted compartment cannot silently create replacement fluid.
    let loss = &systemic_homeostasis_t2_out.heat_loss["conservation"];
    if loss.as_object().is_some_and(|m| m.values().any(|x| x.as_f64().is_none_or(|e| e.abs() >= 1e-9))) {
        return Err("heat_loss protocol exceeds fluid or electrolyte stocks".into());
    }
    // One bladder debit. Use a measured rate (including zero), otherwise
    // a matching exchange interval, otherwise the tubular collection.
    // A continuation replays the cumulative physical interval. Only
    // feed a collection over that same window from its integrated urine.
    let heat = &systemic_t2_in.as_ref().unwrap_or(&req.systemic_homeostasis_t2).heat_loss;
    let window = ex.window_min();
    let window_us = req.window_ticks(window);
    let mut urinary_minutes = window;
    // A default daily assay must not extrapolate a shorter live collection.
    // Count only committed renal time (a late start can exclude a passive
    // prelude). The bowel and independent assays retain their own clocks.
    let automatic = live.filter(|bus| {
        collection && !req.explicit_excretion_window && ex.may_inherit_bladder_clock()
            && bus.renal_interval_us < crate::life_clock::DAY_US
    });
    let same_exchange = local_clock.as_ref().map_or_else(
        || (window - heat.elapsed_min).abs() < 1e-9,
        |clock| clock.us > 0 && clock.us == window_us,
    );
    let shared_inflow = automatic.is_none() && collection && ex.measured_urine_inflow_ml_min.is_none()
        && ex.diuretic_drive == 0. && window > 0.
        // A local collector and the circulation can cover the same time.
        // Once drink absorption enters the live ledger, only the receiving
        // kidney may supply an automatic collection for that course.
        && !(drink.is_some() && live.is_some())
        && heat.physical_request() && same_exchange
        && physical_exchange["urine_ml"].is_number();
    if shared_inflow {
        if let Some(clock) = &local_clock {
            urinary_minutes = clock.us as f64 / 60_000_000.;
        }
        ex.measured_urine_inflow_ml_min = physical_exchange["urine_ml"].as_f64().map(|ml| ml / urinary_minutes);
    }
    let segment_inflow = (live.is_some() || renal_delta.active())
        && collection
        && ex.measured_urine_inflow_ml_min.is_none()
        && ex.diuretic_drive == 0.;
    if segment_inflow {
        // Only the solver knows which intervals actually ran renal fluxes.
        // Match the collection clock to the integral before using it.
        let matching = automatic.or_else(|| {
            live.filter(|b| b.renal_interval_us == dt_us && window_us == dt_us)
        });
        if let Some(b) = matching {
            urinary_minutes = b.renal_interval_us as f64 / 60_000_000.;
        }
        ex.measured_urine_inflow_ml_min = Some(matching.filter(|b| b.renal_interval_us > 0)
            .map_or(renal_delta.mean_ml_min, |b| b.urine_ml / urinary_minutes));
    }
    let measured = ex.measured_urine_inflow_ml_min.is_some() || ex.diuretic_drive != 0.;
    if measured {
        ex.renal_v2 = None;
    } else if collection {
        ex.renal_v2 = Some(reference);
    }
    // Only a contiguous, explicitly enabled automatic collector owns
    // retained urine. A new opening (even zero) replaces the old inventory.
    // An inherited protocol must not administer its original fill again.
    let previous_bladder = saved.and_then(|m| m.bladder);
    let mut bladder = automatic.filter(|_| ex.urinary_enabled).map(|_| {
        previous_bladder.filter(|_| !req.prescribed_bladder_opening)
            .unwrap_or_else(|| excretion::BladderState::open(ex.initial_bladder_ml))
    });
    let mut excretion_out = excretion::report(
        &ex,
        excretion::ExcretionContext {
            is_male: subject == "male_ref",
            gfr_ml_min: closed_loop.gfr_ml_min,
            gi_colonic_transit_h: gi_col_transit_h,
        },
        urinary_minutes,
        bladder.as_mut(),
    );
    if let Some(state) = &mut bladder {
        state.at_us = interval.end_us();
    } else if dt_us == 0 {
        // A separate observation at this instant cannot consume a saved fill.
        bladder = previous_bladder;
    }

    if measured || !collection {
        // Measured flow owns the bladder. Expose tubular reference chemistry
        // without booking its estimated free water as a second debit.
        let mut v = reference_sample.take();
        if measured {
            v["role"] = json!("one_minute_counterfactual_only_inflow_overridden");
        } else {
            v["role"] = json!("resting_flux_per_minute");
            v["collection"]["retention_context"] = json!("filtrate sample, not a bladder study");
            excretion_out.active = true;
            let urine = &mut excretion_out.urinary;
            urine.active = true;
            urine.source = "renal_v2";
            urine.urine_inflow_ml_min = volume;
            if live.is_some() || renal_delta.active() {
                urine.source = "nephron_segments";
                urine.urine_inflow_ml_min = renal_delta.urine_ml_min;
            }
        }
        excretion_out.urinary.renal_v2 = Some(v);
    }
    if segment_inflow {
        excretion_out.urinary.source = "nephron_interval_mean";
    }
    if shared_inflow {
        excretion_out.urinary.source = "renal_exchange_interval_mean";
    }
    if host_pyrogenic_active {
        let fever_delta_c = if need_heat_fever_wire {
            systemic_homeostasis_t2_out.heat_loss["core_temp_c"]
                .as_f64()
                .unwrap_or(37.0)
                - 37.0
        } else {
            let eff_antipyretic = req
                .systemic_homeostasis_t2
                .heat_loss
                .antipyretic_block_01
                .unwrap_or(0.0)
                .max(host_antipyretic_block);
            systemic_homeostasis_t2::pyrogenic_fever_setpoint_offset_c(
                req.systemic_homeostasis_t2
                    .heat_loss
                    .pyrogenic_il6_pg_ml
                    .unwrap_or(0.0)
                    .max(host_effective_il6_pg_ml),
                req.systemic_homeostasis_t2
                    .heat_loss
                    .pyrogenic_il1b_tnf_01
                    .unwrap_or(0.0)
                    .max(sepsis_cytokine_peak.clamp(0.0, 1.0)),
                req.systemic_homeostasis_t2
                    .heat_loss
                    .sepsis_severity_01
                    .unwrap_or(0.0)
                    .max(sepsis_sev),
                eff_antipyretic,
            )
        };
        closed_loop.core_temp_delta_c =
            (closed_loop.core_temp_delta_c + fever_delta_c).clamp(-3.0, 4.0);
    }

    // Wire live Tier 1 + Tier 2 physiology outputs into Astra #1's opt-in 3D cellular visual keys
    // (tier_visuals::Indicators::set). Strictly emitted ONLY when the corresponding engine is active
    // and drive > 0.0 so healthy / omitted / disabled baseline outputs stay 100% bit-identical!
    let mut lymph_tile_entry: Option<Value> = None;
    {
        let mut set_tile_key = |organ: &str, key: &str, val: f64| {
            let v = round4(val.clamp(0.0, 1.0));
            if v > 0.0 {
                if let Some(obj) = organ_tile_remodeling
                    .get_mut(organ)
                    .and_then(|entry| entry.as_object_mut())
                {
                    obj.insert(key.to_owned(), json!(v));
                }
            }
        };
        if coagulation_out.active {
            let plt_norm = (coagulation_out.json["bound_platelets_total_1e9"]
                .as_f64()
                .unwrap_or(0.0)
                / 60.0)
                .clamp(0.0, 1.0);
            let lysis_01 = coagulation_out.json["tagged_lysis_fraction"]
                .as_f64()
                .unwrap_or(0.0)
                .clamp(0.0, 1.0);
            let cor_clot = coagulation_out.json["coronary_thrombus_index"]
                .as_f64()
                .unwrap_or(0.0)
                .clamp(0.0, 1.0);
            let cer_clot = coagulation_out.json["cerebral_thrombus_index"]
                .as_f64()
                .unwrap_or(0.0)
                .clamp(0.0, 1.0);
            let v_clot = cor_clot
                .max(coagulation_out.venous_thrombus_index)
                .clamp(0.0, 1.0);
            set_tile_key("vessels", "fibrin_clot_mesh", v_clot);
            set_tile_key("vessels", "platelet_plug", plt_norm);
            set_tile_key("vessels", "clot_lysis_01", lysis_01);
            set_tile_key("heart", "fibrin_clot_mesh", cor_clot);
            set_tile_key("heart", "platelet_plug", plt_norm * cor_clot);
            set_tile_key("heart", "clot_lysis_01", lysis_01);
            set_tile_key("brain", "fibrin_clot_mesh", cer_clot);
            set_tile_key("brain", "clot_lysis_01", lysis_01);
            set_tile_key("skin", "fibrin_clot_mesh", coagulation_out.wound_seal_fraction);
            set_tile_key("skin", "platelet_plug", plt_norm * coagulation_out.wound_seal_fraction);
            set_tile_key("skin", "clot_lysis_01", lysis_01);
        }
        if lymphatics_out.active {
            let per_ed = (lymphatics_out.peripheral_oedema_ml / 1200.0).clamp(0.0, 1.0);
            let liv_ed = (lymphatics_out.ascites_volume_ml / 800.0)
                .max(per_ed)
                .clamp(0.0, 1.0);
            let priming = (lymphatics_out.primed_cd8_effectors / 10.0).clamp(0.0, 1.0);
            set_tile_key("skin", "interstitial_edema_01", per_ed);
            set_tile_key("lungs", "interstitial_edema_01", per_ed * 0.65);
            set_tile_key("liver", "interstitial_edema_01", liv_ed);
            if per_ed > 0.0 || priming > 0.0 {
                let mut lymph_map = serde_json::Map::new();
                lymph_map.insert("organ_id".into(), json!("lymph"));
                if per_ed > 0.0 {
                    lymph_map.insert("interstitial_edema_01".into(), json!(round4(per_ed)));
                }
                if priming > 0.0 {
                    lymph_map.insert("lymph_node_priming_01".into(), json!(round4(priming)));
                }
                lymph_tile_entry = Some(Value::Object(lymph_map));
            }
        }
        if bone_mineral_out.active {
            let osteo = ((-bone_mineral_out.bone_mineral_density_t_score).max(0.0) / 3.0)
                .max((bone_mineral_out.osteoclast_activity - 1.0).max(0.0) / 2.5)
                .clamp(0.0, 1.0);
            set_tile_key("bone", "osteolysis_01", osteo);
            set_tile_key("bone_marrow", "osteolysis_01", osteo);
        }
        if iron_heme_out.active {
            let base_hb = if subject == "male_ref" { 15.0 } else { 13.5 };
            let pallor = ((base_hb - iron_heme_out.hb_g_dl).max(0.0) / 6.5).clamp(0.0, 1.0);
            set_tile_key("bone_marrow", "anemia_pallor_01", pallor);
        }
        if biliary_and_hepatic_detox_out.json["hepatic_detox"]["active"]
            .as_bool()
            .unwrap_or(false)
        {
            let conj_bili = biliary_and_hepatic_detox_out.json["hepatic_detox"]
                ["bilirubin_and_ugt1a1"]["conjugated_bilirubin_umol_l"]
                .as_f64()
                .unwrap_or(0.0);
            let chol = ((conj_bili - 4.0).max(0.0) / 80.0).clamp(0.0, 1.0);
            set_tile_key("liver", "cholestasis_01", chol);
        }
        if systemic_homeostasis_t2_out.airway_clearance["active"]
            .as_bool()
            .unwrap_or(false)
        {
            let vel = systemic_homeostasis_t2_out.airway_clearance
                ["proximal_mucus_velocity_mm_min"]
                .as_f64()
                .unwrap_or(0.0);
            let clr = (vel / 9.0).clamp(0.0, 1.0);
            let mucus_visc = ((req.systemic_homeostasis_t2.airway_clearance.mucus_solids_pct - 2.5)
                .max(0.0)
                / 7.5)
                .max(req.systemic_homeostasis_t2.airway_clearance.plug_fraction)
                .clamp(0.0, 1.0);
            // Normal clearance is a rate, not a lesion. The renderer
            // treats any nonzero visual key as active tissue remodelling.
            let airway = &req.systemic_homeostasis_t2.airway_clearance;
            if clr < 1. || mucus_visc > 0. || airway.ambient_pm_ug_m3 > 0.
                || airway.device_emitted_dose_ug > 0. || airway.initial_proximal_ug > 0.
                || airway.initial_distal_ug > 0. || airway.initial_alveolar_ug > 0. {
                set_tile_key("lungs", "mucociliary_clearance_01", clr);
            }
            set_tile_key("lungs", "airway_mucus", mucus_visc);
        }
    }
    if let Some(lymph_val) = lymph_tile_entry {
        organ_tile_remodeling.insert("lymph".into(), wire::Tile::Dynamic(lymph_val));
    }
    if trauma_out.json["active"].as_bool().unwrap_or(false) {
        let impact = &trauma_out.json["skin_impact_visual"];
        let repair = &trauma_out.json["blunt_impact"]["repair"];
        if repair.is_object() {
            let bone = organ_tile_remodeling.get_mut("bone").expect("core bone tile").materialize();
            bone["fracture_bridge_01"] = trauma_out.json["blunt_impact"]["union_fraction"].clone();
            bone["malaligned_01"] = json!(if repair["malaligned"] == true { 1.0 } else { 0.0 });
            for key in ["haematoma_01","soft_callus_01","woven_callus_01","inflammation_01"] {
                bone[key] = repair[key].clone();
            }
        }
        if let Some(skin_obj) = organ_tile_remodeling
            .get_mut("skin")
            .and_then(|v| v.as_object_mut())
        {
            if trauma_out.blunt_cutaneous_damage > 0.0 || impact["open_defect_01"].as_f64().unwrap_or(0.0) > 0.0 {
                for key in ["contusion_01","extravascular_rbc_01","haem_clearance_01","open_defect_01"] {
                    skin_obj.insert(key.into(), impact[key].clone());
                }
            }
            if pen_incision_wound>0.0 {
                skin_obj.insert("epithelial_gap_01".into(),
                    json!(round4(1.0-impact["wound_closure_01"].as_f64().unwrap_or(1.0))));
            }
            let prev_leak = skin_obj
                .get("vascular_leakiness")
                .and_then(|v| v.as_f64())
                .unwrap_or(0.0);
            skin_obj.insert(
                "vascular_leakiness".into(),
                json!(round4(
                    prev_leak.max(trauma_out.skin_vascular_leakiness).clamp(0.0, 1.0)
                )),
            );
            let prev_bm = skin_obj
                .get("bm_integrity")
                .and_then(|v| v.as_f64())
                .unwrap_or(1.0);
            let target_bm = (1.0 - trauma_out.skin_bm_integrity_drop).clamp(0.20, 1.0);
            skin_obj.insert("bm_integrity".into(), json!(round4(prev_bm.min(target_bm))));
            if trauma_out.skin_fibrin_clot_01 > 0.0 {
                let prev_fib = skin_obj
                    .get("fibrin_clot_mesh")
                    .and_then(|v| v.as_f64())
                    .unwrap_or(0.0);
                skin_obj.insert(
                    "fibrin_clot_mesh".into(),
                    json!(round4(
                        prev_fib.max(trauma_out.skin_fibrin_clot_01).clamp(0.0, 1.0)
                    )),
                );
            }
            if trauma_out.skin_platelet_plug_01 > 0.0 {
                let prev_plt = skin_obj
                    .get("platelet_plug")
                    .and_then(|v| v.as_f64())
                    .unwrap_or(0.0);
                skin_obj.insert(
                    "platelet_plug".into(),
                    json!(round4(
                        prev_plt.max(trauma_out.skin_platelet_plug_01).clamp(0.0, 1.0)
                    )),
                );
            }
            if trauma_out.skin_edema_01 > 0.0 {
                let prev_ed = skin_obj
                    .get("interstitial_edema_01")
                    .and_then(|v| v.as_f64())
                    .unwrap_or(0.0);
                skin_obj.insert(
                    "interstitial_edema_01".into(),
                    json!(round4(
                        prev_ed.max(trauma_out.skin_edema_01).clamp(0.0, 1.0)
                    )),
                );
            }
        }
    }

    // Opt-in Seeded Stochastic Biology Engine (ONLY runs when req.stochastic_seed or
    // checkpoint.stochastic_seed is Some — zero work & 100% bit-identical JSON parity when None!)
    let eff_stochastic_seed = req
        .stochastic_seed
        .or_else(|| req.checkpoint.as_ref().and_then(|cp| cp.stochastic_seed));
    // Life-course competing risks use the primary insults on the common
    // integration grid. The second-pass cardiorenal loads above depend on
    // terminal outputs and cannot serve as a historical exposure.
    // Chronic host inputs are separate from drug PD. Do not use the
    // endpoint drug-perturbed IL6, TERT or plaque value as a baseline.
    // Cytotoxic damage is integrated exactly once, on its own schedule.
    let chronic_infl = (0.35 * sepsis_sev
        + 0.20 * ((gut_axis.portal_lps_endotoxin_fold - 1.0).max(0.0) / 3.0))
        .clamp(0.0, 1.0);
    let grid_origin = interval.absolute_day(0.);
    let mut grid = req.ageing_senescence.enabled.then(|| LifeGrid::new(req, grid_origin));
    let mut chemo_schedule = Vec::new();
    if let Some(g) = grid.as_mut() {
        let plan = regimen.as_ref().ok_or("missing ageing regimen")?;
        // Zero-dose and entirely future prescriptions do not interrupt the scalar anchor.
        if pm25_series.is_none() && plan.scheduled.is_empty() && req.exposures.quit_day.is_none() {
            let age = &req.ageing_senescence;
            g.scalar_inputs = Some([req.exposures.smoking_pack_years,
                req.exposures.active_smoker as u8 as f64, chronic_infl,
                x("IL6"), x("TERT"), age.couple_host_context as u8 as f64,
                age.uv_photoaging_index, age.senolytic_dq, age.senolytic_start_day,
                age.rapamycin_scale, age.radiation_dose_gy]);
        }
        g.memory.chemo_onsets.clear();
        for &(drug, onset) in &plan.scheduled {
            if regimen::marrow_drug(&drug.id) {
                chemo_schedule.push((drug.dose_scale*req.pharmacogenomics.marrow_scale(&drug.id), onset));
                g.memory.chemo_onsets.insert(drug.id.clone(), onset);
            }
        }
        for window in RegimenWindows::spans(&plan.organ_knots) {
            let (start, end) = (window[0], window[window.len() - 1]);
            let ids = plan.active(end);
            let fold = |k: &str| plan.fold(start, k, &x);
            g.signals[start.ceil() as usize..=end.ceil() as usize]
                .fill((0.25 * fold("IL6").max(0.0) / 3.0, fold("TERT")));
            if eff_stochastic_seed.is_some() {
                let mi: Vec<_> = events.iter().filter(|e| (start == 0.0 || e.day > start)
                    && e.day <= end).cloned().collect();
                if lung_plan.is_none() {
                    integrate_lungs(&reserve_exp, window, &fold, Some(g), pm25_series, None, None);
                }
                integrate_heart(&mi, window, &ids, 0.0, &fold, Some(g), None, None);
                integrate_kidney(&req.exposures, window, &ids, 0.0, &fold, Some(g), None, None);
                integrate_liver(&reserve_exp, window, &ids, gut_axis.portal_lps_endotoxin_fold, &fold, Some(g), None, None, liver_course.as_ref());
            }
        }
        // The reported and saved trajectories use the same prescription edges.
        for window in RegimenWindows::spans(&plan.calendar_knots) {
            let ids = plan.active(window[window.len() - 1]);
            let fold = |k: &str| plan.held_fold(window[0], k, &x);
            if lung_plan.is_some() && eff_stochastic_seed.is_some() {
                integrate_lungs(&reserve_exp, window, &fold, Some(g), pm25_series, None, None);
            }
            integrate_vessels(&req.exposures, window, &ids, &fold, Some(g), pm25_series, None, None);
        }
    }

    // Opt-in Mechanistic Ageing & Senescent Cell Engine + Stateful LifeCheckpoint
    // Strictly zero overhead & 100% bit-exact legacy JSON parity when disabled/omitted!
    let inactive_age = req.checkpoint.as_ref()
        .filter(|c| !req.ageing_senescence.enabled && c.ageing_v2.is_none())
        .and_then(|c| ageing_senescence::resume_inactive_v1(c, start_us, dt_us));
    let ageing_out = if inactive_age.is_some() {
        inactive_age
    } else if req.ageing_senescence.enabled || req.emit_checkpoint || req.checkpoint.is_some() {
        let osteo_01 = if bone_mineral_out.active {
            ((-bone_mineral_out.bone_mineral_density_t_score).max(0.0) / 3.0)
                .max((bone_mineral_out.osteoclast_activity - 1.0).max(0.0) / 2.5)
                .clamp(0.0, 1.0)
        } else {
            0.0
        };
        let start = req.elapsed_at_start();
        let mut checkpoint_v2 = req.checkpoint.as_ref().and_then(|c| c.ageing_v2.clone());
        let mut age_horizon = req.horizon_days;
        let replayed = grid.as_ref().is_some_and(|g| g.replayed_scalar_day);
        if age_horizon > 0. && !replayed && pm25_series.is_none()
            && saved.is_some_and(|m| m.pending_vessel.is_some())
        {
            // A changed drive must not be applied to time before this save.
            if let Some(cp) = checkpoint_v2.as_mut() {
                cp.partial_day_anchor = None;
            }
        }
        if (pm25_series.is_some() || replayed) && age_horizon > 0.0 {
            if let Some(cp) = checkpoint_v2.as_mut() {
                // A matching partial day is already replayed by ageing_senescence.
                // Index its signal array from that same absolute left boundary,
                // rather than counting 181 - 180.4 as another day-zero sample.
                let input = &req.ageing_senescence;
                let chemo_sig = chemo_schedule.iter().fold(0.0_f64,
                    |acc, &(dose, sd)| acc + dose * (1.0 + sd));
                let signature = [input.uv_photoaging_index.clamp(0., 1.),
                    input.senolytic_dq, input.senolytic_start_day, input.rapamycin_scale,
                    input.radiation_dose_gy, if req.exposures.active_smoker { 1. } else { 0. },
                    chemo_sig];
                if let Some(anchor) = cp.partial_day_anchor.as_ref().filter(|a|
                    a.interval_sig == signature && a.anchor_elapsed_days == start.floor()) {
                    cp.elapsed_days = anchor.anchor_elapsed_days;
                    age_horizon = (start + age_horizon) - cp.elapsed_days;
                }
            }
        }
        let ageing_ctx = ageing_senescence::AgeingHostContext {
            is_male: subject == "male_ref",
            horizon_days: age_horizon,
            smoking_pack_years: req.exposures.smoking_pack_years.max(0.0),
            active_smoker: req.exposures.active_smoker,
            smoking_quit_day: req.exposures.quit_day.map(|d| start + d),
            chemo_dose_eff: chemo_eff_dose,
            chemo_schedule,
            chronic_inflammation_01: chronic_infl,
            daily_signals: grid.as_mut().map(|g| std::mem::take(&mut g.signals)).unwrap_or_default(),
            collect_daily_excess: eff_stochastic_seed.is_some(),
            tert_l2: x("TERT"),
            lv_scar: heart_out.end_state.total_scar_fraction(),
            alveolar_loss: (1.0 - lung_out.end_state.alveolar_integrity).clamp(0.0, 1.0),
            liver_scar,
            nephron_loss: kidney_out.end_state.nephron_loss_fraction,
            brain_atrophy: brain_neuro_out
                .hippocampal_atrophy_fraction
                .max(brain_out.end_state.glial_scar_fraction)
                .clamp(0.0, 1.0),
            bone_osteolysis: osteo_01,
            initial_age_override: req.checkpoint.as_ref().map(|c| c.age_years),
            initial_senescent_load: req
                .checkpoint
                .as_ref()
                .map(|c| c.irreversible_state.senescent_load),
            initial_telomere_kb: req
                .checkpoint
                .as_ref()
                .map(|c| c.irreversible_state.telomere_kb),
            checkpoint_v2,
            migrated_from_v1: req.ageing_senescence.enabled
                && req
                    .checkpoint
                    .as_ref()
                    .map(|c| c.schema_version == life_checkpoint::LIFE_CHECKPOINT_SCHEMA_VERSION)
                    .unwrap_or(false),
        };
        Some(if ageing_ctx.migrated_from_v1 {
            ageing_senescence::evaluate_on_timeline(&req.ageing_senescence, &ageing_ctx, migration_day)
        } else {
            ageing_senescence::evaluate_ageing_senescence(&req.ageing_senescence, &ageing_ctx)
        })
    } else {
        None
    };

    let sglt2 = ["empagliflozin","canagliflozin","dapagliflozin","ertugliflozin"]
        .into_iter().map(lookup_pk_occ).fold(0.0_f64, f64::max);
    let lung = || u5::Lung {
        alveolar: lung_out.end_state.alveolar_integrity, fibrosis: lung_out.end_state.airway_fibrosis,
        initial_alveolar: lung_out.initial.alveolar_integrity, initial_fibrosis: lung_out.initial.airway_fibrosis,
        interval_days: req.horizon_days,
    };
    let elapsed_us = iron_heme_out.json["iron_v2"]["clock_us"].as_u64().ok_or("missing iron clock")?;
    let mut reserve = if let (Some(u), Some(clock)) = (&req.reserve_v2, &reserve_clock) {
        u.evaluate_at(clock.elapsed_us, adrenal, closed_loop.gfr_ml_min, lung(), beta.airway, elapsed_us)?
    } else {
        json!({"active":true,"as_of_us":elapsed_us,"role":"illustrative_constitutive_reserve"})
    };
    u5::Rest {
        male:subject == "male_ref", elapsed_us, sglt2, gfr:closed_loop.gfr_ml_min,
        insulin_deficiency:systemic_input.t1d_insulin_deficiency,
        // Only incremental glucose drives the host beta-cell sensor. A
        // prescribed reserve clamp still owns its own concentration.
        glucose:(req.exposures.chronic_hyperglycemia_mmol_l + endocrine_out.stress_hyperglycemia_mmol_l_delta
            + delta_glucose).max(0.),
    }.complete(&mut reserve, lung(), &endocrine_out.json["hpa_adrenal"])?;
    if let Some(challenge) = reserve.get_mut("airway").filter(|v| v.is_object()) {
        // Use the realized, bounded host transfer, including live ECF
        // volume. Never charge this observation to the saved stocks.
        let sample = acute_input.serum_potassium_mmol_l;
        let prior = potassium_shift.map_or(sample, |(_, before, _, _)| before);
        challenge["baseline_k_mmol_l"] = json!(prior);
        challenge["serum_k_mmol_l"] = json!(sample);
        if let Some((ecf, _, _, transfer)) = potassium_shift {
            challenge["delta_k_mmol_l"] = json!(-transfer / ecf);
            challenge["intracellular_k_gain_mmol"] = json!(transfer);
            challenge["extracellular_k_change_mmol"] = json!(-transfer);
        }
    }
    let prepared = if let Some(c)=course {
        let priming = (lymphatics_out.primed_cd8_effectors / 10.).clamp(0., 1.);
        let ifng = humoral_immune_out.ifng_pg_ml.max(0.);
        let efficacy = ageing_out.as_ref().filter(|a| a.active)
            .and_then(|a| a.atlas.as_ref()).map_or(1., |a| a.immune.cd8_efficacy_rel);
        let host = tumour_spatial::Host {
            po2: closed_loop.pao2_mmhg,
            glucose: reserve["beta"]["glucose_mmol_l"].as_f64().ok_or("missing host glucose")?,
            cd8: (1. + priming + 0.25 * ifng / (ifng + 100.)) * (1. - req.humoral_immune.immune_suppression),
            efficacy: efficacy * (1. - endocrine_out.t_cell_immunosuppression_index),
            matched, pd1,
        };
        // Only the slow radial rate is held for a day. The reported shell
        // solve still uses the observation PK and the actual beta-cell sensor.
        let mut samples = oxygen.values.into_iter();
        let growth_host = |t: u64, mut h: tumour_spatial::Host| {
            let at = start_us + t;
            // A daily growth interval depends on oxygen at its left edge.
            // Using the request endpoint here rewrites a saved day on split.
            if live.is_some_and(|b| b.supplies_oxygen()) {
                let (_, po2) = samples.next().filter(|&(time, _)| time == at)
                    .ok_or("missing tumour oxygen observation")?;
                #[cfg(test)]
                if let Some(count) = CHECK_GROWTH_PREFIX.get() {
                    let mut control = prior_clinical;
                    let (point, _, _) = loops::solve(req, subject, start_us, t,
                        &mi_pump, &renal_course, &apap, apap_episode, &mut control, timed,
                        &work, pump_heat.as_ref(), &bouts, routine.as_ref(), intake.as_ref(), gut_fp, meal_source.as_ref(),
                        &metoprolol_rate, &trauma_out.loss_intervals, explicit_bleed, None,
                        &mut Default::default(), None, None, drink.as_ref(), skin.as_ref(), size.area,
                        circadian_age, innate, &mut loops::DailyPumps::default(), &mut Vec::new())?
                        .ok_or("missing reference oxygen")?;
                    assert_eq!(po2.to_bits(), point.snapshot.stocks.pao2_mmhg.to_bits(), "{subject} {at}");
                    CHECK_GROWTH_PREFIX.set(Some(count + 1));
                }
                let mut host = prior_clinical;
                host.pao2_mmhg = chronic_o2;
                host.apply_ards_target_pao2(po2);
                if trauma_out.pao2_drop_mmhg > 1e-6 {
                    host.apply_pao2_drop(trauma_out.pao2_drop_mmhg);
                }
                h.po2 = host.pao2_mmhg;
            }
            let sample = (meal_clock && (at - onset < 3 * PHYS_DAY || live.is_some()))
                .then(|| meal_at(at));
            if sample.is_some() || live.is_some() || dated_growth_ddi {
                // Pass both the doses active at this left edge and their
                // absolute prescription clock to the same DDI owner as the
                // terminal PK rows. Keep the victim onset in Exposure::at.
                let day = at as f64 / PHYS_DAY as f64;
                let scales = dated_growth_ddi.then(|| beta::scales(req, day));
                for &(d, ddi, cardiac) in &meal_drugs {
                    if cardiac { continue; }
                    let ddi = if let Some(scales) = &scales {
                        let bp = pk_barrier::lookup_drug_biophysics(&d.id)
                            .ok_or("missing tumour growth PK")?;
                        pk_barrier::compute_ddi_for_victim_at(
                            bp.id, bp.cyp_pathway, bp.pgp_efflux, bp.is_oral_route(),
                            scales, (&req.drugs, day),
                        ).0
                    } else { ddi };
                    let pk = if sample.is_some() || live.is_some() {
                        meal_pk(d, ddi, sample.as_ref(), at, true)?
                    } else {
                        pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
                            &d.id, d.dose_scale, primary_target_organ, &closed_loop,
                            &req.pharmacogenomics, bbb_leakiness, stroma_pen, gut_fp, ddi,
                        )?.ok_or("missing scheduled tumour PK")?
                    };
                    let e = tumour_spatial::Exposure::from_pk_at(&pk, d.start_day, start_us);
                    if d.id == c.drug() { h.matched = e; } else { h.pd1 = e; }
                }
            }
            let glucose = if let Some(sample) = sample {
                sample.json["exchange"]["glucose_mg_dl"].as_f64().ok_or("missing meal glucose")?
            } else if !gi.is_engaged() {
                let hour = (req.neuro.circadian_hour + (at % PHYS_DAY) as f64 / 3_600_000_000.) % 24.;
                gi_transit::fasting_glucose(hour)
            } else {
                meal_exchange_glucose
            };
            if reserve["beta"]["role"] == "steady_host_glucose" {
                h.glucose = (req.exposures.chronic_hyperglycemia_mmol_l
                    + endocrine_out.stress_hyperglycemia_mmol_l_delta + (glucose - 91.76) / 18.016).max(0.);
            }
            Ok(h)
        };
        Some(tumour_spatial::prepare(req,c,host,growth_host)?)
    }else{None};
    let mut ms_history = req.checkpoint.as_ref().and_then(|cp| cp.ms_event_history);
    let stochastic_out = eff_stochastic_seed.map(|seed| {
        let saved_cs = req
            .checkpoint
            .as_ref()
            .and_then(|cp| cp.cancer_state.clone());
        let host_cancer_eligible = oncology_and_stroma.is_object() || saved_cs.is_some();
        let onc_cid = oncology_and_stroma["cancer_id"]
            .as_str()
            .map(|s| s.to_owned())
            .or_else(|| saved_cs.as_ref().map(|c| c.cancer_id.clone()));
        let onc_org = oncology_and_stroma["organ"]
            .as_str()
            .map(|s| s.to_owned())
            .or_else(|| saved_cs.as_ref().map(|c| c.primary_organ.clone()));
        let onc_solid = oncology_and_stroma["solid"]
            .as_bool()
            .unwrap_or_else(|| saved_cs.as_ref().map(|c| c.solid).unwrap_or(true));
        let mut st_ctx = build_stochastic_context(
            req,
            seed,
            subject == "male_ref",
            req.exposures.smoking_pack_years.max(0.0),
            1.0,
            host_cancer_eligible,
            onc_cid,
            onc_org,
            onc_solid,
        );
        if req.checkpoint.is_some() {
            st_ctx.day_offset = req.elapsed_at_start().floor() as u64;
            st_ctx.day_fraction = req.elapsed_at_start().fract();
            st_ctx.is_continuation = true;
            st_ctx.initial_cancer_state = saved_cs;
        }
        if req.ageing_senescence.enabled {
            st_ctx.life_course_enabled = true;
            if let Some(g) = grid.as_mut() {
                st_ctx.prior_plaque_vulnerability = g.memory.plaque_vulnerability;
                st_ctx.pending_plaque = g.memory.pending_plaque;
                st_ctx.prior_vascular_event = g.memory.prior_vascular_event;
                g.memory.prior_vascular_event |= events.iter().any(|e| e.day <= req.horizon_days)
                    || strokes.iter().any(|e| e.day <= req.horizon_days);
                if let Some(ag) = &ageing_out {
                    for (v, &excess) in g.days.iter_mut().zip(&ag.daily_excess) {
                        v.senescence = excess;
                    }
                }
                st_ctx.daily_injury = std::mem::take(&mut g.days);
            }
            st_ctx.age_origin_years = req
                .checkpoint
                .as_ref()
                .map(|c| {
                    c.ageing_v2
                        .as_ref()
                        .map(|v2| v2.age_origin_years)
                        .unwrap_or_else(|| migration_origin.unwrap_or(c.age_years))
                })
                .unwrap_or(req.ageing_senescence.baseline_age_years);
            st_ctx.uv_photoaging_index = req.ageing_senescence.uv_photoaging_index.clamp(0.0, 1.0);
            st_ctx.fmp_age_years = req
                .ageing_senescence
                .final_menstrual_period_age_years
                .or_else(|| {
                    req.checkpoint
                        .as_ref()
                        .and_then(|c| c.ageing_v2.as_ref().and_then(|v2| v2.fmp_age_years))
                });
            if let Some(ref cp) = req.checkpoint {
                if let Some(v) = &cp.ageing_v2 {
                    st_ctx.smoking_pack_years = st_ctx.smoking_pack_years.max(v.pack_years_cum);
                }
                st_ctx.lv_scar_floor = cp.irreversible_state.lv_scar_fraction.clamp(0.0, 1.0);
                st_ctx.alveolar_loss_floor =
                    cp.irreversible_state.alveolar_loss_fraction.clamp(0.0, 1.0);
                st_ctx.nephron_loss_floor =
                    cp.irreversible_state.nephron_loss_fraction.clamp(0.0, 1.0);
                st_ctx.liver_scar_floor = cp.irreversible_state.liver_fibrosis_f4.clamp(0.0, 1.0);
                st_ctx.senescent_excess_01 = cp
                    .ageing_v2
                    .as_ref()
                    .map(|v2| ((v2.x - v2.x_ref).max(0.0) / 10.0).clamp(0.0, 1.0))
                    .unwrap_or(0.0);
                st_ctx.initial_life_course = cp.life_course_state.clone();
            }
        }
        if let Some(p)=&prepared{st_ctx.spatial_growth.clone_from(&p.deltas);}
        let (result, history) = stochastic_biology::evaluate_interval(&st_ctx, interval, ms_history);
        ms_history = history;
        if let Some(g) = &mut grid {
            g.memory.plaque_vulnerability = result.plaque_vulnerability;
            g.memory.pending_plaque = result.pending_plaque;
        }
        result
    });
    if let Some(ref st) = stochastic_out {
        if st.cancer_active {
            let mut apply_stoch_tile = |org_id: &str,
                                        res_f: f64,
                                        imm_f: f64,
                                        emt_f: f64,
                                        div_01: f64,
                                        spont_burden: Option<f64>| {
                if spont_burden.is_some() && !organ_tile_remodeling.contains_key(org_id) {
                    organ_tile_remodeling.insert(org_id.into(), wire::Tile::Dynamic(json!({})));
                }
                if let Some(obj) = organ_tile_remodeling
                    .get_mut(org_id)
                    .and_then(|v| v.as_object_mut())
                {
                    if let Some(b) = spont_burden {
                        if b > 0.0 {
                            let prev = obj
                                .get("micro_colony_burden")
                                .and_then(|v| v.as_f64())
                                .unwrap_or(0.0);
                            obj.insert(
                                "micro_colony_burden".into(),
                                json!(round4(prev.max(b).clamp(0.0, 1.0))),
                            );
                        }
                    }
                    if res_f > 0.0 {
                        obj.insert("resistant_fraction".into(), json!(round4(res_f.clamp(0.0, 1.0))));
                    }
                    if imm_f > 0.0 {
                        obj.insert(
                            "immune_escape_fraction".into(),
                            json!(round4(imm_f.clamp(0.0, 1.0))),
                        );
                    }
                    if emt_f > 0.0 {
                        obj.insert("emt_fraction".into(), json!(round4(emt_f.clamp(0.0, 1.0))));
                    }
                    if div_01 > 0.0 {
                        obj.insert(
                            "clonal_diversity_01".into(),
                            json!(round4(div_01.clamp(0.0, 1.0))),
                        );
                    }
                }
            };
            if let Some(ref prim_org) = st.cancer_primary_organ {
                let spont_b = if st.spontaneous_cancer_occurred && st.cancer_burden_fraction > 0.0 {
                    Some(st.cancer_burden_fraction)
                } else {
                    None
                };
                apply_stoch_tile(
                    prim_org,
                    st.resistant_fraction,
                    st.immune_escape_fraction,
                    st.emt_fraction,
                    st.shannon_diversity_01,
                    spont_b,
                );
            }
            for met in &st.seeded_met_sites {
                if met.colony_burden_01 > 0.0 {
                    let spont_mb = if st.spontaneous_cancer_occurred {
                        Some(met.colony_burden_01)
                    } else {
                        None
                    };
                    apply_stoch_tile(
                        &met.organ_id,
                        st.resistant_fraction,
                        st.immune_escape_fraction,
                        st.emt_fraction,
                        st.shannon_diversity_01,
                        spont_mb,
                    );
                }
            }
        }
    }

    if req.ageing_senescence.enabled {
        if let Some(ref ag) = ageing_out {
            let sasp_val = round4(ag.sasp_intensity_01.clamp(0.0, 1.0));
            for &(org_id, sen_f) in &ag.organ_senescence {
                let sf = round4(sen_f.clamp(0.0, 1.0));
                if let Some(obj) = organ_tile_remodeling
                    .get_mut(org_id)
                    .and_then(|v| v.as_object_mut())
                {
                    if sf > 0.0 {
                        obj.insert("senescent_fraction_01".into(), json!(sf));
                    }
                    if sasp_val > 0.0 {
                        obj.insert("sasp_intensity_01".into(), json!(sasp_val));
                    }
                }
            }
        }
    }

    let mut out_val = json!({
        "subject": subject,
        "horizon_days": req.horizon_days,
        "days": days,
        "flora_profile": res
            .get("microbiome_delta")
            .and_then(|m| m.get("flora_profile"))
            .or_else(|| res.get("flora_profile"))
            .cloned()
            .unwrap_or(Value::Null),
        "role": "illustrative_mechanistic_living_body_model",
        "scope": "Unified native pure-Rust living-body cellular remodeling ODEs (smoking/PM2.5 lung pathology, MI/recurrent-MI cardiac scar & remodeling, ischaemic/recurrent stroke glial scar, liver stellate-cell fibrosis/cirrhosis, kidney diabetic/hypertensive glomerulosclerosis, arterial atherosclerosis, live microbiome->gut-liver portal LPS axis, cross-organ cascades, cancer TME/clonal evolution, and vascular cell transport). Unitless remodeling indices, FEV1 proxy, LVEF proxy, F0-F4 stage proxy, eGFR proxy, and neurologic reserve proxy are illustrative mechanistic outputs — never clinical diagnosis, staging, or patient prognosis."
    });
    // Export the actual mechanical operating point when the load changes.
    // Retain pre-load HRV window statistics rather than fabricating a history.
    {
        let baro=&mut autonomic_out.json["baroreflex"];
        baro["map_mmhg"]=json!(pv.map_mmhg);
        baro["hr_bpm"]=json!(pv.hr_bpm);
        baro["sv_ml"]=json!(pv.net_forward_sv_ml);
        baro["cardiac_output_l_min"]=json!(pv.forward_co_l_min);
        baro["svr_mmhg_min_l"]=json!(pv.svr_mmhg_min_l);
        autonomic_out.map_mmhg=pv.map_mmhg;
        autonomic_out.hr_bpm=pv.hr_bpm;
        baro["min_map_mmhg"]=json!(baro["min_map_mmhg"].as_f64().unwrap_or(autonomic_out.map_mmhg).min(autonomic_out.map_mmhg));
        baro["max_hr_bpm"]=json!(baro["max_hr_bpm"].as_f64().unwrap_or(autonomic_out.hr_bpm).max(autonomic_out.hr_bpm));
    }
    // Ageing disabled retains the reference wall. Resolve enabled age
    // to the same physical second across fractional checkpoint boundaries.
    const YEAR_S: f64 = 365.25 * 86400.;
    let vascular_age = age_mod_end.map_or(35., |a| (a.age_y * YEAR_S).round() / YEAR_S);
    let (arteries, _) = crate::arterial_flow::evaluate(
        req.arterial_stenosis,
        subject == "male_ref",
        &autonomic_out,
        closed_loop.blood_viscosity_mpa_s,
        vascular_age,
        wave,
    )?;
    use wire::Section;
    wire_out.add(&mut out_val, "arterial_flow", Section::Arteries(arteries));
    let required_vo2 = physical_exchange["vo2_ml_min"].as_f64();
    let gap = pk_barrier::oxygen_supply_gap(
        round3(closed_loop.arterial_o2_content_ml_dl), forward_co, required_vo2,
    );
    if boundary.venous_hct_override.is_some() || obstruction > 0. || potassium_shift.is_some()
        || iron_o2.is_some() || gap.is_some()
    {
        // Preserve the exact venous sample on both sides of the wire.
        let mut sampled = closed_loop.to_json();
        if let Some((delivered, shortfall)) = gap {
            sampled["oxygen_supply_gap"] = json!({
                "scope": "required VO2 exceeds arterial delivery even at complete extraction",
                "required_vo2_ml_min": required_vo2,
                "arterial_delivery_ml_min": delivered,
                "minimum_unserved_vo2_ml_min": shortfall
            });
        }
        if let Some((stock, matched)) = iron_o2 {
            sampled["iron_reference_oxygen"] = json!({
                "basis": "iron_v2 erythrocyte Fe at reference volume, same PaO2 and flow",
                "scope": "sensitivity only; excludes volume shifts and separate recovery; no feedback",
                "stock_hb_g_dl": stock_hb_g_dl,
                "cao2_ml_dl": stock,
                "matched_normal_cao2_ml_dl": matched,
                "arterial_delivery_ml_min": forward_co.map(|q| 10. * q * stock),
                "matched_normal_delivery_ml_min": forward_co.map(|q| 10. * q * matched)
            });
        }
        if boundary.venous_hct_override.is_some() {
            sampled["hct_fraction"] = json!(closed_loop.hct_fraction);
        }
        if potassium_shift.is_some() {
            sampled["serum_potassium_mmol_l"] = physical_exchange["serum_potassium_mmol_l"].clone();
        }
        if obstruction > 0. {
            sampled["paco2_mmhg"] = json!(round3(arterial_co2));
            sampled["va_l_min_btps"] = json!(round3(autonomic_out.va_l_min));
        }
        out_val["closed_loop_physiology"] = sampled;
    } else {
        wire_out.add(&mut out_val, "closed_loop_physiology", Section::Physiology(closed_loop.report()));
    }
    // The nephron reports reversible potassium redistribution at the
    // observation. Preserve the pre-shift stock separately for mass checks.
    let mut segments = segments;
    if let Some((_, prior, _, _)) = potassium_shift {
        segments.sample_redistribution(prior, acute_input.serum_potassium_mmol_l);
    }
    wire_out.add(&mut out_val, "nephron_segments", Section::Nephron(segments));
    let host_map = pv.map_mmhg;
    wire_out.add(&mut out_val, "cardiovascular", Section::Heart(pv));
    let prescribed_potassium = req.acute_clinical.serum_potassium_mmol_l != 4.2;
    if live.is_some() || prescribed_potassium || potassium_shift.is_some() {
        // A dedicated transport assay has its own local estimates. Keep
        // them separate from the shared observation.
        if let Some(renal) = &mut excretion_out.urinary.renal_v2 {
            let salt = &mut renal["salt"];
            if salt.is_object() {
                let k = if prescribed_potassium || potassium_shift.is_some() {
                    acute_input.serum_potassium_mmol_l
                } else { live.unwrap().snapshot.derived.serum_k_mmol_l };
                let sample = json!({"map_mmhg":host_map, "serum_k_mmol_l":k});
                if req.excretion.renal().is_none() {
                    salt["isolated_reference"] = json!({
                        "map_mmhg":salt["map_mmhg"],
                        "serum_k_mmol_l":salt["serum_k_mmol_l"]
                    });
                    salt["map_mmhg"] = sample["map_mmhg"].clone();
                    salt["serum_k_mmol_l"] = sample["serum_k_mmol_l"].clone();
                    salt["scope"] = json!("Pressure and potassium show the host sample. Local transport rates use the isolated reference.");
                } else {
                    salt["host_sample"] = sample;
                    salt["scope"] = json!("Standalone transport challenge. Its pressure and potassium do not replace circulating stocks.");
                }
            }
        }
    }
    wire_out.add(&mut out_val, "excretion", Section::Excretion(excretion_out));
    brain_neuro_out.finish_perfusion(regional.network.cmro2_ml_min);
    brain_neuro_out.report.regional = Some(regional.network);
    brain_neuro_out.report.cerebral_exchange = Some(regional.exchange);
    wire_out.add(
        &mut out_val,
        "brain_neuro",
        Section::Brain(Box::new(brain_neuro_out.report)),
    );
    let work_heat = std::mem::take(&mut systemic_homeostasis_t2_out.work_heat);
    wire_out.add(&mut out_val, "systemic_homeostasis_t2", Section::Systemic(systemic_homeostasis_t2_out));
    wire_out.add(&mut out_val, "pmids", Section::Evidence(wire::evidence()));
    // Transfer owned trees directly. Re-serializing the twenty organ trees
    // through json! here previously cloned every key, array and leaf.
    out_val.as_object_mut().expect("subject object").extend([
        ("drug_pk_pd".into(), Value::Array(drug_pk_pd)),
        ("ddi_alerts".into(), Value::Array(ddi_alerts)),
        ("lungs".into(), lung_out.json),
        ("heart".into(), heart_out.json),
        ("liver".into(), liver_out.json),
        ("kidney".into(), kidney_out.json),
        ("vessels".into(), vessel_out.json),
        ("brain".into(), brain_out.json),
        ("acute_clinical".into(), acute_out.json),
        ("systemic_clinical".into(), systemic_out.json),
        ("trauma_biomechanics".into(), trauma_out.json),
        ("gi_transit".into(), gi_transit_out.json),
        ("endocrine_axes".into(), endocrine_out.json),
        ("bone_mineral".into(), bone_mineral_out.json),
        ("iron_heme".into(), iron_heme_out.json),
        ("coagulation".into(), coagulation_out.json),
        ("lymphatics".into(), lymphatics_out.json),
        ("humoral_immune".into(), humoral_immune_out.json),
        ("autonomic".into(), autonomic_out.json),
        ("biliary_and_hepatic_detox".into(), biliary_and_hepatic_detox_out.json),
        ("physical_exchange".into(), physical_exchange),
        ("gut_liver_axis".into(), gut_liver_axis_json),
        ("cross_organ_feedback".into(), cross_organ_feedback),
        ("pgx_anticoagulant_antiplatelet".into(), pgx_anticoagulant_antiplatelet),
        ("oncology_and_stroma".into(), oncology_and_stroma),
        ("vascular_cell_transport".into(), Value::Array(vascular_cell_transport)),
        ("extended_organ_tile_remodeling".into(), extended_organ_tile_remodeling),
    ]);
    // The lobule reads two lipid observables before final report assembly.
    if let Some(result) = &lipid {
        out_val["lipid_v2"] = json!({
            "hepatic_tg_g":result.report.hepatic_tg_g,
            "hepatic_pdff_pct":result.report.hepatic_pdff_pct,
        });
    }
    if let Some(probe) = req.extended_pk.as_ref().filter(|p| p.active) {
        out_val["extended_pk"] = pk_barrier::evaluate_extended_pk(
            probe, match req.checkpoint.as_ref().and_then(|c| c.spine.as_ref()) {
                Some(c) => c.tracer_days(req.horizon_days)?,
                None => req.horizon_days,
            }, &closed_loop, req.pharmacogenomics.cyp3a4_activity,
            req.systemic_clinical.gut_cyp3a4_scale,
        )?;
    }
    if let Some(old) = req.checkpoint.as_ref().and_then(|c| c.spine.as_ref())
        .and_then(|s| s.tracer_host.as_deref()) {
        if let Some(new) = out_val["extended_pk"]["fixed_host_sha256"].as_str() {
            if old != new { return Err("fixed-host tracer cannot replay across a host change".into()); }
        }
    }
    if out_val["extended_pk"].is_null() {
        let capacity = pk_barrier::capacities(&closed_loop,
            req.pharmacogenomics.cyp3a4_activity, req.systemic_clinical.gut_cyp3a4_scale);
        wire_out.add(&mut out_val, "extended_pk", Section::Capacities(capacity));
    }
    let inferior = heart_out.dominant_territory == "rca_inferior";
    let previous_qt=req.checkpoint.as_ref().and_then(|x|x.qt_adaptation);
    // The ACE site may change within a rest, daily or mechanical hold.
    // Run the existing RR memory on each side of that edge. A segment
    // ending at onset still uses the previous vascular target.
    let qt_end = interval.end_us();
    let ace_edge = shared_ace.and_then(|target| loops::ace_edge(req, start_us, qt_end, target));
    let qt_spans = || {
        ace_edge.map(|t| (start_us, t)).into_iter()
            .chain(std::iter::once((ace_edge.unwrap_or(start_us), qt_end)))
    };
    let qt_reflex = |until| {
        let mut a = reflex.clone();
        let mut ctx = reflex_ctx;
        if let Some(target) = shared_ace {
            let site = if until == qt_end { target } else { loops::ace_target(req, until) };
            ctx.host_acei_occ = site;
            a.ace_inhibition_fraction = a.ace_inhibition_fraction.max(site);
        }
        (a, ctx)
    };
    // Only replay a synchronized workload against a held reflex context.
    // Independent assays, evolving pulmonary/PK windows and blood withdrawal
    // cannot be reconstructed from the terminal workload and pressure.
    // QT samples the final exchange trace in local time, independently of
    // whether a shared pump preview was needed.
    let qt_heat = (synchronized_work && routine.is_none()).then_some(&work_heat);
    let work_qt = local_clock.as_ref().zip(qt_heat).filter(|(clock, _)| {
        clock.us >= dt_us
            && !cardiac_drive.active() && reflex_age.is_none()
            && !req.systemic_homeostasis_t2.acid_base.enabled
            && heat_order.whole_blood_loss_ml == 0. && heat_order.isotonic_volume_loss_ml == 0.
    }).and_then(|(clock, trace)| {
        if dt_us == 0 { return previous_qt; }
        let mut heat = heat_order.clone();
        heat.elapsed_min = clock.us as f64 / 60e6;
        if !heat.history.is_empty() && !heat.has_elapsed_work() { return None; }
        let local = |at| clock.us - (qt_end - at);
        let mut history = previous_qt;
        for (from, until) in qt_spans() {
            let samples = heat.work_samples(heat_context, local(until))
                .map(|(t, drive)| (t, (drive, trace.at(t))));
            let (base, ctx) = qt_reflex(until);
            let bpm = |(drive, strain): (f64, _)| {
                let mut a = base.clone();
                a.exercise_heat = strain;
                let mut input = pump_input;
                input.thermal.vo2_reserve_frac = drive;
                if drive > 0. {
                    a.exercise_drive = drive;
                    a.beta1_blockade_occ = a.beta1_blockade_occ.max(host_bb_occ);
                    input.thermal.beta_block = a.beta1_blockade_occ;
                }
                let response = autonomic::evaluate_autonomic(&a, ctx);
                beat(input, cardiac_time, &response).0.hr_bpm
            };
            history = crate::ecg_synthesis::Memory::during_work(
                history, local(from), local(until), samples, bpm);
        }
        history
    });
    // Retain the existing host evaluation and change only the daily effort
    // during QT adaptation. The endpoint must not prescribe the past hour.
    let (previous_qt,qt_dt) = if let Some(clock)=&routine {
        let mut history = previous_qt;
        for (from, until) in qt_spans() {
            let (base, ctx) = qt_reflex(until);
            history = clock.qt_history(from, until, history, |drive, asleep, pose| {
                let mut a = base.clone();
                // Replay the held autonomic targets, never the terminal dip
                // over a preceding awake interval (or vice versa).
                let sample = crate::circadian_endocrine::ClockSample {
                    has_daily_schedule: true, is_asleep: asleep, ..Default::default()
                };
                (a.circadian_svr_log_delta, a.circadian_hr_delta_bpm) =
                    crate::circadian_endocrine::CircadianEndocrineState::for_clock(Some(sample))
                        .autonomic_dip();
                a.exercise_drive = drive;
                a.daily_posture(pose);
                let mut input = pump_input;
                input.thermal.vo2_reserve_frac = drive;
                if let Some(hr) = daily_pumps.sinus(&a, ctx).and_then(|sinus|
                    crate::cardiovascular::held_sinus_rate(input, sinus, drive, cardiac_drive.rate(0)))
                {
                    return hr;
                }
                let response = autonomic::for_pump(&a, ctx);
                crate::cardiovascular::held_rate(input, &response, cardiac_drive.rate(0))
                    .unwrap_or_else(|| beat(input, cardiac_time, &response).0.hr_bpm)
            });
        }
        (history,0)
    } else if work_qt.is_some() {
        (work_qt, 0)
    } else if let Some(at) = ace_edge {
        let (before, ctx) = qt_reflex(at);
        let old = autonomic::evaluate_autonomic(&before, ctx);
        let bpm = beat(pump_input, cardiac_time, &old).0.hr_bpm.clamp(20., 300.);
        let prior = crate::ecg_synthesis::Memory::advance(previous_qt, 60_000. / bpm, at - start_us);
        (Some(prior), qt_end - at)
    } else { (previous_qt, dt_us) };
    let (trace, qt_memory) = crate::ecg_synthesis::evaluate(
        req.ecg,
        previous_qt,
        qt_dt,
        &out_val,
        inferior,
    );
    wire_out.add(&mut out_val, "ecg", Section::Ecg(trace));
    // ECG variability and the airway observation use their original host
    // sample. A held end-stage breathing rate cannot set earlier RR intervals.
    let work_cell = live.and_then(|b| b.work_cell).filter(|w| w.end_us == interval.end_us()
        && synchronized_work && !req.prescribed_vco2 && routine.is_none()
        && heat_order.excess_metabolic_w == 0.);
    if let Some(extra) = work_oxygen.or_else(|| work_cell.filter(|w| w.buffer_co2() != 0.).map(|_| 0.)) {
        autonomic::observe_work_gases(
            &mut out_val["autonomic"], &controller, reflex_ctx,
            cardiac_drive.respiratory.then_some(&cardiac_drive), interval.end_us(),
            extra, if routine.is_some() { "daily_life" }
                else if heat_order.excess_metabolic_w > 0. { "imposed_metabolism" }
                else { "mechanical_work" },
            live.map(|bus| bus.snapshot.derived.arterial_ph), work_cell,
        );
        if let Some((_, shortfall)) = gap {
            let metabolism = &mut out_val["autonomic"]["chemoreflex_and_ventilation"]["activity_metabolism"];
            if metabolism.is_object() {
                metabolism["minimum_unserved_vo2_ml_min"] = json!(shortfall);
                metabolism["oxygen_basis"] = json!("Work demand exceeds arterial delivery. The breathing estimate uses demand. Achieved oxygen uptake is unresolved.");
            }
        }
    }
    if live.is_some() || prescribed_potassium || obstruction > 0. {
        let gas = &mut out_val["autonomic"]["chemoreflex_and_ventilation"];
        if gas.is_object() {
            gas["isolated_controller"] = json!({
                "pao2_mmhg":gas["pao2_mmhg"], "paco2_mmhg":gas["paco2_mmhg"],
                "max_paco2_mmhg":gas["max_paco2_mmhg"]
            });
            // Keep the acute saturation proxy with its controller gas pair.
            if let Some(spo2) = gas.as_object_mut().and_then(|g| g.remove("spo2_pct")) {
                gas["isolated_controller"]["spo2_pct"] = spo2;
            }
            gas["pao2_mmhg"] = json!(closed_loop.pao2_mmhg);
            gas["paco2_mmhg"] = json!(arterial_co2);
            gas["scope"] = json!("Arterial gases reflect the host sample. Ventilation rates and extrema describe the isolated controller.");
        }
    }
    out_val["reserve_v2"] = reserve;
    // The endpoint owns displayed oxygen only. Do not extrapolate an
    // airway observation or an incomplete pulmonary trajectory.
    let history = if sample_lobule && obstruction == 0. {
        lobular_o2.finish(start_us + dt_us, chronic_o2)
    } else { None };
    let (lobule, supply) = liver_lobule::evaluate(
        req, subject == "male_ref", &closed_loop, &mut lobular_memory, history, acute_out.apap_trace, &out_val,
    );
    let lipid_checkpoint = lipid.and_then(|result| {
        out_val.as_object_mut().unwrap().remove("lipid_v2");
        wire_out.add(&mut out_val, "lipid_v2", Section::Lipid(Box::new(result.report)));
        result.checkpoint
    });
    wire_out.add(&mut out_val, "liver_lobule", Section::Liver(lobule));
    // The guild capacity assay is distinct from dietary carbon.
    // Disable its default steady fibre supply on unified days.
    let daily_gut=intake.as_ref().filter(|i|i.unified);
    if daily_gut.is_some(){gut_axis.diet_fiber_g_day=0.;}
    let mut microbial = microbiome_exchange::evaluate(
        &gut_axis, req.microbiome_exchange, gi_transit_out.colon_fiber_scfa_scale,
        biliary_and_hepatic_detox_out.colonic_bile, subject == "male_ref", &supply, closed_loop.gfr_ml_min,
    );
    if let Some(d)=daily_gut {
        microbial["dietary_colon"]=json!(d.ledger.as_ref().map(|l|l.colon).unwrap_or_default());
        microbial["dietary_owner"]=json!("daily_life.nutrition.nutrients.colon");
    }
    wire_out.add(&mut out_val, "microbiome_exchange", Section::Microbiome(microbial));
    let saved_cancer_for_cp = stochastic_out
        .as_ref()
        .and_then(|s| s.saved_cancer_state.clone())
        .or_else(|| req.checkpoint.as_ref().and_then(|c| c.cancer_state.clone()));
    let saved_life_course_for_cp = stochastic_out
        .as_ref()
        .and_then(|s| s.saved_life_course_state.clone())
        .or_else(|| {
            req.checkpoint
                .as_ref()
                .and_then(|c| c.life_course_state.clone())
        });

    if let Some(s) = req.elapsed_seconds {
        if let Some(obj) = out_val.as_object_mut() {
            obj.insert("elapsed_seconds".into(), json!(round4(s)));
        }
    }
    if trauma_out.patient_deceased {
        if let Some(obj) = out_val.as_object_mut() {
            obj.insert("vascular_cell_transport".into(), json!([]));
        }
    }
    if let Some(ref vis) = trauma_out.skin_impact_visual {
        if let Some(obj) = out_val.as_object_mut() {
            obj.insert("skin_impact_visual".into(), vis.clone());
        }
    }
    let previous_memory = req
        .checkpoint
        .as_ref()
        .and_then(|cp| cp.regulatory_memory.as_ref());
    let ahrr = crate::functional_regulation::smoking(
        previous_memory.map(|m| m.ahrr_deficit),
        req.checkpoint
            .as_ref()
            .map(|cp| cp.age_years)
            .unwrap_or(req.ageing_senescence.baseline_age_years),
        req.horizon_days,
        req.exposures.smoking_pack_years,
        req.exposures.active_smoker,
        req.exposures.quit_day,
    );
    if ahrr > 0. || req.exposures.active_smoker {
        out_val["leukocyte_ahrr"] = json!({"cg05575921_relative_deficit_01":ahrr,
            "evidence_pmid":"36621758","scope":"illustrative blood exposure marker; no additional smoking hazard"});
    }
    let selected = stochastic_out
        .as_ref()
        .and_then(|s| s.selected_mixture)
        .or_else(|| course.map(|c| c.state(req.horizon_days)));
    let domain = if let (Some(c), Some(mix)) = (course, selected) {
        let (result, memory) = tumour_spatial::evaluate(req, c, mix, prepared.ok_or("missing tumour field")?,
            stochastic_out.as_ref().map_or(&Value::Null, |s| &s.json["cancer_evolution"]),
            )?;
        out_val["tumour_spatial"] = result;
        Some(memory)
    } else { None };
    let regulatory_memory = if selected.is_some() || ahrr > 0. {
        Some(crate::functional_regulation::Memory {
            primary: selected,
            selection_anchor: course.filter(|_| selected.is_some()).and_then(|c| {
                tumour_context(req).map(|key| c.anchor(dt_us, key))
            }),
            pending: stochastic_out
                .as_ref()
                .and_then(|st| st.partial_tumour.clone()),
            ahrr_deficit: ahrr,
        })
    } else {
        None
    };
    if let Some(mut scope) = req.genetic_profile.as_ref()
        .and_then(|p| crate::genetic_profile::annotation_scope(p, req.inherited_qtc, req.coagulation.inherited_ix)) {
        if let Some(c) = req.inherited_cortical.filter(|_| {
            req.trauma.blunt_impact.as_ref().is_some_and(trauma_biomech::long_bone)
        }) {
            if let Some(names) = scope["annotation_only"].as_array_mut() {
                names.retain(|gene| gene != c.gene);
            }
            scope["cortical_threshold_input"] = c.attribution();
            scope["scope"] = json!("The named skeletal class scales only the illustrative long-bone fracture threshold. Other declared inputs retain their own routes. Genes in annotation_only do not drive physiology.");
        }
        out_val["genetic_profile_scope"] = scope;
    }
    if let Some(st) = stochastic_out {
        if let Some(obj) = out_val.as_object_mut() {
            obj.insert("stochastic_biology".into(), st.json);
        }
    }
    if req.ageing_senescence.enabled {
        if let Some(ref ag) = ageing_out {
            if let Some(obj) = out_val.as_object_mut() {
                obj.insert("ageing_senescence".into(), ag.json.clone());
            }
        }
    }
    wire_out.add_tiles(&mut out_val, organ_tile_remodeling);
    crate::functional_regulation::bind_sampling(
        &mut out_val,
        req.tumour_marker_budget.unwrap_or(128),
    );
    if req.emit_checkpoint || req.checkpoint.is_some() {
        let ag = ageing_out.as_ref().expect("ageing_out computed for checkpoint");
        let prev_lived = req.checkpoint.as_ref().map(|c| c.lived_days).unwrap_or(0.0);
        let new_lived = if req.ageing_senescence.enabled {
            req.elapsed_at_start() + req.horizon_days
        } else {
            prev_lived + req.horizon_days
        };
        let mut hist = req
            .checkpoint
            .as_ref()
            .map(|c| c.history_summary.clone())
            .unwrap_or_default();
        hist.push(format!(
            "Day {:.0}: age {:.1}y (bio {:.1}y)",
            new_lived, ag.chronological_age_years, ag.biological_age_years
        ));
        let alv_floor = cp_irrev.map(|i| i.alveolar_loss_fraction).unwrap_or(0.0);
        let neph_floor = cp_irrev.map(|i| i.nephron_loss_fraction).unwrap_or(0.0);
        let f4_floor = cp_irrev.map(|i| i.liver_fibrosis_f4).unwrap_or(0.0);
        let brain_floor = cp_irrev.map(|i| i.brain_atrophy_fraction).unwrap_or(0.0);
        let use_v2_cp = req.ageing_senescence.enabled && ag.checkpoint_v2.is_some();
        let new_cp = life_checkpoint::LifeCheckpoint {
            schema_version: if use_v2_cp {
                life_checkpoint::LIFE_CHECKPOINT_SCHEMA_VERSION_V2
            } else {
                life_checkpoint::LIFE_CHECKPOINT_SCHEMA_VERSION
            },
            subject: subject.to_owned(),
            label: format!("Day {:.0}", new_lived),
            lived_days: new_lived,
            age_years: ag.chronological_age_years,
            biological_age_years: ag.biological_age_years,
            stochastic_seed: eff_stochastic_seed,
            irreversible_state: life_checkpoint::SavedIrreversibleState {
                // Floors are restart inputs, not presentation values.
                lv_scar_fraction: heart_out.end_state.total_scar_fraction().max(lv_floor),
                alveolar_loss_fraction: (1.0 - lung_out.end_state.alveolar_integrity)
                    .clamp(0.0, 1.0).max(alv_floor),
                nephron_loss_fraction: kidney_out.end_state.nephron_loss_fraction.max(neph_floor),
                liver_fibrosis_f4: liver_out.end_state.irreversible_cirrhosis_scar.max(f4_floor),
                brain_atrophy_fraction: round4(
                    brain_neuro_out
                        .hippocampal_atrophy_fraction
                        .max(brain_out.end_state.glial_scar_fraction)
                        .clamp(0.0, 1.0)
                        .max(brain_floor),
                ),
                senescent_load: ag.senescent_load,
                telomere_kb: ag.telomere_kb,
            },
            cancer_state: saved_cancer_for_cp,
            regulatory_memory,
            history_summary: hist,
            nephron_balance:renal_delta.memory,
            nephron_recovery,
            fracture_history,
            ageing_v2: if use_v2_cp {
                ag.checkpoint_v2.clone()
            } else {
                None
            },
            regional_brain: regional_save,
            // A fractional observation may have a different instantaneous
            // RR. Keep its projection out of the history of the next leg.
            qt_adaptation: if routine.is_some() {
                // An instantaneous tilt between holds is an observation.
                // Save the last integrated RR, never a zero-time retarget.
                previous_qt.or(Some(qt_memory))
            } else { Some(work_qt.unwrap_or(qt_memory)) },
            liver_lobule: lobular_memory.save(),
            life_course_state: if use_v2_cp {
                saved_life_course_for_cp
            } else {
                None
            },
        };
        if let Some(obj) = out_val.as_object_mut() {
            let mut value = serde_json::to_value(&new_cp).map_err(|e| e.to_string())?;
            if !use_v2_cp {
                value["v1_marrow_onsets_us"] = json!(regimen::marrow_onsets_us(req));
            }
            if let Some(history) = ms_history {
                value["ms_event_history"] = json!(history);
            }
            if let Some(history) = &cytokine_history {
                value["cytokine_history"] = json!(history);
            }
            if independent_volume { value["independent_volume_history"] = json!(true); }
            let eff_sepsis = sepsis_sev.max(initial_sepsis);
            let hpt_active = axis_input.thyroid_engaged(eff_sepsis);
            let hpa_active = axis_input.adrenal_engaged(eff_sepsis, trauma_stress);
            if let Some(history) = bone_turnover {
                value["bone_turnover"] = json!(history);
            }
            if let Some(history) = iron_assay {
                value["iron_assay"] = json!(history);
            }
            if smoking.total() > 0. {
                value["smoking_exposure"] = json!(smoking);
            }
            if hpt_active || (axes_active && !hpa_active) {
                value["axes_age_us"] = json!(age_end);
            }
            if hpa_active {
                value["hpa_age_us"] = json!(hpa_end);
            }
            if let Some(memory) = domain {
                value["tumour_domain"] = json!(memory);
            }
            let mut memory = if let Some(mut g) = grid {
                // A new local protocol may have no clock. Never carry an
                // earlier stimulus past this observation by accident.
                // Without daily stochastic solves, these four slots still
                // belong to the START of a resumed interval. The vascular
                // hazard path advances on every grid, including deterministic.
                if eff_stochastic_seed.is_none() {
                    g.memory.lung = None;
                    g.memory.heart = None;
                    g.memory.liver = None;
                    g.memory.kidney = None;
                }
                g.memory.load_course = if eff_stochastic_seed.is_none() { load_course } else { None };
                g.memory.lung.get_or_insert(lung_out.end_state);
                g.memory.risk_heart = g.memory.heart.filter(|h| *h != heart_out.end_state);
                g.memory.heart = Some(heart_out.end_state);
                g.memory.liver.get_or_insert(liver_out.end_state);
                g.memory.kidney.get_or_insert(kidney_out.end_state);
                g.memory.vessel.get_or_insert(vessel_out.end_state);
                g.memory.exchange_clock=None;
                if pm25_series.is_none() || new_lived.fract() <= 1e-12 {
                    g.memory.pending_plaque = None;
                    g.memory.pending_lung = None;
                    if new_lived.fract() <= 1e-12
                        || (req.horizon_days > 0. && g.scalar_inputs.is_none())
                    {
                        g.memory.pending_vessel = None;
                    }
                    g.memory.left_instability = None;
                }
                g.memory
            } else {
                OrganMemory {
                    lung: Some(lung_out.end_state),
                    heart: Some(heart_out.end_state),
                    liver: Some(liver_out.end_state),
                    kidney: Some(kidney_out.end_state),
                    vessel: Some(vessel_out.end_state),
                    ..Default::default()
                }
            };
            memory.neutral_liver = neutral.map(|n| n.0);
            memory.neutral_window = neutral.and_then(|n| n.1);
            memory.liver_window = liver_out.window.filter(|_| memory.liver == Some(liver_out.end_state));
            memory.renal_window = if memory.kidney == Some(kidney_out.end_state) {
                renal_course.pending
            } else { None };
            if memory.heart == Some(heart_out.end_state) && memory.kidney == Some(kidney_out.end_state) {
                memory.wall_pressure = wall_pressure;
            }
            if let (Some(window), Some(prefix)) = (&mut memory.renal_window, endpoint_wall) {
                window.attach_wall(prefix);
            }
            memory.resting_pneumonia = resting_pneumonia;
            memory.bladder = bladder;
            memory.retinal_pericyte_loss = (retinal_loss > 0.0).then_some(retinal_loss);
            memory.retinal_window = retinal_window;
            memory.factor_course = coagulation_out.course;
            memory.hepatic_recovery = hepatic_bus.is_some_and(|b| {
                let stocks = b.snapshot.stocks;
                stocks.hepatic_synthetic_reserve < 1. || stocks.clotting_factors_2_7_9_10_frac < 1.
            });
            if let Some(hold) = mi_pump.hold.filter(|_| memory.heart.is_some_and(|h| h.necrotic_cumulative_loss > 0.)) {
                value["mi_pump"] = json!(hold);
            }
            value["continuation"] = json!(memory);
            let mut exact = BTreeMap::new();
            record_precision(&value["ageing_v2"], "/ageing", &mut exact);
            record_precision(&value["continuation"], "/organs", &mut exact);
            record_precision(&value["irreversible_state"]["lv_scar_fraction"], "/lv_floor", &mut exact);
            if coupled_mi {
                record_precision(&value["mi_pump"], "/mi_pump", &mut exact);
            }
            if !exact.is_empty() {
                value["exact_stocks"] = json!(exact);
            }
            // A fork uses the last observed mixture as its new origin. Keep
            // exact weights even when the fast JSON reader is one ULP off.
            if value["regulatory_memory"].is_object() {
                let mut exact = BTreeMap::new();
                record_precision(&value["regulatory_memory"], "/regulatory_memory", &mut exact);
                for (path, decimal) in exact {
                    value["exact_stocks"][path] = json!(decimal);
                }
            }
            if !sites.empty() {
                value["cardiac_sites"] = json!(sites);
            }
            if let Some(memory) = &cells {
                value["hematopoiesis"] = json!(memory);
                let mut exact = BTreeMap::new();
                record_precision(&value["hematopoiesis"], "/hematopoiesis", &mut exact);
                for (k,v) in exact { value["exact_stocks"][k] = json!(v); }
            }
            if let Some(cp) = iron_checkpoint {
                value["iron_v2"] = json!(cp);
                let mut exact = BTreeMap::new();
                record_precision(&value["iron_v2"], "/iron_v2", &mut exact);
                for (k, v) in exact {
                    value["exact_stocks"][k] = json!(v);
                }
            }
            if let Some(lipid) = lipid_checkpoint {
                value["lipid_v2"] = json!(lipid);
                let mut exact = BTreeMap::new();
                record_precision(&value["lipid_v2"], "/lipid_v2", &mut exact);
                for (key, decimal) in exact {
                    value["exact_stocks"][key] = json!(decimal);
                }
            }
            if let Some(clock) = reserve_clock {
                value["reserve_restart"] = json!(ReserveRestart {
                    clock, lung: lung_out.end_state, liver: liver_out.end_state,
                });
            }
            if let Some(clock) = local_clock {
                if value.get("continuation").is_none() {
                    value["continuation"] = json!(OrganMemory::default());
                }
                value["continuation"]["exchange_clock"] = json!(clock);
            }
            obj.insert("life_checkpoint".into(), value);
        }
    }
    if let Some((ref slices, ref ser)) = resolved_env {
        if let Some(obj) = out_val.as_object_mut() {
            obj.insert(
                "environment_exposure".into(),
                json!({
                    "single_owner": true,
                    "observation_time_pm25_ug_m3": round3(ser.raw_at_day(req.horizon_days)),
                    "duration_weighted_mean_pm25_ug_m3": round3(ser.mean_over_interval(0.0, req.horizon_days)),
                    "slice_count": slices.len(),
                    "slices": slices,
                }),
            );
        }
    }
    // Serialize the pre-PK commit, or the Stage 0 passive/fixture view.
    // Never spend the host's physiological fluxes again.
    // Terminal re-solves start from the original checkpoint, too.
    let bus_prior = req
        .checkpoint
        .as_ref()
        .and_then(|cp| cp.conservation_bus.as_deref());
    if let Some(course) = explicit_bleed.filter(|_| !active_bleed) {
        if let Some(cp) = out_val.get_mut("life_checkpoint") {
            cp["pending_haemorrhage"] = json!(course);
        }
    }
    let nutrition_snapshot = live.map(|b| b.snapshot);
    let immune_restart = innate.map(|c| c.save(male, elapsed_us));
    if let Some(c) = innate {
        out_val["basal_immune"] = c.at(elapsed_us).report();
        if committed.is_none() {
            if let Some(cp) = out_val.get_mut("life_checkpoint") {
                cp["basal_immune"] = json!(immune_restart);
            }
        }
    }
    if let Some((bus, mut saved, _)) = committed {
        saved.basal_immune = immune_restart;
        if let (Some(day), Some(pair)) = (daily_gut, saved.epithelium.as_deref()) {
            let ep = crate::basal_immune_axis::Epithelium::decode(&pair[1])?;
            let (integrity, lps) = ep.output(day.colon_reference, elapsed_us);
            out_val["gut_liver_axis"]["colon_barrier_integrity"] = json!(round4(integrity));
            out_val["gut_liver_axis"]["portal_lps_endotoxin_fold"] = json!(lps);
            if ep.state != crate::basal_immune_axis::State::REST {
                out_val["basal_immune"] = ep.state.report();
            }
        }
        out_val["cellular_bioenergetics"] = bus.bio.0.telemetry(bus.bio.1);
        if let Some(cp) = out_val.get_mut("life_checkpoint") {
            if req.trauma.penetrating.is_some() && !trauma_out.loss_intervals.is_empty() {
                cp["external_loss_protocol"] = json!(req.trauma.penetrating);
                cp["external_loss_origin_us"] = json!(req.checkpoint.as_ref()
                    .and_then(|c|c.external_loss_origin_us).unwrap_or(start_us));
            }
            cp["stage1"] = serde_json::to_value(&saved).map_err(|e| e.to_string())?;
        }
        #[path = "living_body/shock_limit.rs"]
        mod shock_limit;
        let mut report = serde_json::to_value(bus).map_err(|e| e.to_string())?;
        if !bus.duct_only && !bus.acid_only {
            let x = bus.snapshot.stocks;
            let v = bus.snapshot.derived;
            let a = x.stores(bus.snapshot.subject);
            let [diet, urine, spill, fat] = bus.nitrogen.sums;
            let formed = urine + x.urea_tbw_delta_mmol;
            // Net TG storage includes new lipid made from non-lipid substrate.
            let lipolysis = fat + bus.nitrogen.calorimetry.map_or(0., |v| v.dnl_kg)
                - x.adipose_tg_delta_kg;
            let adapted = crate::endocrine_axes::starvation_thyroid_readout(endo_state.d1_starv, sepsis_sev).2;
            let derived = &mut report["snapshot"]["derived"];
            derived["body_mass_kg"] = json!(v.body_mass_kg);
            derived["effective_tonicity_mosm_kg"] = json!(v.effective_tonicity_mosm_kg);
            derived["serum_urea_mmol_l"] = json!(v.serum_urea_mmol_l);
            derived["bun_mg_dl"] = json!(v.bun_mg_dl);
            report["body_composition"] = json!({
                "body_mass_kg":a.mass, "adipose_tg_kg":a.fat, "muscle_protein_kg":a.protein,
                "cum_diet_tg_kg":fat - bus.nitrogen.calorimetry.map_or(0., |v|v.returned_tg_kg),
                "cum_lipolysis_kg":lipolysis,
                "cum_glycerol_c6_mmol":lipolysis / (6. * crate::conservation_bus::KG_PER_NEFA),
                "bmr_scale":a.bmr_ratio * adapted, "adaptive_bmr_factor":adapted,
                "fixed_solids_kg":a.fixed, "water_kg":a.tbw, "composition_bmr_ratio":a.bmr_ratio,
                "glycogen_kg":0.00016214*(x.liver_glycogen_mmol+x.muscle_glycogen_mmol),
                "packed_cells_kg":1.09*x.rbc_volume_l
            });
            report["nitrogen_balance"] = json!({
                "amino_acid_ecf_mmol":a.aa, "amino_acid_mmol_l":a.aa/x.ecf_l(),
                "urea_tbw_mmol":a.urea, "serum_urea_mmol_l":v.serum_urea_mmol_l,
                "bun_mg_dl":v.bun_mg_dl, "cum_diet_n_mmol":diet,
                "tracked_us":bus.nitrogen.elapsed_us, "cum_formed_urea_mmol":formed,
                "cum_deaminated_n_mmol":2.*formed+spill,
                "cum_urine_urea_mmol":urine, "cum_bypass_n_mmol":spill,
                "interval_urine_urea_mmol":-bus.audit.boundary.urea_mmol,
                "max_n_residual_mmol":bus.audit.max_n_residual_mmol,
                "max_c6_residual_mmol":bus.audit.max_c6_residual_mmol
            });
        }
        if !bus.acid_only && !bus.duct_only {
            report["mineral_course"] = saved.mineral_totals();
        }
        if req.report_renal_interval && (bus.renal_interval_us > 0 || (!bus.duct_only && !bus.acid_only)) {
            let mut receipt = if let Some(amounts) = bus.renal_amounts {
                let mut item = serde_json::to_value(amounts).map_err(|e| e.to_string())?;
                item["status"] = json!("complete");
                item["scope"] = json!("Gross modeled urinary amounts during shared kidney transport. Maintenance inputs and colonic potassium loss are separate. Chloride in the compartment audit also reflects intracellular redistribution. Shared urea is in nitrogen_balance. Total urinary osmolality is unavailable.");
                item
            } else {
                json!({"status":"water_only","scope":"The long-course solver integrates urine volume without a matching solute integral."})
            };
            receipt["elapsed_us"] = json!(bus.renal_interval_us);
            receipt["water_ml"] = json!(bus.urine_ml);
            out_val["renal_interval"] = receipt;
        }
        if let Some(info) = saved.fluid_report(&bus, req.checkpoint.as_ref().and_then(|cp| cp.stage1.as_deref())) {
            report["fluid_closure"] = info;
        }
        if let Some(mode) = req.conservation_bus.and_then(|q|q.maintenance_intake) {
            report["maintenance_intake"] = json!(mode);
            report["maintenance_scope"] = json!("Only the shared kidney's background water and dietary Na, K and Cl inputs are controlled. Other exchanges, scheduled drinks, food and independent local assays have their own inputs.");
        }
        if let Some(entry) = saved.circulation_start_us() {
            if let Some(trace) = &drink {
                let from = start_us.max(entry);
                let through = start_us + dt_us;
                let a = trace.receipt(from, through);
                let prior = trace.receipt(0, entry);
                report["thermal_transfer"] = json!({
                    "from_us":from, "through_us":through,
                    "water_ml":a.water_ml, "sodium_mmol":a.sodium_mmol,
                    "potassium_mmol":a.potassium_mmol, "chloride_mmol":a.sodium_mmol,
                    "prior_local_water_ml":prior.water_ml, "prior_local_sodium_mmol":prior.sodium_mmol,
                    "prior_local_potassium_mmol":prior.potassium_mmol,
                    "shared_urine_ml":bus.urine_ml,
                    "water_response":if heat_order.adh_effector_enabled {
                        "Experimental dilution from shared extracellular expansion, sodium and osmolality. The increment is bounded by prior oral water delivery after allowing for sodium and potassium. No gut anticipation or measured urine osmolality."
                    } else { "Scheduled dilution disabled. Background renal response retained." },
                    "other_net_water_ml":bus.audit.boundary.water_l * 1000. + bus.urine_ml - a.water_ml,
                    "other_net_scope":"Net water boundary excluding scheduled absorption and urine. Includes changing maintenance intake and any other external sources or losses.",
                    "urine_owner":"conservation_bus",
                    "thermal_urine_scope":"physical_exchange.urine_ml is the cumulative local assay. It is excluded from the shared fluid balance.",
                    "scope":"Scheduled gut absorption uses the initial thermal context. Only delivery during full circulation enters shared stocks. Earlier delivery, local urine and sweat stay in the thermal model."
                });
            } else if heat.first_drink_us().is_some_and(|t| heat.elapsed_min * 60e6 > t as f64) {
                report["thermal_transfer"] = json!({
                    "status":"separate_window_or_missing_history",
                    "scope":"No synchronized absorption history is available. This local drink does not enter shared stocks."
                });
            }
        }
        // A structural scar is not a measurement of synthetic reserve.
        // Declare the missing coupling at the point where an unwary reader
        // might mistake a reference stock for a patient measurement.
        if liver_scar > 0. || apap.dose > 0. {
            report["liver_scope"] = json!({
                "chronic_scar_fraction":liver_scar,
                "host_albumin_g_dl":closed_loop.albumin_g_dl,
                "catalog_clearance_scale":closed_loop.cl_hepatic_scale,
                "synthetic_reserve_from_structural_scar":false,
                "scope":"The ledger models explicit functional liver inputs and acute injury. Chronic structural disease affects the host and clotting estimates. It does not supply a measured reserve, albumin stock or hepatic feedback to the ledger."
            });
        }
        if let Some(limit) = shock_limit::assess(&bus, &saved) {
            report["model_limit"] = limit;
        }
        // A committed acid-only trajectory has a ledger too. Saving a
        // checkpoint must not select which observations are visible.
        if bus.acid_only && loops::requests_ledger(req) {
            report["probe"] = json!(false);
        }
        out_val["conservation_bus"] = report;
    } else if bus_prior.is_some() || loops::requests_ledger(req) {
        let (summary, saved) = crate::conservation_bus::run(
            subject,
            offset_us,
            dt_us,
            req.conservation_bus.as_ref(),
            bus_prior,
        )?;
        if let Some(cp) = out_val.get_mut("life_checkpoint") {
            cp["conservation_bus"] = serde_json::to_value(saved).map_err(|e| e.to_string())?;
            if req.conservation_bus.is_some_and(|q| q.cardiorenal.injury_severity > 0.) {
                cp["pending_renal_origin_us"] = json!(req.checkpoint.as_ref()
                    .and_then(|c| c.pending_renal_origin_us).unwrap_or(start_us));
            }
        }
        // Passive views may only extend their own optional ledger.
        // There is no active cellular owner or checkpoint on this path.
        let mut view = serde_json::to_value(&summary).map_err(|e| e.to_string())?;
        if !summary.probe {
            use crate::molecular::bioenergetics::{BioInput, MitoState};
            view["cellular_bioenergetics"] = MitoState::REST_LIVE.telemetry(
                BioInput::from_bus(&summary.snapshot.stocks, 0., 0., 0.));
        }
        out_val["conservation_bus"] = view;
    }
    if req.report_renal_interval && out_val.get("renal_interval").is_none() {
        out_val["renal_interval"] = json!({"status":"no_shared_renal_interval"});
    }
    if let Some(clock)=routine {
        clock.attach(interval.end_us(),subject,&mut out_val);
        if let Some(day) = intake {
            day.attach(&clock,&nutrition_snapshot.ok_or("missing daily circulation")?,&mut out_val)?;
        }
    }
    out_val["circadian_endocrine"] = circ_mod.to_json(
        endocrine_out.bmr_fold,
        endocrine_out.free_t3_pmol_l,
        endocrine_out.tsh_miu_l,
    );
    // The micro profile and catalog must price clearance on the same
    // filtration window. The report itself still owns the endpoint sample.
    Ok((out_val, steady_pk, pk_window))
}

// Re-evaluate a shorter interval when the competing-risk draw stops the
// clock. All host solvers, clonal growth, tissue tiles and the checkpoint
// then describe the same instant. Never use the requested end-state as a
// substitute for the state on the day of death.
fn solve_interval(
    fields: &mut wire::Fields,
    eng: &ResearchEngine,
    req: &LivingBodyRequest,
    subject: &str,
) -> Result<Value, String> {
    let (events, strokes) = validate_request(req)?;
    let (catalog, ids) = build_forwarded_drug_lists(&req.drugs, req.observation_day());
    let active: Vec<&str> = ids.iter().map(String::as_str).collect();
    fields.clear();
    Ok(run_single_subject_with_closed_loop(
        fields,
        eng, req, &events, &strokes, subject, &catalog, &active,
    )?.0)
}

fn is_terminal(req: &LivingBodyRequest) -> bool {
    req.checkpoint.as_ref().and_then(|c| c.life_course_state.as_ref()).is_some_and(|lc| !lc.alive)
}

fn step_subject(
    fields: &mut wire::Fields,
    eng: &ResearchEngine,
    req: &LivingBodyRequest,
    subject: &str,
    raw: &str,
) -> Result<Value, String> {
    if is_terminal(req) {
        let cp = req.checkpoint.as_ref().unwrap();
        cp.validate_with_cortical(subject, req.inherited_cortical)?;
        if let Some(history) = cp.ms_event_history {
            history.validate(req.interval().start_us, cp.stochastic_seed.is_some())?;
        }
        // A pre-split terminal checkpoint can contain the daily risk heart
        // instead of the coupled LV. Never project this heart. Only the
        // embedded source interval can substantiate both stocks below.
        let legacy_risk = cp.continuation.as_ref()
            .filter(|m| cp.terminal_request.is_some() && cp.schema_version == 2
                && cp.stochastic_seed.is_some() && m.risk_heart.is_none())
            .and_then(|m| m.heart)
            .filter(|h| mi_history::valid_heart(h) && h.total_scar_fraction() != cp.lv_floor());
        if legacy_risk.is_none() {
            cp.validate_heart_history()?;
        }
        // Replay only the terminal interval, not the continuation. Store
        // its input rather than trusting externally supplied clinical results.
        let mut terminal = if let Some(saved) = &cp.terminal_request {
            let rehydrated = rehydrate_terminal_genetics(saved, raw, cp.genetics_digest.is_some())?;
            let mut prior: LivingBodyRequest = serde_json::from_str(&rehydrated)
                .map_err(|e| format!("invalid terminal request: {e}"))?;
            if (prior.subject != subject && prior.subject != "both") || is_terminal(&prior) {
                return Err("invalid terminal subject or recursive checkpoint".into());
            }
            let day = cp.life_course_state.as_ref().and_then(|c| c.death_day)
                .ok_or("missing terminal date")?;
            restore_protocols(&mut prior, &rehydrated)?;
            let _ = translate_profile(&mut prior, &rehydrated)?;
            normalize_request(&mut prior)?;
            prior.subject = subject.to_owned();
            prior.horizon_days = day - prior.elapsed_at_start();
            prior.elapsed_seconds = prior.elapsed_seconds.map(|_| prior.horizon_days * 86_400.0);
            let until = prior.observation_day();
            prior.drugs.retain(|d| d.start_day < until);
            prior
        } else {
            // Legacy dead saves have no terminal input. Recover the exact
            // saved stocks at zero elapsed time without adding any exposure.
            let mut legacy: LivingBodyRequest = serde_json::from_value(json!({
                "subject": subject, "horizon_days": 0.0, "ageing_senescence": { "enabled": true }
            })).map_err(|e| e.to_string())?;
            legacy.checkpoint = Some(cp.clone());
            legacy
        };
        normalize_request(&mut terminal)?;
        let mut frozen = solve_interval(fields, eng, &terminal, subject)?;
        let death = cp.life_course_state.as_ref().unwrap().death_day;
        if frozen["stochastic_biology"]["life_course"]["alive"] != false
            || frozen["stochastic_biology"]["life_course"]["death_day"].as_f64() != death
        {
            return Err("terminal replay disagrees with checkpoint".into());
        }
        if let Some(saved) = &cp.terminal_request {
            if let Some(risk) = legacy_risk {
                let replay = &frozen["life_checkpoint"];
                let scar = replay["irreversible_state"]["lv_scar_fraction"].as_f64()
                    .ok_or("missing terminal LV scar")?;
                let stored = cp.irreversible_state.lv_scar_fraction;
                let agrees = stored == scar || (!cp.exact_stocks.contains_key("/lv_floor")
                    && serde_json::from_str::<f64>(&scar.to_string()).ok() == Some(stored));
                if !agrees || replay["continuation"]["risk_heart"] != json!(risk)
                    || replay["stochastic_seed"].as_u64() != cp.stochastic_seed
                    || replay["lived_days"].as_f64() != Some(cp.lived_days)
                {
                    return Err("terminal replay disagrees with legacy LV history".into());
                }
            }
            // Reconstitute all terminal floats from the source interval. A
            // second parse of rounded JSON numbers loses up to one ULP.
            frozen["life_checkpoint"]["terminal_request"] = json!(saved);
        } else {
            let input: Value = serde_json::from_str(raw).map_err(|e| e.to_string())?;
            frozen["life_checkpoint"] = input["checkpoint"].clone();
        }
        return Ok(frozen);
    }

    let mut result = solve_interval(fields, eng, req, subject)?;
    let Some(day) = result["stochastic_biology"]["life_course"]["death_day"].as_f64() else {
        return Ok(result);
    };
    let duration = (day - req.elapsed_at_start()).clamp(0.0, req.horizon_days);
    if duration < req.horizon_days {
        let mut stop = req.clone();
        stop.horizon_days = duration;
        stop.elapsed_seconds = req.elapsed_seconds.map(|_| duration * 86_400.0);
        let until = stop.observation_day();
        stop.drugs.retain(|d| d.start_day < until);
        result = solve_interval(fields, eng, &stop, subject)?;
        if result["stochastic_biology"]["life_course"]["death_day"].as_f64() != Some(day) {
            return Err("non-causal life-course death on terminal replay".into());
        }
    }
    if result["life_checkpoint"].is_object() {
        result["life_checkpoint"]["terminal_request"] = json!(sanitize_terminal_request(raw)?);
    }
    Ok(result)
}

/// Table 1 strict mutual exclusion shared across BOTH `living_body_step` and `living_body_cohort`:
/// reject explicit manual `exposures.pm25_ug_m3` when `environment_exposure` is in `residence` mode.
pub(crate) fn check_pm25_residence_conflict(
    req: &LivingBodyRequest,
    raw_val: &Value,
) -> Result<(), String> {
    if let Some(ref cfg) = req.environment_exposure {
        if matches!(cfg.mode, environment_exposure::ExposureMode::Residence { .. }) {
            if raw_val
                .get("exposures")
                .and_then(|e| e.get("pm25_ug_m3"))
                .is_some_and(|v| !v.is_null())
            {
                return Err(
                    "conflicting manual exposures.pm25_ug_m3 and residence environment_exposure: supply only one"
                        .into(),
                );
            }
        }
    }
    Ok(())
}

// Persist only typed challenge configuration. The iron and TG stocks live in
// their original owners. The excretion and biliary observation windows are
// local protocols, replayed once per observation, never cumulative doses.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SpineRestart {
    subject: String,
    inputs: String,
    tracer_us: u64,
    #[serde(default, skip_serializing_if = "is_zero_us")]
    meal_us: u64,
    #[serde(default, skip_serializing_if = "gi_transit::MotorHistory::empty")]
    meal_glp1: gi_transit::MotorHistory,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    humoral_origin_us: Option<u64>,
    #[serde(default)]
    recovery_us: u64,
    tracer_host: Option<String>,
    checksum: String,
}

fn is_zero_us(us: &u64) -> bool { *us == 0 }

const SYSTEM_INPUTS: &[&str] = &[
    "bmi", "weight_kg", "height_cm", "bsa_m2",
    "cardiovascular", "iron_v2", "iron_heme", "bone_mineral", "excretion",
    "lipid_v2", "lymphatics", "endocrine_axes", "biliary_and_hepatic_detox",
    "extended_pk", "reserve_v2", "coagulation", "humoral_immune", "autonomic",
    "systemic_homeostasis_t2", "gi_transit", "tumour_spatial", "microbiome_exchange",
    "systemic_clinical", "conservation_bus",
];

fn valid_genetics_digest(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

fn canonical_f64_bits(x: f64) -> u64 {
    if x == 0.0 { 0.0_f64.to_bits() } else { x.to_bits() }
}

fn collect_pgx_tokens(
    pgx: &pk_barrier::PharmacogenomicsInput,
    tokens: &mut Vec<String>,
) -> Result<(), String> {
    let d = pk_barrier::PharmacogenomicsInput::default();
    // Use the same parsers as the PK solver. RM and UM share an activity
    // multiplier but are distinct reported CYP2C19 phenotypes.
    let (cyp2c19, _, _) = pgx.cyp2c19_resolved()?;
    let met = pgx.metoprolol_scale()?;
    if met != pgx.cyp2d6_scale()? {
        tokens.push(format!("pgx:metoprolol_2d6={:016x}", canonical_f64_bits(met)));
    }
    if cyp2c19 != "NM" {
        tokens.push(format!("pgx:cyp2c19={cyp2c19}"));
    }
    for (name, val, def) in [
        ("cyp2d6", pgx.cyp2d6_scale()?, d.cyp2d6_scale()?),
        ("cyp2c9", pgx.cyp2c9_scale()?, d.cyp2c9_scale()?),
        ("vkorc1", pgx.vkorc1_ic50_mult()?, d.vkorc1_ic50_mult()?),
        ("cyp3a4", pgx.cyp3a4_activity, d.cyp3a4_activity),
        ("slco1b1", pgx.slco1b1_activity, d.slco1b1_activity),
        ("cyp1a2", pgx.cyp1a2_activity, d.cyp1a2_activity),
        ("cyp3a5", pgx.adult.cyp3a5, d.adult.cyp3a5),
        ("vit_k", pgx.adult.vit_k, d.adult.vit_k),
        ("nat2", pgx.adult.nat2, d.adult.nat2),
        ("cyp2b6", pgx.adult.cyp2b6, d.adult.cyp2b6),
        ("dpd", pgx.adult.dpd, d.adult.dpd),
        ("tpmt", pgx.adult.tpmt, d.adult.tpmt),
        ("nudt15", pgx.adult.nudt15, d.adult.nudt15),
    ] {
        if val.is_finite() && canonical_f64_bits(val) != canonical_f64_bits(def) {
            tokens.push(format!("pgx:{name}={:016x}", canonical_f64_bits(val)));
        }
    }
    Ok(())
}

fn compute_genetics_digest(
    subject: &str,
    req: &LivingBodyRequest,
    extra_profile_tokens: &[String],
) -> Result<Option<String>, String> {
    let mut tokens = Vec::new();
    collect_pgx_tokens(&req.pharmacogenomics, &mut tokens)?;
    let (ugt, _, _) = biliary_and_hepatic_detox::parse_ugt1a1_diplotype(
        &req.biliary_and_hepatic_detox.ugt1a1_diplotype)?;
    if ugt != 1.0 {
        tokens.push(format!("ugt1a1:{:016x}", ugt.to_bits()));
    }
    tokens.extend(extra_profile_tokens.iter().cloned());
    tokens.extend(req.bound_genetics.iter().cloned());
    if tokens.is_empty() {
        return Ok(None);
    }
    tokens.sort();
    tokens.dedup();
    let preimage = json!(["genetics_v1", subject, tokens]).to_string();
    Ok(Some(crate::sha256::sha256_hex(preimage.as_bytes())))
}

fn cortical_route_token(c: crate::genetic_profile::CorticalThreshold) -> String {
    format!("gp:cortical_threshold={}:{:016x}", c.gene, c.multiplier.to_bits())
}

fn ix_route_token(ix: crate::genetic_profile::InheritedIx) -> String {
    format!("gp:factor_ix_baseline_input={:016x}", ix.activity_pct.to_bits())
}

fn qtc_route_token(gene: &str) -> String {
    format!("gp:qtc_baseline_input={gene}")
}

// Called only after exact identity verification failed. These comparisons
// classify an error, never authorize restoration. Keep every non-route token
// (including the canonical channel call and all PGx/biliary inputs) intact.
fn genetics_mismatch(
    req: &LivingBodyRequest,
    subject: &str,
    extra: &[String],
    saved: &str,
) -> String {
    let matches_saved = |tokens: &[String]| {
        compute_genetics_digest(subject, req, tokens).ok().flatten().as_deref() == Some(saved)
    };
    if let Some(c) = req.inherited_cortical {
        let route = cortical_route_token(c);
        let untagged: Vec<_> = extra.iter().filter(|t| **t != route).cloned().collect();
        if matches_saved(&untagged) {
            return "checkpoint inherited genetics mismatch [CORTICAL_ROUTE_UNVERIFIED]: saved profile lacks the long-bone threshold binding. Resume with the original build and unchanged profile, or start a fresh episode.".into();
        }
    }
    if let Some(ix) = req.coagulation.inherited_ix {
        let route = ix_route_token(ix);
        let untagged: Vec<_> = extra.iter().filter(|t| **t != route).cloned().collect();
        if matches_saved(&untagged) {
            return "checkpoint inherited genetics mismatch [IX_ROUTE_UNVERIFIED]: this save does not bind baseline factor IX activity. Resume with its original build and unchanged profile, or start a fresh episode without a checkpoint.".into();
        }
    }
    if let Some(qt) = req.inherited_qtc {
        let route = qtc_route_token(qt.gene);
        let untagged: Vec<_> = extra.iter().filter(|t| **t != route).cloned().collect();
        if matches_saved(&untagged) {
            return "checkpoint inherited genetics mismatch [QT_ROUTE_UNVERIFIED]: the saved digest cannot distinguish an older explicit long-QT call from an annotation-only alias. Automatic migration is unsafe. Keep the original save and resume with its original build and unchanged profile, or start a fresh episode without a checkpoint.".into();
        }
    } else if let Some(profile) = &req.genetic_profile {
        for gene in ["KCNQ1", "KCNH2", "SCN5A"] {
            if !profile.inherited_calls.iter().any(|c| c.gene.trim().eq_ignore_ascii_case(gene)) {
                continue;
            }
            let mut tagged = extra.to_vec();
            tagged.push(qtc_route_token(gene));
            if matches_saved(&tagged) {
                return "checkpoint inherited genetics mismatch [QT_ROUTE_MISMATCH]: the saved digest binds an active QTc baseline but this profile does not. Re-supply the original explicit long-QT call and complete profile without alias substitutions, or start a fresh episode without a checkpoint.".into();
            }
        }
    }
    "checkpoint inherited genetics mismatch: re-supply the matching inherited genotype or start a fresh episode".into()
}

fn verify_checkpoint_genetics(
    req: &LivingBodyRequest,
    subject: &str,
    current: Option<&str>,
    extra: &[String],
) -> Result<(), String> {
    let Some(cp) = req.checkpoint.as_ref() else {
        return Ok(());
    };
    if let Some(ref saved) = cp.genetics_digest {
        if !valid_genetics_digest(saved) {
            return Err("invalid checkpoint genetics_digest".into());
        }
    }
    if cp.saved.subject != subject {
        return Ok(());
    }
    // Older protocol saves may still contain explicit G3 or biliary inputs.
    // Resolve the *saved* form independently so a replacement cannot authorise itself.
    let mut legacy = None;
    if cp.genetics_digest.is_none() {
        if let Some(spine) = &cp.spine {
            if spine.inputs.contains("experimental_g3") || spine.inputs.contains("ugt1a1_diplotype") {
                if spine.subject != subject || spine.digest() != spine.checksum {
                    return Err("invalid integrated checkpoint or subject".into());
                }
                let data: Value = serde_json::from_str(&spine.inputs).map_err(|e| e.to_string())?;
                let mut original = json!({"subject":subject});
                if !data["experimental_g3"].is_null() {
                    original["experimental_g3"] = data["experimental_g3"].clone();
                }
                if let Some(ugt) = data["biliary_and_hepatic_detox"].get("ugt1a1_diplotype") {
                    original["biliary_and_hepatic_detox"] = json!({"ugt1a1_diplotype":ugt});
                }
                let mut request: LivingBodyRequest = serde_json::from_value(original).map_err(|e| e.to_string())?;
                normalize_request(&mut request)?;
                legacy = compute_genetics_digest(subject, &request, &[])?;
            }
        }
    }
    match (cp.genetics_digest.as_deref().or(legacy.as_deref()), current) {
        (None, None) => Ok(()),
        (Some(saved), Some(now)) if saved == now => Ok(()),
        (Some(_), None) => Err(
            "checkpoint inherited genetics omitted: re-supply the matching inherited genotype or start a fresh episode"
                .into(),
        ),
        (Some(saved), Some(_)) => Err(genetics_mismatch(req, subject, extra, saved)),
        (None, Some(_)) => Err(
            "checkpoint inherited genetics mismatch: cannot introduce inherited genotype onto a non-genetic checkpoint; start a fresh episode"
                .into(),
        ),
    }
}

fn sanitize_terminal_request(raw: &str) -> Result<String, String> {
    let mut val: Value = serde_json::from_str(raw).map_err(|e| e.to_string())?;
    let Some(obj) = val.as_object_mut() else {
        return Ok(raw.to_owned());
    };
    let mut stripped = obj.remove("genetic_profile").is_some();
    // Challenge settings belong to the original interval. Only the profile
    // is recovered from the caller during a frozen terminal observation.
    if let Some(challenge) = obj.get_mut("experimental_g3").and_then(Value::as_object_mut) {
        stripped |= challenge.remove("profile").is_some();
    }
    stripped |= obj.remove("pharmacogenomics").is_some();
    if let Some(biliary) = obj
        .get_mut("biliary_and_hepatic_detox")
        .and_then(Value::as_object_mut)
    {
        stripped |= biliary.remove("ugt1a1_diplotype").is_some();
    }
    if stripped {
        serde_json::to_string(&val).map_err(|e| e.to_string())
    } else {
        Ok(raw.to_owned())
    }
}

fn rehydrate_terminal_genetics(
    saved: &str,
    current_raw: &str,
    has_genetics: bool,
) -> Result<String, String> {
    if !has_genetics && !saved.contains("experimental_g3") {
        return Ok(saved.to_owned());
    }
    let mut prior: Value = serde_json::from_str(saved).map_err(|e| e.to_string())?;
    let current: Value = serde_json::from_str(current_raw).map_err(|e| e.to_string())?;
    let Some(prior_obj) = prior.as_object_mut() else {
        return Ok(saved.to_owned());
    };
    let Some(cur_obj) = current.as_object() else {
        return Ok(saved.to_owned());
    };
    if let Some(gp) = cur_obj.get("genetic_profile").filter(|v| !v.is_null()) {
        prior_obj.remove("pharmacogenomics");
        prior_obj.insert("genetic_profile".into(), gp.clone());
    } else if let Some(pgx) = cur_obj.get("pharmacogenomics").filter(|v| !v.is_null()) {
        prior_obj.remove("genetic_profile");
        prior_obj.insert("pharmacogenomics".into(), pgx.clone());
    }
    if let Some(challenge) = prior_obj.get_mut("experimental_g3").and_then(Value::as_object_mut) {
        if let Some(profile) = cur_obj.get("experimental_g3").and_then(|g| g.get("profile")) {
            challenge.insert("profile".into(), profile.clone());
        } else if !challenge.contains_key("profile") {
            return Err("saved terminal challenge requires its original genetic profile".into());
        }
    }
    if prior_obj.get("genetic_profile").map_or(true, Value::is_null) {
        if let Some(ugt) = cur_obj
            .get("biliary_and_hepatic_detox")
            .and_then(|b| b.get("ugt1a1_diplotype"))
            .filter(|v| v.as_str().is_some_and(|s| !s.is_empty()))
        {
            let biliary = prior_obj
                .entry("biliary_and_hepatic_detox")
                .or_insert_with(|| json!({}));
            if let Some(b_obj) = biliary.as_object_mut() {
                b_obj.entry("ugt1a1_diplotype").or_insert_with(|| ugt.clone());
            }
        }
    }
    serde_json::to_string(&prior).map_err(|e| e.to_string())
}

fn meal_motor(req: &LivingBodyRequest, start_us: u64) -> Result<gi_transit::MotorHistory, String> {
    if !req.gi_transit.is_engaged() || req.gi_transit.elapsed_minutes.is_some() {
        return Ok(Default::default());
    }
    let prev = req.checkpoint.as_ref().and_then(|c| c.spine.as_ref());
    let offset = prev.map_or(0, |p| p.meal_us);
    let origin = start_us.checked_sub(offset).ok_or("meal clock predates subject")?;
    let history = prev.map(|p| p.meal_glp1.clone()).unwrap_or_default();
    history.resume(origin, offset, req.drugs.iter().find(|d| d.id == "semaglutide"))
}

impl SpineRestart {
    fn digest(&self) -> String {
        let mut key = format!("v1|{}|{}|{}|{}",self.subject,self.tracer_us,self.tracer_host.as_deref().unwrap_or(""),self.inputs);
        if self.meal_us != 0 {
            key.push_str(&format!("|meal:{}", self.meal_us));
        }
        if !self.meal_glp1.empty() {
            key.push_str(&format!("|glp:{:?}", self.meal_glp1));
        }
        if let Some(us) = self.humoral_origin_us {
            key.push_str(&format!("|humoral:{us}"));
        }
        if self.recovery_us != 0 {
            key.push_str(&format!("|recovery:{}", self.recovery_us));
        }
        crate::sha256::sha256_hex(key.as_bytes())
    }

    fn tracer_days(&self, days: f64) -> Result<f64,String> {
        let us = self.tracer_us.checked_add((days * 86_400_000_000.).round_ties_even() as u64)
            .ok_or("invalid tracer clock")?;
        Ok(us as f64 / 86_400_000_000.)
    }

    fn inherit(&self, subject: &str, raw: &mut Value) -> Result<(),String> {
        if self.subject != subject || self.digest() != self.checksum || self.tracer_us > 90*86_400_000_000 {
            return Err("invalid integrated checkpoint or subject".into());
        }
        let mut saved: serde_json::Map<String,Value> =
            serde_json::from_str(&self.inputs).map_err(|e| e.to_string())?;
        let obj = raw.as_object_mut().ok_or("expected living body object")?;
        // Read legacy raw protocols once. New checkpoints only receive the
        // functional consistency check, never the original calls.
        if let Some(g3) = saved.remove("experimental_g3") {
            obj.entry("experimental_g3").or_insert(g3);
        }
        if let Some(h) = saved.remove("metabolic_origin_hour") {
            let neuro = obj.entry("neuro").or_insert_with(||json!({})).as_object_mut()
                .ok_or("expected neuro object")?;
            if self.meal_us > 0 && neuro.get("circadian_hour").is_some_and(|v| v.as_f64()!=h.as_f64()) {
                return Err("cannot shift clock origin during a meal".into());
            }
            neuro.entry("circadian_hour").or_insert(h);
        }
        for name in SYSTEM_INPUTS {
            if let Some(mut v) = saved.remove(*name) {
                // A dated stop belongs to the old prescription. A new course
                // starting after it must not inherit it. Explicit stops and
                // replays of the original prescription remain unchanged.
                if *name == "coagulation" && !obj.contains_key(*name) {
                    if let Some(stop) = v["vk_inhibition_stop_h"].as_f64() {
                        let new_course = obj.get("drugs").and_then(Value::as_array)
                            .into_iter().flatten().any(|drug| drug["id"] == "warfarin"
                                && drug["dose_scale"].as_f64().unwrap_or(1.) > 0.
                                && drug["start_day"].as_f64().is_some_and(|d| d * 24. > stop));
                        if new_course {
                            if let Some(fields) = v.as_object_mut() {
                                fields.remove("vk_inhibition_stop_h");
                            }
                        }
                    }
                }
                // Keep the recovery protocol fixed. Replacing the dated
                // inputs and replaying from day zero would rewrite the past.
                if *name == "iron_heme" && self.recovery_us > 0
                    && obj.get(*name).is_some_and(|new| !new.is_null() && new != &v) {
                    return Err("changing a scheduled recovery study requires reset".into());
                }
                if *name == "gi_transit" && self.meal_us>0
                    && obj.get(*name).is_some_and(|new|new!=&v) {
                    return Err("changing the single-meal protocol requires a new window".into());
                }
                // A changed tracer starts a fresh protocol only after explicit reset.
                if *name == "extended_pk" && self.tracer_us > 0 &&
                    obj.get(*name).is_some_and(|new| !new.is_null() && new != &v) {
                    return Err("changing tracer during a fixed-host probe requires reset".into());
                }
                obj.entry(*name).or_insert(v);
            }
        }
        if !saved.is_empty() { return Err("unknown checkpoint protocol".into()); }
        Ok(())
    }

    fn attach(out: &mut Value, subject: &str, wire: &Value, req: &LivingBodyRequest) -> Result<(),String> {
        if !out["life_checkpoint"].is_object() { return Ok(()); }
        let mut selected = serde_json::Map::new();
        if wire["neuro"]["circadian_hour"].is_number() || out["gi_transit"]["active"] == true {
            selected.insert("metabolic_origin_hour".into(),
                wire["neuro"]["circadian_hour"].as_f64().map_or(json!(8.),|h|json!(h)));
        }
        for name in SYSTEM_INPUTS {
            if let Some(v) = wire.get(*name).filter(|x| !x.is_null()) {
                // Empty ledger observation is also inert in the restart
                // envelope of an already circulating nutrition plan.
                if *name == "conservation_bus" && v.as_object().is_some_and(|o| o.is_empty())
                    && out["life_checkpoint"]["daily_clock"]["clock"]["plan"].is_object()
                {
                    continue;
                }
                // Only active protocols carry the extra inputs. Preserve
                // legacy saves and synthetic mode switching exactly.
                let scheduled = *name == "conservation_bus"
                    && (v["liver_coag_brain"]["apap_dose_g"].as_f64().is_some_and(|dose| dose > 0.)
                        || out["life_checkpoint"]["pending_renal_origin_us"].is_number());
                if matches!(*name, "systemic_clinical"|"conservation_bus")
                    && !out["life_checkpoint"]["stage1"].is_object() && !scheduled { continue; }
                if matches!(*name,"reserve_v2"|"iron_v2"|"lipid_v2"|"extended_pk")
                    && (v == false || v["active"] == false) { continue; }
                let mut payload = v.clone();
                if *name == "systemic_homeostasis_t2" && req.interval().duration_us == 0
                    && out["life_checkpoint"]["continuation"]["exchange_clock"]["us"].is_number()
                    && payload["heat_loss"]["elapsed_min"].as_f64() == Some(0.)
                {
                    // A read of the current window has no duration to
                    // prescribe for the next, positive-length interval.
                    if let Some(h) = payload["heat_loss"].as_object_mut() { h.remove("elapsed_min"); }
                }
                if *name == "endocrine_axes" {
                    if let Some(fields) = payload.as_object_mut() { fields.remove("elapsed_us_at_start"); }
                }
                if *name == "biliary_and_hepatic_detox" {
                    if let Some(fields) = payload.as_object_mut() {
                        fields.remove("ugt1a1_diplotype");
                        if fields.is_empty() {
                            continue;
                        }
                    }
                }
                selected.insert((*name).into(),payload);
            }
        }
        let tracer_us = (out["extended_pk"]["sample_min"].as_f64().unwrap_or(0.)
            * 60_000_000.).round_ties_even() as u64;
        if selected.is_empty() && tracer_us == 0 { return Ok(()); }
        let mut cp = Self {
            inputs: serde_json::to_string(&selected).map_err(|e|e.to_string())?,
            subject: subject.into(), tracer_us, humoral_origin_us: req.humoral_origin_us(),
            meal_us: if out["gi_transit"]["active"] == true && wire["gi_transit"]["elapsed_minutes"].is_null() {
                out["gi_transit"]["exchange"]["window_us"].as_u64().ok_or("missing GI clock")?
            } else {0},
            meal_glp1: Default::default(),
            recovery_us: (out["iron_heme"]["recovery"]["elapsed_h"].as_f64().unwrap_or(0.)
                * 3_600_000_000.).round_ties_even() as u64,
            tracer_host:out["extended_pk"]["fixed_host_sha256"].as_str().map(str::to_owned),
            checksum: String::new(),
        };
        if cp.meal_us > 0 {
            let start_us = req.checkpoint.as_ref().and_then(|c| c.regional_brain.as_ref())
                .map_or_else(|| (req.elapsed_at_start()*86_400_000_000.).round() as u64, |c| c.elapsed_us);
            cp.meal_glp1 = meal_motor(req, start_us)?.through(cp.meal_us);
        }
        cp.checksum = cp.digest();
        out["life_checkpoint"]["spine"] = json!(cp);
        Ok(())
    }
}

// Normalize every entry path after checkpoint inheritance, including
// terminal playback and the micro-PK host.
fn restore_protocols(req: &mut LivingBodyRequest, raw: &str) -> Result<Option<Value>, String> {
    let restored = inherit_protocols(req, raw)?;
    configure_fluid(req, raw, restored.as_ref())?;
    Ok(restored)
}

fn configure_fluid(req: &mut LivingBodyRequest, raw: &str, wire: Option<&Value>) -> Result<(), String> {
    if let Some(bus) = req.conservation_bus.as_mut() {
        if let Some(cfg) = bus.fluid_closure {
            cfg.validate(bus.maintenance_intake)?;
            if cfg.enabled {
                let h = &mut req.systemic_homeostasis_t2.heat_loss;
                if bus.probe { return Err("fluid_closure cannot use the synthetic probe".into()); }
                if cfg.water_access == crate::conservation_bus::WaterAccess::Restricted
                    && (h.first_drink_us().is_some() || h.fluid_replacement_ml > 0.
                        || req.gi_transit.meal_water_ml > 0.) {
                    return Err("restricted fluid_closure forbids scheduled drinks".into());
                }
                if h.fluid_replacement_ml > 0. || req.gi_transit.meal_water_ml > 0. {
                    return Err("fluid_closure requires scheduled water in heat_loss.history".into());
                }
                if h.hypertonic_na_load_mmol > 0. || h.isotonic_volume_loss_ml > 0. || h.whole_blood_loss_ml > 0. {
                    return Err("fluid_closure cannot own a separate thermal volume assay".into());
                }
                if cfg.sweat_coupling {
                    let parsed;
                    let effective = if let Some(doc) = wire { doc } else {
                        parsed = serde_json::from_str::<Value>(raw).map_err(|e| e.to_string())?;
                        &parsed
                    };
                    if effective.pointer("/conservation_bus/fluid_closure/ambient_rh_01").is_some() {
                        if h.ambient_rh_01.is_some_and(|value| value != cfg.ambient_rh_01) {
                            return Err("conflicting air humidity inputs".into());
                        }
                        h.ambient_rh_01 = Some(cfg.ambient_rh_01);
                    }
                    let fields = &effective["systemic_homeostasis_t2"]["heat_loss"];
                    let na = fields.get("sweat_na_mmol_l").map(|_| h.sweat_na_mmol_l);
                    let k = fields.get("sweat_k_mmol_l").map_or(5., |_| h.sweat_k_mmol_l);
                    if fields.get("sweat_cl_mmol_l").is_some() {
                        return Err("fluid_closure sweat chloride follows Na + K".into());
                    }
                    h.shared_sweat = Some((na, k));
                }
                bus.maintenance_intake = Some(crate::conservation_bus::MaintenanceIntake::NoWaterOrSalts);
            }
        }
    }
    Ok(())
}

fn inherit_protocols(req: &mut LivingBodyRequest, raw: &str) -> Result<Option<Value>, String> {
    if is_terminal(req) { return Ok(None); }
    let explicit_window = |wire: &Value| wire.pointer("/systemic_homeostasis_t2/heat_loss/elapsed_min")
        .is_some_and(Value::is_number);
    // An explicitly requested day and an omitted duration both decode to
    // 1440. Inspect the effective excretion protocol after inheritance.
    let excretion_window = |wire: &Value| wire.pointer("/excretion/elapsed_min").is_some();
    if let Some(c) = req.checkpoint.as_ref().and_then(|x| x.spine.as_ref()) {
        let mut wire = serde_json::from_str(raw).map_err(|e|e.to_string())?;
        let explicit = explicit_window(&wire);
        let prescribed = wire.pointer("/excretion/initial_bladder_ml").is_some();
        c.inherit(&req.subject,&mut wire)?;
        *req = serde_json::from_value(wire.clone()).map_err(|e|e.to_string())?;
        req.prescribed_bladder_opening = prescribed;
        req.explicit_heat_window = explicit;
        req.explicit_excretion_window = excretion_window(&wire);
        Ok(Some(wire))
    } else if req.emit_checkpoint || req.checkpoint.is_some() {
        let wire = serde_json::from_str(raw).map_err(|e|e.to_string())?;
        req.explicit_heat_window = explicit_window(&wire);
        req.prescribed_bladder_opening = wire.pointer("/excretion/initial_bladder_ml").is_some();
        req.explicit_excretion_window = excretion_window(&wire);
        Ok(Some(wire))
    } else if req.excretion.is_urinary_engaged() && req.excretion.may_inherit_bladder_clock() {
        req.explicit_excretion_window = excretion_window(&serde_json::from_str(raw).map_err(|e|e.to_string())?);
        Ok(None)
    } else { Ok(None) }
}

/// Evaluate the unified living-body cellular remodeling state at `horizon_days` (0..=3650).
pub fn step_json(eng: &ResearchEngine, raw: &str) -> Result<Value, String> {
    step(eng, raw, &mut wire::Fields::default())
}

/// Serialize the high-volume output-only sections straight to the WASM
/// response. Native Value callers still consume exactly the same structs.
pub fn step_string(eng: &ResearchEngine, raw: &str) -> Result<String, String> {
    let mut fields = wire::Fields::direct();
    let body = step(eng, raw, &mut fields)?;
    fields.encode(&body)
}

// Both public projections must start from the same inherited protocol,
// daily clock, fluid owner and prescribed inputs before normalisation.
fn prepare_individual_request(
    raw: &str,
    endpoint: &str,
) -> Result<(LivingBodyRequest, Option<Value>, Vec<String>), String> {
    let mut req: LivingBodyRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid {endpoint} JSON: {e}"))?;
    reject_unclaimed_fields(&req)?;
    if req.environment_exposure.is_some() {
        let raw_val: Value = serde_json::from_str(raw).map_err(|e| e.to_string())?;
        check_pm25_residence_conflict(&req, &raw_val)?;
    }
    let wire = restore_protocols(&mut req, raw)?;
    daily::select_default(&mut req, raw, wire.as_ref())?;
    if daily::nutrition::default_fluid(&mut req)? {
        configure_fluid(&mut req, raw, wire.as_ref())?;
    }
    let heat = &req.systemic_homeostasis_t2.heat_loss;
    if heat.mechanical_power_w > 0. || heat.has_scheduled_work()
        || req.daily_life.as_ref().is_some_and(|q| q.active())
        || req.checkpoint.as_ref().is_some_and(|c| c.daily_clock.is_some())
    {
        let has_input = |v: &Value| v.pointer("/autonomic/vco2_stpd_l_min").is_some();
        req.prescribed_vco2 = match &wire {
            Some(v) => has_input(v),
            None => has_input(&serde_json::from_str(raw).map_err(|e|e.to_string())?),
        };
    }
    if (req.daily_life.as_ref().is_some_and(|q| q.active())
        || req.checkpoint.as_ref().is_some_and(|cp|cp.daily_clock.is_some()))
        && serde_json::from_str::<Value>(raw).map_err(|e|e.to_string())?["neuro"].get("circadian_hour").is_some() {
        return Err("daily_life owns clock phase, omit neuro.circadian_hour".into());
    }
    let extra_gp = translate_profile(&mut req, raw)?;
    normalize_request(&mut req)?;
    Ok((req, wire, extra_gp))
}

fn step(eng: &ResearchEngine, raw: &str, fields: &mut wire::Fields) -> Result<Value, String> {
    let (req, wire, extra_gp) = prepare_individual_request(raw, "living_body_step")?;
    if req.subject == "both" {
        *fields = wire::Fields::default();
    }
    let mut run = |subject: &str| -> Result<Value, String> {
        let genetics_digest = compute_genetics_digest(subject, &req, &extra_gp)?;
        verify_checkpoint_genetics(&req, subject, genetics_digest.as_deref(), &extra_gp)?;
        let mut result = step_subject(fields, eng, &req, subject, raw)?;
        if let Some(w) = &wire {
            SpineRestart::attach(&mut result, subject, w, &req)?;
        }
        if let Some(ref digest) = genetics_digest {
            if let Some(cp) = result.get_mut("life_checkpoint").and_then(Value::as_object_mut) {
                cp.insert("genetics_digest".into(), json!(digest));
            }
        }
        Ok(result)
    };
    if req.subject == "both" {
        let mut both = json!({"subject":"both","horizon_days":req.horizon_days,
            "role":"illustrative_mechanistic_living_body_model"});
        both["female_ref"] = run("female_ref")?;
        both["male_ref"] = run("male_ref")?;
        Ok(both)
    } else {
        run(&req.subject)
    }
}

/// Return normalized `[0..1]` 3D cell-generator remodeling parameters for a single `organ_id`
/// (supports `female_ref`, `male_ref`, or `"both"`).
pub fn organ_tile_params_json(
    eng: &ResearchEngine,
    raw: &str,
    organ_id: &str,
) -> Result<Value, String> {
    let target = organ_id.trim().to_lowercase();
    if target.is_empty() {
        return Err("organ_id must not be empty".into());
    }
    let canonical = if target == "gut" { "colon" } else { target.as_str() };
    let full = step_json(eng, raw)?;

    let extract = |snap: &Value| -> Result<Value, String> {
        if let Some(p) = snap["organ_tile_remodeling"].get(canonical) {
            let mut out = p.clone();
            if let Some(obj) = out.as_object_mut() {
                obj.insert("subject".into(), snap["subject"].clone());
                obj.insert("horizon_days".into(), snap["horizon_days"].clone());
                obj.insert("role".into(), json!("illustrative_mechanistic_living_body_model"));
            }
            Ok(out)
        } else {
            Err(format!("unknown organ_id '{organ_id}'"))
        }
    };

    if full["subject"] == "both" {
        Ok(json!({
            "subject": "both",
            "organ_id": canonical,
            "horizon_days": full["horizon_days"],
            "female_ref": extract(&full["female_ref"])?,
            "male_ref": extract(&full["male_ref"])?,
        }))
    } else {
        extract(&full)
    }
}

/// Evaluate real clinical-unit (`mg/L`, `0-24 h`) microvascular PK time-course curves by coupling
/// the patient's live closed-loop living-body physiology directly into `crate::gen::drugflow`.
pub fn micro_pk_profile_json(
    eng: &ResearchEngine,
    raw: &str,
    drug_id: &str,
) -> Result<Value, String> {
    let (req, _, extra_gp) = prepare_individual_request(raw, "living_body_micro_pk_profile")?;
    if is_terminal(&req) {
        return Err("cannot administer a new PK dose to a deceased checkpoint".into());
    }
    let (events, strokes) = validate_request(&req)?;

    let (catalog_drugs, all_drug_ids_owned) = build_forwarded_drug_lists(&req.drugs, req.observation_day());
    let all_drug_ids: Vec<&str> = all_drug_ids_owned.iter().map(|s| s.as_str()).collect();

    // A micro-PK profile integrates a full administered dose, including
    // its own absorption. Never apply the receptor loading envelope twice.
    let dose_scale = match req.drugs.iter().find(|d| d.id == drug_id) {
        Some(d) => scheduled_scale_at(d, req.observation_day()),
        None => 1.0,
    };

    let eval_one = |subject: &str| -> Result<Value, String> {
        let genetics_digest = compute_genetics_digest(subject, &req, &extra_gp)?;
        verify_checkpoint_genetics(&req, subject, genetics_digest.as_deref(), &extra_gp)?;
        let is_male = subject == "male_ref";
        let (mut snap, steady_pk, pk_window) = run_single_subject_with_closed_loop(
            &mut wire::Fields::default(),
            eng,
            &req,
            &events,
            &strokes,
            subject,
            &catalog_drugs,
            &all_drug_ids,
        )?;
        let onc = &snap["oncology_and_stroma"];
        let stroma_pen = extract_stroma_penetration(onc);
        let brain_bbb = snap["brain"]["current"]["bbb_permeability"].as_f64().unwrap_or(0.0);
        let is_brain_cancer = onc.is_object() && onc["organ"].as_str() == Some("brain");
        let bbb_leakiness = brain_bbb.max(if is_brain_cancer { 0.45 } else { 0.0 });
        let gi_active = snap["gi_transit"]["active"].as_bool().unwrap_or(false);
        let gi_oral_fa = if gi_active {
            snap["gi_transit"]["oral_drug_fa_modifier"].as_f64().unwrap_or(1.0)
        } else {
            1.0
        };
        let gut_fp = pk_barrier::GutFirstPassInput {
            gut_cyp3a4_scale: req.systemic_clinical.gut_cyp3a4_scale,
            gut_pgp_scale: req.systemic_clinical.gut_pgp_scale,
            microbiome_drug_metab_scale: req.systemic_clinical.microbiome_drug_metab_scale,
            oral_fa_scale: gi_oral_fa,
        };

        let active_drug_scales: Vec<(&str, f64)> = req
            .drugs
            .iter()
            .filter_map(|d| {
                let eff = effective_drug_scale_at(d, req.observation_day());
                (eff > 0.0).then(|| (d.id.as_str(), ddi_drive(d, req.observation_day(), eff)))
            })
            .collect();
        let mut out = pk_barrier::compute_micro_pk_profile_with_ddi_at(
            drug_id,
            dose_scale,
            &steady_pk,
            &req.pharmacogenomics,
            is_male,
            bbb_leakiness,
            stroma_pen,
            req.custom_drug.as_ref(),
            gut_fp,
            &active_drug_scales,
            (&req.drugs, req.observation_day()),
        )?;
        if let Some(obj) = out.as_object_mut() {
            obj.insert("subject".into(), snap["subject"].clone());
            obj.insert("horizon_days".into(), snap["horizon_days"].clone());
            obj.insert("pk_window".into(), pk_window);
            obj.insert("closed_loop_physiology".into(), snap["closed_loop_physiology"].take());
        }
        Ok(out)
    };

    if req.subject == "both" {
        Ok(json!({
            "subject": "both",
            "drug_id": drug_id,
            "horizon_days": req.horizon_days,
            "female_ref": eval_one("female_ref")?,
            "male_ref": eval_one("male_ref")?,
        }))
    } else {
        eval_one(&req.subject)
    }
}

#[allow(clippy::too_many_arguments)]
fn infer_primary_target_organ<'a>(
    onc_active: bool,
    onc_organ: Option<&'a str>,
    has_strokes: bool,
    has_mi: bool,
    liver_scar: f64,
    kidney_egfr: f64,
    alveolar_integrity: f64,
    smoking_pack_years: f64,
) -> &'a str {
    if onc_active {
        if let Some(o) = onc_organ {
            return o;
        }
    }
    if has_strokes {
        "brain"
    } else if has_mi {
        "heart"
    } else if liver_scar > 0.15 {
        "liver"
    } else if kidney_egfr < 85.0 {
        "kidney"
    } else if alveolar_integrity < 0.95 || smoking_pack_years > 0.0 {
        "lungs"
    } else {
        "liver"
    }
}

fn extract_stroma_penetration(oncology_and_stroma: &Value) -> f64 {
    if !oncology_and_stroma.is_object() {
        return 1.0;
    }
    let tm = &oncology_and_stroma["tissue_microenv"];
    if let Some(v) = tm.get("drug_penetration_barrier_factor") {
        if let Some(arr) = v.as_array() {
            if let Some(last) = arr.last().and_then(|x| x.as_f64()) {
                return last.clamp(0.25, 1.0);
            }
        } else if let Some(val) = v.as_f64() {
            return val.clamp(0.25, 1.0);
        }
    }
    1.0
}

/// Zero-allocation fast lung ODE end-state solver for virtual patient cohorts.
fn simulate_lungs_end_only(
    exp: &ExposuresInput,
    max_day: f64,
    x: &impl Fn(&str) -> f64,
) -> LungState {
    let py = exp.smoking_pack_years.clamp(0.0, 150.0);
    let pm25 = exp.pm25_ug_m3.clamp(0.0, 500.0);
    let pm25_excess = (pm25 - 5.0).max(0.0);
    let pm25_intensity = 0.58 * (pm25_excess / 120.0).tanh();

    let mmp9_mult = (1.0 + 0.80 * x("MMP9").tanh()).clamp(0.25, 2.50);
    let timp1_mult = (1.0 + 0.80 * x("TIMP1").tanh()).clamp(0.25, 2.50);
    let protease_ratio = (mmp9_mult / timp1_mult).clamp(0.20, 4.0);
    let tgfb_mult = (1.0 + 0.65 * x("TGFB1").tanh()).clamp(0.30, 2.20);
    let infl_mult = (1.0 + 0.55 * (0.55 * x("IL6") + 0.45 * x("TNF")).tanh()).clamp(0.35, 2.20);

    let mut st = LungState::healthy();
    let has_smoking_history = py > 0.0 || exp.active_smoker;
    if !exp.protection.deficient() && !has_smoking_history && pm25_intensity <= 1e-9 {
        return st;
    }
    if py > 0.0 {
        let py_frac = (py / 35.0).tanh();
        st.alveolar_integrity =
            (1.0 - 0.30 * py_frac * protease_ratio.powf(0.45)).clamp(0.22, 1.0);
        st.airway_fibrosis = (0.24 * py_frac * tgfb_mult).clamp(0.0, 0.85);
        let smoking_at_t0 = exp.active_smoker && exp.quit_day.map_or(true, |qd| qd > 0.0);
        if smoking_at_t0 {
            st.cilia_integrity = (1.0 - 0.46 * py_frac).clamp(0.20, 1.0);
            st.mucus_hyperplasia = (0.44 * py_frac * infl_mult.sqrt()).clamp(0.0, 0.92);
            st.macrophage_pigment_load = (0.56 * py_frac).clamp(0.0, 0.95);
            st.neutrophil_elastase = (0.34 * py_frac * infl_mult).clamp(0.0, 0.90);
        } else {
            st.macrophage_pigment_load = (0.20 * py_frac).clamp(0.0, 0.60);
            st.cilia_integrity = (1.0 - 0.08 * py_frac).clamp(0.80, 1.0);
        }
    }

    let smoke_intensity_active = if exp.active_smoker {
        (0.58 + 0.42 * (py.max(10.0) / 30.0).min(1.5)).clamp(0.0, 1.25)
    } else {
        0.0
    };
    let insult_at = |t: f64| -> f64 {
        let smoke_t = if exp.active_smoker && exp.quit_day.map_or(true, |qd| t < qd) {
            smoke_intensity_active
        } else {
            0.0
        };
        (smoke_t + pm25_intensity).clamp(0.0, 1.50)
    };
    let deriv_lung = |s: &LungState, t: f64| -> LungState {
        let ins = insult_at(t);
        if !exp.protection.deficient() && ins <= 1e-9
            && (s.cilia_integrity - 1.0).abs() < 1e-9
            && s.mucus_hyperplasia < 1e-9
            && s.macrophage_pigment_load < 1e-9
            && s.neutrophil_elastase < 1e-9
        {
            return LungState {
                cilia_integrity: 0.0,
                mucus_hyperplasia: 0.0,
                macrophage_pigment_load: 0.0,
                neutrophil_elastase: 0.0,
                alveolar_integrity: 0.0,
                airway_fibrosis: 0.0,
            };
        }
        let cilia_target = (1.0 - 0.62 * ins.tanh()).clamp(0.18, 1.0);
        let d_cilia = (if cilia_target < s.cilia_integrity {
            0.018
        } else {
            0.015
        }) * (cilia_target - s.cilia_integrity);
        let mucus_target = (0.85 * (0.90 * ins * infl_mult).tanh()).clamp(0.0, 0.95);
        let d_mucus = 0.018 * (mucus_target - s.mucus_hyperplasia);
        let mac_target = (0.92 * (1.10 * ins).tanh()).clamp(0.0, 0.98);
        let d_mac = (if mac_target > s.macrophage_pigment_load {
            0.022
        } else {
            0.006
        }) * (mac_target - s.macrophage_pigment_load);
        let neut_target = (0.88 * (0.95 * ins * infl_mult).tanh()).clamp(0.0, 0.95);
        let d_neut = (if neut_target > s.neutrophil_elastase {
            0.045
        } else {
            0.038
        }) * (neut_target - s.neutrophil_elastase);
        let elastase_load = exp.protection.elastase(s.neutrophil_elastase) + 0.35 * s.macrophage_pigment_load;
        let antiprotease = 0.10 * timp1_mult;
        let net_proteolysis = (elastase_load * protease_ratio - antiprotease).max(0.0);
        let d_alveolar = if s.alveolar_integrity > 0.15 {
            -0.00048 * net_proteolysis * s.alveolar_integrity
        } else {
            0.0
        };
        let fib_target = (0.72 * (0.85 * ins * tgfb_mult).tanh()).clamp(0.0, 0.85);
        let d_fib = if fib_target > s.airway_fibrosis {
            0.00055 * (fib_target - s.airway_fibrosis)
        } else {
            0.0
        };
        LungState {
            cilia_integrity: d_cilia,
            mucus_hyperplasia: d_mucus,
            macrophage_pigment_load: d_mac,
            neutrophil_elastase: d_neut,
            alveolar_integrity: d_alveolar,
            airway_fibrosis: d_fib,
        }
    };
    let add_lung = |a: &LungState, k: &LungState, h: f64| -> LungState {
        LungState {
            cilia_integrity: (a.cilia_integrity + h * k.cilia_integrity).clamp(0.10, 1.0),
            mucus_hyperplasia: (a.mucus_hyperplasia + h * k.mucus_hyperplasia).clamp(0.0, 1.0),
            macrophage_pigment_load: (a.macrophage_pigment_load + h * k.macrophage_pigment_load)
                .clamp(0.0, 1.0),
            neutrophil_elastase: (a.neutrophil_elastase + h * k.neutrophil_elastase)
                .clamp(0.0, 1.0),
            alveolar_integrity: (a.alveolar_integrity + h * k.alveolar_integrity.min(0.0))
                .clamp(0.15, a.alveolar_integrity),
            airway_fibrosis: (a.airway_fibrosis + h * k.airway_fibrosis.max(0.0))
                .clamp(a.airway_fibrosis, 0.90),
        }
    };

    let mut t = 0.0;
    let dt_max: f64 = 8.0;
    while t < max_day - 1e-6 {
        let mut target = max_day;
        if let Some(qd) = exp.quit_day {
            if qd > t + 1e-6 && qd < target {
                target = qd;
            }
        }
        let h = dt_max.min((target - t).max(1e-6));
        let k1 = deriv_lung(&st, t);
        let k2 = deriv_lung(&add_lung(&st, &k1, 0.5 * h), t + 0.5 * h);
        let k3 = deriv_lung(&add_lung(&st, &k2, 0.5 * h), t + 0.5 * h);
        let k4 = deriv_lung(&add_lung(&st, &k3, h), t + h);
        let avg = LungState {
            cilia_integrity: (k1.cilia_integrity
                + 2.0 * k2.cilia_integrity
                + 2.0 * k3.cilia_integrity
                + k4.cilia_integrity)
                / 6.0,
            mucus_hyperplasia: (k1.mucus_hyperplasia
                + 2.0 * k2.mucus_hyperplasia
                + 2.0 * k3.mucus_hyperplasia
                + k4.mucus_hyperplasia)
                / 6.0,
            macrophage_pigment_load: (k1.macrophage_pigment_load
                + 2.0 * k2.macrophage_pigment_load
                + 2.0 * k3.macrophage_pigment_load
                + k4.macrophage_pigment_load)
                / 6.0,
            neutrophil_elastase: (k1.neutrophil_elastase
                + 2.0 * k2.neutrophil_elastase
                + 2.0 * k3.neutrophil_elastase
                + k4.neutrophil_elastase)
                / 6.0,
            alveolar_integrity: (k1.alveolar_integrity
                + 2.0 * k2.alveolar_integrity
                + 2.0 * k3.alveolar_integrity
                + k4.alveolar_integrity)
                / 6.0,
            airway_fibrosis: (k1.airway_fibrosis
                + 2.0 * k2.airway_fibrosis
                + 2.0 * k3.airway_fibrosis
                + k4.airway_fibrosis)
                / 6.0,
        };
        st = add_lung(&st, &avg, h);
        t += h;
    }
    st
}

/// Zero-allocation fast heart ODE end-state solver for virtual patient cohorts.
fn simulate_heart_end_only(
    events: &[ValidatedMiEvent],
    max_day: f64,
    all_drug_ids: &[&str],
    extra_cardiac_load: f64,
    x: &impl Fn(&str) -> f64,
) -> HeartState {
    let mut st = HeartState::healthy();
    let extra_load = extra_cardiac_load.clamp(0.0, 1.0);
    if events.is_empty() && extra_load <= 1e-9 {
        return st;
    }
    let has = |id: &str| all_drug_ids.contains(&id);
    let mut block: f64 = 0.0;
    if has("lisinopril") || has("losartan") {
        block += 0.34;
    }
    if has("metoprolol") || has("carvedilol") || has("bisoprolol") {
        block += 0.28;
    }
    if has("spironolactone") {
        block += 0.18;
    }
    if has("empagliflozin") {
        block += 0.10;
    }
    let remodel_attenuation = block.min(0.68);
    let fib_drive = (1.0
        + 0.45
            * (0.40 * x("TGFB1") + 0.30 * x("ACTA2") + 0.30 * x("CCN2")).tanh())
    .clamp(0.45, 1.85);
    let col_lox_drive = (1.0
        + 0.40
            * (0.40 * x("COL1A1") + 0.30 * x("COL3A1") + 0.30 * x("LOX")).tanh())
    .clamp(0.50, 1.80);

    let mut fired = [false; 4];
    let mut apply_mi = |t_now: f64, s: &mut HeartState| {
        for (i, ev) in events.iter().enumerate().take(4) {
            if !fired[i] && ev.day <= t_now {
                fired[i] = true;
                let wavefront_necrosis =
                    (1.0 - (-ev.reperfusion_delay_hours / 3.2).exp()).clamp(0.05, 0.98);
                let recurrent_stress_mult = 1.0 + 0.25 * s.total_scar_fraction();
                let avail = s.territory_viable[ev.territory_idx];
                let raw_kill =
                    avail * ev.occlusion_fraction * wavefront_necrosis * recurrent_stress_mult;
                let delta_necrosis = raw_kill.min((avail - 0.015).max(0.0)).max(0.0);
                s.territory_viable[ev.territory_idx] -= delta_necrosis;
                s.necrotic_debris += delta_necrosis;
                s.necrotic_cumulative_loss += delta_necrosis;
            }
        }
    };

    let deriv_heart = |s: &HeartState| -> (f64, f64, f64, f64, f64, f64, f64, f64, f64) {
        let d_neut = 1.65 * s.necrotic_debris - 0.58 * s.acute_neutrophils;
        let d_m1 = 0.65 * s.necrotic_debris + 0.28 * s.acute_neutrophils - 0.34 * s.m1_macrophages;
        let d_m2 = 0.28 * s.m1_macrophages - 0.14 * s.m2_macrophages;
        let d_nec = -(0.14 + 0.65 * s.m1_macrophages + 0.40 * s.m2_macrophages) * s.necrotic_debris;
        let scar_deficit = (s.necrotic_cumulative_loss - s.replacement_scar).max(0.0);
        let d_myofib =
            0.35 * (s.m2_macrophages + 0.70 * scar_deficit) * fib_drive - 0.09 * s.cardiac_myofibroblasts;
        let d_rep_scar =
            0.16 * (0.18 + s.cardiac_myofibroblasts) * scar_deficit * (0.85 + 0.25 * col_lox_drive);
        let remote_target = ((0.32
            * s.necrotic_cumulative_loss
            * (1.0 + 0.90 * s.necrotic_cumulative_loss)
            + 0.14 * extra_load)
            * fib_drive
            * (1.0 - remodel_attenuation))
            .clamp(0.0, 0.25);
        let d_rem_fib = 0.015 * (remote_target - s.remote_fibrosis).max(0.0);
        let hyp_target = ((1.20 * s.necrotic_cumulative_loss + 0.35 * extra_load)
            * (1.0 - 0.45 * remodel_attenuation))
            .clamp(0.0, 0.85);
        let d_hyp = 0.022 * (hyp_target - s.border_zone_hypertrophy);
        let scar_tot = s.total_scar_fraction();
        let scar_load = if scar_tot > 0. { 1.50 * scar_tot.powf(1.22) } else { 0. };
        let dil_target = ((scar_load + 0.48 * extra_load)
            * (1.0 - 0.55 * remodel_attenuation))
            .clamp(0.0, 1.0);
        let d_dil = 0.018 * (dil_target - s.ventricular_dilation_index);
        (d_nec, d_neut, d_m1, d_m2, d_myofib, d_rep_scar, d_rem_fib, d_hyp, d_dil)
    };
    let apply_delta = |s: &HeartState,
                       k: (f64, f64, f64, f64, f64, f64, f64, f64, f64),
                       h: f64|
     -> HeartState {
        let mut out = *s;
        out.necrotic_debris = (s.necrotic_debris + h * k.0).clamp(0.0, 1.0);
        out.acute_neutrophils = (s.acute_neutrophils + h * k.1).clamp(0.0, 1.5);
        out.m1_macrophages = (s.m1_macrophages + h * k.2).clamp(0.0, 1.5);
        out.m2_macrophages = (s.m2_macrophages + h * k.3).clamp(0.0, 1.5);
        out.cardiac_myofibroblasts = (s.cardiac_myofibroblasts + h * k.4).clamp(0.0, 1.5);
        out.replacement_scar = (s.replacement_scar + h * k.5.max(0.0))
            .clamp(s.replacement_scar, s.necrotic_cumulative_loss);
        out.remote_fibrosis = (s.remote_fibrosis + h * k.6.max(0.0)).clamp(s.remote_fibrosis, 0.25);
        out.border_zone_hypertrophy = (s.border_zone_hypertrophy + h * k.7).clamp(0.0, 1.0);
        out.ventricular_dilation_index = (s.ventricular_dilation_index + h * k.8).clamp(0.0, 1.0);
        out
    };

    apply_mi(0.0, &mut st);
    let mut t = 0.0;
    while t < max_day {
        let mut target = max_day;
        for ev in events {
            if ev.day > t && ev.day < target {
                target = ev.day;
            }
        }
        let near_acute = st.necrotic_debris > 0.002 || st.acute_neutrophils > 0.005;
        let dt_cap: f64 = if near_acute { 0.25 } else { 8.0 };
        let h = dt_cap.min(target - t);
        let k1 = deriv_heart(&st);
        let k2 = deriv_heart(&apply_delta(&st, k1, 0.5 * h));
        let k3 = deriv_heart(&apply_delta(&st, k2, 0.5 * h));
        let k4 = deriv_heart(&apply_delta(&st, k3, h));
        let avg = (
            (k1.0 + 2.0 * k2.0 + 2.0 * k3.0 + k4.0) / 6.0,
            (k1.1 + 2.0 * k2.1 + 2.0 * k3.1 + k4.1) / 6.0,
            (k1.2 + 2.0 * k2.2 + 2.0 * k3.2 + k4.2) / 6.0,
            (k1.3 + 2.0 * k2.3 + 2.0 * k3.3 + k4.3) / 6.0,
            (k1.4 + 2.0 * k2.4 + 2.0 * k3.4 + k4.4) / 6.0,
            (k1.5 + 2.0 * k2.5 + 2.0 * k3.5 + k4.5) / 6.0,
            (k1.6 + 2.0 * k2.6 + 2.0 * k3.6 + k4.6) / 6.0,
            (k1.7 + 2.0 * k2.7 + 2.0 * k3.7 + k4.7) / 6.0,
            (k1.8 + 2.0 * k2.8 + 2.0 * k3.8 + k4.8) / 6.0,
        );
        st = apply_delta(&st, avg, h);
        t = if h == target - t { target } else { t + h };
        apply_mi(t, &mut st);
    }
    st
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn build_stochastic_context(
    req: &LivingBodyRequest,
    seed: u64,
    is_male: bool,
    smoking_pack_years: f64,
    baseline_egfr_scale: f64,
    host_cancer_eligible: bool,
    onc_cancer_id: Option<String>,
    onc_organ: Option<String>,
    onc_solid: bool,
) -> stochastic_biology::StochasticContext {
    // Strictly respect host sex & anatomy eligibility (e.g. female_ref + cancer_prostate is excluded!)
    let (cancer_id, cancer_primary_organ, cancer_solid) = if !host_cancer_eligible {
        (None, None, false)
    } else {
        let cid = req
            .signature
            .as_deref()
            .filter(|s| s.starts_with("cancer_"))
            .map(|s| s.to_owned())
            .or(onc_cancer_id);
        if !is_male && cid.as_deref() == Some("cancer_prostate") {
            (None, None, false)
        } else {
            let cat = research_oncology::tropism_catalog();
            let org = cid
                .as_deref()
                .and_then(|id| cat.cancers.get(id))
                .map(|sp| sp.primary_organ.clone())
                .or(onc_organ);
            let solid = cid
                .as_deref()
                .and_then(|id| cat.cancers.get(id))
                .map(|sp| sp.solid)
                .unwrap_or(onc_solid);
            (cid, org, solid)
        }
    };

    let ddr_loss_score = stochastic_biology::compute_ddr_loss_score(&req.genes, cancer_id.as_deref());

    let coag_vte = if req.coagulation.enabled {
        (req.coagulation.venous_stasis_drive
            + 0.75 * req.coagulation.disseminated_tf_drive
            + 0.55 * req.coagulation.contact_injury_drive)
            .clamp(0.0, 1.5)
    } else {
        0.0
    };
    let trauma_vte = if req
        .trauma
        .blunt_impact
        .as_ref()
        .map(|b| b.energy_joules > 50.0)
        .unwrap_or(false)
        || req
            .trauma
            .penetrating
            .as_ref()
            .map(|p| p.depth_mm > 5.0)
            .unwrap_or(false)
    {
        0.35
    } else {
        0.0
    };
    let doac_anticoag_active = req.coagulation.enabled
        && (req.coagulation.xa_inhibitor_occupancy > 0.1
            || req.coagulation.thrombin_inhibitor_occupancy > 0.1
            || req.coagulation.heparin_effect > 0.1);

    // Additive continuous MS drive matching brain_neuro.rs (zero 0 -> 1e-9 cliff when preset is active!)
    let is_ms_preset = req
        .neuro
        .preset
        .as_deref()
        .map(|p| p.eq_ignore_ascii_case("multiple_sclerosis"))
        .unwrap_or(false);
    let ms_relapse_activity = (req.neuro.ms_autoimmune_drive.max(0.0)
        + if is_ms_preset { 0.65 } else { 0.0 })
    .clamp(0.0, 2.0);

    // Continuous Day-0 biologic dose (zero Boolean cliff at 1e-9 nmol!)
    let humoral_mab_nmol_day0 = if req.humoral_immune.enabled {
        (req.humoral_immune.mab_a_initial_nmol.max(0.0)
            + req.humoral_immune.mab_b_initial_nmol.max(0.0))
        .max(0.0)
    } else {
        0.0
    };
    let custom_biologic_exposure_day0 = req
        .custom_drug
        .as_ref()
        .map(|c| if c.mw_da >= 50_000.0 { 1.0 } else { 0.0 })
        .unwrap_or(0.0);

    // Strictly causal steroid start-day gating (day-30 steroid NEVER suppresses day-7 MS or day-18 ADA!)
    let steroid_immunosuppression = if req.humoral_immune.enabled {
        req.humoral_immune.steroid_suppression.clamp(0.0, 1.0)
    } else {
        0.0
    };
    let steroid_start_day = if req.humoral_immune.enabled {
        req.humoral_immune
            .steroid_start_min
            .unwrap_or(0.0)
            .max(0.0)
            / 1440.0
    } else {
        0.0
    };
    let serum_potassium_meq_l = if (req.acute_clinical.serum_potassium_mmol_l - 4.2).abs() > 1e-6 {
        Some(req.acute_clinical.serum_potassium_mmol_l)
    } else {
        None
    };

    let mi_onset_days: Vec<f64> = req.mi_events.iter().map(|e| e.day.max(0.0)).collect();
    let stroke_onset_days: Vec<f64> = req.stroke_events.iter().map(|e| e.day.max(0.0)).collect();

    let drugs = req
        .drugs
        .iter()
        .map(|d| stochastic_biology::ScheduledDrugSpec {
            id: d.id.clone(),
            dose_scale: d.dose_scale,
            start_day: d.start_day,
            is_biologic: stochastic_biology::is_biologic_drug_id(&d.id),
        })
        .collect();

    let regulation = regulatory_course(req).expect("validated tumour assay");
    let partial_tumour = req.checkpoint.as_ref()
        .and_then(|c| c.regulatory_memory.as_ref())
        .and_then(|m| {
            let p = m.pending.as_ref()?;
            // Positive dates must match the saved schedule, even on a zero read.
            // Legacy day-zero continuation is safe for a delayed primary only
            // when its ramp had already begun at the stored day boundary.
            let same = regulation.is_some_and(|c| c.projection_origin().is_some());
            let legacy = req.drugs.iter().all(|d| d.start_day == 0.)
                && (m.selection_anchor.is_none()
                    || (req.drugs.len() == 1 && p.mixture.has_pending_onset()));
            (same || legacy).then(|| p.clone())
        });
    stochastic_biology::StochasticContext {
        spatial_growth:vec![],
        regulation,
        partial_tumour,
        seed,
        is_male,
        horizon_days: req.horizon_days,
        cancer_id,
        cancer_primary_organ,
        cancer_solid,
        cancer_stage: req.cancer_stage,
        day_offset: 0,
        day_fraction: 0.0,
        is_continuation: req.checkpoint.is_some(),
        daily_injury: Vec::new(),
        prior_plaque_vulnerability: None,
        pending_plaque: None,
        prior_vascular_event: false,
        initial_cancer_state: None,
        ddr_loss_score,
        smoking_pack_years,
        active_smoker: req.exposures.active_smoker,
        quit_day: req.exposures.quit_day,
        pm25_ug_m3: req.exposures.pm25_ug_m3,
        pm25_series: req
            .environment_exposure
            .as_ref()
            .and_then(|cfg| {
                cfg.resolve_for_horizon_at(
                    req.horizon_days,
                    req.checkpoint.as_ref().map(|_| req.elapsed_at_start()),
                )
                .ok()
            })
            .map(|(_, ser)| ser.segments),
        chronic_hypertension_mmhg: req.exposures.chronic_hypertension_mmhg,
        chronic_hyperglycemia_mmol_l: req.exposures.chronic_hyperglycemia_mmol_l,
        mi_onset_days,
        stroke_onset_days,
        herg_block_fraction: req.acute_clinical.herg_blocker_load,
        serum_potassium_meq_l,
        baseline_egfr_scale,
        vte_prothrombotic_drive: (coag_vte + trauma_vte).clamp(0.0, 1.5),
        doac_anticoag_active,
        ms_relapse_activity,
        bacterial_sepsis_inoculum: req.acute_clinical.bacterial_sepsis_inoculum,
        sepsis_antibiotic_start_day: req
            .acute_clinical
            .sepsis_antibiotic_delay_hours
            .map(|h| h / 24.0),
        humoral_mab_nmol_day0,
        custom_biologic_exposure_day0,
        steroid_immunosuppression,
        steroid_start_day,
        drugs,
        life_course_enabled: false,
        age_origin_years: 35.0,
        uv_photoaging_index: 0.0,
        senescent_excess_01: 0.0,
        lv_scar_floor: 0.0,
        alveolar_loss_floor: 0.0,
        nephron_loss_floor: 0.0,
        liver_scar_floor: 0.0,
        fmp_age_years: None,
        initial_life_course: None,
    }
}

/// Precomputed per-sex gene/research + baseline organ end-states shared across virtual cohort
/// patients (100% bit-exact reuse whenever per-patient smoking_pack_years matches baseline!).
pub(crate) struct PreparedCohortSex {
    hepatic_tg_g: f64,
    gene_map: BTreeMap<String, f64>,
    days: Vec<f64>,
    events: Vec<ValidatedMiEvent>,
    strokes: Vec<ValidatedStrokeEvent>,
    all_drug_ids_owned: Vec<String>,
    pub(crate) is_cancer_active: bool,
    pub(crate) cancer_id: Option<String>,
    pub(crate) cancer_organ: Option<String>,
    pub(crate) cancer_solid: bool,
    stroma_penetration_factor: f64,
    base_smoking_py: f64,
    // Precomputed baseline organ end-states (exact for all non-smoking-varying organs!)
    base_lung_alveolar: f64,
    base_lung_fibrosis: f64,
    base_lung_fev1: f64,
    base_heart_lvef: f64,
    base_heart_scar: f64,
    base_liver_scar: f64,
    base_kidney_egfr: f64,
    base_vessel_plaque_burden: f64,
    base_vessel_plaque_instability: f64,
    base_vessel_endothelial_integrity: f64,
    base_brain_bbb: f64,
    base_brain_glial_scar: f64,
    base_brain_viable_neuron: f64,
    base_crs4_cardiac_load: f64,
    base_cp_cardiac_load: f64,
    base_ad_hippocampal_atrophy: Option<f64>,
    base_pd_updrs_motor: Option<f64>,
    pm25_series: Option<environment_exposure::Pm25Series>,
}

#[derive(Debug, Clone)]
pub(crate) struct FastPatientSummary {
    pub systems: [f64; 9],
    pub pao2_mmhg: f64,
    pub sao2_pct: f64,
    pub dlco_ml_min_mmhg: f64,
    pub epo_mu_ml: f64,
    pub hct_fraction: f64,
    pub fev1_proxy_pct: f64,
    pub lvef_proxy_pct: f64,
    pub egfr_ml_min: f64,
    pub albumin_g_dl: f64,
    pub liver_fibrosis_scar: f64,
    pub primary_drug_id: Option<String>,
    pub primary_auc_fold: Option<f64>,
    pub primary_occupancy_pct: Option<f64>,
    pub any_renal_toxicity: bool,
    pub any_hepatic_toxicity: bool,
    pub any_bbb_excluded: bool,
    // Optional additive Section C & D clinical endpoints (Some only when triggered in req.base)
    pub ad_hippocampal_atrophy: Option<f64>,
    pub pd_updrs_motor: Option<f64>,
    pub qtc_ms: Option<f64>,
    pub ards_pf_ratio: Option<f64>,
    pub anc_nadir: Option<f64>,
    pub dka_arterial_ph: Option<f64>,
    pub burn_map_mmhg: Option<f64>,
    pub rhabdo_egfr_ml_min: Option<f64>,
    // Optional additive Polypharmacy DDI & Section E Trauma/Fracture cohort endpoints
    pub ddi_max_auc_fold: Option<f64>,
    pub ddi_major_alert: bool,
    pub trauma_map_mmhg: Option<f64>,
    pub trauma_icp_mmhg: Option<f64>,
    pub trauma_cpp_mmhg: Option<f64>,
    pub trauma_blood_loss_ml: Option<f64>,
    pub trauma_atls_class: Option<String>,
    pub fracture_healing_fraction: Option<f64>,
    pub trauma_fractured: Option<bool>,
    // Optional additive PGx warfarin INR & clopidogrel prodrug cohort endpoints
    pub warfarin_inr: Option<f64>,
    pub clopidogrel_active_metabolite_fold: Option<f64>,
}

pub(crate) fn prepare_cohort_sex(
    eng: &ResearchEngine,
    req: &LivingBodyRequest,
    subject: &str,
) -> Result<PreparedCohortSex, String> {
    if req.iron_v2.is_some() {
        return Err("iron_v2 requires the full living-body solver".into());
    }
    if req.lipid_v2.is_some() {
        return Err("lipid_v2 requires living_body_step; cohort aggregates have no lipid endpoints".into());
    }
    let (events, strokes) = validate_request(req)?;
    let days = build_time_grid(
        req.horizon_days,
        &events,
        &strokes,
        req.exposures.quit_day,
        req.exposures.alcohol_quit_day,
    );
    let research_horizon = snap_research_horizon(req.horizon_days);
    let (catalog_drugs, all_drug_ids_owned) = build_forwarded_drug_lists(&req.drugs, req.observation_day());
    let (graph_genes, neuro_gene_overrides) = split_expression_inputs(eng, &req.genes)?;
    let mut r_obj = json!({
        "subject": subject,
        "horizon_days": research_horizon,
        "genes": graph_genes,
        "drugs": local_catalog(&catalog_drugs, req.elapsed_at_start()),
    });
    if (req.horizon_days - research_horizon).abs() > 1e-9
        && (req.signature.is_some() || req.drugs.iter().any(|d| d.start_day > 0.0))
    {
        r_obj["exact_horizon_days"] = json!(req.horizon_days);
    }
    forward_assay(req, &mut r_obj);
    if req.dense_oncology_grid {
        r_obj["dense_oncology_grid"] = json!(true);
    }
    if let Some(ref sig) = req.signature {
        r_obj["signature"] = json!(sig);
    }
    if let Some(ref mp) = req.microbiome_preset {
        r_obj["microbiome_preset"] = json!(mp);
    }
    if let Some(fib) = req.diet_fiber_g_day.filter(|x| *x != 0.) {
        r_obj["diet_fiber_g_day"] = json!(fib);
    }
    let res = eng.host_projection(&r_obj.to_string())?;
    let mut gene_map: BTreeMap<String, f64> = res["propagated_genes"]
        .as_array()
        .map(|arr| {
            arr.iter()
                .filter_map(|g| Some((g["symbol"].as_str()?.to_owned(), g["log2_fc"].as_f64()?)))
                .collect()
        })
        .unwrap_or_default();
    gene_map.extend(neuro_gene_overrides);
    let gut_axis = evaluate_gut_liver_axis(
        subject,
        req.microbiome_preset.as_deref(),
        req.diet_fiber_g_day,
        req.microbiome_exchange,
        daily::Clock::resolve(req, subject)?.as_ref().is_some_and(|c| c.unified_nutrition()),
    )?;
    let onc_raw = &res["long_horizon"]["oncology"];
    let is_cancer_active = onc_raw.is_object();
    let cancer_id = onc_raw["cancer_id"].as_str().map(|s| s.to_owned());
    let cancer_organ = onc_raw["organ"].as_str().map(|s| s.to_owned());
    let cancer_solid = onc_raw["solid"].as_bool().unwrap_or(true);
    let stroma_penetration_factor = extract_stroma_penetration(onc_raw);

    let reserve_exp = req.reserve_exposures();
    // Precompute baseline coupled organ states once per sex
    let pm25_series = match req.environment_exposure {
        Some(ref cfg) => Some(cfg.resolve_for_horizon(req.horizon_days)?.1),
        None => None,
    };
    let x = |sym: &str| -> f64 { gene_map.get(sym).copied().unwrap_or(0.0) };
    let all_drug_ids: Vec<&str> = all_drug_ids_owned.iter().map(|s| s.as_str()).collect();
    let lung_out = simulate_lungs(&reserve_exp, &days, &x, pm25_series.as_ref(), None);
    let heart_base = simulate_heart(&events, &days, &all_drug_ids, 0.0, &x, None);
    let liver_course = liver_history::Course::new(req, &events, &strokes);
    let liver_out = simulate_liver(
        &reserve_exp, &days, &all_drug_ids, gut_axis.portal_lps_endotoxin_fold,
        &x, None, liver_course.as_ref(),
    );
    let kidney_base = simulate_kidney(&req.exposures, &days, &all_drug_ids, 0.0, &x, None);
    let vessel_out = simulate_vessels(&req.exposures, &days, &all_drug_ids, &x, pm25_series.as_ref(), None);
    let brain_out = simulate_brain(&strokes, &days, &vessel_out);

    let alv_loss = (0.85 - lung_out.end_state.alveolar_integrity).max(0.0);
    let pvr_fold = if alv_loss > 0.0 {
        (1.0 + 2.6 * alv_loss + 0.55 * lung_out.end_state.airway_fibrosis).clamp(1.0, 3.2)
    } else {
        1.0
    };
    let rv_strain = if pvr_fold > 1.0 {
        (1.15 * (pvr_fold - 1.0) / 1.5).tanh().clamp(0.0, 1.0)
    } else {
        0.0
    };
    let base_lvef = heart_base.end_state.lvef_proxy_pct();
    let base_egfr = kidney_base.end_state.egfr_proxy_ml_min();
    let crs2_hypoperfusion = 0.52 * ((50.0 - base_lvef).max(0.0) / 35.0).clamp(0.0, 1.0);
    let crs4_cardiac_load = 0.45 * ((65.0 - base_egfr).max(0.0) / 50.0).clamp(0.0, 1.0);
    let cp_cardiac_load = 0.22 * rv_strain;

    let kidney_out = if crs2_hypoperfusion > 1e-9 {
        simulate_kidney(&req.exposures, &days, &all_drug_ids, crs2_hypoperfusion, &x, None)
    } else {
        kidney_base
    };
    let total_extra_heart_load = crs4_cardiac_load + cp_cardiac_load;
    let heart_out = if total_extra_heart_load > 1e-9 {
        simulate_heart(&events, &days, &all_drug_ids, total_extra_heart_load, &x, None)
    } else {
        heart_base
    };

    let neuro_trigger = req.neuro.preset.is_some()
        || req.neuro.apoe4_copies > 0
        || req.neuro.trem2_microglia_scale != 1.0
        || req.neuro.aqp4_glymphatic_scale != 1.0
        || req.neuro.lrrk2_gain != 0.0
        || ["APP", "BACE1", "PSEN1", "APOE", "MAPT", "SNCA", "LRRK2", "PRKN",
            "PINK1", "TH", "DDC", "AQP4", "TREM2"].iter().any(|k| x(k) != 0.0);
    let (base_ad_hippocampal_atrophy, base_pd_updrs_motor) = if neuro_trigger {
        let base_cl = pk_barrier::ClosedLoopClinicalState::evaluate(
            subject == "male_ref",
            lung_out.end_state.alveolar_integrity,
            lung_out.end_state.airway_fibrosis,
            heart_out.end_state.lvef_proxy_pct(),
            liver_out.end_state.total_fibrosis_scar(),
            kidney_out.end_state.egfr_proxy_ml_min(),
            1.0,
            1.0,
        );
        let stroke_ctx = brain_neuro::StrokeNeuroContext {
            has_stroke: !strokes.is_empty(),
            stroke_count: strokes.len(),
            first_reperfusion_delay_hours: strokes
                .first()
                .map(|s| s.reperfusion_delay_hours)
                .unwrap_or(0.0),
            glial_scar_fraction: brain_out.end_state.glial_scar_fraction,
            viable_neuron_fraction: brain_out.end_state.viable_neuron_fraction(),
            bbb_permeability: brain_out.end_state.bbb_permeability,
        };
        let bn = brain_neuro::simulate_exposure(
            &req.neuro,
            &days,
            &all_drug_ids,
            &pk_barrier::brain_exposure(&req.drugs, req.horizon_days, &base_cl, &req.pharmacogenomics,
                stroke_ctx.bbb_permeability, stroma_penetration_factor, Default::default())?,
            base_cl.pao2_mmhg,
            req.exposures.chronic_hyperglycemia_mmol_l,
            &stroke_ctx,
            &x,
        );
        let ad = if bn.report.alzheimers.active {
            Some(bn.report.alzheimers.hippocampal_atrophy_fraction)
        } else {
            None
        };
        let pd = if bn.report.parkinsons.active {
            Some(bn.report.parkinsons.updrs_motor_proxy)
        } else {
            None
        };
        (ad, pd)
    } else {
        (None, None)
    };

    // The current lipid reference has no patient-dependent inputs beyond
    // sex and the shared challenge. Run exactly once per eligible stratum.
    let (_, result) = lipoprotein_tg::evaluate(req,subject,&lipoprotein_tg::Input::basal(req),None,
        lymphatics::LymphaticsContext {
            is_male:subject=="male_ref",hct_fraction:if subject=="male_ref" {0.44} else {0.40},
            albumin_g_dl:4.3,portal_flow_ml_min:1050.,liver_fibrosis_scar:0.,
            lvef_pct:60.,primary_cancer_organ:None,cancer_burden:0.,
        })?;
    Ok(PreparedCohortSex {
        hepatic_tg_g: result.report.hepatic_tg_g,
        gene_map,
        days,
        events,
        strokes,
        all_drug_ids_owned,
        is_cancer_active,
        cancer_id,
        cancer_organ,
        cancer_solid,
        stroma_penetration_factor,
        base_smoking_py: req.exposures.smoking_pack_years.max(0.0),
        base_lung_alveolar: lung_out.end_state.alveolar_integrity,
        base_lung_fibrosis: lung_out.end_state.airway_fibrosis,
        base_lung_fev1: lung_out.end_state.fev1_proxy_pct(),
        base_heart_lvef: heart_out.end_state.lvef_proxy_pct(),
        base_heart_scar: heart_out.end_state.total_scar_fraction(),
        base_liver_scar: liver_out.end_state.total_fibrosis_scar(),
        base_kidney_egfr: kidney_out.end_state.egfr_proxy_ml_min(),
        base_vessel_plaque_burden: vessel_out.end_state.athero_plaque_burden,
        base_vessel_plaque_instability: vessel_out.end_state.plaque_instability_index,
        base_vessel_endothelial_integrity: vessel_out.end_state.endothelial_integrity,
        base_brain_bbb: brain_out.end_state.bbb_permeability,
        base_brain_glial_scar: brain_out.end_state.glial_scar_fraction,
        base_brain_viable_neuron: brain_out.end_state.viable_neuron_fraction(),
        base_crs4_cardiac_load: crs4_cardiac_load,
        base_cp_cardiac_load: cp_cardiac_load,
        base_ad_hippocampal_atrophy,
        base_pd_updrs_motor,
        pm25_series,
    })
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn evaluate_cohort_patient(
    prep: &PreparedCohortSex,
    req: &LivingBodyRequest,
    is_male: bool,
    age: f64,
    bmi: f64,
    smoking_pack_years: f64,
    baseline_egfr_scale: f64,
    tumour_hypoxia_factor: f64,
    pgx: &pk_barrier::PharmacogenomicsInput,
    gi_oral_fa_scale: f64,
) -> Result<FastPatientSummary, String> {
    let smk = smoking_pack_years.max(0.0);
    let smoking_changed = (smk - prep.base_smoking_py).abs() > 1e-9;
    let max_day = prep.days.last().copied().unwrap_or(req.horizon_days);

    let (lung_alv, lung_afib, lung_fev1, heart_lvef, heart_scar, brain_bbb) = if !smoking_changed {
        (
            prep.base_lung_alveolar,
            prep.base_lung_fibrosis,
            prep.base_lung_fev1,
            prep.base_heart_lvef,
            prep.base_heart_scar,
            prep.base_brain_bbb,
        )
    } else {
        let x = |sym: &str| -> f64 { prep.gene_map.get(sym).copied().unwrap_or(0.0) };
        let all_drug_ids: Vec<&str> = prep.all_drug_ids_owned.iter().map(|s| s.as_str()).collect();
        let mut exp = req.reserve_exposures().into_owned();
        exp.smoking_pack_years = smk;

        // Table 1: bypass `simulate_lungs_end_only` (`0.58 tanh(x/120)`) when time-varying
        // environment_exposure is active so cohort matches full-path parity!
        let lung_st = if prep.pm25_series.is_some() {
            simulate_lungs(&exp, &prep.days, &x, prep.pm25_series.as_ref(), None).end_state
        } else {
            simulate_lungs_end_only(&exp, max_day, &x)
        };
        let alv_loss = (0.85 - lung_st.alveolar_integrity).max(0.0);
        let pvr_fold = if alv_loss > 0.0 {
            (1.0 + 2.6 * alv_loss + 0.55 * lung_st.airway_fibrosis).clamp(1.0, 3.2)
        } else {
            1.0
        };
        let rv_strain = if pvr_fold > 1.0 {
            (1.15 * (pvr_fold - 1.0) / 1.5).tanh().clamp(0.0, 1.0)
        } else {
            0.0
        };
        let cp_load = 0.22 * rv_strain;
        let (h_lvef, h_scar) = if (cp_load - prep.base_cp_cardiac_load).abs() > 1e-9 {
            let h = simulate_heart_end_only(
                &prep.events,
                max_day,
                &all_drug_ids,
                prep.base_crs4_cardiac_load + cp_load,
                &x,
            );
            (h.lvef_proxy_pct(), h.total_scar_fraction())
        } else {
            (prep.base_heart_lvef, prep.base_heart_scar)
        };
        let b_bbb = if !prep.strokes.is_empty() {
            let v = simulate_vessels(&exp, &prep.days, &all_drug_ids, &x, prep.pm25_series.as_ref(), None);
            simulate_brain(&prep.strokes, &prep.days, &v).end_state.bbb_permeability
        } else {
            prep.base_brain_bbb
        };
        (
            lung_st.alveolar_integrity,
            lung_st.airway_fibrosis,
            lung_st.fev1_proxy_pct(),
            h_lvef,
            h_scar,
            b_bbb,
        )
    };

    let liver_scar = prep.base_liver_scar;
    let cohort_age_mod = if req.ageing_senescence.enabled {
        let age_end = (age + req.horizon_days / 365.25).clamp(18.0, 100.0);
        Some(ageing_senescence::age_clinical_modifiers_at(
            age_end,
            is_male,
            req.ageing_senescence.final_menstrual_period_age_years,
        ))
    } else {
        None
    };
    let mut closed_loop = pk_barrier::ClosedLoopClinicalState::evaluate_with_ageing(
        is_male,
        lung_alv,
        lung_afib,
        heart_lvef,
        liver_scar,
        prep.base_kidney_egfr,
        baseline_egfr_scale,
        tumour_hypoxia_factor,
        cohort_age_mod,
    );
    let fio2_coh = req.acute_clinical.fio2_fraction.clamp(0.21, 1.0);
    if req.acute_clinical.viral_pneumonia_severity > 0.0 || (fio2_coh - 0.21).abs() > 1e-9 {
        let (ards_target_pao2, _, _, _) = acute_clinical::compute_ards_target_pao2_mmhg(
            req.acute_clinical.viral_pneumonia_severity,
            fio2_coh,
        );
        closed_loop.apply_ards_target_pao2(ards_target_pao2);
    }
    let sys_deltas = systemic_clinical::compute_systemic_physio_deltas(&req.systemic_clinical);
    closed_loop.apply_systemic_deltas(
        sys_deltas.albumin_drop_g_dl,
        sys_deltas.hct_delta,
        sys_deltas.egfr_drop_ml_min,
    );
    let (m_temp, m_pv) =
        systemic_clinical::compute_menstrual_coupling(&req.systemic_clinical, is_male);
    closed_loop.apply_menstrual_coupling(m_temp, m_pv);

    // Optional Section E Trauma/Fracture evaluation with biological age/BMI inter-individual variance
    let trauma_active = req.trauma.penetrating.is_some() || req.trauma.blunt_impact.is_some();
    let mut trauma_map_mmhg: Option<f64> = None;
    let mut trauma_icp_mmhg: Option<f64> = None;
    let mut trauma_cpp_mmhg: Option<f64> = None;
    let mut trauma_blood_loss_ml: Option<f64> = None;
    let mut trauma_atls_class: Option<String> = None;
    let mut fracture_healing_fraction: Option<f64> = None;
    let mut trauma_fractured: Option<bool> = None;
    if trauma_active {
        let mut pat_trauma = req.trauma.clone();
        // Realistic inter-individual variability across the cohort (age-related bone fragility/healing
        // and BMI/haemodynamic scaling of tissue penetration/bleed kinetics)
        let bmi_scale = (bmi / 26.5).powf(0.35).clamp(0.84, 1.22);
        let age_fragility = (1.0 + 0.0055 * (age - 45.0)).clamp(0.82, 1.32);
        let age_heal_rate = (1.0 - 0.0045 * (age - 45.0)).clamp(0.72, 1.18);
        if let Some(ref mut p) = pat_trauma.penetrating {
            p.length_mm = (p.length_mm * bmi_scale).clamp(0.0, 300.0);
        }
        if let Some(ref mut b) = pat_trauma.blunt_impact {
            b.energy_joules = (b.energy_joules * age_fragility).clamp(0.0, 2000.0);
        }
        let t_out = if req.single_owner_pgx {
            let (anti, platelet) = trauma_impairment(req, pgx, &closed_loop)?;
            trauma_biomech::evaluate_trauma_biomech_with_coag(
                &pat_trauma,
                is_male,
                req.horizon_days * age_heal_rate,
                closed_loop.pao2_mmhg,
                anti,
                platelet,
                false,
            )
        } else {
            trauma_biomech::evaluate_trauma_biomech(
                &pat_trauma,
                is_male,
                req.horizon_days * age_heal_rate,
                closed_loop.pao2_mmhg,
            )
        };
        if t_out.pao2_drop_mmhg > 1e-6 {
            closed_loop.apply_pao2_drop(t_out.pao2_drop_mmhg);
        }
        if t_out.egfr_drop_ml_min.abs() > 1e-9 || t_out.hct_delta.abs() > 1e-9 {
            closed_loop.apply_systemic_deltas(0.0, t_out.hct_delta, t_out.egfr_drop_ml_min);
        }
        trauma_map_mmhg = t_out.json["penetrating"]["map_mmhg"].as_f64();
        trauma_blood_loss_ml = t_out.json["penetrating"]["cumulative_blood_loss_ml"].as_f64();
        trauma_icp_mmhg = t_out.json["blunt_impact"]["cranial_tbi"]["icp_mmhg"].as_f64();
        trauma_cpp_mmhg = t_out.json["blunt_impact"]["cranial_tbi"]["cpp_mmhg"].as_f64();
        if req.trauma.penetrating.is_some() {
            trauma_atls_class = t_out.json["penetrating"]["atls_shock_class"]
                .as_str()
                .map(|s| s.to_owned());
        }
        if req.trauma.blunt_impact.is_some() {
            fracture_healing_fraction = t_out.json["blunt_impact"]["union_fraction"].as_f64();
            trauma_fractured = t_out.json["blunt_impact"]["fractured"].as_bool();
        }
    }

    let primary_target_organ = infer_primary_target_organ(
        prep.is_cancer_active,
        prep.cancer_organ.as_deref(),
        !prep.strokes.is_empty(),
        !prep.events.is_empty(),
        liver_scar,
        closed_loop.gfr_ml_min,
        lung_alv,
        smk,
    );
    let bbb_leakiness = brain_bbb.max(if primary_target_organ == "brain" && prep.is_cancer_active {
        0.45
    } else {
        0.0
    });
    // Tumour hypoxia slightly stiffens/impairs convective penetration in solid tumours
    let stroma_pen = (prep.stroma_penetration_factor / tumour_hypoxia_factor.powf(0.15)).clamp(0.25, 1.0);
    let gut_fp = pk_barrier::GutFirstPassInput {
        gut_cyp3a4_scale: req.systemic_clinical.gut_cyp3a4_scale,
        gut_pgp_scale: req.systemic_clinical.gut_pgp_scale,
        microbiome_drug_metab_scale: req.systemic_clinical.microbiome_drug_metab_scale,
        oral_fa_scale: gi_oral_fa_scale,
    };

    let mut primary_drug_id: Option<String> = None;
    let mut primary_auc_fold: Option<f64> = None;
    let mut primary_occupancy_pct: Option<f64> = None;
    let mut sotalol_auc_fold: Option<f64> = None;
    let mut amiodarone_auc_fold: Option<f64> = None;
    let mut other_herg_auc_fold = 0.0_f64;
    let mut any_renal_toxicity = false;
    let mut any_hepatic_toxicity = false;
    let mut any_bbb_excluded = false;
    let mut ddi_max_auc_fold: Option<f64> = None;
    let mut ddi_major_alert = false;
    let mut warfarin_inr: Option<f64> = None;
    let mut clopidogrel_active_metabolite_fold: Option<f64> = None;

    let active_drug_scales: Vec<(&str, f64)> = req
        .drugs
        .iter()
        .filter_map(|d| {
            let eff = effective_drug_scale_at(d, req.observation_day());
            (eff > 0.0).then(|| (d.id.as_str(), ddi_drive(d, req.observation_day(), eff)))
        })
        .collect();
    for d in &req.drugs {
        let eff_dose_scale = effective_drug_scale_at(d, req.observation_day());
        if eff_dose_scale <= 0.0 {
            continue;
        }
        let (bp_opt, ddi, active_perps) = if active_drug_scales.len() > 1 {
            if let Some(bp) = pk_barrier::lookup_drug_biophysics(&d.id) {
                let is_oral = bp.is_oral_route();
                let (m, perps) = pk_barrier::compute_ddi_for_victim_at(
                    bp.id,
                    bp.cyp_pathway,
                    bp.pgp_efflux,
                    is_oral,
                    &active_drug_scales,
                    (&req.drugs, req.observation_day()),
                );
                (Some((bp, is_oral)), m, perps)
            } else {
                (None, pk_barrier::DdiModulation::none(), Vec::new())
            }
        } else {
            (None, pk_barrier::DdiModulation::none(), Vec::new())
        };
        if let Some(r) = pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
            &d.id,
            eff_dose_scale,
            primary_target_organ,
            &closed_loop,
            pgx,
            bbb_leakiness,
            stroma_pen,
            gut_fp,
            ddi,
        )? {
            if !active_perps.is_empty() {
                let mono_auc = pk_barrier::evaluate_catalog_drug_pk_pd_with_fg(
                    &d.id,
                    eff_dose_scale,
                    primary_target_organ,
                    &closed_loop,
                    pgx,
                    bbb_leakiness,
                    stroma_pen,
                    gut_fp,
                )?
                .map(|m| m.unbound_auc_fold)
                .unwrap_or(1.0)
                .max(1e-6);
                let net_ratio = r.unbound_auc_fold / mono_auc;
                let mut any_marginal_alert = false;
                let mut any_marginal_major = false;
                for perp in &active_perps {
                    let marginal_ratio = if let Some((bp, is_oral)) = bp_opt {
                        let without_p = pk_barrier::compute_ddi_excluding_perpetrator_at(
                            bp.id,
                            bp.cyp_pathway,
                            bp.pgp_efflux,
                            is_oral,
                            &active_drug_scales,
                            perp.perpetrator,
                            (&req.drugs, req.observation_day()),
                        );
                        if without_p.is_neutral() {
                            net_ratio
                        } else {
                            let without_p_auc = pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
                                &d.id,
                                eff_dose_scale,
                                primary_target_organ,
                                &closed_loop,
                                pgx,
                                bbb_leakiness,
                                stroma_pen,
                                gut_fp,
                                without_p,
                            )?
                            .map(|m| m.unbound_auc_fold)
                            .unwrap_or(mono_auc)
                            .max(1e-6);
                            r.unbound_auc_fold / without_p_auc
                        }
                    } else {
                        net_ratio
                    };
                    if (marginal_ratio - 1.0).abs() >= pk_barrier::DDI_ALERT_MIN_SHIFT {
                        any_marginal_alert = true;
                        if marginal_ratio >= 2.0 || marginal_ratio <= 0.50 {
                            any_marginal_major = true;
                        }
                    }
                }
                if any_marginal_alert {
                    let prev = ddi_max_auc_fold.unwrap_or(0.0);
                    if net_ratio > prev {
                        ddi_max_auc_fold = Some(net_ratio);
                    }
                    if any_marginal_major || net_ratio >= 2.0 || net_ratio <= 0.50 {
                        ddi_major_alert = true;
                    }
                }
            }
            let dose_scaled_exp = r.unbound_auc_fold * eff_dose_scale.max(0.0);
            match d.id.as_str() {
                "sotalol" => {
                    sotalol_auc_fold = Some(sotalol_auc_fold.unwrap_or(0.0) + dose_scaled_exp);
                }
                "amiodarone" => {
                    amiodarone_auc_fold = Some(amiodarone_auc_fold.unwrap_or(0.0) + dose_scaled_exp);
                }
                "osimertinib" | "sunitinib" => other_herg_auc_fold += 0.14 * dose_scaled_exp,
                "warfarin" => warfarin_inr = r.warfarin_inr,
                "clopidogrel" => clopidogrel_active_metabolite_fold = r.active_metabolite_fold,
                _ => {}
            }
            if primary_drug_id.is_none() {
                primary_drug_id = Some(r.drug_id.clone());
                primary_auc_fold = Some(r.unbound_auc_fold);
                if !pk_barrier::is_iv_probe(&r.drug_id) {
                    primary_occupancy_pct = Some(r.target_occupancy_pct);
                }
            }
            any_renal_toxicity |= r.renal_toxicity_flag;
            any_hepatic_toxicity |= r.hepatic_toxicity_flag;
            any_bbb_excluded |= r.bbb_excluded;
        }
    }
    if let Some(ref cd) = req.custom_drug {
        let is_oral = cd.is_oral_route();
        let (ddi, active_perps) = if !active_drug_scales.is_empty() {
            pk_barrier::compute_ddi_for_victim_at(
                &cd.name,
                &cd.cyp_pathway,
                cd.pgp_efflux,
                is_oral,
                &active_drug_scales,
                (&req.drugs, req.observation_day()),
            )
        } else {
            (pk_barrier::DdiModulation::none(), Vec::new())
        };
        let r = pk_barrier::evaluate_custom_drug_pk_pd_with_ddi(
            cd,
            primary_target_organ,
            &closed_loop,
            pgx,
            bbb_leakiness,
            stroma_pen,
            gut_fp,
            ddi,
        )?;
        if !active_perps.is_empty() {
            let mono_auc = pk_barrier::evaluate_custom_drug_pk_pd_with_fg(
                cd,
                primary_target_organ,
                &closed_loop,
                pgx,
                bbb_leakiness,
                stroma_pen,
                gut_fp,
            )?
            .unbound_auc_fold
            .max(1e-6);
            let net_ratio = r.unbound_auc_fold / mono_auc;
            let mut any_marginal_alert = false;
            let mut any_marginal_major = false;
            for perp in &active_perps {
                let without_p = pk_barrier::compute_ddi_excluding_perpetrator_at(
                    &cd.name,
                    &cd.cyp_pathway,
                    cd.pgp_efflux,
                    is_oral,
                    &active_drug_scales,
                    perp.perpetrator,
                    (&req.drugs, req.observation_day()),
                );
                let marginal_ratio = if without_p.is_neutral() {
                    net_ratio
                } else {
                    let without_p_auc = pk_barrier::evaluate_custom_drug_pk_pd_with_ddi(
                        cd,
                        primary_target_organ,
                        &closed_loop,
                        pgx,
                        bbb_leakiness,
                        stroma_pen,
                        gut_fp,
                        without_p,
                    )?
                    .unbound_auc_fold
                    .max(1e-6);
                    r.unbound_auc_fold / without_p_auc
                };
                if (marginal_ratio - 1.0).abs() >= pk_barrier::DDI_ALERT_MIN_SHIFT {
                    any_marginal_alert = true;
                    if marginal_ratio >= 2.0 || marginal_ratio <= 0.50 {
                        any_marginal_major = true;
                    }
                }
            }
            if any_marginal_alert {
                let prev = ddi_max_auc_fold.unwrap_or(0.0);
                if net_ratio > prev {
                    ddi_max_auc_fold = Some(net_ratio);
                }
                if any_marginal_major || net_ratio >= 2.0 || net_ratio <= 0.50 {
                    ddi_major_alert = true;
                }
            }
        }
        if primary_drug_id.is_none() {
            primary_drug_id = Some(r.drug_id.clone());
            primary_auc_fold = Some(r.unbound_auc_fold);
            primary_occupancy_pct = Some(r.target_occupancy_pct);
        }
        any_renal_toxicity |= r.renal_toxicity_flag;
        any_hepatic_toxicity |= r.hepatic_toxicity_flag;
        any_bbb_excluded |= r.bbb_excluded;
    }

    // Optional Section C & D clinical endpoints — evaluated ONLY when triggered in req.base (zero overhead otherwise!)
    let dka_active = req.systemic_clinical.t1d_insulin_deficiency > 0.0;
    let burn_active = req.systemic_clinical.thermal_burn_tbsa_pct > 0.0;
    let rhabdo_active = req.systemic_clinical.rhabdomyolysis_severity > 0.0;
    let systemic_needed = dka_active || burn_active || rhabdo_active;

    let qtc_active = req.inherited_qtc.is_some() || req.acute_clinical.herg_blocker_load > 0.0
        || (req.acute_clinical.serum_potassium_mmol_l - 4.2).abs() > 1e-6
        || sotalol_auc_fold.is_some()
        || amiodarone_auc_fold.is_some()
        || other_herg_auc_fold > 0.0
        || rhabdo_active
        || dka_active;
    let ards_active = req.acute_clinical.viral_pneumonia_severity > 0.0;
    let chemo_active = req.acute_clinical.chemo_cycle_day.is_some()
        || prep
            .all_drug_ids_owned
            .iter()
            .any(|d| d == "doxorubicin" || d == "5-FU" || d=="mercaptopurine");
    let acute_needed = qtc_active || ards_active || chemo_active;

    let mut dka_arterial_ph: Option<f64> = None;
    let mut burn_map_mmhg: Option<f64> = None;
    let mut rhabdo_egfr_ml_min: Option<f64> = None;
    let mut rhabdo_k_delta = 0.0_f64;
    let mut dka_ph_val = 7.40_f64;

    if systemic_needed {
        let all_drug_ids: Vec<&str> = prep.all_drug_ids_owned.iter().map(|s| s.as_str()).collect();
        let sys_out = systemic_clinical::evaluate_systemic_clinical(
            &req.systemic_clinical,
            is_male,
            req.horizon_days,
            req.exposures.chronic_hyperglycemia_mmol_l,
            closed_loop.albumin_g_dl,
            closed_loop.hct_fraction,
            closed_loop.gfr_ml_min,
            &all_drug_ids,
        );
        rhabdo_k_delta = sys_out.hyperkalemia_delta_meq_l;
        dka_ph_val = sys_out.dka_arterial_ph;
        if dka_active {
            dka_arterial_ph = Some(sys_out.dka_arterial_ph);
        }
        if burn_active {
            burn_map_mmhg = sys_out.json["thermal_burn"]["burn_map_mmhg"].as_f64();
        }
        if rhabdo_active {
            rhabdo_egfr_ml_min = Some(closed_loop.gfr_ml_min);
        }
    }

    let mut qtc_ms: Option<f64> = None;
    let mut ards_pf_ratio: Option<f64> = None;
    let mut anc_nadir: Option<f64> = None;

    if acute_needed {
        let all_drug_ids: Vec<&str> = prep.all_drug_ids_owned.iter().map(|s| s.as_str()).collect();
        let mut coh_chemo_eff = 0.0_f64;
        let mut coh_chemo_el: Option<f64> = None;
        let mut coh_any_chemo = false;
        for d in &req.drugs {
            if matches!(d.id.as_str(), "doxorubicin" | "5-FU" | "mercaptopurine") && d.dose_scale > 0.0 {
                coh_any_chemo = true;
                let eff = effective_drug_scale_at(d, req.observation_day())*pgx.marrow_scale(&d.id);
                if eff > coh_chemo_eff {
                    coh_chemo_eff = eff;
                }
                if eff > 0.0 && (d.start_day > 0.0 || req.observation_day() < 13.0) {
                    let el = (req.observation_day() - d.start_day).max(0.0);
                    coh_chemo_el = Some(coh_chemo_el.map_or(el, |cur| cur.min(el)));
                }
            }
        }
        let coh_chemo_dose = if coh_any_chemo {
            Some(coh_chemo_eff)
        } else if req.acute_clinical.chemo_cycle_day.is_some() {
            Some(1.0)
        } else {
            Some(0.0)
        };
        let acute_ctx = acute_clinical::AcuteClinicalContext {
            is_male,
            horizon_days: req.horizon_days,
            alcohol_drinks_day: req.exposures.alcohol_drinks_day,
            liver_albumin_g_dl: closed_loop.albumin_g_dl,
            heart_scar_fraction: heart_scar,
            lung_alveolar_integrity: lung_alv,
            lung_fev1_proxy_pct: lung_fev1,
            live_pao2_mmhg: closed_loop.pao2_mmhg,
            vessel_plaque_burden: prep.base_vessel_plaque_burden,
            vessel_plaque_instability: prep.base_vessel_plaque_instability,
            vessel_endothelial_integrity: prep.base_vessel_endothelial_integrity,
            kidney_egfr_ml_min: closed_loop.gfr_ml_min,
            sotalol_auc_fold,
            amiodarone_auc_fold,
            other_herg_auc_fold,
            rhabdo_k_delta_meq_l: rhabdo_k_delta,
            dka_arterial_ph: dka_ph_val,
            chemo_effective_dose: coh_chemo_dose,
            chemo_elapsed_days: coh_chemo_el,
        };
        let ac_out =
            acute_clinical::evaluate_with_qtc(&req.acute_clinical, &all_drug_ids, &acute_ctx, req.inherited_qtc);
        if qtc_active {
            qtc_ms = ac_out.json["heart_arrhythmia_and_thrombus"]["qtc_ms"].as_f64();
        }
        if ards_active {
            let fio2 = req.acute_clinical.fio2_fraction.clamp(0.21, 1.0);
            ards_pf_ratio = Some(closed_loop.pao2_mmhg / fio2);
        }
        if chemo_active {
            anc_nadir = ac_out.json["immune_sepsis_and_marrow"]["anc_nadir_1e9_l"].as_f64();
        }
    }

    // Section C neuro endpoints: gently modulate with per-patient hypoxia if smoking changed, else precomputed exact!
    let (ad_hippocampal_atrophy, pd_updrs_motor) =
        if (prep.base_ad_hippocampal_atrophy.is_some() || prep.base_pd_updrs_motor.is_some())
            && (smoking_changed || ards_active || req.drugs.iter().any(|d| pk_barrier::cns_drug(&d.id)))
        {
            let x = |sym: &str| -> f64 { prep.gene_map.get(sym).copied().unwrap_or(0.0) };
            let all_drug_ids: Vec<&str> = prep.all_drug_ids_owned.iter().map(|s| s.as_str()).collect();
            let stroke_ctx = brain_neuro::StrokeNeuroContext {
                has_stroke: !prep.strokes.is_empty(),
                stroke_count: prep.strokes.len(),
                first_reperfusion_delay_hours: prep
                    .strokes
                    .first()
                    .map(|s| s.reperfusion_delay_hours)
                    .unwrap_or(0.0),
                glial_scar_fraction: prep.base_brain_glial_scar,
                viable_neuron_fraction: prep.base_brain_viable_neuron,
                bbb_permeability: brain_bbb,
            };
            let bn = brain_neuro::simulate_exposure(
                &req.neuro,
                &prep.days,
                &all_drug_ids,
                &pk_barrier::brain_exposure(&req.drugs, req.horizon_days, &closed_loop, pgx,
                    brain_bbb, stroma_pen, gut_fp)?,
                closed_loop.pao2_mmhg,
                req.exposures.chronic_hyperglycemia_mmol_l,
                &stroke_ctx,
                &x,
            );
            (
                if prep.base_ad_hippocampal_atrophy.is_some() {
                    Some(bn.report.alzheimers.hippocampal_atrophy_fraction)
                } else {
                    None
                },
                if prep.base_pd_updrs_motor.is_some() {
                    Some(bn.report.parkinsons.updrs_motor_proxy)
                } else {
                    None
                },
            )
        } else {
            (prep.base_ad_hippocampal_atrophy, prep.base_pd_updrs_motor)
        };

    let gfr = closed_loop.gfr_ml_min;
    let (hepcidin, fgf23) = iron_heme::flux::instantaneous(&req.iron_heme, iron_heme::IronHemeContext {
        is_male, horizon_days:max_day, gfr_ml_min:gfr, epo_mu_ml:closed_loop.epo_mu_ml,
        sepsis_severity:0.,cancer_burden:0.,il6_gene_l2:prep.gene_map.get("IL6").copied().unwrap_or(0.),
        chemo_myelosuppression:0.,trauma_blood_loss_ml:0.,trauma_fracture_hematoma_ml:0.,
    });
    let normal = crate::renal_tubular::RenalInput::basal();
    let mut rates = crate::renal_tubular::Collection::new(
        req.excretion.renal().unwrap_or(&normal),is_male,gfr,1.);
    let urine = rates.advance(0.,60.,0.,0.);
    let acid = rates.finish(urine)["acid"]["net_acid_meq_min"].as_f64().ok_or("acid balance")?;
    let capacities = pk_barrier::capacities(&closed_loop,pgx.cyp3a4_activity,
        req.systemic_clinical.gut_cyp3a4_scale);
    let cl = capacities.capacity.get("tacrolimus").ok_or("missing clearance")?.hepatic_l_h;
    let (insulin,fev) = u5::cohort_endpoints(is_male,req.exposures.chronic_hyperglycemia_mmol_l,req.systemic_clinical.t1d_insulin_deficiency,
        gfr,lung_alv,lung_afib);
    Ok(FastPatientSummary {
        systems:[hepcidin,fgf23,urine,acid,prep.hepatic_tg_g,
            biliary_and_hepatic_detox::resting_salt(is_male),cl,insulin,fev],
        pao2_mmhg: closed_loop.pao2_mmhg,
        sao2_pct: closed_loop.sao2_pct,
        dlco_ml_min_mmhg: closed_loop.dlco_ml_min_mmhg,
        epo_mu_ml: closed_loop.epo_mu_ml,
        hct_fraction: closed_loop.hct_fraction,
        fev1_proxy_pct: lung_fev1,
        lvef_proxy_pct: heart_lvef,
        egfr_ml_min: closed_loop.gfr_ml_min,
        albumin_g_dl: closed_loop.albumin_g_dl,
        liver_fibrosis_scar: liver_scar,
        primary_drug_id,
        primary_auc_fold,
        primary_occupancy_pct,
        any_renal_toxicity,
        any_hepatic_toxicity,
        any_bbb_excluded,
        ad_hippocampal_atrophy,
        pd_updrs_motor,
        qtc_ms,
        ards_pf_ratio,
        anc_nadir,
        dka_arterial_ph,
        burn_map_mmhg,
        rhabdo_egfr_ml_min,
        ddi_max_auc_fold,
        ddi_major_alert,
        trauma_map_mmhg,
        trauma_icp_mmhg,
        trauma_cpp_mmhg,
        trauma_blood_loss_ml,
        trauma_atls_class,
        fracture_healing_fraction,
        trauma_fractured,
        warfarin_inr,
        clopidogrel_active_metabolite_fold,
    })
}

// Whole-body APIs have no unknown_genes output. Reject unsupported symbols here
// while leaving the standalone research API's discovery semantics intact.
fn split_expression_inputs(
    eng: &ResearchEngine,
    genes: &BTreeMap<String, f64>,
) -> Result<(BTreeMap<String, f64>, BTreeMap<String, f64>), String> {
    let mut graph = BTreeMap::new();
    let mut native = BTreeMap::new();
    for (key, &fold) in genes {
        let symbol = key.trim().to_ascii_uppercase();
        let previous = if brain_neuro::NEURO_NATIVE_GENES.contains(&symbol.as_str()) {
            native.insert(symbol.clone(), neuro_native_log2_fc(fold))
        } else if eng.has_gene(&symbol) {
            graph.insert(symbol.clone(), fold)
        } else {
            return Err(format!("unknown living_body expression gene '{key}'"));
        };
        if previous.is_some() {
            return Err(format!("invalid or duplicate gene fold: {symbol}"));
        }
    }
    Ok((graph, native))
}

// Nonnegative native inputs are expression ratios. Zero belongs on the
// same saturation plateau as arbitrarily small positive ratios. Negative
// inputs retain the legacy signed log2 convention.
fn neuro_native_log2_fc(v: f64) -> f64 {
    if v < 0.0 {
        v.max(-4.0)
    } else {
        v.clamp(1.0 / 16.0, 16.0).log2()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn b124_checkpoint_decimal_survives_one_native_value_relay() {
        // Sensor encountered while resuming a multi-interval daily routine.
        let raw = "1.0679984062472082e-7";
        let exact = raw.parse::<f64>().unwrap();
        let relay = serde_json::from_str::<Value>(raw).unwrap();
        let second = serde_json::from_str::<f64>(&relay.to_string()).unwrap();
        for observed in [exact, relay.as_f64().unwrap(), second] {
            assert!(stock_matches_wire(observed, exact, raw));
        }
        for edited in [0., f64::from_bits(exact.to_bits() - 1),
            f64::from_bits(second.to_bits() + 1), f64::INFINITY] {
            assert!(!stock_matches_wire(edited, exact, raw));
        }
        assert!(!stock_matches_wire(f64::INFINITY, f64::INFINITY, "inf"));
    }

    #[test]
    fn native_expression_zero_is_the_lower_saturation_limit() {
        for ratio in [-0.0, 0.0, f64::MIN_POSITIVE, 1e-9, 1e-6, 1.0 / 16.0] {
            assert_eq!(neuro_native_log2_fc(ratio), -4.0);
        }
        for (v, expected) in [
            (-5.0, -4.0), (-0.5, -0.5), (0.125, -3.0), (0.5, -1.0),
            (1.0, 0.0), (2.0, 1.0), (32.0, 4.0),
        ] {
            assert_eq!(neuro_native_log2_fc(v), expected);
        }
    }

    #[test]
    fn reserve_attenuates_elastase_in_full_and_fast_paths() {
        for subject in ["female_ref", "male_ref"] {
            for smoke in [false, true] {
                let run = |pi: &str| {
                    let req: LivingBodyRequest = serde_json::from_value(json!({
                        "subject":subject, "exposures":{"active_smoker":smoke},
                        "reserve_v2":{"active":true,"respiratory":{"serpina1":pi}}
                    })).unwrap();
                    let exp = req.reserve_exposures();
                    let gene = |_: &str| 0.0;
                    let full = simulate_lungs(&exp, &[0.0, 365.0], &gene, None, None);
                    let fast = simulate_lungs_end_only(&exp, 365.0, &gene);
                    (full.end_state.alveolar_integrity, fast.alveolar_integrity)
                };
                let mm = run("MM");
                let zz = run("ZZ");
                let null = run("NullNull");
                assert!(mm.0 > zz.0 && zz.0 > null.0);
                assert!(mm.1 > zz.1 && zz.1 > null.1);
                assert!((zz.0 - zz.1).abs() < 0.001);
            }
        }
    }

    #[test]
    fn reduced_pressure_load_preserves_coupled_rk4() {
        // An event beyond the horizon keeps the full RK4 branch selected
        // without changing any pre-event equation.
        let later = [ValidatedMiEvent { day: 4000., territory_idx: 0,
            territory_name: TERRITORY_NAMES[0], occlusion_fraction: 1.,
            reperfusion_delay_hours: 4. }];
        for drugs in [&[][..], &["lisinopril","empagliflozin"][..]] {
            for load in [0.01, 0.0894, 0.5, 1.] {
                for horizon in [1., 30.5, 180.25, 365., 1825.047, 3650.] {
                    let days = build_time_grid(horizon, &[], &[], None, None);
                    let run = |mi:&[ValidatedMiEvent]| integrate_heart(
                        mi, &days, drugs, load, &|_| 0., None, None, None).end_state;
                    let a = run(&[]);
                    let b = run(&later);
                    for (x,y) in [(a.remote_fibrosis,b.remote_fibrosis),
                        (a.border_zone_hypertrophy,b.border_zone_hypertrophy),
                        (a.ventricular_dilation_index,b.ventricular_dilation_index),
                        (a.lvef_proxy_pct(), b.lvef_proxy_pct())] {
                        assert!((x-y).abs() < 1e-12, "{horizon} d {load} {x} vs {y}");
                    }
                }
            }
        }
    }

    fn load_engine() -> ResearchEngine {
        let g = include_str!("../../../../data/routes/research/research_graph.json");
        let c = include_str!("../../../../data/routes/research/signatures_and_drugs.json");
        ResearchEngine::from_json(g, c).unwrap()
    }

    #[test]
    fn inherited_qtc_ambiguous_restore_never_changes_route() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let call = |gene: &str, raw: &str| json!({
                "person_id":"synthetic-probe", "profile_version":"v1", "gene":gene,
                "raw_call":raw, "phase":"explicitly_resolved_diplotype",
                "method":"wgs_clinical", "confidence":0.99, "quality_status":"pass",
                "source":"synthetic", "call_status":"called", "observed_at_us":1, "known_at_us":1
            });
            let make = |calls: Vec<Value>| json!({"subject":subject,"person_id":"synthetic-probe",
                "profile_version":"v1","inherited_calls":calls});
            let wire = |p: &Value, cp: &Value, seconds: f64| json!({
                "subject":subject,"emit_checkpoint":true,"elapsed_seconds":seconds,
                "genetic_profile":p,"checkpoint":cp
            }).to_string();
            let fresh = |p: &Value| step_json(&eng,&wire(p,&Value::Null,120.)).unwrap();
            for (gene, token, generic) in [
                ("KCNQ1","lqt1_lof","het_lof"), ("KCNH2","lqt2_lof","pathogenic"),
                ("SCN5A","lqt3_gof","gof")
            ] {
                let explicit = call(gene,token);
                let mut both = explicit.clone();
                both["supplied_phenotype"] = json!(generic);
                let supplied = |v:&str| {
                    let mut c = call(gene,v);
                    c.as_object_mut().unwrap().remove("raw_call");
                    c["supplied_phenotype"] = json!(v);
                    c
                };
                // Same canonical token in each pair, distinct eligibility.
                // The untagged checkpoint is produced by the live engine,
                // without modifying the saved genotype or any other field.
                for (active, inactive) in [
                    (make(vec![explicit.clone()]),make(vec![both])),
                    (make(vec![supplied(token)]),make(vec![supplied(generic)])),
                ] {
                    let tagged = fresh(&active);
                    let untagged = fresh(&inactive);
                    let on = &tagged["life_checkpoint"];
                    let off = &untagged["life_checkpoint"];
                    assert_ne!(on["genetics_digest"],off["genetics_digest"]);
                    assert_ne!(tagged["ecg"]["qt"],untagged["ecg"]["qt"]);
                    assert_eq!(tagged["genetic_profile_scope"]["qtc_baseline_input"]["gene"],gene);
                    assert_eq!(untagged["genetic_profile_scope"]["annotation_only"],json!([gene]));
                    for (p, valid, other, code) in [
                        (&active,on,off,"QT_ROUTE_UNVERIFIED"),
                        (&inactive,off,on,"QT_ROUTE_MISMATCH"),
                    ] {
                        let wrong = wire(p,other,0.);
                        let error = step_string(&eng,&wrong).unwrap_err();
                        assert!(error.contains(code) && error.contains("fresh episode"),"{error}");
                        assert_eq!(micro_pk_profile_json(&eng,&wrong,"sotalol").unwrap_err(),error);
                        assert_eq!(step_json(&eng,&wire(p,other,60.)).unwrap_err(),error);
                        let restored = step_json(&eng,&wire(p,valid,60.)).unwrap();
                        let direct = step_json(&eng,&wire(p,&Value::Null,180.)).unwrap();
                        assert_eq!(restored["ecg"],direct["ecg"]);
                        assert_eq!(restored["genetic_profile_scope"],direct["genetic_profile_scope"]);
                        assert_eq!(restored["life_checkpoint"]["genetics_digest"],valid["genetics_digest"]);
                    }
                }
                let p = make(vec![explicit.clone()]);
                let other = if gene=="KCNQ1" { call("KCNH2","lqt2_lof") } else { call("KCNQ1","lqt1_lof") };
                let mixed = make(vec![explicit.clone(),other.clone()]);
                let reversed = make(vec![other,explicit.clone()]);
                let multi = fresh(&mixed);
                let cp = &multi["life_checkpoint"];
                assert!(multi["genetic_profile_scope"]["qtc_baseline_input"].is_null());
                assert_eq!(step_json(&eng,&wire(&reversed,cp,0.)).unwrap()["ecg"],multi["ecg"]);
                let single = fresh(&p);
                for (new_profile, saved) in [
                    (&p,cp), (&mixed,&single["life_checkpoint"]),
                    (&make(vec![explicit,call("PKD1","truncating")]),cp)
                ] {
                    let error = step_json(&eng,&wire(new_profile,saved,0.)).unwrap_err();
                    assert!(error.contains("inherited genetics mismatch") && !error.contains("QT_ROUTE"));
                }
            }
        }
    }

    #[test]
    fn inherited_cortical_threshold_history_and_controls() {
        let eng = load_engine();
        for subject in ["female_ref","male_ref"] {
            let call = |gene: &str, raw: &str| json!({
                "person_id":"probe","profile_version":"v1","gene":gene,"raw_call":raw,
                "phase":"explicitly_resolved_diplotype","method":"wgs_clinical",
                "confidence":0.99,"quality_status":"pass","source":"synthetic","call_status":"called"
            });
            let run = |calls: Vec<Value>, site: &str, energy: f64, days: f64, cp: &Value| {
                let mut q = json!({"subject":subject,"horizon_days":days,"emit_checkpoint":true,"checkpoint":cp});
                if !calls.is_empty() {
                    q["genetic_profile"] = json!({"subject":subject,"person_id":"probe",
                        "profile_version":"v1","inherited_calls":calls});
                }
                if !site.is_empty() {
                    q["trauma"] = json!({"blunt_impact":{"site":site,"energy_joules":energy,"immobilized":true}});
                }
                step_json(&eng,&q.to_string())
            };
            let fresh = |calls:Vec<Value>| run(calls,"tibia",100.,1.,&Value::Null).unwrap();
            let base = fresh(vec![]);
            let b = &base["trauma_biomechanics"]["blunt_impact"];
            assert_eq!(b["fractured"],false);
            for (gene,label,scale) in [
                ("COL1A1","oi_type_3_4",0.32),("COL1A2","oi_type_3_4",0.32),
                ("LRP5","oppg_lof",0.42),("COL1A1","oi_type_1",0.55),
            ] {
                let c = call(gene,label);
                let p = json!({"subject":subject,"person_id":"probe","profile_version":"v1",
                    "inherited_calls":[c.clone()]});
                let profile = crate::genetic_profile::genetic_profile_evaluate_json(
                    &json!({"profile":p}).to_string()).unwrap();
                let row = &profile["panel_summary"]["inherited_blood_and_bone"][0];
                assert_eq!(row["living_body_route"],"annotation_only");
                assert_eq!(row["conditional_cortical_input"]["cortical_fracture_threshold_multiplier"],scale);
                let reference = fresh(vec![call(gene,"REF")]);
                assert_eq!(reference["trauma_biomechanics"],base["trauma_biomechanics"]);
                let alt = fresh(vec![c.clone()]);
                let x = &alt["trauma_biomechanics"]["blunt_impact"];
                let threshold = b["cortical_fracture_threshold_mpa"].as_f64().unwrap();
                assert!((x["cortical_fracture_threshold_mpa"].as_f64().unwrap()-threshold*scale).abs()<1e-12);
                assert_eq!(x["peak_cortical_stress_mpa"],b["peak_cortical_stress_mpa"]);
                assert_eq!(x["fractured"],true);
                assert!(x["repair"].is_object());
                assert_eq!(x["cortical_threshold_input"]["gene"],gene);
                assert_eq!(x["cortical_threshold_input"],row["conditional_cortical_input"]);
                assert_eq!(x["cortical_threshold_input"],alt["genetic_profile_scope"]["cortical_threshold_input"]);
                assert_eq!(alt["genetic_profile_scope"]["annotation_only"],json!([]));
                println!("{subject} {gene} {label}: threshold {threshold} -> {}, stress {}, repair {}",
                    x["cortical_fracture_threshold_mpa"],x["peak_cortical_stress_mpa"],x["healing_phase"]);
                let cp = &alt["life_checkpoint"];
                assert!(cp["fracture_history"].is_object() && cp["genetics_digest"].is_string());
                let read = run(vec![c.clone()],"",0.,0.,cp).unwrap();
                assert_eq!(&read["trauma_biomechanics"]["blunt_impact"],x);
                let split = run(vec![c.clone()],"",0.,6.,&read["life_checkpoint"]).unwrap();
                let whole = run(vec![c.clone()],"tibia",100.,7.,&Value::Null).unwrap();
                assert_eq!(split["trauma_biomechanics"]["blunt_impact"],whole["trauma_biomechanics"]["blunt_impact"]);
                assert!(run(vec![],"",0.,0.,cp).is_err());
                assert!(run(vec![call(gene,"REF")],"",0.,0.,cp).is_err());
                assert!(run(vec![c.clone()],"tibia",101.,0.,cp).is_err());
                let duplicate = fresh(vec![c.clone(),c.clone()]);
                assert_eq!(&duplicate["trauma_biomechanics"]["blunt_impact"],x);
                for (site,e) in [("soft_tissue",100.),("tibia",0.)] {
                    let ctl = run(vec![],site,e,1.,&Value::Null).unwrap();
                    let test = run(vec![c.clone()],site,e,1.,&Value::Null).unwrap();
                    assert_eq!(ctl["trauma_biomechanics"],test["trauma_biomechanics"]);
                    assert_eq!(test["genetic_profile_scope"]["annotation_only"],json!([gene]));
                }
            }
            let a = call("COL1A1","oi_type_3_4");
            // Same typed call and canonical identifier, but one supplied
            // label is generic. It must not authorize the conditional route.
            let mut alias = a.clone();
            alias["supplied_phenotype"] = json!("pathogenic");
            let inactive = run(vec![alias.clone()],"",0.,1.,&Value::Null).unwrap();
            let eligible = run(vec![a.clone()],"",0.,1.,&Value::Null).unwrap();
            assert!(run(vec![a.clone()],"tibia",100.,1.,&inactive["life_checkpoint"])
                .unwrap_err().contains("CORTICAL_ROUTE_UNVERIFIED"));
            assert!(run(vec![alias],"tibia",100.,1.,&eligible["life_checkpoint"])
                .unwrap_err().contains("inherited genetics mismatch"));
            let mut unresolved = a.clone();
            unresolved["confidence"] = json!(0.2);
            assert!(run(vec![unresolved],"tibia",100.,1.,&Value::Null).is_err());
            let mut spoof = a.clone();
            spoof["measured_factor_activity_pct"] = json!(100.);
            assert!(run(vec![spoof],"tibia",100.,1.,&Value::Null).is_err());
            for calls in [vec![call("COL1A1","pathogenic")], vec![call("LRP5","lof")],
                          vec![a.clone(),call("COL1A2","oi_type_3_4")],
                          vec![a.clone(),call("LRP5","oppg_lof")]] {
                let r = fresh(calls);
                assert_eq!(r["trauma_biomechanics"],base["trauma_biomechanics"]);
                assert!(r["genetic_profile_scope"]["cortical_threshold_input"].is_null());
            }
            assert!(run(vec![a.clone(),call("COL1A1","REF")],"tibia",100.,1.,&Value::Null).is_err());
            let mixed = fresh(vec![a.clone(),call("F9","severe"),call("F8","REF")]);
            assert_eq!(mixed["coagulation"]["factor_kinetics"]["ix"],0.005);
            assert_eq!(mixed["genetic_profile_scope"]["annotation_only"],json!(["F8"]));
            assert_eq!(mixed["trauma_biomechanics"]["blunt_impact"]["fractured"],true);
            let high = run(vec![call("LRP5","hbm_gof")],"femur",400.,1.,&Value::Null).unwrap();
            let normal = run(vec![],"femur",400.,1.,&Value::Null).unwrap();
            assert_eq!(high["trauma_biomechanics"]["blunt_impact"]["fractured"],false);
            assert_eq!(normal["trauma_biomechanics"]["blunt_impact"]["fractured"],true);
            assert!(high["life_checkpoint"]["fracture_history"].is_null());
        }
    }

    #[test]
    fn inherited_ix_assay_identity_and_relative_turnover() {
        let eng = load_engine();
        for subject in ["female_ref","male_ref"] {
            let call = |gene: &str, raw: &str| json!({
                "person_id":"probe","profile_version":"v1","gene":gene,"raw_call":raw,
                "phase":"explicitly_resolved_diplotype","method":"wgs_clinical",
                "confidence":0.99,"quality_status":"pass","source":"synthetic","call_status":"called"
            });
            let profile = |calls: Vec<Value>| json!({
                "subject":subject,"person_id":"probe","profile_version":"v1","inherited_calls":calls
            });
            let run = |p: &Value, cp: &Value, days: f64, reserve: f64| {
                step_json(&eng,&json!({"subject":subject,"genetic_profile":p,
                    "horizon_days":days,"checkpoint":cp,"emit_checkpoint":true,
                    "coagulation":{"enabled":true,"elapsed_min":30,"contact_injury_drive":1.,
                                   "hepatic_synthetic_reserve":reserve}}).to_string())
            };
            let fresh = |p: &Value| run(p,&Value::Null,1.,1.).unwrap();
            let normal = profile(vec![call("F9","REF")]);
            let base = fresh(&normal);
            assert_eq!(fresh(&Value::Null)["coagulation"],base["coagulation"]);
            let severe = profile(vec![call("F9","severe")]);
            let direct = fresh(&severe);
            let active = &direct["coagulation"];
            let mut prev = base["coagulation"]["peak_thrombin_nm"].as_f64().unwrap();
            println!("{subject} REF peak {prev}");
            for (raw,pct) in [("mild",15.),("moderate",3.),("severe",0.5)] {
                let p = profile(vec![call("F9",raw)]);
                let r = fresh(&p);
                let ev = crate::genetic_profile::genetic_profile_evaluate_json(
                    &json!({"profile":p}).to_string()).unwrap();
                let panel = &ev["panel_summary"]["inherited_blood_and_bone"][0];
                assert_eq!(panel["living_body_route"],"factor_ix_baseline_input");
                assert_eq!(panel["clinical_effects"]["factor_ix_activity_pct"],pct);
                assert_eq!(ev["genetic_profile_scope"],r["genetic_profile_scope"]);
                let c = &r["coagulation"];
                assert_eq!(c["factor_kinetics"]["ix"],pct/100.);
                assert_eq!(c["inr"],base["coagulation"]["inr"]);
                let peak = c["peak_thrombin_nm"].as_f64().unwrap();
                println!("{subject} {raw} IX {} peak {peak} INR {}",pct/100.,c["inr"]);
                assert!(peak > 0. && peak < prev);
                prev = peak;
            }
            let twice = profile(vec![call("F9","severe"),call("F9","severe")]);
            assert_eq!(&fresh(&twice)["coagulation"],active);
            let mut stated = call("F9","severe");
            stated.as_object_mut().unwrap().remove("raw_call");
            stated["supplied_phenotype"] = json!("severe_haemophilia_b");
            assert_eq!(&fresh(&profile(vec![stated]))["coagulation"],active);
            let both = fresh(&profile(vec![call("KCNH2","lqt2_lof"),call("F9","severe")]));
            assert_eq!(&both["coagulation"],active);
            assert_eq!(both["genetic_profile_scope"]["qtc_baseline_input"]["gene"],"KCNH2");
            let mut assay = call("F9","severe");
            assay["measured_factor_activity_pct"] = json!(0.5);
            let measured = profile(vec![assay]);
            let mut viii = call("F8","REF");
            viii["measured_factor_activity_pct"] = json!(100.);
            let joint = profile(vec![viii, call("F9","severe")]);
            let host = fresh(&joint);
            let evaluator = crate::genetic_profile::genetic_profile_evaluate_json(
                &json!({"profile":joint}).to_string()).unwrap();
            assert_eq!(host["coagulation"], base["coagulation"]);
            assert_eq!(host["genetic_profile_scope"], evaluator["genetic_profile_scope"]);
            assert!(host["genetic_profile_scope"]["factor_ix_scope"].as_str().unwrap().contains("100%"));
            for p in [&measured,&profile(vec![call("F9",if subject=="male_ref" {"hemizygous"} else {"carrier"})]),
                      &profile(vec![call("F8","severe"),call("F9","severe")])] {
                let r = fresh(p);
                assert_eq!(r["coagulation"],base["coagulation"]);
                assert!(r["genetic_profile_scope"]["factor_ix_baseline_input"].is_null());
            }
            for p in [profile(vec![call("F9","severe"),call("F9","mild")]),
                      profile(vec![call("F9","unknown")])] {
                assert!(run(&p,&Value::Null,1.,1.).is_err());
            }
            let cp = &direct["life_checkpoint"];
            assert!(cp["genetics_digest"].is_string());
            for p in [&normal,&Value::Null,&measured,&profile(vec![call("F9","moderate")])] {
                assert!(run(p,cp,0.,1.).unwrap_err().contains("inherited genetics"));
            }
            // A matched assay has the same historical phenotype token,
            // but lacks the route token. Reject both restore directions.
            assert!(run(&severe,&fresh(&measured)["life_checkpoint"],0.,1.).unwrap_err()
                .contains("IX_ROUTE_UNVERIFIED"));
            assert_eq!(&run(&severe,cp,0.,1.).unwrap()["coagulation"]["factor_kinetics"]["ix"],
                       &active["factor_kinetics"]["ix"]);
            let mut uncertain = call("F9","severe");
            uncertain["confidence"] = json!(0.2);
            assert!(run(&profile(vec![uncertain]),&Value::Null,1.,1.).is_err());
            let spoof = json!({"subject":subject,"coagulation":{"inherited_ix":{"activity_pct":0.5}}});
            assert!(step_json(&eng,&spoof.to_string()).is_err());
            let low = run(&severe,&Value::Null,1.,0.5).unwrap();
            let control = run(&normal,&Value::Null,1.,0.5).unwrap();
            let split = run(&severe,&Value::Null,0.375,0.5).unwrap();
            let tail = run(&severe,&split["life_checkpoint"],0.625,0.5).unwrap();
            let ix = |r:&Value| r["coagulation"]["factor_kinetics"]["ix"].as_f64().unwrap();
            assert!(ix(&control)<1.);
            assert_eq!(ix(&low),0.005*ix(&control));
            assert_eq!(low["coagulation"],tail["coagulation"]);
            assert_eq!(low["coagulation"]["inr"],control["coagulation"]["inr"]);
            let recovered = run(&severe,&low["life_checkpoint"],1.,1.).unwrap();
            let matched = run(&normal,&control["life_checkpoint"],1.,1.).unwrap();
            assert_eq!(ix(&recovered),0.005*ix(&matched));
            assert!(ix(&recovered)>ix(&low));
        }
    }

    #[test]
    fn inherited_qtc_public_pair_footprint() {
        let eng = load_engine();
        let panel: Vec<[String; 3]> = serde_json::from_str(
            include_str!("../../../../tools/live_scorecard/inherited.json")
        ).unwrap();
        assert_eq!(panel.len(), 16);
        for subject in ["female_ref","male_ref"] {
            for [gene, reference, alternative] in &panel {
                let run = |raw: &str, drug: bool| {
                    let mut q = json!({"subject":subject,"horizon_days":30,"genetic_profile":{
                        "person_id":"synthetic-probe","profile_version":"v1","subject":subject,
                        "inherited_calls":[{"person_id":"synthetic-probe","profile_version":"v1",
                            "gene":gene,"raw_call":raw,"alleles":[],"phase":"explicitly_resolved_diplotype",
                            "method":"wgs_clinical","confidence":0.99,"quality_status":"pass",
                            "source":"lab","call_status":"called","observed_at_us":1,"known_at_us":1}]
                    }});
                    if drug { q["drugs"]=json!([{"id":"sotalol"}]); }
                    step_json(&eng, &q.to_string()).unwrap()
                };
                let active = matches!(gene.as_str(), "KCNQ1" | "KCNH2" | "SCN5A");
                for drug in [false,true] {
                    if drug && gene!="KCNH2" { continue; }
                    let a=run(reference,drug);
                    let b=run(alternative,drug);
                    if gene == "F9" {
                        // The original day-30 pair now changes exactly one
                        // activity plus the two public route disclosures.
                        let mut expected = a.clone();
                        assert_eq!(a["coagulation"]["factor_kinetics"]["ix"],1.);
                        assert_eq!(a["genetic_profile_scope"]["annotation_only"],json!(["F9"]));
                        assert_eq!(b["genetic_profile_scope"]["annotation_only"],json!([]));
                        let ix = json!({"gene":"F9","factor_ix_activity_pct":0.5,"evidence":"illustrative"});
                        assert_eq!(b["genetic_profile_scope"]["factor_ix_baseline_input"],ix);
                        expected["coagulation"]["factor_kinetics"]["ix"] = json!(0.005);
                        expected["coagulation"]["factor_ix_baseline_input"] = ix;
                        expected["genetic_profile_scope"] = b["genetic_profile_scope"].clone();
                        assert!(expected == b, "unexpected F9 footprint in {subject}");
                        continue;
                    }
                    if !active {
                        assert!(a==b,"unexpected change for {gene} in {subject}");
                        continue;
                    }
                    let qt = |v: &Value| v["ecg"]["qtc_fridericia_ms"].as_f64().unwrap();
                    println!("{subject} {gene} sotalol={drug} QTc {} -> {} ms",qt(&a),qt(&b));
                    assert!(qt(&b)>qt(&a));
                    assert_eq!(a.as_object().unwrap().len(),b.as_object().unwrap().len());
                    for (key,value) in a.as_object().unwrap() {
                        assert_eq!(value != &b[key], matches!(key.as_str(),
                            "acute_clinical" | "ecg" | "genetic_profile_scope"),"{subject} {gene} {key}");
                    }
                }
            }
        }
    }

    #[test]
    fn inherited_qtc_single_baseline_and_checkpoint() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let call = |gene: &str, raw: &str| json!({
                "person_id":"probe","profile_version":"v1","gene":gene,"raw_call":raw,
                "phase":"explicitly_resolved_diplotype","method":"wgs_clinical",
                "confidence":0.99,"quality_status":"pass","source":"synthetic","call_status":"called"
            });
            let profile = |calls: Vec<Value>| json!({
                "subject":subject,"person_id":"probe","profile_version":"v1","inherited_calls":calls
            });
            let run = |p: &Value, seconds: f64, cp: &Value, drugs: Value| {
                step_json(&eng, &json!({"subject":subject,"genetic_profile":p,
                    "elapsed_seconds":seconds,"checkpoint":cp,"emit_checkpoint":true,
                    "drugs":drugs}).to_string())
            };
            let baseline = run(&Value::Null, 120., &Value::Null, json!([])).unwrap();
            for (gene, raw, shift) in [("KCNQ1","lqt1_lof",48.), ("KCNH2","lqt2_lof",55.),
                                       ("SCN5A","lqt3_gof",62.)] {
                let p = profile(vec![call(gene,raw)]);
                let normal = profile(vec![call(gene,"REF")]);
                let eval = crate::genetic_profile::genetic_profile_evaluate_json(
                    &json!({"profile":p}).to_string()).unwrap();
                let row = &eval["panel_summary"]["cardiac_electrophysiology"][0];
                assert_eq!(row["living_body_route"], "qtc_baseline_input");
                assert_eq!(row["clinical_effects"]["baseline_qtc_delta_ms"], shift);
                for drugs in [json!([]),json!([{"id":"sotalol"}])] {
                    let a = run(&normal,120.,&Value::Null,drugs.clone()).unwrap();
                    let b = run(&p,120.,&Value::Null,drugs.clone()).unwrap();
                    let x = &a["acute_clinical"]["heart_arrhythmia_and_thrombus"];
                    let y = &b["acute_clinical"]["heart_arrhythmia_and_thrombus"];
                    if drugs == json!([]) {
                        assert_eq!(a["ecg"], baseline["ecg"]);
                        assert_eq!(a["acute_clinical"], baseline["acute_clinical"]);
                    } else {
                        assert!(x["delta_qtc_ms"].as_f64().unwrap()>0.);
                    }
                    assert_eq!(a["genetic_profile_scope"]["annotation_only"], json!([gene]));
                    assert_eq!(b["genetic_profile_scope"],eval["genetic_profile_scope"]);
                    assert_eq!(y["qtc_baseline_input"],json!({
                        "gene":gene,"baseline_qtc_delta_ms":shift,"evidence":"illustrative"
                    }));
                    for field in ["qtc_baseline_ms","qtc_ms"] {
                        assert!((y[field].as_f64().unwrap()-x[field].as_f64().unwrap()-shift).abs()<1e-9);
                    }
                    for field in ["herg_block_fraction","delta_qtc_ms","effective_serum_k_mmol_l"] {
                        assert_eq!(x[field],y[field]);
                    }
                    assert_eq!(a["drug_pk_pd"],b["drug_pk_pd"]);
                    let qt = |v:&Value| v["ecg"]["qtc_fridericia_ms"].as_f64().unwrap();
                    // ECG memory stores RR in integer microseconds. Fridericia
                    // uses the unrounded beat interval for its denominator.
                    let rr = a["ecg"]["rr"].as_f64().unwrap();
                    assert_eq!(b["ecg"]["rr"],a["ecg"]["rr"]);
                    let rr_us = (rr * 1000.).round();
                    let expected_shift = shift * (rr_us / (1000. * rr)).cbrt();
                    assert!((qt(&b)-qt(&a)-expected_shift).abs()<1e-9,
                        "{subject} {gene} {drugs} {} vs {expected_shift}",qt(&b)-qt(&a));
                    assert_ne!(a["ecg"]["trace_uv"],b["ecg"]["trace_uv"]);
                }
                let first = run(&p,31.25,&Value::Null,json!([])).unwrap();
                let cp = &first["life_checkpoint"];
                let read = run(&p,0.,cp,json!([])).unwrap();
                let resumed = run(&p,88.75,&read["life_checkpoint"],json!([])).unwrap();
                let direct = run(&p,120.,&Value::Null,json!([])).unwrap();
                assert_eq!(read["ecg"],first["ecg"]);
                assert_eq!(resumed["ecg"],direct["ecg"]);
                assert_eq!(resumed["genetic_profile_scope"],direct["genetic_profile_scope"]);
                assert_eq!(resumed["acute_clinical"]["heart_arrhythmia_and_thrombus"],
                    direct["acute_clinical"]["heart_arrhythmia_and_thrombus"]);
                assert!(cp["genetics_digest"].is_string());
                for other in [Value::Null,normal,profile(vec![call(gene,raw),call("PKD1","REF")])] {
                    assert!(run(&other,0.,cp,json!([])).unwrap_err().contains("inherited genetics"));
                }
                let twice = profile(vec![call(gene,raw),call(gene,raw)]);
                assert_eq!(run(&twice,120.,&Value::Null,json!([])).unwrap()["ecg"],direct["ecg"]);
                for other in ["PKD1", if gene == "KCNH2" { "KCNQ1" } else { "KCNH2" }] {
                    let panel = profile(vec![call(other,"REF"),call(gene,raw)]);
                    let combined = run(&panel,120.,&Value::Null,json!([])).unwrap();
                    assert_eq!(combined["ecg"],direct["ecg"]);
                    assert_eq!(combined["genetic_profile_scope"]["annotation_only"], json!([other]));
                    let report = crate::genetic_profile::genetic_profile_evaluate_json(
                        &json!({"profile":panel}).to_string()).unwrap();
                    assert_eq!(report["genetic_profile_scope"],combined["genetic_profile_scope"]);
                    for group in report["panel_summary"].as_object().unwrap().values() {
                        for r in group.as_array().unwrap() {
                            assert_eq!(r["living_body_route"], if r["gene"] == gene {
                                "qtc_baseline_input"
                            } else { "annotation_only" });
                        }
                    }
                }
                let mut supplied = call(gene,raw);
                supplied.as_object_mut().unwrap().remove("raw_call");
                supplied["supplied_phenotype"] = json!(raw);
                let stated = run(&profile(vec![supplied]),120.,&Value::Null,json!([])).unwrap();
                assert_eq!(stated["ecg"],direct["ecg"]);
            }
            for calls in [
                vec![call("KCNH2","pathogenic")],vec![call("SCN5A","brugada_lof")],
                vec![call("SCN5A","GOF")],vec![call("KCNQ1","het_lof")],
                vec![call("KCNH2","LQT2"),call("KCNQ1","LQT1")],
            ] {
                let r = run(&profile(calls),120.,&Value::Null,json!([])).unwrap();
                assert!(r["genetic_profile_scope"]["qtc_baseline_input"].is_null());
                assert_eq!(r["ecg"],baseline["ecg"]);
            }
            let invalid = profile(vec![call("KCNH2","unknown")]);
            assert!(run(&invalid,120.,&Value::Null,json!([])).is_err());
        }
    }

    #[test]
    fn ace_qt_respects_off_grid_onset() {
        let eng = load_engine();
        let edge = 600.375;
        for subject in ["female_ref", "male_ref"] {
            for mode in ["rest", "daily", "work"] {
                let step = |t: f64, cp: &Value, rx: bool| {
                    let mut q = json!({"subject":subject,"elapsed_seconds":t,"emit_checkpoint":true,
                        "checkpoint":cp,"conservation_bus":{"maintenance_intake":"adaptive"}});
                    if rx {
                        q["drugs"] = json!([{"id":"lisinopril","start_day":edge/86_400.}]);
                    }
                    if mode == "daily" {
                        q["daily_life"] = json!({"enabled":true,"start_hour":8});
                    } else if mode == "work" {
                        q["systemic_homeostasis_t2"] = json!({"heat_loss":{
                            "enabled":true,"mechanical_power_w":125,"work_duration_min":18}});
                    }
                    step_json(&eng,&q.to_string()).unwrap()
                };
                let prefix = step(edge, &Value::Null, true);
                assert_eq!(prefix["ecg"], step(edge, &Value::Null, false)["ecg"]);
                let first = step(1., &prefix["life_checkpoint"], true);
                for tail in [1., 90., 1200.] {
                    let full = step(edge + tail, &Value::Null, true);
                    let split = step(tail, &prefix["life_checkpoint"], true);
                    assert_eq!(full["life_checkpoint"]["qt_adaptation"],
                        split["life_checkpoint"]["qt_adaptation"], "{subject} {mode} {tail}");
                    assert_eq!(full["ecg"]["qt"], split["ecg"]["qt"]);
                    if tail > 1. {
                        let resumed = step(tail - 1., &first["life_checkpoint"], true);
                        assert_eq!(full["ecg"]["qt"], resumed["ecg"]["qt"]);
                    }
                }
                let on = step(edge + 90., &Value::Null, true);
                let off = step(edge + 90., &Value::Null, false);
                assert_ne!(on["ecg"]["qt"], off["ecg"]["qt"], "{subject} {mode}");
            }
        }
    }

    #[test]
    fn short_ride_reads_preserve_recovery_origin() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let run = |seconds: f64, cp: &Value| {
                let request = json!({"subject":subject, "emit_checkpoint":true,
                    "elapsed_seconds":seconds, "checkpoint":cp,
                    "conservation_bus":{"maintenance_intake":"adaptive"},
                    "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                        "mechanical_power_w":150., "work_duration_min":0.125}}});
                step_json(&eng, &request.to_string()).unwrap()
            };
            let direct = run(90., &Value::Null);
            let mut save = Value::Null;
            let mut total = 0.;
            let mut t = 0.;
            for at in [4.125, 4.125, 7.5, 9.25, 9.25, 30., 60.5, 90.] {
                let leg = run(at-t, &save);
                total += leg["conservation_bus"]["urine_ml"].as_f64().unwrap();
                save = leg["life_checkpoint"].clone();
                t = at;
            }
            assert_eq!(save["stage1"]["current"], direct["life_checkpoint"]["stage1"]["current"]);
            assert!((total - direct["conservation_bus"]["urine_ml"].as_f64().unwrap()).abs() < 1e-9);
        }
    }

    #[test]
    fn meal_work_albumin_fractional_restart() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            // At equilibrium albumin exchange has zero net flux. Also use
            // the existing impaired-synthesis control to move both pools.
            for fibrosis in [0., 0.65] {
                let step = |t: f64, cp: &Value| {
                    let req = json!({"subject":subject,"elapsed_seconds":t,
                        "checkpoint":cp,"emit_checkpoint":true,
                        "gi_transit":{"meal_kcal":300,"digestible_carb_g":75,"meal_solid_fraction":0},
                        "conservation_bus":{"maintenance_intake":"adaptive",
                            "liver_coag_brain":{"fibrosis_frac":fibrosis}},
                        "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                            "mechanical_power_w":150,"work_duration_min":15.}}});
                    step_json(&eng, &req.to_string()).unwrap()
                };
                let direct = step(900., &Value::Null);
                let a = step(427.5, &Value::Null);
                let z = step(0., &a["life_checkpoint"]);
                let b = step(472.5, &z["life_checkpoint"]);
                let gas = "/autonomic/chemoreflex_and_ventilation/activity_metabolism/accepted_cell";
                let meal = "/gi_transit/exchange/host_transfer/amounts/systemic_mg";
                for x in [&direct, &a, &z, &b] {
                    let bus = &x["conservation_bus"];
                    assert_eq!(bus["glucose_model"], "two_pool_linear");
                    for field in ["max_volume_balance_residual", "max_mass_balance_residual", "max_ion_balance_residual"] {
                        assert!(bus["audit"][field].as_f64().unwrap() < 1e-12, "{subject} {field}");
                    }
                    assert!(x.pointer(gas).unwrap()["vo2_stpd_l_min"].as_f64().unwrap() > 0.);
                }
                for (x, y) in [(&a, &z), (&direct, &b)] {
                    assert_eq!(x["conservation_bus"]["snapshot"], y["conservation_bus"]["snapshot"]);
                    assert_eq!(x.pointer(gas), y.pointer(gas));
                    assert_eq!(x["life_checkpoint"]["stage1"]["current"], y["life_checkpoint"]["stage1"]["current"]);
                }
                let mg = |x: &Value| x.pointer(meal).unwrap().as_f64().unwrap();
                assert_eq!(mg(&z), 0.);
                assert!(mg(&a) > 0. && mg(&b) > 0.);
                assert!((mg(&direct) - mg(&a) - mg(&b)).abs() < 1e-8);
                let bus = &direct["conservation_bus"];
                let stocks = &bus["snapshot"]["stocks"];
                let isf = stocks["albumin_isf_delta_g"].as_f64().unwrap_or(0.);
                if fibrosis > 0. { assert!(isf < 0.); } else { assert_eq!(isf, 0.); }
                let id = crate::conservation_bus::Subject::parse(subject).unwrap();
                let initial = crate::conservation_bus::CompartmentState::reference(id);
                let delta = stocks["albumin_plasma_g"].as_f64().unwrap() - initial.albumin_plasma_g + isf;
                assert!((delta - bus["audit"]["boundary"]["albumin_g"].as_f64().unwrap()).abs() < 1e-12);
                println!("COMBINED121 {subject} {fibrosis} ISF={isf} mg={}", mg(&direct));
            }
        }
    }

    #[test]
    fn exercise_response_recovers_without_recruiting_a_pressure_reflex() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let step = |t: f64, power: f64, active: bool, save: &Value| {
                let mut req = json!({"subject":subject,"elapsed_seconds":t,
                    "emit_checkpoint":true,"checkpoint":save,
                    "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                        "mechanical_power_w":power,"work_duration_min":15.}}});
                if active {
                    req["conservation_bus"] = json!({"maintenance_intake":"adaptive"});
                }
                step_json(&eng, &req.to_string()).unwrap()
            };
            let fresh = &Value::Null;
            let ordinary = step(360., 50., false, fresh);
            let shared = step(360., 50., true, fresh);
            let gas = "/autonomic/chemoreflex_and_ventilation/ve_l_min_btps";
            assert!(shared.pointer(gas).unwrap().as_f64().unwrap() > 10.);
            let activity = |x: &Value| x["autonomic"]["chemoreflex_and_ventilation"]["activity_metabolism"].clone();
            let fixed = activity(&ordinary);
            let live = activity(&shared);
            assert_eq!(fixed["assumed_rq"], 0.90);
            assert!(fixed.get("accepted_cell").is_none());
            assert!(live["assumed_rq"].is_null());
            let rq = live["accepted_cell"]["oxidative_rq"].as_f64().unwrap();
            assert!((0.82..0.90).contains(&rq), "{subject} RQ {rq}");
            assert!(shared.pointer(gas).unwrap().as_f64().unwrap()
                < ordinary.pointer(gas).unwrap().as_f64().unwrap());
            assert_eq!(shared["conservation_bus"]["lung_active"], false);
            assert_eq!(shared["conservation_bus"]["work_gas_active"], true);
            let oxygen = shared["conservation_bus"]["snapshot"]["stocks"]["pao2_mmhg"].as_f64().unwrap();
            assert!(oxygen != 95.);
            for path in [
                "/physical_exchange/pao2_mmhg",
                "/autonomic/chemoreflex_and_ventilation/pao2_mmhg",
                "/closed_loop_physiology/pao2_mmhg",
                "/closed_loop_physiology/oxygen_live_params/pao2_mmhg",
                "/brain_neuro/energy_and_circadian/arterial_pao2_mmhg",
            ] {
                let reported = shared.pointer(path).unwrap().as_f64().unwrap();
                assert!((reported - oxygen).abs() <= 0.000501, "{subject} {path}: {reported} vs {oxygen}");
            }
            let direct = step(900., 150., true, fresh);
            let a = step(163.271839, 150., true, fresh);
            let z = step(0., 150., true, &a["life_checkpoint"]);
            let b = step(736.728161, 150., true, &z["life_checkpoint"]);
            assert_eq!(direct["ecg"], b["ecg"]);
            assert_eq!(direct["conservation_bus"]["snapshot"], b["conservation_bus"]["snapshot"]);
            let end = step(5400., 150., true, fresh);
            let tail = step(4500., 150., true, &b["life_checkpoint"]);
            assert_eq!(end["conservation_bus"]["snapshot"], tail["conservation_bus"]["snapshot"]);
            let pc = |r: &Value| r["conservation_bus"]["snapshot"]["stocks"]["paco2_mmhg"].as_f64().unwrap();
            assert!(pc(&b) < pc(&tail) && pc(&tail) <= 40.);
        }
    }

    #[test]
    fn resting_pneumonia_window_tracks_only_the_current_episode() {
        let eng = load_engine();
        for sex in ["female_ref", "male_ref"] {
            let step = |seconds: f64, severity: f64, cp: &Value| {
                let q = json!({"subject":sex,"elapsed_seconds":seconds,"emit_checkpoint":true,
                    "acute_clinical":{"viral_pneumonia_severity":severity,"fio2_fraction":0.21},
                    "checkpoint":cp});
                step_json(&eng, &q.to_string()).unwrap()
            };
            let pre = step(1800., 0., &Value::Null);
            let late = step(1800., 1., &pre["life_checkpoint"]);
            let read = step(0., 1., &late["life_checkpoint"]);
            let age = "/life_checkpoint/continuation/resting_pneumonia/us";
            assert_eq!(read.pointer(age).and_then(Value::as_u64), Some(1_800_000_000));
            assert_eq!(read["autonomic"], late["autonomic"]);
            let off = step(1., 0., &read["life_checkpoint"]);
            assert!(off.pointer(age).is_none());
            let again = step(12., 1., &off["life_checkpoint"]);
            assert_eq!(again.pointer(age).and_then(Value::as_u64), Some(12_000_000));
        }
    }

    #[test]
    fn retinal_stock_survives_observation_and_changes_of_glucose() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let advance = |days: f64, glucose: f64, checkpoint: &Value| {
                let q = json!({"subject":subject, "horizon_days":days, "emit_checkpoint":true,
                    "exposures":{"chronic_hyperglycemia_mmol_l":glucose}, "checkpoint":checkpoint});
                step_json(&eng, &q.to_string()).unwrap()
            };
            let first = advance(365., 14.5, &Value::Null);
            let observe = advance(0., 5., &first["life_checkpoint"]);
            let controlled = advance(365., 5., &observe["life_checkpoint"]);
            let later = advance(365., 10.5, &controlled["life_checkpoint"]);
            // One year at unit drive and one at half drive.
            let direct = advance(547.5, 14.5, &Value::Null);
            for path in ["/systemic_clinical/diabetic_retinopathy",
                         "/organ_tile_remodeling/retina", "/extended_organ_tile_remodeling/eye"] {
                let reference = first.pointer(path).unwrap();
                assert_eq!(observe.pointer(path).unwrap(), reference);
                assert_eq!(controlled.pointer(path).unwrap(), reference);
                assert_eq!(later.pointer(path).unwrap(), direct.pointer(path).unwrap());
                assert_ne!(later.pointer(path).unwrap(), reference);
            }
        }
    }

    #[test]
    fn smoking_exposure_continues_only_during_active_time() {
        let day = 86_400_000_000;
        let mut e = ExposuresInput { smoking_pack_years: 22., active_smoker: true, ..Default::default() };
        let first = SmokingExposure::advance(None, &e, 0, 100 * day).unwrap();
        let observed = SmokingExposure::advance(Some(first), &e, 100 * day, 0).unwrap();
        assert_eq!(first.total(), observed.total());
        e.quit_day = Some(82.5);
        let quit = SmokingExposure::advance(Some(first), &e, 100 * day, 265 * day).unwrap();
        assert_eq!(quit.total(), 22.5);
        e.active_smoker = false;
        let saved = SmokingExposure::advance(Some(quit), &e, 365 * day, day).unwrap();
        assert_eq!(saved.total(), quit.total());
        assert!(SmokingExposure::advance(Some(saved), &e, 0, day).is_err());
    }

    #[test]
    fn expression_routes_are_consistent_in_whole_body_and_cohort() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let cohort = |genes: Value| crate::cohort::run_cohort_json(&eng, &json!({
                "subject":subject, "genes":genes, "n_patients":20, "horizon_days":1825, "seed":104
            }).to_string());
            for genes in [json!({"UNKNOWN_GENE_000":1.}), json!({" ":2.}),
                json!({"LRRK2":2., " lrrk2 ":1.}), json!({"TP53":1., "tp53":2.})] {
                let raw = json!({"subject":subject, "genes":genes}).to_string();
                assert!(step_json(&eng, &raw).is_err());
                assert!(micro_pk_profile_json(&eng, &raw, "metformin").is_err());
                assert!(cohort(genes).is_err());
            }
            let base = cohort(json!({})).unwrap();
            for (name, fold, metric) in [
                ("AQP4", 0.25, "ad_hippocampal_atrophy"),
                ("TREM2", 0.25, "ad_hippocampal_atrophy"),
                ("LRRK2", 4., "pd_updrs_motor"),
                ("PINK1", 0.25, "pd_updrs_motor"),
                ("APOE", 4., "ad_hippocampal_atrophy"),
            ] {
                let neutral = cohort(json!({(name):1.})).unwrap();
                assert_eq!(base["clinical_endpoints"], neutral["clinical_endpoints"]);
                let active = cohort(json!({(name):fold})).unwrap();
                assert!(active["clinical_endpoints"][metric]["median"].is_number(), "{name}");
            }
        }
    }

    #[test]
    fn expression_ratio_reaches_stochastic_history() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let saved = |genes: Value| {
                let raw = json!({"subject":subject, "signature":"cancer_luad", "genes":genes,
                    "horizon_days":12.5, "stochastic_seed":103, "emit_checkpoint":true});
                let v = step_json(&eng, &raw.to_string()).unwrap();
                v["life_checkpoint"]["regulatory_memory"]["pending"]["ddr"].as_f64().unwrap()
            };
            let base = saved(json!({}));
            assert_eq!(base, saved(json!({"TP53":1.})));
            assert_eq!(base, saved(json!({"TP53":2.})));
            let loss = saved(json!({"TP53":0.5}));
            assert!(loss > base);
            assert_eq!(loss, saved(json!({" tp53 ":0.5})));
            assert!(saved(json!({"TP53":0.25})) > loss);
        }
    }

    #[test]
    fn streaming_and_value_responses_match_byte_for_byte() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref", "both"] {
            for mut input in [
                json!({"horizon_days": 0}),
                json!({"elapsed_seconds": 4.31, "emit_checkpoint": true,
                    "cardiovascular":{"mitral_eroa_cm2":0.17},
                    "neuro":{"preset":"alzheimers","regional":{"full_precision_fc":true}},
                    "gi_transit":{"meal_kcal":600,"meal_water_ml":400},
                    "drugs":[{"id":"metoprolol"}]}),
            ] {
                input["subject"] = json!(subject);
                let request = input.to_string();
                let value = step_json(&eng, &request).unwrap().to_string();
                let wire = step_string(&eng, &request).unwrap();
                assert!(
                    wire == value,
                    "wire mismatch for {request} at {:?}",
                    wire.bytes().zip(value.bytes()).position(|(a, b)| a != b)
                );
            }
        }
    }

    #[test]
    fn healthy_baseline_exact_zero_damage_and_empty_transport() {
        let eng = load_engine();
        let out = step_json(&eng, r#"{"subject":"female_ref","horizon_days":365}"#).unwrap();
        assert_eq!(out["lungs"]["current"]["cilia_integrity"], 1.0);
        assert_eq!(out["lungs"]["current"]["alveolar_integrity"], 1.0);
        assert_eq!(out["lungs"]["current"]["mucus_hyperplasia"], 0.0);
        assert_eq!(out["lungs"]["current"]["fev1_proxy_pct"], 100.0);
        assert_eq!(out["lungs"]["current"]["smoking_mutation_multiplier"], 1.0);
        assert_eq!(out["heart"]["current"]["scar_fraction"], 0.0);
        assert_eq!(out["heart"]["current"]["viable_myocyte_fraction"], 1.0);
        assert_eq!(out["heart"]["current"]["lvef_proxy_pct"], 60.0);
        assert!(out["vascular_cell_transport"].as_array().unwrap().is_empty());

        let ht = organ_tile_params_json(&eng, r#"{"subject":"female_ref","horizon_days":365}"#, "heart").unwrap();
        assert_eq!(ht["scar_fraction"], 0.0);
        assert_eq!(ht["viable_myocyte_fraction"], 1.0);
        assert_eq!(ht["territory"], "none");
        let lt = organ_tile_params_json(&eng, r#"{"subject":"female_ref","horizon_days":365}"#, "lungs").unwrap();
        assert_eq!(lt["cilia_integrity"], 1.0);
        assert_eq!(lt["alveolar_destruction"], 0.0);
        assert_eq!(lt["mucus_hyperplasia"], 0.0);
    }

    #[test]
    fn smoking_30py_causes_cilia_loss_mucus_pigment_emphysema_and_mutation_pressure() {
        let eng = load_engine();
        let out = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":730,"exposures":{"smoking_pack_years":30,"active_smoker":true}}"#,
        )
        .unwrap();
        let l = &out["lungs"]["current"];
        assert!(l["cilia_integrity"].as_f64().unwrap() < 0.60);
        assert!(l["mucus_hyperplasia"].as_f64().unwrap() > 0.45);
        assert!(l["macrophage_pigment_load"].as_f64().unwrap() > 0.60);
        assert!(l["alveolar_integrity"].as_f64().unwrap() < 0.75);
        assert!(l["fev1_proxy_pct"].as_f64().unwrap() < 80.0);
        assert!(l["smoking_mutation_multiplier"].as_f64().unwrap() > 2.2);
    }

    #[test]
    fn smoking_timp1_up_and_mmp9_down_slow_alveolar_emphysema() {
        let eng = load_engine();
        let base = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"exposures":{"smoking_pack_years":25,"active_smoker":true}}"#,
        )
        .unwrap();
        let prot = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"genes":{"TIMP1":4.0,"MMP9":0.25},"exposures":{"smoking_pack_years":25,"active_smoker":true}}"#,
        )
        .unwrap();
        let alv_b = base["lungs"]["current"]["alveolar_integrity"].as_f64().unwrap();
        let alv_p = prot["lungs"]["current"]["alveolar_integrity"].as_f64().unwrap();
        assert!(
            alv_p > alv_b + 0.12,
            "TIMP1 up / MMP9 down must protect alveolar integrity ({alv_p} vs {alv_b})"
        );
    }

    #[test]
    fn smoking_cessation_recovers_cilia_and_mucus_while_emphysema_remains_permanent() {
        let eng = load_engine();
        let out = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":730,"exposures":{"smoking_pack_years":30,"active_smoker":true,"quit_day":365}}"#,
        )
        .unwrap();
        let days = out["days"].as_array().unwrap();
        let idx_quit = days
            .iter()
            .position(|d| (d.as_f64().unwrap() - 365.0).abs() < 1e-6)
            .unwrap();
        let cilia = out["lungs"]["series"]["cilia_integrity"].as_array().unwrap();
        let mucus = out["lungs"]["series"]["mucus_hyperplasia"].as_array().unwrap();
        let alv = out["lungs"]["series"]["alveolar_integrity"].as_array().unwrap();

        let cilia_q = cilia[idx_quit].as_f64().unwrap();
        let cilia_end = cilia.last().unwrap().as_f64().unwrap();
        let mucus_q = mucus[idx_quit].as_f64().unwrap();
        let mucus_end = mucus.last().unwrap().as_f64().unwrap();
        let alv_q = alv[idx_quit].as_f64().unwrap();
        let alv_end = alv.last().unwrap().as_f64().unwrap();

        assert!(cilia_end > cilia_q + 0.30, "cilia must recover after quitting ({cilia_q} -> {cilia_end})");
        assert!(mucus_end < mucus_q * 0.15, "mucus hyperplasia must resolve after quitting ({mucus_q} -> {mucus_end})");
        assert!(alv_end <= alv_q + 1e-9, "emphysema alveolar loss must NEVER regenerate ({alv_q} -> {alv_end})");
        assert!(alv_end < 0.78, "pre-quit emphysema must persist permanently ({alv_end})");
    }

    #[test]
    fn high_pm25_causes_non_smoker_lung_inflammation_and_ciliary_impairment() {
        let eng = load_engine();
        let clean = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":365,"exposures":{"pm25_ug_m3":4.0}}"#,
        )
        .unwrap();
        let polluted = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":365,"exposures":{"pm25_ug_m3":150.0}}"#,
        )
        .unwrap();
        assert_eq!(clean["lungs"]["current"]["cilia_integrity"], 1.0);
        assert!(polluted["lungs"]["current"]["cilia_integrity"].as_f64().unwrap() < 0.72);
        assert!(polluted["lungs"]["current"]["neutrophil_elastase"].as_f64().unwrap() > 0.30);
        assert!(polluted["lungs"]["current"]["macrophage_pigment_load"].as_f64().unwrap() > 0.45);
        assert!(polluted["lungs"]["current"]["alveolar_integrity"].as_f64().unwrap() < 0.98);
        assert!(!polluted["vascular_cell_transport"].as_array().unwrap().is_empty());
    }

    #[test]
    fn r1_future_injury_retains_day_and_replays_at_onset() {
        let eng = load_engine();
        for id in ["female_ref", "male_ref"] {
            let control = step_json(&eng, &json!({"subject":id, "horizon_days":9,
                "emit_checkpoint":true}).to_string()).unwrap();
            for event in ["mi_events", "stroke_events"] {
                let mut acute = json!({"subject":id, "horizon_days":11});
                acute[event] = json!([{"day":0}]);
                let mut req: LivingBodyRequest = serde_json::from_value(acute.clone()).unwrap();
                daily::select_default(&mut req, &acute.to_string(), None).unwrap();
                assert!(req.daily_life.is_none());

                let run = |days, day, cp: &Value| {
                    let mut q = json!({"subject":id, "horizon_days":days, "emit_checkpoint":true});
                    q[event] = json!([{"day":day}]);
                    if !cp.is_null() { q["checkpoint"] = cp.clone(); }
                    step_json(&eng, &q.to_string()).unwrap()
                };
                let prefix = run(9, 10, &Value::Null);
                assert!(prefix == control, "{id} {event} changed the pre-event prefix");
                let direct = run(11, 10, &Value::Null);
                let resumed = run(2, 1, &prefix["life_checkpoint"]);
                // Events are leg-relative. Compare the terminal state, not
                // interval collections or charts with different time origins.
                for path in ["/life_checkpoint/stage1", "/life_checkpoint/daily_clock",
                    "/life_checkpoint/continuation/heart", "/life_checkpoint/continuation/kidney",
                    "/conservation_bus/snapshot/stocks", "/heart/current", "/brain/current"] {
                    assert!(direct.pointer(path).unwrap() == resumed.pointer(path).unwrap(),
                        "{id} {event} {path}");
                }
            }
        }
    }

    #[test]
    fn r1_tumour_oxygen_matches_prefix_solve_and_resumes() {
        let eng = load_engine();
        for id in ["female_ref", "male_ref"] {
            let run = |days: f64, cp: &Value, expected| {
                let mut q = json!({"subject":id, "signature":"cancer_luad",
                    "drugs":[{"id":"osimertinib","start_day":1.125}],
                    "emit_checkpoint":true, "horizon_days":days});
                if !cp.is_null() { q["checkpoint"] = cp.clone(); }
                CHECK_GROWTH_PREFIX.set(Some(0));
                let out = step_json(&eng, &q.to_string()).unwrap();
                assert_eq!(CHECK_GROWTH_PREFIX.take(), Some(expected));
                out
            };
            let five = run(5., &Value::Null, 5);
            let three = run(3., &Value::Null, 3);
            let half = run(1.5, &Value::Null, 2);
            for (direct, split) in [(&five, run(2., &three["life_checkpoint"], 2)),
                (&three, run(1.5, &half["life_checkpoint"], 1))] {
                for path in ["/life_checkpoint/tumour_domain", "/tumour_spatial"] {
                    assert!(direct.pointer(path).unwrap() == split.pointer(path).unwrap(), "{id} {path}");
                }
            }
        }
    }

    #[test]
    fn mi_reperfusion_wavefront_salvage_1h_vs_12h() {
        let eng = load_engine();
        let fast_pci = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":180,"mi_events":[{"day":10,"territory":"lad_anterior","occlusion_fraction":1.0,"reperfusion_delay_hours":1.0}]}"#,
        )
        .unwrap();
        let delayed = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":180,"mi_events":[{"day":10,"territory":"lad_anterior","occlusion_fraction":1.0,"reperfusion_delay_hours":12.0}]}"#,
        )
        .unwrap();
        let scar_1h = fast_pci["heart"]["current"]["scar_fraction"].as_f64().unwrap();
        let scar_12h = delayed["heart"]["current"]["scar_fraction"].as_f64().unwrap();
        let lvef_1h = fast_pci["heart"]["current"]["lvef_proxy_pct"].as_f64().unwrap();
        let lvef_12h = delayed["heart"]["current"]["lvef_proxy_pct"].as_f64().unwrap();
        assert!(scar_12h > scar_1h * 2.5, "12h delayed MI scar ({scar_12h}) must far exceed 1h PCI ({scar_1h})");
        assert!(lvef_1h > lvef_12h + 15.0, "1h PCI LVEF ({lvef_1h}%) must strongly exceed 12h delayed ({lvef_12h}%)");
    }

    #[test]
    fn mi_three_phase_cellular_cascade_and_permanent_year5_scar() {
        let eng = load_engine();
        let out = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"mi_events":[{"day":10,"territory":"lad_anterior","occlusion_fraction":1.0,"reperfusion_delay_hours":10.0}]}"#,
        )
        .unwrap();
        let days: Vec<f64> = out["days"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();
        let peak_day = |key: &str| -> f64 {
            let s = out["heart"]["series"][key].as_array().unwrap();
            let mut best_i = 0usize;
            let mut best_v = -1.0_f64;
            for (i, v) in s.iter().enumerate() {
                let x = v.as_f64().unwrap();
                if x > best_v {
                    best_v = x;
                    best_i = i;
                }
            }
            days[best_i] - 10.0
        };
        let d_neut = peak_day("acute_neutrophils");
        let d_m1 = peak_day("m1_macrophages");
        let d_m2 = peak_day("m2_macrophages");
        let d_myofib = peak_day("cardiac_myofibroblasts");

        assert!((1.0..=5.0).contains(&d_neut), "neutrophils must peak days 1-5 post-MI, got d+{d_neut}");
        assert!(d_m1 >= d_neut, "M1 macrophages must peak at/after neutrophils ({d_m1} vs {d_neut})");
        assert!(d_m2 > d_m1, "M2 macrophages must follow M1 ({d_m2} vs {d_m1})");
        assert!(d_myofib >= d_m2, "myofibroblasts must peak at/after M2 ({d_myofib} vs {d_m2})");

        let scar_s = out["heart"]["series"]["scar_fraction"].as_array().unwrap();
        let idx_d100 = days.iter().position(|&d| d >= 100.0).unwrap();
        let scar_90 = scar_s[idx_d100].as_f64().unwrap();
        let scar_yr5 = scar_s.last().unwrap().as_f64().unwrap();
        assert!(scar_90 > 0.30, "mature scar at ~90d must be substantial ({scar_90})");
        assert!(scar_yr5 >= scar_90, "cardiac scar must remain permanent through Year 5 ({scar_yr5} vs {scar_90})");
    }

    #[test]
    fn recurrent_mi_compounds_permanent_scar_dilation_and_lvef_collapse() {
        let eng = load_engine();
        let single = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":730,"mi_events":[{"day":30,"territory":"lad_anterior","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0}]}"#,
        )
        .unwrap();
        let recurrent = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":730,"mi_events":[{"day":30,"territory":"lad_anterior","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0},{"day":365,"territory":"lcx_lateral","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0}]}"#,
        )
        .unwrap();
        assert_eq!(single["heart"]["recurrent_mi"], false);
        assert_eq!(recurrent["heart"]["recurrent_mi"], true);
        assert_eq!(recurrent["heart"]["mi_event_count"], 2);
        let s1 = single["heart"]["current"]["scar_fraction"].as_f64().unwrap();
        let s2 = recurrent["heart"]["current"]["scar_fraction"].as_f64().unwrap();
        let ef1 = single["heart"]["current"]["lvef_proxy_pct"].as_f64().unwrap();
        let ef2 = recurrent["heart"]["current"]["lvef_proxy_pct"].as_f64().unwrap();
        let d1 = single["heart"]["current"]["ventricular_dilation_index"].as_f64().unwrap();
        let d2 = recurrent["heart"]["current"]["ventricular_dilation_index"].as_f64().unwrap();
        assert!(s2 > s1 + 0.15, "recurrent MI must strictly compound permanent scar ({s2} vs {s1})");
        assert!(ef2 < ef1 - 10.0, "recurrent MI must drop LVEF further ({ef2}% vs {ef1}%)");
        assert!(d2 > d1 + 0.12, "recurrent MI must elevate ventricular dilation ({d2} vs {d1})");
    }

    #[test]
    fn lisinopril_plus_metoprolol_attenuates_adverse_dilation_without_regenerating_myocytes() {
        let eng = load_engine();
        let unt = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":365,"mi_events":[{"day":10,"territory":"lad_anterior","occlusion_fraction":1.0,"reperfusion_delay_hours":8.0}]}"#,
        )
        .unwrap();
        let treated = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":365,"drugs":[{"id":"lisinopril"},{"id":"metoprolol"}],"mi_events":[{"day":10,"territory":"lad_anterior","occlusion_fraction":1.0,"reperfusion_delay_hours":8.0}]}"#,
        )
        .unwrap();
        // Dead cardiomyocytes are NEVER falsely regenerated!
        assert_eq!(
            unt["heart"]["current"]["viable_myocyte_fraction"],
            treated["heart"]["current"]["viable_myocyte_fraction"],
            "ACEi+BB must NOT falsely regenerate necrotic cardiomyocytes"
        );
        let dil_u = unt["heart"]["current"]["ventricular_dilation_index"].as_f64().unwrap();
        let dil_t = treated["heart"]["current"]["ventricular_dilation_index"].as_f64().unwrap();
        let rem_u = unt["heart"]["current"]["remote_fibrosis_fraction"].as_f64().unwrap();
        let rem_t = treated["heart"]["current"]["remote_fibrosis_fraction"].as_f64().unwrap();
        let ef_u = unt["heart"]["current"]["lvef_proxy_pct"].as_f64().unwrap();
        let ef_t = treated["heart"]["current"]["lvef_proxy_pct"].as_f64().unwrap();
        assert!(dil_t < dil_u * 0.72, "lisinopril+metoprolol must attenuate dilation ({dil_t} vs {dil_u})");
        assert!(rem_t < rem_u * 0.50, "lisinopril+metoprolol must attenuate remote fibrosis ({rem_t} vs {rem_u})");
        assert!(ef_t > ef_u + 1.5, "reduced dilation must preserve higher LVEF ({ef_t}% vs {ef_u}%)");
    }

    #[test]
    fn vascular_cell_transport_cancer_ctc_routes_gbm_zero_and_bevacizumab_drop() {
        let eng = load_engine();
        let crc = step_json(
            &eng,
            r#"{"signature":"cancer_crc","subject":"female_ref","horizon_days":1825}"#,
        )
        .unwrap();
        let crc_routes = crc["vascular_cell_transport"].as_array().unwrap();
        let portal = crc_routes
            .iter()
            .find(|r| r["target_organ"] == "liver")
            .expect("CRC must emit colon -> portal_vein -> liver CTC route");
        assert_eq!(portal["cell_type"], "ctc");
        assert!(portal["vessel_waypoints"]
            .as_array()
            .unwrap()
            .iter()
            .any(|w| w == "portal_vein"));

        let luad = step_json(
            &eng,
            r#"{"signature":"cancer_luad","subject":"male_ref","horizon_days":1825}"#,
        )
        .unwrap();
        let luad_bev = step_json(
            &eng,
            r#"{"signature":"cancer_luad","subject":"male_ref","drugs":[{"id":"bevacizumab"}],"horizon_days":1825}"#,
        )
        .unwrap();
        let f_u = luad["vascular_cell_transport"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["target_organ"] == "brain")
            .unwrap()["flux_intensity"]
            .as_f64()
            .unwrap();
        let f_b = luad_bev["vascular_cell_transport"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["target_organ"] == "brain")
            .unwrap()["flux_intensity"]
            .as_f64()
            .unwrap();
        assert!(f_u > f_b * 20.0, "bevacizumab must cut LUAD->brain CTC flux >20x ({f_u} -> {f_b})");

        let gbm = step_json(
            &eng,
            r#"{"signature":"cancer_gbm","subject":"male_ref","horizon_days":1825}"#,
        )
        .unwrap();
        assert!(
            gbm["vascular_cell_transport"].as_array().unwrap().is_empty(),
            "GBM must emit ZERO extracranial CTC transport routes"
        );
    }

    #[test]
    fn acute_mi_emits_coronary_occlusion_and_leukocyte_homing_routes() {
        let eng = load_engine();
        let out = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":13,"mi_events":[{"day":10,"territory":"lad_anterior","occlusion_fraction":1.0,"reperfusion_delay_hours":8.0}]}"#,
        )
        .unwrap();
        let routes = out["vascular_cell_transport"].as_array().unwrap();
        assert!(routes.iter().any(|r| r["cell_type"] == "neutrophil" && r["occlusion_territory"] == "lad_anterior"));
        assert!(routes.iter().any(|r| r["cell_type"] == "monocyte" && r["target_organ"] == "heart"));
    }

    #[test]
    fn smoking_couples_mutation_pressure_into_luad_and_both_subjects_work() {
        let eng = load_engine();
        let out = step_json(
            &eng,
            r#"{"signature":"cancer_luad","subject":"both","horizon_days":365,"exposures":{"smoking_pack_years":30,"active_smoker":true}}"#,
        )
        .unwrap();
        assert_eq!(out["subject"], "both");
        for s in ["female_ref", "male_ref"] {
            let cr = &out[s]["oncology_and_stroma"]["clonal_relapse"];
            let mult = cr["smoking_mutation_multiplier"].as_f64().unwrap();
            let base_mu = cr["effective_mutation_rate"].as_f64().unwrap();
            let coupled_mu = cr["smoking_coupled_mutation_rate"].as_f64().unwrap();
            assert!(mult > 2.0);
            assert!((coupled_mu - base_mu * mult).abs() < 1e-12);
        }
        let tile_both = organ_tile_params_json(
            &eng,
            r#"{"subject":"both","horizon_days":365,"exposures":{"smoking_pack_years":30,"active_smoker":true}}"#,
            "lungs",
        )
        .unwrap();
        assert_eq!(tile_both["subject"], "both");
        assert!(tile_both["female_ref"]["cilia_integrity"].as_f64().unwrap() < 0.70);
        assert!(tile_both["male_ref"]["alveolar_destruction"].as_f64().unwrap() > 0.20);
    }

    #[test]
    fn invalid_inputs_fail_closed() {
        let eng = load_engine();
        assert!(step_json(&eng, r#"{"horizon_days":5000}"#).is_err());
        assert!(step_json(&eng, r#"{"drugs":[{"id":"not_a_real_drug"}]}"#).is_err());
        assert!(step_json(&eng, r#"{"mi_events":[{"day":10,"territory":"bogus_artery"}]}"#).is_err());
        assert!(step_json(&eng, r#"{"exposures":{"alcohol_drinks_day":25}}"#).is_err());
        assert!(step_json(&eng, r#"{"exposures":{"chronic_hypertension_mmhg":300}}"#).is_err());
        assert!(step_json(&eng, r#"{"exposures":{"chronic_hyperglycemia_mmol_l":25}}"#).is_err());
        assert!(organ_tile_params_json(&eng, r#"{}"#, "").is_err());
    }

    #[test]
    fn healthy_liver_and_kidney_exact_zero_remodeling_defaults() {
        let eng = load_engine();
        let out = step_json(&eng, r#"{"subject":"female_ref","horizon_days":1825}"#).unwrap();
        assert_eq!(out["liver"]["current"]["steatosis_fraction"], 0.0);
        assert_eq!(out["liver"]["current"]["stellate_caf_activation"], 0.0);
        assert_eq!(out["liver"]["current"]["total_fibrosis_scar"], 0.0);
        assert_eq!(out["liver"]["current"]["fibrosis_stage_label"], "F0");
        assert_eq!(out["kidney"]["current"]["glomerular_hyperfiltration"], 0.0);
        assert_eq!(out["kidney"]["current"]["interstitial_fibrosis"], 0.0);
        assert_eq!(out["kidney"]["current"]["nephron_loss_fraction"], 0.0);
        assert_eq!(out["kidney"]["current"]["egfr_proxy_ml_min"], 105.0);

        let lt = organ_tile_params_json(&eng, r#"{"subject":"female_ref","horizon_days":365}"#, "liver").unwrap();
        assert_eq!(lt["steatosis_fraction"], 0.0);
        assert_eq!(lt["stellate_activation"], 0.0);
        assert_eq!(lt["fibrosis_scar"], 0.0);
        assert_eq!(lt["sinusoid_capillarization"], 0.0);

        let kt = organ_tile_params_json(&eng, r#"{"subject":"female_ref","horizon_days":365}"#, "kidney").unwrap();
        assert_eq!(kt["glomerulosclerosis"], 0.0);
        assert_eq!(kt["interstitial_fibrosis"], 0.0);
        assert_eq!(kt["tubular_atrophy"], 0.0);
        assert_eq!(kt["nephron_loss"], 0.0);
    }

    #[test]
    fn liver_early_f1_f2_fibrosis_regresses_after_alcohol_quit() {
        let eng = load_engine();
        let out = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1095,"exposures":{"alcohol_drinks_day":6,"alcohol_quit_day":365}}"#,
        )
        .unwrap();
        let days = out["days"].as_array().unwrap();
        let q_idx = days.iter().position(|d| (d.as_f64().unwrap() - 365.0).abs() < 1e-6).unwrap();
        let rev = out["liver"]["series"]["reversible_fibrosis"].as_array().unwrap();
        let steat = out["liver"]["series"]["steatosis_fraction"].as_array().unwrap();
        let rev_q = rev[q_idx].as_f64().unwrap();
        let rev_end = rev.last().unwrap().as_f64().unwrap();
        let steat_q = steat[q_idx].as_f64().unwrap();
        let steat_end = steat.last().unwrap().as_f64().unwrap();
        assert!(rev_q > 0.12 && rev_q < 0.45, "early drinking should produce F1-F2 reversible fibrosis ({rev_q})");
        assert!(rev_end < rev_q * 0.50, "early F1-F2 fibrosis must substantially regress after quitting ({rev_q} -> {rev_end})");
        assert!(steat_end < steat_q * 0.05, "steatosis must resolve after quitting ({steat_q} -> {steat_end})");
    }

    #[test]
    fn liver_established_f4_lox_cirrhosis_persists_after_alcohol_quit() {
        let eng = load_engine();
        let out = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":2555,"genes":{"LOX":3.0},"exposures":{"alcohol_drinks_day":12,"masld_metabolic_load":0.6,"alcohol_quit_day":1825}}"#,
        )
        .unwrap();
        let days = out["days"].as_array().unwrap();
        let q_idx = days.iter().position(|d| (d.as_f64().unwrap() - 1825.0).abs() < 1e-6).unwrap();
        let irrev = out["liver"]["series"]["irreversible_cirrhosis_scar"].as_array().unwrap();
        let irrev_q = irrev[q_idx].as_f64().unwrap();
        let irrev_end = irrev.last().unwrap().as_f64().unwrap();
        assert!(irrev_q > 0.40, "prolonged heavy insult + LOX must establish substantial cross-linked cirrhosis ({irrev_q})");
        assert!(irrev_end >= irrev_q - 1e-9, "LOX-crosslinked cirrhosis scar must persist permanently ({irrev_q} -> {irrev_end})");
        assert!(out["liver"]["current"]["portal_hypertension_index"].as_f64().unwrap() > 0.40);
    }

    #[test]
    fn liver_masld_attenuated_by_pioglitazone_and_mmp9_timp1_balance() {
        let eng = load_engine();
        let unt = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":1095,"exposures":{"masld_metabolic_load":0.85}}"#,
        )
        .unwrap();
        let pio = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":1095,"drugs":[{"id":"pioglitazone"}],"exposures":{"masld_metabolic_load":0.85}}"#,
        )
        .unwrap();
        let f_u = unt["liver"]["current"]["total_fibrosis_scar"].as_f64().unwrap();
        let f_p = pio["liver"]["current"]["total_fibrosis_scar"].as_f64().unwrap();
        let s_u = unt["liver"]["current"]["steatosis_fraction"].as_f64().unwrap();
        let s_p = pio["liver"]["current"]["steatosis_fraction"].as_f64().unwrap();
        assert!(s_p < s_u * 0.75, "pioglitazone must cut MASLD steatosis ({s_p} vs {s_u})");
        assert!(f_p < f_u * 0.65, "pioglitazone must reduce MASLD fibrosis progression ({f_p} vs {f_u})");
    }

    #[test]
    fn kidney_htn_plus_hyperglycemia_drives_ckd_and_lisinopril_empagliflozin_slow_decline() {
        let eng = load_engine();
        let unt = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"exposures":{"chronic_hypertension_mmhg":175,"chronic_hyperglycemia_mmol_l":13.0}}"#,
        )
        .unwrap();
        let tx = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"drugs":[{"id":"lisinopril"},{"id":"empagliflozin"}],"exposures":{"chronic_hypertension_mmhg":175,"chronic_hyperglycemia_mmol_l":13.0}}"#,
        )
        .unwrap();
        let egfr_u = unt["kidney"]["current"]["egfr_proxy_ml_min"].as_f64().unwrap();
        let egfr_t = tx["kidney"]["current"]["egfr_proxy_ml_min"].as_f64().unwrap();
        let ifib_u = unt["kidney"]["current"]["interstitial_fibrosis"].as_f64().unwrap();
        let ifib_t = tx["kidney"]["current"]["interstitial_fibrosis"].as_f64().unwrap();
        let loss_u = unt["kidney"]["current"]["nephron_loss_fraction"].as_f64().unwrap();
        let loss_t = tx["kidney"]["current"]["nephron_loss_fraction"].as_f64().unwrap();

        assert!(egfr_u < 68.0, "untreated HTN+DM over 5yr must drive progressive CKD eGFR decline ({egfr_u})");
        assert!(egfr_t > egfr_u + 15.0, "lisinopril+empagliflozin must slow eGFR decline ({egfr_t} vs {egfr_u})");
        assert!(ifib_t < ifib_u * 0.68, "lisinopril+empagliflozin must cut interstitial fibrosis ({ifib_t} vs {ifib_u})");
        assert!(loss_t < loss_u * 0.65, "lisinopril+empagliflozin must slow nephron loss ({loss_t} vs {loss_u})");

        // Monotonicity: lost nephrons NEVER regenerate even under nephroprotective therapy!
        let loss_series = tx["kidney"]["series"]["nephron_loss_fraction"].as_array().unwrap();
        for w in loss_series.windows(2) {
            assert!(w[1].as_f64().unwrap() >= w[0].as_f64().unwrap() - 1e-9);
        }
    }

    #[test]
    fn liver_and_kidney_tile_remodeling_populated_when_diseased() {
        let eng = load_engine();
        let req = r#"{"subject":"male_ref","horizon_days":1095,"exposures":{"alcohol_drinks_day":10,"chronic_hypertension_mmhg":175,"chronic_hyperglycemia_mmol_l":13.0}}"#;
        let lt = organ_tile_params_json(&eng, req, "liver").unwrap();
        let kt = organ_tile_params_json(&eng, req, "kidney").unwrap();
        assert!(lt["steatosis_fraction"].as_f64().unwrap() > 0.50);
        assert!(lt["fibrosis_scar"].as_f64().unwrap() > 0.30);
        assert!(lt["sinusoid_capillarization"].as_f64().unwrap() > 0.30);
        assert!(kt["glomerulosclerosis"].as_f64().unwrap() > 0.35);
        assert!(kt["interstitial_fibrosis"].as_f64().unwrap() > 0.15);
        assert!(kt["nephron_loss"].as_f64().unwrap() > 0.10);
    }

    #[test]
    fn peer_oncology_disclosures_assumed_two_hit_conditional_note_and_aml_citations() {
        let eng = load_engine();
        // Full-strength combo -> no relapse observed note + censored nadir + 0.15 floor + assumed role
        let dual = eng
            .run_json(r#"{"signature":"cancer_luad","subject":"male_ref","drugs":[{"id":"osimertinib"},{"id":"bevacizumab"}],"horizon_days":1825}"#)
            .unwrap();
        let cd = &dual["long_horizon"]["oncology"]["clonal_relapse"];
        assert_eq!(cd["role"], "assumed_two_hit_threshold_evolution_model");
        assert_eq!(cd["active_drug_efficacy_floor"], 0.0);
        assert_eq!(cd["nadir_censored"], true);
        let note_d = cd["combination_suppression_note"].as_str().unwrap();
        assert!(note_d.contains("No relapse observed through day 1825"));
        assert!(note_d.contains("below 1e-4 display precision, not proven eradication"));
        assert!(!note_d.contains("mu^2"));

        // Weak combo (sub-therapeutic 2nd agent at 0.25x) that still relapses -> conditional delayed-relapse wording!
        let weak = eng
            .run_json(r#"{"signature":"cancer_luad","subject":"male_ref","drugs":[{"id":"osimertinib"},{"id":"bevacizumab","dose_scale":0.25}],"horizon_days":1825}"#)
            .unwrap();
        let cw = &weak["long_horizon"]["oncology"]["clonal_relapse"];
        if cw["relapse_day"].is_number() {
            assert!(cw["combination_suppression_note"].as_str().unwrap().contains("delayed relapse to day"));
            assert_eq!(cw["nadir_censored"], false);
        }

        // GBM note states 0.4-2% (Burns 2026 PMID 42872786) & AML tropism cites extramedullary reviews 21795742 / 27094614
        let gbm = eng
            .run_json(r#"{"signature":"cancer_gbm","subject":"male_ref","horizon_days":1825}"#)
            .unwrap();
        assert!(gbm["long_horizon"]["oncology"]["metastatic_tropism"]["local_recurrence_note"]
            .as_str()
            .unwrap()
            .contains("0.4-2%"));
        let aml = eng
            .run_json(r#"{"signature":"cancer_aml","subject":"female_ref","horizon_days":1825}"#)
            .unwrap();
        let aml_sites = aml["long_horizon"]["oncology"]["metastatic_tropism"]["sites"]
            .as_array()
            .unwrap();
        assert_eq!(aml_sites[0]["pmid"], "21795742");
        assert_eq!(aml_sites[1]["pmid"], "27094614");
    }

    #[test]
    fn peer_oncology_monotherapy_nadir_is_not_censored() {
        let eng = load_engine();
        let mono = eng
            .run_json(r#"{"signature":"cancer_luad","subject":"female_ref","drugs":[{"id":"osimertinib"}],"horizon_days":1825}"#)
            .unwrap();
        let cm = &mono["long_horizon"]["oncology"]["clonal_relapse"];
        assert_eq!(cm["nadir_censored"], false);
        assert!(cm["combination_suppression_note"].as_str().unwrap().contains("assumed two-hit threshold resistance"));
    }

    #[test]
    fn healthy_vessels_and_cross_organ_feedback_exact_zero() {
        let eng = load_engine();
        let out = step_json(&eng, r#"{"subject":"female_ref","horizon_days":1825}"#).unwrap();
        assert_eq!(out["vessels"]["current"]["endothelial_integrity"], 1.0);
        assert_eq!(out["vessels"]["current"]["athero_plaque_burden"], 0.0);
        assert_eq!(out["vessels"]["current"]["plaque_instability_index"], 0.0);
        assert_eq!(out["vessels"]["current"]["coronary_event_risk_index"], 0.0);
        assert_eq!(out["cross_organ_feedback"]["cardiorenal"]["crs_type2_active"], false);
        assert_eq!(out["cross_organ_feedback"]["cardiorenal"]["crs_type4_active"], false);
        assert_eq!(out["cross_organ_feedback"]["cardiorenal"]["heart_to_kidney_egfr_delta"], 0.0);
        assert_eq!(out["cross_organ_feedback"]["cardiorenal"]["kidney_to_heart_dilation_delta"], 0.0);
        assert_eq!(out["cross_organ_feedback"]["cardiopulmonary"]["pulmonary_vascular_resistance_fold"], 1.0);
        assert_eq!(out["cross_organ_feedback"]["cardiopulmonary"]["rv_strain_index"], 0.0);
        assert_eq!(out["cross_organ_feedback"]["chronic_to_oncology"]["cirrhosis_hcc_active"], false);

        let vt = organ_tile_params_json(&eng, r#"{"subject":"female_ref","horizon_days":365}"#, "vessels").unwrap();
        assert_eq!(vt["endothelial_integrity"], 1.0);
        assert_eq!(vt["athero_plaque_burden"], 0.0);
        assert_eq!(vt["plaque_instability"], 0.0);
    }

    #[test]
    fn atherosclerosis_driven_by_smoking_htn_dm_ldlr_and_stabilized_by_atorvastatin() {
        let eng = load_engine();
        let high_risk = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"genes":{"LDLR":0.2},"exposures":{"smoking_pack_years":25,"active_smoker":true,"chronic_hypertension_mmhg":165,"chronic_hyperglycemia_mmol_l":11.0}}"#,
        )
        .unwrap();
        let statin = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"genes":{"LDLR":0.2},"drugs":[{"id":"atorvastatin"},{"id":"lisinopril"}],"exposures":{"smoking_pack_years":25,"active_smoker":true,"chronic_hypertension_mmhg":165,"chronic_hyperglycemia_mmol_l":11.0}}"#,
        )
        .unwrap();

        let p_u = high_risk["vessels"]["current"]["athero_plaque_burden"].as_f64().unwrap();
        let p_s = statin["vessels"]["current"]["athero_plaque_burden"].as_f64().unwrap();
        let i_u = high_risk["vessels"]["current"]["plaque_instability_index"].as_f64().unwrap();
        let i_s = statin["vessels"]["current"]["plaque_instability_index"].as_f64().unwrap();
        let e_u = high_risk["vessels"]["current"]["endothelial_integrity"].as_f64().unwrap();
        let e_s = statin["vessels"]["current"]["endothelial_integrity"].as_f64().unwrap();

        assert!(p_u > 0.55, "high-risk atherogenic load must build plaque ({p_u})");
        assert!(i_u > 0.45, "untreated inflamed plaque must be unstable ({i_u})");
        assert!(p_s < p_u * 0.72, "atorvastatin+lisinopril must slow plaque growth ({p_s} vs {p_u})");
        assert!(i_s < i_u * 0.50, "atorvastatin+lisinopril must stabilize plaque cap ({i_s} vs {i_u})");
        assert!(e_s > e_u + 0.08, "atorvastatin+lisinopril must protect endothelium ({e_s} vs {e_u})");

        // Unstable plaque (>0.40) emits monocyte endothelial inflammation route in vascular_cell_transport!
        assert!(high_risk["vascular_cell_transport"]
            .as_array()
            .unwrap()
            .iter()
            .any(|r| r["route_id"] == "athero_endothelial_inflammation" && r["cell_type"] == "monocyte"));
    }

    #[test]
    fn cardiorenal_type2_heart_failure_drives_secondary_ckd_in_normotensive_patient() {
        let eng = load_engine();
        // Normotensive (120 mmHg), normoglycemic (5.0 mmol/L) patient with severe LAD MI -> LVEF ~23%
        let out = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"mi_events":[{"day":10,"territory":"lad_anterior","occlusion_fraction":1.0,"reperfusion_delay_hours":12.0}]}"#,
        )
        .unwrap();
        let crs = &out["cross_organ_feedback"]["cardiorenal"];
        assert_eq!(crs["crs_type2_active"], true);
        let egfr_delta = crs["heart_to_kidney_egfr_delta"].as_f64().unwrap();
        let egfr_end = out["kidney"]["current"]["egfr_proxy_ml_min"].as_f64().unwrap();
        assert!(egfr_delta < -8.0, "CRS Type 2 low LVEF must drop secondary eGFR ({egfr_delta} mL/min)");
        assert!(egfr_end < 97.0, "secondary CKD eGFR must drop below baseline 105 ({egfr_end})");
        assert!(out["kidney"]["current"]["interstitial_fibrosis"].as_f64().unwrap() > 0.08);
    }

    #[test]
    fn cardiorenal_type4_ckd_drives_secondary_cardiac_dilation_without_mi() {
        let eng = load_engine();
        // Zero MIs, but severe HTN + Diabetes -> CKD eGFR < 65 -> CRS Type 4 secondary cardiac dilation!
        let out = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"exposures":{"chronic_hypertension_mmhg":180,"chronic_hyperglycemia_mmol_l":14.0}}"#,
        )
        .unwrap();
        let crs = &out["cross_organ_feedback"]["cardiorenal"];
        assert_eq!(crs["crs_type4_active"], true);
        let dil_delta = crs["kidney_to_heart_dilation_delta"].as_f64().unwrap();
        assert!(dil_delta > 0.03, "CRS Type 4 CKD must drive secondary cardiac dilation ({dil_delta})");
        assert!(out["heart"]["current"]["remote_fibrosis_fraction"].as_f64().unwrap() > 0.01);
        assert!(out["heart"]["current"]["lvef_proxy_pct"].as_f64().unwrap() < 60.0);
    }

    #[test]
    fn bidirectional_cardiorenal_comorbidity_rescued_by_guideline_quad_therapy() {
        let eng = load_engine();
        let unt = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"exposures":{"chronic_hypertension_mmhg":175,"chronic_hyperglycemia_mmol_l":13.0},"mi_events":[{"day":30,"territory":"lad_anterior","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0}]}"#,
        )
        .unwrap();
        let quad = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"drugs":[{"id":"lisinopril"},{"id":"empagliflozin"},{"id":"metoprolol"},{"id":"atorvastatin"}],"exposures":{"chronic_hypertension_mmhg":175,"chronic_hyperglycemia_mmol_l":13.0},"mi_events":[{"day":30,"territory":"lad_anterior","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0}]}"#,
        )
        .unwrap();
        assert_eq!(unt["cross_organ_feedback"]["cardiorenal"]["crs_type2_active"], true);
        assert_eq!(unt["cross_organ_feedback"]["cardiorenal"]["crs_type4_active"], true);
        assert!(
            quad["kidney"]["current"]["egfr_proxy_ml_min"].as_f64().unwrap()
                > unt["kidney"]["current"]["egfr_proxy_ml_min"].as_f64().unwrap() + 15.0
        );
        assert!(
            quad["heart"]["current"]["lvef_proxy_pct"].as_f64().unwrap()
                > unt["heart"]["current"]["lvef_proxy_pct"].as_f64().unwrap() + 5.0
        );
    }

    #[test]
    fn cardiopulmonary_emphysema_raises_pvr_and_rv_strain_cor_pulmonale() {
        let eng = load_engine();
        let out = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"exposures":{"smoking_pack_years":40,"active_smoker":true}}"#,
        )
        .unwrap();
        let cp = &out["cross_organ_feedback"]["cardiopulmonary"];
        let pvr = cp["pulmonary_vascular_resistance_fold"].as_f64().unwrap();
        let rv = cp["rv_strain_index"].as_f64().unwrap();
        assert!(pvr > 1.60, "severe emphysema must elevate PVR fold ({pvr})");
        assert!(rv > 0.35, "elevated PVR must raise RV strain ({rv})");
        assert_eq!(cp["cor_pulmonale_risk"], true);
        assert!(cp["cardiopulmonary_to_heart_dilation_delta"].as_f64().unwrap() > 0.02);
    }

    #[test]
    fn cirrhosis_couples_into_hcc_caf_stiffness_and_growth_multiplier() {
        let eng = load_engine();
        let hcc_clean = step_json(
            &eng,
            r#"{"signature":"cancer_hcc","subject":"male_ref","horizon_days":1825}"#,
        )
        .unwrap();
        let hcc_cirrh = step_json(
            &eng,
            r#"{"signature":"cancer_hcc","subject":"male_ref","horizon_days":1825,"exposures":{"alcohol_drinks_day":12,"masld_metabolic_load":0.6}}"#,
        )
        .unwrap();
        assert_eq!(hcc_clean["cross_organ_feedback"]["chronic_to_oncology"]["cirrhosis_hcc_active"], false);
        assert_eq!(hcc_cirrh["cross_organ_feedback"]["chronic_to_oncology"]["cirrhosis_hcc_active"], true);
        let gmult = hcc_cirrh["cross_organ_feedback"]["chronic_to_oncology"]["cirrhosis_hcc_growth_multiplier"].as_f64().unwrap();
        assert!(gmult > 1.12, "cirrhosis must raise HCC growth multiplier ({gmult})");
        let tm_c = &hcc_cirrh["oncology_and_stroma"]["tissue_microenv"];
        assert!(tm_c["cirrhosis_coupled_ecm_stiffness"].as_f64().unwrap() > 2.0);
        assert!(
            hcc_cirrh["organ_tile_remodeling"]["liver"]["caf_activation"].as_f64().unwrap()
                >= hcc_clean["organ_tile_remodeling"]["liver"]["caf_activation"].as_f64().unwrap()
        );
    }

    #[test]
    fn smoking_cessation_stabilizes_vascular_endothelium_and_plaque_instability() {
        let eng = load_engine();
        let cont = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1095,"exposures":{"smoking_pack_years":30,"active_smoker":true}}"#,
        )
        .unwrap();
        let quit = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1095,"exposures":{"smoking_pack_years":30,"active_smoker":true,"quit_day":365}}"#,
        )
        .unwrap();
        assert!(
            quit["vessels"]["current"]["endothelial_integrity"].as_f64().unwrap()
                > cont["vessels"]["current"]["endothelial_integrity"].as_f64().unwrap() + 0.15
        );
        assert!(
            quit["vessels"]["current"]["plaque_instability_index"].as_f64().unwrap()
                < cont["vessels"]["current"]["plaque_instability_index"].as_f64().unwrap() * 0.65
        );
    }

    #[test]
    fn healthy_brain_and_gut_liver_axis_exact_defaults() {
        let eng = load_engine();
        let out = step_json(&eng, r#"{"subject":"female_ref","horizon_days":365}"#).unwrap();
        assert_eq!(out["brain"]["current"]["glial_scar_fraction"], 0.0);
        assert_eq!(out["brain"]["current"]["viable_neuron_fraction"], 1.0);
        assert_eq!(out["brain"]["current"]["neurologic_reserve_pct"], 100.0);
        assert_eq!(out["gut_liver_axis"]["portal_lps_endotoxin_fold"], 1.0);
        assert_eq!(out["gut_liver_axis"]["gut_to_liver_fibrosis_delta"], 0.0);

        let bt = organ_tile_params_json(&eng, r#"{"subject":"female_ref","horizon_days":365}"#, "brain").unwrap();
        assert_eq!(bt["glial_scar"], 0.0);
        assert_eq!(bt["neuronal_loss"], 0.0);
        assert_eq!(bt["microglia_activation"], 0.0);
        assert_eq!(bt["bbb_leakiness"], 0.0);
    }

    #[test]
    fn stroke_penumbra_salvage_1_5h_vs_12h_and_permanent_glial_scar() {
        let eng = load_engine();
        let fast = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":365,"stroke_events":[{"day":10,"territory":"mca_left","occlusion_fraction":1.0,"reperfusion_delay_hours":1.5}]}"#,
        )
        .unwrap();
        let delayed = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1825,"stroke_events":[{"day":10,"territory":"mca_left","occlusion_fraction":1.0,"reperfusion_delay_hours":12.0}]}"#,
        )
        .unwrap();

        let v_fast = fast["brain"]["current"]["viable_neuron_fraction"].as_f64().unwrap();
        let v_del = delayed["brain"]["current"]["viable_neuron_fraction"].as_f64().unwrap();
        let s_fast = fast["brain"]["current"]["glial_scar_fraction"].as_f64().unwrap();
        let s_del = delayed["brain"]["current"]["glial_scar_fraction"].as_f64().unwrap();
        assert!(v_fast > v_del + 0.18, "1.5h reperfusion must salvage far more neurons ({v_fast} vs {v_del})");
        assert!(s_del > s_fast * 2.2, "12h delayed stroke glial scar ({s_del}) must far exceed 1.5h ({s_fast})");

        // Glial scar stays strictly permanent through Year 5!
        let days: Vec<f64> = delayed["days"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        let idx_d70 = days.iter().position(|&d| d >= 70.0).unwrap();
        let scar_s = delayed["brain"]["series"]["glial_scar_fraction"].as_array().unwrap();
        assert!(scar_s.last().unwrap().as_f64().unwrap() >= scar_s[idx_d70].as_f64().unwrap());
    }

    #[test]
    fn stroke_microglia_and_bbb_phase_peaks_and_vascular_homing() {
        let eng = load_engine();
        let acute = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":14,"stroke_events":[{"day":10,"territory":"mca_left","occlusion_fraction":1.0,"reperfusion_delay_hours":8.0}]}"#,
        )
        .unwrap();
        assert!(acute["brain"]["current"]["microglia_activation"].as_f64().unwrap() > 0.15);
        assert!(acute["brain"]["current"]["bbb_permeability"].as_f64().unwrap() > 0.15);
        assert!(acute["vascular_cell_transport"]
            .as_array()
            .unwrap()
            .iter()
            .any(|r| r["target_organ"] == "brain" && r["occlusion_territory"] == "mca_left"));
    }

    #[test]
    fn recurrent_stroke_compounds_neuronal_loss_and_statin_lowers_risk_without_regrowing_neurons() {
        let eng = load_engine();
        let s1 = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":730,"exposures":{"smoking_pack_years":20,"active_smoker":true,"chronic_hypertension_mmhg":165},"stroke_events":[{"day":30,"territory":"mca_left","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0}]}"#,
        )
        .unwrap();
        let s2 = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":730,"exposures":{"smoking_pack_years":20,"active_smoker":true,"chronic_hypertension_mmhg":165},"stroke_events":[{"day":30,"territory":"mca_left","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0},{"day":365,"territory":"mca_right","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0}]}"#,
        )
        .unwrap();
        let s2_tx = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":730,"drugs":[{"id":"atorvastatin"},{"id":"lisinopril"}],"exposures":{"smoking_pack_years":20,"active_smoker":true,"chronic_hypertension_mmhg":165},"stroke_events":[{"day":30,"territory":"mca_left","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0},{"day":365,"territory":"mca_right","occlusion_fraction":0.9,"reperfusion_delay_hours":6.0}]}"#,
        )
        .unwrap();

        assert_eq!(s2["brain"]["recurrent_stroke"], true);
        assert!(
            s2["brain"]["current"]["glial_scar_fraction"].as_f64().unwrap()
                > s1["brain"]["current"]["glial_scar_fraction"].as_f64().unwrap() + 0.18
        );
        assert!(
            s2["brain"]["current"]["neurologic_reserve_pct"].as_f64().unwrap()
                < s1["brain"]["current"]["neurologic_reserve_pct"].as_f64().unwrap() - 18.0
        );
        // Statin + ACEi lowers recurrent cerebrovascular plaque risk WITHOUT falsely regrowing dead neurons!
        assert_eq!(
            s2["brain"]["current"]["viable_neuron_fraction"],
            s2_tx["brain"]["current"]["viable_neuron_fraction"]
        );
        assert!(
            s2_tx["brain"]["current"]["recurrent_cerebrovascular_risk_index"].as_f64().unwrap()
                < s2["brain"]["current"]["recurrent_cerebrovascular_risk_index"].as_f64().unwrap() - 0.15
        );
    }

    #[test]
    fn gut_liver_axis_ibs_d_and_antibiotics_preserve_k_reserve() {
        use crate::conservation_bus::{CompartmentState, Subject};
        let eng = load_engine();
        let reference = CompartmentState::reference(Subject::FemaleRef);
        for preset in ["ibs_d", "antibiotic_day4"] {
            let req = json!({"subject":"female_ref","horizon_days":1095,
                "microbiome_preset":preset,"exposures":{"masld_metabolic_load":0.75}});
            let out = step_json(&eng, &req.to_string()).unwrap();
            let bus = &out["conservation_bus"];
            let stocks = &bus["snapshot"]["stocks"];
            let amount = |key: &str| stocks[key].as_f64().unwrap();
            let icf_k = amount("potassium_icf_mmol");
            let k = bus["snapshot"]["derived"]["serum_k_mmol_l"].as_f64().unwrap();
            let ecf = amount("plasma_volume_l") + amount("interstitial_volume_l")
                + amount("extravascular_lung_water_l");
            let peak = ["max_volume_balance_residual", "max_ion_balance_residual",
                        "max_mass_balance_residual"].map(|key| bus["audit"][key].as_f64().unwrap().abs());
            println!("K125 {preset} icf_k={icf_k} k={k} ecf={ecf} residual={peak:?}");
            // Regression bounds for loss of the cellular donor or collapse of ECF.
            assert!((0.8..1.2).contains(&(icf_k / reference.potassium_icf_mmol)));
            assert!((0.8..1.2).contains(&(ecf / reference.ecf_l())));
            assert!((3.0..5.0).contains(&k));
            assert!(peak.iter().all(|&r| r < 1e-12));
        }
    }

    #[test]
    fn portal_lps_pulse_respects_dated_drug_and_pk_boundaries() {
        let day = 86_400_000_000u64;
        for id in ["female_ref", "male_ref"] {
            let req: LivingBodyRequest = serde_json::from_value(json!({
                "subject":id,"horizon_days":7,"exposures":{"masld_metabolic_load":0.75},
                "drugs":[{"id":"semaglutide","start_day":1.5}]
            })).unwrap();
            let solve = |pulse| {
                // Same terminal fold in both arms. A future pulse must have
                // no effect on the k4 slope at the dose/pulse boundary.
                let course = liver_history::Course::with_portal(&req, &[], &[],
                    vec![(day * 3 / 2, pulse), (day * 3, 1.)], false);
                simulate_liver(&req.exposures, &[0., 1., 1.5, 3., 7.], &["semaglutide"],
                    1., &|_| 0., None, course.as_ref())
            };
            let control = solve(1.);
            let exposed = solve(3.);
            let at = |out: &LiverSimOutput, at| out.pk_scar.iter().find(|r| r.0 == at).unwrap().1;
            assert_eq!(at(&control, day * 3 / 2), at(&exposed, day * 3 / 2));
            assert!(at(&exposed, day * 3) > at(&control, day * 3));
            assert!(exposed.end_state.total_fibrosis_scar() > control.end_state.total_fibrosis_scar());
        }
    }

    #[test]
    fn portal_lps_split_and_future_fibre() {
        let eng = load_engine();
        for id in ["female_ref", "male_ref"] {
            let run = |seconds: f64, cp: &Value, fibre: Option<f64>| {
                let mut q = json!({"subject":id, "elapsed_seconds":seconds, "emit_checkpoint":true,
                    "exposures":{"masld_metabolic_load":0.75}, "checkpoint":cp});
                if let Some(g) = fibre {
                    q["daily_life"] = json!({"enabled":true, "start_hour":8,
                        "schedule":[{"minute":0,"state":"sitting"}],
                        "meals":[{"minute":480,"carb_g":75,"fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0},
                            {"minute":900,"carb_g":75,"fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0,"fibre_g":g}]});
                } else {
                    q["microbiome_preset"] = json!("ibs_d");
                }
                step_json(&eng, &q.to_string()).unwrap()
            };
            let day = 86400.;
            let whole = run(90. * day, &Value::Null, None);
            let cut = run(60. * day + 13.125, &Value::Null, None);
            let read = run(0., &cut["life_checkpoint"], None);
            let split = run(30. * day - 13.125, &read["life_checkpoint"], None);
            let delta = "/gut_liver_axis/gut_to_liver_fibrosis_delta";
            let liver = "/life_checkpoint/continuation/liver";
            for key in [liver, "/life_checkpoint/continuation/neutral_liver", delta, "/liver/current"] {
                assert!(whole.pointer(key).is_some(), "{key}");
                assert_eq!(cut.pointer(key), read.pointer(key), "zero {id} {key}");
                assert_eq!(whole.pointer(key), split.pointer(key), "split {id} {key}");
            }
            let early = |g| run(7200., &Value::Null, Some(g));
            assert_eq!(early(0.001).pointer(liver), early(25.).pointer(liver));
            let late = |g| run(day, &Value::Null, Some(g));
            let (low, high) = (late(0.001), late(25.));
            let scar = "/life_checkpoint/continuation/liver/reversible_fibrosis";
            let value = |o: &Value| o.pointer(scar).unwrap().as_f64().unwrap();
            println!("{id} 90d={} delta={} low_fibre={} high_fibre={}",
                value(&whole), whole.pointer(delta).unwrap(), value(&low), value(&high));
            assert!(value(&low) > value(&high));
            // Cutting before the second meal must reproduce both complete
            // histories, including the shared early low-fibre prefix.
            for (g, direct) in [(0.001, &low), (25., &high)] {
                let prefix = early(g);
                let replay = run(day - 7200., &prefix["life_checkpoint"], Some(g));
                assert_eq!(direct.pointer(liver), replay.pointer(liver), "meal split {id} {g}");
            }
        }
    }

    #[test]
    fn gut_liver_axis_ibs_d_and_antibiotics_raise_portal_lps_and_accelerate_masld_fibrosis() {
        let eng = load_engine();
        let base_masld = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":1095,"exposures":{"masld_metabolic_load":0.75}}"#,
        )
        .unwrap();
        let ibsd_masld = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":1095,"microbiome_preset":"ibs_d","exposures":{"masld_metabolic_load":0.75}}"#,
        )
        .unwrap();
        let abx_masld = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":1095,"microbiome_preset":"antibiotic_day4","exposures":{"masld_metabolic_load":0.75}}"#,
        )
        .unwrap();
        let fiber_masld = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":1095,"diet_fiber_g_day":40.0,"exposures":{"masld_metabolic_load":0.75}}"#,
        )
        .unwrap();

        let lps_ibs = ibsd_masld["gut_liver_axis"]["portal_lps_endotoxin_fold"].as_f64().unwrap();
        let lps_abx = abx_masld["gut_liver_axis"]["portal_lps_endotoxin_fold"].as_f64().unwrap();
        let lps_fib = fiber_masld["gut_liver_axis"]["portal_lps_endotoxin_fold"].as_f64().unwrap();
        assert!(lps_ibs > 1.25, "IBS-D dysbiosis must raise portal LPS fold ({lps_ibs})");
        assert!(lps_abx > 1.35, "Antibiotic dysbiosis must raise portal LPS fold ({lps_abx})");
        assert!(lps_fib < 0.92, "High-fiber 40 g/d butyrate must lower portal LPS below 1.0 ({lps_fib})");

        let fib_base = base_masld["liver"]["current"]["total_fibrosis_scar"].as_f64().unwrap();
        let fib_ibs = ibsd_masld["liver"]["current"]["total_fibrosis_scar"].as_f64().unwrap();
        let fib_abx = abx_masld["liver"]["current"]["total_fibrosis_scar"].as_f64().unwrap();
        let fib_hi = fiber_masld["liver"]["current"]["total_fibrosis_scar"].as_f64().unwrap();
        println!("LPS scar base={fib_base} IBS={fib_ibs} ABX={fib_abx} fibre={fib_hi} contrasts={:?}",
            [&ibsd_masld, &abx_masld, &fiber_masld].map(|o| o["gut_liver_axis"]["gut_to_liver_fibrosis_delta"].clone()));
        assert!(abx_masld["gut_liver_axis"]["gut_to_liver_fibrosis_delta"].as_f64().unwrap() > 0.);
        assert!(fib_ibs > fib_base + 0.04, "IBS-D portal LPS must accelerate MASLD fibrosis ({fib_ibs} vs {fib_base})");
        assert!(fib_abx > fib_base + 0.05, "Antibiotic portal LPS must accelerate MASLD fibrosis ({fib_abx} vs {fib_base})");
        assert!(fib_hi < fib_base - 0.02, "High-fiber 40 g/d butyrate must slow MASLD fibrosis ({fib_hi} vs {fib_base})");
        assert!(ibsd_masld["gut_liver_axis"]["gut_to_liver_fibrosis_delta"].as_f64().unwrap() > 0.04);
        assert!(fiber_masld["gut_liver_axis"]["gut_to_liver_fibrosis_delta"].as_f64().unwrap() < -0.02);
    }

    #[test]
    fn stroke_invalid_territory_fails_closed() {
        let eng = load_engine();
        assert!(step_json(&eng, r#"{"stroke_events":[{"day":10,"territory":"bogus_cerebral"}]}"#).is_err());
        assert!(step_json(&eng, r#"{"stroke_events":[{"day":10,"reperfusion_delay_hours":99}]}"#).is_err());
    }

    #[test]
    fn brain_tile_merges_stroke_and_metastasis_cleanly() {
        let eng = load_engine();
        let req = r#"{"signature":"cancer_luad","subject":"male_ref","horizon_days":1825,"stroke_events":[{"day":60,"territory":"pca","occlusion_fraction":1.0,"reperfusion_delay_hours":10.0}]}"#;
        let bt = organ_tile_params_json(&eng, req, "brain").unwrap();
        assert!(bt["glial_scar"].as_f64().unwrap() > 0.15);
        assert!(bt["neuronal_loss"].as_f64().unwrap() > 0.15);
        assert_eq!(bt["territory"], "pca");
        assert!(bt["micro_colony_burden"].as_f64().unwrap() > 0.05);
        assert!(bt["caf_activation"].as_f64().unwrap() > 0.15);
    }

    #[test]
    fn micro_pk_matches_step_host_and_explicit_fluid_profile_after_restart() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            for arm in ["healthy", "reference_gut_masld", "ibs_d_masld"] {
                let mut base = json!({"subject":subject, "horizon_days":90});
                if arm != "healthy" {
                    base["exposures"] = json!({"masld_metabolic_load":0.75});
                }
                if arm == "ibs_d_masld" {
                    base["microbiome_preset"] = json!("ibs_d");
                }
                for resume in [false, true] {
                    let mut control = None;
                    for mode in ["explicit_fluid", "standard", "bare"] {
                        let mut q = base.clone();
                        if mode != "bare" {
                            q["daily_life"] = json!({"enabled":true,"nutrition":"standard"});
                        }
                        if mode == "explicit_fluid" {
                            q["conservation_bus"] = json!({"fluid_closure":{"enabled":true}});
                        }
                        if resume {
                            q["horizon_days"] = json!(45);
                            q["emit_checkpoint"] = json!(true);
                            let prefix = step_json(&eng, &q.to_string()).unwrap();
                            assert!(prefix["life_checkpoint"]["daily_clock"].is_object());
                            q["checkpoint"] = prefix["life_checkpoint"].clone();
                        }
                        let raw = q.to_string();
                        let body = step_json(&eng, &raw).unwrap();
                        let pk = micro_pk_profile_json(&eng, &raw, "atorvastatin").unwrap();
                        let host = &body["closed_loop_physiology"];
                        assert_eq!(body["daily_life"]["nutrition"]["mode"], "standard");
                        assert!(body["conservation_bus"]["fluid_closure"].is_object());
                        for field in ["cl_hepatic_scale", "albumin_g_dl", "hepatic_blood_flow_ml_min",
                                      "gfr_ml_min", "cl_renal_scale"] {
                            assert!(host[field].is_number());
                            assert_eq!(host[field], pk["closed_loop_physiology"][field],
                                "{subject} {arm} {mode} resume={resume} {field}");
                        }
                        // The step reports a host, not a 24 h curve. Anchor the
                        // entire profile to the explicit daily + fluid protocol.
                        for field in ["hepatic_cl_plasma_ml_min","auc_0_24_mg_h_l",
                                      "unbound_auc_0_24_mg_h_l","cmax_mg_l","t_half_h"] {
                            assert!(pk[field].as_f64().unwrap() > 0.);
                        }
                        assert_eq!(pk["plasma_mg_l"].as_array().unwrap().len(), 15);
                        eprintln!("H2 {subject} {arm} {mode} resume={resume} albumin={} gfr={} qh={} scale={} clh={} auc={} cmax={} ratio={}",
                            host["albumin_g_dl"], host["gfr_ml_min"], host["hepatic_blood_flow_ml_min"],
                            host["cl_hepatic_scale"], pk["hepatic_cl_plasma_ml_min"],
                            pk["auc_0_24_mg_h_l"], pk["cmax_mg_l"], pk["auc_ratio_vs_healthy"]);
                        if let Some(expected) = &control {
                            assert_eq!(&pk, expected, "{subject} {arm} {mode} resume={resume}");
                        } else {
                            control = Some(pk);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn micro_pk_matches_step_atorvastatin_clearance_and_binding() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let raw = json!({"subject":subject, "horizon_days":90, "microbiome_preset":"ibs_d",
                "exposures":{"masld_metabolic_load":0.75},"drugs":[{"id":"atorvastatin"}]}).to_string();
            let step: Value = serde_json::from_str(&step_string(&eng, &raw).unwrap()).unwrap();
            let pk = micro_pk_profile_json(&eng, &raw, "atorvastatin").unwrap();
            let row = &step["drug_pk_pd"][0];
            assert_eq!(row["drug_id"], "atorvastatin");
            assert_eq!(row["fu_effective"], pk["fu_effective"]);
            // This probe uses hepatic disposition, and step reports total CL to 3 decimals.
            assert_eq!(pk["renal_cl_plasma_ml_min"], 0.);
            assert_eq!(row["cl_patient_ml_min"], round3(pk["hepatic_cl_plasma_ml_min"].as_f64().unwrap()));
        }
    }

    #[test]
    fn micro_pk_and_step_reject_conflicting_protocols_identically() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            for (mut q, reason) in [
                (json!({"daily_life":{"enabled":true},"neuro":{"circadian_hour":8}}), "daily_life owns clock"),
                (json!({"environment_exposure":{"mode":{"mode":"residence","snapshot_id":"synthetic"}},
                        "exposures":{"pm25_ug_m3":10}}), "conflicting manual exposures"),
                (json!({"conservation_bus":{"fluid_closure":{},"maintenance_intake":"adaptive"}}),
                    "fluid_closure forbids adaptive"),
            ] {
                q["subject"] = json!(subject);
                let raw = q.to_string();
                let err = step_string(&eng, &raw).unwrap_err();
                assert!(err.contains(reason), "{err}");
                assert_eq!(micro_pk_profile_json(&eng, &raw, "atorvastatin").unwrap_err(), err);
            }
        }
    }

    fn check_pk_window(eng: &ResearchEngine, q: &Value, profile: &Value) -> Value {
        let step = step_json(eng, &q.to_string()).unwrap();
        let row = &step["drug_pk_pd"][0];
        assert_eq!(row["drug_id"], "atorvastatin");
        assert_eq!(row["pk_window"], profile["pk_window"]);
        assert_eq!(step["closed_loop_physiology"], profile["closed_loop_physiology"]);
        assert_eq!(row["fu_effective"], profile["fu_effective"]);
        assert_eq!(profile["renal_cl_plasma_ml_min"], 0.);
        assert_eq!(row["cl_patient_ml_min"], round3(profile["hepatic_cl_plasma_ml_min"].as_f64().unwrap()));
        step
    }

    fn check_unlisted_profile(subject: &str) {
        let eng = load_engine();
        for mut q in [
            json!({"subject":subject,"horizon_days":90,"microbiome_preset":"ibs_d",
                "exposures":{"masld_metabolic_load":0.75}}),
            json!({"subject":subject,"horizon_days":3650,
                "exposures":{"chronic_hypertension_mmhg":195,"chronic_hyperglycemia_mmol_l":16}}),
        ] {
            let probe = |v: &Value| micro_pk_profile_json(&eng, &v.to_string(), "atorvastatin").unwrap();
            q["drugs"] = json!([]);
            let reference = probe(&q);
            assert_eq!(reference["pk_window"]["binding_basis"], "trailing_24h");
            assert_eq!(reference["pk_window"]["gfr_basis"], "trailing_24h");
            // Day 3650 is the last legal start and has zero exposure at the endpoint.
            let onset = (q["horizon_days"].as_u64().unwrap() + 1).min(3650);
            for list in [
                json!([{"id":"aspirin","dose_scale":0}]),
                json!([{"id":"aspirin","start_day":onset}]),
                json!([{"id":"atorvastatin"}]),
            ] {
                q["drugs"] = list;
                assert_eq!(probe(&q), reference, "{q}");
            }
            check_pk_window(&eng, &q, &reference);
            println!("PK_LIST {subject} days={} window={} auc={} ratio={}", q["horizon_days"],
                reference["pk_window"], reference["auc_0_24_mg_h_l"], reference["auc_ratio_vs_healthy"]);
        }
    }

    #[test]
    fn pk_window_unlisted_female() { check_unlisted_profile("female_ref"); }
    #[test]
    fn pk_window_unlisted_male() { check_unlisted_profile("male_ref"); }

    #[test]
    fn pk_window_first_day_and_offset() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let request = |seconds: f64| json!({"subject":subject, "elapsed_seconds":seconds,
                "emit_checkpoint":true, "drugs":[{"id":"atorvastatin"}]});
            let probe = |v: &Value| micro_pk_profile_json(&eng, &v.to_string(), "atorvastatin").unwrap();
            for seconds in [86_399.999, 86_400., 86_400.001] {
                let q = request(seconds);
                let pk = probe(&q);
                let basis = if seconds < 86_400. { "endpoint" } else { "trailing_24h" };
                for k in ["binding_basis", "gfr_basis"] {
                    assert_eq!(pk["pk_window"][k], basis);
                }
                check_pk_window(&eng, &q, &pk);
                println!("PK_DAY {subject} t={seconds} window={} instantaneous={} auc={} ratio={}",
                    pk["pk_window"], pk["closed_loop_physiology"]["albumin_g_dl"],
                    pk["auc_0_24_mg_h_l"], pk["auc_ratio_vs_healthy"]);
            }
            let first = step_json(&eng, &request(43_200.).to_string()).unwrap();
            let mut resumed = request(86_400.);
            resumed["checkpoint"] = first["life_checkpoint"].clone();
            let direct = request(129_600.);
            let a = probe(&direct);
            let b = probe(&resumed);
            let x = check_pk_window(&eng, &direct, &a);
            let y = check_pk_window(&eng, &resumed, &b);
            assert_eq!(x["drug_pk_pd"], y["drug_pk_pd"]);
            assert_eq!(a["pk_window"], b["pk_window"]);
            assert_eq!(a["auc_0_24_mg_h_l"], b["auc_0_24_mg_h_l"]);
            assert_eq!(a["fu_effective"], b["fu_effective"]);
        }
    }

    fn bricker_ckd10y(subject: &str, metformin: bool) {
        use crate::conservation_bus::{CompartmentState, Subject};
        let eng = load_engine();
        let mut q = json!({"subject":subject, "horizon_days":3650,
            "exposures":{"chronic_hypertension_mmhg":185,"chronic_hyperglycemia_mmol_l":16.0}});
        if metformin {
            q["exposures"]["chronic_hypertension_mmhg"] = json!(195);
            q["drugs"] = json!([{"id":"metformin"},{"id":"atorvastatin"}]);
        } else {
            q["bone_mineral"] = json!({"active":true});
            q["iron_heme"] = json!({"active":true});
        }
        let raw = q.to_string();
        let step = step_json(&eng, &raw).unwrap();
        let bus = &step["conservation_bus"];
        let stocks = &bus["snapshot"]["stocks"];
        let ecf: f64 = ["plasma_volume_l", "interstitial_volume_l", "extravascular_lung_water_l"]
            .iter().map(|&key| stocks[key].as_f64().unwrap()).sum();
        let reference = CompartmentState::reference(match subject {
            "female_ref" => Subject::FemaleRef,
            "male_ref" => Subject::MaleRef,
            _ => unreachable!(),
        });
        let hco3 = stocks["hco3_ecf_mmol"].as_f64().unwrap() / ecf;
        let residual = ["max_volume_balance_residual", "max_ion_balance_residual",
                        "max_mass_balance_residual"].map(|k| bus["audit"][k].as_f64().unwrap().abs());
        let host = &step["closed_loop_physiology"];
        println!("BRICKER {subject} met={metformin} ecf={ecf} hco3={hco3} gfr={} residual={residual:?}",
            host["gfr_ml_min"]);
        assert!((0.9..1.2).contains(&(ecf / reference.ecf_l())));
        assert!((20.0..=24.0).contains(&hco3));
        assert!(residual.iter().all(|&x| x < 1e-12));
        assert_eq!(step["daily_life"]["nutrition"]["meal_events"].as_array().unwrap().len(), 10950);
        if metformin {
            let pk = micro_pk_profile_json(&eng, &raw, "metformin").unwrap();
            assert!(host["gfr_ml_min"].is_number());
            assert_eq!(host, &pk["closed_loop_physiology"]);
            let row = &step["drug_pk_pd"][0];
            assert_eq!(row["drug_id"], "metformin");
            let cl = pk["renal_cl_plasma_ml_min"].as_f64().unwrap()
                + pk["hepatic_cl_plasma_ml_min"].as_f64().unwrap();
            assert_eq!(row["cl_patient_ml_min"], round3(cl));
        }
    }

    #[test]
    fn bricker_w2_h03_female() { bricker_ckd10y("female_ref", false); }
    #[test]
    fn bricker_w2_h03_male() { bricker_ckd10y("male_ref", false); }
    #[test]
    fn bricker_micro_pk_female() { bricker_ckd10y("female_ref", true); }
    #[test]
    fn bricker_micro_pk_male() { bricker_ckd10y("male_ref", true); }

    #[test]
    fn micro_pk_profile_couples_ckd_cirrhosis_and_gbm_to_drugflow() {
        let eng = load_engine();
        let ckd_req = r#"{"subject":"male_ref","horizon_days":3650,"exposures":{"chronic_hypertension_mmhg":195,"chronic_hyperglycemia_mmol_l":16.0},"drugs":[{"id":"metformin"},{"id":"atorvastatin"}]}"#;
        let met = micro_pk_profile_json(&eng, ckd_req, "metformin").unwrap();
        let atv = micro_pk_profile_json(&eng, ckd_req, "atorvastatin").unwrap();
        assert!(met["auc_ratio_vs_healthy"].as_f64().unwrap() > 2.5);
        assert!((atv["unbound_auc_ratio_vs_healthy"].as_f64().unwrap() - 1.0).abs() < 0.08);
        let atv_total = atv["auc_ratio_vs_healthy"].as_f64().unwrap();
        assert!((0.80..=1.05).contains(&atv_total));
        assert_eq!(met["t_hours"].as_array().unwrap().len(), 15);

        let cir_req = r#"{"subject":"male_ref","horizon_days":3650,"exposures":{"alcohol_drinks_day":10.0,"masld_metabolic_load":0.90},"drugs":[{"id":"sorafenib"}]}"#;
        let sor = micro_pk_profile_json(&eng, cir_req, "sorafenib").unwrap();
        assert!(sor["unbound_auc_ratio_vs_healthy"].as_f64().unwrap() > 2.0);

        let gbm_req = r#"{"subject":"male_ref","horizon_days":365,"signature":"cancer_gbm","drugs":[{"id":"cetuximab"},{"id":"temozolomide"}]}"#;
        let cet = micro_pk_profile_json(&eng, gbm_req, "cetuximab").unwrap();
        let tmz = micro_pk_profile_json(&eng, gbm_req, "temozolomide").unwrap();
        let cet_ratio = cet["brain_unbound_auc_0_24_mg_h_l"].as_f64().unwrap()
            / cet["auc_0_24_mg_h_l"].as_f64().unwrap().max(1e-9);
        assert!(cet_ratio < 0.01);
        assert!(tmz["brain_unbound_auc_0_24_mg_h_l"].as_f64().unwrap() > 6.5);
    }

    #[test]
    fn gbm_clonal_oncology_attenuates_bbb_excluded_cetuximab_vs_temozolomide() {
        let eng = load_engine();
        let gbm_cet = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":365,"signature":"cancer_gbm","drugs":[{"id":"cetuximab"}]}"#,
        )
        .unwrap();
        let gbm_tmz = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":365,"signature":"cancer_gbm","drugs":[{"id":"temozolomide"}]}"#,
        )
        .unwrap();
        let crc_cet = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":365,"signature":"cancer_crc","drugs":[{"id":"cetuximab"}]}"#,
        )
        .unwrap();
        let nadir_gbm_cet = gbm_cet["oncology_and_stroma"]["clonal_relapse"]["nadir_fraction"]
            .as_f64()
            .unwrap();
        let nadir_gbm_tmz = gbm_tmz["oncology_and_stroma"]["clonal_relapse"]["nadir_fraction"]
            .as_f64()
            .unwrap();
        let nadir_crc_cet = crc_cet["oncology_and_stroma"]["clonal_relapse"]["nadir_fraction"]
            .as_f64()
            .unwrap();
        assert!(
            nadir_gbm_cet > 0.10,
            "BBB-excluded cetuximab must NOT induce deep MRD nadir in GBM (got {nadir_gbm_cet})"
        );
        assert!(
            nadir_gbm_tmz < 0.01,
            "CNS-penetrant temozolomide must induce deep MRD nadir in GBM (got {nadir_gbm_tmz})"
        );
        assert!(
            nadir_crc_cet < 0.01,
            "cetuximab must still induce deep MRD nadir in peripheral CRC (got {nadir_crc_cet})"
        );
    }

    #[test]
    fn cross_system_rhabdo_k_and_dka_acidosis_drive_cardiac_arrhythmia_risk() {
        let eng = load_engine();
        let base = step_json(&eng, r#"{"subject":"male_ref","horizon_days":7}"#).unwrap();
        assert_eq!(base["acute_clinical"]["heart_arrhythmia_and_thrombus"]["hyperkalemia_arrhythmia_risk_index"], 0.0);
        assert_eq!(base["acute_clinical"]["heart_arrhythmia_and_thrombus"]["acidosis_cardiac_depression_risk"], 0.0);

        let rhabdo = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":7,"systemic_clinical":{"rhabdomyolysis_severity":0.90}}"#,
        )
        .unwrap();
        let rhabdo_hyd = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":7,"systemic_clinical":{"rhabdomyolysis_severity":0.90,"rhabdo_hydration_given":true}}"#,
        )
        .unwrap();
        let k_untx = rhabdo["acute_clinical"]["heart_arrhythmia_and_thrombus"]["effective_serum_k_mmol_l"]
            .as_f64()
            .unwrap();
        let risk_untx = rhabdo["acute_clinical"]["heart_arrhythmia_and_thrombus"]["hyperkalemia_arrhythmia_risk_index"]
            .as_f64()
            .unwrap();
        let risk_hyd = rhabdo_hyd["acute_clinical"]["heart_arrhythmia_and_thrombus"]["hyperkalemia_arrhythmia_risk_index"]
            .as_f64()
            .unwrap();
        assert!(k_untx > 5.8, "rhabdo must propagate K+ into cardiac module, got {k_untx}");
        assert!(risk_untx > 0.30, "severe rhabdo hyperkalaemia must elevate arrhythmia risk, got {risk_untx}");
        assert!(risk_hyd < risk_untx * 0.5, "hydration must blunt hyperkalaemia arrhythmia risk");

        let dka = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":3,"systemic_clinical":{"t1d_insulin_deficiency":1.0}}"#,
        )
        .unwrap();
        let dka_tx = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":3,"systemic_clinical":{"t1d_insulin_deficiency":1.0,"dka_fluids_given":true},"drugs":[{"id":"insulin"}]}"#,
        )
        .unwrap();
        let acid_untx = dka["acute_clinical"]["heart_arrhythmia_and_thrombus"]["acidosis_cardiac_depression_risk"]
            .as_f64()
            .unwrap();
        let acid_tx = dka_tx["acute_clinical"]["heart_arrhythmia_and_thrombus"]["acidosis_cardiac_depression_risk"]
            .as_f64()
            .unwrap();
        assert!(acid_untx > 0.10, "untreated DKA acidosis must elevate cardiac depression risk");
        assert_eq!(acid_tx, 0.0, "insulin+fluids DKA rescue must clear acidosis cardiac risk");
    }

    #[test]
    fn cross_system_burn_rhabdo_micro_pk_and_menstrual_luteal_coupling() {
        let eng = load_engine();
        let burn_req = r#"{"subject":"male_ref","horizon_days":7,"systemic_clinical":{"thermal_burn_tbsa_pct":45.0},"drugs":[{"id":"metformin"},{"id":"sorafenib"}]}"#;
        let met_burn = micro_pk_profile_json(&eng, burn_req, "metformin").unwrap();
        let sor_burn = micro_pk_profile_json(&eng, burn_req, "sorafenib").unwrap();
        assert!(
            met_burn["auc_ratio_vs_healthy"].as_f64().unwrap() > 1.45,
            "45% TBSA burn AKI must elevate metformin micro-PK AUC ratio"
        );
        assert!(
            sor_burn["fu_effective"].as_f64().unwrap() > 0.006,
            "45% TBSA burn hypoalbuminaemia must raise sorafenib unbound fraction in micro-PK"
        );

        let rhabdo_req = r#"{"subject":"male_ref","horizon_days":7,"systemic_clinical":{"rhabdomyolysis_severity":0.90},"drugs":[{"id":"sotalol"}]}"#;
        let sot_rhabdo = micro_pk_profile_json(&eng, rhabdo_req, "sotalol").unwrap();
        assert!(
            sot_rhabdo["auc_ratio_vs_healthy"].as_f64().unwrap() > 2.0,
            "rhabdomyolysis AKI must spike renally cleared sotalol micro-PK AUC"
        );

        let fem_luteal = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":7,"systemic_clinical":{"menstrual_cycle_day":21}}"#,
        )
        .unwrap();
        let mal_luteal = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":7,"systemic_clinical":{"menstrual_cycle_day":21}}"#,
        )
        .unwrap();
        assert!(
            fem_luteal["closed_loop_physiology"]["core_temp_delta_c"].as_f64().unwrap() > 0.35,
            "female_ref luteal day 21 must surface core_temp_delta_c in closed_loop_physiology"
        );
        assert_eq!(mal_luteal["closed_loop_physiology"]["core_temp_delta_c"], 0.0);
        assert_eq!(mal_luteal["closed_loop_physiology"]["menstrual_pv_shift_pct"], 0.0);
    }

    #[test]
    fn polypharmacy_ddi_alerts_micro_pk_qtc_and_extended_tile_remodeling() {
        let eng = load_engine();
        let healthy = step_json(&eng, r#"{"subject":"female_ref","horizon_days":30}"#).unwrap();
        assert!(healthy["ddi_alerts"].as_array().unwrap().is_empty());
        let ext_h = &healthy["extended_organ_tile_remodeling"];
        assert_eq!(ext_h["brain"]["amyloid_plaque"], 0.0);
        assert_eq!(ext_h["brain"]["hippocampal_atrophy"], 0.0);
        assert_eq!(ext_h["brain"]["demyelination"], 0.0);
        assert_eq!(ext_h["liver"]["zone3_necrosis"], 0.0);
        assert_eq!(ext_h["eye"]["pericyte_loss"], 0.0);

        // Fluoxetine + Metoprolol -> major CYP2D6 DDI alert + ~3.18x AUC; zero-dose perpetrator -> 0 alerts
        let met_flx = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":30,"drugs":[{"id":"metoprolol"},{"id":"fluoxetine"}]}"#,
        )
        .unwrap();
        let met_zero = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":30,"drugs":[{"id":"metoprolol"},{"id":"fluoxetine","dose_scale":0.0}]}"#,
        )
        .unwrap();
        assert_eq!(met_flx["ddi_alerts"].as_array().unwrap().len(), 1);
        assert_eq!(met_flx["ddi_alerts"][0]["perpetrator"], "fluoxetine");
        assert_eq!(met_flx["ddi_alerts"][0]["victim"], "metoprolol");
        assert!(met_zero["ddi_alerts"].as_array().unwrap().is_empty());

        // Clarithromycin + Osimertinib compounds hERG QTc vs monotherapy osimertinib
        let osi_mono = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":30,"drugs":[{"id":"osimertinib"}]}"#,
        )
        .unwrap();
        let osi_clr = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":30,"drugs":[{"id":"osimertinib"},{"id":"clarithromycin"}]}"#,
        )
        .unwrap();
        // Derive the exposure-dependent hERG contribution rather than assuming
        // all CYP3A substrates have the same minimum change in QTc.
        let delta=|v:&Value|{
            let x=0.14*v["drug_pk_pd"][0]["auc_fold_vs_healthy"].as_f64().unwrap();
            115.*x/(0.95+x)
        };
        let qt=|v:&Value|v["acute_clinical"]["heart_arrhythmia_and_thrombus"]["qtc_ms"].as_f64().unwrap();
        assert!(qt(&osi_clr)>qt(&osi_mono));
        assert!(((qt(&osi_clr)-qt(&osi_mono))-(delta(&osi_clr)-delta(&osi_mono))).abs()<0.02);

        // Extended tile remodeling populates cleanly under AD + APAP DILI + Diabetic Retinopathy
        let dis = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":3650,"exposures":{"chronic_hyperglycemia_mmol_l":14.0},"neuro":{"preset":"alzheimers","apoe4_copies":2},"acute_clinical":{"acetaminophen_overdose_g":30.0}}"#,
        )
        .unwrap();
        let ext_d = &dis["extended_organ_tile_remodeling"];
        assert!(ext_d["brain"]["amyloid_plaque"].as_f64().unwrap() > 0.40);
        assert!(ext_d["brain"]["hippocampal_atrophy"].as_f64().unwrap() > 0.05);
        assert!(ext_d["liver"]["zone3_necrosis"].as_f64().unwrap() > 0.40);
        assert!(ext_d["eye"]["pericyte_loss"].as_f64().unwrap() > 0.40);
        assert!(ext_d["eye"]["retinal_neovasc"].as_f64().unwrap() > 0.30);

        // ARDS, arterial plaque & hypocellular marrow native-to-3D wiring (exact 0.0 healthy -> active disease)
        assert_eq!(healthy["organ_tile_remodeling"]["lungs"]["ards_shunt"], 0.0);
        assert_eq!(healthy["organ_tile_remodeling"]["lungs"]["alveolar_edema"], 0.0);
        assert_eq!(healthy["organ_tile_remodeling"]["bone_marrow"]["marrow_neutropenia"], 0.0);
        assert_eq!(healthy["organ_tile_remodeling"]["vessels"]["athero_plaque_burden"], 0.0);
        assert_eq!(healthy["organ_tile_remodeling"]["vessels"]["plaque_instability"], 0.0);

        let ards = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":7,"acute_clinical":{"viral_pneumonia_severity":0.9,"fio2_fraction":0.6}}"#,
        )
        .unwrap();
        assert!(ards["organ_tile_remodeling"]["lungs"]["ards_shunt"].as_f64().unwrap() > 0.3);
        assert!(ards["organ_tile_remodeling"]["lungs"]["alveolar_edema"].as_f64().unwrap() > 0.4);

        let neut = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":28,"drugs":[{"id":"doxorubicin"}],"acute_clinical":{"chemo_cycle_day":12}}"#,
        )
        .unwrap();
        assert!(neut["organ_tile_remodeling"]["bone_marrow"]["marrow_neutropenia"].as_f64().unwrap() > 0.5);

        // Section E Trauma markers (exact 0.0 healthy -> active bone fracture, dermal incision & tension PTX)
        assert_eq!(healthy["organ_tile_remodeling"]["bone"]["fracture_callus"], 0.0);
        assert_eq!(healthy["organ_tile_remodeling"]["skin"]["incision_wound"], 0.0);
        assert_eq!(healthy["organ_tile_remodeling"]["lungs"]["pneumothorax_collapse"], 0.0);

        let frac = step_json(
            &eng,
            r#"{"subject":"female_ref","horizon_days":21,"trauma":{"blunt_impact":{"site":"femur","energy_joules":450,"immobilized":true}}}"#,
        )
        .unwrap();
        assert!(frac["organ_tile_remodeling"]["bone"]["fracture_callus"].as_f64().unwrap() > 0.3);

        let wound = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":2,"trauma":{"penetrating":{"site":"skin","depth_mm":4,"length_mm":40}}}"#,
        )
        .unwrap();
        assert!(wound["organ_tile_remodeling"]["skin"]["incision_wound"].as_f64().unwrap() > 0.3);

        let ptx_unt = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1,"trauma":{"penetrating":{"site":"chest_pleura","depth_mm":40,"length_mm":25,"elapsed_minutes":45}}}"#,
        )
        .unwrap();
        let ptx_dec = step_json(
            &eng,
            r#"{"subject":"male_ref","horizon_days":1,"trauma":{"penetrating":{"site":"chest_pleura","depth_mm":40,"length_mm":25,"elapsed_minutes":45,"intervention":"needle_decompression","intervention_delay_min":15}}}"#,
        )
        .unwrap();
        let ptx_u_val = ptx_unt["organ_tile_remodeling"]["lungs"]["pneumothorax_collapse"].as_f64().unwrap();
        let ptx_d_val = ptx_dec["organ_tile_remodeling"]["lungs"]["pneumothorax_collapse"].as_f64().unwrap();
        assert!(ptx_u_val > 0.5, "untreated PTX collapse={ptx_u_val}");
        assert!(ptx_d_val < 0.15 && ptx_d_val < ptx_u_val * 0.2, "decompressed PTX collapse={ptx_d_val} vs {ptx_u_val}");
    }

    #[test]
    fn custom_drug_cohort_applies_leave_one_out_ddi_parity_with_catalog() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let cat_req = format!(
                r#"{{"subject":"{subject}","n_patients":100,"seed":21,"horizon_days":30,"drugs":[{{"id":"warfarin","dose_scale":1.0}},{{"id":"amiodarone","dose_scale":1.0}}]}}"#
            );
            let cust_req = format!(
                r#"{{"subject":"{subject}","n_patients":100,"seed":21,"horizon_days":30,"drugs":[{{"id":"amiodarone","dose_scale":1.0}}],"custom_drug":{{"name":"custom_cyp2c9_probe","mw_da":308.33,"log_p":2.7,"fu_p":0.01,"f_renal":0.01,"cl_int_ml_min":350.0,"cyp_pathway":"CYP2C9","ic50_um":0.5,"dose_mg":5.0,"pgp_efflux":false,"target_organ":"liver"}}}}"#
            );
            let cat = crate::cohort::run_cohort_json(&eng, &cat_req).unwrap();
            let cust = crate::cohort::run_cohort_json(&eng, &cust_req).unwrap();
            let cat_med = cat["clinical_endpoints"]["ddi_max_auc_fold"]["median"].as_f64().unwrap();
            let cust_med = cust["clinical_endpoints"]["ddi_max_auc_fold"]["median"].as_f64().unwrap();
            assert!(
                (cust_med - cat_med).abs() < 0.05 && cust_med > 2.5,
                "{subject}: custom cohort ddi_max_auc_fold median={cust_med} vs catalog={cat_med}"
            );
            assert_eq!(
                cust["clinical_endpoints"]["ddi_major_alert_fraction"].as_f64().unwrap(),
                1.0,
                "{subject}: expected 100% major alert fraction for custom CYP2C9 + amiodarone"
            );
            // Near-zero perpetrator must remain neutral with zero DDI fields emitted
            let zero_req = format!(
                r#"{{"subject":"{subject}","n_patients":40,"seed":21,"horizon_days":30,"drugs":[{{"id":"amiodarone","dose_scale":1e-9}}],"custom_drug":{{"name":"custom_cyp2c9_probe","mw_da":308.33,"log_p":2.7,"fu_p":0.01,"f_renal":0.01,"cl_int_ml_min":350.0,"cyp_pathway":"CYP2C9","ic50_um":0.5,"dose_mg":5.0,"pgp_efflux":false,"target_organ":"liver"}}}}"#
            );
            let z = crate::cohort::run_cohort_json(&eng, &zero_req).unwrap();
            assert!(
                z["clinical_endpoints"].get("ddi_max_auc_fold").is_none(),
                "{subject}: expected neutral DDI at 1e-9 perpetrator"
            );
        }
    }

    #[test]
    fn organ_tile_remodeling_emits_mitotic_phase_and_resistant_fraction_cleanly() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            // Healthy baseline: exact 0.0 for both resistant_fraction and mitotic_phase on every core organ
            let healthy = step_json(
                &eng,
                &format!(r#"{{"subject":"{subject}","horizon_days":365}}"#),
            )
            .unwrap();
            for &organ in &CORE_ORGANS {
                assert_eq!(
                    healthy["organ_tile_remodeling"][organ]["resistant_fraction"].as_f64().unwrap(),
                    0.0,
                    "{subject} healthy {organ} resistant_fraction must be 0.0"
                );
                assert_eq!(
                    healthy["organ_tile_remodeling"][organ]["mitotic_phase"].as_f64().unwrap(),
                    0.0,
                    "{subject} healthy {organ} mitotic_phase must be 0.0"
                );
            }

            // Untreated LUAD at 365 d: deterministic mitotic_phase = fract(365/18) = 0.2778
            let expected_365 = round4((365.0_f64 / 18.0).fract());
            let luad = step_json(
                &eng,
                &format!(r#"{{"subject":"{subject}","horizon_days":365,"signature":"cancer_luad"}}"#),
            )
            .unwrap();
            assert_eq!(
                luad["organ_tile_remodeling"]["lungs"]["mitotic_phase"].as_f64().unwrap(),
                expected_365
            );
            assert!(
                luad["organ_tile_remodeling"]["lungs"]["resistant_fraction"].as_f64().unwrap() < 0.2,
                "{subject} untreated LUAD primary resistant_fraction should stay low"
            );
            assert_eq!(
                luad["organ_tile_remodeling"]["heart"]["mitotic_phase"].as_f64().unwrap(),
                0.0
            );
            assert_eq!(
                luad["organ_tile_remodeling"]["heart"]["resistant_fraction"].as_f64().unwrap(),
                0.0
            );

            // Osimertinib-relapsed LUAD at 1825 d: high resistant_fraction on primary & seeded metastasis,
            // exact mitotic_phase = fract(1825/18) = 0.3889, 0.0 on non-tumour organs
            let expected_1825 = round4((1825.0_f64 / 18.0).fract());
            let relapse = step_json(
                &eng,
                &format!(
                    r#"{{"subject":"{subject}","horizon_days":1825,"signature":"cancer_luad","drugs":[{{"id":"osimertinib","dose_scale":1.0}}]}}"#
                ),
            )
            .unwrap();
            let lung_res = relapse["organ_tile_remodeling"]["lungs"]["resistant_fraction"]
                .as_f64()
                .unwrap();
            assert!(
                lung_res > 0.7,
                "{subject} osimertinib relapse lungs resistant_fraction={lung_res} (expected > 0.7)"
            );
            assert_eq!(
                relapse["organ_tile_remodeling"]["lungs"]["mitotic_phase"].as_f64().unwrap(),
                expected_1825
            );
            let liver_burden = relapse["organ_tile_remodeling"]["liver"]["micro_colony_burden"]
                .as_f64()
                .unwrap();
            assert!(liver_burden > 0.1, "{subject} expected seeded liver metastasis, got {liver_burden}");
            assert!(
                relapse["organ_tile_remodeling"]["liver"]["resistant_fraction"].as_f64().unwrap() > 0.5
            );
            assert_eq!(
                relapse["organ_tile_remodeling"]["liver"]["mitotic_phase"].as_f64().unwrap(),
                expected_1825
            );
            if let Some(adrenal) = relapse["organ_tile_remodeling"].get("adrenal") {
                if adrenal["micro_colony_burden"].as_f64().unwrap() > 0.0 {
                    assert_eq!(adrenal["mitotic_phase"].as_f64().unwrap(), expected_1825);
                    assert!(adrenal["resistant_fraction"].as_f64().unwrap() > 0.5);
                }
            }
            assert_eq!(
                relapse["organ_tile_remodeling"]["heart"]["resistant_fraction"].as_f64().unwrap(),
                0.0
            );
            assert_eq!(
                relapse["organ_tile_remodeling"]["heart"]["mitotic_phase"].as_f64().unwrap(),
                0.0
            );
        }
    }

    #[test]
    fn midcourse_therapy_addition_is_strictly_causal_c0_continuous_and_progressively_clears() {
        let eng = load_engine();

        // Fail-closed validation of invalid start_day
        for bad in [
            r#"{"subject":"female_ref","horizon_days":180,"drugs":[{"id":"bevacizumab","start_day":-1}]}"#,
            r#"{"subject":"female_ref","horizon_days":180,"drugs":[{"id":"bevacizumab","start_day":4000}]}"#,
        ] {
            assert!(step_json(&eng, bad).is_err(), "expected validation failure for {bad}");
        }

        for subject in ["female_ref", "male_ref"] {
            // 1. Strict pre-start_day causality: at t = 900.0, adding bevacizumab@900 is BIT-IDENTICAL to mono osimertinib
            let mono_900 = step_json(
                &eng,
                &format!(
                    r#"{{"subject":"{subject}","horizon_days":900,"signature":"cancer_luad","drugs":[{{"id":"osimertinib","dose_scale":1.0}}]}}"#
                ),
            )
            .unwrap();
            let mid_900 = step_json(
                &eng,
                &format!(
                    r#"{{"subject":"{subject}","horizon_days":900,"signature":"cancer_luad","drugs":[{{"id":"osimertinib","dose_scale":1.0}},{{"id":"bevacizumab","dose_scale":1.0,"start_day":900}}]}}"#
                ),
            )
            .unwrap();
            assert_eq!(
                mono_900["oncology_and_stroma"], mid_900["oncology_and_stroma"],
                "{subject}: t == start_day must be bit-identical to omitting delayed drug"
            );
            assert_eq!(
                mono_900["organ_tile_remodeling"], mid_900["organ_tile_remodeling"],
                "{subject}: organ_tile_remodeling at t == start_day must be bit-identical"
            );

            // 2. Exact C0 continuity across start_day (900.0 -> 900.001 has zero step jump!)
            let mid_900_eps = step_json(
                &eng,
                &format!(
                    r#"{{"subject":"{subject}","horizon_days":900.001,"signature":"cancer_luad","drugs":[{{"id":"osimertinib","dose_scale":1.0}},{{"id":"bevacizumab","dose_scale":1.0,"start_day":900}}]}}"#
                ),
            )
            .unwrap();
            let b900 = mid_900["organ_tile_remodeling"]["lungs"]["micro_colony_burden"].as_f64().unwrap();
            let b900e = mid_900_eps["organ_tile_remodeling"]["lungs"]["micro_colony_burden"].as_f64().unwrap();
            let c900 = mid_900["oncology_and_stroma"]["tissue_microenv"]["ctc_flux"]
                .as_array().unwrap().last().unwrap().as_f64().unwrap();
            let c900e = mid_900_eps["oncology_and_stroma"]["tissue_microenv"]["ctc_flux"]
                .as_array().unwrap().last().unwrap().as_f64().unwrap();
            assert!((b900e - b900).abs() < 1e-3, "{subject}: burden jumped across start_day ({b900} -> {b900e})");
            assert!((c900e - c900).abs() < 1e-3, "{subject}: ctc_flux jumped across start_day ({c900} -> {c900e})");

            // 3. Progressive multi-week CTC clearance & tumour regression over +7 -> +30 -> +90 -> +180 d
            let mut ctc_seq = Vec::new();
            let mut burden_seq = Vec::new();
            for &h in &[900.0, 907.0, 930.0, 990.0, 1080.0] {
                let s = step_json(
                    &eng,
                    &format!(
                        r#"{{"subject":"{subject}","horizon_days":{h},"signature":"cancer_luad","drugs":[{{"id":"osimertinib","dose_scale":1.0}},{{"id":"bevacizumab","dose_scale":1.0,"start_day":900}}]}}"#
                    ),
                )
                .unwrap();
                let ctc = s["oncology_and_stroma"]["tissue_microenv"]["ctc_flux"]
                    .as_array().unwrap().last().unwrap().as_f64().unwrap();
                let bur = s["organ_tile_remodeling"]["lungs"]["micro_colony_burden"].as_f64().unwrap();
                ctc_seq.push(ctc);
                burden_seq.push(bur);
            }
            // No 1-frame instant vanish at +7d, progressive decline across 900 -> 930 -> 990 -> 1080
            assert!(ctc_seq[1] > ctc_seq[0] * 0.5, "{subject}: CTC vanished too fast at +7d ({ctc_seq:?})");
            assert!(ctc_seq[2] < ctc_seq[0], "{subject}: CTC must drop by +30d ({ctc_seq:?})");
            assert!(ctc_seq[3] < ctc_seq[2], "{subject}: CTC must keep dropping +30d -> +90d ({ctc_seq:?})");
            assert!(ctc_seq[4] < ctc_seq[3], "{subject}: CTC must keep dropping +90d -> +180d ({ctc_seq:?})");
            assert!(burden_seq[4] < burden_seq[0] * 0.7, "{subject}: relapsing tumour must regress by +180d ({burden_seq:?})");

            // 4. Mid-course pembrolizumab at Day 600 progressively boosts CD8+ T-cell infiltration
            let p_600 = step_json(
                &eng,
                &format!(
                    r#"{{"subject":"{subject}","horizon_days":600,"signature":"cancer_luad","drugs":[{{"id":"pembrolizumab","dose_scale":1.0,"start_day":600}}]}}"#
                ),
            )
            .unwrap();
            let p_690 = step_json(
                &eng,
                &format!(
                    r#"{{"subject":"{subject}","horizon_days":690,"signature":"cancer_luad","drugs":[{{"id":"pembrolizumab","dose_scale":1.0,"start_day":600}}]}}"#
                ),
            )
            .unwrap();
            let t600 = p_600["organ_tile_remodeling"]["lungs"]["t_cell_infiltration"].as_f64().unwrap();
            let t690 = p_690["organ_tile_remodeling"]["lungs"]["t_cell_infiltration"].as_f64().unwrap();
            assert!(t690 > t600 + 0.05, "{subject}: mid-course pembrolizumab must boost CD8 infiltration ({t600} -> {t690})");

            // 5. dose_scale -> 1e-9 continuity on delayed drug at Day 1080
            let mono_1080 = step_json(
                &eng,
                &format!(
                    r#"{{"subject":"{subject}","horizon_days":1080,"signature":"cancer_luad","drugs":[{{"id":"osimertinib","dose_scale":1.0}}]}}"#
                ),
            )
            .unwrap();
            let eps_1080 = step_json(
                &eng,
                &format!(
                    r#"{{"subject":"{subject}","horizon_days":1080,"signature":"cancer_luad","drugs":[{{"id":"osimertinib","dose_scale":1.0}},{{"id":"bevacizumab","dose_scale":1e-9,"start_day":900}}]}}"#
                ),
            )
            .unwrap();
            let bm = mono_1080["organ_tile_remodeling"]["lungs"]["micro_colony_burden"].as_f64().unwrap();
            let be = eps_1080["organ_tile_remodeling"]["lungs"]["micro_colony_burden"].as_f64().unwrap();
            assert!((be - bm).abs() < 1e-4, "{subject}: delayed dose_scale=1e-9 jumped ({bm} -> {be})");
        }
    }

    #[test]
    fn late_adrenal_challenge_under_preexisting_thyroid_keeps_independent_hpa_clock() {
        let eng = load_engine();
        const DAY_US: u64 = 86_400_000_000;
        for subject in ["female_ref", "male_ref"] {
            let h30 = step_json(
                &eng,
                &json!({ "subject": subject, "horizon_days": 30, "emit_checkpoint": true }).to_string(),
            ).unwrap();
            let thy_in = json!({ "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0 });
            let thy30 = step_json(
                &eng,
                &json!({ "subject": subject, "horizon_days": 30, "endocrine_axes": thy_in, "emit_checkpoint": true }).to_string(),
            ).unwrap();
            assert_eq!(thy30["life_checkpoint"]["axes_age_us"].as_u64(), Some(30 * DAY_US));
            assert!(thy30["life_checkpoint"].get("hpa_age_us").is_none());

            // 1. Late surgical_stress_load at 1h, 6h, 24h after 30d constant thyroid matches 30d healthy + stress
            for hrs in [1u64, 6, 24] {
                let sec = hrs * 3600;
                let after_h = step_json(
                    &eng,
                    &json!({
                        "subject": subject, "elapsed_seconds": sec,
                        "endocrine_axes": { "surgical_stress_load": 0.8 },
                        "checkpoint": h30["life_checkpoint"],
                    }).to_string(),
                ).unwrap();
                let after_thy = step_json(
                    &eng,
                    &json!({
                        "subject": subject, "elapsed_seconds": sec,
                        "endocrine_axes": { "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0, "surgical_stress_load": 0.8 },
                        "checkpoint": thy30["life_checkpoint"], "emit_checkpoint": true,
                    }).to_string(),
                ).unwrap();
                let thy_only = step_json(
                    &eng,
                    &json!({
                        "subject": subject, "elapsed_seconds": sec,
                        "endocrine_axes": thy_in,
                        "checkpoint": thy30["life_checkpoint"],
                    }).to_string(),
                ).unwrap();
                assert_eq!(after_thy["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"], after_h["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"], "{subject} {hrs}h cortisol");
                assert_eq!(after_thy["endocrine_axes"]["hpa_adrenal"]["acth_pmol_l"], after_h["endocrine_axes"]["hpa_adrenal"]["acth_pmol_l"], "{subject} {hrs}h acth");
                assert_eq!(after_thy["endocrine_axes"]["hpt_thyroid"]["tsh_miu_l"], thy_only["endocrine_axes"]["hpt_thyroid"]["tsh_miu_l"], "{subject} {hrs}h tsh");
                assert_eq!(after_thy["endocrine_axes"]["hpt_thyroid"]["free_t4_pmol_l"], thy_only["endocrine_axes"]["hpt_thyroid"]["free_t4_pmol_l"], "{subject} {hrs}h ft4");
                assert_eq!(after_thy["life_checkpoint"]["axes_age_us"].as_u64(), Some(30 * DAY_US + sec * 1_000_000));
                assert_eq!(after_thy["life_checkpoint"]["hpa_age_us"].as_u64(), Some(sec * 1_000_000));
            }

            // 2. Split parity of late adrenal stress (1h + 5h == 6h) & diverged explicit age rejection
            let leg_1h = step_json(
                &eng,
                &json!({
                    "subject": subject, "elapsed_seconds": 3600,
                    "endocrine_axes": { "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0, "surgical_stress_load": 0.8 },
                    "checkpoint": thy30["life_checkpoint"], "emit_checkpoint": true,
                }).to_string(),
            ).unwrap();
            let leg_6h_split = step_json(
                &eng,
                &json!({
                    "subject": subject, "elapsed_seconds": 5 * 3600,
                    "endocrine_axes": { "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0, "surgical_stress_load": 0.8 },
                    "checkpoint": leg_1h["life_checkpoint"], "emit_checkpoint": true,
                }).to_string(),
            ).unwrap();
            let leg_6h_dir = step_json(
                &eng,
                &json!({
                    "subject": subject, "elapsed_seconds": 6 * 3600,
                    "endocrine_axes": { "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0, "surgical_stress_load": 0.8 },
                    "checkpoint": thy30["life_checkpoint"],
                }).to_string(),
            ).unwrap();
            assert_eq!(leg_6h_split["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"], leg_6h_dir["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"]);
            assert_eq!(leg_6h_split["endocrine_axes"]["hpa_adrenal"]["acth_pmol_l"], leg_6h_dir["endocrine_axes"]["hpa_adrenal"]["acth_pmol_l"]);
            assert_eq!(leg_6h_split["endocrine_axes"]["hpt_thyroid"]["tsh_miu_l"], leg_6h_dir["endocrine_axes"]["hpt_thyroid"]["tsh_miu_l"]);
            assert!(step_json(
                &eng,
                &json!({
                    "subject": subject, "elapsed_seconds": 3600,
                    "endocrine_axes": { "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0, "surgical_stress_load": 0.8, "elapsed_us_at_start": 30 * DAY_US + 3_600_000_000u64 },
                    "checkpoint": leg_1h["life_checkpoint"],
                }).to_string(),
            ).is_err(), "{subject}: ambiguous single elapsed_us_at_start on diverged HPT/HPA clocks must fail closed");

            // 3. Explicit elapsed_us_at_start: standalone, matching saved thyroid, matching saved thyroid + late adrenal, conflict rejection
            let dir60 = step_json(&eng, &json!({ "subject": subject, "horizon_days": 60, "endocrine_axes": thy_in }).to_string()).unwrap();
            let standalone = step_json(
                &eng,
                &json!({ "subject": subject, "horizon_days": 30, "endocrine_axes": { "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0, "elapsed_us_at_start": 30 * DAY_US } }).to_string(),
            ).unwrap();
            let reused_match = step_json(
                &eng,
                &json!({ "subject": subject, "horizon_days": 30, "endocrine_axes": { "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0, "elapsed_us_at_start": 30 * DAY_US }, "checkpoint": thy30["life_checkpoint"] }).to_string(),
            ).unwrap();
            assert_eq!(standalone["endocrine_axes"]["hpt_thyroid"]["tsh_miu_l"], dir60["endocrine_axes"]["hpt_thyroid"]["tsh_miu_l"]);
            assert_eq!(reused_match["endocrine_axes"]["hpt_thyroid"]["tsh_miu_l"], dir60["endocrine_axes"]["hpt_thyroid"]["tsh_miu_l"]);
            let reused_with_late_adr = step_json(
                &eng,
                &json!({
                    "subject": subject, "elapsed_seconds": 3600,
                    "endocrine_axes": { "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0, "surgical_stress_load": 0.8, "elapsed_us_at_start": 30 * DAY_US },
                    "checkpoint": thy30["life_checkpoint"],
                }).to_string(),
            ).unwrap();
            assert_eq!(reused_with_late_adr["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"], leg_1h["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"]);
            assert!(step_json(
                &eng,
                &json!({ "subject": subject, "horizon_days": 30, "endocrine_axes": { "hypothyroid_severity": 0.7, "levothyroxine_load": 1.0, "elapsed_us_at_start": 15 * DAY_US }, "checkpoint": thy30["life_checkpoint"] }).to_string(),
            ).is_err(), "{subject}: conflicting explicit age must reject");

            // 4. Adrenal-only implicit & matching explicit resume (including elapsed_us) + tampered future hpa_age_us guard
            let adr1h = step_json(
                &eng,
                &json!({ "subject": subject, "elapsed_seconds": 3600, "endocrine_axes": { "surgical_stress_load": 0.8 }, "emit_checkpoint": true }).to_string(),
            ).unwrap();
            assert!(adr1h["life_checkpoint"].get("axes_age_us").is_none());
            assert_eq!(adr1h["life_checkpoint"]["hpa_age_us"].as_u64(), Some(3_600_000_000));
            let adr6h_dir = step_json(
                &eng,
                &json!({ "subject": subject, "elapsed_seconds": 6 * 3600, "endocrine_axes": { "surgical_stress_load": 0.8 } }).to_string(),
            ).unwrap();
            let adr6h_imp = step_json(
                &eng,
                &json!({ "subject": subject, "elapsed_seconds": 5 * 3600, "checkpoint": adr1h["life_checkpoint"] }).to_string(),
            ).unwrap();
            let adr6h_exp = step_json(
                &eng,
                &json!({ "subject": subject, "elapsed_seconds": 5 * 3600, "endocrine_axes": { "surgical_stress_load": 0.8, "elapsed_us_at_start": 3_600_000_000u64 }, "checkpoint": adr1h["life_checkpoint"] }).to_string(),
            ).unwrap();
            assert_eq!(adr6h_imp["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"], adr6h_dir["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"]);
            assert_eq!(adr6h_exp["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"], adr6h_dir["endocrine_axes"]["hpa_adrenal"]["cortisol_nmol_l"]);
            assert_eq!(adr6h_imp["endocrine_axes"]["elapsed_us"], adr6h_dir["endocrine_axes"]["elapsed_us"]);
            assert!(step_json(
                &eng,
                &json!({ "subject": subject, "elapsed_seconds": 5 * 3600, "endocrine_axes": { "surgical_stress_load": 0.8, "elapsed_us_at_start": 1_800_000_000u64 }, "checkpoint": adr1h["life_checkpoint"] }).to_string(),
            ).is_err(), "{subject}: conflicting explicit age on adrenal-only checkpoint must reject");
            let mut tamp = adr1h["life_checkpoint"].clone();
            tamp["hpa_age_us"] = json!(4000 * DAY_US);
            assert!(step_json(
                &eng,
                &json!({ "subject": subject, "elapsed_seconds": 3600, "checkpoint": tamp }).to_string(),
            ).is_err(), "{subject}: tampered future hpa_age_us must reject");
        }
    }

    #[test]
    fn top_level_unknown_and_displaced_fields_fail_closed_preserving_callers() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            for (bad, needle) in [
                (json!({ "subject": subject, "horizon_days": 30, "age_years": 75 }), "ageing_senescence.baseline_age_years"),
                (json!({ "subject": subject, "horizon_days": 30, "start_day": 30, "drugs": [{ "id": "warfarin" }] }), "drugs[].start_day"),
                (json!({ "subject": subject, "horizon_days": 30, "age_years": 45, "start_day": 30 }), "unknown field"),
                (json!({ "subject": subject, "horizon_days": 30, "n_patients": 20 }), "unknown field 'n_patients'"),
                (json!({ "subject": subject, "horizon_days": 30, "foo": 1 }), "unknown field 'foo'"),
            ] {
                let raw = bad.to_string();
                let err_step = step_json(&eng, &raw).unwrap_err();
                assert!(err_step.contains(needle), "{subject} step err: {err_step}");
                let err_tile = organ_tile_params_json(&eng, &raw, "liver").unwrap_err();
                assert!(err_tile.contains(needle), "{subject} tile err: {err_tile}");
                let err_pk = micro_pk_profile_json(&eng, &raw, "warfarin").unwrap_err();
                assert!(err_pk.contains(needle), "{subject} micro_pk err: {err_pk}");
            }

            // Cohort rejects top-level start_day and unknown keys in both flat and wrapped forms
            for bad_cohort in [
                json!({ "subject": subject, "horizon_days": 30, "n_patients": 10, "seed": 7, "start_day": 30 }),
                json!({ "n_patients": 10, "seed": 7, "base": { "subject": subject, "horizon_days": 30, "start_day": 30 } }),
                json!({ "subject": subject, "horizon_days": 30, "n_patients": 10, "seed": 7, "foo": 1 }),
            ] {
                let err = crate::cohort::run_cohort_json(&eng, &bad_cohort.to_string()).unwrap_err();
                assert!(err.contains("unknown field"), "{subject} cohort err: {err}");
            }

            // Preserved callers: flat cohort, wrapped cohort, MI aliases, custom_drug, checkpoint
            assert!(crate::cohort::run_cohort_json(
                &eng,
                &json!({ "subject": subject, "horizon_days": 30, "n_patients": 10, "seed": 7 }).to_string(),
            ).is_ok());
            assert!(crate::cohort::run_cohort_json(
                &eng,
                &json!({ "n_patients": 10, "seed": 7, "base_request": { "subject": subject, "horizon_days": 30 } }).to_string(),
            ).is_ok());
            let alias_and_custom = step_json(
                &eng,
                &json!({
                    "subject": subject,
                    "horizon_days": 30,
                    "mi_events": [{ "day": 5.0, "artery": "lad", "severity": 0.6 }],
                    "custom_drug": {
                        "name": "probe_cns", "mw_da": 320.0, "log_p": 2.5, "fu_p": 0.15,
                        "f_renal": 0.1, "cl_int_ml_min": 900.0, "cyp_pathway": "CYP3A4",
                        "ic50_um": 0.05, "dose_mg": 100.0, "targets": { "EGFR": 0.5 }
                    },
                    "emit_checkpoint": true
                }).to_string(),
            ).unwrap();
            assert!(alias_and_custom.get("input_warnings").is_none());
            let resumed = step_json(
                &eng,
                &json!({
                    "subject": subject,
                    "horizon_days": 15,
                    "checkpoint": alias_and_custom["life_checkpoint"]
                }).to_string(),
            ).unwrap();
            assert!(resumed.get("input_warnings").is_none());
        }
    }

    #[test]
    fn bladder_collection_uses_live_interval_integral_when_owned() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            // 1. Multi-segment call owned end-to-end by live bus: use actual call urine_ml / 1440.
            let multi = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 1.0,
                "drugs": [{"id": "furosemide", "start_day": 0.0}, {"id": "lisinopril", "start_day": 0.9}],
                "excretion": {"urinary_enabled": true, "elapsed_min": 1440.0}
            }).to_string()).unwrap();
            let bus_ml = multi["conservation_bus"]["urine_ml"].as_f64().unwrap();
            let u = &multi["excretion"]["urinary"];
            assert_eq!(u["source"], "nephron_interval_mean");
            assert!((u["total_produced_ml"].as_f64().unwrap() - bus_ml).abs() < 0.25, "{subject} multi produced vs bus_ml");
            assert!((u["urine_inflow_ml_min"].as_f64().unwrap() - bus_ml / 1440.0).abs() < 1e-3);

            // 2. Resumed call: matching elapsed_min (720) uses interval urine_ml/720; mismatched (1440) keeps cumulative mean.
            let half = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 0.5, "emit_checkpoint": true,
                "drugs": [{"id": "furosemide", "start_day": 0.0}]
            }).to_string()).unwrap();
            let res_match = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 0.5, "checkpoint": half["life_checkpoint"],
                "drugs": [{"id": "furosemide", "start_day": 0.0}],
                "excretion": {"urinary_enabled": true, "elapsed_min": 720.0}
            }).to_string()).unwrap();
            let res_ml = res_match["conservation_bus"]["urine_ml"].as_f64().unwrap();
            assert!((res_match["excretion"]["urinary"]["total_produced_ml"].as_f64().unwrap() - res_ml).abs() < 0.25);
            let res_cum = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 0.5, "checkpoint": half["life_checkpoint"],
                "drugs": [{"id": "furosemide", "start_day": 0.0}],
                "excretion": {"urinary_enabled": true, "elapsed_min": 1440.0}
            }).to_string()).unwrap();
            let cum_mean = res_cum["conservation_bus"]["mean_urine_ml_min"].as_f64().unwrap();
            assert!((res_cum["excretion"]["urinary"]["urine_inflow_ml_min"].as_f64().unwrap() - cum_mean).abs() < 1e-3);

            // 3. Delayed dormant activation & duct-only prelude must NOT divide partial-call urine_ml by 1440.
            for delayed_req in [
                json!({
                    "subject": subject, "horizon_days": 1.0,
                    "drugs": [{"id": "furosemide", "start_day": 0.5}],
                    "excretion": {"urinary_enabled": true, "elapsed_min": 1440.0}
                }),
                json!({
                    "subject": subject, "horizon_days": 1.0,
                    "biliary_and_hepatic_detox": {"common_duct_obstruction": 0.8},
                    "drugs": [{"id": "furosemide", "start_day": 0.5}],
                    "excretion": {"urinary_enabled": true, "elapsed_min": 1440.0}
                }),
            ] {
                let d = step_json(&eng, &delayed_req.to_string()).unwrap();
                let d_mean = d["conservation_bus"]["mean_urine_ml_min"].as_f64().unwrap();
                assert!((d["excretion"]["urinary"]["urine_inflow_ml_min"].as_f64().unwrap() - d_mean).abs() < 1e-3);
            }

            // 4. Elapsed zero (resumed dt=0, elapsed_min=0): finite inflow, zero produced, no 0/0 NaN.
            let z = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 0.0, "checkpoint": half["life_checkpoint"],
                "drugs": [{"id": "furosemide", "start_day": 0.0}],
                "excretion": {"urinary_enabled": true, "elapsed_min": 0.0}
            }).to_string()).unwrap();
            assert!(z["excretion"]["urinary"]["urine_inflow_ml_min"].as_f64().unwrap().is_finite());
            assert_eq!(z["excretion"]["urinary"]["total_produced_ml"].as_f64().unwrap(), 0.0);

            // 5. shared_inflow precedence over live bus interval when physical heat/exercise matches elapsed_min.
            let sh = step_json(&eng, &json!({
                "subject": subject, "elapsed_seconds": 7200.0,
                "drugs": [{"id": "lisinopril", "start_day": 0.0}],
                "systemic_homeostasis_t2": {"heat_loss": {"enabled": true, "elapsed_min": 120.0, "mechanical_power_w": 100.0}},
                "excretion": {"urinary_enabled": true, "elapsed_min": 120.0}
            }).to_string()).unwrap();
            assert_eq!(sh["excretion"]["urinary"]["source"], "renal_exchange_interval_mean");
            let phys_rate = sh["physical_exchange"]["urine_ml"].as_f64().unwrap() / 120.0;
            assert!((sh["excretion"]["urinary"]["urine_inflow_ml_min"].as_f64().unwrap() - phys_rate).abs() < 1e-3);

            // 6. host_elapsed_seconds (with default elapsed_min) matches shared_inflow identically,
            // preserves renal_exchange_interval_mean precedence over live bus and renal_v2,
            // and respects explicit measured_urine_inflow_ml_min override + zero window.
            for drugs in [json!([]), json!([{"id": "lisinopril", "start_day": 0.0}])] {
                let by_min = step_json(&eng, &json!({
                    "subject": subject, "elapsed_seconds": 7200.0, "drugs": drugs,
                    "systemic_homeostasis_t2": {"heat_loss": {"enabled": true, "elapsed_min": 120.0, "mechanical_power_w": 100.0}},
                    "excretion": {"urinary_enabled": true, "elapsed_min": 120.0}
                }).to_string()).unwrap();
                let by_sec = step_json(&eng, &json!({
                    "subject": subject, "elapsed_seconds": 7200.0, "drugs": drugs,
                    "systemic_homeostasis_t2": {"heat_loss": {"enabled": true, "elapsed_min": 120.0, "mechanical_power_w": 100.0}},
                    "excretion": {"urinary_enabled": true, "host_elapsed_seconds": 7200.0}
                }).to_string()).unwrap();
                assert_eq!(by_sec["excretion"]["urinary"]["source"], "renal_exchange_interval_mean");
                assert_eq!(by_sec["excretion"]["urinary"], by_min["excretion"]["urinary"]);
            }
            let manual = step_json(&eng, &json!({
                "subject": subject, "elapsed_seconds": 7200.0,
                "systemic_homeostasis_t2": {"heat_loss": {"enabled": true, "elapsed_min": 120.0, "mechanical_power_w": 100.0}},
                "excretion": {"urinary_enabled": true, "host_elapsed_seconds": 7200.0, "measured_urine_inflow_ml_min": 0.0}
            }).to_string()).unwrap();
            assert_eq!(manual["excretion"]["urinary"]["source"], "measured_inflow_override");
            assert_eq!(manual["excretion"]["urinary"]["urine_inflow_ml_min"].as_f64().unwrap(), 0.0);
        }
    }

    #[test]
    fn fracture_healing_checkpoint_ownership_guards_and_fractional_zero_controls() {
        let eng = load_engine();
        for subject in ["female_ref", "male_ref"] {
            let tib = json!({"site": "tibia", "energy_joules": 450.0, "immobilized": true});
            let cont35 = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 35.0,
                "trauma": {"blunt_impact": &tib}
            }).to_string()).unwrap();
            let p14 = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 14.0, "emit_checkpoint": true,
                "trauma": {"blunt_impact": &tib}
            }).to_string()).unwrap();
            let cp14 = p14["life_checkpoint"].clone();

            // 1. Split 14 + 21d (repeated impact) and history ownership (omitted impact) match continuous 35d
            let split_rep = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 21.0, "checkpoint": &cp14,
                "trauma": {"blunt_impact": &tib}
            }).to_string()).unwrap();
            let split_own = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 21.0, "checkpoint": &cp14
            }).to_string()).unwrap();
            assert_eq!(split_rep["trauma_biomechanics"]["blunt_impact"], cont35["trauma_biomechanics"]["blunt_impact"]);
            assert_eq!(split_own["trauma_biomechanics"]["blunt_impact"], cont35["trauma_biomechanics"]["blunt_impact"]);
            assert_eq!(split_own["organ_tile_remodeling"]["bone"]["fracture_bridge_01"], cont35["organ_tile_remodeling"]["bone"]["fracture_bridge_01"]);

            // 2. Fractional split (7.5 + 6.5 + 21.0 = 35.0) and zero-step controls
            let p75 = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 7.5, "emit_checkpoint": true,
                "trauma": {"blunt_impact": &tib}
            }).to_string()).unwrap();
            let p14f = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 6.5, "emit_checkpoint": true,
                "checkpoint": &p75["life_checkpoint"]
            }).to_string()).unwrap();
            let p35f = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 21.0,
                "checkpoint": &p14f["life_checkpoint"]
            }).to_string()).unwrap();
            assert_eq!(p35f["trauma_biomechanics"]["blunt_impact"], cont35["trauma_biomechanics"]["blunt_impact"]);

            let zero_resume = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 0.0, "checkpoint": &cp14
            }).to_string()).unwrap();
            assert_eq!(zero_resume["trauma_biomechanics"]["blunt_impact"], p14["trauma_biomechanics"]["blunt_impact"]);

            let zero_start = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 0.0, "emit_checkpoint": true,
                "trauma": {"blunt_impact": &tib}
            }).to_string()).unwrap();
            let from_zero = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 35.0,
                "checkpoint": &zero_start["life_checkpoint"]
            }).to_string()).unwrap();
            assert_eq!(from_zero["trauma_biomechanics"]["blunt_impact"], cont35["trauma_biomechanics"]["blunt_impact"]);

            // 3. Zero-energy control creates no fracture_history
            let zero_e = step_json(&eng, &json!({
                "subject": subject, "horizon_days": 14.0, "emit_checkpoint": true,
                "trauma": {"blunt_impact": {"site": "tibia", "energy_joules": 0.0, "immobilized": true}}
            }).to_string()).unwrap();
            assert!(zero_e["life_checkpoint"].get("fracture_history").is_none());

            // 4. Identity / change guards fail closed
            for bad in [
                json!({"site": "femur", "energy_joules": 450.0, "immobilized": true}),
                json!({"site": "tibia", "energy_joules": 500.0, "immobilized": true}),
                json!({"site": "tibia", "energy_joules": 450.0, "immobilized": false}),
                json!({"site": "tibia", "energy_joules": 450.0, "immobilized": true, "elapsed_minutes": 60.0}),
                json!({"site": "tibia", "energy_joules": 450.0, "immobilized": true, "fracture_context": {"open_fracture": true}}),
            ] {
                assert!(step_json(&eng, &json!({
                    "subject": subject, "horizon_days": 7.0, "checkpoint": &cp14,
                    "trauma": {"blunt_impact": &bad}
                }).to_string()).is_err(), "{subject}: expected change guard reject for {bad}");
            }
        }
    }
}
