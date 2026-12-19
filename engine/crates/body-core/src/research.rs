//! Unified Pure-Rust Multiscale Research & Discovery Engine (`body_core::research`).
//!
//! Runs 100% offline in compiled Rust / WebAssembly with zero backend APIs.
//! Human atlas and curated edge signs feed an illustrative, damped propagation.
//! Only the commensal state calls the microbiome solver. Organ scores,
//! signature folds, intervention coefficients and sex modifiers are priors.
//! These indices are not ODE predictions, clinical risks or dose responses.

use crate::microbiome::{self, MicrobiomeState, PerturbRequest};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet, HashMap};

const MICRO_GENES: [&str; 12] = [
    "FUT2", "LCT", "MUC2", "NOD2", "ATG16L1", "DEFA5", "TLR4", "NOS2", "SLC16A1", "NR1H4", "CYP3A4", "UGT1A1",
];

#[derive(Debug, Clone, Deserialize)]
struct OrganHook {
    organ: String,
    target_organs: Vec<String>,
    axis: String,
    sign: i32,
    tier: String,
    pmid: String,
    effect: String,
}

#[derive(Debug, Clone, Deserialize)]
struct GeneNode {
    ensg: String,
    axis: String,
    evidence_tier: String,
    organ_hook: Option<OrganHook>,
    hpa_ntpm: BTreeMap<String, f64>,
}

// Frozen normalisation cohort, not a gene allow-list. Generated once from the
// sorted graph.genes keys of the 3,162-edge v1 snapshot (8c77423). Do not
// regenerate when expanding the catalogue. Some original targets were already
// terminal readouts, so dropping every sink would recalibrate the original graph.
// The legacy schema has no per-edge tier. Freeze membership, not degree: deleting
// or disabling a core edge must still remove it from the active denominator.
const FAN_V1: &str = "
ABCB1 ABL1 ACACA ACAN ACE ACE2 ACTA2 ACVR2B ADIPOQ AGTR1 AKT1 AKT2 ALK AMH APC APOE APP AQP2 AR
ARID1A ATF4 ATG16L1 ATG5 ATG7 ATM ATP2A2 ATR AXIN1 BACE1 BAP1 BAX BCL2 BCR BDNF BECN1 BMAL1 BMP2 BMP4
BMPR2 BRAF BRCA1 BRCA2 C3 CACNA1C CALCA CASP3 CCL2 CCN2 CCND1 CD274 CDH1 CDK4 CDK6 CDKN1A CDKN1B
CDKN2A CDKN2B CEBPA CFTR CHEK1 CHEK2 CLDN1 CLOCK COL1A1 COL1A2 COL2A1 COL3A1 CPT1A CRH CRP CRY1 CRY2
CTLA4 CTNNB1 CXCL8 CYP19A1 CYP1A2 CYP2C19 CYP2C9 CYP2D6 CYP3A4 DDIT3 DEFA5 DHFR DIO2 DNM1L DNMT3A
DPYD DRD2 E2F1 EDN1 EGF EGFR EIF4EBP1 ENG EPAS1 EPO EPOR ERBB2 ESR1 EZH2 F10 F2 F5 F8 F9 FASN FBXO32
FCGR3A FFAR2 FFAR3 FGF19 FGF21 FGF7 FGFR1 FGFR2 FGFR3 FLG FLT1 FLT3 FN1 FOS FOXO1 FOXO3 FOXP3 FSHR
FST FUT2 G6PC1 GABRA1 GATA1 GATA3 GCG GCK GH1 GHR GLP1R GLS GRIN1 GRIN2B HAMP HIF1A HK2 HMGCR HNF4A
HRAS HSP90AA1 HSPA1A HTR2A IDH1 IDH2 IFNA1 IFNG IFNGR1 IGF1 IGF1R IGFBP3 IKBKB IL10 IL13 IL17A IL1B
IL1R1 IL2 IL23A IL4 IL6 IL6R INS INSR IRS1 IRS2 JAK1 JAK2 JUN KCNQ1 KDR KEAP1 KIT KLB KMT2D KRAS KRT1
KRT14 LAMP2 LCT LDHA LDLR LEP LHCGR LMNA LOX MAP1LC3B MAP2K1 MAPK1 MAPK3 MAPT MDM2 MET MFN2 MLH1 MMP9
MSH2 MSH6 MSTN MTOR MUC2 MYBPC3 MYC MYD88 MYH7 NDUFS1 NF1 NFE2L2 NFKB1 NGF NLRP3 NOD2 NOS2 NOS3
NOTCH1 NOTCH2 NPM1 NPPA NPPB NR1H4 NR1I2 NR3C1 NRAS NRF1 NTRK2 OCLN OPA1 OXTR PALB2 PARP1 PBRM1 PCK1
PCSK9 PDCD1 PDGFB PDGFRA PDGFRB PDK1 PER1 PER2 PFKM PGR PIK3CA PINK1 PKM PLAT PMS2 PPARA PPARG
PPARGC1A PRKAA1 PRKAA2 PRKN PRL PSEN1 PTCH1 PTEN PTH PTH1R RAD51 RB1 RBM10 REG3A RELA REN RET RICTOR
RORC ROS1 RPS6KB1 RPTOR RUNX2 RXRA RYR1 RYR2 SCN5A SCNN1A SERPINE1 SETD2 SIRT1 SLC10A2 SLC16A1
SLC16A3 SLC22A2 SLC2A1 SLC2A2 SLC2A4 SLC40A1 SLC5A2 SLC6A3 SLC6A4 SLCO1B1 SMAD2 SMAD3 SMAD4 SMO SNCA
SOD1 SOST SQSTM1 SREBF1 SREBF2 STAT1 STAT3 STAT5B STAT6 STK11 TARDBP TBX21 TERT TET2 TFAM TFRC TGFB1
TGFBR1 THRA THRB TIMP1 TJP1 TLR4 TNF TNFRSF11A TNFRSF11B TNFRSF1A TNFSF11 TP53 TPH1 TRIM63 TSC1 TSC2
TSHR TTN TYMS UBB UGT1A1 ULK1 VDR VEGFA VHL VWF WNT3A WRN XBP1 YAP1
";

// Only controls which sibling edges share attenuation. Both groups propagate
// through the same state, saturation, cutoffs, organ hooks and evidence path.
// Tag a new edge between old symbols as experimental. Promotion to core is an
// explicit recalibration and should be tested against the reference outcomes.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(rename_all = "snake_case")]
enum FanTier {
    Core,
    Experimental,
}

#[derive(Debug, Clone, Deserialize)]
struct SignedEdge {
    fan_tier: Option<FanTier>,
    src: String,
    dst: String,
    sign: i32,
    #[serde(default)]
    conflicting_signs: bool,
    weight: f64,
    pmids: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
struct ResearchGraphDoc {
    schema: String,
    sources: Value,
    axes: BTreeMap<String, Vec<String>>,
    organs: Vec<String>,
    genes: BTreeMap<String, GeneNode>,
    edges: Vec<SignedEdge>,
}

#[derive(Debug, Clone, Deserialize)]
struct SignatureDef {
    id: String,
    name: String,
    category: String,
    organ: String,
    genes: BTreeMap<String, f64>,
    microbiome_preset: Option<String>,
    phys_state: Option<String>,
    pmids: Vec<String>,
    summary: String,
}

#[derive(Debug, Clone, Deserialize)]
struct DrugDef {
    id: String,
    name: String,
    #[serde(rename = "class")]
    drug_class: String,
    organ: String,
    targets: BTreeMap<String, f64>,
    microbiome_shift: Option<String>,
    pmid: String,
}

#[derive(Debug, Clone, Deserialize)]
struct PhysStateDef {
    label: String,
    genes: BTreeMap<String, f64>,
    metabolic_scale: f64,
    o2_scale: f64,
}

#[derive(Debug, Clone, Deserialize)]
struct SignaturesDrugsDoc {
    schema: String,
    signatures: Vec<SignatureDef>,
    drugs: Vec<DrugDef>,
    phys_states: BTreeMap<String, PhysStateDef>,
}

#[derive(Debug, Clone, Deserialize)]
struct OdeSubjectCurve {
    trajectories: Vec<Vec<f64>>,
    endpoints: Vec<f64>,
}

#[derive(Debug, Clone, Deserialize)]
struct OdeBridgeEntry {
    gene: String,
    #[allow(dead_code)]
    axis: String,
    solver: String,
    organ: String,
    metric: String,
    label: String,
    unit: String,
    time_unit: String,
    timepoints: Vec<f64>,
    role: String,
    coupling_role: String,
    pmid: String,
    pmids: Vec<String>,
    coupling_note: String,
    endpoint_time: Option<f64>,
    #[serde(default)]
    endpoint_kind: String,
    subjects: BTreeMap<String, OdeSubjectCurve>,
}

impl OdeBridgeEntry {
    // Accept the first v1 bake as well as v1 with explicit endpoint metadata.
    fn sample_time(&self) -> Option<f64> {
        if self.metric == "ogtt_peak_glucose_mg_dL" {
            return None;
        }
        self.endpoint_time.or_else(|| match self.metric.as_str() {
            "hb_post_bleed_d30_g_dL" => Some(30.),
            "ogtt_2h_glucose_mg_dL" => Some(120.),
            "wound_reepith_d7_pct" => Some(7.),
            "barrier_recovery_d14_pct" => Some(14.),
            _ => self.timepoints.last().copied(),
        })
    }
}
#[derive(Debug, Clone, Deserialize)]
struct OdeBridgesDoc {
    schema: String,
    log2fc_grid: Vec<f64>,
    bridges: Vec<OdeBridgeEntry>,
}

#[derive(Debug, Clone)]
struct CompactEdge {
    dst: usize,
    sign_f64: f64,
    weight: f64,
    edge_idx: usize,
    conflicting_signs: bool,
    pmid_ids: Vec<u32>,
}

#[derive(Debug, Clone)]
struct PmidPool {
    strings: Vec<String>,
    index: HashMap<String, u32>,
}

impl PmidPool {
    fn new() -> Self {
        Self {
            strings: Vec::new(),
            index: HashMap::new(),
        }
    }

    fn intern(&mut self, s: &str) -> u32 {
        if let Some(&id) = self.index.get(s) {
            return id;
        }
        let id = self.strings.len() as u32;
        let owned = s.to_owned();
        self.strings.push(owned.clone());
        self.index.insert(owned, id);
        id
    }

    fn word_count(&self) -> usize {
        self.strings.len().div_ceil(64).max(1)
    }

    fn to_sorted_refs<'a>(&'a self, bits: &[u64]) -> Vec<&'a str> {
        let mut out = Vec::new();
        for (wi, &word) in bits.iter().enumerate() {
            let mut w = word;
            while w != 0 {
                let tz = w.trailing_zeros() as usize;
                let id = wi * 64 + tz;
                if let Some(s) = self.strings.get(id) {
                    out.push(s.as_str());
                }
                w &= w - 1;
            }
        }
        out.sort_unstable();
        out
    }

    fn to_btreeset(&self, bits: &[u64]) -> BTreeSet<String> {
        let mut out = BTreeSet::new();
        for (wi, &word) in bits.iter().enumerate() {
            let mut w = word;
            while w != 0 {
                let tz = w.trailing_zeros() as usize;
                let id = wi * 64 + tz;
                if let Some(s) = self.strings.get(id) {
                    out.insert(s.clone());
                }
                w &= w - 1;
            }
        }
        out
    }
}

#[inline]
fn bitset_set(bits: &mut [u64], id: u32) {
    let idx = id as usize;
    bits[idx >> 6] |= 1_u64 << (idx & 63);
}

#[inline]
fn bitset_set_slice(bits: &mut [u64], ids: &[u32]) {
    for &id in ids {
        bitset_set(bits, id);
    }
}

#[derive(Debug, Clone)]
struct CachedMicroPreset {
    id_idx: u16,
    inputs: microbiome::MicrobiomeInputs,
    pmid_ids: Vec<u32>,
}

#[derive(Debug, Clone, Copy)]
struct ReadoutGenes {
    igf1: Option<usize>,
    mtor: Option<usize>,
    gh1: Option<usize>,
    akt1: Option<usize>,
    ar: Option<usize>,
    mstn: Option<usize>,
    smad3: Option<usize>,
    trim63: Option<usize>,
    il6: Option<usize>,
    tnf: Option<usize>,
    nr3c1: Option<usize>,
    egf: Option<usize>,
    egfr: Option<usize>,
    myc: Option<usize>,
    krt14: Option<usize>,
    tp53: Option<usize>,
    cdkn1a: Option<usize>,
    vegfa: Option<usize>,
    pdgfb: Option<usize>,
    tgfb1: Option<usize>,
    col1a1: Option<usize>,
    timp1: Option<usize>,
    mmp9: Option<usize>,
    epo: Option<usize>,
    epas1: Option<usize>,
    vhl: Option<usize>,
    hamp: Option<usize>,
    epor: Option<usize>,
    insr: Option<usize>,
    slc2a4: Option<usize>,
    irs1: Option<usize>,
    prkaa1: Option<usize>,
    glp1r: Option<usize>,
    pparg: Option<usize>,
    slc5a2: Option<usize>,
    g6pc1: Option<usize>,
    pck1: Option<usize>,
    hif1a: Option<usize>,
    ldha: Option<usize>,
    slc2a1: Option<usize>,
    pkm: Option<usize>,
    kras: Option<usize>,
    srebf1: Option<usize>,
    fasn: Option<usize>,
    acaca: Option<usize>,
    cpt1a: Option<usize>,
    ppara: Option<usize>,
    nr1h4: Option<usize>,
    fgf21: Option<usize>,
    ren: Option<usize>,
    ace: Option<usize>,
    agtr1: Option<usize>,
    scnn1a: Option<usize>,
    edn1: Option<usize>,
    nos3: Option<usize>,
    nppa: Option<usize>,
    thra: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ReadoutKind {
    MuscleAnabolicIndexPct,
    EpidermalRenewalRatePct,
    WoundClosureSpeedPct,
    FibrosisRiskPct,
    MarrowErythropoiesisPct,
    InsulinDisposalIndexPct,
    WarburgGlycolysisPct,
    HepaticLipogenesisPct,
    VascularPressureLoadPct,
    ColonicSecretoryMotilityRisk,
    ButyrateMmolDay,
    BarrierIntegrity,
}

impl ReadoutKind {
    fn parse(s: &str) -> Option<Self> {
        match s {
            "muscle_anabolic_index_pct" => Some(Self::MuscleAnabolicIndexPct),
            "epidermal_renewal_rate_pct" => Some(Self::EpidermalRenewalRatePct),
            "wound_closure_speed_pct" => Some(Self::WoundClosureSpeedPct),
            "fibrosis_risk_pct" => Some(Self::FibrosisRiskPct),
            "marrow_erythropoiesis_pct" => Some(Self::MarrowErythropoiesisPct),
            "insulin_disposal_index_pct" => Some(Self::InsulinDisposalIndexPct),
            "warburg_glycolysis_pct" => Some(Self::WarburgGlycolysisPct),
            "hepatic_lipogenesis_pct" => Some(Self::HepaticLipogenesisPct),
            "vascular_pressure_load_pct" => Some(Self::VascularPressureLoadPct),
            "colonic_secretory_motility_risk" => Some(Self::ColonicSecretoryMotilityRisk),
            "butyrate_mmol_day" => Some(Self::ButyrateMmolDay),
            "barrier_integrity" => Some(Self::BarrierIntegrity),
            _ => None,
        }
    }

    #[inline]
    fn needs_microbiome(self) -> bool {
        !matches!(self, Self::MarrowErythropoiesisPct | Self::WarburgGlycolysisPct)
    }
}

struct FastPropScratch {
    seed_val: Vec<f64>,
    is_seed: Vec<bool>,
    in_state: Vec<bool>,
    state_l2: Vec<f64>,
    delta_has: Vec<bool>,
    delta_sum: Vec<f64>,
    frontier: Vec<(usize, f64)>,
    next_frontier: Vec<(usize, f64)>,
}

impl FastPropScratch {
    fn new(n_genes: usize) -> Self {
        Self {
            seed_val: vec![0.0; n_genes],
            is_seed: vec![false; n_genes],
            in_state: vec![false; n_genes],
            state_l2: vec![0.0; n_genes],
            delta_has: vec![false; n_genes],
            delta_sum: vec![0.0; n_genes],
            frontier: Vec::with_capacity(n_genes),
            next_frontier: Vec::with_capacity(n_genes),
        }
    }
}

struct FullPropState {
    in_state: Vec<bool>,
    l2: Vec<f64>,
    hops: Vec<u8>,
    driver: Vec<usize>,
    contrib: Vec<f64>,
    conflict: Vec<bool>,
    edge: Vec<usize>,
    pmid_bits: Vec<u64>,
    eff_micro_preset: Option<String>,
    eff_phys: String,
    unknown_genes: Vec<String>,
}

#[derive(Debug, Clone)]
struct CompactOrganHook {
    axis_label: String,
    tier: String,
    sign_f64: f64,
    targets: Vec<(usize, f64)>,
}

// Typed serialization structs with fields in exact alphabetical order so
// `serde_json::to_string` emits byte-for-byte identical JSON to `serde_json::Value`.
#[derive(Serialize)]
struct PropagatedGeneOut<'a> {
    axis: &'a str,
    conflicting_signs: bool,
    evidence_tier: &'static str,
    fold: f64,
    hops: u8,
    log2_fc: f64,
    pmids: &'a [String],
    strongest_driver: &'a str,
    symbol: &'a str,
}

#[derive(Serialize)]
struct OrganImpactOut<'a> {
    delta_pct: f64,
    direction: &'static str,
    driver_tier: &'a str,
    evidence_tier: &'static str,
    label: String,
    organ_id: &'a str,
    primary_driver: &'a str,
    top_genes: Vec<&'a str>,
    unit: &'static str,
}

#[derive(Serialize)]
struct OdeTrajectoryOut<'a> {
    applied_log2fc: f64,
    baseline: f64,
    baseline_trajectory: Vec<f64>,
    clipped: bool,
    coupling_note: &'a str,
    coupling_role: &'a str,
    delta: f64,
    delta_pct: Option<f64>,
    effective_log2fc: f64,
    endpoint_kind: &'static str,
    endpoint_time: Option<f64>,
    gene: &'a str,
    label: &'a str,
    metric: &'a str,
    organ: &'a str,
    perturbed: f64,
    perturbed_trajectory: Vec<f64>,
    pmid: &'a str,
    pmids: &'a [String],
    role: &'a str,
    scope: &'static str,
    solver: &'a str,
    time_unit: &'a str,
    timepoints: &'a [f64],
    unit: &'a str,
}

#[derive(Serialize)]
struct HomeostasisDeltaOut {
    colonic_crypt_turnover_pct: f64,
    epidermal_renewal_rate_pct: f64,
    fibrosis_risk_pct: f64,
    marrow_erythropoiesis_pct: f64,
    muscle_anabolic_index_pct: f64,
    wound_closure_speed_pct: f64,
}

#[derive(Serialize)]
struct MetabolismDeltaOut {
    hepatic_lipogenesis_pct: f64,
    insulin_disposal_index_pct: f64,
    metabolic_rate_scale: f64,
    vascular_pressure_load_pct: f64,
    warburg_glycolysis_pct: f64,
}

#[derive(Serialize)]
struct FloraProfileOut<'a> {
    barrier_integrity: f64,
    biomass_scale: f64,
    guild_weights: BTreeMap<&'a str, f64>,
    niche_dysbiosis: BTreeMap<&'static str, f64>,
    preset_id: &'a str,
}

#[derive(Serialize)]
struct SolverInputsOut<'a> {
    diet_fiber_g_day: f64,
    gene_scales: &'a BTreeMap<String, f64>,
    guild_scales: &'a BTreeMap<String, f64>,
    mouthwash: bool,
}

#[derive(Serialize)]
struct MicrobiomeDeltaOut<'a> {
    barrier_integrity: f64,
    butyrate_delta_pct: f64,
    butyrate_mmol_day: f64,
    colon_biomass_ratio: f64,
    colonic_secretory_motility_risk: f64,
    flora_profile: FloraProfileOut<'a>,
    fxr_fgf19_tone: f64,
    glp1_insulin_sens_delta_pct: f64,
    mucosal_il6_tnf_fold: f64,
    resting_sbp_delta_mmhg: f64,
    solver_inputs: SolverInputsOut<'a>,
}

#[derive(Serialize)]
struct ProvenanceOut<'a> {
    graph_edges: usize,
    graph_genes: usize,
    ode_bridges_loaded: bool,
    offline_pure_rust: bool,
    pmids: Vec<&'a str>,
    scope: &'static str,
}

#[derive(Serialize)]
struct SingleRunOut<'a> {
    homeostasis_delta: HomeostasisDeltaOut,
    metabolism_delta: MetabolismDeltaOut,
    microbiome_delta: MicrobiomeDeltaOut<'a>,
    ode_trajectories: Vec<OdeTrajectoryOut<'a>>,
    organ_impacts: Vec<OrganImpactOut<'a>>,
    phys_state: &'a str,
    propagated_genes: &'a [PropagatedGeneOut<'a>],
    provenance: ProvenanceOut<'a>,
    schema: &'static str,
    subject: &'a str,
    unknown_genes: &'a [String],
}

#[derive(Serialize)]
struct SexMetricOut {
    delta_m_minus_f: f64,
    female_ref: f64,
    male_ref: f64,
    metric: &'static str,
}

#[derive(Serialize)]
struct SexComparisonOut {
    metrics: Vec<SexMetricOut>,
}

#[derive(Serialize)]
struct BothRunOut<'a> {
    female_ref: SingleRunOut<'a>,
    male_ref: SingleRunOut<'a>,
    schema: &'static str,
    sex_comparison: SexComparisonOut,
    subject: &'static str,
}

type MicroCacheKey = (bool, u16, u64, [u64; 12]);

#[derive(Debug, Clone)]
pub struct ResearchEngine {
    graph: ResearchGraphDoc,
    catalog: SignaturesDrugsDoc,
    ode_bridges: Option<OdeBridgesDoc>,
    sig_index: HashMap<String, usize>,
    drug_index: HashMap<String, usize>,
    // Precomputed dense structures (100% deterministic BTreeMap sorted gene & organ order)
    gene_names: Vec<String>,
    gene_axis: Vec<String>,
    gene_index: HashMap<String, usize>,
    gene_hook_pmid: Vec<Option<u32>>,
    gene_hook_pmid_vec: Vec<Vec<String>>,
    gene_organ_hook: Vec<Option<CompactOrganHook>>,
    gene_hpa_organs: Vec<Vec<(usize, f64)>>,
    gene_hpa_label: Vec<String>,
    edge_pmids_sorted: Vec<Vec<String>>,
    organ_names: Vec<String>,
    organ_names_spaced: Vec<String>,
    organ_ovary: Option<usize>,
    organ_testis: Option<usize>,
    organ_skeletal_muscle: Option<usize>,
    organ_skin: Option<usize>,
    organ_bone_marrow: Option<usize>,
    organ_liver: Option<usize>,
    organ_vessels: Option<usize>,
    organ_colon: Option<usize>,
    out_adj: Vec<[Vec<CompactEdge>; 2]>,
    fan_norm: Vec<[f64; 2]>,
    sig_seeds: Vec<Vec<(usize, f64)>>,
    sig_pmids: Vec<Vec<u32>>,
    drug_seeds: Vec<Vec<(usize, f64)>>,
    drug_pmid: Vec<u32>,
    phys_seeds: HashMap<String, Vec<(usize, f64)>>,
    micro_gene_idx: [Option<usize>; 12],
    rg: ReadoutGenes,
    pmid_pool: PmidPool,
    ode_bridge_meta: Vec<(usize, Vec<u32>)>,
    micro_base_female: MicrobiomeState,
    micro_base_male: MicrobiomeState,
    micro_presets: HashMap<String, CachedMicroPreset>,
    antibiotic_inputs_female: microbiome::MicrobiomeInputs,
    antibiotic_inputs_male: microbiome::MicrobiomeInputs,
}

#[derive(Debug, Clone, Deserialize)]
struct DrugInput {
    id: String,
    #[serde(default = "one_f64")]
    dose_scale: f64,
}

fn one_f64() -> f64 {
    1.0
}

fn default_subject() -> String {
    "female_ref".to_owned()
}

#[derive(Debug, Clone, Deserialize)]
pub(super) struct RunRequest {
    #[serde(default = "default_subject")]
    subject: String,
    #[serde(default)]
    signature: Option<String>,
    #[serde(default)]
    genes: BTreeMap<String, f64>,
    #[serde(default)]
    drugs: Vec<DrugInput>,
    #[serde(default)]
    microbiome_preset: Option<String>,
    #[serde(default)]
    diet_fiber_g_day: Option<f64>,
    #[serde(default)]
    phys_state: String,
}

#[derive(Debug, Clone, Deserialize)]
struct SweepAxis {
    kind: String, // "gene" | "drug" | "fiber"
    id: String,
    values: Vec<f64>,
}

#[derive(Debug, Clone, Deserialize)]
struct SweepRequest {
    #[serde(default = "default_subject")]
    subject: String,
    #[serde(default)]
    base: Option<RunRequest>,
    axis_x: SweepAxis,
    #[serde(default)]
    axis_y: Option<SweepAxis>,
    #[serde(default = "default_readout")]
    readout: String,
}

fn default_readout() -> String {
    "muscle_anabolic_index_pct".to_owned()
}

fn round2(x: f64) -> f64 {
    if !x.is_finite() {
        return 0.0;
    }
    (x * 100.0).round() / 100.0
}

fn round3(x: f64) -> f64 {
    if !x.is_finite() {
        return 0.0;
    }
    (x * 1000.0).round() / 1000.0
}

fn clamp_fold(f: f64) -> f64 {
    if !f.is_finite() {
        1.0
    } else {
        f.clamp(0.01, 16.0)
    }
}

fn soft_sat(x: f64, cap: f64) -> f64 {
    cap * (x / cap).tanh()
}

fn interp_grid(grid: &[f64], ys: &[f64], x: f64) -> f64 {
    if grid.is_empty() || ys.len() != grid.len() {
        return 0.0;
    }
    if x <= grid[0] {
        return ys[0];
    }
    let last = grid.len() - 1;
    if x >= grid[last] {
        return ys[last];
    }
    for i in 0..last {
        let x0 = grid[i];
        let x1 = grid[i + 1];
        if x >= x0 && x <= x1 {
            let span = x1 - x0;
            if span <= 0.0 {
                return ys[i];
            }
            let frac = (x - x0) / span;
            return ys[i] + frac * (ys[i + 1] - ys[i]);
        }
    }
    ys[last]
}

// Fold inputs add in log2 space. A net-neutral contribution is unpinned:
// the gene still accepts upstream signals. Outside the numerical deadband
// the supplied net signal is a boundary condition and incoming edges stop.
// This discrete change of graph membership is shared by full runs and sweeps.
fn pinned_seed(net_log2: f64) -> bool {
    net_log2.abs() >= 1e-6
}

fn smooth_axis_blend(score: f64, val: f64) -> (f64, f64, f64) {
    // C^1 smoothstep ramp over |val| in [0.5, 4.0]: eliminates the abrupt step
    // discontinuity at |val| == 1.0 while matching 0.55*score + 0.65*val for
    // |val| >= 4.0 and adding zero to the prior score for |val| <= 0.5.
    let a = val.abs();
    if a <= 0.5 {
        return (score, 1.0, 0.0);
    }
    let u = ((a - 0.5) / 3.5).min(1.0);
    let w = u * u * (3.0 - 2.0 * u);
    let s_keep = 1.0 - 0.45 * w;
    let v_coef = 0.65 * w;
    (s_keep * score + v_coef * val, s_keep, v_coef)
}

impl ResearchEngine {
    pub fn from_json(graph_json: &str, catalog_json: &str) -> Result<Self, String> {
        let graph: ResearchGraphDoc =
            serde_json::from_str(graph_json).map_err(|e| format!("research_graph.json parse error: {e}"))?;
        let catalog: SignaturesDrugsDoc =
            serde_json::from_str(catalog_json).map_err(|e| format!("signatures_and_drugs.json parse error: {e}"))?;
        if graph.schema != "kc-body.research.graph.v1" {
            return Err(format!("unexpected research_graph schema '{}'", graph.schema));
        }
        if catalog.schema != "kc-body.research.signatures_and_drugs.v1" {
            return Err(format!("unexpected signatures_and_drugs schema '{}'", catalog.schema));
        }
        let mut pairs = BTreeSet::new();
        let mut pmid_pool = PmidPool::new();
        let gene_names: Vec<String> = graph.genes.keys().cloned().collect();
        let n_genes = gene_names.len();
        let gene_index: HashMap<String, usize> = gene_names
            .iter()
            .enumerate()
            .map(|(i, s)| (s.clone(), i))
            .collect();

        let cohort: BTreeSet<_> = FAN_V1.split_ascii_whitespace().collect();
        let core: Vec<_> = gene_names.iter().map(|s| cohort.contains(s.as_str())).collect();
        let mut out_adj = vec![[Vec::new(), Vec::new()]; n_genes];
        let mut edge_pmids_sorted: Vec<Vec<String>> = Vec::with_capacity(graph.edges.len());
        for (i, e) in graph.edges.iter().enumerate() {
            if !pairs.insert((&e.src, &e.dst))
                || !graph.genes.contains_key(&e.src)
                || !graph.genes.contains_key(&e.dst)
                || e.src == e.dst
                || !matches!(e.sign, -1 | 1)
                || !(0.0..=1.0).contains(&e.weight)
                || e.pmids.is_empty()
                || e.pmids
                    .iter()
                    .any(|p| p.is_empty() || !p.bytes().all(|x| x.is_ascii_digit()))
            {
                return Err(format!("invalid graph edge {} -> {}", e.src, e.dst));
            }
            let src_idx = gene_index[&e.src];
            let dst_idx = gene_index[&e.dst];
            let pmid_ids: Vec<u32> = e.pmids.iter().map(|p| pmid_pool.intern(p)).collect();
            let sorted_pm: Vec<String> = e.pmids.iter().cloned().collect::<BTreeSet<_>>().into_iter().collect();
            edge_pmids_sorted.push(sorted_pm);
            // Keep the source edge index aligned with provenance, but a disabled
            // edge must not dilute active signals through the fan-out denominator.
            if e.weight == 0.0 {
                continue;
            }
            let tier = e.fan_tier.unwrap_or(if core[src_idx] && core[dst_idx] {
                FanTier::Core
            } else {
                FanTier::Experimental
            });
            out_adj[src_idx][tier as usize].push(CompactEdge {
                dst: dst_idx,
                sign_f64: e.sign as f64,
                weight: e.weight,
                edge_idx: i,
                conflicting_signs: e.conflicting_signs,
                pmid_ids,
            });
        }
        // Keep the v1 exponent and operation order for exact release parity.
        // An experimental-only source still has a non-zero experimental gain.
        let fan_norm = out_adj.iter().map(|groups| {
            groups.each_ref().map(|edges| {
                if edges.is_empty() { 0.0 } else { 1.0 / (edges.len() as f64).powf(0.22) }
            })
        }).collect();

        // Build sorted dense organ table (exact BTreeMap order including vessels & bone)
        let mut organ_set: BTreeSet<String> = graph.organs.iter().cloned().collect();
        organ_set.insert("vessels".to_owned());
        organ_set.insert("bone".to_owned());
        let organ_names: Vec<String> = organ_set.into_iter().collect();
        let organ_names_spaced: Vec<String> = organ_names.iter().map(|o| o.replace('_', " ")).collect();
        let organ_index: HashMap<String, usize> = organ_names
            .iter()
            .enumerate()
            .map(|(i, o)| (o.clone(), i))
            .collect();
        let oi = |name: &str| organ_index.get(name).copied();
        let organ_ovary = oi("ovary");
        let organ_testis = oi("testis");
        let organ_skeletal_muscle = oi("skeletal_muscle");
        let organ_skin = oi("skin");
        let organ_bone_marrow = oi("bone_marrow");
        let organ_liver = oi("liver");
        let organ_vessels = oi("vessels");
        let organ_colon = oi("colon");

        let mut gene_axis: Vec<String> = Vec::with_capacity(n_genes);
        let mut gene_hook_pmid: Vec<Option<u32>> = vec![None; n_genes];
        let mut gene_hook_pmid_vec: Vec<Vec<String>> = vec![Vec::new(); n_genes];
        let mut gene_organ_hook: Vec<Option<CompactOrganHook>> = vec![None; n_genes];
        let mut gene_hpa_organs: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_genes];
        let mut gene_hpa_label: Vec<String> = Vec::with_capacity(n_genes);
        for (idx, (gene, node)) in graph.genes.iter().enumerate() {
            if node.organ_hook.as_ref().is_some_and(|h| {
                h.target_organs
                    .iter()
                    .any(|o| !matches!(o.as_str(), "bone" | "vessels") && !graph.organs.contains(o))
            }) || node.hpa_ntpm.values().any(|v| !v.is_finite() || *v < 0.0)
                || node.organ_hook.as_ref().is_some_and(|h| !matches!(h.sign, -1 | 1))
            {
                return Err(format!("invalid gene metadata for {gene}"));
            }
            gene_axis.push(node.axis.clone());
            gene_hpa_label.push(format!("{gene} ({})", node.axis));
            if let Some(h) = &node.organ_hook {
                gene_hook_pmid[idx] = Some(pmid_pool.intern(&h.pmid));
                gene_hook_pmid_vec[idx] = vec![h.pmid.clone()];
                let targets = h
                    .target_organs
                    .iter()
                    .filter_map(|tgt| {
                        organ_index.get(tgt).map(|&oidx| {
                            let expr_w = node
                                .hpa_ntpm
                                .get(tgt)
                                .map_or(1.0, |ntpm| 0.65 + 0.15 * (1.0 + ntpm).ln().min(4.0));
                            (oidx, expr_w)
                        })
                    })
                    .collect();
                gene_organ_hook[idx] = Some(CompactOrganHook {
                    axis_label: format!("{gene} ({})", h.axis),
                    tier: h.tier.clone(),
                    sign_f64: h.sign as f64,
                    targets,
                });
            } else if node.evidence_tier != "read_only_hpa" {
                let mut hpa_list = Vec::new();
                for (org, &ntpm) in &node.hpa_ntpm {
                    if ntpm < 8.0 {
                        continue;
                    }
                    if let Some(&oidx) = organ_index.get(org) {
                        let w = ((1.0 + ntpm).ln() / 6.0).min(1.0);
                        hpa_list.push((oidx, w));
                    }
                }
                gene_hpa_organs[idx] = hpa_list;
            }
        }
        for targets in catalog
            .signatures
            .iter()
            .map(|s| &s.genes)
            .chain(catalog.drugs.iter().map(|d| &d.targets))
            .chain(catalog.phys_states.values().map(|p| &p.genes))
        {
            if targets
                .iter()
                .any(|(k, x)| !graph.genes.contains_key(k) || !(0.01..=16.0).contains(x))
            {
                return Err("invalid catalog target or fold".into());
            }
        }
        let sig_index: HashMap<String, usize> = catalog
            .signatures
            .iter()
            .enumerate()
            .map(|(i, s)| (s.id.clone(), i))
            .collect();
        let drug_index: HashMap<String, usize> = catalog
            .drugs
            .iter()
            .enumerate()
            .map(|(i, d)| (d.id.clone(), i))
            .collect();
        if sig_index.len() != catalog.signatures.len() || drug_index.len() != catalog.drugs.len() {
            return Err("duplicate research identifier".into());
        }

        let sig_seeds: Vec<Vec<(usize, f64)>> = catalog
            .signatures
            .iter()
            .map(|s| {
                s.genes
                    .iter()
                    .filter_map(|(g, &fold)| gene_index.get(g).map(|&idx| (idx, clamp_fold(fold).log2())))
                    .collect()
            })
            .collect();
        let sig_pmids: Vec<Vec<u32>> = catalog
            .signatures
            .iter()
            .map(|s| s.pmids.iter().map(|p| pmid_pool.intern(p)).collect())
            .collect();
        let drug_seeds: Vec<Vec<(usize, f64)>> = catalog
            .drugs
            .iter()
            .map(|d| {
                d.targets
                    .iter()
                    .filter_map(|(g, &fold)| gene_index.get(g).map(|&idx| (idx, clamp_fold(fold).log2())))
                    .collect()
            })
            .collect();
        let drug_pmid: Vec<u32> = catalog
            .drugs
            .iter()
            .map(|d| pmid_pool.intern(&d.pmid))
            .collect();
        let phys_seeds: HashMap<String, Vec<(usize, f64)>> = catalog
            .phys_states
            .iter()
            .map(|(id, p)| {
                let seeds = p
                    .genes
                    .iter()
                    .filter_map(|(g, &fold)| gene_index.get(g).map(|&idx| (idx, clamp_fold(fold).log2())))
                    .collect();
                (id.clone(), seeds)
            })
            .collect();

        let mut micro_gene_idx = [None; 12];
        for (i, &g) in MICRO_GENES.iter().enumerate() {
            micro_gene_idx[i] = gene_index.get(g).copied();
        }
        let gi = |name: &str| gene_index.get(name).copied();
        let rg = ReadoutGenes {
            igf1: gi("IGF1"),
            mtor: gi("MTOR"),
            gh1: gi("GH1"),
            akt1: gi("AKT1"),
            ar: gi("AR"),
            mstn: gi("MSTN"),
            smad3: gi("SMAD3"),
            trim63: gi("TRIM63"),
            il6: gi("IL6"),
            tnf: gi("TNF"),
            nr3c1: gi("NR3C1"),
            egf: gi("EGF"),
            egfr: gi("EGFR"),
            myc: gi("MYC"),
            krt14: gi("KRT14"),
            tp53: gi("TP53"),
            cdkn1a: gi("CDKN1A"),
            vegfa: gi("VEGFA"),
            pdgfb: gi("PDGFB"),
            tgfb1: gi("TGFB1"),
            col1a1: gi("COL1A1"),
            timp1: gi("TIMP1"),
            mmp9: gi("MMP9"),
            epo: gi("EPO"),
            epas1: gi("EPAS1"),
            vhl: gi("VHL"),
            hamp: gi("HAMP"),
            epor: gi("EPOR"),
            insr: gi("INSR"),
            slc2a4: gi("SLC2A4"),
            irs1: gi("IRS1"),
            prkaa1: gi("PRKAA1"),
            glp1r: gi("GLP1R"),
            pparg: gi("PPARG"),
            slc5a2: gi("SLC5A2"),
            g6pc1: gi("G6PC1"),
            pck1: gi("PCK1"),
            hif1a: gi("HIF1A"),
            ldha: gi("LDHA"),
            slc2a1: gi("SLC2A1"),
            pkm: gi("PKM"),
            kras: gi("KRAS"),
            srebf1: gi("SREBF1"),
            fasn: gi("FASN"),
            acaca: gi("ACACA"),
            cpt1a: gi("CPT1A"),
            ppara: gi("PPARA"),
            nr1h4: gi("NR1H4"),
            fgf21: gi("FGF21"),
            ren: gi("REN"),
            ace: gi("ACE"),
            agtr1: gi("AGTR1"),
            scnn1a: gi("SCNN1A"),
            edn1: gi("EDN1"),
            nos3: gi("NOS3"),
            nppa: gi("NPPA"),
            thra: gi("THRA"),
        };

        let micro_base_female = microbiome::baseline("female_ref")?;
        let micro_base_male = microbiome::baseline("male_ref")?;
        let mut micro_presets = HashMap::new();
        for (pi, p) in microbiome::preset_catalog().presets.into_iter().enumerate() {
            let pmid_ids = p
                .citations
                .iter()
                .map(|c| pmid_pool.intern(c.pmid.trim_start_matches("PMID_")))
                .collect();
            let inputs = microbiome::MicrobiomeInputs {
                gene_scales: p.gene_scales,
                guild_scales: p.guild_scales,
                diet_fiber_g_day: p.diet_fiber_g_day,
                mouthwash: p.mouthwash,
            };
            micro_presets.insert(
                p.id,
                CachedMicroPreset {
                    id_idx: pi as u16,
                    inputs,
                    pmid_ids,
                },
            );
        }
        let make_abx = |base: &MicrobiomeState, is_female: bool| {
            let mut v = base.inputs.clone();
            for g in [
                "bacteroides",
                "butyrate_producers",
                "bile_clostridia",
                "bifidobacterium",
                "akkermansia",
            ] {
                v.guild_scales.insert(g.into(), 0.12);
            }
            if is_female {
                v.guild_scales.insert("vaginal_lactobacillus".into(), 0.25);
            }
            v.guild_scales.insert("enterobacteriaceae".into(), 1.4);
            v
        };
        let antibiotic_inputs_female = make_abx(&micro_base_female, true);
        let antibiotic_inputs_male = make_abx(&micro_base_male, false);

        Ok(Self {
            graph,
            catalog,
            ode_bridges: None,
            sig_index,
            drug_index,
            gene_names,
            gene_axis,
            gene_index,
            gene_hook_pmid,
            gene_hook_pmid_vec,
            gene_organ_hook,
            gene_hpa_organs,
            gene_hpa_label,
            edge_pmids_sorted,
            organ_names,
            organ_names_spaced,
            organ_ovary,
            organ_testis,
            organ_skeletal_muscle,
            organ_skin,
            organ_bone_marrow,
            organ_liver,
            organ_vessels,
            organ_colon,
            out_adj,
            fan_norm,
            sig_seeds,
            sig_pmids,
            drug_seeds,
            drug_pmid,
            phys_seeds,
            micro_gene_idx,
            rg,
            pmid_pool,
            ode_bridge_meta: Vec::new(),
            micro_base_female,
            micro_base_male,
            micro_presets,
            antibiotic_inputs_female,
            antibiotic_inputs_male,
        })
    }

    pub fn from_json_with_odes(graph_json: &str, catalog_json: &str, ode_json: Option<&str>) -> Result<Self, String> {
        let mut eng = Self::from_json(graph_json, catalog_json)?;
        if let Some(oj) = ode_json {
            eng.load_ode_bridges(oj)?;
        }
        Ok(eng)
    }

    pub fn load_ode_bridges(&mut self, ode_json: &str) -> Result<(), String> {
        let doc: OdeBridgesDoc =
            serde_json::from_str(ode_json).map_err(|e| format!("ode_bridges.json parse error: {e}"))?;
        if doc.schema != "kc-body.research.ode_bridges.v1" {
            return Err(format!("unexpected ode_bridges schema '{}'", doc.schema));
        }
        if doc.log2fc_grid.len() < 2 {
            return Err("ode_bridges.log2fc_grid must contain at least 2 points".to_owned());
        }
        for w in doc.log2fc_grid.windows(2) {
            if !(w[0].is_finite() && w[1].is_finite() && w[1] > w[0]) {
                return Err("ode_bridges.log2fc_grid must be strictly increasing finite numbers".to_owned());
            }
        }
        let n_grid = doc.log2fc_grid.len();
        if !doc.log2fc_grid.contains(&0.) {
            return Err("bridge grid needs a neutral sample".into());
        }
        let mut seen = BTreeSet::new();
        for b in &doc.bridges {
            if !self.graph.genes.contains_key(&b.gene)
                || !seen.insert((&b.gene, &b.metric))
                || !b.subjects.contains_key("female_ref")
                || !b.subjects.contains_key("male_ref")
                || b.subjects.len() != 2
                || b.role != "ode_solver"
                || b.coupling_role != "semi_mechanistic_coupling"
                || !b.pmids.contains(&b.pmid)
                || b.pmids.iter().any(|p| p.parse::<u32>().is_err())
                || b.timepoints.len() < 2
                || b.timepoints.iter().any(|t| !t.is_finite())
                || b.timepoints.windows(2).any(|t| t[1] <= t[0])
            {
                return Err(format!("invalid ODE metadata for {} / {}", b.gene, b.metric));
            }
            let peak = b.metric == "ogtt_peak_glucose_mg_dL";
            let time = b.sample_time();
            let ti = time.and_then(|t| b.timepoints.iter().position(|x| *x == t));
            if (!b.endpoint_kind.is_empty() && b.endpoint_kind != if peak { "minute_series_peak" } else { "sample" })
                || (peak && b.endpoint_time.is_some())
                || (!peak && ti.is_none())
            {
                return Err(format!("invalid endpoint timing for {}", b.metric));
            }
            for (subj, sc) in &b.subjects {
                if sc.endpoints.len() != n_grid || sc.trajectories.len() != n_grid {
                    return Err(format!(
                        "ode_bridge {}:{} ({}) grid mismatch (expected {n_grid})",
                        b.gene, b.metric, subj
                    ));
                }
                for (tr, &end) in sc.trajectories.iter().zip(&sc.endpoints) {
                    if !end.is_finite()
                        || tr.iter().any(|x| !x.is_finite())
                        || tr.len() != b.timepoints.len()
                        || ti.is_some_and(|i| end != tr[i])
                        || (peak && tr.iter().any(|x| *x > end))
                    {
                        return Err(format!(
                            "ode_bridge {}:{} ({}) sample or endpoint mismatch",
                            b.gene, b.metric, subj
                        ));
                    }
                }
            }
        }
        let mut bridge_meta = Vec::with_capacity(doc.bridges.len());
        for b in &doc.bridges {
            let g_idx = self.gene_index[&b.gene];
            let pmids = b.pmids.iter().map(|p| self.pmid_pool.intern(p)).collect();
            bridge_meta.push((g_idx, pmids));
        }
        self.ode_bridge_meta = bridge_meta;
        self.ode_bridges = Some(doc);
        Ok(())
    }

    pub fn has_ode_bridges(&self) -> bool {
        self.ode_bridges.is_some()
    }

    fn readouts() -> Vec<Value> {
        vec![
            json!({"id": "muscle_anabolic_index_pct", "label": "Muscle anabolism", "group": "homeostasis"}),
            json!({"id": "epidermal_renewal_rate_pct", "label": "Skin renewal", "group": "homeostasis"}),
            json!({"id": "wound_closure_speed_pct", "label": "Wound repair", "group": "homeostasis"}),
            json!({"id": "fibrosis_risk_pct", "label": "Fibrosis", "group": "homeostasis"}),
            json!({"id": "marrow_erythropoiesis_pct", "label": "Erythropoiesis", "group": "blood"}),
            json!({"id": "insulin_disposal_index_pct", "label": "Glucose handling", "group": "metabolism"}),
            json!({"id": "warburg_glycolysis_pct", "label": "Warburg glycolysis", "group": "oncology"}),
            json!({"id": "hepatic_lipogenesis_pct", "label": "Hepatic lipogenesis", "group": "metabolism"}),
            json!({"id": "vascular_pressure_load_pct", "label": "Vascular load", "group": "cardiorenal"}),
            json!({"id": "colonic_secretory_motility_risk", "label": "IBS-D motility", "group": "microbiome"}),
            json!({"id": "butyrate_mmol_day", "label": "Butyrate", "group": "microbiome"}),
            json!({"id": "barrier_integrity", "label": "Barrier integrity", "group": "microbiome"}),
        ]
    }

    pub(super) fn has_gene(&self, symbol: &str) -> bool {
        self.gene_index.contains_key(symbol)
    }

    pub fn catalog(&self) -> Value {
        let genes: Vec<Value> = self
            .graph
            .genes
            .iter()
            .map(|(sym, g)| {
                json!({
                    "symbol": sym,
                    "ensg": g.ensg,
                    "axis": g.axis,
                    "evidence_tier": g.evidence_tier,
                    "has_organ_hook": g.organ_hook.is_some(),
                    "context_pmid": g.organ_hook.as_ref().map(|h| h.pmid.as_str()),
                    "primary_organ": g.organ_hook.as_ref().map(|h| h.organ.as_str()),
                    "hpa_ntpm": g.hpa_ntpm,
                    "effect": g.organ_hook.as_ref().map(|h| h.effect.as_str()),
                })
            })
            .collect();
        let signatures: Vec<Value> = self
            .catalog
            .signatures
            .iter()
            .map(|s| {
                json!({
                    "id": s.id,
                    "name": s.name,
                    "category": s.category,
                    "organ": s.organ,
                    "genes": s.genes,
                    "microbiome_preset": s.microbiome_preset,
                    "phys_state": s.phys_state,
                    "pmids": s.pmids,
                    "summary": s.summary,
                })
            })
            .collect();
        let drugs: Vec<Value> = self
            .catalog
            .drugs
            .iter()
            .map(|d| {
                json!({
                    "id": d.id,
                    "name": d.name,
                    "class": d.drug_class,
                    "organ": d.organ,
                    "targets": d.targets,
                    "microbiome_shift": d.microbiome_shift,
                    "pmid": d.pmid,
                })
            })
            .collect();
        let phys_states: Vec<Value> = self
            .catalog
            .phys_states
            .iter()
            .map(|(id, p)| json!({"id": id, "label": p.label, "genes": p.genes}))
            .collect();
        let mut inherited_panels = crate::genetic_profile::inherited_panel_catalog();
        // Recompute membership for the graph actually supplied to research_load.
        if let Some(entries) = inherited_panels["genes"].as_array_mut() {
            let mut overlap = 0;
            for entry in entries.iter_mut() {
                let present = entry["symbol"].as_str().is_some_and(|g| self.graph.genes.contains_key(g));
                entry["in_expression_graph"] = json!(present);
                overlap += usize::from(present);
            }
            let extra = entries.len() - overlap;
            inherited_panels["graph_overlap_count"] = json!(overlap);
            inherited_panels["inherited_only_gene_count"] = json!(extra);
            inherited_panels["total_unique_catalog_genes"] = json!(self.graph.genes.len() + extra);
        }
        json!({
            "schema": "kc-body.research.catalog.v1",
            "sources": self.graph.sources,
            "stats": {
                "genes": self.graph.genes.len(),
                "edges": self.graph.edges.len(),
                "signatures": self.catalog.signatures.len(),
                "drugs": self.catalog.drugs.len(),
                "phys_states": self.catalog.phys_states.len(),
                "ode_bridges": self.ode_bridges.as_ref().map(|d| d.bridges.len()).unwrap_or(0),
            },
            "inherited_clinical_panels": inherited_panels,
            "ode_bridges_loaded": self.ode_bridges.is_some(),
            "ode_bridge_genes": self.ode_bridges.as_ref().map(|d| {
                d.bridges.iter().map(|b| b.gene.clone()).collect::<BTreeSet<_>>().into_iter().collect::<Vec<_>>()
            }).unwrap_or_default(),
            "axes": self.graph.axes,
            "organs": self.graph.organs,
            "genes": genes,
            "signatures": signatures,
            "drugs": drugs,
            "phys_states": phys_states,
            "microbiome_presets": ["healthy", "ibs_d", "high_fiber", "mouthwash", "fut2_nonsecretor", "nod2_risk", "antibiotic_day4"],
            "readouts": Self::readouts(),
        })
    }

    pub fn run_json(&self, req_json: &str) -> Result<Value, String> {
        let req: RunRequest = serde_json::from_str(req_json).map_err(|e| format!("invalid research_run JSON: {e}"))?;
        self.run(&req)
    }

    /// Direct typed JSON string serialization — zero intermediate `serde_json::Value` allocations,
    /// byte-for-byte identical to `serde_json::to_string(&self.run_json(req_json)?)`.
    pub fn run_json_string(&self, req_json: &str) -> Result<String, String> {
        let req: RunRequest = serde_json::from_str(req_json).map_err(|e| format!("invalid research_run JSON: {e}"))?;
        if req.subject == "both" {
            let prop = self.propagate_full(&req)?;
            let prop_genes = self.build_propagated_genes_out(&prop);
            let f_micro = self.solve_coupled_microbiome_dense(
                "female_ref",
                prop.eff_micro_preset.as_deref().unwrap_or("healthy"),
                req.diet_fiber_g_day,
                &prop.l2,
            )?;
            let m_micro = self.solve_coupled_microbiome_dense(
                "male_ref",
                prop.eff_micro_preset.as_deref().unwrap_or("healthy"),
                req.diet_fiber_g_day,
                &prop.l2,
            )?;
            let f_res = self.finish_run_out("female_ref", &prop, &prop_genes, &f_micro);
            let m_res = self.finish_run_out("male_ref", &prop, &prop_genes, &m_micro);
            let sex_cmp = Self::compare_sexes_out(&f_res, &m_res);
            let both = BothRunOut {
                female_ref: f_res,
                male_ref: m_res,
                schema: "kc-body.research.run.v1",
                sex_comparison: sex_cmp,
                subject: "both",
            };
            return crate::living_body::encode_report(&both);
        }
        if req.subject != "female_ref" && req.subject != "male_ref" {
            return Err(format!(
                "subject must be 'female_ref', 'male_ref', or 'both' (got '{}')",
                req.subject
            ));
        }
        let prop = self.propagate_full(&req)?;
        let prop_genes = self.build_propagated_genes_out(&prop);
        let micro_state = self.solve_coupled_microbiome_dense(
            &req.subject,
            prop.eff_micro_preset.as_deref().unwrap_or("healthy"),
            req.diet_fiber_g_day,
            &prop.l2,
        )?;
        let out = self.finish_run_out(&req.subject, &prop, &prop_genes, &micro_state);
        crate::living_body::encode_report(&out)
    }

    #[inline]
    fn l2_opt(l2: &[f64], idx: Option<usize>) -> f64 {
        match idx {
            Some(i) => l2[i],
            None => 0.0,
        }
    }

    fn run(&self, req: &RunRequest) -> Result<Value, String> {
        if req.subject == "both" {
            let prop = self.propagate_full(req)?;
            let prop_genes = self.build_propagated_genes_out(&prop);
            let f_micro = self.solve_coupled_microbiome_dense(
                "female_ref",
                prop.eff_micro_preset.as_deref().unwrap_or("healthy"),
                req.diet_fiber_g_day,
                &prop.l2,
            )?;
            let m_micro = self.solve_coupled_microbiome_dense(
                "male_ref",
                prop.eff_micro_preset.as_deref().unwrap_or("healthy"),
                req.diet_fiber_g_day,
                &prop.l2,
            )?;
            let f_res = self.finish_run_out("female_ref", &prop, &prop_genes, &f_micro);
            let m_res = self.finish_run_out("male_ref", &prop, &prop_genes, &m_micro);
            let sex_cmp = Self::compare_sexes_out(&f_res, &m_res);
            let both = BothRunOut {
                female_ref: f_res,
                male_ref: m_res,
                schema: "kc-body.research.run.v1",
                sex_comparison: sex_cmp,
                subject: "both",
            };
            return serde_json::to_value(&both).map_err(|e| e.to_string());
        }
        if req.subject != "female_ref" && req.subject != "male_ref" {
            return Err(format!(
                "subject must be 'female_ref', 'male_ref', or 'both' (got '{}')",
                req.subject
            ));
        }
        self.run_single(req)
    }

    fn run_single(&self, req: &RunRequest) -> Result<Value, String> {
        let prop = self.propagate_full(req)?;
        let prop_genes = self.build_propagated_genes_out(&prop);
        let micro_state = self.solve_coupled_microbiome_dense(
            &req.subject,
            prop.eff_micro_preset.as_deref().unwrap_or("healthy"),
            req.diet_fiber_g_day,
            &prop.l2,
        )?;
        let out = self.finish_run_out(&req.subject, &prop, &prop_genes, &micro_state);
        serde_json::to_value(&out).map_err(|e| e.to_string())
    }

    fn build_propagated_genes_out(&self, prop: &FullPropState) -> Vec<PropagatedGeneOut<'_>> {
        let l2 = &prop.l2;
        let mut active_indices: Vec<usize> = (0..self.gene_names.len())
            .filter(|&i| prop.in_state[i])
            .collect();
        active_indices.sort_by(|&a, &b| {
            l2[b]
                .abs()
                .total_cmp(&l2[a].abs())
                .then_with(|| a.cmp(&b))
        });
        active_indices
            .into_iter()
            .map(|i| {
                let val_l2 = l2[i];
                let hops = prop.hops[i];
                let pmids: &[String] = if hops == 0 {
                    &self.gene_hook_pmid_vec[i]
                } else {
                    let ei = prop.edge[i];
                    if ei != usize::MAX {
                        &self.edge_pmids_sorted[ei]
                    } else {
                        &[]
                    }
                };
                PropagatedGeneOut {
                    axis: self.gene_axis[i].as_str(),
                    conflicting_signs: prop.conflict[i],
                    evidence_tier: if hops > 0 { "signed_signaling_tf" } else { "scenario_input" },
                    fold: round3(2.0_f64.powf(val_l2)),
                    hops,
                    log2_fc: round3(val_l2),
                    pmids,
                    strongest_driver: self.gene_names[prop.driver[i]].as_str(),
                    symbol: self.gene_names[i].as_str(),
                }
            })
            .collect()
    }

    fn seed_dense(
        &self,
        req: &RunRequest,
        seed_val: &mut [f64],
        pmid_bits: &mut [u64],
        collect_unknown: bool,
    ) -> Result<(Option<String>, String, Vec<String>), String> {
        seed_val.fill(0.0);
        let mut eff_micro_preset = req.microbiome_preset.clone();
        let mut eff_phys = req.phys_state.clone();

        // 1. Apply built-in signature if selected
        if let Some(sig_id) = &req.signature {
            if !sig_id.is_empty() {
                let &idx = self
                    .sig_index
                    .get(sig_id)
                    .ok_or_else(|| format!("unknown signature '{sig_id}'"))?;
                for &(gi, l2) in &self.sig_seeds[idx] {
                    seed_val[gi] += l2;
                }
                bitset_set_slice(pmid_bits, &self.sig_pmids[idx]);
                let sig = &self.catalog.signatures[idx];
                if eff_micro_preset.is_none() {
                    eff_micro_preset = sig.microbiome_preset.clone();
                }
                if req.phys_state.is_empty() {
                    if let Some(ps) = &sig.phys_state {
                        eff_phys = ps.clone();
                    }
                }
            }
        }

        if eff_phys.is_empty() {
            eff_phys = "rest".into();
        }
        // 2. Apply physiological state modifiers
        let phys_seeds = self
            .phys_seeds
            .get(&eff_phys)
            .ok_or_else(|| format!("unknown phys_state '{eff_phys}'"))?;
        for &(gi, l2) in phys_seeds {
            seed_val[gi] += l2;
        }

        // 3. Apply drugs (scaled cleanly by dose_scale in [0, 3])
        let mut ids: Vec<&str> = Vec::with_capacity(req.drugs.len());
        let mut shifts: BTreeSet<&str> = BTreeSet::new();
        for d_in in &req.drugs {
            if ids.contains(&d_in.id.as_str()) || !(0.0..=3.0).contains(&d_in.dose_scale) {
                return Err(format!("duplicate intervention or invalid scale: {}", d_in.id));
            }
            ids.push(d_in.id.as_str());
            let &idx = self
                .drug_index
                .get(&d_in.id)
                .ok_or_else(|| format!("unknown drug '{}'", d_in.id))?;
            let dose = d_in.dose_scale;
            if dose <= 0.0 {
                continue;
            }
            bitset_set(pmid_bits, self.drug_pmid[idx]);
            for &(gi, base_l2) in &self.drug_seeds[idx] {
                seed_val[gi] += base_l2 * dose;
            }
            if let Some(ms) = &self.catalog.drugs[idx].microbiome_shift {
                shifts.insert(ms.as_str());
            }
        }
        if req.microbiome_preset.is_none() && !shifts.is_empty() {
            if shifts.len() > 1 || !matches!(eff_micro_preset.as_deref(), None | Some("healthy")) {
                return Err("Multiple microbiome scenarios. Select one explicit preset.".into());
            }
            eff_micro_preset = shifts.into_iter().next().map(str::to_owned);
        }

        // 4. Add user log2 folds. A 1x input cannot cancel an existing signature or drug seed.
        let mut seen = BTreeSet::new();
        let mut unknown_genes: Vec<String> = Vec::new();
        for (g, &fold) in &req.genes {
            let sym = g.trim().to_uppercase();
            if !(0.01..=16.0).contains(&fold) || !seen.insert(sym.clone()) {
                return Err(format!("invalid or duplicate gene fold: {sym}"));
            }
            if let Some(&gi) = self.gene_index.get(&sym) {
                seed_val[gi] += clamp_fold(fold).log2();
            } else if collect_unknown && !sym.is_empty() {
                unknown_genes.push(sym);
            }
        }

        Ok((eff_micro_preset, eff_phys, unknown_genes))
    }

    // Shared by both full traces and the allocation-free sweep evaluator.
    fn outgoing(&self, src: usize) -> impl Iterator<Item = (&CompactEdge, f64)> {
        self.out_adj[src].iter().zip(self.fan_norm[src])
            .flat_map(|(group, norm)| group.iter().map(move |edge| (edge, norm)))
    }

    fn propagate_full(&self, req: &RunRequest) -> Result<FullPropState, String> {
        let n = self.gene_names.len();
        let mut seed_val = vec![0.0_f64; n];
        let mut pmid_bits = vec![0_u64; self.pmid_pool.word_count()];
        let (eff_micro_preset, eff_phys, unknown_genes) = self.seed_dense(req, &mut seed_val, &mut pmid_bits, true)?;

        // 5. Propagate four damped hops through the dense signed OmniPath/CollecTRI adjacency table
        let mut is_seed = vec![false; n];
        let mut in_state = vec![false; n];
        let mut l2 = vec![0.0_f64; n];
        let mut hops = vec![0_u8; n];
        let mut driver = vec![0_usize; n];
        let mut contrib_max = vec![0.0_f64; n];
        let mut conflict = vec![false; n];
        let mut edge_best = vec![usize::MAX; n];
        let mut frontier: Vec<(usize, f64)> = Vec::with_capacity(n);

        for i in 0..n {
            if pinned_seed(seed_val[i]) {
                is_seed[i] = true;
                let clamped = soft_sat(seed_val[i], 4.0);
                if clamped.abs() >= 1e-6 {
                    in_state[i] = true;
                    l2[i] = clamped;
                    hops[i] = 0;
                    driver[i] = i;
                    contrib_max[i] = clamped.abs();
                    frontier.push((i, clamped));
                }
            }
        }

        let hop_decay = [0.58_f64, 0.34, 0.20, 0.12];
        let mut delta_has = vec![false; n];
        let mut delta_sum = vec![0.0_f64; n];
        let mut delta_mag = vec![0.0_f64; n];
        let mut delta_drv = vec![0_usize; n];
        let mut delta_edge = vec![usize::MAX; n];
        let mut delta_conflict = vec![false; n];
        let mut next_frontier: Vec<(usize, f64)> = Vec::with_capacity(n);

        for (hop_idx, &decay) in hop_decay.iter().enumerate() {
            let terminal = hop_idx + 1 == hop_decay.len();
            delta_has.fill(false);
            for &(src, src_l2) in &frontier {
                if !terminal && src_l2.abs() < 0.03 {
                    continue;
                }
                for (e, fan_norm) in self.outgoing(src) {
                    let dst = e.dst;
                    if is_seed[dst] || (terminal && in_state[dst]) {
                        continue;
                    }
                    let contrib = src_l2 * e.sign_f64 * e.weight * decay * fan_norm;
                    if !terminal && contrib.abs() < 0.015 {
                        continue;
                    }
                    if !delta_has[dst] {
                        delta_has[dst] = true;
                        delta_sum[dst] = 0.0;
                        delta_mag[dst] = 0.0;
                        delta_drv[dst] = src;
                        delta_edge[dst] = usize::MAX;
                        delta_conflict[dst] = false;
                    }
                    delta_sum[dst] += contrib;
                    let ca = contrib.abs();
                    if ca > delta_mag[dst] {
                        delta_mag[dst] = ca;
                        delta_drv[dst] = src;
                        delta_edge[dst] = e.edge_idx;
                        delta_conflict[dst] = e.conflicting_signs;
                    }
                    bitset_set_slice(&mut pmid_bits, &e.pmid_ids);
                }
            }
            next_frontier.clear();
            for dst in 0..n {
                if !delta_has[dst] {
                    continue;
                }
                let sat = soft_sat(delta_sum[dst], 2.8);
                if terminal && round3(2.0_f64.powf(soft_sat(sat, 3.2))) == 1.0 {
                    continue;
                }
                if !in_state[dst] {
                    in_state[dst] = true;
                    l2[dst] = 0.0;
                    hops[dst] = (hop_idx + 1) as u8;
                    driver[dst] = delta_drv[dst];
                    contrib_max[dst] = 0.0;
                    conflict[dst] = false;
                    edge_best[dst] = usize::MAX;
                }
                l2[dst] = soft_sat(l2[dst] + sat, 3.2);
                if delta_mag[dst] > contrib_max[dst] {
                    driver[dst] = delta_drv[dst];
                    contrib_max[dst] = delta_mag[dst];
                    edge_best[dst] = delta_edge[dst];
                    conflict[dst] = delta_conflict[dst];
                }
                next_frontier.push((dst, sat));
            }
            std::mem::swap(&mut frontier, &mut next_frontier);
        }

        Ok(FullPropState {
            in_state,
            l2,
            hops,
            driver,
            contrib: contrib_max,
            conflict,
            edge: edge_best,
            pmid_bits,
            eff_micro_preset,
            eff_phys,
            unknown_genes,
        })
    }

    fn finish_run_out<'a>(
        &'a self,
        subject: &'a str,
        prop: &'a FullPropState,
        propagated_genes: &'a [PropagatedGeneOut<'a>],
        micro_state: &'a MicrobiomeState,
    ) -> SingleRunOut<'a> {
        let is_male = subject == "male_ref";
        let phys_def = &self.catalog.phys_states[&prop.eff_phys];
        let mut pmid_bits = prop.pmid_bits.clone();
        let l2 = &prop.l2;
        let rg = &self.rg;
        let g = |idx: Option<usize>| Self::l2_opt(l2, idx);

        let micro_base = if is_male {
            &self.micro_base_male
        } else {
            &self.micro_base_female
        };
        let preset_name = prop.eff_micro_preset.as_deref().unwrap_or("healthy");
        if let Some(cp) = self.micro_presets.get(preset_name) {
            bitset_set_slice(&mut pmid_bits, &cp.pmid_ids);
        }

        let butyrate_delta_pct = if micro_base.host.colonocyte_and_barrier.butyrate_mmol_day > 0.0 {
            100.0
                * (micro_state.host.colonocyte_and_barrier.butyrate_mmol_day
                    - micro_base.host.colonocyte_and_barrier.butyrate_mmol_day)
                / micro_base.host.colonocyte_and_barrier.butyrate_mmol_day
        } else {
            0.0
        };
        let barrier_delta_pct = 100.0
            * (micro_state.host.colonocyte_and_barrier.barrier_integrity
                - micro_base.host.colonocyte_and_barrier.barrier_integrity);
        let micro_infl_l2 = micro_state
            .host
            .colonocyte_and_barrier
            .mucosal_il6_tnf_fold
            .max(0.1)
            .log2();
        let micro_fxr_delta = micro_state.host.metabolic_and_hepatic.fxr_fgf19_tone
            - micro_base.host.metabolic_and_hepatic.fxr_fgf19_tone;
        let micro_glp1_pct = micro_state.host.metabolic_and_hepatic.glp1_insulin_sens_delta_pct;
        let micro_sbp_delta = micro_state.host.cardiovascular.resting_sbp_delta_mmhg;
        let micro_crypt_pct = 100.0 * (micro_state.host.colonocyte_and_barrier.crypt_turnover_multiplier - 1.0);

        let sex_anab = if is_male { 1.12 } else { 0.92 };
        let muscle_anabolic_index_pct = soft_sat(
            (18.0 * g(rg.igf1)
                + 14.0 * g(rg.mtor)
                + 10.0 * g(rg.gh1)
                + 9.0 * g(rg.akt1)
                + 8.0 * g(rg.ar)
                - 18.0 * g(rg.mstn)
                - 10.0 * g(rg.smad3)
                - 9.0 * g(rg.trim63)
                - 8.0 * g(rg.il6)
                - 8.0 * g(rg.tnf)
                - 7.0 * g(rg.nr3c1)
                - 4.0 * micro_infl_l2)
                * sex_anab,
            85.0,
        );
        let epidermal_renewal_rate_pct = soft_sat(
            15.0 * g(rg.egf)
                + 12.0 * g(rg.egfr)
                + 11.0 * g(rg.igf1)
                + 10.0 * g(rg.mtor)
                + 8.0 * g(rg.myc)
                + 7.0 * g(rg.krt14)
                - 10.0 * g(rg.tp53)
                - 8.0 * g(rg.cdkn1a)
                - 9.0 * g(rg.nr3c1)
                + 0.25 * barrier_delta_pct,
            80.0,
        );
        let wound_closure_speed_pct = soft_sat(
            14.0 * g(rg.egf) + 12.0 * g(rg.igf1) + 10.0 * g(rg.vegfa) + 8.0 * g(rg.pdgfb)
                - 12.0 * g(rg.nr3c1)
                - 10.0 * g(rg.tnf)
                - 9.0 * g(rg.il6)
                - 6.0 * micro_infl_l2
                + 0.2 * butyrate_delta_pct,
            75.0,
        );
        let fibrosis_risk_pct = soft_sat(
            20.0 * g(rg.tgfb1)
                + 15.0 * g(rg.smad3)
                + 12.0 * g(rg.col1a1)
                + 9.0 * g(rg.il6)
                + 7.0 * g(rg.timp1)
                - 8.0 * g(rg.mmp9)
                + 5.0 * micro_infl_l2,
            90.0,
        );
        let marrow_erythropoiesis_pct = soft_sat(
            24.0 * g(rg.epo) + 16.0 * g(rg.epas1) - 18.0 * g(rg.vhl) - 16.0 * g(rg.hamp)
                + 8.0 * g(rg.epor)
                + 6.0 * g(rg.ar) * sex_anab
                - 6.0 * g(rg.il6)
                + 15.0 * (1.0 - phys_def.o2_scale),
            85.0,
        );

        let insulin_disposal_index_pct = soft_sat(
            22.0 * g(rg.insr)
                + 16.0 * g(rg.slc2a4)
                + 12.0 * g(rg.irs1)
                + 11.0 * g(rg.prkaa1)
                + 10.0 * g(rg.glp1r)
                + 9.0 * g(rg.pparg)
                - 8.4 * g(rg.slc5a2)
                - 12.0 * g(rg.g6pc1)
                - 10.0 * g(rg.pck1)
                - 11.0 * g(rg.tnf)
                - 8.0 * g(rg.gh1)
                + micro_glp1_pct,
            80.0,
        );
        let warburg_glycolysis_pct = soft_sat(
            20.0 * g(rg.hif1a)
                + 16.0 * g(rg.ldha)
                + 14.0 * g(rg.slc2a1)
                + 14.0 * g(rg.myc)
                + 10.0 * g(rg.pkm)
                + 10.0 * g(rg.kras)
                - 14.0 * g(rg.vhl)
                - 10.0 * g(rg.tp53)
                - 8.0 * g(rg.prkaa1),
            95.0,
        );
        let hepatic_lipogenesis_pct = soft_sat(
            20.0 * g(rg.srebf1) + 18.0 * g(rg.fasn) + 12.0 * g(rg.acaca) + 10.0 * g(rg.mtor)
                - 15.0 * g(rg.cpt1a)
                - 14.0 * g(rg.ppara)
                - 12.0 * g(rg.nr1h4)
                - 10.0 * g(rg.fgf21)
                - 10.0 * g(rg.prkaa1)
                - 12.0 * micro_fxr_delta,
            90.0,
        );
        let vascular_pressure_load_pct = soft_sat(
            18.0 * g(rg.ren)
                + 16.0 * g(rg.ace)
                + 16.0 * g(rg.agtr1)
                + 12.0 * g(rg.scnn1a)
                + 10.0 * g(rg.edn1)
                - 14.0 * g(rg.nos3)
                - 10.0 * g(rg.nppa)
                + 0.25 * marrow_erythropoiesis_pct
                + 1.6 * micro_sbp_delta,
            80.0,
        );

        let organ_impacts = self.compute_organ_impacts_dense(
            is_male,
            &prop.in_state,
            l2,
            muscle_anabolic_index_pct,
            epidermal_renewal_rate_pct,
            marrow_erythropoiesis_pct,
            insulin_disposal_index_pct,
            hepatic_lipogenesis_pct,
            vascular_pressure_load_pct,
            micro_crypt_pct,
            micro_state.host.colonocyte_and_barrier.colonic_secretory_motility_risk
                - micro_base.host.colonocyte_and_barrier.colonic_secretory_motility_risk,
            &mut pmid_bits,
        );

        let ode_trajectories = self.evaluate_ode_bridges_dense(subject, l2, &mut pmid_bits);

        let mut scales: BTreeMap<&'static str, f64> = BTreeMap::new();
        let mut guild_weights: BTreeMap<&'a str, f64> = BTreeMap::new();
        for niche in crate::flora_profile::NICHES {
            let total = |m: &MicrobiomeState| {
                m.guilds
                    .values()
                    .filter(|g| g.niche == niche)
                    .map(|g| g.cells)
                    .sum::<f64>()
            };
            let (a, b) = (total(micro_state), total(micro_base));
            scales.insert(niche, if b > 0. { a / b } else { 0. });
            for (k, g) in &micro_state.guilds {
                if g.niche == niche {
                    guild_weights.insert(k.as_str(), if a > 0. { g.cells / a } else { 0. });
                }
            }
        }
        let biomass_scale = scales["colon"];
        let flora_profile = FloraProfileOut {
            barrier_integrity: round3(micro_state.host.colonocyte_and_barrier.barrier_integrity),
            biomass_scale,
            guild_weights,
            niche_dysbiosis: scales,
            preset_id: preset_name,
        };

        let provenance_pmids = self.pmid_pool.to_sorted_refs(&pmid_bits);
        let _ = &prop.contrib;

        SingleRunOut {
            homeostasis_delta: HomeostasisDeltaOut {
                colonic_crypt_turnover_pct: round2(micro_crypt_pct),
                epidermal_renewal_rate_pct: round2(epidermal_renewal_rate_pct),
                fibrosis_risk_pct: round2(fibrosis_risk_pct),
                marrow_erythropoiesis_pct: round2(marrow_erythropoiesis_pct),
                muscle_anabolic_index_pct: round2(muscle_anabolic_index_pct),
                wound_closure_speed_pct: round2(wound_closure_speed_pct),
            },
            metabolism_delta: MetabolismDeltaOut {
                hepatic_lipogenesis_pct: round2(hepatic_lipogenesis_pct),
                insulin_disposal_index_pct: round2(insulin_disposal_index_pct),
                metabolic_rate_scale: round2(phys_def.metabolic_scale * 2.0_f64.powf(0.18 * g(rg.thra))),
                vascular_pressure_load_pct: round2(vascular_pressure_load_pct),
                warburg_glycolysis_pct: round2(warburg_glycolysis_pct),
            },
            microbiome_delta: MicrobiomeDeltaOut {
                barrier_integrity: round3(micro_state.host.colonocyte_and_barrier.barrier_integrity),
                butyrate_delta_pct: round2(butyrate_delta_pct),
                butyrate_mmol_day: round2(micro_state.host.colonocyte_and_barrier.butyrate_mmol_day),
                colon_biomass_ratio: round3(micro_state.totals.colon_biomass_ratio),
                colonic_secretory_motility_risk: round3(
                    micro_state.host.colonocyte_and_barrier.colonic_secretory_motility_risk,
                ),
                flora_profile,
                fxr_fgf19_tone: round3(micro_state.host.metabolic_and_hepatic.fxr_fgf19_tone),
                glp1_insulin_sens_delta_pct: round2(micro_glp1_pct),
                mucosal_il6_tnf_fold: round3(micro_state.host.colonocyte_and_barrier.mucosal_il6_tnf_fold),
                resting_sbp_delta_mmhg: round2(micro_sbp_delta),
                solver_inputs: SolverInputsOut {
                    diet_fiber_g_day: micro_state.inputs.diet_fiber_g_day,
                    gene_scales: &micro_state.inputs.gene_scales,
                    guild_scales: &micro_state.inputs.guild_scales,
                    mouthwash: micro_state.inputs.mouthwash,
                },
            },
            ode_trajectories,
            organ_impacts,
            phys_state: prop.eff_phys.as_str(),
            propagated_genes,
            provenance: ProvenanceOut {
                graph_edges: self.graph.edges.len(),
                graph_genes: self.graph.genes.len(),
                ode_bridges_loaded: self.ode_bridges.is_some(),
                offline_pure_rust: true,
                pmids: provenance_pmids,
                scope: "Four damped hops (terminal extension only) and weighted indices. Each curve is a separate single-gene challenge. PMIDs supply context, not effect sizes. Assumed sex multipliers. No clinical predictions.",
            },
            schema: "kc-body.research.run.v1",
            subject,
            unknown_genes: &prop.unknown_genes,
        }
    }

    /// Zero-JSON-allocation fast readout evaluator used by `sweep_2d_json`.
    /// Produces bit-for-bit identical readout values and PMID provenance to `run_single`.
    fn evaluate_readout_fast(
        &self,
        req: &RunRequest,
        readout: ReadoutKind,
        scratch: &mut FastPropScratch,
        pmid_bits: &mut [u64],
        micro_cache: &mut HashMap<MicroCacheKey, MicrobiomeState>,
    ) -> Result<f64, String> {
        let is_male = req.subject == "male_ref";
        let n = self.gene_names.len();
        let (eff_micro_preset, eff_phys, _) =
            self.seed_dense(req, &mut scratch.seed_val, pmid_bits, false)?;

        scratch.is_seed.fill(false);
        scratch.in_state.fill(false);
        scratch.state_l2.fill(0.0);
        scratch.frontier.clear();

        for i in 0..n {
            if pinned_seed(scratch.seed_val[i]) {
                scratch.is_seed[i] = true;
                let clamped = soft_sat(scratch.seed_val[i], 4.0);
                if clamped.abs() >= 1e-6 {
                    scratch.in_state[i] = true;
                    scratch.state_l2[i] = clamped;
                    scratch.frontier.push((i, clamped));
                }
            }
        }

        let hop_decay = [0.58_f64, 0.34, 0.20, 0.12];
        for (hop_idx, &decay) in hop_decay.iter().enumerate() {
            let terminal = hop_idx + 1 == hop_decay.len();
            scratch.delta_has.fill(false);
            for &(src, src_l2) in &scratch.frontier {
                if !terminal && src_l2.abs() < 0.03 {
                    continue;
                }
                for (e, fan_norm) in self.outgoing(src) {
                    let dst = e.dst;
                    if scratch.is_seed[dst] || (terminal && scratch.in_state[dst]) {
                        continue;
                    }
                    let contrib = src_l2 * e.sign_f64 * e.weight * decay * fan_norm;
                    if !terminal && contrib.abs() < 0.015 {
                        continue;
                    }
                    if !scratch.delta_has[dst] {
                        scratch.delta_has[dst] = true;
                        scratch.delta_sum[dst] = 0.0;
                    }
                    scratch.delta_sum[dst] += contrib;
                    bitset_set_slice(pmid_bits, &e.pmid_ids);
                }
            }
            scratch.next_frontier.clear();
            for dst in 0..n {
                if !scratch.delta_has[dst] {
                    continue;
                }
                let sat = soft_sat(scratch.delta_sum[dst], 2.8);
                if terminal && round3(2.0_f64.powf(soft_sat(sat, 3.2))) == 1.0 {
                    continue;
                }
                if !scratch.in_state[dst] {
                    scratch.in_state[dst] = true;
                    scratch.state_l2[dst] = 0.0;
                }
                scratch.state_l2[dst] = soft_sat(scratch.state_l2[dst] + sat, 3.2);
                scratch.next_frontier.push((dst, sat));
            }
            std::mem::swap(&mut scratch.frontier, &mut scratch.next_frontier);
        }

        let l2 = &scratch.state_l2;
        // Provenance PMIDs matching compute_organ_impacts (|l2| >= 0.05) and evaluate_ode_bridges (|l2| >= 0.05)
        for i in 0..n {
            if scratch.in_state[i] && l2[i].abs() >= 0.05 {
                if let Some(pid) = self.gene_hook_pmid[i] {
                    bitset_set(pmid_bits, pid);
                }
            }
        }
        for (gi, pmids) in &self.ode_bridge_meta {
            if l2[*gi].abs() >= 0.05 {
                bitset_set_slice(pmid_bits, pmids);
            }
        }

        let preset_name = eff_micro_preset.as_deref().unwrap_or("healthy");
        if let Some(cp) = self.micro_presets.get(preset_name) {
            bitset_set_slice(pmid_bits, &cp.pmid_ids);
        }

        let phys_def = &self.catalog.phys_states[&eff_phys];
        let rg = &self.rg;
        let g = |idx: Option<usize>| Self::l2_opt(l2, idx);
        let sex_anab = if is_male { 1.12 } else { 0.92 };

        if !readout.needs_microbiome() {
            // Still validate preset & fiber identically to microbiome::perturb
            let default_fiber = if preset_name == "antibiotic_day4" {
                if is_male {
                    self.antibiotic_inputs_male.diet_fiber_g_day
                } else {
                    self.antibiotic_inputs_female.diet_fiber_g_day
                }
            } else {
                self.micro_presets
                    .get(preset_name)
                    .ok_or_else(|| format!("unknown microbiome preset {preset_name}"))?
                    .inputs
                    .diet_fiber_g_day
            };
            let fiber = req.diet_fiber_g_day.unwrap_or(default_fiber);
            if !fiber.is_finite() || !(5.0..=50.0).contains(&fiber) {
                return Err(format!("diet_fiber_g_day must be finite in [5.0, 50.0], got {fiber}"));
            }
            return Ok(match readout {
                ReadoutKind::MarrowErythropoiesisPct => round2(soft_sat(
                    24.0 * g(rg.epo) + 16.0 * g(rg.epas1) - 18.0 * g(rg.vhl) - 16.0 * g(rg.hamp)
                        + 8.0 * g(rg.epor)
                        + 6.0 * g(rg.ar) * sex_anab
                        - 6.0 * g(rg.il6)
                        + 15.0 * (1.0 - phys_def.o2_scale),
                    85.0,
                )),
                ReadoutKind::WarburgGlycolysisPct => round2(soft_sat(
                    20.0 * g(rg.hif1a)
                        + 16.0 * g(rg.ldha)
                        + 14.0 * g(rg.slc2a1)
                        + 14.0 * g(rg.myc)
                        + 10.0 * g(rg.pkm)
                        + 10.0 * g(rg.kras)
                        - 14.0 * g(rg.vhl)
                        - 10.0 * g(rg.tp53)
                        - 8.0 * g(rg.prkaa1),
                    95.0,
                )),
                _ => unreachable!(),
            });
        }

        // Resolve or reuse cached microbiome state for this exact (preset, fiber, 12 micro genes)
        let (preset_id_idx, default_fiber) = if preset_name == "antibiotic_day4" {
            let f = if is_male {
                self.antibiotic_inputs_male.diet_fiber_g_day
            } else {
                self.antibiotic_inputs_female.diet_fiber_g_day
            };
            (u16::MAX, f)
        } else {
            let cp = self
                .micro_presets
                .get(preset_name)
                .ok_or_else(|| format!("unknown microbiome preset {preset_name}"))?;
            (cp.id_idx, cp.inputs.diet_fiber_g_day)
        };
        let fiber = req.diet_fiber_g_day.unwrap_or(default_fiber);
        let mut mg_bits = [0_u64; 12];
        for (k, &m_idx) in self.micro_gene_idx.iter().enumerate() {
            let v = Self::l2_opt(l2, m_idx);
            if v.abs() > 0.04 {
                mg_bits[k] = v.to_bits();
            }
        }
        let cache_key: MicroCacheKey = (is_male, preset_id_idx, fiber.to_bits(), mg_bits);
        if !micro_cache.contains_key(&cache_key) {
            let ms = self.solve_coupled_microbiome_dense(&req.subject, preset_name, req.diet_fiber_g_day, l2)?;
            micro_cache.insert(cache_key, ms);
        }
        let micro_state = &micro_cache[&cache_key];
        let micro_base = if is_male {
            &self.micro_base_male
        } else {
            &self.micro_base_female
        };

        let val = match readout {
            ReadoutKind::MuscleAnabolicIndexPct => {
                let micro_infl_l2 = micro_state
                    .host
                    .colonocyte_and_barrier
                    .mucosal_il6_tnf_fold
                    .max(0.1)
                    .log2();
                round2(soft_sat(
                    (18.0 * g(rg.igf1)
                        + 14.0 * g(rg.mtor)
                        + 10.0 * g(rg.gh1)
                        + 9.0 * g(rg.akt1)
                        + 8.0 * g(rg.ar)
                        - 18.0 * g(rg.mstn)
                        - 10.0 * g(rg.smad3)
                        - 9.0 * g(rg.trim63)
                        - 8.0 * g(rg.il6)
                        - 8.0 * g(rg.tnf)
                        - 7.0 * g(rg.nr3c1)
                        - 4.0 * micro_infl_l2)
                        * sex_anab,
                    85.0,
                ))
            }
            ReadoutKind::EpidermalRenewalRatePct => {
                let barrier_delta_pct = 100.0
                    * (micro_state.host.colonocyte_and_barrier.barrier_integrity
                        - micro_base.host.colonocyte_and_barrier.barrier_integrity);
                round2(soft_sat(
                    15.0 * g(rg.egf)
                        + 12.0 * g(rg.egfr)
                        + 11.0 * g(rg.igf1)
                        + 10.0 * g(rg.mtor)
                        + 8.0 * g(rg.myc)
                        + 7.0 * g(rg.krt14)
                        - 10.0 * g(rg.tp53)
                        - 8.0 * g(rg.cdkn1a)
                        - 9.0 * g(rg.nr3c1)
                        + 0.25 * barrier_delta_pct,
                    80.0,
                ))
            }
            ReadoutKind::WoundClosureSpeedPct => {
                let micro_infl_l2 = micro_state
                    .host
                    .colonocyte_and_barrier
                    .mucosal_il6_tnf_fold
                    .max(0.1)
                    .log2();
                let butyrate_delta_pct = if micro_base.host.colonocyte_and_barrier.butyrate_mmol_day > 0.0 {
                    100.0
                        * (micro_state.host.colonocyte_and_barrier.butyrate_mmol_day
                            - micro_base.host.colonocyte_and_barrier.butyrate_mmol_day)
                        / micro_base.host.colonocyte_and_barrier.butyrate_mmol_day
                } else {
                    0.0
                };
                round2(soft_sat(
                    14.0 * g(rg.egf) + 12.0 * g(rg.igf1) + 10.0 * g(rg.vegfa) + 8.0 * g(rg.pdgfb)
                        - 12.0 * g(rg.nr3c1)
                        - 10.0 * g(rg.tnf)
                        - 9.0 * g(rg.il6)
                        - 6.0 * micro_infl_l2
                        + 0.2 * butyrate_delta_pct,
                    75.0,
                ))
            }
            ReadoutKind::FibrosisRiskPct => {
                let micro_infl_l2 = micro_state
                    .host
                    .colonocyte_and_barrier
                    .mucosal_il6_tnf_fold
                    .max(0.1)
                    .log2();
                round2(soft_sat(
                    20.0 * g(rg.tgfb1)
                        + 15.0 * g(rg.smad3)
                        + 12.0 * g(rg.col1a1)
                        + 9.0 * g(rg.il6)
                        + 7.0 * g(rg.timp1)
                        - 8.0 * g(rg.mmp9)
                        + 5.0 * micro_infl_l2,
                    90.0,
                ))
            }
            ReadoutKind::InsulinDisposalIndexPct => {
                let micro_glp1_pct = micro_state.host.metabolic_and_hepatic.glp1_insulin_sens_delta_pct;
                round2(soft_sat(
                    22.0 * g(rg.insr)
                        + 16.0 * g(rg.slc2a4)
                        + 12.0 * g(rg.irs1)
                        + 11.0 * g(rg.prkaa1)
                        + 10.0 * g(rg.glp1r)
                        + 9.0 * g(rg.pparg)
                        - 8.4 * g(rg.slc5a2)
                        - 12.0 * g(rg.g6pc1)
                        - 10.0 * g(rg.pck1)
                        - 11.0 * g(rg.tnf)
                        - 8.0 * g(rg.gh1)
                        + micro_glp1_pct,
                    80.0,
                ))
            }
            ReadoutKind::HepaticLipogenesisPct => {
                let micro_fxr_delta = micro_state.host.metabolic_and_hepatic.fxr_fgf19_tone
                    - micro_base.host.metabolic_and_hepatic.fxr_fgf19_tone;
                round2(soft_sat(
                    20.0 * g(rg.srebf1) + 18.0 * g(rg.fasn) + 12.0 * g(rg.acaca) + 10.0 * g(rg.mtor)
                        - 15.0 * g(rg.cpt1a)
                        - 14.0 * g(rg.ppara)
                        - 12.0 * g(rg.nr1h4)
                        - 10.0 * g(rg.fgf21)
                        - 10.0 * g(rg.prkaa1)
                        - 12.0 * micro_fxr_delta,
                    90.0,
                ))
            }
            ReadoutKind::VascularPressureLoadPct => {
                let marrow_erythropoiesis_pct = soft_sat(
                    24.0 * g(rg.epo) + 16.0 * g(rg.epas1) - 18.0 * g(rg.vhl) - 16.0 * g(rg.hamp)
                        + 8.0 * g(rg.epor)
                        + 6.0 * g(rg.ar) * sex_anab
                        - 6.0 * g(rg.il6)
                        + 15.0 * (1.0 - phys_def.o2_scale),
                    85.0,
                );
                let micro_sbp_delta = micro_state.host.cardiovascular.resting_sbp_delta_mmhg;
                round2(soft_sat(
                    18.0 * g(rg.ren)
                        + 16.0 * g(rg.ace)
                        + 16.0 * g(rg.agtr1)
                        + 12.0 * g(rg.scnn1a)
                        + 10.0 * g(rg.edn1)
                        - 14.0 * g(rg.nos3)
                        - 10.0 * g(rg.nppa)
                        + 0.25 * marrow_erythropoiesis_pct
                        + 1.6 * micro_sbp_delta,
                    80.0,
                ))
            }
            ReadoutKind::ColonicSecretoryMotilityRisk => {
                round3(micro_state.host.colonocyte_and_barrier.colonic_secretory_motility_risk)
            }
            ReadoutKind::ButyrateMmolDay => round2(micro_state.host.colonocyte_and_barrier.butyrate_mmol_day),
            ReadoutKind::BarrierIntegrity => round3(micro_state.host.colonocyte_and_barrier.barrier_integrity),
            ReadoutKind::MarrowErythropoiesisPct | ReadoutKind::WarburgGlycolysisPct => unreachable!(),
        };
        Ok(val)
    }

    fn evaluate_ode_bridges_dense(&self, subject: &str, l2: &[f64], pmid_bits: &mut [u64]) -> Vec<OdeTrajectoryOut<'_>> {
        let Some(doc) = &self.ode_bridges else {
            return Vec::new();
        };
        let grid = &doc.log2fc_grid;
        let mut out = Vec::new();
        let mut col = Vec::with_capacity(grid.len());
        for (b, (gi, pmids)) in doc.bridges.iter().zip(&self.ode_bridge_meta) {
            let val_l2 = l2[*gi];
            if val_l2.abs() < 0.05 {
                continue;
            }
            let Some(sc) = b.subjects.get(subject) else {
                continue;
            };
            let n_t = b.timepoints.len();
            let mut base_traj = Vec::with_capacity(n_t);
            let mut pert_traj = Vec::with_capacity(n_t);
            for ti in 0..n_t {
                col.clear();
                for grid_i in 0..grid.len() {
                    col.push(sc.trajectories[grid_i][ti]);
                }
                base_traj.push(round3(interp_grid(grid, &col, 0.0)));
                pert_traj.push(round3(interp_grid(grid, &col, val_l2)));
            }
            let baseline = interp_grid(grid, &sc.endpoints, 0.0);
            let perturbed = interp_grid(grid, &sc.endpoints, val_l2);
            let delta = perturbed - baseline;
            let delta_pct = (b.unit != "C" && baseline.abs() > 1e-9).then(|| round2(100. * delta / baseline));
            bitset_set_slice(pmid_bits, pmids);
            let applied = val_l2.clamp(grid[0], grid[grid.len() - 1]);
            let sample_time = b.sample_time();
            out.push(OdeTrajectoryOut {
                applied_log2fc: round3(applied),
                baseline: round3(baseline),
                baseline_trajectory: base_traj,
                clipped: applied != val_l2,
                coupling_note: b.coupling_note.as_str(),
                coupling_role: b.coupling_role.as_str(),
                delta: round3(delta),
                delta_pct,
                effective_log2fc: round3(val_l2),
                endpoint_kind: if sample_time.is_some() { "sample" } else { "minute_series_peak" },
                endpoint_time: sample_time,
                gene: b.gene.as_str(),
                label: b.label.as_str(),
                metric: b.metric.as_str(),
                organ: b.organ.as_str(),
                perturbed: round3(perturbed),
                perturbed_trajectory: pert_traj,
                pmid: b.pmid.as_str(),
                pmids: &b.pmids,
                role: b.role.as_str(),
                scope: "Single-gene challenge. Linear interpolation of baked curves, not a combined prediction.",
                solver: b.solver.as_str(),
                time_unit: b.time_unit.as_str(),
                timepoints: &b.timepoints,
                unit: b.unit.as_str(),
            });
        }
        out
    }

    fn solve_coupled_microbiome_dense(
        &self,
        subject: &str,
        preset: &str,
        fiber_override: Option<f64>,
        l2: &[f64],
    ) -> Result<MicrobiomeState, String> {
        let mut inputs = if preset == "antibiotic_day4" {
            if subject == "male_ref" {
                self.antibiotic_inputs_male.clone()
            } else {
                self.antibiotic_inputs_female.clone()
            }
        } else {
            self.micro_presets
                .get(preset)
                .ok_or_else(|| format!("unknown microbiome preset {preset}"))?
                .inputs
                .clone()
        };
        let gene_scales = &mut inputs.gene_scales;
        for (k, &g_name) in MICRO_GENES.iter().enumerate() {
            let val_l2 = Self::l2_opt(l2, self.micro_gene_idx[k]);
            if val_l2.abs() > 0.04 {
                let cur = gene_scales.get(g_name).copied().unwrap_or(1.0);
                gene_scales.insert(g_name.to_owned(), (cur * 2.0_f64.powf(val_l2)).clamp(0.0, 3.0));
            }
        }
        microbiome::perturb(&PerturbRequest {
            subject: subject.to_owned(),
            gene_scales: inputs.gene_scales,
            guild_scales: inputs.guild_scales,
            diet_fiber_g_day: fiber_override.unwrap_or(inputs.diet_fiber_g_day),
            mouthwash: inputs.mouthwash,
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn compute_organ_impacts_dense(
        &self,
        is_male: bool,
        in_state: &[bool],
        l2: &[f64],
        muscle_anab: f64,
        epidermal: f64,
        marrow_epo: f64,
        insulin_disp: f64,
        hepatic_lipo: f64,
        vasc_load: f64,
        micro_crypt: f64,
        secretory_change: f64,
        pmid_bits: &mut [u64],
    ) -> Vec<OrganImpactOut<'_>> {
        let n_org = self.organ_names.len();
        let skip_organ = if is_male { self.organ_ovary } else { self.organ_testis };
        let mut scores = vec![0.0_f64; n_org];
        let mut best_mag = vec![0.0_f64; n_org];
        let mut best_drv: Vec<&str> = vec![""; n_org];
        let mut best_tier: Vec<&str> = vec!["signed_signaling_tf"; n_org];
        if let Some(i) = self.organ_vessels {
            best_tier[i] = "coupled_axis";
        }
        if let Some(i) = self.organ_names.iter().position(|o| o == "bone") {
            best_tier[i] = "coupled_axis";
        }
        let mut genes_by_org: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_org];

        for i in 0..self.gene_names.len() {
            if !in_state[i] || l2[i].abs() < 0.05 {
                continue;
            }
            let val_l2 = l2[i];
            if let Some(hook) = &self.gene_organ_hook[i] {
                if let Some(pid) = self.gene_hook_pmid[i] {
                    bitset_set(pmid_bits, pid);
                }
                let base_score = val_l2 * hook.sign_f64 * 16.0;
                for &(oidx, expr_w) in &hook.targets {
                    if skip_organ == Some(oidx) {
                        continue;
                    }
                    let contrib = base_score * expr_w;
                    let ca = contrib.abs();
                    scores[oidx] += contrib;
                    genes_by_org[oidx].push((i, ca));
                    if ca > best_mag[oidx] {
                        best_mag[oidx] = ca;
                        best_drv[oidx] = hook.axis_label.as_str();
                        best_tier[oidx] = hook.tier.as_str();
                    }
                }
            } else {
                let hpa = &self.gene_hpa_organs[i];
                if !hpa.is_empty() {
                    let lbl = self.gene_hpa_label[i].as_str();
                    for &(oidx, w) in hpa {
                        if skip_organ == Some(oidx) {
                            continue;
                        }
                        let contrib = val_l2 * 3.5 * w;
                        let ca = contrib.abs();
                        scores[oidx] += contrib;
                        genes_by_org[oidx].push((i, ca));
                        if ca > best_mag[oidx] {
                            best_mag[oidx] = ca;
                            best_drv[oidx] = lbl;
                            best_tier[oidx] = "read_only_hpa";
                        }
                    }
                }
            }
        }

        let mut blend = |oidx_opt: Option<usize>, val: f64, label: &'static str| {
            let a = val.abs();
            if a > 0.5 {
                if let Some(oidx) = oidx_opt {
                    if skip_organ != Some(oidx) {
                        let (blended, s_keep, v_coef) = smooth_axis_blend(scores[oidx], val);
                        scores[oidx] = blended;
                        if best_drv[oidx].is_empty() || v_coef * a > s_keep * best_mag[oidx] {
                            best_drv[oidx] = label;
                            best_tier[oidx] = "coupled_axis";
                        }
                    }
                }
            }
        };
        blend(self.organ_skeletal_muscle, muscle_anab, "Anabolic / Insulin axis");
        blend(self.organ_skin, epidermal, "Epidermal renewal & repair");
        blend(self.organ_bone_marrow, marrow_epo, "EPO / Hepcidin erythropoiesis");
        blend(
            self.organ_liver,
            0.5 * hepatic_lipo - 0.35 * insulin_disp,
            "Hepatic metabolism & FXR",
        );
        blend(self.organ_vessels, vasc_load, "RAAS / Vascular resistance");
        let colon_shift = 45.0 * secretory_change + 0.3 * micro_crypt;
        blend(self.organ_colon, colon_shift, "Commensal SCFA / Bile-acid axis");

        let mut list: Vec<(usize, f64)> = Vec::with_capacity(n_org);
        for oidx in 0..n_org {
            if skip_organ == Some(oidx) {
                continue;
            }
            let d = round2(soft_sat(scores[oidx], 95.0));
            if d.abs() >= 0.8 {
                list.push((oidx, d));
            }
        }
        list.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()).then_with(|| a.0.cmp(&b.0)));

        list.into_iter()
            .map(|(oidx, delta_pct)| {
                let gvec = &mut genes_by_org[oidx];
                gvec.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
                let top_genes: Vec<&str> = gvec
                    .iter()
                    .take(4)
                    .map(|&(gi, _)| self.gene_names[gi].as_str())
                    .collect();
                OrganImpactOut {
                    delta_pct,
                    direction: if delta_pct >= 0.0 { "up" } else { "down" },
                    driver_tier: best_tier[oidx],
                    evidence_tier: "coupled_axis",
                    label: format!("{} ({:+.1} pts)", self.organ_names_spaced[oidx], delta_pct),
                    organ_id: self.organ_names[oidx].as_str(),
                    primary_driver: best_drv[oidx],
                    top_genes,
                    unit: "model points",
                }
            })
            .collect()
    }

    #[cfg(test)]
    fn extract_readout(res: &Value, readout: &str) -> f64 {
        for section in ["homeostasis_delta", "metabolism_delta", "microbiome_delta"] {
            if let Some(v) = res.get(section).and_then(|s| s.get(readout)).and_then(Value::as_f64) {
                return v;
            }
        }
        0.0
    }

    fn compare_sexes_out(f: &SingleRunOut<'_>, m: &SingleRunOut<'_>) -> SexComparisonOut {
        let pairs: [(&'static str, f64, f64); 12] = [
            ("fibrosis_risk_pct", f.homeostasis_delta.fibrosis_risk_pct, m.homeostasis_delta.fibrosis_risk_pct),
            ("butyrate_mmol_day", f.microbiome_delta.butyrate_mmol_day, m.microbiome_delta.butyrate_mmol_day),
            ("barrier_integrity", f.microbiome_delta.barrier_integrity, m.microbiome_delta.barrier_integrity),
            ("muscle_anabolic_index_pct", f.homeostasis_delta.muscle_anabolic_index_pct, m.homeostasis_delta.muscle_anabolic_index_pct),
            ("epidermal_renewal_rate_pct", f.homeostasis_delta.epidermal_renewal_rate_pct, m.homeostasis_delta.epidermal_renewal_rate_pct),
            ("wound_closure_speed_pct", f.homeostasis_delta.wound_closure_speed_pct, m.homeostasis_delta.wound_closure_speed_pct),
            ("marrow_erythropoiesis_pct", f.homeostasis_delta.marrow_erythropoiesis_pct, m.homeostasis_delta.marrow_erythropoiesis_pct),
            ("insulin_disposal_index_pct", f.metabolism_delta.insulin_disposal_index_pct, m.metabolism_delta.insulin_disposal_index_pct),
            ("warburg_glycolysis_pct", f.metabolism_delta.warburg_glycolysis_pct, m.metabolism_delta.warburg_glycolysis_pct),
            ("hepatic_lipogenesis_pct", f.metabolism_delta.hepatic_lipogenesis_pct, m.metabolism_delta.hepatic_lipogenesis_pct),
            ("vascular_pressure_load_pct", f.metabolism_delta.vascular_pressure_load_pct, m.metabolism_delta.vascular_pressure_load_pct),
            ("colonic_secretory_motility_risk", f.microbiome_delta.colonic_secretory_motility_risk, m.microbiome_delta.colonic_secretory_motility_risk),
        ];
        let mut metrics: Vec<SexMetricOut> = pairs
            .into_iter()
            .map(|(metric, fv, mv)| SexMetricOut {
                delta_m_minus_f: round3(mv - fv),
                female_ref: round3(fv),
                male_ref: round3(mv),
                metric,
            })
            .collect();
        metrics.sort_by(|a, b| b.delta_m_minus_f.abs().total_cmp(&a.delta_m_minus_f.abs()));
        SexComparisonOut { metrics }
    }

    fn apply_axis(req: &mut RunRequest, ax: &SweepAxis, val: f64) {
        match ax.kind.as_str() {
            "gene" => {
                req.genes.insert(ax.id.to_uppercase(), clamp_fold(val));
            }
            "drug" => {
                if let Some(d) = req.drugs.iter_mut().find(|d| d.id == ax.id) {
                    d.dose_scale = val;
                } else {
                    req.drugs.push(DrugInput {
                        id: ax.id.clone(),
                        dose_scale: val,
                    });
                }
            }
            "fiber" => {
                req.diet_fiber_g_day = Some(val);
            }
            _ => {}
        }
    }

    /// 1D curve or 2D additive residual sweep (up to 9x9 = 81 conditions).
    pub fn sweep_2d_json(&self, req_json: &str) -> Result<Value, String> {
        let req: SweepRequest =
            serde_json::from_str(req_json).map_err(|e| format!("invalid research_sweep_2d JSON: {e}"))?;
        if !matches!(req.subject.as_str(), "female_ref" | "male_ref") {
            return Err("Each sweep requires exactly one reference subject".into());
        }
        let readout_kind = ReadoutKind::parse(&req.readout)
            .ok_or_else(|| format!("unknown readout {}", req.readout))?;
        let mut used = BTreeSet::new();
        for ax in std::iter::once(&req.axis_x).chain(req.axis_y.iter()) {
            let (name, bounds) = match ax.kind.as_str() {
                "gene" if self.graph.genes.contains_key(&ax.id.to_uppercase()) => (ax.id.to_uppercase(), 0.01..=16.0),
                "drug" if self.drug_index.contains_key(&ax.id) => (ax.id.clone(), 0.0..=3.0),
                "fiber" => ("fiber".into(), 5.0..=50.0),
                _ => return Err(format!("invalid axis {} {}", ax.kind, ax.id)),
            };
            if !used.insert((&ax.kind, name)) || ax.values.iter().any(|x| !bounds.contains(x)) {
                return Err("duplicate axis or values out of bounds".into());
            }
        }
        if req.axis_x.values.is_empty() || req.axis_x.values.len() > 9 {
            return Err("axis_x.values must have 1..=9 points".to_owned());
        }
        let y_vals: Vec<f64> = match &req.axis_y {
            Some(ay) => {
                if ay.values.is_empty() || ay.values.len() > 9 {
                    return Err("axis_y.values must have 1..=9 points".to_owned());
                }
                ay.values.clone()
            }
            None => vec![1.0],
        };
        let mut base_req = req.base.clone().unwrap_or(RunRequest {
            subject: req.subject.clone(),
            signature: None,
            genes: BTreeMap::new(),
            drugs: Vec::new(),
            microbiome_preset: None,
            diet_fiber_g_day: None,
            phys_state: String::new(),
        });
        base_req.subject = req.subject.clone();
        let raw_count = base_req.genes.len();
        base_req.genes = base_req
            .genes
            .iter()
            .map(|(g, v)| (g.trim().to_uppercase(), *v))
            .collect();
        if base_req.genes.len() != raw_count || base_req.genes.keys().any(|g| !self.graph.genes.contains_key(g)) {
            return Err("unknown gene in sweep base".into());
        }

        let mut pmid_bits = vec![0_u64; self.pmid_pool.word_count()];
        let mut scratch = FastPropScratch::new(self.gene_names.len());
        let mut micro_cache: HashMap<MicroCacheKey, MicrobiomeState> = HashMap::new();
        let mut measure = |r: &RunRequest| -> Result<f64, String> {
            self.evaluate_readout_fast(r, readout_kind, &mut scratch, &mut pmid_bits, &mut micro_cache)
        };
        let base_val = measure(&base_req)?;
        let mut grid: Vec<Vec<f64>> = Vec::with_capacity(y_vals.len());
        let mut epistasis: Vec<Vec<f64>> = Vec::with_capacity(y_vals.len());

        // Single-axis marginal deltas for non-linear interaction / epistasis scoring
        let mut dx: Vec<f64> = Vec::with_capacity(req.axis_x.values.len());
        for &xv in &req.axis_x.values {
            let mut r = base_req.clone();
            Self::apply_axis(&mut r, &req.axis_x, xv);
            dx.push(measure(&r)? - base_val);
        }
        let mut dy: Vec<f64> = Vec::with_capacity(y_vals.len());
        if let Some(ay) = &req.axis_y {
            for &yv in &y_vals {
                let mut r = base_req.clone();
                Self::apply_axis(&mut r, ay, yv);
                dy.push(measure(&r)? - base_val);
            }
        } else {
            dy.push(0.0);
        }

        // A signed point score or an amount has no fractional inhibition scale.
        // For barrier integrity the remaining fraction is Bxy/B0. Restrict
        // Bliss to reductions and report excess fractional loss, never efficacy.
        let mut bliss = Vec::new();
        let mut peak_interaction = (0.0_f64, 0_usize, 0_usize, base_val);
        for (yi, &yv) in y_vals.iter().enumerate() {
            let mut row = Vec::with_capacity(req.axis_x.values.len());
            let mut erow = Vec::with_capacity(req.axis_x.values.len());
            let mut brow = Vec::new();
            for (xi, &xv) in req.axis_x.values.iter().enumerate() {
                let mut r = base_req.clone();
                Self::apply_axis(&mut r, &req.axis_x, xv);
                if let Some(ay) = &req.axis_y {
                    Self::apply_axis(&mut r, ay, yv);
                }
                let val = measure(&r)?;
                let loss = req.readout == "barrier_integrity"
                    && req.axis_y.is_some()
                    && base_val > 0.
                    && val <= base_val
                    && dx[xi] <= 0.
                    && dy[yi] <= 0.;
                brow.push(loss.then(|| round3((1. + dx[xi] / base_val) * (1. + dy[yi] / base_val) - val / base_val)));
                let expected = base_val + dx[xi] + dy[yi];
                let inter = val - expected;
                if (xi == 0 && yi == 0) || round3(inter).abs() > peak_interaction.0.abs() {
                    peak_interaction = (round3(inter), xi, yi, val);
                }
                row.push(round3(val));
                erow.push(round3(inter));
            }
            bliss.push(brow);
            grid.push(row);
            epistasis.push(erow);
        }

        let citations = self.pmid_pool.to_btreeset(&pmid_bits);
        Ok(json!({
            "schema": "kc-body.research.sweep.v1",
            "subject": base_req.subject,
            "readout": req.readout,
            "baseline": round3(base_val),
            "axis_x": {"kind": req.axis_x.kind, "id": req.axis_x.id, "values": req.axis_x.values},
            "axis_y": req.axis_y.as_ref().map(|ay| json!({"kind": ay.kind, "id": ay.id, "values": ay.values})),
            "grid": grid,
            "reference_model": "additive residual in readout units",
            "bliss_excess_loss": bliss,
            "pmids": citations,
            "x_marginal_delta": dx,
            "y_marginal_delta": dy,
            "epistasis": epistasis,
            "strongest_interaction": {
                "interaction_delta": round3(peak_interaction.0),
                "x_value": req.axis_x.values[peak_interaction.1],
                "y_value": y_vals[peak_interaction.2],
                "value": round3(peak_interaction.3),
            }
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn load_engine() -> ResearchEngine {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../");
        let g = std::fs::read_to_string(root.join("data/routes/research/research_graph.json")).unwrap();
        let c = std::fs::read_to_string(root.join("data/routes/research/signatures_and_drugs.json")).unwrap();
        ResearchEngine::from_json(&g, &c).unwrap()
    }

    #[test]
    fn independent_fans_preserve_the_v1_gain_and_signed_weight_bounds() {
        let graph = include_str!("../../../../data/routes/research/research_graph.json");
        let catalog = include_str!("../../../../data/routes/research/signatures_and_drugs.json");
        let mut doc: Value = serde_json::from_str(graph).unwrap();
        let base = ResearchEngine::from_json(graph, catalog).unwrap();
        let cohort: BTreeSet<_> = FAN_V1.split_ascii_whitespace().collect();
        assert_eq!(cohort.len(), 350);
        assert!(cohort.iter().all(|s| base.gene_index.contains_key(*s)));
        for symbol in ["PROBE1", "PROBE2", "PROBE3"] {
            doc["genes"][symbol] = doc["genes"]["DPYD"].clone();
            doc["edges"].as_array_mut().unwrap().push(json!({
                "src":"IGF1", "dst":symbol, "sign":-1,
                "weight":if symbol == "PROBE3" { 0.0 } else { 1.0 }, "pmids":["1"]
            }));
        }
        let expanded = ResearchEngine::from_json(&doc.to_string(), catalog).unwrap();
        let src = expanded.gene_index["IGF1"];
        assert_eq!(expanded.fan_norm[src][0], base.fan_norm[base.gene_index["IGF1"]][0]);
        assert_eq!(expanded.fan_norm[src][1], 1.0 / 2.0_f64.powf(0.22));
        for i in 0..expanded.gene_names.len() {
            for (e, gain) in expanded.outgoing(i) {
                assert!((-1.0..=1.0).contains(&(e.sign_f64 * e.weight * gain)));
                assert!(gain > 0.0 && gain <= 1.0);
            }
        }
        for subject in ["female_ref", "male_ref"] {
            let request = json!({"subject":subject,"genes":{"IGF1":2.0}}).to_string();
            let result = expanded.run_json(&request).unwrap();
            assert_eq!(expanded.run_json_string(&request).unwrap(), result.to_string());
            let genes = result["propagated_genes"].as_array().unwrap();
            assert!(genes.iter().any(|r| r["symbol"] == "PROBE1" && r["log2_fc"].as_f64().unwrap() < 0.0));
            assert!(!genes.iter().any(|r| r["symbol"] == "PROBE3"));
            assert_eq!(result["organ_impacts"], base.run_json(&request).unwrap()["organ_impacts"]);
        }
    }

    #[test]
    fn disabled_edges_are_inert_in_runs_and_sweeps() {
        let graph = include_str!("../../../../data/routes/research/research_graph.json");
        let catalog = include_str!("../../../../data/routes/research/signatures_and_drugs.json");
        let raw: Value = serde_json::from_str(graph).unwrap();
        let mut disabled = raw.clone();
        let mut absent = raw.clone();
        let edge = |e: &Value| e["src"] == "IGF1" && e["dst"] == "IGF1R";
        let edges = disabled["edges"].as_array_mut().unwrap();
        let index = edges.iter().position(edge).expect("canonical IGF1 route");
        edges[index]["weight"] = json!(0.0);
        absent["edges"].as_array_mut().unwrap().remove(index);
        let a = ResearchEngine::from_json(&disabled.to_string(), catalog).unwrap();
        let b = ResearchEngine::from_json(&absent.to_string(), catalog).unwrap();
        assert_eq!(a.fan_norm, b.fan_norm);
        for subject in ["female_ref", "male_ref"] {
            let request = json!({"subject":subject,"genes":{"IGF1":2.0,"MSTN":0.5}}).to_string();
            let mut disabled_run = a.run_json(&request).unwrap();
            let absent_run = b.run_json(&request).unwrap();
            assert_eq!(a.run_json_string(&request).unwrap(), disabled_run.to_string());
            assert_eq!(b.run_json_string(&request).unwrap(), absent_run.to_string());
            // Provenance counts source rows, including the explicitly disabled row.
            assert_eq!(disabled_run["provenance"]["graph_edges"].as_u64().unwrap(),
                       absent_run["provenance"]["graph_edges"].as_u64().unwrap() + 1);
            disabled_run["provenance"]["graph_edges"] = absent_run["provenance"]["graph_edges"].clone();
            assert_eq!(disabled_run, absent_run);
            let sweep = json!({"subject":subject,
                "axis_x":{"kind":"gene","id":"IGF1","values":[0.25,1.0,4.0]},
                "axis_y":{"kind":"gene","id":"MSTN","values":[0.25,1.0,4.0]},
                "readout":"muscle_anabolic_index_pct"}).to_string();
            assert_eq!(a.sweep_2d_json(&sweep).unwrap(), b.sweep_2d_json(&sweep).unwrap());
        }
        disabled["edges"][index]["pmids"] = json!([]);
        assert!(ResearchEngine::from_json(&disabled.to_string(), catalog).is_err());
    }

    #[test]
    fn growth_gene_gh1_igf1_mstn_perturbation_drives_distant_organs_and_homeostasis() {
        let eng = load_engine();
        let up = eng
            .run_json(r#"{"subject":"male_ref","genes":{"GH1":4.0,"MSTN":0.2}}"#)
            .unwrap();
        let dn = eng
            .run_json(r#"{"subject":"male_ref","genes":{"GH1":0.2,"MSTN":3.5}}"#)
            .unwrap();
        let anab_up = up["homeostasis_delta"]["muscle_anabolic_index_pct"].as_f64().unwrap();
        let anab_dn = dn["homeostasis_delta"]["muscle_anabolic_index_pct"].as_f64().unwrap();
        assert!(
            anab_up > 25.0,
            "GH1 up + MSTN down should strongly raise anabolic index: {anab_up}"
        );
        assert!(anab_dn < -25.0, "GH1 down + MSTN up should drive catabolism: {anab_dn}");
        // The full four-edge path is tested in isolation below.
        let props = up["propagated_genes"].as_array().unwrap();
        assert!(props
            .iter()
            .any(|p| p["symbol"] == "GHR" && p["fold"].as_f64().unwrap() > 1.2));
        assert!(up["organ_impacts"].as_array().unwrap().len() >= 4);
    }

    #[test]
    fn ibs_d_signature_couples_to_rust_microbiome_and_flora_profile() {
        let eng = load_engine();
        let healthy = eng.run_json(r#"{"subject":"female_ref"}"#).unwrap();
        let ibs = eng
            .run_json(r#"{"subject":"female_ref","signature":"ibs_d_bile_dysbiosis"}"#)
            .unwrap();
        let r_h = healthy["microbiome_delta"]["colonic_secretory_motility_risk"]
            .as_f64()
            .unwrap();
        let r_i = ibs["microbiome_delta"]["colonic_secretory_motility_risk"]
            .as_f64()
            .unwrap();
        assert!(
            r_i > r_h + 0.15,
            "IBS-D signature must raise secretory/motility risk: {r_h} -> {r_i}"
        );
        assert!(
            ibs["microbiome_delta"]["flora_profile"]["biomass_scale"]
                .as_f64()
                .unwrap()
                > 0.0
        );
    }

    #[test]
    fn sex_dimorphism_and_2d_epistasis_sweep_work_cleanly() {
        let eng = load_engine();
        let both = eng
            .run_json(r#"{"subject":"both","signature":"gh_igf1_excess"}"#)
            .unwrap();
        assert!(both["sex_comparison"]["metrics"].as_array().unwrap().len() >= 5);
        assert!(both["female_ref"]["organ_impacts"]
            .as_array()
            .unwrap()
            .iter()
            .all(|o| o["organ_id"] != "testis"));
        assert!(both["male_ref"]["organ_impacts"]
            .as_array()
            .unwrap()
            .iter()
            .all(|o| o["organ_id"] != "ovary"));

        let sw = eng
            .sweep_2d_json(
                r#"{"subject":"male_ref","axis_x":{"kind":"gene","id":"IGF1","values":[0.25,1.0,4.0]},"axis_y":{"kind":"gene","id":"MSTN","values":[0.25,1.0,4.0]},"readout":"muscle_anabolic_index_pct"}"#,
            )
            .unwrap();
        let grid = sw["grid"].as_array().unwrap();
        assert_eq!(grid.len(), 3);
        assert_eq!(grid[0].as_array().unwrap().len(), 3);
        // High IGF1 + low MSTN (row 0, col 2) > Low IGF1 + high MSTN (row 2, col 0)
        assert!(grid[0][2].as_f64().unwrap() > grid[2][0].as_f64().unwrap() + 40.0);
    }

    #[test]
    fn research_bounds_missing_data_and_zero_inputs() {
        let e = load_engine();
        for s in ["female_ref", "male_ref"] {
            let run = |args: Value| {
                let mut a = args;
                a["subject"] = json!(s);
                e.run_json(&a.to_string()).unwrap()
            };
            let baseline = run(json!({}));
            assert!(baseline["organ_impacts"].as_array().unwrap().is_empty());
            assert!(run(json!({"genes":{"DPYD":3.}}))["organ_impacts"]
                .as_array()
                .unwrap()
                .is_empty());
            assert_eq!(
                run(json!({"signature":"ibs_d_bile_dysbiosis"}))["phys_state"],
                "postprandial"
            );
            assert!(baseline["provenance"]["pmids"].as_array().unwrap().iter().all(|p| p
                .as_str()
                .unwrap()
                .parse::<u32>()
                .is_ok()));
            let positive = run(json!({"drugs":[{"id":"empagliflozin"}]}));
            assert!(
                positive["metabolism_delta"]["insulin_disposal_index_pct"]
                    .as_f64()
                    .unwrap()
                    > 0.
            );
            let gh = run(json!({"genes":{"GH1":4}}));
            assert_eq!(gh, run(json!({"genes":{"GH1":4,"GHR":1}})));
            for preset in microbiome::preset_catalog().presets {
                let r = run(json!({"microbiome_preset":preset.id}));
                let p = microbiome::preset(&preset.id, s).unwrap();
                assert_eq!(r["microbiome_delta"]["solver_inputs"], json!(p.inputs));
                assert_eq!(
                    r["microbiome_delta"]["barrier_integrity"],
                    round3(p.host.colonocyte_and_barrier.barrier_integrity)
                );
            }
            for x in &e.catalog.signatures {
                let r = run(json!({"signature":x.id,"phys_state":"rest"}));
                assert_eq!(r["phys_state"], "rest");
            }
            for x in &e.catalog.drugs {
                let r = run(json!({"drugs":[{"id":x.id,"dose_scale":2}]}));
                assert_eq!(r["subject"], s);
            }
            for scale in [0.05, 8.0] {
                let genes: BTreeMap<_, _> = e.graph.genes.keys().map(|k| (k, scale)).collect();
                let r = run(json!({"genes":genes}));
                for k in ["homeostasis_delta", "metabolism_delta", "microbiome_delta"] {
                    assert!(r[k]
                        .as_object()
                        .unwrap()
                        .values()
                        .all(|v| v.is_object() || v.as_f64().is_some_and(f64::is_finite)));
                }
            }
        }
        for bad in [
            r#"{"microbiome_preset":"missing"}"#,
            r#"{"genes":{"GH1":1e999}}"#,
            r#"{"genes":{"GH1":-1}}"#,
            r#"{"diet_fiber_g_day":51}"#,
        ] {
            assert!(e.run_json(bad).is_err());
        }
    }

    #[test]
    fn sweep_distinguishes_fractional_loss_from_additive_contrasts() {
        let e = load_engine();
        let mut a = json!({"axis_x":{"kind":"gene","id":"MUC2","values":[0.2,1.]},
            "axis_y":{"kind":"fiber","id":"fiber","values":[5.,20.]},"readout":"barrier_integrity"});
        let sw = e.sweep_2d_json(&a.to_string()).unwrap();
        let v = |y: usize, x: usize| sw["grid"][y][x].as_f64().unwrap();
        assert!(v(0, 0) < v(1, 1));
        assert_eq!(sw["epistasis"][0][0], round3(v(0, 0) - v(1, 0) - v(0, 1) + v(1, 1)));
        assert_eq!(
            sw["bliss_excess_loss"][0][0],
            round3((v(0, 1) * v(1, 0) / v(1, 1) - v(0, 0)) / v(1, 1))
        );
        a["readout"] = json!("muscle_anabolic_index_pct");
        assert!(e.sweep_2d_json(&a.to_string()).unwrap()["bliss_excess_loss"][0][0].is_null());
        for patch in [
            json!({"readout":"unused"}),
            json!({"subject":"both"}),
            json!({"axis_y":a["axis_x"]}),
            json!({"axis_x":{"kind":"gene","id":"NOPE","values":[1]}}),
        ] {
            let mut bad = a.clone();
            bad.as_object_mut().unwrap().extend(patch.as_object().unwrap().clone());
            assert!(e.sweep_2d_json(&bad.to_string()).is_err());
        }
    }

    #[test]
    fn ode_bridges_backwards_compat_and_interpolation() {
        let mut eng = load_engine();
        assert!(!eng.has_ode_bridges());
        let plain = eng.run_json(r#"{"subject":"male_ref","genes":{"EPO":4.0}}"#).unwrap();
        assert_eq!(plain["ode_trajectories"].as_array().unwrap().len(), 0);

        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../");
        let ode_json = std::fs::read_to_string(root.join("data/routes/research/ode_bridges.json")).unwrap();
        eng.load_ode_bridges(&ode_json).unwrap();
        assert!(eng.has_ode_bridges());
        assert_eq!(eng.catalog()["ode_bridges_loaded"], json!(true));

        let rest = eng.run_json(r#"{"subject":"female_ref"}"#).unwrap();
        assert_eq!(rest["ode_trajectories"].as_array().unwrap().len(), 0);

        let epo_f = eng.run_json(r#"{"subject":"female_ref","genes":{"EPO":2.0}}"#).unwrap();
        let epo_m = eng.run_json(r#"{"subject":"male_ref","genes":{"EPO":2.0}}"#).unwrap();
        let trajs_f = epo_f["ode_trajectories"].as_array().unwrap();
        let hb_f = trajs_f
            .iter()
            .find(|t| t["gene"] == "EPO" && t["metric"] == "hb_g_dL")
            .unwrap();
        assert_eq!(hb_f["role"], "ode_solver");
        assert_eq!(hb_f["coupling_role"], "semi_mechanistic_coupling");
        assert!(hb_f["delta"].as_f64().unwrap() > 0.5);
        assert!(
            hb_f["baseline"].as_f64().unwrap()
                < epo_m["ode_trajectories"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .find(|t| t["gene"] == "EPO" && t["metric"] == "hb_g_dL")
                    .unwrap()["baseline"]
                    .as_f64()
                    .unwrap()
        );

        let cat = eng.catalog();
        assert!(cat["stats"]["signatures"].as_u64().unwrap() >= 20);
        assert!(cat["stats"]["drugs"].as_u64().unwrap() >= 26);
        let sepsis = eng
            .run_json(r#"{"subject":"female_ref","signature":"sepsis_cytokine_storm"}"#)
            .unwrap();
        let s_trajs = sepsis["ode_trajectories"].as_array().unwrap();
        assert!(s_trajs
            .iter()
            .any(|t| t["gene"] == "IL6" && t["metric"] == "core_temp_C" && t["delta"].as_f64().unwrap() > 0.4));
        assert!(s_trajs
            .iter()
            .any(|t| t["gene"] == "HAMP" && t["delta"].as_f64().unwrap() < -0.1));

        let dex = eng
            .run_json(r#"{"subject":"male_ref","drugs":[{"id":"dexamethasone","dose_scale":1.0}]}"#)
            .unwrap();
        let d_trajs = dex["ode_trajectories"].as_array().unwrap();
        assert!(d_trajs.iter().any(|t| t["gene"] == "NR3C1"
            && t["metric"] == "ogtt_2h_glucose_mg_dL"
            && t["delta"].as_f64().unwrap() > 2.0));
    }

    #[test]
    fn terminal_hop_reaches_igf1_without_rewriting_earlier_steps() {
        let e = load_engine();
        for subject in ["female_ref", "male_ref"] {
            for fold in [4., 0.25] {
                let r = e
                    .run_json(&json!({"subject":subject,"genes":{"GH1":fold}}).to_string())
                    .unwrap();
                let rows = r["propagated_genes"].as_array().unwrap();
                for (i, (driver, symbol)) in [("GH1", "GHR"), ("GHR", "JAK2"), ("JAK2", "STAT5B"), ("STAT5B", "IGF1")]
                    .into_iter()
                    .enumerate()
                {
                    let node = rows.iter().find(|row| row["symbol"] == symbol).unwrap();
                    assert_eq!(node["hops"], i + 1);
                    assert_eq!(node["strongest_driver"], driver);
                    let change = node["fold"].as_f64().unwrap() - 1.;
                    assert!(change * (fold - 1.) > 0.);
                    if i == 3 {
                        assert!(change.abs() < 0.01);
                        assert!(!node["pmids"].as_array().unwrap().is_empty());
                    }
                }
            }
        }
    }

    #[test]
    fn single_inputs_bound_every_propagated_gene_and_preserve_flora_fractions() {
        let e = load_engine();
        for subject in ["female_ref", "male_ref"] {
            for gene in e.graph.genes.keys() {
                for fold in [0.05, 8.0] {
                    let r = e
                        .run_json(&json!({"subject":subject,"genes":{(gene):fold}}).to_string())
                        .unwrap();
                    let rows = r["propagated_genes"].as_array().unwrap();
                    assert!(rows.iter().any(|x| x["symbol"] == gene.as_str() && x["hops"] == 0));
                    for row in rows {
                        assert!(row["hops"].as_u64().unwrap() <= 4);
                        assert!(row["log2_fc"].as_f64().unwrap().abs() < 4.);
                        assert!(row["fold"].as_f64().unwrap() > 0.);
                    }
                }
            }
            for preset in ["healthy", "ibs_d"] {
                let res = e
                    .run_json(&json!({"subject":subject,"microbiome_preset":preset}).to_string())
                    .unwrap();
                let f = &res["microbiome_delta"]["flora_profile"];
                let reference = microbiome::preset(preset, subject).unwrap();
                crate::flora_profile::FloraProfile::parse(&f.to_string()).unwrap();
                for (k, v) in reference.guilds {
                    if let Some(x) = v.colon_fraction {
                        assert!((f["guild_weights"][&k].as_f64().unwrap() - x).abs() < 1e-10);
                    }
                }
            }
        }
    }

    #[test]
    fn challenge_endpoints_are_not_the_last_point_or_percentage_celsius() {
        let mut e = load_engine();
        let raw = include_str!("../../../../data/routes/research/ode_bridges.json");
        e.load_ode_bridges(raw).unwrap();
        let mut bad: Value = serde_json::from_str(raw).unwrap();
        bad["bridges"][0]["timepoints"][1] = json!(0);
        assert!(e.load_ode_bridges(&bad.to_string()).is_err());
        let r = e.run_json(r#"{"genes":{"NR3C1":8,"IL6":4,"GLP1R":2}}"#).unwrap();
        let tr = r["ode_trajectories"].as_array().unwrap();
        let nr: Vec<_> = tr.iter().filter(|x| x["gene"] == "NR3C1").collect();
        assert_eq!(nr.len(), 2);
        for x in nr {
            assert_eq!(x["clipped"], true);
            let i = if x["time_unit"] == "days" { 2 } else { 3 };
            assert_eq!(x["endpoint_time"], x["timepoints"][i]);
            assert_eq!(x["perturbed"], x["perturbed_trajectory"][i]);
        }
        assert!(tr.iter().any(|x| x["unit"] == "C" && x["delta_pct"].is_null()));
        assert!(tr.iter().any(|x| x["gene"] == "GLP1R" && x["endpoint_time"].is_null()));
    }

    #[test]
    fn fast_evaluate_readout_matches_full_run_bit_for_bit_across_all_12_readouts() {
        let mut e = load_engine();
        let raw = include_str!("../../../../data/routes/research/ode_bridges.json");
        e.load_ode_bridges(raw).unwrap();

        let readout_ids = [
            "muscle_anabolic_index_pct",
            "epidermal_renewal_rate_pct",
            "wound_closure_speed_pct",
            "fibrosis_risk_pct",
            "marrow_erythropoiesis_pct",
            "insulin_disposal_index_pct",
            "warburg_glycolysis_pct",
            "hepatic_lipogenesis_pct",
            "vascular_pressure_load_pct",
            "colonic_secretory_motility_risk",
            "butyrate_mmol_day",
            "barrier_integrity",
        ];
        let cases = [
            r#"{"subject":"female_ref"}"#,
            r#"{"subject":"male_ref","genes":{"GH1":4.0,"MSTN":0.2}}"#,
            r#"{"subject":"female_ref","signature":"ibs_d_bile_dysbiosis"}"#,
            r#"{"subject":"male_ref","signature":"sepsis_cytokine_storm","drugs":[{"id":"dexamethasone","dose_scale":1.5}]}"#,
            r#"{"subject":"female_ref","genes":{"EGFR":4.0,"MTOR":0.25},"drugs":[{"id":"metformin","dose_scale":1.0}]}"#,
            r#"{"subject":"male_ref","genes":{"MUC2":0.2},"diet_fiber_g_day":7.5,"microbiome_preset":"antibiotic_day4"}"#,
        ];

        let mut scratch = FastPropScratch::new(e.gene_names.len());
        let mut micro_cache: HashMap<MicroCacheKey, MicrobiomeState> = HashMap::new();
        for case_json in cases {
            let req: RunRequest = serde_json::from_str(case_json).unwrap();
            let full = e.run_single(&req).unwrap();
            let full_pmids: BTreeSet<String> = full["provenance"]["pmids"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_str().unwrap().to_owned())
                .collect();
            for rid in readout_ids {
                let kind = ReadoutKind::parse(rid).unwrap();
                let mut bits = vec![0_u64; e.pmid_pool.word_count()];
                let fast_val = e
                    .evaluate_readout_fast(&req, kind, &mut scratch, &mut bits, &mut micro_cache)
                    .unwrap();
                let full_val = ResearchEngine::extract_readout(&full, rid);
                assert_eq!(
                    fast_val.to_bits(),
                    full_val.to_bits(),
                    "bit mismatch on {case_json} readout {rid}: fast={fast_val} full={full_val}"
                );
                let fast_pmids = e.pmid_pool.to_btreeset(&bits);
                assert_eq!(
                    fast_pmids, full_pmids,
                    "PMID mismatch on {case_json} readout {rid}"
                );
            }
            assert_eq!(
                e.run_json_string(case_json).unwrap(),
                serde_json::to_string(&full).unwrap(),
                "run_json_string byte mismatch on {case_json}"
            );
        }
        let both_req = r#"{"subject":"both","signature":"sepsis_cytokine_storm","drugs":[{"id":"dexamethasone","dose_scale":1.0}]}"#;
        assert_eq!(
            e.run_json_string(both_req).unwrap(),
            serde_json::to_string(&e.run_json(both_req).unwrap()).unwrap(),
            "run_json_string byte mismatch on subject=both"
        );
    }

    #[test]
    fn neutral_epo_accepts_upstream_input_while_neighbouring_folds_pin_both_paths() {
        let e = load_engine();
        let mut scratch = FastPropScratch::new(e.gene_names.len());
        let mut cache = HashMap::new();
        let epo = e.gene_index["EPO"];
        for subject in ["female_ref", "male_ref"] {
            let base = json!({"subject": subject, "signature": "kras_tp53_adenocarcinoma"});
            let unpinned = e.run_json(&base.to_string()).unwrap();
            for fold in [0.999, 1.0, 1.001] {
                let mut input = base.clone();
                input["genes"] = json!({"EPO": fold});
                let req: RunRequest = serde_json::from_value(input).unwrap();
                let full = e.run_single(&req).unwrap();
                let gene = full["propagated_genes"].as_array().unwrap().iter()
                    .find(|g| g["symbol"] == "EPO").unwrap();
                if fold == 1.0 {
                    assert_eq!(full["homeostasis_delta"], unpinned["homeostasis_delta"]);
                    assert_eq!(full["organ_impacts"], unpinned["organ_impacts"]);
                    assert_eq!(gene["hops"], 1);
                    assert!(gene["fold"].as_f64().unwrap() > 1.0);
                } else {
                    assert_eq!(gene["hops"], 0);
                    assert_eq!(gene["fold"], fold);
                }
                let mut bits = vec![0; e.pmid_pool.word_count()];
                let fast = e.evaluate_readout_fast(
                    &req, ReadoutKind::MarrowErythropoiesisPct, &mut scratch, &mut bits, &mut cache,
                ).unwrap();
                assert_eq!(scratch.is_seed[epo], fold != 1.0);
                assert_eq!(fast, ResearchEngine::extract_readout(&full, "marrow_erythropoiesis_pct"));
            }
        }
    }

    #[test]
    fn organ_impact_blend_is_continuous_across_threshold() {
        let e = load_engine();
        // Verify C^1 smoothstep blend eliminates the ~35 pt cliff at |marrow_epo| == 1.0:
        // sweep HAMP strictly above the 0.05 seed threshold (l2 in [0.06, 0.40]) inside
        // kras_tp53_adenocarcinoma so marrow_epo moves smoothly across +1.0 -> 0 -> -1.0.
        let mut prev: Option<(f64, f64)> = None;
        let mut crossed_one = false;
        for step in 0..=34 {
            let l2 = 0.06 + (step as f64) * 0.01;
            let hamp_fold = 2.0_f64.powf(l2);
            let req = format!(
                r#"{{"subject":"male_ref","signature":"kras_tp53_adenocarcinoma","genes":{{"HAMP":{hamp_fold:.6}}}}}"#
            );
            let out = e.run_json(&req).unwrap();
            let me = out["homeostasis_delta"]["marrow_erythropoiesis_pct"]
                .as_f64()
                .unwrap();
            let marrow = out["organ_impacts"]
                .as_array()
                .unwrap()
                .iter()
                .find(|o| o["organ_id"] == "bone_marrow")
                .map(|o| o["delta_pct"].as_f64().unwrap())
                .unwrap_or(0.0);
            if let Some((p_me, p_bm)) = prev {
                if (p_me.abs() <= 1.0 && me.abs() > 1.0) || (p_me.abs() > 1.0 && me.abs() <= 1.0) {
                    crossed_one = true;
                }
                let jump = (marrow - p_bm).abs();
                assert!(
                    jump < 2.5,
                    "discontinuous bone_marrow jump {jump:.2} pts (marrow_epo {p_me:.2}->{me:.2}, bm {p_bm:.2}->{marrow:.2})"
                );
            }
            prev = Some((me, marrow));
        }
        assert!(crossed_one, "sweep must cross |marrow_epo| == 1.0");
    }

    #[test]
    fn smooth_axis_blend_unit_continuity_and_boundary_exactness() {
        for &score in &[-80.0_f64, 0.0, 80.0] {
            // Exact identity inside basal noise |val| <= 0.5
            for &v in &[-0.5, -0.2, 0.0, 0.2, 0.5] {
                let (b, sk, vc) = smooth_axis_blend(score, v);
                assert_eq!(b, score);
                assert_eq!(sk, 1.0);
                assert_eq!(vc, 0.0);
            }
            // Exact 0.55*score + 0.65*val regime for |val| >= 4.0
            for &v in &[-10.0, -4.0, 4.0, 10.0] {
                let (b, sk, vc) = smooth_axis_blend(score, v);
                assert!((b - (0.55 * score + 0.65 * v)).abs() < 1e-12);
                assert!((sk - 0.55).abs() < 1e-12);
                assert!((vc - 0.65).abs() < 1e-12);
            }
            // Fine 0.01 sweep over [-5, 5]: strictly C^1 Lipschitz continuous
            let mut prev = smooth_axis_blend(score, -5.0).0;
            for step in -499..=500 {
                let v = (step as f64) * 0.01;
                let cur = smooth_axis_blend(score, v).0;
                assert!(
                    (cur - prev).abs() < 0.20,
                    "blend step too steep at score={score}, v={v:.2}: {prev:.4}->{cur:.4}"
                );
                prev = cur;
            }
        }
    }
}
