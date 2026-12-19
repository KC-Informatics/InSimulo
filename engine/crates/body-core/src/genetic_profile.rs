//! C1 · Inherited Genetic Profile, CPIC Translation & Paired PGx Contrast (`genetic_profile.rs`).
//!
//! Implements WAVE_BC_IMPLEMENTATION_SPEC.md Section 4 C1 & Table 3:
//! - Strictly separates four namespaces:
//!   1. `inherited_calls` (germline genotype calls — sole owner of inherited PGx translation)
//!   2. `somatic_changes` (acquired tumour mutations — NEVER rewrites inherited genotype)
//!   3. `experimental_expression_folds` (research sliders — NEVER rewrites inherited genotype or direct scale)
//!   4. `drug_modified_activities` (temporary co-medication phenoconversion while drug is present)
//! - PharmCAT 3.4.0 CPIC functional translations, retaining the CPIC 2022 CYP2C19 subset with
//!   distinct `RM` (`*1/*17`) vs `UM` (`*17/*17`) display/export codes sharing `response_bucket = "RM_UM_shared"`,
//!   normalised case/whitespace/allele order, raw `EM` alias preserved & normalised to `NM`, and strict
//!   fail-closed unresolved handling (never translating unknown/no-call/unphased/contradictory/low-confidence
//!   to Normal!).
//! - The CPIC warfarin guideline (Johnson et al. PMID 28198005) supplies the gene context.
//!   CYP2C9 and VKORC1 scales, and the CYP2C19 activation scales, are illustrative simulation
//!   coefficients. No legacy scale is a measured probability or clinical dosing recommendation.
//! - The extended profiles include per-effect evidence. Their citations describe associations,
//!   except where an effect explicitly names a cohort comparison or an activity-scoring rule.
//! - 2x2 controlled paired virtual-twin contrast (G0=`*1/*1`, G1=`*1/*2`, M0=absent, M1=omeprazole on
//!   clopidogrel) wired straight through the single-owner `pk_barrier` / `living_body` route!

pub mod g3;

use crate::living_body;
use crate::pk_barrier::PharmacogenomicsInput;
use crate::research::ResearchEngine;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::BTreeMap;

pub const GENETIC_PROFILE_PMIDS: &[&str] = &[
    "35034351", // Lee et al. 2022 Clin Pharmacol Ther (CPIC CYP2C19-clopidogrel update)
    "19106084", // Mega et al. 2009 NEJM (clopidogrel CYP2C19 carrier -32.4% active metabolite)
    "28198005", // Johnson et al. 2017 Clin Pharmacol Ther (CPIC warfarin CYP2C9/VKORC1)
    "18206732", // Gilard et al. 2008 JACC (OCLA omeprazole-clopidogrel interaction)
    // Panel 1: Additional PGx (CYP2D6, SLCO1B1, TPMT, NUDT15, DPYD)
    "33387367", // Crews et al. 2021 Clin Pharmacol Ther (CPIC CYP2D6 opioids)
    "29385237", // Goetz et al. 2018 Clin Pharmacol Ther (CPIC CYP2D6 tamoxifen)
    "38951961", // Duarte et al. 2024 Clin Pharmacol Ther (CPIC CYP2D6 beta-blockers)
    "35152405", // Cooper-DeHoff et al. 2022 Clin Pharmacol Ther (CPIC SLCO1B1/ABCG2/CYP2C9 statins)
    "18650507", // SEARCH Collaborative Group 2008 NEJM (SLCO1B1 statin myopathy)
    "30447069", // Relling et al. 2019 Clin Pharmacol Ther (CPIC TPMT/NUDT15 thiopurines)
    "29152729", // Amstutz et al. 2018 Clin Pharmacol Ther (CPIC DPYD fluoropyrimidines)
    // Panel 2: Drug Transporters (ABCB1, ABCG2)
    "10716719", // Hoffmeyer et al. 2000 PNAS (MDR1/ABCB1 functional polymorphism)
    "19474787", // Keskitalo et al. 2009 Clin Pharmacol Ther (ABCG2 c.421C>A statin PK)
    // Panel 3: Inherited Cardiomyopathy (MYH7, MYBPC3, TTN)
    "1975517",  // Geisterfer-Lowrance et al. 1990 Cell (MYH7 familial HCM)
    "7493025",  // Watkins et al. 1995 Nat Genet (MYBPC3 familial HCM)
    "30297972", // Ho et al. 2018 Circulation (SHaRe sarcomeric HCM outcomes)
    "22335739", // Herman et al. 2012 NEJM (TTN truncating variants in DCM)
    "25589632", // Roberts et al. 2015 Sci Transl Med (TTNtv cardiac effects)
    // Panel 4: Cardiac Electrophysiology / Channelopathies (KCNQ1, KCNH2, SCN5A)
    "8528244",  // Wang et al. 1996 Nat Genet (KCNQ1 LQT1)
    "7889573",  // Curran et al. 1995 Cell (KCNH2/HERG LQT2)
    "7889574",  // Wang et al. 1995 Cell (SCN5A LQT3)
    "9521325",  // Chen et al. 1998 Nature (SCN5A Brugada / IVF)
    "12736279", // Priori et al. 2003 NEJM (LQTS genotype risk stratification)
    // Panel 5: Inherited Kidney Disease (PKD1, PKD2, APOL1)
    "23431072", // Cornec-Le Gall et al. 2013 JASN (PKD1 truncating vs non-truncating ADPKD)
    "24904092", // Irazabal et al. 2015 JASN (ADPKD imaging TKV classification)
    "20647424", // Genovese et al. 2010 Science (APOL1 G1/G2 kidney disease)
    "24206458", // Parsa et al. 2013 NEJM (APOL1 CKD progression)
    // Panel 6: Hereditary Cancer Predisposition (BRCA1, BRCA2, MLH1, MSH2, APC)
    "28632866", // Kuchenbaecker et al. 2017 JAMA (BRCA1/2 cumulative breast/ovarian cancer risk)
    "28578601", // Robson et al. 2017 NEJM (OlympiAD olaparib in germline BRCA)
    "31337882", // Dominguez-Valentin et al. 2020 Genet Med (PLSD Lynch MLH1/MSH2 cancer risks)
    "1651562",  // Kinzler et al. 1991 Science (APC / FAP locus)
    "19822006", // Half et al. 2009 Orphanet J Rare Dis (FAP clinical review)
    // Panel 7: Inherited Blood & Bone Disorders (HBB, F5, F8, F9, COL1A1, COL1A2, LRP5)
    "28423290", // Piel et al. 2017 NEJM (Sickle Cell Disease)
    "28774421", // Taher et al. 2018 Lancet (Beta-thalassaemia)
    "8164741",  // Bertina et al. 1994 Nature (Factor V Leiden APC resistance)
    "7877648",  // Ridker et al. 1995 NEJM (Factor V Leiden VTE risk)
    "11307831", // White et al. 2001 Thromb Haemost (Hemophilia A/B factor severity definitions)
    "32744769", // Srivastava et al. 2020 Haemophilia (WFH Guidelines 3rd ed)
    "28820180", // Marini et al. 2017 Nat Rev Dis Primers (COL1A1/COL1A2 osteogenesis imperfecta)
    "12015390", // Boyden et al. 2002 NEJM (LRP5 gain-of-function high bone mass)
    "11719191", // Gong et al. 2001 Cell (LRP5 loss-of-function OPPG)
];

// The original profile and clopidogrel schemas carry only the first four references.
const LEGACY_PMIDS: &[&str] = &["35034351", "19106084", "28198005", "18206732"];

pub const CYP2C19_MAPPING_VERSION: &str = "CPIC_2022_CYP2C19_v1_subset_1_2_3_17";
pub const WARFARIN_MAPPING_VERSION: &str = "CPIC_2017_CYP2C9_VKORC1_v1";
pub const EXTENDED_PANEL_MAPPING_VERSION: &str = "KC_INHERITED_PANELS_v3_CYP2D6_CPIC_2024";
pub const PK_MODEL_VERSION: &str = "kc_pk_barrier_v1";

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum CallStatus {
    Called,
    Unknown,
    NoCall,
    Ambiguous,
    Conflicting,
    Unsupported,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum PhaseStatus {
    Phased,
    ExplicitlyResolvedDiplotype,
    Unphased,
    Unknown,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum QualityStatus {
    Pass,
    LowConfidence,
    Fail,
    Unknown,
}

impl Default for QualityStatus {
    fn default() -> Self {
        QualityStatus::Unknown
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct GeneticCall {
    pub person_id: String,
    pub profile_version: String,
    pub gene: String,
    #[serde(default = "default_species")]
    pub species: String,
    #[serde(default)]
    pub assembly: Option<String>,
    #[serde(default)]
    pub reference_or_star_allele_version: Option<String>,
    #[serde(default)]
    pub raw_call: Option<String>,
    #[serde(default)]
    pub alleles: Vec<String>,
    #[serde(default)]
    pub copy_number: Option<u8>,
    /// Independent laboratory observation for F8/F9. Never inferred from zygosity.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub measured_factor_activity_pct: Option<f64>,
    pub phase: PhaseStatus,
    pub method: String,
    #[serde(default = "default_confidence")]
    pub confidence: f64,
    #[serde(default)]
    pub quality_status: QualityStatus,
    pub source: String,
    #[serde(default)]
    pub observed_at_us: i64,
    #[serde(default)]
    pub known_at_us: i64,
    pub call_status: CallStatus,
    /// Optional explicit supplied phenotype (e.g. legacy `"EM"` or `"IM"` — never back-infers diplotype!).
    #[serde(default)]
    pub supplied_phenotype: Option<String>,
    /// Required for VKORC1 SNP calls (e.g. `rs9923231` / `-1639G>A` + `strand_confirmed: true`).
    #[serde(default)]
    pub locus_id: Option<String>,
    #[serde(default)]
    pub strand_confirmed: Option<bool>,
}

fn default_species() -> String {
    "human".into()
}
fn default_confidence() -> f64 {
    0.0
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
#[serde(deny_unknown_fields)]
pub struct GeneticProfile {
    pub person_id: String,
    pub subject: String,
    #[serde(default)]
    pub profile_version: String,
    /// Namespace 1: Inherited germline calls (sole owner of inherited PGx translation).
    #[serde(default)]
    pub inherited_calls: Vec<GeneticCall>,
    /// Namespace 2: Acquired somatic tumour mutations (strictly isolated from inherited calls!).
    #[serde(default)]
    pub somatic_changes: BTreeMap<String, String>,
    /// Namespace 3: Experimental expression folds from research sliders (strictly isolated!).
    #[serde(default)]
    pub experimental_expression_folds: BTreeMap<String, f64>,
    /// Namespace 4: Transient drug-modified activity / phenoconversion labels (only while drug active!).
    #[serde(default)]
    pub drug_modified_activities: BTreeMap<String, f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ResolvedGeneTranslation {
    pub gene: String,
    pub original_call: Option<String>,
    pub canonical_diplotype: Option<String>,
    pub phenotype: Option<String>,
    pub classification_source: String,
    pub mapping_version: String,
    pub response_bucket: Option<String>,
    pub scale: Option<f64>,
    pub model_version: String,
    pub resolved: bool,
    pub ambiguity_reason: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub panel: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub evidence_tier: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub clinical_effects: Option<Value>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pmids: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ResolvedProfile {
    pub person_id: String,
    pub subject: String,
    pub genes: BTreeMap<String, ResolvedGeneTranslation>,
    /// Preserved strictly unchanged from input — proving somatic/expression edits never touch inherited!
    pub somatic_changes: BTreeMap<String, String>,
    pub experimental_expression_folds: BTreeMap<String, f64>,
    pub drug_modified_activities: BTreeMap<String, f64>,
}

fn norm_star_allele(raw: &str) -> Result<u32, String> {
    let s = raw.trim().to_ascii_uppercase();
    let stripped = s.strip_prefix('*').ok_or_else(|| format!("invalid star allele '{raw}'"))?;
    if !stripped.bytes().all(|c| c.is_ascii_digit()) || stripped.starts_with('0') {
        return Err("invalid star allele encoding".into());
    }
    let num: u32 = stripped
        .parse()
        .map_err(|_| format!("non-numeric star allele '{raw}'"))?;
    Ok(num)
}

fn parse_diplotype_alleles(call: &GeneticCall) -> Result<(u32, u32), String> {
    let parse = |a: &str, b: &str| -> Result<_, String> {
        let (x, y) = (norm_star_allele(a)?, norm_star_allele(b)?);
        Ok((x.min(y), x.max(y)))
    };
    let encoded = match call.alleles.as_slice() {
        [] => None,
        [a, b] => Some(parse(a, b)?),
        _ => return Err("unsupported allele count".into()),
    };
    if let Some(raw) = &call.raw_call {
        let (a, b) = raw.split_once('/').ok_or("expected two star alleles")?;
        let pair = parse(a, b)?;
        if encoded.is_some_and(|other| other != pair) {
            return Err("contradictory raw and allele encodings".into());
        }
        return Ok(pair);
    }
    if let Some(pair) = encoded {
        return Ok(pair);
    }
    Err("missing two-allele diplotype".into())
}

#[path = "pharmcat_v340.rs"]
mod pharmcat;
mod adult;

/// Resolve functional classes only after the laboratory quality and phase gates.
/// Likely/possible and indeterminate are intentionally not collapsed to a phenotype.
fn c19_phenotype(a: &str, b: &str) -> Option<&'static str> {
    use pharmcat::Function::*;
    match (
        pharmcat::function("CYP2C19", a)?,
        pharmcat::function("CYP2C19", b)?,
    ) {
        (Reduced, _) | (_, Reduced) => None,
        (Normal, Normal) => Some("NM"),
        (Increased, Increased) => Some("UM"),
        (Null, Null) => Some("PM"),
        (Null, _) | (_, Null) => Some("IM"),
        (Normal, Increased) | (Increased, Normal) => Some("RM"),
        _ => None,
    }
}

pub fn translate_cyp2c19_diplotype(a: u32, b: u32) -> Option<(&'static str, &'static str, f64)> {
    match c19_phenotype(&format!("*{a}"), &format!("*{b}"))? {
        "NM" => Some(("NM", "NM", 1.0)),
        "RM" => Some(("RM", "RM_UM_shared", 1.35)),
        "UM" => Some(("UM", "RM_UM_shared", 1.35)),
        "IM" => Some(("IM", "IM", 0.55)),
        "PM" => Some(("PM", "PM", 0.15)),
        _ => None,
    }
}

struct ReviewedPair {
    canonical: String,
    phenotype: &'static str,
    score: Option<f64>,
    lower_bound: bool,
}

fn reviewed_pair(gene: &str, raw: &str, cn: Option<u8>) -> Result<ReviewedPair, String> {
    use pharmcat::Function::*;
    let allele = |s: &str| {
        let name = match (gene, s.trim()) {
            ("DPYD", "*1" | "REF") => "Reference",
            ("DPYD", "*2A" | "c.1905+1G>A") => "c.1905+1G>A (*2A)",
            ("DPYD", "*13" | "c.1679T>G") => "c.1679T>G (*13)",
            ("DPYD", "HapB3" | "HAPB3") => "c.1129-5923C>G, c.1236G>A (HapB3)",
            (_, name) => name,
        };
        let f = match (gene, name) {
            // Exact triplication has an exact score, unlike the grouped >=3 entry.
            ("CYP2D6", "*1x3" | "*2x3") => Score(12),
            ("CYP2D6", "*4x3") => Score(0),
            // Historical NUDT15 *2 is distinct from *3, both no-function.
            ("NUDT15", "*2") => Null,
            _ => pharmcat::function(gene, name).ok_or("unknown_or_uncertain_allele")?,
        };
        let canonical = match name {
            "Reference" => "*1",
            "c.1905+1G>A (*2A)" => "*2A",
            "c.1679T>G (*13)" => "*13",
            "c.1129-5923C>G, c.1236G>A (HapB3)" => "HapB3",
            _ => name,
        };
        Ok::<_, String>((canonical.to_string(), f))
    };
    let (left, right) = raw.split_once('/').ok_or("expected_diplotype")?;
    let ((a, x), (b, y)) = (allele(left)?, allele(right)?);
    let mut names = [a, b];
    names.sort();
    let mut canonical = names.join("/");
    let mut score = None;
    let mut lower_bound = false;
    let phenotype = match (gene, x, y) {
        ("CYP2D6", Score(u) | AtLeast(u), Score(v) | AtLeast(v)) => {
            let mut q = u + v;
            lower_bound = matches!(x, AtLeast(_)) || matches!(y, AtLeast(_));
            if let Some(n) = cn {
                // Assay copy counts cannot disambiguate hybrids or open-ended multiplicity.
                if canonical.contains('+') || canonical.contains('≥') {
                    return Err("complex_cyp2d6_copy_number_requires_review".into());
                }
                let copies = |s: &str| match s {
                    "*5" => 0,
                    s if s.ends_with("x2") => 2,
                    s if s.ends_with("x3") => 3,
                    _ => 1,
                };
                if n != copies(&names[0]) + copies(&names[1]) {
                    if names[0] != names[1] || copies(&names[0]) != 1 || n < 3 {
                        return Err("ambiguous_or_inconsistent_cyp2d6_copy_number".into());
                    }
                    q = u * n;
                    canonical.push_str(&format!(" (CN={n})"));
                }
            }
            score = Some(f64::from(q) / 4.0);
            match q {
                0 => "PM",
                1..=4 => "IM",
                5..=9 => "NM",
                _ => "UM",
            }
        }
        ("DPYD" | "CYP2C9", Score(u), Score(v)) => {
            score = Some(f64::from(u + v) / 4.0);
            match u + v {
                0..=2 => "PM",
                4 | 6 => "IM",
                8 => "NM",
                _ => return Err("unsupported_score".into()),
            }
        }
        ("SLCO1B1", Increased, Increased) => "Increased Function",
        ("SLCO1B1", Null, Null) => "poor_function",
        ("SLCO1B1", Null, _) | ("SLCO1B1", _, Null) => "decreased_function",
        ("SLCO1B1", _, _) => "normal_function",
        ("TPMT" | "NUDT15", Null, Null) => "PM",
        ("NUDT15", Null, Reduced) | ("NUDT15", Reduced, Null) => "PM",
        ("TPMT" | "NUDT15", Normal, Null)
        | ("TPMT" | "NUDT15", Null, Normal)
        | ("TPMT" | "NUDT15", Reduced, Reduced) => "IM",
        ("TPMT" | "NUDT15", Normal, Normal | Reduced) | ("TPMT" | "NUDT15", Reduced, Normal) => {
            "NM"
        }
        _ => return Err("non_definitive_diplotype".into()),
    };
    Ok(ReviewedPair {
        canonical,
        phenotype,
        score,
        lower_bound,
    })
}

/// CYP2D6 intrinsic activity relative to two normal alleles. CPIC Table 1
/// (PMID 38951961) defines the score, not a metoprolol clearance ratio.
/// For *10 use the independently measured metoprolol CLint relative to
/// *1 (PMID 31228851) in place of its generic 0.25. Equal expression and
/// additivity are assumptions. No inference of *10 from IM or score alone.
pub(crate) fn metoprolol_scale(raw: &str, phenotype: &str) -> Result<f64, String> {
    let pair = reviewed_pair("CYP2D6", raw, None)?;
    let expected = if pair.phenotype == "NM" { "EM" } else { pair.phenotype };
    if pair.lower_bound || !expected.eq_ignore_ascii_case(phenotype.trim()) {
        return Err("CYP2D6 diplotype requires a matching phenotype and exact score".into());
    }
    let score = pair.score.ok_or("missing CYP2D6 activity score")?;
    let copies: u8 = pair.canonical.split('/').map(|allele| match allele {
        "*10" => 1,
        "*10x2" => 2,
        _ => 0,
    }).sum();
    let n = f64::from(copies);
    Ok((score - n * 0.25 + n * 0.0891) / 2.)
}

/// Identity is distinct from the functional bucket. Keep phased variants
/// even when multiple diplotypes have identical functional consequences.
fn normalized_pair(token: &str) -> String {
    let mut parts: Vec<_> = token.split('/').map(|s| match s {
        "C.1905+1G>A" => "*2A",
        "C.2846A>T" => "c.2846A>T",
        "HAPB3" => "HapB3",
        other => other,
    }).collect();
    parts.sort();
    parts.join("/")
}

fn cyp2d6_effects(activity_score: Option<f64>) -> Value {
    // Drug exposure is evaluated only by the paired PK solver.
    json!({"activity_score": activity_score})
}

fn gene_panel_meta(gene: &str) -> Option<(&'static str, &'static str, &'static [&'static str])> {
    match gene {
        "CYP2C19" => Some(("pgx_drug_metabolism", "cpic_guideline_context", &["35034351", "19106084", "18206732"])),
        "CYP2C9" | "VKORC1" => Some(("pgx_drug_metabolism", "cpic_guideline_context", &["28198005"])),
        "CYP2D6" => Some(("pgx_drug_metabolism", "cpic_guideline_context", &["33387367", "29385237", "38951961"])),
        "SLCO1B1" => Some(("pgx_drug_metabolism", "cpic_guideline_context", &["35152405", "18650507"])),
        "TPMT" | "NUDT15" => Some(("pgx_drug_metabolism", "cpic_guideline_context", &["30447069"])),
        "DPYD" => Some(("pgx_drug_metabolism", "cpic_guideline_context", &["29152729"])),
        "ABCB1" => Some(("drug_transporters", "clinical_association_moderate", &["10716719"])),
        "ABCG2" => Some(("drug_transporters", "cpic_guideline_context", &["35152405", "19474787"])),
        "MYH7" => Some(("inherited_cardiomyopathy", "published_monogenic_association", &["1975517", "30297972"])),
        "MYBPC3" => Some(("inherited_cardiomyopathy", "published_monogenic_association", &["7493025", "30297972"])),
        "TTN" => Some(("inherited_cardiomyopathy", "published_monogenic_association", &["22335739", "25589632"])),
        "KCNQ1" => Some(("cardiac_electrophysiology", "published_monogenic_association", &["8528244", "12736279"])),
        "KCNH2" => Some(("cardiac_electrophysiology", "published_monogenic_association", &["7889573", "12736279"])),
        "SCN5A" => Some(("cardiac_electrophysiology", "published_monogenic_association", &["7889574", "9521325", "12736279"])),
        "PKD1" | "PKD2" => Some(("inherited_kidney_disease", "published_monogenic_association", &["23431072", "24904092"])),
        "APOL1" => Some(("inherited_kidney_disease", "published_risk_association", &["20647424", "24206458"])),
        "BRCA1" | "BRCA2" => Some(("hereditary_cancer_predisposition", "published_monogenic_association", &["28632866", "28578601"])),
        "MLH1" | "MSH2" => Some(("hereditary_cancer_predisposition", "published_monogenic_association", &["31337882"])),
        "APC" => Some(("hereditary_cancer_predisposition", "published_monogenic_association", &["1651562", "19822006"])),
        "HBB" => Some(("inherited_blood_and_bone", "published_monogenic_association", &["28423290", "28774421"])),
        "F5" => Some(("inherited_blood_and_bone", "published_risk_association", &["8164741", "7877648"])),
        "F8" | "F9" => Some(("inherited_blood_and_bone", "published_monogenic_association", &["11307831", "32744769"])),
        "COL1A1" | "COL1A2" => Some(("inherited_blood_and_bone", "published_monogenic_association", &["28820180"])),
        "LRP5" => Some(("inherited_blood_and_bone", "published_monogenic_association", &["12015390", "11719191"])),
        _ => None,
    }
}

struct ExtendedTranslation {
    canonical: Option<String>,
    phenotype: String,
    bucket: String,
    scale: Option<f64>,
    effects: Value,
    source: &'static str,
}

fn translate_extended_gene(
    gene: &str,
    subject: &str,
    measured_factor: Option<f64>,
    raw_call: Option<&str>,
    supplied_phenotype: Option<&str>,
    copy_number: Option<u8>,
    phase: PhaseStatus,
) -> Result<ExtendedTranslation, String> {
    let token_raw = raw_call
        .map(|s| s.trim().to_ascii_uppercase().replace(' ', ""))
        .filter(|s| !s.is_empty());
    let token_sup = supplied_phenotype
        .map(|s| s.trim().to_ascii_uppercase().replace(' ', ""))
        .filter(|s| !s.is_empty());
    let from_sup = token_raw.is_none() && token_sup.is_some();
    let tok = token_raw
        .as_deref()
        .or(token_sup.as_deref())
        .ok_or_else(|| format!("missing_call_or_phenotype_for_{gene}"))?;

    let mk = |canon: Option<String>, pheno: &str, bucket: &str, scale: f64, mut effects: Value, src: &'static str| {
        // PMID lists describe gene associations. Numeric model coefficients
        // default to illustrative unless this particular comparison is sourced.
        let mut evidence = BTreeMap::new();
        for (name, value) in effects.as_object().unwrap() {
            if !value.is_number() {
                continue;
            }
            let source = match (gene, name.as_str()) {
                ("CYP2D6", "activity_score") => json!({"tier":"guideline","pmid":"38951961","context":"CPIC Table 1"}),
                ("DPYD", "activity_score") => json!({"tier":"guideline","pmid":"29152729","context":"DPYD activity score"}),
                ("SLCO1B1", "statin_myopathy_odds_ratio") if !from_sup && pheno != "normal_function" =>
                    json!({"tier":"measured","pmid":"18650507","context": if pheno == "poor_function" {
                        "SEARCH simvastatin rs4149056 CC versus TT"} else {"SEARCH simvastatin per C allele"}}),
                ("ABCG2", "rosuvastatin_auc_fold") if !from_sup && pheno == "poor_function" =>
                    json!({"tier":"measured","pmid":"19474787","context":"c.421AA versus CC mean rosuvastatin AUC"}),
                ("PKD1" | "PKD2", "median_esrd_age_years_published") =>
                    json!({"tier":"measured","pmid":"23431072","context":"Genkyst genotype group median age at ESRD"}),
                ("APOL1", "fsgs_odds_ratio_published") =>
                    json!({"tier":"measured","pmid":"20647424","context":"African American FSGS case-control study, two risk alleles"}),
                ("BRCA1" | "BRCA2", "cumulative_breast_cancer_risk_age80_pct" | "cumulative_ovarian_cancer_risk_age80_pct") =>
                    json!({"tier":"measured","pmid":"28632866","context":"female carrier cohort, cumulative risk to age 80"}),
                ("F8" | "F9", "measured_factor_activity_pct" | "factor_viii_activity_pct" | "factor_ix_activity_pct") if measured_factor.is_some() =>
                    json!({"tier":"measured","context":"supplied assay"}),
                (_, "risk_allele_count" | "x_copy_number") => json!({"tier":"derived"}),
                _ => json!({"tier":"illustrative"}),
            };
            evidence.insert(name.clone(), source);
        }
        effects["effect_evidence"] = json!(evidence);
        effects["scale_evidence"] = json!("illustrative");
        // Distinguish individual sequence variants within a shared functional class.
        let variant = matches!(gene, "MYH7" | "MYBPC3" | "TTN" | "KCNQ1" | "KCNH2" |
            "SCN5A" | "PKD1" | "PKD2" | "COL1A1" | "COL1A2" | "LRP5");
        Ok(ExtendedTranslation {
            canonical: if !from_sup && tok.contains('/') && matches!(gene, "SLCO1B1" | "TPMT" | "NUDT15" | "DPYD" | "APOL1") {
                Some(normalized_pair(tok))
            } else if variant && !from_sup && pheno != "reference_normal" {
                Some(tok.to_owned())
            } else {
                canon
            },
            phenotype: pheno.into(),
            bucket: bucket.into(),
            scale: if matches!(gene,"F8" | "F9") && effects["activity_source"] == "unknown" {
                None
            } else { Some(scale) },
            effects,
            source: src,
        })
    };

    match gene {
        // ---- Panel 1: Additional PGx ----
        "CYP2D6" => {
            if from_sup {
                let (ph, scale) = match tok {
                    "PM" | "POOR_METABOLIZER" => ("PM", 0.0),
                    "IM" | "INTERMEDIATE_METABOLIZER" => ("IM", 0.50),
                    "NM" | "EM" | "NORMAL_METABOLIZER" => ("NM", 1.0),
                    "UM" | "ULTRARAPID_METABOLIZER" => ("UM", 2.0),
                    _ => return Err(format!("unsupported_supplied_cyp2d6_phenotype('{tok}')")),
                };
                return mk(None, ph, ph, scale, cyp2d6_effects(None), "supplied_phenotype");
            }
            if !matches!(phase, PhaseStatus::Phased | PhaseStatus::ExplicitlyResolvedDiplotype) {
                return Err("unphased_or_unknown_phase_cannot_reconstruct_cyp2d6_star_alleles".into());
            }
            Err("expected_reviewed_cyp2d6_diplotype".into())
        }
        "SLCO1B1" => {
            if from_sup && tok == "INCREASEDFUNCTION" {
                let mut result = mk(None,"Increased Function","increased",1.0,json!({}),"supplied_phenotype")?;
                result.scale = None; // No quantitative drug-specific estimate.
                return Ok(result);
            }
            let (ph, bucket, exp_mult, myop_or) = match tok {
                "TT" | "T/T" | "NORMAL" | "NORMAL_FUNCTION" =>
                    ("normal_function", "normal", 1.0, 1.0),
                "TC" | "CT" | "T/C" | "C/T"
                | "DECREASED" | "DECREASED_FUNCTION" | "INTERMEDIATE" =>
                    ("decreased_function", "decreased", 2.20, 4.5),
                "CC" | "C/C" | "POOR"
                | "POOR_FUNCTION" => ("poor_function", "poor", 3.21, 16.9),
                _ => return Err(format!("unsupported_slco1b1_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| match tok {
                    "TC" | "CT" => "CT".to_owned(),
                    _ => tok.to_owned(),
                }),
                ph,
                bucket,
                exp_mult,
                json!({
                    "simvastatin_acid_auc_fold": exp_mult,
                    "atorvastatin_auc_fold": (1.0 + 0.45 * (exp_mult - 1.0)),
                    "statin_myopathy_odds_ratio": myop_or,
                    "hepatic_oatp1b1_uptake_scale": (1.0 / exp_mult),
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_variant_cpic_v2" },
            )
        }
        "TPMT" => {
            let (ph, cl_scale) = match tok {
                "NM" | "NORMAL" | "NORMAL_METABOLIZER" => ("NM", 1.0),
                "IM" | "INTERMEDIATE" => ("IM", 0.50),
                "PM" | "POOR" => ("PM", 0.08),
                _ => return Err(format!("unsupported_tpmt_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| normalized_pair(tok)),
                ph,
                ph,
                cl_scale,
                json!({
                    "thiopurine_inactivation_scale": cl_scale,
                    "tgn_accumulation_fold": (1.0 / cl_scale).min(12.0),
                    "myelotoxicity_risk_tier": if ph == "PM" { "severe_life_threatening" } else if ph == "IM" { "elevated" } else { "baseline" },
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_diplotype_cpic_v2" },
            )
        }
        "NUDT15" => {
            let (ph, cl_scale) = match tok {
                "NM" | "NORMAL" | "NORMAL_METABOLIZER" => ("NM", 1.0),
                "IM" | "INTERMEDIATE" => ("IM", 0.45),
                "PM" | "POOR" => ("PM", 0.05),
                _ => return Err(format!("unsupported_nudt15_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| normalized_pair(tok)),
                ph,
                ph,
                cl_scale,
                json!({
                    "thioguanine_triphosphate_hydrolysis_scale": cl_scale,
                    "dna_tg_incorporation_fold": (1.0 / cl_scale).min(15.0),
                    "early_leukopenia_risk_tier": if ph == "PM" { "severe_life_threatening" } else if ph == "IM" { "elevated" } else { "baseline" },
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_diplotype_cpic_v2" },
            )
        }
        "DPYD" => {
            let (ph, as_val, cl_scale) = match tok {
                "NM" | "NORMAL" => ("NM", 2.0, 1.0),
                "IM_1.5" => {
                    ("IM", 1.5, 0.65)
                }
                "IM"
                | "INTERMEDIATE" => ("IM", 1.0, 0.50),
                "PM" | "POOR" => {
                    ("PM", 0.0, 0.10)
                }
                "PM_0.5" => ("PM", 0.5, 0.25),
                _ => return Err(format!("unsupported_dpyd_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| normalized_pair(tok)),
                ph,
                ph,
                cl_scale,
                json!({
                    "activity_score": if matches!(tok, "IM" | "INTERMEDIATE" | "PM" | "POOR") {
                        None
                    } else { Some(as_val) },
                    "fluoropyrimidine_clearance_scale": cl_scale,
                    "grade3_4_toxicity_risk": if ph == "PM" { "critical" } else if ph == "IM" { "high" } else { "baseline" },
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_diplotype_cpic_v2" },
            )
        }

        // ---- Panel 2: Drug Transporters ----
        "ABCB1" => {
            let (canon, ph, efflux) = match tok {
                "CC" | "C/C" | "REF" | "NORMAL" => ("c.3435CC", "normal_efflux", 1.0),
                "CT" | "TC" | "C/T" | "T/C" | "HET" | "INTERMEDIATE" => {
                    ("c.3435CT", "moderately_reduced_efflux", 0.85)
                }
                "TT" | "T/T" | "REDUCED_EFFLUX" => ("c.3435TT", "reduced_efflux", 0.68),
                _ => return Err(format!("unsupported_abcb1_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                efflux,
                json!({
                    "pgp_bbb_and_gut_efflux_scale": efflux,
                    "oral_pgp_substrate_bioavailability_fold": (1.0 / efflux),
                    "bbb_cns_penetration_fold": (1.0 + 0.55 * (1.0 - efflux)),
                    "note": "Moderate association strength (Hoffmeyer 2000 PMID 10716719); not a standalone CPIC Level A dosing gate.",
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_variant_v2" },
            )
        }
        "ABCG2" => {
            let (canon, ph, exp_mult, urate_eff) = match tok {
                "CC" | "C/C" | "*1/*1" | "NORMAL" | "NORMAL_FUNCTION" => {
                    ("c.421CC", "normal_function", 1.0, 1.0)
                }
                "CA" | "AC" | "C/A" | "A/C" | "DECREASED" | "DECREASED_FUNCTION" => {
                    ("c.421CA", "decreased_function", 1.22, 0.78)
                }
                "AA" | "A/A" | "POOR" | "POOR_FUNCTION" => {
                    ("c.421AA", "poor_function", 2.44, 0.55)
                }
                _ => return Err(format!("unsupported_abcg2_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                exp_mult,
                json!({
                    "rosuvastatin_auc_fold": exp_mult,
                    "bcrp_gut_efflux_scale": (1.0 / exp_mult),
                    "allopurinol_urate_lowering_efficacy_scale": urate_eff,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_variant_cpic_v2" },
            )
        }

        // ---- Panel 3: Inherited Cardiomyopathy ----
        "MYH7" => {
            let (canon, ph, wall_mult, ef_shift, scd_tier) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", 1.0, 0.0, "population_baseline")
                }
                "R403Q" | "R453C" | "R719W" | "PATHOGENIC" | "PATHOGENIC_MISSENSE"
                | "HET_PATHOGENIC" | "HCM" => {
                    ("MYH7_het_pathogenic", "sarcomeric_hcm_hypercontractile", 1.55, 6.0, "elevated_sarcomeric_hcm")
                }
                _ => return Err(format!("unsupported_myh7_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                scd_tier,
                wall_mult,
                json!({
                    "lv_septal_thickness_multiplier": wall_mult,
                    "baseline_lvef_shift_pct": ef_shift,
                    "sarcomeric_atpase_hypercontractility": wall_mult > 1.0,
                    "sudden_cardiac_death_risk_tier": scd_tier,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }
        "MYBPC3" => {
            let (canon, ph, wall_mult, relax_scale, scd_tier) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", 1.0, 1.0, "population_baseline")
                }
                "TRUNCATING" | "HET_TRUNCATING" | "PATHOGENIC" | "HCM" => {
                    ("MYBPC3_het_truncating", "sarcomeric_hcm_haploinsufficiency", 1.45, 0.78, "elevated_sarcomeric_hcm")
                }
                _ => return Err(format!("unsupported_mybpc3_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                scd_tier,
                wall_mult,
                json!({
                    "lv_wall_thickness_multiplier": wall_mult,
                    "diastolic_relaxation_scale": relax_scale,
                    "sudden_cardiac_death_risk_tier": scd_tier,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }
        "TTN" => {
            let (canon, ph, reserve, lvef_shift, lvedd_mult) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", 1.0, 0.0, 1.0)
                }
                "TTNTV" | "TTNTV_A_BAND" | "TRUNCATING" | "HET_TRUNCATING" | "PATHOGENIC"
                | "DCM" => ("TTN_A_band_truncating", "dilated_cardiomyopathy_risk", 0.72, -16.0, 1.18),
                _ => return Err(format!("unsupported_ttn_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                reserve,
                json!({
                    "contractile_reserve_scale": reserve,
                    "baseline_lvef_shift_pct": lvef_shift,
                    "lv_end_diastolic_diameter_multiplier": lvedd_mult,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }

        // ---- Panel 4: Cardiac Electrophysiology (Channelopathies) ----
        "KCNQ1" => {
            let (canon, ph, iks, dqtc, ex_trig) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", 1.0, 0.0, 1.0)
                }
                "LQT1" | "LQT1_LOF" | "HET_LOF" | "PATHOGENIC" => {
                    ("KCNQ1_het_LoF", "lqt1_iks_loss_of_function", 0.45, 48.0, 1.85)
                }
                _ => return Err(format!("unsupported_kcnq1_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                iks,
                json!({
                    "i_ks_conductance_scale": iks,
                    "baseline_qtc_delta_ms": dqtc,
                    "adrenergic_exercise_arrhythmia_sensitivity": ex_trig,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }
        "KCNH2" => {
            let (canon, ph, ikr, dqtc, tdp_mult) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", 1.0, 0.0, 1.0)
                }
                "LQT2" | "LQT2_LOF" | "HET_LOF" | "PATHOGENIC" => {
                    ("KCNH2_het_LoF", "lqt2_ikr_herg_loss_of_function", 0.42, 55.0, 2.40)
                }
                _ => return Err(format!("unsupported_kcnh2_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                ikr,
                json!({
                    "i_kr_herg_conductance_scale": ikr,
                    "baseline_qtc_delta_ms": dqtc,
                    "drug_induced_tdp_sensitivity_multiplier": tdp_mult,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }
        "SCN5A" => {
            let (canon, ph, ina_peak, late_ina, dqtc, brugada) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", 1.0, 1.0, 0.0, false)
                }
                "LQT3" | "LQT3_GOF" | "GAIN_OF_FUNCTION" | "GOF" => {
                    ("SCN5A_GoF_LQT3", "lqt3_late_ina_gain_of_function", 1.0, 3.2, 62.0, false)
                }
                "BRUGADA" | "BRUGADA_LOF" | "LOSS_OF_FUNCTION" | "LOF" => {
                    ("SCN5A_LoF_Brugada", "brugada_peak_ina_loss_of_function", 0.50, 0.75, 0.0, true)
                }
                _ => return Err(format!("unsupported_scn5a_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                ina_peak,
                json!({
                    "peak_i_na_conductance_scale": ina_peak,
                    "late_i_na_persistence_fold": late_ina,
                    "baseline_qtc_delta_ms": dqtc,
                    "brugada_fever_and_na_blocker_risk": brugada,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }

        // ---- Panel 5: Inherited Kidney Disease ----
        "PKD1" => {
            let (canon, ph, egfr_slope, tkv_pct_yr, esrd_age) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", -0.8, 0.0, Value::Null)
                }
                "NON_TRUNCATING" | "HET_MISSENSE" | "MISSENSE" => {
                    ("PKD1_non_truncating", "adpkd_pkd1_non_truncating", -2.6, 4.2, json!(67.9))
                }
                "TRUNCATING" | "HET_TRUNCATING" => {
                    ("PKD1_truncating", "adpkd_pkd1_truncating", -4.5, 6.8, json!(55.6))
                }
                _ => return Err(format!("unsupported_pkd1_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                (egfr_slope / -0.8_f64).abs(),
                json!({
                    "egfr_decline_ml_min_173m2_per_year": egfr_slope,
                    "total_kidney_volume_growth_pct_per_year": tkv_pct_yr,
                    "median_esrd_age_years_published": esrd_age,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }
        "PKD2" => {
            let (canon, ph, egfr_slope, tkv_pct_yr, esrd_age) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", -0.8, 0.0, Value::Null)
                }
                "PATHOGENIC" | "TRUNCATING" | "HET_TRUNCATING" | "ADPKD" => {
                    ("PKD2_pathogenic", "adpkd_pkd2_milder", -1.9, 3.1, json!(79.7))
                }
                _ => return Err(format!("unsupported_pkd2_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                (egfr_slope / -0.8_f64).abs(),
                json!({
                    "egfr_decline_ml_min_173m2_per_year": egfr_slope,
                    "total_kidney_volume_growth_pct_per_year": tkv_pct_yr,
                    "median_esrd_age_years_published": esrd_age,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }
        "APOL1" => {
            let (canon, ph, risk_alleles, ckd_mult, fsgs_or) = match tok {
                "G0/G0" | "REF" | "NORMAL" | "LOW_RISK" => ("G0/G0", "low_risk_0_alleles", 0u8, 1.0, 1.0),
                "G0/G1" | "G1/G0" | "G0/G2" | "G2/G0" | "CARRIER_1_ALLELE" => {
                    ("G0/G1_or_G2", "recessive_carrier_1_allele", 1u8, 1.05, 1.2)
                }
                "G1/G1" | "G1/G2" | "G2/G1" | "G2/G2" | "HIGH_RISK" => {
                    ("APOL1_high_risk_2_alleles", "high_risk_podocytopathy_ckd", 2u8, 2.20, 10.5)
                }
                _ => return Err(format!("unsupported_apol1_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                ckd_mult,
                json!({
                    "risk_allele_count": risk_alleles,
                    "ckd_egfr_decline_multiplier": ckd_mult,
                    "fsgs_odds_ratio_published": (risk_alleles == 2).then_some(fsgs_or),
                    "podocyte_injury_susceptibility": risk_alleles == 2,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_variant_v2" },
            )
        }

        // ---- Panel 6: Hereditary Cancer Predisposition ----
        "BRCA1" | "BRCA2" | "MLH1" | "MSH2" => {
            let brca = matches!(gene, "BRCA1" | "BRCA2");
            let affected = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => false,
                "PATHOGENIC" | "HET_LOF" | "LOF" => true,
                "LYNCH" if !brca && from_sup => true,
                _ => return Err(format!("unsupported_{gene}_call('{tok}')")),
            };
            let ph = match (affected, brca) {
                (false, _) => "reference_normal",
                (true, true) => "hereditary_hboc_predisposition",
                (true, false) => "lynch_syndrome_predisposition",
            };
            // No tumour assay or second hit is present in a germline call.
            let mut effects = json!({
                "inherited_predisposition": affected,
                "tumour_status": "unknown",
                "treatment_sensitivity": null,
            });
            if brca {
                let female_carrier = subject == "female_ref" && affected;
                let (breast, ovarian) = if gene == "BRCA1" { (72,44) } else { (69,17) };
                effects["cumulative_breast_cancer_risk_age80_pct"] = json!(female_carrier.then_some(breast));
                if subject == "female_ref" {
                    effects["cumulative_ovarian_cancer_risk_age80_pct"] = json!(female_carrier.then_some(ovarian));
                }
                if gene == "BRCA2" {
                    effects["pancreatic_risk_multiplier"] = Value::Null;
                    if subject == "male_ref" {
                        effects["prostate_risk_multiplier"] = Value::Null;
                    }
                }
            } else {
                // PLSD is age-, sex- and gene-specific. No pooled percentage.
                effects["colorectal_predisposition"] = json!(affected);
                if subject == "female_ref" {
                    effects["endometrial_predisposition"] = json!(affected);
                }
            }
            mk((!from_sup).then(|| tok.into()), ph, ph, 1.0, effects,
               if from_sup { "supplied_phenotype" } else { "inherited_predisposition" })
        }
        "APC" => {
            let (canon, ph, rr, polyps) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", 1.0, "baseline")
                }
                "ATTENUATED_FAP" | "AFAP" => ("APC_attenuated_FAP", "attenuated_fap", 12.0, "10_to_100_adenomas"),
                "CLASSIC_FAP" | "FAP" | "PATHOGENIC" | "HET_TRUNCATING" => {
                    ("APC_classic_FAP", "classic_fap_colorectal_polyposis", 25.0, "100_to_thousands_adenomas")
                }
                _ => return Err(format!("unsupported_apc_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                rr,
                json!({
                    "colorectal_cancer_hazard_multiplier": rr,
                    "colonic_polyp_burden_tier": polyps,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }

        // ---- Panel 7: Inherited Blood & Bone Disorders ----
        "HBB" => {
            let (canon, ph, hb_mult, hemolysis_mult, voc_risk) = match tok {
                "HBAA" | "AA" | "REF" | "NORMAL" => ("HbAA", "normal_haemoglobin", 1.0, 1.0, 0.0),
                "HBAS" | "AS" | "SICKLE_TRAIT" => ("HbAS", "sickle_cell_trait", 0.98, 1.05, 0.02),
                "HBSS" | "SS" | "SICKLE_CELL" | "SCD" => ("HbSS", "sickle_cell_disease", 0.58, 6.0, 0.85),
                "BETA_THAL_MINOR" | "THAL_MINOR" => ("beta_thal_minor", "beta_thalassaemia_minor", 0.86, 1.35, 0.0),
                "BETA_THAL_MAJOR" | "THAL_MAJOR" => ("beta_thal_major", "beta_thalassaemia_major", 0.45, 4.8, 0.0),
                _ => return Err(format!("unsupported_hbb_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                hb_mult,
                json!({
                    "baseline_haemoglobin_multiplier": hb_mult,
                    "hemolysis_turnover_multiplier": hemolysis_mult,
                    "vaso_occlusive_crisis_risk_01": voc_risk,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }
        "F5" => {
            let (canon, ph, vte_hr, apc_res) = match tok {
                "GG" | "G/G" | "REF" | "NORMAL" => ("c.1691GG", "normal_apc_sensitivity", 1.0, false),
                "GA" | "AG" | "G/A" | "A/G" | "R506Q_HET" | "HET_FVL" | "HETEROZYGOUS" => {
                    ("c.1691GA (R506Q het)", "factor_v_leiden_heterozygous", 4.5, true)
                }
                "AA" | "A/A" | "R506Q_HOM" | "HOM_FVL" | "HOMOZYGOUS" => {
                    ("c.1691AA (R506Q hom)", "factor_v_leiden_homozygous", 25.0, true)
                }
                _ => return Err(format!("unsupported_f5_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                vte_hr,
                json!({
                    "vte_hazard_multiplier": vte_hr,
                    "model_context": "Illustrative VTE hazard. Ridker measured relative risk in men, without this genotype-specific hazard calibration.",
                    "activated_protein_c_resistance": apc_res,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_variant_v2" },
            )
        }
        "F8" | "F9" => {
            let male = subject == "male_ref";
            let a = gene == "F8";
            // A supplied severity alone establishes neither zygosity nor a measured level.
            let (zygosity, phenotype, nominal) = match tok {
                "REF" | "NORMAL" | "WT" => ("reference",
                    if a { "normal_factor_viii" } else { "normal_factor_ix" }, Some(100.0)),
                "HEMIZYGOUS" | "HEMIZYGOUS_AFFECTED" if male =>
                    ("hemizygous", "hemizygous_affected", None),
                "CARRIER" | "HETEROZYGOUS" | "HETEROZYGOUS_CARRIER" if !male =>
                    ("heterozygous_carrier", "heterozygous_carrier", None),
                "HOMOZYGOUS" | "HOMOZYGOUS_AFFECTED" if !male =>
                    ("homozygous_affected", "homozygous_affected", None),
                _ => {
                    let suffix = if a { "_HAEMOPHILIA_A" } else { "_HAEMOPHILIA_B" };
                    let (ph, level) = match tok.strip_suffix(suffix).unwrap_or(tok) {
                        "MILD" => (if a { "mild_haemophilia_a" } else { "mild_haemophilia_b" }, 15.0),
                        "MODERATE" => (if a { "moderate_haemophilia_a" } else { "moderate_haemophilia_b" }, 3.0),
                        "SEVERE" => (if a { "severe_haemophilia_a" } else { "severe_haemophilia_b" }, 0.5),
                        _ => return Err(format!("unsupported_{gene}_call('{tok}')")),
                    };
                    (if male && copy_number == Some(1) { "hemizygous" } else { "unspecified" }, ph, Some(level))
                }
            };
            if let (Some(value), Some(level)) = (measured_factor, nominal) {
                if (level == 0.5 && value >= 1.0) || (level == 3.0 && !(1.0..=5.0).contains(&value))
                    || (level == 15.0 && !(value > 5.0 && value < 40.0)) {
                    return Err("factor_measurement_conflicts_with_severity".into());
                }
            }
            let activity = measured_factor.or(nominal);
            let mut effects = json!({
                "zygosity": zygosity, "x_copy_number": if male {1} else {2},
                "measured_factor_activity_pct": measured_factor,
                "activity_source": if measured_factor.is_some() {"supplied_measurement"}
                    else if nominal.is_some() {"illustrative"} else {"unknown"},
            });
            effects[if a {"factor_viii_activity_pct"} else {"factor_ix_activity_pct"}] = json!(activity);
            mk((!from_sup && zygosity != "unspecified").then(|| tok.into()),
               phenotype, phenotype, activity.unwrap_or_default()/100.0, effects,
               if from_sup || zygosity == "unspecified" {"supplied_phenotype"} else {"x_linked"})
        }
        "COL1A1" | "COL1A2" => {
            let (canon, ph, frac_thresh, frag_mult) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", 1.0, 1.0)
                }
                "OI_TYPE_1" | "OI_TYPE_1_HAPLOINSUFFICIENCY" | "HET_NULL" => {
                    ("het_null_OI_type1", "osteogenesis_imperfecta_type1", 0.55, 3.8)
                }
                "OI_TYPE_3_4" | "OI_TYPE_3_4_STRUCTURAL_GLY" | "GLY_SUBSTITUTION" | "PATHOGENIC" => {
                    ("gly_sub_OI_structural", "osteogenesis_imperfecta_structural", 0.32, 9.5)
                }
                _ => return Err(format!("unsupported_{}_call('{tok}')", gene.to_ascii_lowercase())),
            };
            mk(
                (!from_sup).then(|| format!("{gene}_{canon}")),
                ph,
                ph,
                frac_thresh,
                json!({
                    "cortical_fracture_threshold_multiplier": frac_thresh,
                    "bone_fragility_hazard_multiplier": frag_mult,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }
        "LRP5" => {
            let (canon, ph, bmd_z, frac_thresh) = match tok {
                "REF" | "REF/REF" | "WILD_TYPE" | "WT" | "NORMAL" => {
                    ("REF/REF", "reference_normal", 0.0, 1.0)
                }
                "HBM_GOF" | "G171V" | "GAIN_OF_FUNCTION" | "GOF" => {
                    ("LRP5_G171V_HBM", "high_bone_mass_wnt_gof", 4.5, 1.65)
                }
                "OPPG_LOF" | "LOSS_OF_FUNCTION" | "HOM_LOF" | "LOF" => {
                    ("LRP5_LoF_OPPG", "osteoporosis_pseudoglioma_lof", -4.0, 0.42)
                }
                _ => return Err(format!("unsupported_lrp5_call('{tok}')")),
            };
            mk(
                (!from_sup).then(|| canon.into()),
                ph,
                ph,
                frac_thresh,
                json!({
                    "bmd_z_score_shift": bmd_z,
                    "cortical_fracture_threshold_multiplier": frac_thresh,
                }),
                if from_sup { "supplied_phenotype" } else { "inherited_monogenic_v2" },
            )
        }
        _ => Err(format!("unsupported_gene('{gene}')")),
    }
}

/// Complete machine-readable catalog of all 31 functional inherited panel genes across 7 panels,
/// exposed cleanly in `ResearchEngine::catalog()` without altering the 350-gene expression graph.
pub fn inherited_panel_catalog() -> Value {
    let entry = |symbol: &str, panel: &str, in_graph: bool, inheritance: &str, variants: &[&str], mechanism: &str, tier: &str, pmids: &[&str]| {
        json!({
            "symbol": symbol,
            "panel": panel,
            "in_expression_graph": in_graph,
            "inheritance": inheritance,
            "supported_variants": variants,
            "mechanism": mechanism,
            "evidence_tier": tier,
            "evidence_scope": "gene association or translation only",
            "quantitative_default": "illustrative",
            "source_scope": "PMIDs establish gene context. Only named comparisons in effect_evidence carry quantitative provenance.",
            "pmids": pmids,
        })
    };
    json!({
        "schema": "kc_inherited_clinical_panels_v3",
        "diplotype_table": pharmcat::VERSION,
        "adult_extension":{"table_genes":adult::TABLES,"restricted_markers":adult::MARKERS,
            "scope":"Additional functional calls outside the legacy panel counts. HLA risk positives only."},
        "mapping_version": EXTENDED_PANEL_MAPPING_VERSION,
        "linked_corrections": {"28578601":"https://pubmed.ncbi.nlm.nih.gov/28792849/","31337882":"https://pubmed.ncbi.nlm.nih.gov/32690931/","32744769":"https://pubmed.ncbi.nlm.nih.gov/34110062/"},
        "panel_count": 7,
        "gene_count": 31,
        "graph_overlap_count": 21,
        "inherited_only_gene_count": 10,
        "genes": [
            // Panel 1: PGx Drug Metabolism (8 genes)
            entry("CYP2C19", "pgx_drug_metabolism", true, "codominant_pgx", &["*1", "*2", "*3", "*17"], "Clopidogrel prodrug activation & PPI metabolism", "cpic_guideline_context", &["35034351", "19106084", "18206732"]),
            entry("CYP2C9", "pgx_drug_metabolism", true, "codominant_pgx", &["NM", "IM", "PM"], "S-warfarin & NSAID hepatic clearance", "cpic_guideline_context", &["28198005"]),
            entry("VKORC1", "pgx_drug_metabolism", false, "codominant_pgx", &["rs9923231 GG", "GA", "AA"], "Vitamin K epoxide reductase warfarin target sensitivity", "cpic_guideline_context", &["28198005"]),
            entry("CYP2D6", "pgx_drug_metabolism", true, "codominant_cnv_pgx", &["*1", "*2", "*3", "*4", "*5", "*6", "*9", "*10", "*17", "*41", "*1x2", "*1x3"], "Codeine/tramadol/tamoxifen bioactivation & metoprolol clearance", "cpic_guideline_context", &["33387367", "29385237", "38951961"]),
            entry("SLCO1B1", "pgx_drug_metabolism", true, "codominant_pgx", &["*1/*1", "*1/*5", "*5/*5", "c.521T>C"], "Hepatic OATP1B1 statin uptake & myopathy exposure multiplier", "cpic_guideline_context", &["35152405", "18650507"]),
            entry("TPMT", "pgx_drug_metabolism", false, "codominant_pgx", &["*1/*1", "*1/*3A", "*3A/*3A"], "Thiopurine S-methylation clearance & myelotoxicity protection", "cpic_guideline_context", &["30447069"]),
            entry("NUDT15", "pgx_drug_metabolism", false, "codominant_pgx", &["*1/*1", "*1/*3", "*3/*3"], "Active thioguanine triphosphate hydrolysis & leukopenia protection", "cpic_guideline_context", &["30447069"]),
            entry("DPYD", "pgx_drug_metabolism", true, "codominant_pgx", &["*1/*1", "*1/*2A", "*1/c.2846A>T", "*2A/*2A"], "Dihydropyrimidine dehydrogenase 5-FU/capecitabine catabolism", "cpic_guideline_context", &["29152729"]),
            // Panel 2: Drug Transporters (2 genes)
            entry("ABCB1", "drug_transporters", true, "codominant_pgx", &["c.3435CC", "CT", "TT"], "P-glycoprotein BBB & intestinal efflux modulation", "clinical_association_moderate", &["10716719"]),
            entry("ABCG2", "drug_transporters", false, "codominant_pgx", &["c.421CC", "CA", "AA"], "BCRP intestinal efflux for rosuvastatin exposure & allopurinol response", "cpic_guideline_context", &["35152405", "19474787"]),
            // Panel 3: Inherited Cardiomyopathy (3 genes)
            entry("MYH7", "inherited_cardiomyopathy", true, "autosomal_dominant", &["REF", "R403Q", "pathogenic_missense"], "Beta-myosin heavy chain HCM sarcomeric hypercontractility & LV hypertrophy", "published_monogenic_association", &["1975517", "30297972"]),
            entry("MYBPC3", "inherited_cardiomyopathy", true, "autosomal_dominant", &["REF", "het_truncating"], "Myosin-binding protein C HCM haploinsufficiency & diastolic dysfunction", "published_monogenic_association", &["7493025", "30297972"]),
            entry("TTN", "inherited_cardiomyopathy", true, "autosomal_dominant", &["REF", "ttntv_a_band"], "A-band titin truncating variants causing dilated cardiomyopathy & reduced LVEF", "published_monogenic_association", &["22335739", "25589632"]),
            // Panel 4: Cardiac Electrophysiology (3 genes)
            entry("KCNQ1", "cardiac_electrophysiology", true, "autosomal_dominant", &["REF", "lqt1_lof"], "I_Ks potassium channel loss-of-function (LQT1 QTc prolongation)", "published_monogenic_association", &["8528244", "12736279"]),
            entry("KCNH2", "cardiac_electrophysiology", false, "autosomal_dominant", &["REF", "lqt2_lof"], "I_Kr hERG channel loss-of-function (LQT2 QTc & drug-induced TdP sensitivity)", "published_monogenic_association", &["7889573", "12736279"]),
            entry("SCN5A", "cardiac_electrophysiology", true, "autosomal_dominant", &["REF", "lqt3_gof", "brugada_lof"], "Nav1.5 sodium channel LQT3 gain-of-function vs Brugada loss-of-function", "published_monogenic_association", &["7889574", "9521325", "12736279"]),
            // Panel 5: Inherited Kidney Disease (3 genes)
            entry("PKD1", "inherited_kidney_disease", false, "autosomal_dominant", &["REF", "non_truncating", "truncating"], "Polycystin-1 ADPKD progressive eGFR decline & TKV expansion", "published_monogenic_association", &["23431072", "24904092"]),
            entry("PKD2", "inherited_kidney_disease", false, "autosomal_dominant", &["REF", "pathogenic"], "Polycystin-2 milder ADPKD eGFR slope & TKV trajectory", "published_monogenic_association", &["23431072", "24904092"]),
            entry("APOL1", "inherited_kidney_disease", false, "autosomal_recessive_risk", &["G0/G0", "G0/G1", "G1/G1", "G1/G2", "G2/G2"], "Two-risk-allele APOL1 podocytopathy / FSGS & CKD acceleration", "published_risk_association", &["20647424", "24206458"]),
            // Panel 6: Hereditary Cancer Predisposition (5 genes)
            entry("BRCA1", "hereditary_cancer_predisposition", true, "autosomal_dominant", &["REF", "pathogenic"], "Hereditary breast and ovarian cancer predisposition", "published_monogenic_association", &["28632866", "28578601"]),
            entry("BRCA2", "hereditary_cancer_predisposition", true, "autosomal_dominant", &["REF", "pathogenic"], "Hereditary cancer predisposition, stratified by applicable anatomy", "published_monogenic_association", &["28632866", "28578601"]),
            entry("MLH1", "hereditary_cancer_predisposition", true, "autosomal_dominant", &["REF", "pathogenic"], "Lynch syndrome predisposition", "published_monogenic_association", &["31337882"]),
            entry("MSH2", "hereditary_cancer_predisposition", true, "autosomal_dominant", &["REF", "pathogenic"], "Lynch syndrome predisposition", "published_monogenic_association", &["31337882"]),
            entry("APC", "hereditary_cancer_predisposition", true, "autosomal_dominant", &["REF", "attenuated_fap", "classic_fap"], "Familial adenomatous polyposis colonic adenoma & CRC risk", "published_monogenic_association", &["1651562", "19822006"]),
            // Panel 7: Inherited Blood & Bone Disorders (7 genes)
            entry("HBB", "inherited_blood_and_bone", false, "autosomal_recessive", &["HbAA", "HbAS", "HbSS", "beta_thal_minor", "beta_thal_major"], "Sickle cell disease hemolysis/VOC & beta-thalassaemia anaemia", "published_monogenic_association", &["28423290", "28774421"]),
            entry("F5", "inherited_blood_and_bone", true, "codominant_risk", &["GG", "R506Q_het", "R506Q_hom"], "Factor V Leiden APC resistance & VTE hazard multiplier", "published_risk_association", &["8164741", "7877648"]),
            entry("F8", "inherited_blood_and_bone", true, "x_linked_recessive", &["REF", "carrier", "hemizygous", "homozygous_affected", "mild", "moderate", "severe"], "Factor VIII deficiency (Hemophilia A) clotting activity & bleeding severity", "published_monogenic_association", &["11307831", "32744769"]),
            entry("F9", "inherited_blood_and_bone", true, "x_linked_recessive", &["REF", "carrier", "hemizygous", "homozygous_affected", "mild", "moderate", "severe"], "Factor IX deficiency (Hemophilia B) clotting activity & bleeding severity", "published_monogenic_association", &["11307831", "32744769"]),
            entry("COL1A1", "inherited_blood_and_bone", true, "autosomal_dominant", &["REF", "oi_type_1", "oi_type_3_4"], "Type I procollagen alpha-1 osteogenesis imperfecta fracture fragility", "published_monogenic_association", &["28820180"]),
            entry("COL1A2", "inherited_blood_and_bone", true, "autosomal_dominant", &["REF", "oi_type_1", "oi_type_3_4"], "Type I procollagen alpha-2 osteogenesis imperfecta fracture fragility", "published_monogenic_association", &["28820180"]),
            entry("LRP5", "inherited_blood_and_bone", false, "codominant_monogenic", &["REF", "hbm_gof", "oppg_lof"], "Wnt co-receptor high bone mass vs OPPG osteoporosis", "published_monogenic_association", &["12015390", "11719191"]),
        ],
    })
}

fn resolve_single_call(call: &GeneticCall, expected_person_id: &str, subject: &str) -> Result<ResolvedGeneTranslation, String> {
    if call.person_id != expected_person_id {
        return Err(format!(
            "cross-patient genetic call rejected: '{}' != '{}'",
            call.person_id, expected_person_id
        ));
    }
    if call.known_at_us < call.observed_at_us
        || call.method.trim().is_empty()
        || call.source.trim().is_empty()
        || call.profile_version.trim().is_empty()
    {
        return Err("invalid genetic call provenance or chronology".into());
    }
    if !call.species.eq_ignore_ascii_case("human") {
        return Err(format!("unsupported species '{}' (expected human)", call.species));
    }
    if !call.confidence.is_finite() || !(0.0..=1.0).contains(&call.confidence) {
        return Err(format!("invalid call confidence {}", call.confidence));
    }
    let mut gene = call.gene.trim().to_ascii_uppercase();
    if gene == "HFE2" {
        gene = "HJV".into(); // previous symbol, one conflict/deduplication key
    }
    if gene.is_empty() {
        return Err("genetic call requires non-empty gene".into());
    }
    let panel_meta = gene_panel_meta(&gene);
    let mapping_version = match gene.as_str() {
        "CYP2C19" => CYP2C19_MAPPING_VERSION,
        "CYP2C9" | "VKORC1" => WARFARIN_MAPPING_VERSION,
        _ if panel_meta.is_some() => EXTENDED_PANEL_MAPPING_VERSION,
        _ => "unsupported_gene_v1",
    };

    let unresolved = |reason: String, orig: Option<String>, src: &str| ResolvedGeneTranslation {
        gene: gene.clone(),
        original_call: orig,
        canonical_diplotype: None,
        phenotype: None,
        classification_source: src.into(),
        mapping_version: mapping_version.into(),
        response_bucket: None,
        scale: None,
        model_version: PK_MODEL_VERSION.into(),
        resolved: false,
        ambiguity_reason: Some(reason),
        panel: panel_meta.map(|(p, _, _)| p.into()),
        evidence_tier: panel_meta.map(|(_, t, _)| t.into()),
        clinical_effects: None,
        pmids: panel_meta
            .map(|(_, _, pm)| pm.iter().map(|s| (*s).into()).collect())
            .unwrap_or_default(),
    };

    // Non-called statuses NEVER silently translate to Normal (NM)!
    if call.call_status != CallStatus::Called {
        return Ok(unresolved(
            format!("call_status_{:?}", call.call_status).to_lowercase(),
            call.raw_call.clone().or_else(|| call.supplied_phenotype.clone()),
            "unresolved_call",
        ));
    }
    if call.quality_status != QualityStatus::Pass || call.confidence < 0.80 {
        return Ok(unresolved(
            format!("low_quality_or_confidence({:?},{:.3})", call.quality_status, call.confidence),
            call.raw_call.clone(),
            "unresolved_quality",
        ));
    }
    if call.measured_factor_activity_pct.is_some_and(|x|
        !matches!(gene.as_str(), "F8" | "F9") || !x.is_finite() || x < 0.0) {
        return Err("invalid factor activity measurement".into());
    }
    if adult::accepts(&gene,call){
        return Ok(adult::resolve(unresolved("uncertain_or_unsupported_adult_call".into(),call.raw_call.clone(),"inherited_call"),call,subject));
    }
    if let Some(evidence) = g3::evidence(&gene) {
        let pending = unresolved(
            "unsupported_g3_variant_class_or_sex".into(),
            call.raw_call.clone(),
            "unresolved_g3",
        );
        return Ok(g3::translate(pending, evidence, call, subject));
    }
    if let Some(cn) = call.copy_number {
        let cn_ok = if gene == "CYP2D6" {
            cn <= 6
        } else if matches!(gene.as_str(), "F8" | "F9") {
            cn == if subject == "male_ref" { 1 } else { 2 }
        } else {
            cn == 2
        };
        if !cn_ok {
            return Ok(unresolved(
                format!("unsupported_copy_number({cn})"),
                call.raw_call.clone(),
                "unresolved_copy_number",
            ));
        }
    }

    // Do not let a phenotype bypass the quality, locus or phasing gates.
    if gene != "CYP2C19" && !call.alleles.is_empty() {
        return Ok(unresolved(
            "unsupported allele encoding".into(),
            call.raw_call.clone(),
            "inherited_call",
        ));
    }
    if call.supplied_phenotype.is_some() && (call.raw_call.is_some() || !call.alleles.is_empty()) {
        let raw = GeneticCall {
            supplied_phenotype: None,
            ..call.clone()
        };
        let supplied = GeneticCall {
            raw_call: None,
            alleles: vec![],
            ..call.clone()
        };
        let typed = resolve_single_call(&raw, expected_person_id, subject)?;
        let stated = resolve_single_call(&supplied, expected_person_id, subject)?;
        // A carrier can have an independently supplied severity. Keep the
        // inherited state intact and only accept a corroborating measured assay.
        if matches!(gene.as_str(), "F8" | "F9") && typed.resolved && stated.resolved
            && call.measured_factor_activity_pct.is_some()
            && matches!(typed.phenotype.as_deref(), Some("hemizygous_affected" | "heterozygous_carrier" | "homozygous_affected"))
            && stated.phenotype.as_deref().is_some_and(|ph| ph.contains("_haemophilia_"))
        {
            let mut combined = typed;
            if let Some(effects) = combined.clinical_effects.as_mut() {
                effects["supplied_severity"] = json!(stated.phenotype);
            }
            return Ok(combined);
        }
        let score_conflict = gene == "DPYD"
            && stated.clinical_effects.as_ref().is_some_and(|v| v["activity_score"].is_number())
            && typed.clinical_effects.as_ref().map(|v| &v["activity_score"])
                != stated.clinical_effects.as_ref().map(|v| &v["activity_score"]);
        if typed.resolved && stated.resolved && typed.phenotype == stated.phenotype && !score_conflict {
            return Ok(typed);
        }
        return Ok(unresolved(
            "contradictory_or_unresolved_representations".into(),
            call.raw_call.clone(),
            "conflicting_independent_calls",
        ));
    }

    // Legacy / explicitly supplied phenotype path (never back-infers a unique diplotype!)
    if let Some(ref sup) = call.supplied_phenotype {
        let s_up = sup.trim().to_ascii_uppercase();
        return match gene.as_str() {
            "CYP2C19" => {
                let mapped = match s_up.as_str() {
                    "PM" => Some(("PM", "PM", 0.15)),
                    "IM" => Some(("IM", "IM", 0.55)),
                    "NM" | "EM" => Some(("NM", "NM", 1.0)),
                    "RM" => Some(("RM", "RM_UM_shared", 1.35)),
                    "UM" => Some(("UM", "RM_UM_shared", 1.35)),
                    _ => None,
                };
                match mapped {
                    Some((pheno, bucket, scale)) => Ok(ResolvedGeneTranslation {
                        gene,
                        original_call: Some(sup.clone()),
                        canonical_diplotype: None,
                        phenotype: Some(pheno.into()),
                        classification_source: "supplied_phenotype".into(),
                        mapping_version: mapping_version.into(),
                        response_bucket: Some(bucket.into()),
                        scale: Some(scale),
                        model_version: PK_MODEL_VERSION.into(),
                        resolved: true,
                        ambiguity_reason: None,
                        panel: Some("pgx_drug_metabolism".into()),
                        evidence_tier: Some("cpic_guideline_context".into()),
                        clinical_effects: None,
                        pmids: vec!["35034351".into(), "19106084".into(), "18206732".into()],
                    }),
                    None => Ok(unresolved(
                        format!("unsupported_supplied_cyp2c19_phenotype('{sup}')"),
                        Some(sup.clone()),
                        "supplied_phenotype",
                    )),
                }
            }
            "CYP2C9" => {
                let mapped = match s_up.as_str() {
                    "PM" => Some(("PM", "PM", 0.25)),
                    "IM" => Some(("IM", "IM", 0.62)),
                    "NM" | "EM" => Some(("NM", "NM", 1.0)),
                    _ => None,
                };
                match mapped {
                    Some((pheno, bucket, scale)) => Ok(ResolvedGeneTranslation {
                        gene,
                        original_call: Some(sup.clone()),
                        canonical_diplotype: None,
                        phenotype: Some(pheno.into()),
                        classification_source: "supplied_phenotype".into(),
                        mapping_version: mapping_version.into(),
                        response_bucket: Some(bucket.into()),
                        scale: Some(scale),
                        model_version: PK_MODEL_VERSION.into(),
                        resolved: true,
                        ambiguity_reason: None,
                        panel: Some("pgx_drug_metabolism".into()),
                        evidence_tier: Some("cpic_guideline_context".into()),
                        clinical_effects: None,
                        pmids: vec!["28198005".into()],
                    }),
                    None => Ok(unresolved(
                        format!("unsupported_supplied_cyp2c9_phenotype('{sup}')"),
                        Some(sup.clone()),
                        "supplied_phenotype",
                    )),
                }
            }
            "VKORC1" => {
                let mapped = match sup.trim().to_ascii_lowercase().as_str() {
                    "normal" | "gg" => Some(("normal", "GG", 1.0)),
                    "intermediate" | "ga" | "ag" => Some(("intermediate", "GA", 0.68)),
                    "high" | "aa" => Some(("high", "AA", 0.35)),
                    _ => None,
                };
                match mapped {
                    Some((pheno, bucket, scale)) => Ok(ResolvedGeneTranslation {
                        gene,
                        original_call: Some(sup.clone()),
                        canonical_diplotype: None,
                        phenotype: Some(pheno.into()),
                        classification_source: "supplied_phenotype".into(),
                        mapping_version: mapping_version.into(),
                        response_bucket: Some(bucket.into()),
                        scale: Some(scale),
                        model_version: PK_MODEL_VERSION.into(),
                        resolved: true,
                        ambiguity_reason: None,
                        panel: Some("pgx_drug_metabolism".into()),
                        evidence_tier: Some("cpic_guideline_context".into()),
                        clinical_effects: None,
                        pmids: vec!["28198005".into()],
                    }),
                    None => Ok(unresolved(
                        format!("unsupported_supplied_vkorc1_sensitivity('{sup}')"),
                        Some(sup.clone()),
                        "supplied_phenotype",
                    )),
                }
            }
            _ => match translate_extended_gene(&gene, subject, call.measured_factor_activity_pct, None, Some(sup), call.copy_number, call.phase) {
                Ok(ext) => Ok(ResolvedGeneTranslation {
                    gene,
                    original_call: Some(sup.clone()),
                    canonical_diplotype: ext.canonical,
                    phenotype: Some(ext.phenotype),
                    classification_source: ext.source.into(),
                    mapping_version: mapping_version.into(),
                    response_bucket: Some(ext.bucket),
                    scale: ext.scale,
                    model_version: PK_MODEL_VERSION.into(),
                    resolved: true,
                    ambiguity_reason: None,
                    panel: panel_meta.map(|(p, _, _)| p.into()),
                    evidence_tier: panel_meta.map(|(_, t, _)| t.into()),
                    clinical_effects: Some(ext.effects),
                    pmids: panel_meta
                        .map(|(_, _, pm)| pm.iter().map(|s| (*s).into()).collect())
                        .unwrap_or_default(),
                }),
                Err(why) => Ok(unresolved(why, Some(sup.clone()), "supplied_phenotype")),
            },
        };
    }

    // Inherited diplotype / variant translation
    match gene.as_str() {
        "CYP2C19" => {
            if !matches!(call.phase, PhaseStatus::Phased | PhaseStatus::ExplicitlyResolvedDiplotype) {
                return Ok(unresolved(
                    "unphased_or_unknown_phase_cannot_reconstruct_star_alleles".into(),
                    call.raw_call.clone(),
                    "inherited_call",
                ));
            }
            let (a, b) = match parse_diplotype_alleles(call) {
                Ok(p) => p,
                Err(why) => return Ok(unresolved(why, call.raw_call.clone(), "inherited_call")),
            };
            let canon = format!("*{a}/*{b}");
            match translate_cyp2c19_diplotype(a, b) {
                Some((pheno, bucket, scale)) => Ok(ResolvedGeneTranslation {
                    gene,
                    original_call: call.raw_call.clone().or_else(|| Some(canon.clone())),
                    canonical_diplotype: Some(canon),
                    phenotype: Some(pheno.into()),
                    classification_source: if [a,b].iter().all(|n| matches!(*n,1|2|3|17)) {
                        "inherited_diplotype_cpic_v1"
                    } else { "reviewed_diplotype" }.into(),
                    // Preserve the published CPIC 2022 subset wire identity.
                    mapping_version: if [a,b].iter().all(|n| matches!(*n,1|2|3|17)) {
                        CYP2C19_MAPPING_VERSION
                    } else { pharmcat::VERSION }.into(),
                    response_bucket: Some(bucket.into()),
                    scale: Some(scale),
                    model_version: PK_MODEL_VERSION.into(),
                    resolved: true,
                    ambiguity_reason: None,
                    panel: Some("pgx_drug_metabolism".into()),
                    evidence_tier: Some("cpic_guideline_context".into()),
                    clinical_effects: (a == 2 || b == 2).then(|| json!({
                        "mechanism":"CYP2C19*2 aberrant exon 5 splicing (rs4244285)",
                        "functional_evidence":"PMC4518065",
                        "tissue":"liver","transcript_effect":"inferred_from_haplotype",
                        "expression_amount":null,"protein_function":"no function on *2",
                        "already_in_phenotype":true
                    })),
                    pmids: vec!["35034351".into(), "19106084".into(), "18206732".into()],
                }),
                None => Ok(unresolved(
                    format!("unreviewed_or_unsupported_cyp2c19_diplotype('{canon}')"),
                    call.raw_call.clone().or_else(|| Some(canon)),
                    "inherited_call",
                )),
            }
        }
        "VKORC1" => {
            // Require explicit locus (-1639G>A / rs9923231) and strand confirmation!
            let locus_ok = call
                .locus_id
                .as_deref()
                .map(|l| {
                    let up = l.trim().to_ascii_uppercase();
                    up == "RS9923231" || up == "-1639G>A" || up == "C.-1639G>A"
                })
                .unwrap_or(false);
            if !locus_ok || call.strand_confirmed != Some(true) {
                return Ok(unresolved(
                    "vkorc1_requires_rs9923231_locus_and_strand_confirmation".into(),
                    call.raw_call.clone(),
                    "inherited_call",
                ));
            }
            let raw = call.raw_call.as_deref().unwrap_or("").trim().to_ascii_uppercase();
            let mapped = match raw.as_str() {
                "GG" | "G/G" => Some(("normal", "GG", 1.0)),
                "GA" | "AG" | "G/A" | "A/G" => Some(("intermediate", "GA", 0.68)),
                "AA" | "A/A" => Some(("high", "AA", 0.35)),
                _ => None,
            };
            match mapped {
                Some((pheno, bucket, scale)) => Ok(ResolvedGeneTranslation {
                    gene,
                    original_call: call.raw_call.clone(),
                    canonical_diplotype: Some(bucket.into()),
                    phenotype: Some(pheno.into()),
                    classification_source: "inherited_variant_cpic_v1".into(),
                    mapping_version: mapping_version.into(),
                    response_bucket: Some(bucket.into()),
                    scale: Some(scale),
                    model_version: PK_MODEL_VERSION.into(),
                    resolved: true,
                    ambiguity_reason: None,
                    panel: Some("pgx_drug_metabolism".into()),
                    evidence_tier: Some("cpic_guideline_context".into()),
                    clinical_effects: None,
                    pmids: vec!["28198005".into()],
                }),
                None => Ok(unresolved(
                    format!("unsupported_vkorc1_genotype('{raw}')"),
                    call.raw_call.clone(),
                    "inherited_call",
                )),
            }
        }
        "CYP2C9" | "CYP2D6" | "DPYD" | "TPMT" | "NUDT15" | "SLCO1B1"
            if call.raw_call.as_deref().is_some_and(|s| s.contains('/') &&
                !(gene == "SLCO1B1" && matches!(s.trim().to_ascii_uppercase().as_str(), "C/C" | "T/C" | "C/T" | "T/T"))) => {
            if !matches!(call.phase, PhaseStatus::Phased | PhaseStatus::ExplicitlyResolvedDiplotype) {
                return Ok(unresolved("unphased_diplotype".into(),call.raw_call.clone(),"inherited_call"));
            }
            let pair = match reviewed_pair(&gene,call.raw_call.as_deref().unwrap(),call.copy_number) {
                Ok(pair) => pair,
                Err(why) => return Ok(unresolved(why,call.raw_call.clone(),"inherited_call")),
            };
            // Reuse the single phenotype -> response mapping. Never apply an
            // additional allelic activity multiplier on top of that response.
            let label = match (gene.as_str(),pair.score) {
                ("DPYD",Some(1.5)) => "IM_1.5",
                ("DPYD",Some(0.5)) => "PM_0.5",
                _ => pair.phenotype,
            };
            let mut tr = resolve_single_call(&GeneticCall {
                raw_call: None, supplied_phenotype: Some(label.into()), ..call.clone()
            },expected_person_id,subject)?;
            if gene=="SLCO1B1" && matches!(pair.canonical.as_str(),"*1/*5"|"*1/*15"|"*5/*5"|"*15/*15"|"*15/*5") {
                let fx = tr.clinical_effects.as_mut().unwrap();
                fx["effect_evidence"]["statin_myopathy_odds_ratio"] = json!({"tier":"measured","pmid":"18650507",
                    "context":if pair.phenotype=="poor_function" {"SEARCH simvastatin rs4149056 CC versus TT"} else {"SEARCH simvastatin per C allele"}});
            }
            tr.original_call = call.raw_call.clone();
            tr.canonical_diplotype = Some(pair.canonical);
            tr.mapping_version = pharmcat::VERSION.into();
            tr.classification_source = "reviewed_diplotype".into();
            if let Some(score) = pair.score {
                let fx = tr.clinical_effects.get_or_insert_with(|| json!({}));
                let field = if pair.lower_bound { "activity_score_lower_bound" } else { "activity_score" };
                fx[field] = json!(score);
                fx["effect_evidence"][field] = json!({"tier":"guideline","context":pharmcat::VERSION});
            }
            Ok(tr)
        }
        "CYP2C9" | "CYP2D6" | "NUDT15" | "TPMT" | "DPYD" =>
            Ok(unresolved("expected_reviewed_diplotype".into(),call.raw_call.clone(),"inherited_call")),
        _ => match translate_extended_gene(
            &gene,
            subject,
            call.measured_factor_activity_pct,
            call.raw_call.as_deref(),
            None,
            call.copy_number,
            call.phase,
        ) {
            Ok(ext) => Ok(ResolvedGeneTranslation {
                gene,
                original_call: call.raw_call.clone().or_else(|| ext.canonical.clone()),
                canonical_diplotype: ext.canonical,
                phenotype: Some(ext.phenotype),
                classification_source: ext.source.into(),
                mapping_version: mapping_version.into(),
                response_bucket: Some(ext.bucket),
                scale: ext.scale,
                model_version: PK_MODEL_VERSION.into(),
                resolved: true,
                ambiguity_reason: None,
                panel: panel_meta.map(|(p, _, _)| p.into()),
                evidence_tier: panel_meta.map(|(_, t, _)| t.into()),
                clinical_effects: Some(ext.effects),
                pmids: panel_meta
                    .map(|(_, _, pm)| pm.iter().map(|s| (*s).into()).collect())
                    .unwrap_or_default(),
            }),
            Err(why) => Ok(unresolved(why, call.raw_call.clone(), "inherited_call")),
        },
    }
}

fn is_legacy_panel(genes: &BTreeMap<String, ResolvedGeneTranslation>) -> bool {
    genes.keys().all(|g| matches!(g.as_str(), "CYP2C19" | "CYP2C9" | "VKORC1"))
}

/// Resolve all inherited calls in a `GeneticProfile`, rejecting contradictory independent calls
/// for the same gene (exact duplicates deduplicate cleanly; conflicting calls mark unresolved/error!).
/// Reserved raw spellings are ambiguous across panels or loci.
/// Callers must supply the curated, unambiguous identifier.
pub(crate) fn blocked_alias(symbol: &str) -> bool {
    matches!(symbol.trim().to_ascii_uppercase().as_str(),
        "CPT1" | "TSC" | "CMPD2" | "CYP11B" | "IK" | "MRP2" | "HI" |
        "MRP8" | "SCD" | "SLC4A5" | "BART" | "GLUT9" | "CES2" | "SES1")
}

pub fn resolve(profile: &GeneticProfile) -> Result<ResolvedProfile, String> {
    if profile.person_id.trim().is_empty() {
        return Err("genetic_profile.person_id must be non-empty".into());
    }
    if !matches!(profile.subject.as_str(), "female_ref" | "male_ref") {
        return Err(format!("invalid genetic_profile.subject '{}'", profile.subject));
    }

    let mut genes: BTreeMap<String, ResolvedGeneTranslation> = BTreeMap::new();
    for call in &profile.inherited_calls {
        if blocked_alias(&call.gene) {
            return Err(format!("ambiguous raw alias {}", call.gene));
        }
        let mut tr = resolve_single_call(call, &profile.person_id, &profile.subject)?;
        // A verified star call explains the existing CPIC loss. It is not
        // an RNA abundance measurement or an additional PK multiplier.
        if tr.resolved
            && tr.gene == "CYP2C19"
            && tr.clinical_effects.is_none()
            && tr
                .canonical_diplotype
                .as_deref()
                .is_some_and(|p| p.split('/').any(|a| a == "*2"))
        {
            tr.clinical_effects = Some(json!({
                "tissue":"liver","mechanism":"rs4244285 aberrant exon 5 splicing",
                "expression_scale":null,"functional_activity_scale_on_affected_allele":0.0,
                "transcript_effect":"inferred_from_haplotype","already_in_phenotype":true,
                "functional_evidence_pmid":"26021325",
                "effect_evidence":{"functional_activity_scale_on_affected_allele":{
                    "tier":"derived","context":"CPIC no-function class, not a measured enzyme concentration"
                }}
            }));
        }
        if let Some(prev) = genes.get(&tr.gene) {
            // Exact same phenotype & canonical call -> idempotent; differing calls -> contradictory!
            if prev.phenotype != tr.phenotype
                || prev.canonical_diplotype != tr.canonical_diplotype
                || prev.resolved != tr.resolved
                || prev.clinical_effects != tr.clinical_effects
            {
                genes.insert(
                    tr.gene.clone(),
                    ResolvedGeneTranslation {
                        gene: tr.gene.clone(),
                        original_call: prev.original_call.clone(),
                        canonical_diplotype: None,
                        phenotype: None,
                        classification_source: "conflicting_independent_calls".into(),
                        mapping_version: tr.mapping_version.clone(),
                        response_bucket: None,
                        scale: None,
                        model_version: PK_MODEL_VERSION.into(),
                        resolved: false,
                        ambiguity_reason: Some(format!(
                            "contradictory_calls_for_{}: {:?} vs {:?}",
                            tr.gene, prev.phenotype, tr.phenotype
                        )),
                        panel: tr.panel.clone(),
                        evidence_tier: tr.evidence_tier.clone(),
                        clinical_effects: None,
                        pmids: tr.pmids.clone(),
                    },
                );
            }
        } else {
            genes.insert(tr.gene.clone(), tr);
        }
    }

    // The old serializer omitted all panel metadata, including nested
    // translations in paired contrasts. Preserve that exact wire format.
    if is_legacy_panel(&genes) {
        for tr in genes.values_mut() {
            tr.panel = None;
            tr.evidence_tier = None;
            tr.pmids.clear();
        }
    }
    Ok(ResolvedProfile {
        person_id: profile.person_id.clone(),
        subject: profile.subject.clone(),
        genes,
        somatic_changes: profile.somatic_changes.clone(),
        experimental_expression_folds: profile.experimental_expression_folds.clone(),
        drug_modified_activities: profile.drug_modified_activities.clone(),
    })
}

/// Convert a `ResolvedProfile` into one single-owner `PharmacogenomicsInput` for `pk_barrier.rs`.
/// Fails closed if ANY gene in `required_genes` is missing or unresolved (never silently defaults to NM!).
pub fn as_pgx(
    resolved: &ResolvedProfile,
    required_genes: &[String],
) -> Result<PharmacogenomicsInput, String> {
    if required_genes.is_empty()
        && (resolved.genes.is_empty() || resolved.genes.values().any(|g| !g.resolved))
    {
        return Err("unresolved_required_gene: no complete inherited profile".into());
    }
    for req_g in required_genes {
        let up = req_g.trim().to_ascii_uppercase();
        let tr = resolved.genes.get(&up).ok_or_else(|| {
            format!("unresolved_required_gene '{up}': missing inherited call (never defaulted to NM)")
        })?;
        if !tr.resolved || tr.phenotype.is_none() {
            return Err(format!(
                "unresolved_required_gene '{up}': {}",
                tr.ambiguity_reason.as_deref().unwrap_or("unresolved")
            ));
        }
    }

    if resolved.genes.values().any(|g| !g.resolved) {
        return Err("unresolved_required_gene: unresolved supplied call blocks PGx export".into());
    }
    let mut pgx = PharmacogenomicsInput::default();
    if let Some(tr) = resolved.genes.get("CYP2C19") {
        if tr.resolved {
            if let Some(ref p) = tr.phenotype {
                pgx.cyp2c19_phenotype = p.clone();
            }
        }
    }
    if let Some(tr) = resolved.genes.get("CYP2C9") {
        if tr.resolved {
            if let Some(ref p) = tr.phenotype {
                pgx.cyp2c9_phenotype = p.clone();
            }
        }
    }
    if let Some(tr) = resolved.genes.get("VKORC1") {
        if tr.resolved {
            if let Some(ref p) = tr.phenotype {
                pgx.vkorc1_sensitivity = p.clone();
            }
        }
    }
    if let Some(tr) = resolved.genes.get("CYP2D6") {
        if tr.resolved {
            if let Some(ref p) = tr.phenotype {
                pgx.cyp2d6 = if p == "NM" { "EM".into() } else { p.clone() };
                // Keep phenotype-only behavior for unresolved multiplicity and
                // copy counts represented separately from the star pair.
                if let Some(pair) = tr.canonical_diplotype.as_deref() {
                    if !pair.contains(" (CN=") && tr.clinical_effects.as_ref()
                        .is_some_and(|fx| fx["activity_score"].is_number())
                    {
                        pgx.cyp2d6_diplotype = Some(pair.to_owned());
                    }
                }
            }
        }
    }
    if let Some(activity) = resolved.genes.get("SLCO1B1")
        .and_then(|g| g.clinical_effects.as_ref())
        .and_then(|v| v["hepatic_oatp1b1_uptake_scale"].as_f64()) {
        pgx.slco1b1_activity = activity;
    }
    let ph=|id:&str|resolved.genes.get(id).and_then(|tr|tr.phenotype.as_deref());
    // Sensitivity factors only. Never infer an unreported diplotype from a phenotype.
    pgx.cyp3a4_activity=match ph("CYP3A4"){Some("PM")=>0.25,Some("IM")=>0.6,_=>1.};
    pgx.adult.cyp3a5=match ph("CYP3A5"){Some("NM")=>2.,Some("IM")=>1.,_=>0.};
    pgx.adult.vit_k=match ph("CYP4F2"){Some("2 copies *3")=>1.10,Some("1 copies *3")=>1.05,_=>1.};
    let activity=|g|match ph(g){Some("PM")=>0.1,Some("IM")=>0.5,Some("RM")=>1.25,Some("UM")=>1.5,_=>1.};
    pgx.adult.nat2=activity("NAT2");
    pgx.adult.cyp2b6=activity("CYP2B6");
    pgx.adult.tpmt=activity("TPMT");
    pgx.adult.nudt15=activity("NUDT15");
    pgx.adult.dpd=resolved.genes.get("DPYD").and_then(|t|t.clinical_effects.as_ref())
        .and_then(|e|e["activity_score"].as_f64()).map_or_else(||activity("DPYD"),|v|v/2.);
    Ok(pgx)
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GeneticProfileEvaluateRequest {
    pub profile: GeneticProfile,
    #[serde(default)]
    pub required_genes: Vec<String>,
}

// Default gene-level routing also controls identity tokens. QT eligibility
// depends on the resolved call, never on the gene symbol alone.
pub(crate) fn profile_route(gene: &str) -> &'static str {
    match gene {
        "CYP2C19" | "CYP2C9" | "VKORC1" | "CYP2D6" | "SLCO1B1" | "CYP3A4"
        | "CYP3A5" | "CYP4F2" | "NAT2" | "CYP2B6" | "TPMT" | "NUDT15" | "DPYD" => "pharmacogenomics_input",
        "UGT1A1" => "biliary_input",
        _ => "annotation_only",
    }
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct InheritedQtc {
    pub gene: &'static str,
    pub delta_ms: f64,
}

impl InheritedQtc {
    pub fn attribution(self) -> Value {
        json!({"gene":self.gene,"baseline_qtc_delta_ms":self.delta_ms,"evidence":"illustrative"})
    }
}

// Only a single resolved, explicitly named LQT class has a baseline here.
// Generic aliases, Brugada and combinations of non-reference channel
// calls remain annotations. Unrelated calls cannot silence this pathway.
pub(crate) fn inherited_qtc(profile: &GeneticProfile, resolved: &ResolvedProfile) -> Option<InheritedQtc> {
    let mut channels = resolved.genes.values().filter(|g|
        matches!(g.gene.as_str(), "KCNQ1" | "KCNH2" | "SCN5A")
        && g.phenotype.as_deref() != Some("reference_normal"));
    let tr = channels.next()?;
    if !tr.resolved || channels.next().is_some() { return None; }
    let (gene, short, full) = match (tr.gene.as_str(), tr.phenotype.as_deref()?) {
        ("KCNQ1", "lqt1_iks_loss_of_function") => ("KCNQ1", "LQT1", "LQT1_LOF"),
        ("KCNH2", "lqt2_ikr_herg_loss_of_function") => ("KCNH2", "LQT2", "LQT2_LOF"),
        ("SCN5A", "lqt3_late_ina_gain_of_function") => ("SCN5A", "LQT3", "LQT3_GOF"),
        _ => return None,
    };
    let mut labels = profile.inherited_calls.iter()
        .filter(|c| c.gene.trim().eq_ignore_ascii_case(gene))
        .flat_map(|c| c.raw_call.iter().chain(&c.supplied_phenotype)).peekable();
    if labels.peek().is_none() || !labels.all(|v|
        v.trim().eq_ignore_ascii_case(short) || v.trim().eq_ignore_ascii_case(full)
    ) { return None; }
    let delta_ms = tr.clinical_effects.as_ref()?["baseline_qtc_delta_ms"].as_f64()?;
    (delta_ms.is_finite() && delta_ms > 0.).then_some(InheritedQtc { gene, delta_ms })
}

// A named synthetic severity already has a nominal activity in this panel.
// A laboratory value has no sampling context relative to hepatic/drug
// turnover. Never interpret it, or zygosity alone, as a lifelong baseline.
#[derive(Debug, Clone, Copy)]
pub(crate) struct InheritedIx {
    pub activity_pct: f64,
}

impl InheritedIx {
    pub fn attribution(self) -> Value {
        json!({"gene":"F9","factor_ix_activity_pct":self.activity_pct,"evidence":"illustrative"})
    }
}

pub(crate) fn inherited_ix(resolved: &ResolvedProfile) -> Option<InheritedIx> {
    let ix = resolved.genes.get("F9")?;
    if resolved.genes.values().any(|g| !g.resolved)
        || !matches!(ix.phenotype.as_deref(), Some("mild_haemophilia_b"
            | "moderate_haemophilia_b" | "severe_haemophilia_b"))
        || resolved.genes.get("F8").is_some_and(|g| {
            g.phenotype.as_deref() != Some("normal_factor_viii")
                || g.clinical_effects.as_ref().is_some_and(|fx| fx["measured_factor_activity_pct"].is_number())
        })
    {
        return None;
    }
    let fx = ix.clinical_effects.as_ref()?;
    if fx["activity_source"] != "illustrative" { return None; }
    let activity_pct = fx["factor_ix_activity_pct"].as_f64()?;
    (activity_pct.is_finite() && (0.0..100.0).contains(&activity_pct))
        .then_some(InheritedIx { activity_pct })
}

// Only explicit synthetic phenotype classes have a portable, dimensionless
// cortical threshold here. Gene labels and broad variant aliases stay inert.
// No joint law for collagen and Wnt effects, even for equal nominal values.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CorticalThreshold {
    pub gene: &'static str,
    pub multiplier: f64,
}

impl CorticalThreshold {
    pub fn attribution(self) -> Value {
        json!({"gene":self.gene, "cortical_fracture_threshold_multiplier":self.multiplier,
            "evidence":"illustrative", "condition":"positive_long_bone_challenge"})
    }
}

pub(crate) fn cortical_threshold(profile: &GeneticProfile, resolved: &ResolvedProfile) -> Option<CorticalThreshold> {
    let mut bone = resolved.genes.values().filter(|g|
        matches!(g.gene.as_str(), "COL1A1" | "COL1A2" | "LRP5")
            && g.phenotype.as_deref() != Some("reference_normal"));
    let tr = bone.next()?;
    if bone.next().is_some() || resolved.genes.values().any(|g| !g.resolved) { return None; }
    let gene = match tr.gene.as_str() {
        "COL1A1" => "COL1A1",
        "COL1A2" => "COL1A2",
        "LRP5" => "LRP5",
        _ => return None,
    };
    let class = match tr.phenotype.as_deref()? {
        "osteogenesis_imperfecta_type1" => "oi_type_1",
        "osteogenesis_imperfecta_structural" => "oi_type_3_4",
        "osteoporosis_pseudoglioma_lof" => "oppg_lof",
        "high_bone_mass_wnt_gof" => "hbm_gof",
        _ => return None,
    };
    let mut terms = profile.inherited_calls.iter()
        .filter(|c| c.gene.trim().eq_ignore_ascii_case(gene))
        .flat_map(|c| c.raw_call.iter().chain(&c.supplied_phenotype)).peekable();
    if terms.peek().is_none() || !terms.all(|v| v.trim().eq_ignore_ascii_case(class)) {
        return None;
    }
    let multiplier = tr.clinical_effects.as_ref()?["cortical_fracture_threshold_multiplier"].as_f64()?;
    (multiplier.is_finite() && multiplier > 0.).then_some(CorticalThreshold { gene, multiplier })
}

pub(crate) fn annotation_scope(
    profile: &GeneticProfile, qt: Option<InheritedQtc>, ix: Option<InheritedIx>,
) -> Option<Value> {
    let genes: std::collections::BTreeSet<_> = profile.inherited_calls.iter()
        .map(|call| call.gene.trim().to_ascii_uppercase())
        .filter(|gene| profile_route(gene) == "annotation_only"
            && !qt.is_some_and(|q| q.gene == gene.as_str())
            && !(ix.is_some() && gene == "F9"))
        .collect();
    if let Some(ix) = ix {
        let mut scope = json!({
            "annotation_only": genes,
            "factor_ix_baseline_input": ix.attribution(),
            "scope": "The explicit synthetic F9 severity supplies illustrative baseline factor IX activity for intrinsic coagulation. No bleeding-risk multiplier or genotype inference. Genes in annotation_only do not drive physiology."
        });
        if let Some(qt) = qt {
            scope["qtc_baseline_input"] = qt.attribution();
        }
        return Some(scope);
    }
    let mut scope = if let Some(qt) = qt {
        json!({
            "annotation_only": genes,
            "qtc_baseline_input": qt.attribution(),
            "scope": "The named long-QT class contributes an illustrative baseline shift to acute QTc and its downstream readouts. Other channel effects and the genes in annotation_only remain annotations."
        })
    } else if !genes.is_empty() {
        json!({
            "annotation_only": genes,
            "scope": "These inherited calls are annotations. Their reported effects are not applied to whole-body physiology."
        })
    } else {
        return None;
    };
    // Explain the joint assay limitation on both public routes. A measured
    // value has no baseline clock, even if it equals the nominal reference.
    if genes.contains("F9") && genes.contains("F8") {
        scope["factor_ix_scope"] = if profile.inherited_calls.iter().any(|c|
            c.gene.trim().eq_ignore_ascii_case("F8") && c.measured_factor_activity_pct.is_some()
        ) {
            json!("Supplied factor VIII activity excludes the illustrative F9 baseline, even at 100%. The model cannot align the measurement with inherited factor turnover.")
        } else {
            json!("The model only uses an explicit F9 severity without an activity measurement. A concurrent F8 call must be an unmeasured reference.")
        };
    }
    Some(scope)
}

pub fn genetic_profile_evaluate_json(raw: &str) -> Result<Value, String> {
    let req: GeneticProfileEvaluateRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid genetic_profile JSON: {e}"))?;
    let resolved = resolve(&req.profile)?;
    let pgx_res = as_pgx(&resolved, &req.required_genes);
    let (pgx_ready, mut pgx_val, pgx_err) = match pgx_res {
        Ok(p) => (
            true,
            json!({
                "adult":p.adult,
                "cyp2d6": p.cyp2d6,
                "cyp2d6_diplotype": p.cyp2d6_diplotype,
                "cyp3a4_activity": p.cyp3a4_activity,
                "cyp2c19_phenotype": p.cyp2c19_phenotype,
                "cyp2c9_phenotype": p.cyp2c9_phenotype,
                "vkorc1_sensitivity": p.vkorc1_sensitivity,
            }),
            Value::Null,
        ),
        Err(e) => (false, Value::Null, json!(e)),
    };
    // Send only activities actually inferred from a supplied call.
    if let Some(input)=pgx_val.as_object_mut(){
        if input.get("cyp2d6_diplotype").is_some_and(Value::is_null) {
            input.remove("cyp2d6_diplotype");
        }
        if let Some(Value::Object(mut adult))=input.remove("adult") {
            for (gene,key) in [("CYP3A5","cyp3a5"),("CYP4F2","vit_k"),("CYP2B6","cyp2b6"),
                ("NAT2","nat2"),("DPYD","dpd"),("TPMT","tpmt"),("NUDT15","nudt15")] {
                if !resolved.genes.contains_key(gene){adult.remove(key);}
            }
            if !adult.is_empty(){input.insert("adult".into(),Value::Object(adult));}
        }
    }
    if is_legacy_panel(&resolved.genes) {
        return Ok(json!({
            "schema":"kc_genetic_profile_v1","resolved":resolved,"pgx_ready":pgx_ready,
            "pharmacogenomics_input":pgx_val,"pgx_error":pgx_err,"provenance_pmids":LEGACY_PMIDS,
        }));
    }
    // Do not expose simulation defaults as inherited phenotypes.
    if let Some(input) = pgx_val.as_object_mut() {
        for (gene, field) in [("CYP2D6","cyp2d6"), ("CYP2C19","cyp2c19_phenotype"),
            ("CYP2C9","cyp2c9_phenotype"), ("VKORC1","vkorc1_sensitivity")] {
            if !resolved.genes.contains_key(gene) { input.remove(field); }
        }
        if !resolved.genes.contains_key("CYP3A4"){input.remove("cyp3a4_activity");}
        if let Some(activity) = resolved.genes.get("SLCO1B1")
            .and_then(|g| g.clinical_effects.as_ref())
            .and_then(|v| v["hepatic_oatp1b1_uptake_scale"].as_f64()) {
            input.insert("slco1b1_activity".into(),json!(activity));
        }
    }
    let qt = inherited_qtc(&req.profile, &resolved);
    let ix = inherited_ix(&resolved);
    let cortical = cortical_threshold(&req.profile, &resolved);
    let mut panels_summary: BTreeMap<String, Vec<Value>> = BTreeMap::new();
    for g in resolved.genes.values() {
        if g.resolved {
            let panel = g.panel.clone().unwrap_or_else(|| "other".into());
            let mut row = json!({
                "gene": g.gene,
                "living_body_route": if qt.is_some_and(|q| q.gene == g.gene.as_str()) {
                    "qtc_baseline_input"
                } else if ix.is_some() && g.gene == "F9" {
                    "factor_ix_baseline_input"
                } else { profile_route(&g.gene) },
                "canonical_diplotype": g.canonical_diplotype,
                "phenotype": g.phenotype,
                "scale": g.scale,
                "scale_evidence": "illustrative",
                "evidence_tier": g.evidence_tier,
                "clinical_effects": g.clinical_effects,
                "pmids": g.pmids,
            });
            if let Some(c) = cortical.filter(|c| c.gene == g.gene) {
                // The evaluator has no impact input. Report eligibility
                // separately from the unchallenged resting route.
                row["conditional_cortical_input"] = c.attribution();
            }
            panels_summary.entry(panel).or_default().push(row);
        }
    }
    // Preserve legacy provenance order and append only opted-in class evidence.
    let mut pmids = GENETIC_PROFILE_PMIDS.to_vec();
    for gene in resolved.genes.values().filter(|g| matches!(g.panel.as_deref(), Some("experimental_g3" | "experimental_u1"))) {
        for pmid in &gene.pmids {
            if !pmids.contains(&pmid.as_str()) {
                pmids.push(pmid);
            }
        }
    }
    Ok(json!({
        "schema": "kc_genetic_profile_v2",
        "genetic_profile_scope": annotation_scope(&req.profile, qt, ix),
        "scale_evidence": "illustrative",
        "source_scope": "PMIDs apply to the gene association. Individual numeric effects are labelled in effect_evidence.",
        "resolved": resolved,
        "pgx_ready": pgx_ready,
        "pharmacogenomics_input": pgx_val,
        "pgx_error": pgx_err,
        "panel_summary": panels_summary,
        "namespace_isolation": {
            "inherited_germline_genes": resolved.genes.len(),
            "somatic_tumour_changes": resolved.somatic_changes.len(),
            "experimental_expression_folds": resolved.experimental_expression_folds.len(),
            "drug_induced_phenoconversion_overrides": resolved.drug_modified_activities.len(),
        },
        "provenance_pmids": pmids,
    }))
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PairedContrastRequest {
    pub subject: String,
    #[serde(default = "default_person_id")]
    pub person_id: String,
    #[serde(default = "default_horizon_days")]
    pub horizon_days: f64,
    /// Optional target gene for paired contrast (default `None` => legacy `"CYP2C19"` clopidogrel+omeprazole;
    /// also supports `"CYP2D6"` [metoprolol +/- fluoxetine], `"SLCO1B1"`, `"TPMT"`, `"NUDT15"`, `"DPYD"`).
    #[serde(default)]
    pub gene: Option<String>,
    #[serde(default = "default_g0")]
    pub g0_diplotype: String,
    #[serde(default = "default_g1")]
    pub g1_diplotype: String,
    #[serde(default = "default_true")]
    pub include_clopidogrel: bool,
    #[serde(default = "default_one")]
    pub omeprazole_dose_scale: f64,
    #[serde(default)]
    pub experimental_expression_folds: BTreeMap<String, f64>,
}

fn default_person_id() -> String {
    "twin_baseline_001".into()
}
fn default_horizon_days() -> f64 {
    14.0
}
fn default_g0() -> String {
    "*1/*1".into()
}
fn default_g1() -> String {
    "*1/*2".into()
}
fn default_true() -> bool {
    true
}
fn default_one() -> f64 {
    1.0
}

/// 2x2 Controlled Paired Virtual-Twin Contrast (`G0 vs G1` x `M0 vs M1`) wired straight through
/// the single-owner `genetic_profile -> pk_barrier -> living_body` pipeline!
pub fn genetic_profile_paired_contrast_json(
    eng: &ResearchEngine,
    raw: &str,
) -> Result<Value, String> {
    let req: PairedContrastRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid paired_contrast JSON: {e}"))?;
    if !matches!(req.subject.as_str(), "female_ref" | "male_ref") {
        return Err(format!("invalid subject '{}' (expected female_ref or male_ref)", req.subject));
    }
    if !req.horizon_days.is_finite() || !(1.0..=365.0).contains(&req.horizon_days) {
        return Err("horizon_days must be finite and within 1..=365".into());
    }
    if !req.omeprazole_dose_scale.is_finite() || !(0.0..=5.0).contains(&req.omeprazole_dose_scale) {
        return Err("omeprazole_dose_scale must be finite and within 0..=5".into());
    }

    // All four arms share the same starting age and observation interval.
    // The living host only uses baseline age when ageing is enabled.
    let age = json!({"enabled": true, "baseline_age_years": 50.0});

    // Extended paired genotype contrast route when an explicit non-CYP2C19 gene is requested
    if let Some(ref target_gene) = req.gene {
        let g_up = target_gene.trim().to_ascii_uppercase();
        if g_up != "CYP2C19" {
            let mk_ext_prof = |dip: &str| -> Result<(ResolvedProfile, PharmacogenomicsInput), String> {
                let prof = GeneticProfile {
                    person_id: req.person_id.clone(),
                    subject: req.subject.clone(),
                    profile_version: "paired_twin_v2".into(),
                    inherited_calls: vec![GeneticCall {
                        person_id: req.person_id.clone(),
                        profile_version: "paired_twin_v2".into(),
                        gene: g_up.clone(),
                        species: "human".into(),
                        assembly: Some("GRCh38".into()),
                        reference_or_star_allele_version: Some(EXTENDED_PANEL_MAPPING_VERSION.into()),
                        raw_call: Some(dip.into()),
                        alleles: vec![],
                        measured_factor_activity_pct: None,
                        copy_number: None,
                        phase: PhaseStatus::ExplicitlyResolvedDiplotype,
                        method: "cpic_paired_twin".into(),
                        confidence: 0.999,
                        quality_status: QualityStatus::Pass,
                        source: "paired_experiment".into(),
                        observed_at_us: 0,
                        known_at_us: 0,
                        call_status: CallStatus::Called,
                        supplied_phenotype: None,
                        locus_id: None,
                        strand_confirmed: None,
                    }],
                    somatic_changes: BTreeMap::new(),
                    experimental_expression_folds: req.experimental_expression_folds.clone(),
                    drug_modified_activities: BTreeMap::new(),
                };
                let resolved = resolve(&prof)?;
                let pgx = as_pgx(&resolved, std::slice::from_ref(&g_up))?;
                Ok((resolved, pgx))
            };
            let (res_g0, pgx_g0) = mk_ext_prof(&req.g0_diplotype)?;
            let (res_g1, pgx_g1) = mk_ext_prof(&req.g1_diplotype)?;
            let tr0 = &res_g0.genes[&g_up];
            let tr1 = &res_g1.genes[&g_up];
            let (Some(s0), Some(s1)) = (tr0.scale, tr1.scale) else {
                return Err("paired contrast requires established activity for both calls".into());
            };

            if g_up == "CYP2D6" {
                let run_met = |pgx: &PharmacogenomicsInput, tr: &ResolvedGeneTranslation, with_fluoxetine: bool| -> Result<Value, String> {
                    // CPIC strong-inhibition experiment. Apply the effective
                    // phenotype once. Dosing a second inhibitor in the PK
                    // engine would double-count the same CYP2D6 interaction.
                    let effective = if with_fluoxetine { "PM" } else { &pgx.cyp2d6 };
                    let drugs = vec![json!({ "id": "metoprolol", "dose_scale": 1.0 })];
                    let lb_req = json!({
                        "subject": req.subject,
                        "horizon_days": req.horizon_days,
                        "ageing_senescence": age,
                        "genes": req.experimental_expression_folds,
                        "drugs": drugs,
                        "pharmacogenomics": {
                            "cyp2d6": effective,
                            "cyp2d6_diplotype": if with_fluoxetine { None } else { pgx.cyp2d6_diplotype.as_ref() },
                            "cyp3a4_activity": pgx.cyp3a4_activity,
                            "cyp2c19_phenotype": pgx.cyp2c19_phenotype,
                            "cyp2c9_phenotype": pgx.cyp2c9_phenotype,
                            "vkorc1_sensitivity": pgx.vkorc1_sensitivity,
                        },
                        "single_owner_pgx": true,
                    });
                    let lb_out = living_body::step_json(eng, &lb_req.to_string())?;
                    let met = lb_out["drug_pk_pd"]
                        .as_array()
                        .and_then(|arr| arr.iter().find(|d| d["drug_id"] == "metoprolol"))
                        .cloned()
                        .unwrap_or(Value::Null);
                    Ok(json!({
                        "inherited_cyp2d6_phenotype": pgx.cyp2d6,
                        "cyp2d6_phenotype": effective,
                        "effective_cyp2d6_phenotype": effective,
                        "effective_activity_score": if effective == "PM" { json!(0.0) } else {
                            tr.clinical_effects.as_ref().map_or(Value::Null, |e| e["activity_score"].clone())
                        },
                        "exposure_tier": "illustrative",
                        "mechanism": "CYP2D6-only strong inhibitor challenge",
                        "with_fluoxetine_phenoconversion": with_fluoxetine,
                        "metoprolol_auc_fold": met["auc_fold_vs_healthy"],
                        "metoprolol_target_occupancy_pct": met["target_occupancy_pct"],
                    }))
                };
                let c00 = run_met(&pgx_g0, tr0, false)?;
                let c01 = run_met(&pgx_g0, tr0, true)?;
                let c10 = run_met(&pgx_g1, tr1, false)?;
                let c11 = run_met(&pgx_g1, tr1, true)?;
                let auc = |cell: &Value| cell["metoprolol_auc_fold"].as_f64()
                    .filter(|v| *v > 0.0).ok_or("missing metoprolol exposure");
                let (auc00, auc10, auc01) = (auc(&c00)?, auc(&c10)?, auc(&c01)?);
                return Ok(json!({
                    "schema": "kc_pgx_paired_contrast_v2",
                    "ageing_senescence": age,
                    "gene": g_up,
                    "subject": req.subject,
                    "person_id": req.person_id,
                    "g0_resolved": tr0,
                    "g1_resolved": tr1,
                    "cells": { "G0_M0": c00, "G0_M1": c01, "G1_M0": c10, "G1_M1": c11 },
                    "contrasts": {
                        "defined": true,
                        "genotype_auc_ratio_g1_vs_g0": auc10 / auc00.max(1e-9),
                        "phenoconversion_auc_ratio_g0_fluoxetine": auc01 / auc00.max(1e-9),
                        "scale_ratio_g1_vs_g0": (s0 > 0.0).then(|| s1 / s0),
                        "scale_tier": "illustrative",
                    },
                    "provenance_pmids": tr0.pmids,
                }));
            }

            return Ok(json!({
                "schema": "kc_pgx_paired_contrast_v2",
                "gene": g_up,
                "subject": req.subject,
                "person_id": req.person_id,
                "g0_resolved": tr0,
                "g1_resolved": tr1,
                "contrasts": {
                    "defined": true,
                    "g0_scale": s0,
                    "g1_scale": s1,
                    "delta_scale_g1_minus_g0": s1 - s0,
                    "ratio_scale_g1_vs_g0": (s0 > 0.0).then(|| s1 / s0),
                    "scale_tier": "illustrative",
                },
                "provenance_pmids": tr0.pmids,
            }));
        }
    }

    let make_profile = |dip: &str| -> Result<(ResolvedProfile, PharmacogenomicsInput), String> {
        let prof = GeneticProfile {
            person_id: req.person_id.clone(),
            subject: req.subject.clone(),
            profile_version: "paired_twin_v1".into(),
            inherited_calls: vec![GeneticCall {
                person_id: req.person_id.clone(),
                profile_version: "paired_twin_v1".into(),
                gene: "CYP2C19".into(),
                species: "human".into(),
                assembly: Some("GRCh38".into()),
                reference_or_star_allele_version: Some(CYP2C19_MAPPING_VERSION.into()),
                raw_call: Some(dip.into()),
                alleles: vec![],
                measured_factor_activity_pct: None,
                copy_number: Some(2),
                phase: PhaseStatus::ExplicitlyResolvedDiplotype,
                method: "cpic_paired_twin".into(),
                confidence: 0.999,
                quality_status: QualityStatus::Pass,
                source: "paired_experiment".into(),
                observed_at_us: 0,
                known_at_us: 0,
                call_status: CallStatus::Called,
                supplied_phenotype: None,
                locus_id: None,
                strand_confirmed: None,
            }],
            somatic_changes: BTreeMap::new(),
            experimental_expression_folds: req.experimental_expression_folds.clone(),
            drug_modified_activities: BTreeMap::new(),
        };
        let resolved = resolve(&prof)?;
        let pgx = as_pgx(&resolved, &["CYP2C19".into()])?;
        Ok((resolved, pgx))
    };

    let (res_g0, pgx_g0) = make_profile(&req.g0_diplotype)?;
    let (res_g1, pgx_g1) = make_profile(&req.g1_diplotype)?;

    let run_cell = |pgx: &PharmacogenomicsInput, with_omeprazole: bool| -> Result<Value, String> {
        let mut drugs = Vec::new();
        if req.include_clopidogrel {
            drugs.push(json!({ "id": "clopidogrel", "dose_scale": 1.0 }));
        }
        if with_omeprazole && req.omeprazole_dose_scale > 0.0 {
            drugs.push(json!({ "id": "omeprazole", "dose_scale": req.omeprazole_dose_scale }));
        }
        let lb_req = json!({
            "subject": req.subject,
            "horizon_days": req.horizon_days,
            "ageing_senescence": age,
            "genes": req.experimental_expression_folds,
            "drugs": drugs,
            "pharmacogenomics": {
                "cyp2d6": pgx.cyp2d6,
                "cyp3a4_activity": pgx.cyp3a4_activity,
                "cyp2c19_phenotype": pgx.cyp2c19_phenotype,
                "cyp2c9_phenotype": pgx.cyp2c9_phenotype,
                "vkorc1_sensitivity": pgx.vkorc1_sensitivity,
            },
            "single_owner_pgx": true,
            "pgx_full_precision": true,
        });
        let lb_out = living_body::step_json(eng, &lb_req.to_string())?;
        // Extract distinct clopidogrel PK fields from live single-owner `drug_pk_pd` output
        let clop_pk = lb_out["drug_pk_pd"]
            .as_array()
            .and_then(|arr| arr.iter().find(|d| d["drug_id"] == "clopidogrel"))
            .cloned();
        if let Some(c) = clop_pk {
            Ok(json!({
                "treated": true,
                "cyp2c19_phenotype": pgx.cyp2c19_phenotype,
                // The prodrug exposure field models activation, not parent PK.
                "parent_auc_fold": Value::Null,
                "parent_auc_reason": "no_independent_parent_exposure_model",
                "activation_unrounded": c["activation_unrounded"],
                "active_metabolite_fold": c["active_metabolite_fold"],
                "simulated_p2y12_occupancy_pct": c["target_occupancy_pct"],
                "measured_platelet_function": Value::Null,
                "measured_platelet_function_reason": "no_clinical_platelet_assay_input_supplied",
            }))
        } else {
            Ok(json!({
                "treated": false,
                "cyp2c19_phenotype": pgx.cyp2c19_phenotype,
                "parent_auc_fold": Value::Null,
                "active_metabolite_fold": 0.0,
                "simulated_p2y12_occupancy_pct": 0.0,
                "measured_platelet_function": Value::Null,
                "measured_platelet_function_reason": "no_clopidogrel_treatment",
            }))
        }
    };

    let mut c00 = run_cell(&pgx_g0, false)?;
    let mut c01 = run_cell(&pgx_g0, true)?;
    let mut c10 = run_cell(&pgx_g1, false)?;
    let mut c11 = run_cell(&pgx_g1, true)?;

    let activation = |cell: &Value| {
        cell["activation_unrounded"].as_f64()
            .ok_or("missing treated clopidogrel PK response")
    };
    // The paired estimand is activation relative to an uninhibited normal
    // metabolizer in the same host. G0 itself may be a poor metabolizer.
    // Retain the original host values and age-dependent occupancy separately.
    let mut reference = None;
    let contrasts = if req.include_clopidogrel {
        let normal = if pgx_g0.cyp2c19_phenotype == "NM" {
            activation(&c00)?
        } else if pgx_g1.cyp2c19_phenotype == "NM" {
            activation(&c10)?
        } else {
            let (_, nm) = make_profile(&default_g0())?;
            activation(&run_cell(&nm, false)?)?
        };
        if !normal.is_finite() || normal <= 0.0 {
            return Err("invalid age-matched activation reference".into());
        }
        reference = Some(normal);
        for cell in [&mut c00, &mut c01, &mut c10, &mut c11] {
            let raw = activation(cell)?;
            let fold = raw / normal;
            cell["host_activation_unrounded"] = json!(raw);
            cell["host_active_metabolite_fold"] = cell["active_metabolite_fold"].take();
            cell["activation_unrounded"] = json!(fold);
            cell["active_metabolite_fold"] = json!((fold * 1000.0).round() / 1000.0);
        }
        let (y00, y01) = (activation(&c00)?, activation(&c01)?);
        let (y10, y11) = (activation(&c10)?, activation(&c11)?);

        let g_at_m0 = y10 - y00;
        let g_at_m1 = y11 - y01;
        let m_at_g0 = y01 - y00;
        let m_at_g1 = y11 - y10;
        let additive_interaction = y11 - y10 - y01 + y00;
        let ratio_interaction = if y10 > 0.0 && y01 > 0.0 {
            Some((y11 * y00) / (y10 * y01))
        } else {
            None
        };
        json!({
            "defined": true,
            "y00": y00,
            "y01": y01,
            "y10": y10,
            "y11": y11,
            "live_pk_barrier": {
                "y00": c00["active_metabolite_fold"], "y01": c01["active_metabolite_fold"],
                "y10": c10["active_metabolite_fold"], "y11": c11["active_metabolite_fold"]
            },
            "G_given_M0": g_at_m0,
            "G_given_M1": g_at_m1,
            "M_given_G0": m_at_g0,
            "M_given_G1": m_at_g1,
            "marginal_G": 0.5 * (g_at_m0 + g_at_m1),
            "marginal_M": 0.5 * (m_at_g0 + m_at_g1),
            "additive_interaction_GxM": additive_interaction,
            "ratio_interaction": ratio_interaction,
        })
    } else {
        json!({
            "defined": false,
            "reason": "no_clopidogrel_treatment_zero_activation_ratios_undefined",
            "G_given_M0": Value::Null,
            "M_given_G0": Value::Null,
            "additive_interaction_GxM": Value::Null,
            "ratio_interaction": Value::Null,
        })
    };

    Ok(json!({
        "schema": "kc_pgx_paired_contrast_v1",
        "ageing_senescence": age,
        "activation_reference": {
            "basis": "same_age_CYP2C19_NM_without_omeprazole",
            "host_activation_unrounded": reference,
        },
        "subject": req.subject,
        "person_id": req.person_id,
        "g0_resolved": res_g0.genes["CYP2C19"],
        "g1_resolved": res_g1.genes["CYP2C19"],
        "cells": {
            "G0_M0": c00,
            "G0_M1": c01,
            "G1_M0": c10,
            "G1_M1": c11,
        },
        "contrasts": contrasts,
        "external_comparator_disclosure": {
            "source": "Mega et al. 2009 NEJM PMID 19106084",
            "healthy_pk_n": 162,
            "healthy_carrier_vs_noncarrier_active_metabolite_ratio": 0.676,
            "clinical_outcome_cohort_n": 1477,
            "note": "Development reference only; a single 2x2 synthetic cell contrast does not replicate Mega's mixed carrier group weights without matching genotype composition, assay, and sampling window.",
        },
        "provenance_pmids": LEGACY_PMIDS,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cyp2c19_all_10_reviewed_diplotypes_order_invariance_and_rm_um_distinction() {
        let alleles = [1u32, 2, 3, 17];
        let mut seen = 0usize;
        for &a in &alleles {
            for &b in &alleles {
                let forward = translate_cyp2c19_diplotype(a, b).unwrap();
                let reverse = translate_cyp2c19_diplotype(b, a).unwrap();
                assert_eq!(forward, reverse, "allele order must be invariant for *{a}/*{b}");
                if a <= b {
                    seen += 1;
                }
            }
        }
        assert_eq!(seen, 10);
        // RM vs UM must have distinct display codes while sharing RM_UM_shared bucket & 1.35 scale!
        let rm = translate_cyp2c19_diplotype(1, 17).unwrap();
        let um = translate_cyp2c19_diplotype(17, 17).unwrap();
        assert_eq!(rm, ("RM", "RM_UM_shared", 1.35));
        assert_eq!(um, ("UM", "RM_UM_shared", 1.35));
        assert_ne!(rm.0, um.0);
        // Unsupported allele *99 -> None (never NM!)
        assert_eq!(translate_cyp2c19_diplotype(1, 99), None);
    }

    #[test]
    fn inherited_namespace_isolated_from_expression_and_contradictory_calls_unresolved() {
        let base_call = GeneticCall {
            person_id: "p1".into(),
            profile_version: "v1".into(),
            gene: "cyp2c19".into(),
            species: "human".into(),
            assembly: Some("GRCh38".into()),
            reference_or_star_allele_version: Some(CYP2C19_MAPPING_VERSION.into()),
            raw_call: Some(" *17 / *2 ".into()),
            alleles: vec![],
            measured_factor_activity_pct: None,
            copy_number: Some(2),
            phase: PhaseStatus::ExplicitlyResolvedDiplotype,
            method: "panel".into(),
            confidence: 0.99,
            quality_status: QualityStatus::Pass,
            source: "labA".into(),
            observed_at_us: 0,
            known_at_us: 0,
            call_status: CallStatus::Called,
            supplied_phenotype: None,
            locus_id: None,
            strand_confirmed: None,
        };
        let mut expr = BTreeMap::new();
        expr.insert("CYP2C19".into(), 4.0);
        let prof = GeneticProfile {
            person_id: "p1".into(),
            subject: "female_ref".into(),
            profile_version: "v1".into(),
            inherited_calls: vec![base_call.clone()],
            somatic_changes: BTreeMap::from([("EGFR".into(), "L858R".into())]),
            experimental_expression_folds: expr,
            drug_modified_activities: BTreeMap::new(),
        };
        let r = resolve(&prof).unwrap();
        assert_eq!(r.genes["CYP2C19"].canonical_diplotype.as_deref(), Some("*2/*17"));
        assert_eq!(r.genes["CYP2C19"].phenotype.as_deref(), Some("IM"));
        assert_eq!(r.genes["CYP2C19"].scale, Some(0.55));

        // Contradictory independent call -> unresolved & blocks as_pgx!
        let mut conflict_call = base_call.clone();
        conflict_call.raw_call = Some("*1/*1".into());
        conflict_call.source = "labB".into();
        let mut prof_c = prof.clone();
        prof_c.inherited_calls.push(conflict_call);
        let rc = resolve(&prof_c).unwrap();
        assert!(!rc.genes["CYP2C19"].resolved);
        assert!(as_pgx(&rc, &["CYP2C19".into()]).is_err());
    }

    #[test]
    fn all_7_expanded_inherited_panels_resolve_and_fail_closed() {
        let mk = |gene: &str, raw: &str| GeneticCall {
            person_id: "p_all7".into(),
            profile_version: "v2".into(),
            gene: gene.into(),
            species: "human".into(),
            assembly: Some("GRCh38".into()),
            reference_or_star_allele_version: Some(EXTENDED_PANEL_MAPPING_VERSION.into()),
            raw_call: Some(raw.into()),
            alleles: vec![],
            measured_factor_activity_pct: None,
            copy_number: Some(2),
            phase: PhaseStatus::ExplicitlyResolvedDiplotype,
            method: "wgs_panel".into(),
            confidence: 0.995,
            quality_status: QualityStatus::Pass,
            source: "clinical_lab".into(),
            observed_at_us: 0,
            known_at_us: 0,
            call_status: CallStatus::Called,
            supplied_phenotype: None,
            locus_id: None,
            strand_confirmed: None,
        };
        let cases = [
            ("CYP2D6", "*4/*4", "PM", "pgx_drug_metabolism"),
            ("SLCO1B1", "*5/*5", "poor_function", "pgx_drug_metabolism"),
            ("TPMT", "*1/*3A", "IM", "pgx_drug_metabolism"),
            ("NUDT15", "*3/*3", "PM", "pgx_drug_metabolism"),
            ("DPYD", "*1/*2A", "IM", "pgx_drug_metabolism"),
            ("ABCB1", "TT", "reduced_efflux", "drug_transporters"),
            ("ABCG2", "AA", "poor_function", "drug_transporters"),
            ("MYH7", "R403Q", "sarcomeric_hcm_hypercontractile", "inherited_cardiomyopathy"),
            ("MYBPC3", "het_truncating", "sarcomeric_hcm_haploinsufficiency", "inherited_cardiomyopathy"),
            ("TTN", "ttntv_a_band", "dilated_cardiomyopathy_risk", "inherited_cardiomyopathy"),
            ("KCNQ1", "lqt1_lof", "lqt1_iks_loss_of_function", "cardiac_electrophysiology"),
            ("KCNH2", "lqt2_lof", "lqt2_ikr_herg_loss_of_function", "cardiac_electrophysiology"),
            ("SCN5A", "brugada_lof", "brugada_peak_ina_loss_of_function", "cardiac_electrophysiology"),
            ("PKD1", "truncating", "adpkd_pkd1_truncating", "inherited_kidney_disease"),
            ("PKD2", "pathogenic", "adpkd_pkd2_milder", "inherited_kidney_disease"),
            ("APOL1", "G1/G2", "high_risk_podocytopathy_ckd", "inherited_kidney_disease"),
            ("BRCA1", "pathogenic", "hereditary_hboc_predisposition", "hereditary_cancer_predisposition"),
            ("BRCA2", "pathogenic", "hereditary_hboc_predisposition", "hereditary_cancer_predisposition"),
            ("MLH1", "pathogenic", "lynch_syndrome_predisposition", "hereditary_cancer_predisposition"),
            ("MSH2", "pathogenic", "lynch_syndrome_predisposition", "hereditary_cancer_predisposition"),
            ("APC", "classic_fap", "classic_fap_colorectal_polyposis", "hereditary_cancer_predisposition"),
            ("HBB", "HbSS", "sickle_cell_disease", "inherited_blood_and_bone"),
            ("F5", "R506Q_het", "factor_v_leiden_heterozygous", "inherited_blood_and_bone"),
            ("F8", "severe", "severe_haemophilia_a", "inherited_blood_and_bone"),
            ("F9", "moderate", "moderate_haemophilia_b", "inherited_blood_and_bone"),
            ("COL1A1", "oi_type_1", "osteogenesis_imperfecta_type1", "inherited_blood_and_bone"),
            ("COL1A2", "oi_type_3_4", "osteogenesis_imperfecta_structural", "inherited_blood_and_bone"),
            ("LRP5", "hbm_gof", "high_bone_mass_wnt_gof", "inherited_blood_and_bone"),
        ];
        let prof = GeneticProfile {
            person_id: "p_all7".into(),
            subject: "female_ref".into(),
            profile_version: "v2".into(),
            inherited_calls: cases.iter().map(|(g, raw, _, _)| mk(g, raw)).collect(),
            somatic_changes: BTreeMap::from([("TP53".into(), "R175H".into())]),
            experimental_expression_folds: BTreeMap::from([("BRCA1".into(), 0.2)]),
            drug_modified_activities: BTreeMap::from([("CYP2D6".into(), 0.1)]),
        };
        let resolved = resolve(&prof).unwrap();
        assert_eq!(resolved.genes.len(), 28);
        for (gene, _, want_pheno, want_panel) in cases {
            let tr = &resolved.genes[gene];
            assert!(tr.resolved, "{gene} failed to resolve: {:?}", tr.ambiguity_reason);
            assert_eq!(tr.phenotype.as_deref(), Some(want_pheno), "{gene}");
            assert_eq!(tr.panel.as_deref(), Some(want_panel), "{gene}");
            assert!(tr.clinical_effects.is_some(), "{gene} missing clinical_effects");
            assert!(!tr.pmids.is_empty(), "{gene} missing pmids");
        }
        // CYP2D6 UM via duplication copy_number=3
        let mut um_call = mk("CYP2D6", "*1/*1");
        um_call.copy_number = Some(3);
        let um_res = resolve(&GeneticProfile {
            person_id: "p_all7".into(),
            subject: "male_ref".into(),
            profile_version: "v2".into(),
            inherited_calls: vec![um_call],
            ..Default::default()
        })
        .unwrap();
        assert_eq!(um_res.genes["CYP2D6"].phenotype.as_deref(), Some("UM"));
        let pgx = as_pgx(&um_res, &["CYP2D6".into()]).unwrap();
        assert_eq!(pgx.cyp2d6, "UM");

        // Catalog reports 31 genes across 7 panels (10 inherited-only)
        let cat = inherited_panel_catalog();
        assert_eq!(cat["gene_count"], 31);
        assert_eq!(cat["inherited_only_gene_count"], 10);
        assert_eq!(cat["genes"].as_array().unwrap().len(), 31);
    }
}
