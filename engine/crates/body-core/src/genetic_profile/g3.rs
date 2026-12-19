//! Opt-in, directional inherited physiology. No research graph or PGx weights.
//! raw_call encodes a reviewed functional CLASS, never a free-text variant,
//! expression fold, inferred phenotype, penetrance or treatment recommendation.
use super::{resolve, GeneticCall, GeneticProfile, PhaseStatus, ResolvedGeneTranslation};
use crate::{iron_heme::OxidantChallenge, living_body::LivingBodyRequest};
use serde::Deserialize;
use serde_json::json;

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Experiment {
    pub profile: GeneticProfile,
    pub oxidant: Option<OxidantChallenge>,
    /// Independent sensitivity inputs. Omission selects the illustrative midpoint.
    #[serde(default, deserialize_with = "deficit")]
    pub pk_r_deficit_01: Option<f64>,
    #[serde(default, deserialize_with = "deficit")]
    pub membrane_survival_deficit_01: Option<f64>,
    #[serde(default)]
    pub splenectomized: bool,
    /// Quantitative type-I PLG challenge fraction. Never derived from a nondetect.
    #[serde(default, deserialize_with = "deficit")]
    pub plg_residual_01: Option<f64>,
    #[serde(default, deserialize_with = "deficit")]
    pub gardos_survival_deficit_01: Option<f64>,
    pub btk_prechallenge: Option<PrechallengeCells>,
}

/// Observed counts in the same assay and age stratum. Times are minutes
/// relative to the start of the challenge window. No OD-to-cell conversion.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrechallengeCells {
    pub eligible_naive_cells_per_ul: f64,
    pub reference_cells_per_ul: f64,
    pub observed_min: f64,
    pub known_min: f64,
}

impl PrechallengeCells {
    fn fraction(&self) -> Result<f64, String> {
        if !self.observed_min.is_finite()
            || !self.known_min.is_finite()
            || self.observed_min >= 0.0
            || self.observed_min > self.known_min
            || self.known_min > 0.0
            || !self.reference_cells_per_ul.is_finite()
            || self.reference_cells_per_ul <= 0.0
            || !(0.0..=self.reference_cells_per_ul).contains(&self.eligible_naive_cells_per_ul)
        {
            return Err(
                "BTK needs a matched eligible B-cell measurement known before challenge".into(),
            );
        }
        Ok(self.eligible_naive_cells_per_ul / self.reference_cells_per_ul)
    }
}

fn deficit<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Option<f64>, D::Error> {
    let v = f64::deserialize(d)?;
    if !(0.0..=1.0).contains(&v) {
        return Err(serde::de::Error::custom(
            "experimental fraction must be within 0..=1",
        ));
    }
    Ok(Some(v))
}

#[derive(Clone, Copy)]
pub(super) struct Evidence {
    locus: &'static str,
    owner: &'static str,
    pmids: &'static [&'static str],
}

pub(super) fn evidence(gene: &str) -> Option<Evidence> {
    let (locus, owner, pmids): (_, _, &[&str]) = match gene {
        "SERPINC1" => (
            "HGNC:775",
            "coagulation",
            &["28317092", "36624481", "30721820"],
        ),
        "CASR" => (
            "HGNC:1514",
            "bone_mineral",
            &["32386559", "35356007", "11136551", "20501971"],
        ),
        "G6PD" => (
            "HGNC:4057",
            "iron_heme",
            &["28749773", "33879156", "28170391", "30206300"],
        ),
        "HCN4" => (
            "HGNC:16882",
            "autonomic",
            &["25145517", "28465117", "29349559"],
        ),
        "CYP27B1" => (
            "HGNC:2606",
            "bone_mineral",
            &["20534770", "22588163", "26132292"],
        ),
        "PKLR" => ("HGNC:9020", "iron_heme", &["29549173", "31974203"]),
        "ANK1" => (
            "HGNC:492",
            "iron_heme",
            &["1702027", "31723846", "37280519", "18641031"],
        ),
        "SPTB" => (
            "HGNC:11274",
            "iron_heme",
            &["33943044", "31723846", "37280519", "18641031"],
        ),
        "DNAH5" => (
            "HGNC:2950",
            "systemic_homeostasis_t2.airway_clearance",
            &["15750039", "38076675", "41561107"],
        ),
        "PLG" => (
            "HGNC:9071",
            "coagulation",
            &["16849641", "31469483", "29321155", "40099460", "26340456"],
        ),
        "KCNN4" => (
            "HGNC:6293",
            "iron_heme",
            &[
                "26148990", "28496185", "30655378", "33519508", "36864026", "41407458", "36003639",
            ],
        ),
        "BTK" => (
            "HGNC:1133",
            "humoral_immune",
            &[
                "27512878", "11102984", "9780159", "34669144", "38132279", "35934578", "40571245",
            ],
        ),
        "HFE" => (
            "HGNC:4886",
            "iron_v2",
            &["18199861", "25311314", "21173098"],
        ),
        "HJV" => (
            "HGNC:4887",
            "iron_v2",
            &["14647275", "21748766", "30389309"],
        ),
        "TFR2" => ("HGNC:11762", "iron_v2", &["21173098", "22460705"]),
        "TMPRSS6" => ("HGNC:16517", "iron_v2", &["18408718", "27643674"]),
        "PHEX" => ("HGNC:8918", "iron_v2", &["24325979", "17086194"]),
        "FGF23" => ("HGNC:3680", "iron_v2", &["21880793", "17086194"]),
        _ => return None,
    };
    Some(Evidence {
        locus,
        owner,
        pmids,
    })
}

// Unresolved calls keep provenance but cannot reach the module inputs.
pub(super) fn translate(
    mut tr: ResolvedGeneTranslation,
    evidence: Evidence,
    call: &GeneticCall,
    subject: &str,
) -> ResolvedGeneTranslation {
    tr.panel = Some("experimental_g3".into());
    tr.mapping_version = "g3_functional_classes_v1".into();
    tr.model_version = "illustrative_g3_v1".into();
    tr.evidence_tier = Some("experimental_direction_only".into());
    tr.pmids = evidence.pmids.iter().map(|p| p.to_string()).collect();
    if evidence.owner == "iron_v2" {
        tr.panel = Some("experimental_u1".into());
        tr.mapping_version = "iron_v2_classes_v1".into();
        tr.model_version = "illustrative_u1".into();
        tr.evidence_tier = Some(
            if matches!(tr.gene.as_str(), "HJV" | "TFR2") {
                "G2_research_only"
            } else {
                "conditional_direction_only"
            }
            .into(),
        );
    }
    let male_x = matches!(tr.gene.as_str(), "G6PD" | "BTK" | "PHEX") && subject == "male_ref";
    if call.strand_confirmed != Some(true)
        || call
            .assembly
            .as_deref()
            .is_some_and(|a| !matches!(a, "GRCh37" | "GRCh38"))
        || call.copy_number != Some(if male_x { 1 } else { 2 })
        || !matches!(
            call.phase,
            PhaseStatus::Phased | PhaseStatus::ExplicitlyResolvedDiplotype
        )
        || call
            .locus_id
            .as_deref()
            .is_some_and(|id| id != evidence.locus)
        || call.supplied_phenotype.is_some()
        || !call.alleles.is_empty()
    {
        tr.ambiguity_reason = Some("unresolved_g3_locus_phase_dosage_or_encoding".into());
        return tr;
    }
    let raw = call
        .raw_call
        .as_deref()
        .unwrap_or("")
        .trim()
        .to_ascii_lowercase();
    let accepted = match (tr.gene.as_str(), raw.as_str()) {
        (_, "ref") => true,
        ("SERPINC1", "heterozygous_type_i_deficiency") => true,
        ("CASR", "heterozygous_fhh1_lof" | "heterozygous_adh1_gof") => true,
        ("HCN4", "heterozygous_sinus_lof") => true,
        ("CYP27B1", "biallelic_null" | "heterozygous_carrier") => true,
        // Confirmed erythroid PK-R deficiency in trans, never liver-only PK-L.
        ("PKLR", "biallelic_erythroid_deficiency" | "heterozygous_carrier") => true,
        // Dominant loss with confirmed spherocytosis only. No HE/HPP inference.
        ("ANK1" | "SPTB", "heterozygous_hs") => true,
        // Severe biallelic loss includes independently established immotility.
        ("DNAH5", "biallelic_severe_oda_loss" | "heterozygous_carrier") => true,
        // Pre-adjudicated quantitative deficiency, not a qualitative PLG defect.
        ("PLG", "biallelic_quantitative_type_i_deficiency" | "heterozygous_carrier") => true,
        ("KCNN4", "heterozygous_r352h_gof_confirmed_haemolysis") => true,
        ("BTK", "hemizygous_severe_xla") => male_x,
        ("BTK", "biallelic_null_xla" | "heterozygous_carrier") => !male_x,
        ("HFE", "c282y/c282y" | "c282y/+") => true,
        ("HJV" | "TFR2" | "TMPRSS6", "biallelic_lof" | "heterozygous_carrier") => true,
        ("FGF23", "heterozygous_adhr_cleavage_resistant") => true,
        ("PHEX", "hemizygous_xlh_lof") => male_x,
        ("PHEX", "heterozygous_xlh_lof") => !male_x,
        ("G6PD", "hemizygous_deficient") => male_x,
        ("G6PD", "homozygous_deficient" | "heterozygous_mosaic") => !male_x,
        _ => false,
    };
    if !accepted {
        return tr;
    }
    tr.classification_source = "adjudicated_functional_class".into();
    tr.resolved = true;
    tr.ambiguity_reason = None;
    tr.canonical_diplotype = Some(raw.clone());
    tr.phenotype = Some(raw);
    let scope = match tr.gene.as_str() {
        "PLG" => "Only a quantitative preformed fibrin challenge. No VTE prediction.",
        "KCNN4" => "Confirmed haemolysis only. Normal MCHC does not exclude it. Splenectomy rescue blocked due to DHS thrombosis concern.",
        "BTK" => "XLA precursor challenge requires measured eligible cells. No GH, infection or serostatus inference.",
        _ => "Requires explicit experimental_g3 in living_body_step. No event-rate or dose inference.",
    };
    tr.clinical_effects = Some(json!({
        "owner": evidence.owner, "hgnc": evidence.locus, "scale_evidence": "illustrative",
        "scope": if evidence.owner=="iron_v2" {
            "Inherited class modifies constitutive iron_v2. Sensitivity only, no patient prediction."
        } else { scope }
    }));
    tr
}

impl Experiment {
    pub(crate) fn bind(self, req: &mut LivingBodyRequest) -> Result<(), String> {
        if self.profile.subject != req.subject {
            return Err("experimental_g3 requires a matching single reference subject".into());
        }
        for call in &self.profile.inherited_calls {
            let symbol = call.gene.trim().to_ascii_uppercase();
            if super::blocked_alias(&symbol) {
                return Err(format!("blocked G3 raw alias {symbol}"));
            }
            if matches!(symbol.as_str(), "PLG" | "KCNN4" | "BTK") && call.known_at_us > 0 {
                return Err(format!("{symbol} must be known at the challenge origin"));
            }
        }
        let resolved = resolve(&self.profile)?;
        if self.oxidant.is_some() && !resolved.genes.contains_key("G6PD") {
            return Err("experimental oxidant requires an explicit G6PD class".into());
        }
        let mut gardos = false;
        let mut plg = false;
        let mut xla = false;
        let mut pk_r = false;
        let mut membrane = false;
        for (gene, tr) in resolved.genes {
            if !tr.resolved || evidence(&gene).is_none() {
                return Err(format!("experimental_g3 unresolved or unsupported {gene}"));
            }
            let class = tr
                .canonical_diplotype
                .as_deref()
                .ok_or("missing G3 class")?;
            // Bind the same resolved classes that drive physiology, only after
            // the G3 alias, subject and provenance checks have succeeded.
            if !matches!(class, "ref" | "heterozygous_carrier" | "c282y/+") {
                req.bound_genetics.push(format!("g3:{gene}={class}"));
            }
            match gene.as_str() {
                "HFE" | "TMPRSS6" | "HJV" | "TFR2" | "FGF23" | "PHEX" => {
                    let u = req.iron_v2.get_or_insert_with(|| Box::new(
                        crate::iron_heme::flux::Input::basal()
                    ));
                    if !u.active {
                        return Err("explicitly disabled iron challenge conflicts with functional class".into());
                    }
                    u.bind(&gene, class)?;
                }
                "SERPINC1" => {
                    req.coagulation.enabled = true;
                    req.coagulation.type_i_at_deficiency = class != "ref";
                }
                "HCN4" => {
                    req.autonomic.enabled = true;
                    req.autonomic.hcn4_sinus_lof = class != "ref";
                }
                "G6PD" => {
                    let status=match tr.phenotype.as_deref(){
                        Some("Deficient"|"Deficient with CNSHA") if req.subject=="male_ref"=>"hemizygous_deficient",
                        Some("Deficient"|"Deficient with CNSHA")=>"homozygous_deficient",
                        Some("Variable")=>"heterozygous_mosaic",
                        Some("Normal")=>"ref",
                        _=>class,
                    };
                    req.iron_heme.bind_g6pd(status, self.oxidant)?;
                }
                "PLG" => plg = class == "biallelic_quantitative_type_i_deficiency",
                "KCNN4" => gardos = class == "heterozygous_r352h_gof_confirmed_haemolysis",
                "BTK" => xla = matches!(class, "hemizygous_severe_xla" | "biallelic_null_xla"),
                "PKLR" => pk_r = class == "biallelic_erythroid_deficiency",
                "ANK1" | "SPTB" => membrane |= class == "heterozygous_hs",
                "DNAH5" => {
                    if class == "biallelic_severe_oda_loss" {
                        req.systemic_homeostasis_t2
                            .airway_clearance
                            .bind_immotile_oda();
                    }
                }
                "CASR" => {
                    req.bone_mineral.casr_shift = Some(match class {
                        "heterozygous_fhh1_lof" => 1,
                        "heterozygous_adh1_gof" => -1,
                        _ => 0,
                    })
                }
                "CYP27B1" => req.bone_mineral.cyp27b1_null = class == "biallelic_null",
                _ => return Err("unsupported G3 gene".into()),
            }
        }
        if plg != self.plg_residual_01.is_some() {
            return Err(
                "plg_residual_01 and confirmed biallelic quantitative PLG loss must be paired"
                    .into(),
            );
        }
        if let Some(residual) = self.plg_residual_01 {
            req.coagulation.bind_type_i_plg(residual)?;
        }
        if xla != self.btk_prechallenge.is_some() {
            return Err("severe XLA and btk_prechallenge phenotype must be paired".into());
        }
        if let Some(cells) = self.btk_prechallenge {
            req.humoral_immune.bind_btk_fraction(cells.fraction()?)?;
        }
        if gardos && self.splenectomized {
            return Err("KCNN4: HS splenectomy rescue contraindicated in this challenge (DHS thrombosis warning)".into());
        }
        if !gardos && self.gardos_survival_deficit_01.is_some() {
            return Err(
                "gardos_survival_deficit_01 requires confirmed haemolytic KCNN4 activation".into(),
            );
        }
        if !pk_r && self.pk_r_deficit_01.is_some() {
            return Err("pk_r_deficit_01 requires biallelic erythroid PKLR deficiency".into());
        }
        if !membrane && (self.membrane_survival_deficit_01.is_some() || self.splenectomized) {
            return Err("membrane modifiers require dominant ANK1 or SPTB spherocytosis".into());
        }
        req.iron_heme.bind_chronic_loss(
            if pk_r {
                self.pk_r_deficit_01.unwrap_or(0.5)
            } else {
                0.0
            },
            if membrane {
                self.membrane_survival_deficit_01.unwrap_or(0.5)
            } else {
                0.0
            },
            self.splenectomized,
            if gardos {
                self.gardos_survival_deficit_01.unwrap_or(0.5)
            } else {
                0.0
            },
        );
        Ok(())
    }
}
