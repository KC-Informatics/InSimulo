//! First-principles closed-loop clinical physiology & PK -> vascular-barrier -> target-occupancy engine
//! (pure Rust, zero RNG, zero external runtime APIs, zero fitting to held-out clinical trial tables).
//!
//! Live NCBI PubMed XML-verified mixed clinical, observational, experimental and review evidence:
//! - Rowland, Benet & Graham 1973 J Pharmacokinet Biopharm (PMID 4764426, theoretical/PK): Well-stirred hepatic clearance.
//! - Verbeeck 2008 Eur J Clin Pharmacol (PMID 18762933, review): Hepatic dysfunction, albumin binding & CL_int.
//! - Bricker, Morrin & Kime 1960 Am J Med (PMID 13804370, clinical/experimental): Intact nephron hypothesis (CL_R ~ GFR).
//! - Zanger & Schwab 2013 Pharmacol Ther (PMID 23333322, review): CYP2D6 / CYP3A4 pharmacogenomic variability.
//! - Shah & Betts 2013 MAbs (PMID 23406896, cross-species PK synthesis): mAb brain-to-plasma tissue distribution (~0.351%);
//!   conversion to unbound `Kp,uu`, GBM leakiness increment, and `bbb_cns_potency_factor` multipliers are illustrative model assumptions.
//! - Bostrom, Hammarlund-Udenaes & Simonsson 2008 Anesthesiology (PMID 18292687, experimental): Unbound brain Kp,uu concept.
//! - Severinghaus 1979 J Appl Physiol (PMID 35496, human physiology): O2-Hb dissociation (`crate::gen::oxygen::hill_so2`).
//! - Jelkmann 2011 J Physiol (PMID 21078592, review): Hypoxia- & kidney-regulated EPO production.
//! - Holford & Sheiner 1981 Clin Pharmacokinet (PMID 7032803, review): Hill-Langmuir Emax PK/PD occupancy.
//!
//! Note: Contextual anatomical/physiological citations in `drugflow.rs` (e.g. Denic 2017 PMID 28614683,
//! Johnson 2010 PMID 20170207) provide organ-scale context and do NOT validate the illustrative partition
//! interpolation or hardcoded multipliers below.
//!
//! Scope: Illustrative mechanistic biophysics and pharmacokinetic scaling grounded in established
//! first-principles equations — NOT clinical dosing, therapeutic drug monitoring, or patient prognosis.

use crate::gen::drugflow::{DrugParams, PkInput};
use crate::gen::oxygen::{blood_o2_content, hill_so2};
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::BTreeMap;

pub const PK_BARRIER_PMIDS: [&str; 10] = [
    "4764426",  // Rowland, Benet & Graham 1973 (well-stirred clearance)
    "18762933", // Verbeeck 2008 (hepatic dysfunction & albumin)
    "13804370", // Bricker et al. 1960 (intact nephron hypothesis)
    "23333322", // Zanger & Schwab 2013 (CYP2D6/CYP3A4 pharmacogenomics)
    "23406896", // Shah & Betts 2013 (mAb brain/plasma tissue distribution ~0.351%; Kp,uu conversion is illustrative)
    "18292687", // Bostrom et al. 2008 (unbound brain Kp,uu)
    "35496",    // Severinghaus 1979 (O2-Hb Hill curve)
    "21078592", // Jelkmann 2011 (EPO regulation)
    "7032803",  // Holford & Sheiner 1981 (Emax PK/PD)
    "24552317", // Gilbert et al. 2014 NEJM (RTOG 0825 bevacizumab GBM endothelial VEGF)
];

/// Live NCBI PubMed XML-verified mixed clinical/experimental/review DDI references (0 retractions).
/// Note: Numerical inhibition/induction coefficients below (including intestinal P-gp scaling) are
/// illustrative mechanistic assumptions; Ohyama 2000 (PMID 10718780) assayed microsomes from
/// CYP-expressing B-lymphoblastoid cell lines (not human liver microsomes) and reported DEA-mediated
/// CYP2D6 inhibition, which is intentionally omitted in this bounded amiodarone perpetrator entry
/// (amiodarone does not modulate CYP2D6 substrates such as metoprolol here).
pub const DDI_PMIDS: [&str; 7] = [
    "24569517", // Sager et al. 2014 Clin Pharmacol Ther (in vitro/PBPK: fluoxetine/norfluoxetine CYP2D6 probe substrates)
    "29575226", // Bahar et al. 2018 Pharmacoepidemiol Drug Saf (human cohort: metoprolol + fluoxetine discontinuation/dose change)
    "11936570", // Amsden et al. 2002 J Clin Pharmacol (human Phase I trial: clarithromycin + atorvastatin)
    "22777148", // Quinney et al. 2013 Eur J Clin Pharmacol (human clinical trial: clarithromycin gut-wall & hepatic CYP3A)
    "29381826", // Vishwanathan et al. 2018 Br J Clin Pharmacol (human Phase I trial: rifampicin + osimertinib)
    "12882588", // Niemi et al. 2003 Clin Pharmacokinet (review: rifampicin clinical PK interactions)
    "10718780", // Ohyama et al. 2000 Br J Clin Pharmacol (CYP-expressing B-lymphoblastoid cell line microsomes: amiodarone/DEA CYP inhibition)
];

/// Live NCBI PubMed XML-verified PGx prodrug bioactivation & warfarin anticoagulant references (0 retractions).
pub const PGX_PRODRUG_WARFARIN_PMIDS: [&str; 8] = [
    "19106084", // Mega et al. 2009 NEJM (human PK/PD + TRITON-TIMI 38 cohort: CYP2C19 & clopidogrel)
    "35034351", // Lee et al. 2022 Clin Pharmacol Ther (CPIC Practice Guideline: CYP2C19 & clopidogrel)
    "18206732", // Gilard et al. 2008 JACC (human RCT, OCLA trial: omeprazole impairs clopidogrel antiplatelet effect)
    "19176635", // Juurlink et al. 2009 CMAJ (human population-based nested case-control study: PPI + clopidogrel interaction)
    "19228618", // IWPC / Klein et al. 2009 NEJM (human dose-estimation validation study; linked ErratumIn NEJM 2009;361(16):1613; does not validate instantaneous INR transform)
    "28198005", // Johnson et al. 2017 Clin Pharmacol Ther (CPIC Practice Guideline: CYP2C9/VKORC1 warfarin)
    "1563209",  // Heimark et al. 1992 Clin Pharmacol Ther (human clinical PK study: amiodarone + warfarin CYP2C9)
    "3665337",  // Heimark et al. 1987 Clin Pharmacol Ther (human clinical PK comparative study: rifampin + warfarin)
];

pub(crate) mod adult_pk;
mod enteric;

fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

fn default_custom_name() -> String {
    "custom_hypothesis_drug".to_owned()
}
fn default_cyp() -> String {
    "none".to_owned()
}
fn default_em() -> String {
    "EM".to_owned()
}
fn default_normal() -> String {
    "normal".to_owned()
}
fn default_one() -> f64 {
    1.0
}

/// Optional pharmacogenomic metabolizer & target-sensitivity profile (CYP2D6, CYP3A4, CYP2C19,
/// CYP2C9, VKORC1; Zanger & Schwab 2013 PMID 23333322; Mega 2009 PMID 19106084;
/// IWPC Klein 2009 PMID 19228618; CPIC Johnson 2017 PMID 28198005; CPIC Lee 2022 PMID 35034351).
/// All newly added fields default to `"EM"` / `"normal"` (`"GG"`) for 100% backward compatibility.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PharmacogenomicsInput {
    #[serde(default)]
    pub adult: AdultActivity,
    #[serde(default = "default_em")]
    pub cyp2d6: String, // "PM" | "IM" | "EM" | "UM"
    /// Optional resolved pair. Must agree with the phenotype; never inferred from it.
    #[serde(default)]
    pub cyp2d6_diplotype: Option<String>,
    #[serde(default = "default_one")]
    pub cyp3a4_activity: f64, // 0.2..=2.5 (1.0 = normal extensive metabolizer)
    #[serde(default = "default_em")]
    pub cyp2c19_phenotype: String, // "PM" | "IM" | "NM" ("EM" legacy alias) | "RM" | "UM"
    #[serde(default = "default_em")]
    pub cyp2c9_phenotype: String, // "PM" | "IM" | "NM" ("EM" legacy alias)
    /// Relative functional uptake, not a second AUC multiplier.
    #[serde(default = "default_one")]
    pub slco1b1_activity: f64,
    #[serde(default = "default_one")]
    pub cyp1a2_activity: f64,
    #[serde(default = "default_normal")]
    pub vkorc1_sensitivity: String, // "normal" ("GG") | "intermediate" ("GA") | "high" ("AA")
}

#[derive(Debug,Clone,Copy,Deserialize,serde::Serialize)]
#[serde(default,deny_unknown_fields)]
pub struct AdultActivity {
    pub cyp3a5:f64, pub vit_k:f64, pub nat2:f64, pub cyp2b6:f64,
    pub dpd:f64, pub tpmt:f64, pub nudt15:f64,
}
impl Default for AdultActivity {
    fn default()->Self { Self {cyp3a5:0., vit_k:1., nat2:1., cyp2b6:1., dpd:1., tpmt:1., nudt15:1.} }
}
impl Default for PharmacogenomicsInput {
    fn default() -> Self {
        Self {
            cyp2d6: "EM".to_owned(),
            cyp2d6_diplotype: None,
            adult:AdultActivity::default(),
            cyp3a4_activity: 1.0,
            cyp2c19_phenotype: "EM".to_owned(),
            cyp2c9_phenotype: "EM".to_owned(),
            slco1b1_activity: 1.0,
            cyp1a2_activity: 1.0,
            vkorc1_sensitivity: "normal".to_owned(),
        }
    }
}

impl PharmacogenomicsInput {
    fn gut_activity(&self,id:&str,mut gut:GutFirstPassInput)->GutFirstPassInput{
        let relative=match id{
            "midazolam"=>0.075,
            "tacrolimus"=>0.25/0.8, // same expression ratio as the extended probe
            _=>0.,
        };
        gut.gut_cyp3a4_scale += relative*self.adult.cyp3a5;
        gut
    }

    // Parent exposure and target-cell sensitivity have different owners.
    // NUDT15 acts on thioguanine nucleotides, never on parent clearance.
    pub(crate) fn marrow_scale(&self,id:&str)->f64 {
        let a=self.adult;
        let f=match id {
            "5-FU"=>0.1+0.9*a.dpd,
            "mercaptopurine"=>0.7+0.3*a.tpmt,
            _=>return 1.,
        };
        let bp=lookup_drug_biophysics(id).unwrap();
        let extraction=(1.-bp.f_renal)*bp.cl_total_healthy_ml_min/1450.;
        let fh=(1.-extraction)/(1.-extraction+extraction*f);
        let parent=1./(bp.f_renal+(1.-bp.f_renal)*f*fh);
        if id=="5-FU"{parent}else{parent*fh/(0.2+0.8*a.nudt15)}
    }

    pub fn validate_probe_activity(&self) -> Result<(), String> {
        let a=self.adult;
        if !matches!(a.cyp3a5,0.|1.|2.) || !(1.0..=1.1).contains(&a.vit_k)
            || !(0.0..=1.0).contains(&a.dpd)
            || [a.nat2,a.cyp2b6,a.tpmt,a.nudt15].iter().any(|x| !(0.0..=1.5).contains(x)) {
            return Err("invalid adult PGx activity or CYP3A5 copies".into());
        }
        if !(0.0..=3.0).contains(&self.slco1b1_activity)
            || !(0.0..=3.0).contains(&self.cyp1a2_activity) {
            return Err("slco1b1_activity and cyp1a2_activity must be within 0..=3".into());
        }
        Ok(())
    }

    pub(crate) fn metoprolol_scale(&self) -> Result<f64, String> {
        match &self.cyp2d6_diplotype {
            Some(pair) => crate::genetic_profile::metoprolol_scale(pair, &self.cyp2d6),
            None => self.cyp2d6_scale(),
        }
    }

    pub fn cyp2d6_scale(&self) -> Result<f64, String> {
        match self.cyp2d6.trim().to_ascii_uppercase().as_str() {
            "PM" => Ok(0.0),
            "IM" => Ok(0.5),
            "EM" | "" => Ok(1.0),
            "UM" => Ok(1.75),
            other => Err(format!(
                "unknown cyp2d6 phenotype '{other}' (expected PM, IM, EM, or UM)"
            )),
        }
    }

    /// Illustrative CYP2C19 activity multipliers grounded in Mega 2009 (PMID 19106084) & CPIC Lee 2022 (PMID 35034351).
    /// Preserves raw `EM` alias (normalized display `NM`) and distinct `RM` vs `UM` codes sharing `RM_UM_shared`.
    pub fn cyp2c19_resolved(&self) -> Result<(&'static str, &'static str, f64), String> {
        match self.cyp2c19_phenotype.trim().to_ascii_uppercase().as_str() {
            "PM" => Ok(("PM", "PM", 0.15)),
            "IM" => Ok(("IM", "IM", 0.55)),
            "EM" | "NM" | "" => Ok(("NM", "NM", 1.0)),
            "RM" => Ok(("RM", "RM_UM_shared", 1.35)),
            "UM" => Ok(("UM", "RM_UM_shared", 1.35)),
            other => Err(format!(
                "unknown cyp2c19_phenotype '{other}' (expected PM, IM, NM/EM, RM, or UM)"
            )),
        }
    }

    pub fn cyp2c19_scale(&self) -> Result<f64, String> {
        Ok(self.cyp2c19_resolved()?.2)
    }

    /// Illustrative CYP2C9 activity multipliers grounded in IWPC Klein 2009 (PMID 19228618) & CPIC Johnson 2017 (PMID 28198005).
    pub fn cyp2c9_scale(&self) -> Result<f64, String> {
        match self.cyp2c9_phenotype.trim().to_ascii_uppercase().as_str() {
            "PM" => Ok(0.25),
            "IM" => Ok(0.62),
            "EM" | "NM" | "" => Ok(1.0),
            other => Err(format!(
                "unknown cyp2c9_phenotype '{other}' (expected PM, IM, or EM)"
            )),
        }
    }

    /// Warfarin VKORC1 (-1639G>A) IC50 sensitivity multiplier (lower IC50 = greater anticoagulant sensitivity;
    /// IWPC Klein 2009 PMID 19228618; CPIC Johnson 2017 PMID 28198005).
    pub fn vkorc1_ic50_mult(&self) -> Result<f64, String> {
        match self.vkorc1_sensitivity.trim().to_ascii_lowercase().as_str() {
            "normal" | "gg" | "" => Ok(1.0),
            "intermediate" | "ga" | "ag" => Ok(0.68),
            "high" | "aa" => Ok(0.35),
            other => Err(format!(
                "unknown vkorc1_sensitivity '{other}' (expected normal/GG, intermediate/GA, or high/AA)"
            )),
        }
    }
}

/// Custom BYO hypothesis drug specification for first-principles PK, BBB/stroma barrier & occupancy testing.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CustomDrugSpec {
    #[serde(default = "default_custom_name")]
    pub name: String,
    pub mw_da: f64,
    pub log_p: f64,
    pub fu_p: f64,
    pub f_renal: f64,
    pub cl_int_ml_min: f64,
    #[serde(default = "default_cyp")]
    pub cyp_pathway: String, // "none" | "CYP3A4" | "CYP2D6" | "CYP2C9" | "CYP2C19"
    pub ic50_um: f64,
    pub dose_mg: f64,
    #[serde(default)]
    pub dosing_interval_days: Option<f64>,
    #[serde(default)]
    pub pgp_efflux: bool,
    #[serde(default)]
    pub kp_uu_bbb_override: Option<f64>,
    #[serde(default)]
    pub target_organ: Option<String>,
    #[serde(default)]
    pub route: Option<String>,
    #[serde(default)]
    pub targets: BTreeMap<String, f64>,
}

impl CustomDrugSpec {
    pub fn is_oral_route(&self) -> bool {
        if let Some(ref r) = self.route {
            matches!(r.trim().to_ascii_lowercase().as_str(), "oral" | "po")
        } else {
            self.mw_da < 15_000.0
        }
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.name.trim().is_empty() {
            return Err("custom_drug.name must not be empty".into());
        }
        if !self.mw_da.is_finite() || !(30.0..=500_000.0).contains(&self.mw_da) {
            return Err("custom_drug.mw_da must be within 30..=500000".into());
        }
        if !self.log_p.is_finite() || !(-6.0..=10.0).contains(&self.log_p) {
            return Err("custom_drug.log_p must be within -6..=10".into());
        }
        if !self.fu_p.is_finite() || !(0.0005..=1.0).contains(&self.fu_p) {
            return Err("custom_drug.fu_p must be within 0.0005..=1.0".into());
        }
        if !self.f_renal.is_finite() || !(0.0..=1.0).contains(&self.f_renal) {
            return Err("custom_drug.f_renal must be within 0..=1".into());
        }
        if !self.cl_int_ml_min.is_finite() || !(1.0..=500_000.0).contains(&self.cl_int_ml_min) {
            return Err("custom_drug.cl_int_ml_min must be within 1..=500000".into());
        }
        match self.cyp_pathway.trim().to_ascii_uppercase().as_str() {
            "NONE" | "CYP3A4" | "CYP2D6" | "CYP2C9" | "CYP2C19" => {}
            _ => {
                return Err(format!(
                    "unsupported custom_drug.cyp_pathway '{}' (expected 'none', 'CYP3A4', 'CYP2D6', 'CYP2C9', or 'CYP2C19')",
                    self.cyp_pathway
                ));
            }
        }
        if !self.ic50_um.is_finite() || !(1e-6..=10_000.0).contains(&self.ic50_um) {
            return Err("custom_drug.ic50_um must be within 1e-6..=10000".into());
        }
        if !self.dose_mg.is_finite() || !(0.001..=20_000.0).contains(&self.dose_mg) {
            return Err("custom_drug.dose_mg must be within 0.001..=20000".into());
        }
        if let Some(iv) = self.dosing_interval_days {
            if !iv.is_finite() || !(0.05..=90.0).contains(&iv) {
                return Err("custom_drug.dosing_interval_days must be within 0.05..=90".into());
            }
        }
        if let Some(kp) = self.kp_uu_bbb_override {
            if !kp.is_finite() || !(0.0..=5.0).contains(&kp) {
                return Err("custom_drug.kp_uu_bbb_override must be within 0..=5".into());
            }
        }
        if let Some(ref organ) = self.target_organ {
            if organ.trim().is_empty() {
                return Err("custom_drug.target_organ must not be empty when provided".into());
            }
        }
        if let Some(ref r) = self.route {
            match r.trim().to_ascii_lowercase().as_str() {
                "oral" | "po" | "iv" | "intravenous" => {}
                _ => {
                    return Err(format!(
                        "unsupported custom_drug.route '{}' (expected 'oral', 'po', 'iv', or 'intravenous'; omit for MW-inferred route)",
                        r
                    ));
                }
            }
        }
        for (gene, &fold) in &self.targets {
            if gene.trim().is_empty() {
                return Err("custom_drug.targets must not contain an empty gene key".into());
            }
            if !fold.is_finite() || fold <= 0.0 {
                return Err(format!(
                    "custom_drug.targets['{gene}'] fold must be finite and > 0"
                ));
            }
        }
        Ok(())
    }
}

/// Fixed-volume sensitivity only. Iron flux maintains erythrocyte Fe mass and
/// reports Hb at reference blood volume. A sampled Hb after trauma, donation or
/// replacement is a different observable, not another multiplier on that mass.
/// Use the same 1.34 mL O2/g Hb as the lung bus and the host Hill/dissolved
/// terms. The conventional comparator is paired with its own healthy reference
/// because the host's Hct proxy does not encode exactly 13.5/15 g/dL.
pub(crate) fn iron_reference_oxygen(
    male: bool,
    pao2_mmhg: f64,
    stock_hb_g_dl: f64,
) -> Option<(f64, f64)> {
    let reference = if male { 15.0 } else { 13.5 };
    if stock_hb_g_dl == reference
        || !stock_hb_g_dl.is_finite()
        || stock_hb_g_dl < 0.
        || !pao2_mmhg.is_finite()
        || pao2_mmhg < 0.
    {
        return None;
    }
    let dissolved = 100. * blood_o2_content(pao2_mmhg, 0.);
    let bound_per_g = 1.34 * hill_so2(pao2_mmhg);
    let stock = dissolved + bound_per_g * stock_hb_g_dl;
    let matched = dissolved + bound_per_g * reference;
    (stock.is_finite() && matched.is_finite()).then_some((stock, matched))
}

/// Necessary supply bound only. VO2 from the exercise protocol is a
/// requirement. Q is the pump feeding the cerebral exchange, not the
/// protocol's required output. Even complete extraction cannot cover a
/// positive gap. Missing flow or demand cannot establish a shortfall.
pub(crate) fn oxygen_supply_gap(
    ca_ml_dl: f64,
    flow_l_min: Option<f64>,
    demand_ml_min: Option<f64>,
) -> Option<(f64, f64)> {
    let (q, demand) = (flow_l_min?, demand_ml_min?);
    if ![ca_ml_dl, q, demand].iter().all(|x| x.is_finite() && *x >= 0.) {
        return None;
    }
    // Match the rounded arterial boundary and units of CerebralExchange.
    let delivery = (q * 1000.) * ca_ml_dl / 100.;
    (demand > delivery).then_some((delivery, demand - delivery))
}

/// Closed-loop clinical-unit physiological state derived from living-body organ states.
#[derive(Debug, Clone, Copy)]
pub struct ClosedLoopClinicalState {
    reference_male: bool,
    pub(crate) lean_ratio: f64,
    pub(crate) mass_ratio: f64,
    pub(crate) thyroid_turnover: f64,
    pub dlco_ml_min_mmhg: f64,
    pub pao2_mmhg: f64,
    pub sao2_pct: f64,
    pub epo_mu_ml: f64,
    pub hct_fraction: f64,
    pub arterial_o2_content_ml_dl: f64,
    pub blood_viscosity_mpa_s: f64,
    pub gfr_ml_min: f64,
    pub cl_renal_scale: f64,
    pub cl_hepatic_scale: f64,
    pub portal_flow_ml_min: f64,
    pub hepatic_blood_flow_ml_min: f64,
    pub albumin_g_dl: f64,
    pub flow_scale: f64,
    pub demand_scale: f64,
    pub core_temp_delta_c: f64,
    pub menstrual_pv_shift_pct: f64,
}

impl ClosedLoopClinicalState {
    // Incremental fat partition. The reference volume already encodes
    // sex and compound properties, so only scale the deviation from it.
    fn vd_scale(&self, log_p: f64) -> f64 {
        let lipid = log_p.max(0.) / (3. + log_p.max(0.));
        self.lean_ratio + lipid * (self.mass_ratio - self.lean_ratio)
    }

    /// Compute closed-loop clinical variables using `oxygen.rs` Severinghaus Hill curve.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate(
        is_male: bool,
        alveolar_integrity: f64,
        airway_fibrosis: f64,
        lvef_proxy_pct: f64,
        liver_total_scar: f64,
        kidney_egfr_ml_min: f64,
        baseline_egfr_scale: f64,
        tumour_hypoxia_factor: f64,
    ) -> Self {
        let dlco_ml_min_mmhg =
            (28.0 * alveolar_integrity * (1.0 - 0.25 * airway_fibrosis)).clamp(4.0, 32.0);
        let dlco_frac = (dlco_ml_min_mmhg / 28.0).clamp(0.15, 1.0);
        let hf_congestion = ((50.0 - lvef_proxy_pct).max(0.0) / 35.0).clamp(0.0, 1.0);
        let pao2_mmhg =
            (95.0 - 48.0 * (1.0 - dlco_frac).powf(1.15) - 6.0 * hf_congestion).clamp(38.0, 98.0);
        let sao2_pct = 100.0 * hill_so2(pao2_mmhg);

        let gfr_ml_min = (kidney_egfr_ml_min * baseline_egfr_scale).clamp(8.0, 130.0);
        let cl_renal_scale = (gfr_ml_min / 105.0).clamp(0.08, 1.30);

        // Jelkmann 2011 (PMID 21078592): hypoxia boosts EPO; severe CKD (<45 mL/min) impairs renal EPO synthesis
        let hypoxia_drive = ((90.0 - pao2_mmhg).max(0.0) / 25.0).clamp(0.0, 2.5);
        let renal_epo_cap = if gfr_ml_min < 45.0 {
            (0.30 + 0.70 * (gfr_ml_min / 45.0)).clamp(0.25, 1.0)
        } else {
            1.0
        };
        let epo_mu_ml =
            (10.0 * renal_epo_cap * (1.0 + 3.2 * hypoxia_drive.powf(1.2))).clamp(2.5, 120.0);

        let hct_base = if is_male { 0.44 } else { 0.40 };
        let hct_fraction = (hct_base * (0.72 + 0.28 * renal_epo_cap)
            + 0.14 * (hypoxia_drive / (0.80 + hypoxia_drive)))
            .clamp(0.24, 0.58);
        let arterial_o2_content_ml_dl = 100.0 * blood_o2_content(pao2_mmhg, hct_fraction);

        // Pries/Quemada empirical blood viscosity vs haematocrit [mPa*s]
        let blood_viscosity_mpa_s =
            (1.20 * (1.0 + 2.15 * hct_fraction / (1.0 - 0.85 * hct_fraction))).clamp(2.0, 9.5);

        // Verbeeck 2008 (PMID 18762933): cirrhosis lowers hepatic CL_int, portal blood flow & serum albumin
        let cl_hepatic_scale = (1.0 - 0.75 * liver_total_scar.powf(1.10)).clamp(0.22, 1.0);
        let portal_flow_ml_min = (1050.0 - 500.0 * liver_total_scar).clamp(520.0, 1050.0);
        let hepatic_blood_flow_ml_min = portal_flow_ml_min + 400.0;
        let albumin_g_dl = (4.3 - 1.8 * liver_total_scar.powf(1.15)).clamp(2.3, 4.3);

        let flow_scale = (lvef_proxy_pct / 60.0).clamp(0.25, 1.25);
        let demand_scale = tumour_hypoxia_factor.clamp(0.5, 2.5);

        Self {
            reference_male: is_male,
            lean_ratio: 1.,
            mass_ratio: 1.,
            thyroid_turnover: 1.,
            dlco_ml_min_mmhg,
            pao2_mmhg,
            sao2_pct,
            epo_mu_ml,
            hct_fraction,
            arterial_o2_content_ml_dl,
            blood_viscosity_mpa_s,
            gfr_ml_min,
            cl_renal_scale,
            cl_hepatic_scale,
            portal_flow_ml_min,
            hepatic_blood_flow_ml_min,
            albumin_g_dl,
            flow_scale,
            demand_scale,
            core_temp_delta_c: 0.0,
            menstrual_pv_shift_pct: 0.0,
        }
    }

    /// Evaluate closed-loop clinical variables with optional upstream whole-body ageing modifiers
    /// (Sections A3, A4, A9). When `age_mod` is `None`, delegates identically to `Self::evaluate`
    /// for 100% bit-exact disabled parity.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_with_ageing(
        is_male: bool,
        alveolar_integrity: f64,
        airway_fibrosis: f64,
        lvef_proxy_pct: f64,
        liver_total_scar: f64,
        kidney_egfr_ml_min: f64,
        baseline_egfr_scale: f64,
        tumour_hypoxia_factor: f64,
        age_mod: Option<crate::ageing_senescence::AgeingClinicalModifiers>,
    ) -> Self {
        let Some(m) = age_mod else {
            return Self::evaluate(
                is_male,
                alveolar_integrity,
                airway_fibrosis,
                lvef_proxy_pct,
                liver_total_scar,
                kidney_egfr_ml_min,
                baseline_egfr_scale,
                tumour_hypoxia_factor,
            );
        };

        // A3 Respiratory: apply Drel once to DLCO while computing disease decrement from unaged
        // DLCO fraction so normal age drift is NEVER double-counted into PaO2!
        let unaged_dlco =
            (28.0 * alveolar_integrity * (1.0 - 0.25 * airway_fibrosis)).clamp(4.0, 32.0);
        let unaged_dlco_frac = (unaged_dlco / 28.0).clamp(0.15, 1.0);
        let dlco_ml_min_mmhg = (unaged_dlco * m.dlco_rel).clamp(4.0, 32.0);
        let hf_congestion = ((50.0 - lvef_proxy_pct).max(0.0) / 35.0).clamp(0.0, 1.0);
        let pao2_mmhg = (m.pao2_healthy_mmhg
            - 48.0 * (1.0 - unaged_dlco_frac).powf(1.15)
            - 6.0 * hf_congestion)
            .clamp(38.0, 98.0);
        let sao2_pct = 100.0 * hill_so2(pao2_mmhg);

        // A4 Renal: apply measured-GFR ratio R once upstream before GFR clamping & EPO calculation
        let gfr_ml_min =
            (kidney_egfr_ml_min * m.gfr_rel_r * baseline_egfr_scale).clamp(8.0, 130.0);
        let cl_renal_scale = (gfr_ml_min / 105.0).clamp(0.08, 1.30);

        let hypoxia_drive = ((90.0 - pao2_mmhg).max(0.0) / 25.0).clamp(0.0, 2.5);
        let renal_epo_cap = if gfr_ml_min < 45.0 {
            (0.30 + 0.70 * (gfr_ml_min / 45.0)).clamp(0.25, 1.0)
        } else {
            1.0
        };
        let epo_mu_ml =
            (10.0 * renal_epo_cap * (1.0 + 3.2 * hypoxia_drive.powf(1.2))).clamp(2.5, 120.0);

        let hct_base = if is_male { 0.44 } else { 0.40 };
        let hct_fraction = (hct_base * (0.72 + 0.28 * renal_epo_cap)
            + 0.14 * (hypoxia_drive / (0.80 + hypoxia_drive)))
            .clamp(0.24, 0.58);
        let arterial_o2_content_ml_dl = 100.0 * blood_o2_content(pao2_mmhg, hct_fraction);
        let blood_viscosity_mpa_s =
            (1.20 * (1.0 + 2.15 * hct_fraction / (1.0 - 0.85 * hct_fraction))).clamp(2.0, 9.5);

        // A9 Hepatic: apply liver volume (intrinsic capacity) & hepatic flow Qrel once upstream
        let disease_cl_hep = (1.0 - 0.75 * liver_total_scar.powf(1.10)).clamp(0.22, 1.0);
        let cl_hepatic_scale = (disease_cl_hep * m.hepatic_intrinsic_capacity_rel).clamp(0.15, 1.0);
        let disease_portal = (1050.0 - 500.0 * liver_total_scar).clamp(520.0, 1050.0);
        let portal_flow_ml_min = (disease_portal * m.hepatic_flow_q_rel).clamp(320.0, 1050.0);
        let hepatic_blood_flow_ml_min = portal_flow_ml_min + 400.0 * m.hepatic_flow_q_rel;
        let albumin_g_dl = (4.3 - 1.8 * liver_total_scar.powf(1.15)).clamp(2.3, 4.3);

        let flow_scale = (lvef_proxy_pct / 60.0).clamp(0.25, 1.25);
        let demand_scale = tumour_hypoxia_factor.clamp(0.5, 2.5);

        Self {
            reference_male: is_male,
            lean_ratio: 1.,
            mass_ratio: 1.,
            thyroid_turnover: 1.,
            dlco_ml_min_mmhg,
            pao2_mmhg,
            sao2_pct,
            epo_mu_ml,
            hct_fraction,
            arterial_o2_content_ml_dl,
            blood_viscosity_mpa_s,
            gfr_ml_min,
            cl_renal_scale,
            cl_hepatic_scale,
            portal_flow_ml_min,
            hepatic_blood_flow_ml_min,
            albumin_g_dl,
            flow_scale,
            demand_scale,
            core_temp_delta_c: 0.0,
            menstrual_pv_shift_pct: 0.0,
        }
    }

    /// Couple acute ARDS target PaO2 (scaled by any chronic COPD baseline ratio) directly into live PaO2/SaO2/EPO.
    /// Allows both severe room-air hypoxaemia down to 15 mmHg and supplemental-O2 PaO2 > 98 mmHg so
    /// reported `pao2_fio2_ratio` strictly reconciles with `live_pao2_mmhg / fio2_fraction`.
    pub fn apply_ards_target_pao2(&mut self, target_pao2_mmhg: f64) {
        let chronic_ratio = (self.pao2_mmhg / 95.0).clamp(0.40, 1.0);
        self.pao2_mmhg = (target_pao2_mmhg * chronic_ratio).clamp(15.0, 500.0);
        self.sao2_pct = 100.0 * hill_so2(self.pao2_mmhg);
        self.arterial_o2_content_ml_dl = 100.0 * blood_o2_content(self.pao2_mmhg, self.hct_fraction);
        let hypoxia_drive = ((90.0 - self.pao2_mmhg).max(0.0) / 25.0).clamp(0.0, 2.5);
        let renal_epo_cap = if self.gfr_ml_min < 45.0 {
            (0.30 + 0.70 * (self.gfr_ml_min / 45.0)).clamp(0.25, 1.0)
        } else {
            1.0
        };
        self.epo_mu_ml =
            (10.0 * renal_epo_cap * (1.0 + 3.2 * hypoxia_drive.powf(1.2))).clamp(2.5, 120.0);
    }

    /// Monotonically lower live PaO2 across the full physiological 15..=500 mmHg range
    /// (used for tension pneumothorax / pulmonary contusion so combining with ARDS on room air or FiO2=1.0 never raises PaO2).
    pub fn apply_pao2_drop(&mut self, drop_mmhg: f64) {
        if drop_mmhg <= 1e-6 {
            return;
        }
        self.pao2_mmhg = (self.pao2_mmhg - drop_mmhg).clamp(15.0, 500.0);
        self.sao2_pct = 100.0 * hill_so2(self.pao2_mmhg);
        self.arterial_o2_content_ml_dl = 100.0 * blood_o2_content(self.pao2_mmhg, self.hct_fraction);
        let hypoxia_drive = ((90.0 - self.pao2_mmhg).max(0.0) / 25.0).clamp(0.0, 2.5);
        let renal_epo_cap = if self.gfr_ml_min < 45.0 {
            (0.30 + 0.70 * (self.gfr_ml_min / 45.0)).clamp(0.25, 1.0)
        } else {
            1.0
        };
        self.epo_mu_ml =
            (10.0 * renal_epo_cap * (1.0 + 3.2 * hypoxia_drive.powf(1.2))).clamp(2.5, 120.0);
    }

    /// Couple acute ARDS intrapulmonary shunt hypoxaemia into live PaO2/SaO2/EPO (strict no-op if drop <= 0).
    pub fn apply_ards_pao2_drop(&mut self, drop_mmhg: f64) {
        if drop_mmhg <= 1e-6 {
            return;
        }
        self.pao2_mmhg = (self.pao2_mmhg - drop_mmhg).clamp(38.0, 98.0);
        self.sao2_pct = 100.0 * hill_so2(self.pao2_mmhg);
        self.arterial_o2_content_ml_dl = 100.0 * blood_o2_content(self.pao2_mmhg, self.hct_fraction);
        let hypoxia_drive = ((90.0 - self.pao2_mmhg).max(0.0) / 25.0).clamp(0.0, 2.5);
        let renal_epo_cap = if self.gfr_ml_min < 45.0 {
            (0.30 + 0.70 * (self.gfr_ml_min / 45.0)).clamp(0.25, 1.0)
        } else {
            1.0
        };
        self.epo_mu_ml =
            (10.0 * renal_epo_cap * (1.0 + 3.2 * hypoxia_drive.powf(1.2))).clamp(2.5, 120.0);
    }

    pub(crate) fn set_blood_fraction(&mut self, hct: f64) {
        self.hct_fraction = hct;
        self.arterial_o2_content_ml_dl = 100.0 * blood_o2_content(self.pao2_mmhg, hct);
        self.blood_viscosity_mpa_s = (1.20 * (1.0 + 2.15 * hct / (1.0 - 0.85 * hct))).clamp(2.0, 10.5);
    }

    /// Couple acute thermal burn / rhabdomyolysis albumin, Hct, and eGFR shifts (strict no-op if all 0).
    pub fn apply_systemic_deltas(&mut self, albumin_drop_g_dl: f64, hct_delta: f64, egfr_drop_ml_min: f64) {
        if albumin_drop_g_dl.abs() <= 1e-9 && hct_delta.abs() <= 1e-9 && egfr_drop_ml_min.abs() <= 1e-9 {
            return;
        }
        self.albumin_g_dl = (self.albumin_g_dl - albumin_drop_g_dl).clamp(1.6, 4.5);
        self.hct_fraction = (self.hct_fraction + hct_delta).clamp(0.22, 0.62);
        self.arterial_o2_content_ml_dl = 100.0 * blood_o2_content(self.pao2_mmhg, self.hct_fraction);
        self.blood_viscosity_mpa_s =
            (1.20 * (1.0 + 2.15 * self.hct_fraction / (1.0 - 0.85 * self.hct_fraction))).clamp(2.0, 10.5);
        self.gfr_ml_min = (self.gfr_ml_min - egfr_drop_ml_min).clamp(6.0, 130.0);
        self.cl_renal_scale = (self.gfr_ml_min / 105.0).clamp(0.06, 1.30);
    }

    /// Couple female menstrual cycle luteal core temperature & plasma-volume shift (strict 0.0 on male_ref).
    pub fn apply_menstrual_coupling(&mut self, temp_delta_c: f64, pv_shift_pct: f64) {
        self.core_temp_delta_c = temp_delta_c.clamp(0.0, 0.60);
        self.menstrual_pv_shift_pct = pv_shift_pct.clamp(-8.0, 2.0);
    }

    pub fn to_json(&self) -> Value {
        serde_json::to_value(self.report()).expect("clinical report")
    }
    pub(crate) fn report(&self) -> ClinicalReport {
        ClinicalReport {
            albumin_g_dl: round3(self.albumin_g_dl),
            arterial_o2_content_ml_dl: round3(self.arterial_o2_content_ml_dl),
            blood_viscosity_mpa_s: round3(self.blood_viscosity_mpa_s),
            cl_hepatic_scale: round4(self.cl_hepatic_scale),
            cl_renal_scale: round4(self.cl_renal_scale),
            core_temp_delta_c: round3(self.core_temp_delta_c),
            dlco_ml_min_mmhg: round3(self.dlco_ml_min_mmhg),
            epo_mu_ml: round3(self.epo_mu_ml),
            gfr_ml_min: round3(self.gfr_ml_min),
            hct_fraction: round4(self.hct_fraction),
            hepatic_blood_flow_ml_min: round3(self.hepatic_blood_flow_ml_min),
            menstrual_pv_shift_pct: round3(self.menstrual_pv_shift_pct),
            oxygen_live_params: OxygenParams {
                demand_scale: round3(self.demand_scale),
                flow_scale: round3(self.flow_scale),
                hct: round4(self.hct_fraction),
                pao2_mmhg: round3(self.pao2_mmhg),
            },
            pao2_mmhg: round3(self.pao2_mmhg),
            pmids: &["35496", "21078592", "13804370", "18762933"],
            portal_flow_ml_min: round3(self.portal_flow_ml_min),
            role: "illustrative_closed_loop_clinical_physiology",
            sao2_pct: round3(self.sao2_pct),
        }
    }
}

#[derive(serde::Serialize)]
struct OxygenParams {
    demand_scale: f64,
    flow_scale: f64,
    hct: f64,
    pao2_mmhg: f64,
}
#[derive(serde::Serialize)]
pub(crate) struct ClinicalReport {
    albumin_g_dl: f64,
    arterial_o2_content_ml_dl: f64,
    blood_viscosity_mpa_s: f64,
    cl_hepatic_scale: f64,
    cl_renal_scale: f64,
    core_temp_delta_c: f64,
    dlco_ml_min_mmhg: f64,
    epo_mu_ml: f64,
    gfr_ml_min: f64,
    hct_fraction: f64,
    hepatic_blood_flow_ml_min: f64,
    menstrual_pv_shift_pct: f64,
    oxygen_live_params: OxygenParams,
    pao2_mmhg: f64,
    pmids: &'static [&'static str],
    portal_flow_ml_min: f64,
    role: &'static str,
    sao2_pct: f64,
}

/// First-principles physicochemical & clearance descriptor for each drug (zero fitting to external trials).
#[derive(Debug, Clone, Copy)]
pub struct DrugBiophysics {
    pub id: &'static str,
    pub route: &'static str, // "oral" | "iv" | "sc" | "inhaled" | "luminal"
    pub mw_da: f64,
    pub log_p: f64,
    pub fu_p: f64,
    pub f_renal: f64,
    pub cl_total_healthy_ml_min: f64,
    pub cyp_pathway: &'static str,
    pub pgp_efflux: bool,
    pub ic50_um: f64,
    pub typical_dose_mg: f64,
    pub dosing_interval_days: f64,
    pub kp_uu_bbb_override: Option<f64>,
    pub is_prodrug: bool,
}

// The delayed oral comparator feeds the cell on its own clock, using
// the same first-order absorption rate (/h) as the oral PK kernel.
pub(crate) fn metformin_loading(hours: f64, dt_h: f64) -> f64 {
    let ka = enteric::ka("metformin");
    let a = ka * hours.max(0.);
    let w = ka * dt_h;
    // Average 1-exp(-ka*t) on the accepted interval. The bus splits at
    // administration, so the first tick sees uptake, never a future dose.
    if w == 0. { return -(-a).exp_m1(); }
    (1. + (-a).exp() * ((-w).exp_m1() / w)).clamp(0., 1.)
}

// Smooth onset for a newly prescribed oral blocker. Two equal serial
// transit stages (an illustrative approximation, not a fitted effect-site
// rate) preserve the catalog mean absorption delay 1/ka with zero initial
// slope. This is a loading fraction of the maintenance comparator only.
pub(crate) fn beta_loading(id: &str, days: f64) -> f64 {
    let x = 2. * enteric::ka(id) * 24. * days.max(0.);
    -(-x).exp_m1() - x * (-x).exp()
}

pub(crate) fn is_iv_probe(id: &str) -> bool {
    matches!(id,"caffeine"|"diclofenac"|"antipyrine")
}

impl DrugBiophysics {
    pub fn is_oral_route(&self) -> bool {
        self.route == "oral"
    }
}

/// Biophysical properties across all 37 catalog drugs + native cardiac/metabolic/CNS/PGx drugs.
pub fn lookup_drug_biophysics(id: &str) -> Option<DrugBiophysics> {
    let mk = |route, id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb| DrugBiophysics {
        id,
        route,
        mw_da,
        log_p,
        fu_p,
        f_renal,
        cl_total_healthy_ml_min: cl,
        cyp_pathway: cyp,
        pgp_efflux: pgp,
        ic50_um: ic50,
        typical_dose_mg: dose,
        dosing_interval_days: interval_d,
        kp_uu_bbb_override: kp_bbb,
        is_prodrug: false,
    };
    let d = |id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb| {
        mk("oral", id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb)
    };
    let iv = |id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb| {
        mk("iv", id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb)
    };
    let sc = |id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb| {
        mk("sc", id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb)
    };
    let inh = |id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb| {
        mk("inhaled", id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb)
    };
    let lum = |id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb| {
        mk("luminal", id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb)
    };
    let prodrug = |id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb| DrugBiophysics {
        is_prodrug: true,
        ..d(id, mw_da, log_p, fu_p, f_renal, cl, cyp, pgp, ic50, dose, interval_d, kp_bbb)
    };
    Some(match id {
        // Additional oral DDI probes. Single reference exposures for
        // development comparisons, not patient-specific prescriptions.
        "mercaptopurine" => d("mercaptopurine",152.18,-0.1,0.81,0.1,900.,"TPMT",false,1e12,1.,1.,None),
        "tacrolimus" => d("tacrolimus",804.,3.3,0.025,0.,500.,"CYP3A4",true,1e12,1.,0.5,None),
        "hydralazine" => d("hydralazine",160.,0.8,0.13,0.1,800.,"NAT2",false,1e12,1.,1.,None),
        "efavirenz" => d("efavirenz",315.7,4.6,0.005,0.,160.,"CYP2B6",false,1e12,1.,1.,None),
        // Adult reference challenges only, no prescribing interpretation.
        "propofol" => iv("propofol",178.27,3.8,0.02,0.,1300.,"mixed",false,0.337,20.,1.,None),
        "remifentanil" => iv("remifentanil",376.45,1.7,0.30,0.,2600.,"esterase",false,0.00159,0.01,1.,None),
        "midazolam_iv" => iv("midazolam_iv",325.77,3.9,0.04,0.0,420.0,"CYP3A4",false,0.015,1.0,1.0,None),
        "simvastatin" => d("simvastatin",418.57,4.7,0.05,0.0,500.,"CYP3A4",false,1e12,20.,1.,None),
        "itraconazole" => d("itraconazole",705.64,5.7,0.002,0.,380.,"CYP3A4",true,1e12,200.,1.,None),
        "midazolam" => d("midazolam",325.77,3.9,0.04,0.0,420.0,"CYP3A4",false,0.015,7.5,1.0,None),
        "fluvastatin" => d("fluvastatin",411.47,4.0,0.02,0.01,550.0,"CYP2C9",false,1e12,40.0,1.0,None),
        // Reduced adult perpetrator references for transporter challenges.
        "verapamil" => d("verapamil",454.6,3.8,0.1,0.03,850.,"CYP3A4",true,1e12,80.,1./3.,None),
        "quinidine" => d("quinidine",324.42,2.9,0.2,0.20,330.,"CYP3A4",true,1e12,200.,0.25,None),
        "digoxin" => d("digoxin",780.94,1.26,0.75,0.8,160.0,"none",true,0.001,0.25,1.0,None),
        "caffeine_oral" => d("caffeine_oral",194.19,-0.07,0.68,0.0,0.0,"CYP1A2",false,1e12,250.0,1.0,None),
        "ketoconazole" => d("ketoconazole",531.43,4.35,0.01,0.01,240.0,"CYP3A4",false,1e12,200.0,1.0,None),
        "diltiazem" => d("diltiazem",414.52,2.8,0.20,0.04,650.0,"CYP3A4",false,0.08,180.0,1.0,None),
        "paroxetine" => d("paroxetine",329.4,3.15,0.05,0.02,500.0,"CYP2D6",false,1e12,20.0,1.0,None),
        "fluconazole" => d("fluconazole",306.27,0.5,0.88,0.8,19.0,"none",false,1e12,200.0,1.0,None),
        "fluvoxamine" => d("fluvoxamine",318.33,3.0,0.20,0.03,850.0,"CYP2D6",false,1e12,100.0,1.0,None),
        // Acute IV uptake challenge, kept separate from repeated enteral induction.
        "rifampicin_iv" => iv("rifampicin_iv",822.9,2.70,0.15,0.15,190.0,"none",false,1e12,600.0,1.0,None),
        // Standardised 1 mg IV probes, no clinical dosing or potency claim.
        // Healthy CL is derived below. The sentinel affinity is not a PD endpoint.
        "caffeine" => iv("caffeine",194.19,-0.07,0.68,0.0,0.0,"CYP1A2",false,1e12,1.0,1.0,None),
        "antipyrine" => iv("antipyrine",188.23,0.38,0.99,0.0,0.0,"mixed",false,1e12,1.0,1.0,None),
        "diclofenac" => iv("diclofenac",296.15,4.51,0.005,0.0,0.0,"CYP2C9",false,1e12,1.0,1.0,None),
        // Monoclonal antibodies / large biologics (explicit IV/SC parenteral routes — spared by oral GI fa_modifier!)
        "cetuximab" => iv("cetuximab", 150_000.0, -3.0, 0.95, 0.0, 0.45, "none", false, 0.060, 400.0, 7.0, None),
        "trastuzumab" => iv("trastuzumab", 150_000.0, -3.0, 0.95, 0.0, 0.16, "none", false, 0.050, 420.0, 21.0, None),
        "bevacizumab" => iv("bevacizumab", 149_000.0, -3.0, 0.95, 0.0, 0.14, "none", false, 0.060, 700.0, 14.0, None),
        "pembrolizumab" => iv("pembrolizumab", 149_000.0, -3.0, 0.95, 0.0, 0.15, "none", false, 0.030, 200.0, 21.0, None),
        "adalimumab" => sc("adalimumab", 148_000.0, -3.0, 0.95, 0.0, 0.20, "none", false, 0.020, 40.0, 14.0, None),
        "tocilizumab" => iv("tocilizumab", 148_000.0, -3.0, 0.95, 0.0, 0.22, "none", false, 0.045, 560.0, 28.0, None),
        "erythropoietin_alfa" => sc("erythropoietin_alfa", 30_400.0, -2.5, 0.95, 0.05, 5.0, "none", false, 0.002, 0.08, 3.0, None),
        // Renally cleared small molecules (Bricker 1960 intact nephron scaling)
        "metformin" => d("metformin", 129.2, -1.4, 0.99, 0.95, 520.0, "none", false, 20.0, 1000.0, 1.0, None),
        "lisinopril" => d("lisinopril", 405.5, -1.0, 0.99, 0.95, 110.0, "none", false, 0.04, 20.0, 1.0, None),
        "methotrexate" => d("methotrexate", 454.4, -1.8, 0.50, 0.85, 130.0, "none", true, 0.02, 25.0, 7.0, None),
        "empagliflozin" => d("empagliflozin", 450.9, 1.7, 0.14, 0.54, 175.0, "none", true, 0.02, 10.0, 1.0, None),
        // CNS-penetrant oncology small molecules
        "temozolomide" => d("temozolomide", 194.2, 1.35, 0.85, 0.12, 165.0, "none", false, 1.0, 300.0, 1.0, Some(0.38)),
        "osimertinib" => d("osimertinib", 499.6, 3.7, 0.05, 0.02, 240.0, "CYP3A4", false, 0.012, 80.0, 1.0, Some(0.35)),
        // Hepatically / CYP-cleared small molecules (Verbeeck 2008; Zanger & Schwab 2013)
        "atorvastatin" => d("atorvastatin", 558.6, 4.1, 0.02, 0.02, 625.0, "CYP3A4", true, 0.008, 40.0, 1.0, None),
        "sorafenib" => d("sorafenib", 464.8, 3.8, 0.005, 0.02, 135.0, "CYP3A4", true, 0.040, 800.0, 1.0, None),
        "erlotinib" => d("erlotinib", 393.4, 3.1, 0.07, 0.05, 75.0, "CYP3A4", true, 0.020, 150.0, 1.0, None),
        "sunitinib" => d("sunitinib", 398.5, 2.6, 0.05, 0.08, 600.0, "CYP3A4", true, 0.015, 50.0, 1.0, None),
        "vemurafenib" => d("vemurafenib", 489.9, 4.5, 0.01, 0.01, 21.0, "CYP3A4", true, 0.060, 1920.0, 1.0, None),
        "olaparib" => d("olaparib", 434.5, 1.9, 0.18, 0.15, 115.0, "CYP3A4", true, 0.030, 600.0, 1.0, None),
        "sotorasib" => d("sotorasib", 560.6, 3.6, 0.11, 0.03, 430.0, "CYP3A4", true, 0.035, 960.0, 1.0, None),
        "enzalutamide" => d("enzalutamide", 464.4, 3.9, 0.03, 0.02, 9.5, "CYP2C9", false, 0.040, 160.0, 1.0, None),
        "imatinib" => d("imatinib", 493.6, 3.0, 0.05, 0.05, 175.0, "CYP3A4", true, 0.025, 400.0, 1.0, None),
        "venetoclax" => d("venetoclax", 868.4, 5.5, 0.01, 0.01, 310.0, "CYP3A4", true, 0.005, 400.0, 1.0, None),
        "belzutifan" => d("belzutifan", 383.3, 2.8, 0.55, 0.07, 120.0, "CYP2C9", false, 0.060, 120.0, 1.0, None),
        "palbociclib" => d("palbociclib", 447.5, 2.7, 0.15, 0.06, 1050.0, "CYP3A4", true, 0.015, 125.0, 1.0, None),
        "doxorubicin" => iv("doxorubicin", 543.5, 1.3, 0.25, 0.12, 950.0, "none", true, 0.020, 100.0, 21.0, None),
        "5-FU" => iv("5-FU", 130.1, -0.9, 0.90, 0.10, 1100.0, "none", false, 1.5, 750.0, 1.0, None),
        "losartan" => d("losartan", 422.9, 4.0, 0.013, 0.04, 600.0, "CYP2C9", false, 0.020, 50.0, 1.0, None),
        "spironolactone" => d("spironolactone", 416.6, 2.8, 0.08, 0.10, 480.0, "CYP3A4", false, 0.025, 50.0, 1.0, None),
        "rapamycin" => d("rapamycin", 914.2, 4.3, 0.08, 0.02, 210.0, "CYP3A4", true, 0.002, 2.0, 1.0, None),
        "dexamethasone" => d("dexamethasone", 392.5, 1.8, 0.23, 0.08, 220.0, "CYP3A4", true, 0.015, 8.0, 1.0, None),
        "levothyroxine" => d("levothyroxine", 776.9, 2.4, 0.0003, 0.15, 0.85, "none", false, 0.0005, 0.1, 1.0, None),
        "sildenafil" => d("sildenafil", 474.6, 2.7, 0.04, 0.02, 680.0, "CYP3A4", false, 0.010, 50.0, 1.0, None),
        "semaglutide" => sc("semaglutide", 4113.6, -2.0, 0.01, 0.03, 0.83, "none", false, 0.002, 1.0, 7.0, None),
        "broad_spectrum_antibiotic" => d("broad_spectrum_antibiotic", 365.4, -0.5, 0.70, 0.65, 220.0, "none", false, 1.0, 1000.0, 1.0, None),
        "cholestyramine" => lum("cholestyramine", 100_000.0, -4.0, 0.01, 0.0, 1000.0, "none", false, 100.0, 8000.0, 1.0, Some(0.0)),
        "high_fermentable_fibre" => lum("high_fermentable_fibre", 10_000.0, -4.0, 0.01, 0.0, 1000.0, "none", false, 100.0, 15000.0, 1.0, Some(0.0)),
        // Living-body native cardiac/metabolic modifiers (CYP2D6 substrate metoprolol!)
        "metoprolol" => d("metoprolol", 267.4, 1.9, 0.88, 0.05, 900.0, "CYP2D6", false, 0.060, 100.0, 1.0, None),
        "carvedilol" => d("carvedilol", 406.5, 4.2, 0.02, 0.02, 600.0, "CYP2D6", true, 0.008, 25.0, 1.0, None),
        "bisoprolol" => d("bisoprolol", 325.4, 1.9, 0.70, 0.50, 260.0, "CYP3A4", false, 0.020, 10.0, 1.0, None),
        "pioglitazone" => d("pioglitazone", 356.4, 2.3, 0.01, 0.02, 42.0, "CYP2C9", false, 0.040, 30.0, 1.0, None),
        // Section C CNS pharmacology
        "levodopa" => d("levodopa", 197.2, -2.4, 0.90, 0.15, 450.0, "none", false, 0.80, 300.0, 1.0, Some(0.42)),
        "alteplase" => iv("alteplase", 59_000.0, -3.0, 0.95, 0.0, 650.0, "none", false, 0.010, 63.0, 1.0, Some(0.0)),
        "diazepam" => d("diazepam", 284.7, 2.8, 0.02, 0.02, 27.0, "CYP3A4", false, 0.030, 10.0, 1.0, None),
        "fluoxetine" => d("fluoxetine", 309.3, 4.0, 0.06, 0.05, 110.0, "CYP2D6", false, 0.020, 20.0, 1.0, None),
        "lecanemab" => iv("lecanemab", 150_000.0, -3.0, 0.95, 0.0, 0.30, "none", false, 0.008, 700.0, 14.0, Some(0.002)),
        // Section D acute clinical drugs
        "acetaminophen" => d("acetaminophen", 151.2, 0.46, 0.80, 0.05, 350.0, "none", false, 60.0, 1000.0, 1.0, None),
        "nac" => iv("nac", 163.2, -0.70, 0.34, 0.30, 140.0, "none", false, 30.0, 10000.0, 1.0, None),
        "albuterol" => inh("albuterol", 239.3, 0.44, 0.90, 0.60, 480.0, "none", false, 0.015, 0.4, 1.0, None),
        "filgrastim" => sc("filgrastim", 18_800.0, -2.5, 0.95, 0.15, 10.0, "none", false, 0.001, 0.30, 1.0, None),
        "sotalol" => d("sotalol", 272.4, 0.24, 0.99, 0.85, 130.0, "none", false, 1.5, 160.0, 1.0, None),
        "amiodarone" => d("amiodarone", 645.3, 7.6, 0.04, 0.01, 130.0, "CYP3A4", true, 0.15, 400.0, 1.0, None),
        "insulin" => sc("insulin", 5808.0, -2.5, 0.95, 0.30, 800.0, "none", false, 0.0005, 1.5, 1.0, Some(0.02)),
        // Native polypharmacy DDI index perpetrators
        "clarithromycin" => d("clarithromycin", 748.0, 3.16, 0.30, 0.30, 420.0, "CYP3A4", true, 1.0, 500.0, 0.5, None),
        "rifampicin" => d("rifampicin", 822.9, 2.70, 0.15, 0.15, 190.0, "none", true, 0.5, 600.0, 1.0, None),
        // Precision-medicine PGx prodrug inversion & narrow-therapeutic-index anticoagulant
        "clopidogrel" => prodrug("clopidogrel", 321.8, 3.80, 0.02, 0.05, 950.0, "CYP2C19", false, 0.0009, 75.0, 1.0, None),
        "omeprazole" => d("omeprazole", 345.4, 2.23, 0.05, 0.05, 500.0, "CYP2C19", false, 0.050, 40.0, 1.0, None),
        "warfarin" => d("warfarin", 308.3, 2.70, 0.01, 0.01, 3.2, "CYP2C9", false, 0.018, 5.0, 1.0, None),
        "aspirin" => d("aspirin", 180.2, 1.19, 0.20, 0.10, 650.0, "none", false, 1.5, 81.0, 1.0, None),
        _ => return None,
    })
}

/// Illustrative BBB unbound partition coefficient `Kp,uu,brain` proxy from MW, logP, and P-gp efflux.
/// Grounded qualitatively in Shah & Betts 2013 (PMID 23406896, mixed-species ~0.351% brain/plasma
/// concentration ratio — does not establish unbound `Kp,uu`) and Bostrom et al. 2008 (PMID 18292687,
/// experimental unbound `Kp,uu`); the numerical proxy mapping and GBM leakiness increment are
/// illustrative model choices.
pub fn compute_kp_uu_bbb(
    mw_da: f64,
    log_p: f64,
    pgp_efflux: bool,
    bbb_leakiness: f64,
    kp_override: Option<f64>,
) -> f64 {
    if let Some(ov) = kp_override {
        return ov.clamp(0.0, 5.0);
    }
    if mw_da >= 15_000.0 {
        // Illustrative mAb BBB exclusion (~0.003 intact assumed from ~0.351% brain/plasma tissue ratio; +0.004 GBM leak assumption)
        return (0.003 + 0.004 * bbb_leakiness.clamp(0.0, 1.0)).clamp(0.001, 0.009);
    }
    let size_term = (1.0 / (1.0 + (mw_da / 480.0).powi(4))).clamp(0.04, 1.0);
    let logp_term = (-0.18 * (log_p - 2.3).powi(2)).exp().clamp(0.10, 1.0);
    let pgp_term = if pgp_efflux { 0.18 } else { 1.0 };
    let base = (0.72 * size_term * logp_term * pgp_term).clamp(0.01, 0.90);
    (base + 0.12 * bbb_leakiness.clamp(0.0, 1.0) * (1.0 - base)).clamp(0.01, 0.95)
}

// The one-site binding approximation is reversible. The reference
// fraction anchors the curve at 4.3 g/dL. Concentrating plasma can
// lower it just as diluting plasma can raise it.
fn albumin_unbound(reference: f64, albumin: f64) -> f64 {
    let free = reference.clamp(1e-4, 1.);
    if albumin == 4.3 { return free; }
    1. / (1. + (1. / free - 1.) * (albumin.max(0.) / 4.3))
}

#[derive(Debug, Clone)]
pub struct DrugPkPdResult {
    pub drug_id: String,
    pub is_custom: bool,
    pub target_organ: String,
    pub mw_da: f64,
    pub fu_healthy: f64,
    pub fu_effective: f64,
    pub cl_healthy_ml_min: f64,
    pub cl_patient_ml_min: f64,
    size_adjusted_vd_l: Option<f64>,
    /// Parent plasma AUC ratio including binding and route-dependent availability.
    /// A GFR-only comparison must hold albumin and hepatic inputs fixed.
    pub total_auc_fold: f64,
    /// Parent free AUC ratio, exported under the legacy key `auc_fold_vs_healthy`.
    /// For prodrugs both fields instead carry the activation proxy.
    pub unbound_auc_fold: f64,
    pub cu_plasma_um: f64,
    pub kp_uu_organ: f64,
    pub stroma_penetration_factor: f64,
    pub cu_tissue_um: f64,
    pub ic50_um: f64,
    pub target_occupancy_pct: f64,
    pub fg_ratio_vs_baseline: f64,
    pub bbb_excluded: bool,
    pub renal_toxicity_flag: bool,
    pub hepatic_toxicity_flag: bool,
    pub is_prodrug: bool,
    pub active_metabolite_fold: Option<f64>,
    pub prodrug_activation_failure_flag: bool,
    pub warfarin_inr: Option<f64>,
    pub bleeding_risk_index: Option<f64>,
    pub major_bleeding_risk: Option<bool>,
    pub thromboembolic_failure_risk: Option<bool>,
}

impl DrugPkPdResult {
    pub fn to_json(&self) -> Value {
        let mut obj = json!({
            "drug_id": self.drug_id,
            "name": self.drug_id,
            "is_custom": self.is_custom,
            "is_prodrug": self.is_prodrug,
            "target_organ": self.target_organ,
            "mw_da": round3(self.mw_da),
            "fu_healthy": round4(self.fu_healthy),
            "fu_effective": round4(self.fu_effective),
            "cl_healthy_ml_min": round3(self.cl_healthy_ml_min),
            "cl_patient_ml_min": round3(self.cl_patient_ml_min),
            "total_auc_fold": round3(self.total_auc_fold),
            "auc_fold_vs_healthy": round3(self.unbound_auc_fold),
            "cu_plasma_um": round4(self.cu_plasma_um),
            "kp_uu_organ": round4(self.kp_uu_organ),
            "stroma_penetration_factor": round4(self.stroma_penetration_factor),
            "cu_tissue_um": round4(self.cu_tissue_um),
            "ic50_um": round4(self.ic50_um),
            "target_occupancy_pct": round3(self.target_occupancy_pct),
            "effective_target_occupancy_pct": round3(self.target_occupancy_pct),
            "effective_potency_scale": round4((self.target_occupancy_pct / 100.0).clamp(0.0, 1.0)),
            "fg_ratio_vs_baseline": round3(self.fg_ratio_vs_baseline),
            "bbb_excluded": self.bbb_excluded,
            "renal_toxicity_flag": self.renal_toxicity_flag,
            "hepatic_toxicity_flag": self.hepatic_toxicity_flag,
        });
        if let Some(v) = self.size_adjusted_vd_l {
            obj["vd_l"] = json!(round3(v));
        }
        if !self.is_custom && is_iv_probe(&self.drug_id) {
            for key in ["ic50_um","target_occupancy_pct","effective_target_occupancy_pct","effective_potency_scale"] {
                obj[key]=Value::Null;
            }
            obj["role"]=json!("IV disposition probe only");
        }
        if let Some(map) = obj.as_object_mut() {
            if let Some(fold) = self.active_metabolite_fold {
                map.insert("active_metabolite_fold".into(), json!(round3(fold)));
                map.insert(
                    "prodrug_activation_failure_flag".into(),
                    json!(self.prodrug_activation_failure_flag),
                );
            }
            if let Some(inr) = self.warfarin_inr {
                map.insert("warfarin_inr".into(), json!(round3(inr)));
                map.insert(
                    "bleeding_risk_index".into(),
                    json!(round4(self.bleeding_risk_index.unwrap_or(0.0))),
                );
                map.insert(
                    "major_bleeding_risk".into(),
                    json!(self.major_bleeding_risk.unwrap_or(false)),
                );
                map.insert(
                    "thromboembolic_failure_risk".into(),
                    json!(self.thromboembolic_failure_risk.unwrap_or(false)),
                );
            }
        }
        obj
    }
}

/// Optional enterocyte CYP3A4, P-gp efflux & microbiome first-pass (`F_g` / `F_a`) scaling.
/// Mechanistic context: Paine et al. 2004 (PMID 15269184, experimental — grapefruit constituents in
/// intestinal systems) and Zimmermann et al. 2019 Nature (PMID 31158845, experimental — bacterial
/// isolates & mouse models). Fixed baseline factors (`0.55`, `0.72`, `0.85`) are illustrative model choices.
/// Exact `1.0` when unperturbed and exact `1.0` for parenteral/IV biologics (`cetuximab`/`bevacizumab`).
#[derive(Debug, Clone, Copy)]
pub struct GutFirstPassInput {
    pub gut_cyp3a4_scale: f64,
    pub gut_pgp_scale: f64,
    pub microbiome_drug_metab_scale: f64,
    /// Optional oral fraction-absorbed (`F_a`) multiplier from `gi_transit` (exact `1.0` when GI transit
    /// is inactive; applied strictly to `is_oral` drugs so IV/SC/inhaled drugs remain exact `1.000x`
    /// AND cancels identically in matched-GI DDI counterfactual ratios!).
    pub oral_fa_scale: f64,
}

impl Default for GutFirstPassInput {
    fn default() -> Self {
        Self {
            gut_cyp3a4_scale: 1.0,
            gut_pgp_scale: 1.0,
            microbiome_drug_metab_scale: 1.0,
            oral_fa_scale: 1.0,
        }
    }
}

pub fn compute_gut_first_pass_ratio(
    is_oral: bool,
    cyp_pathway: &str,
    pgp_efflux: bool,
    gut: GutFirstPassInput,
) -> f64 {
    if !is_oral {
        return 1.0;
    }
    gut_ratio("", is_oral,cyp_pathway,pgp_efflux,gut,1.)
}

fn gut_ratio(id:&str, oral:bool, cyp:&str, pgp_efflux:bool, gut:GutFirstPassInput, flow:f64)->f64 {
    if !oral { return 1.; }
    let a = cyp.trim().eq_ignore_ascii_case("CYP3A4");
    let mut ratio = enteric::fg(id,a,gut.gut_cyp3a4_scale,flow)/enteric::fg(id,a,1.,1.);
    if pgp_efflux && gut.gut_pgp_scale != 1.0 {
        // Intestinal P-gp efflux lowers F_a; baseline fa_0 = 0.72 is an illustrative model choice
        let fa_0 = 0.72_f64;
        let eff_ratio = (1.0 / fa_0) - 1.0;
        let fa_eff = 1.0 / (1.0 + eff_ratio * gut.gut_pgp_scale);
        ratio *= fa_eff / fa_0;
    }
    if (gut.microbiome_drug_metab_scale - 1.0).abs() > 1e-6 {
        // Pre-systemic luminal bacterial metabolism; baseline fm_0 = 0.85 is an illustrative model choice (context: Zimmermann 2019 PMID 31158845, bacterial/mouse experimental)
        let fm_0 = 0.85_f64;
        let mic_ratio = (1.0 / fm_0) - 1.0;
        let fm_eff = 1.0 / (1.0 + mic_ratio * gut.microbiome_drug_metab_scale.clamp(0.10, 2.5));
        ratio *= fm_eff / fm_0;
    }
    if (gut.oral_fa_scale - 1.0).abs() > 1e-9 {
        ratio *= gut.oral_fa_scale.clamp(0.15, 2.0);
    }
    ratio
}

/// Net enzyme/transporter modulation applied to a victim drug by co-administered active perpetrators
/// (`dose_scale > 0.0`, `perpetrator != victim`). Strictly `1.0` across all axes when no active DDI applies.
#[derive(Debug, Clone, Copy)]
pub struct DdiModulation {
    pub cyp1a2_mult: f64,
    pub oatp_mult: f64,
    pub renal_pgp_mult: f64,
    pub biliary_pgp_mult: f64,
    pub cyp2d6_mult: f64,
    pub cyp3a4_mult: f64,
    pub cyp2c19_mult: f64,
    pub cyp2c9_mult: f64,
    pub gut_cyp3a4_mult: f64,
    pub gut_pgp_mult: f64,
}

impl Default for DdiModulation {
    fn default() -> Self {
        Self::none()
    }
}

impl DdiModulation {
    pub const fn none() -> Self {
        Self {
            cyp1a2_mult: 1.0,
            oatp_mult: 1.0,
            renal_pgp_mult: 1.0,
            biliary_pgp_mult: 1.0,
            cyp2d6_mult: 1.0,
            cyp3a4_mult: 1.0,
            cyp2c19_mult: 1.0,
            cyp2c9_mult: 1.0,
            gut_cyp3a4_mult: 1.0,
            gut_pgp_mult: 1.0,
        }
    }

    pub fn is_neutral(&self) -> bool {
        (self.cyp1a2_mult - 1.0).abs() < 1e-9
            && (self.oatp_mult - 1.0).abs() < 1e-9
            && (self.renal_pgp_mult - 1.0).abs() < 1e-9
            && (self.biliary_pgp_mult - 1.0).abs() < 1e-9
            && (self.cyp2d6_mult - 1.0).abs() < 1e-9
            && (self.cyp3a4_mult - 1.0).abs() < 1e-9
            && (self.cyp2c19_mult - 1.0).abs() < 1e-9
            && (self.cyp2c9_mult - 1.0).abs() < 1e-9
            && (self.gut_cyp3a4_mult - 1.0).abs() < 1e-9
            && (self.gut_pgp_mult - 1.0).abs() < 1e-9
    }

    pub fn apply_to_gut(&self, gut: GutFirstPassInput) -> GutFirstPassInput {
        GutFirstPassInput {
            gut_cyp3a4_scale: gut.gut_cyp3a4_scale * self.gut_cyp3a4_mult,
            gut_pgp_scale: gut.gut_pgp_scale * self.gut_pgp_mult,
            microbiome_drug_metab_scale: gut.microbiome_drug_metab_scale,
            oral_fa_scale: gut.oral_fa_scale,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ActiveDdiPerpetrator {
    pub perpetrator: &'static str,
    pub mechanism: &'static str,
    pub cyp_enzyme: &'static str,
    pub clinical_direction: &'static str,
    pub severity: &'static str,
    pub pmid: &'static str,
}

// Day-12 R/S competition (24569517) projected to established dosing.
// CYP2D6 inhibition is reversible (33498694). Parent and norfluoxetine
// accumulate at different rates. Use midpoint label half-lives of 5 and
// 10 days. For a sequential 2:1 rate ratio the product builds as (1-x)^2.
// We approximate the reference course by 12 days of constant input.
fn fluoxetine_remaining(scale: f64) -> f64 {
    let x = 2_f64.powf(-12. / 10.);
    let dose = scale * (20. / 60.);
    let parent = dose * (0.3 + 5.8) / (1. - x * x);
    let metabolite = dose * (0.4 + 4.5) / (1. - x).powi(2);
    // Approximate the parallel parent clearance by the acute/chronic
    // half-life ratio (2/5). At steady state assume product input scales
    // with dose. Parent exposure varies inversely with its own clearance.
    // Solve E = 1/(1 + M + P * CL(ref)/CL(E)), CL(E) = r + (1-r)E.
    let r = 2. / 5.;
    let reference = r + (1. - r) / (1. + 0.3 + 5.8 + 0.4 + 4.5);
    let a = (1. - r) * (1. + metabolite);
    let b = r * (1. + metabolite) + parent * reference - (1. - r);
    2. * r / (b + (b * b + 4. * a * r).sqrt())
}

// Mechanism-based loss is saturable in nominal unbound inhibitor load.
// Steady-state loss/kdeg at unit exposure uses the same strong/moderate
// sensitivity settings as the competitive probes (no pair AUCR lookup).
fn mbi_remaining(strength: f64, scale: f64) -> f64 {
    1.0 / (1.0 + strength * 2.0 * scale / (1.0 + scale))
}

// Existing day-zero prescriptions denote established treatment. For a
// delayed start integrate dE/dt = kdeg * (1 - E) - kinact(I) * E.
// Return an equivalent driver solely for the DDI kernel, never a dose.
pub(crate) fn enzyme_onset(id: &str, scale: f64, start: f64, horizon: f64) -> Option<f64> {
    if start <= 0. {
        return None;
    }
    let t = (horizon - start).max(0.);
    let kt = if id=="paroxetine" {0.014} else {0.019} * t * 24.;
    let strength = match id {
        "rifampicin" => return Some(scale * (-(-kt).exp_m1())),

        "paroxetine" => 9.0,
        _ => return None,
    };
    let e = mbi_remaining(strength, scale);
    let remaining = e + (1. - e) * (-kt / e).exp();
    let loss = (1. / remaining - 1.).max(0.);
    Some((loss / (2. * strength - loss)).clamp(0., scale))
}

// Legacy phenotype endpoints include parallel clearance / activation.
// Resolve the functional CYP component before multiplying by inhibition.
// Metoprolol has ~70-80% hepatic 2D6 metabolism. The remaining capacity
// never undergoes phenoconversion (PMID 38951961). For clopidogrel keep
// the legacy non-2C19 activation fraction, including its IM/PM endpoints.
const ALT_ACTIVATION: f64 = 0.15;
fn functional_2c19(composite: f64) -> f64 {
    (composite - ALT_ACTIVATION) / (1. - ALT_ACTIVATION)
}
fn pathway_2d6(activity: f64) -> f64 {
    0.20 + 0.80 * activity
}
fn pathway_2c19(id: &str, activity: f64) -> f64 {
    if id == "omeprazole" {
        // PMID 24569517 Table 1, remaining 7% via parallel oxidation.
        0.07 + 0.93 * activity
    } else {
        ALT_ACTIVATION + (1. - ALT_ACTIVATION) * activity
    }
}
fn metabolism(
    id: &str,
    custom: bool,
    cyp: &str,
    pgx: &PharmacogenomicsInput,
    ddi: DdiModulation,
) -> Result<f64, String> {
    Ok(match cyp.trim().to_ascii_uppercase().as_str() {
        "CYP2D6" => {
            let activity = if !custom && id == "metoprolol" {
                pgx.metoprolol_scale()?
            } else {
                pgx.cyp2d6_scale()?
            };
            pathway_2d6(activity * ddi.cyp2d6_mult)
        }
        "CYP3A4" => pgx.cyp3a4_activity.clamp(0.20, 2.50) * ddi.cyp3a4_mult,
        "CYP2C19" => pathway_2c19(id, functional_2c19(pgx.cyp2c19_scale()?) * ddi.cyp2c19_mult),
        "CYP2C9" => pgx.cyp2c9_scale()? * ddi.cyp2c9_mult,
        _ => 1.,
    })
}

impl DdiModulation {
    // Apply the inhibition to the active component of existing probe_capacity.
    // No second genotype scalar on total CL, no inhibition of passive uptake.
    fn intrinsic_scale(self, id: &str, custom: bool, cyp: f64, pgx: &PharmacogenomicsInput) -> f64 {
        if custom {
            return cyp;
        }
        match id {
            "digoxin" => self.biliary_scale(),
            "5-FU"=>0.1+0.9*pgx.adult.dpd,
            "mercaptopurine"=>0.7+0.3*pgx.adult.tpmt,
            "hydralazine"=>0.15+0.85*pgx.adult.nat2,
            "efavirenz"=>0.25+0.75*pgx.adult.cyp2b6,
            "tacrolimus"=>0.05+0.95*cyp+0.5*pgx.adult.cyp3a5*self.cyp3a4_mult,
            "midazolam"|"midazolam_iv"=>0.06+0.94*cyp+0.075*pgx.adult.cyp3a5*self.cyp3a4_mult,
            "diazepam" => 1. + enteric::fm(id)*(cyp-1.)
                + 0.50*(functional_2c19(pgx.cyp2c19_scale().unwrap_or(1.))*self.cyp2c19_mult-1.),
            "atorvastatin" if self.oatp_mult != 1.0 => {
                let active = 63.0 * pgx.slco1b1_activity;
                (1.+enteric::fm(id)*(cyp-1.)) * (13.0 + active * self.oatp_mult) / (13.0 + active)
            }
            "caffeine" | "caffeine_oral" if self.cyp1a2_mult != 1.0 => {
                let active = 0.979 * pgx.cyp1a2_activity;
                (0.021 + active * self.cyp1a2_mult) / (0.021 + active)
            }
            _ => 1. + enteric::fm(id)*(cyp-1.),
        }
    }
    fn renal_scale(self) -> f64 {
        // CLrenal 128 mL/min, of which fu * GFR is filtered. The
        // residual net secretion is susceptible, filtration is spared.
        let secretion = 1. - 0.75 * 105. / 128.;
        1. + secretion * (self.renal_pgp_mult - 1.)
    }
    fn biliary_scale(self) -> f64 {
        // Digoxin label: 16% metabolised. Of the 20% nonrenal route
        // assume the balance is susceptible canalicular export.
        1. + (1. - 0.16 / 0.20) * (self.biliary_pgp_mult - 1.)
    }
}

pub(crate) mod dynamic;
pub(crate) use dynamic::Sites;

/// Minimum fractional exposure deviation (`|ratio_vs_mono - 1.0| >= 0.05`) required to emit a clinical
/// `ddi_alerts` record so infinitesimal perpetrator doses (`1e-9`) remain continuous without spurious alerts.
pub const DDI_ALERT_MIN_SHIFT: f64 = 0.05;

/// Compute net perpetrator -> victim enzyme/transporter modulation from co-administered active drugs.
/// Strictly ignores any perpetrator with `dose_scale <= 0.0` and never self-inhibits (`perp == victim`).
/// Perpetrator modulation scales continuously to `1.0` as `dose_scale -> 0`, and perpetrators producing
/// `< 1%` enzyme/transporter shift are omitted from `active` alerts.
pub fn compute_ddi_for_victim(
    victim_id: &str,
    victim_cyp_pathway: &str,
    victim_pgp_efflux: bool,
    victim_is_oral: bool,
    active_drugs: &[(&str, f64)],
) -> (DdiModulation, Vec<ActiveDdiPerpetrator>) {
    compute_ddi_for_victim_at(victim_id, victim_cyp_pathway, victim_pgp_efflux, victim_is_oral, active_drugs, (&[],0.))
}

pub(crate) fn compute_ddi_for_victim_at(
    victim_id: &str,
    victim_cyp_pathway: &str,
    victim_pgp_efflux: bool,
    victim_is_oral: bool,
    active_drugs: &[(&str, f64)],
    clock: (&[crate::living_body::LivingDrugInput], f64),
) -> (DdiModulation, Vec<ActiveDdiPerpetrator>) {
    compute_ddi_in_host(victim_id,victim_cyp_pathway,victim_pgp_efflux,victim_is_oral,active_drugs,clock,enteric::Host::default(), &[])
}

fn compute_ddi_in_host(
    victim_id: &str,
    victim_cyp_pathway: &str,
    victim_pgp_efflux: bool,
    victim_is_oral: bool,
    active_drugs: &[(&str, f64)],
    clock: (&[crate::living_body::LivingDrugInput], f64),
    host: enteric::Host,
    schedules: &[(&str,enteric::Schedule)],
) -> (DdiModulation, Vec<ActiveDdiPerpetrator>) {
    let mut m = DdiModulation::none();
    let mut active = Vec::new();
    let is_1a2 = victim_cyp_pathway.trim().eq_ignore_ascii_case("CYP1A2");
    let is_2d6 = victim_cyp_pathway.trim().eq_ignore_ascii_case("CYP2D6");
    let is_3a4 = victim_cyp_pathway.trim().eq_ignore_ascii_case("CYP3A4");
    let is_2c19 = victim_id=="diazepam" || victim_cyp_pathway.trim().eq_ignore_ascii_case("CYP2C19");
    let is_2c9 = victim_cyp_pathway.trim().eq_ignore_ascii_case("CYP2C9");

    let mut enzymes = enteric::Cyp3a::default();
    let mut efflux = enteric::Efflux::default();
    for &(perp, scale) in active_drugs {
        if scale <= 0.0 || perp == victim_id {
            continue;
        }
        let s = scale;
        if victim_id == "digoxin" && victim_pgp_efflux {
            if let Some((perpetrator, pmid)) = efflux.add(perp, s, host) {
                active.push(ActiveDdiPerpetrator {
                    perpetrator, pmid, cyp_enzyme: "P-gp",
                    mechanism: match perpetrator {
                        "clarithromycin" => "intestinal_and_renal_pgp_inhibition",
                        "verapamil" => "intestinal_and_biliary_pgp_inhibition",
                        _ => "intestinal_renal_and_biliary_pgp_inhibition",
                    },
                    severity: "major",
                    clinical_direction: "increased_victim_exposure",
                });
                continue;
            }
        }
        if is_3a4 {
            let (dose,hours)=clock.0.iter().find(|d|d.id==perp && d.start_day>0.)
                .map_or((s,1e8), |d|(d.dose_scale,24.*(clock.1-d.start_day).max(0.)));
            let schedule=schedules.iter().find(|(id,_)| *id==perp).map(|s|s.1).unwrap_or_default();
            enzymes.add_course(perp,dose,hours,victim_id,victim_is_oral,schedule,host);
        }
        let extra = match perp {
            "ketoconazole" if is_3a4 => {
                Some(("ketoconazole","competitive","CYP3A4","14551182"))
            }
            "itraconazole" if is_3a4 => {
                Some(("itraconazole","competitive","CYP3A4","8181191"))
            }
            "fluconazole" if is_3a4 => {

                Some(("fluconazole","competitive","CYP3A4","11932962"))
            }
            "fluconazole" if is_2c9 => {
                m.cyp2c9_mult /= 1. + 1.5 * s;
                Some(("fluconazole","competitive","CYP2C9","10952477"))
            }
            "fluconazole" if is_2c19 => {
                m.cyp2c19_mult /= 1. + 9. * s;
                Some(("fluconazole","competitive","CYP2C19","11932962"))
            }
            "fluvoxamine" if is_1a2 => {
                m.cyp1a2_mult /= 1. + 9. * s;
                Some(("fluvoxamine","competitive","CYP1A2","16236038"))
            }
            "paroxetine" if is_2d6 => {
                m.cyp2d6_mult *= mbi_remaining(9.,s);
                Some(("paroxetine","mechanism_based_inactivation","CYP2D6","10741632"))
            }
            "diltiazem" if is_3a4 => {
                Some(("diltiazem","mechanism_based_inactivation","CYP3A4","8198928"))
            }
            "rifampicin_iv" if victim_id=="atorvastatin" => {
                m.oatp_mult /= 1. + 9. * s;
                Some(("rifampicin_iv","acute_hepatic_uptake_inhibition","OATP1B1","17192770"))
            }
            _ => None,
        };
        if let Some((perpetrator,mechanism,cyp_enzyme,pmid))=extra {
            active.push(ActiveDdiPerpetrator {
                perpetrator,mechanism,cyp_enzyme,pmid,
                clinical_direction:if victim_id=="clopidogrel" {
                    "decreased_active_metabolite_antiplatelet_failure_risk"
                } else {"increased_victim_exposure"},
                severity:"exposure_probe",
            });
            continue;
        }
        match perp {
            "fluoxetine" => {
                // Strong CYP2D6 phenoconversion inhibitor (Sager 2014 PMID 24569517; Bahar 2018 PMID 29575226)
                if is_2d6 {
                    let f = fluoxetine_remaining(s);
                    m.cyp2d6_mult *= f;
                    if (f - 1.0).abs() >= 0.01
                        && active.iter().all(|a: &ActiveDdiPerpetrator| a.perpetrator != "fluoxetine")
                    {
                        active.push(ActiveDdiPerpetrator {
                            perpetrator: "fluoxetine",
                            mechanism: "strong_cyp2d6_phenoconversion_inhibition",
                            cyp_enzyme: "CYP2D6",
                            clinical_direction: "increased_victim_exposure",
                            severity: "major",
                            pmid: "24569517",
                        });
                    }
                }
            }
            "omeprazole" => {
                // CYP2C19 inhibitor impairing clopidogrel prodrug bioactivation (Gilard 2008 JACC PMID 18206732; Juurlink 2009 CMAJ PMID 19176635)
                if is_2c19 {
                    // The pre-existing 2.33 is a whole-pathway potency.
                    // Preserve its reference effect after separating
                    // alternate activation. r + (1-r)/(1+I/Ki) = 1/(1+k).
                    let k = 2.33;
                    let competition = k / (1. - ALT_ACTIVATION * (1. + k));
                    let f = 1. / (1. + competition * s);
                    m.cyp2c19_mult *= f;
                    if (f - 1.0).abs() >= 0.01
                        && active.iter().all(|a: &ActiveDdiPerpetrator| a.perpetrator != "omeprazole")
                    {
                        let is_clop = victim_id == "clopidogrel";
                        active.push(ActiveDdiPerpetrator {
                            perpetrator: "omeprazole",
                            mechanism: if is_clop {
                                "cyp2c19_prodrug_bioactivation_inhibition"
                            } else {
                                "cyp2c19_inhibition"
                            },
                            cyp_enzyme: "CYP2C19",
                            clinical_direction: if is_clop {
                                "decreased_active_metabolite_antiplatelet_failure_risk"
                            } else {
                                "increased_victim_exposure"
                            },
                            severity: "major",
                            pmid: "18206732",
                        });
                    }
                }
            }
            "clarithromycin" => {
                // Strong hepatic & gut-wall CYP3A4 + P-gp inhibitor (Amsden 2002 PMID 11936570; Quinney 2013 PMID 22777148)
                let affects_3a4 = is_3a4;
                let affects_pgp = victim_is_oral && victim_pgp_efflux;
                let mut max_dev = 0.0_f64;
                if affects_3a4 {
                    max_dev = s;
                }
                if affects_pgp {
                    let f_p = (1.0 / (1.0 + 1.22 * s)).clamp(0.15, 1.0);
                    m.gut_pgp_mult *= f_p;
                    max_dev = max_dev.max((f_p - 1.0).abs());
                }
                if (affects_3a4 || affects_pgp)
                    && max_dev >= 0.01
                    && active.iter().all(|a: &ActiveDdiPerpetrator| a.perpetrator != "clarithromycin")
                {
                    active.push(ActiveDdiPerpetrator {
                        perpetrator: "clarithromycin",
                        mechanism: if affects_3a4 && affects_pgp {
                            "strong_hepatic_and_gut_cyp3a4_pgp_inhibition"
                        } else if affects_3a4 {
                            "strong_hepatic_and_gut_cyp3a4_inhibition"
                        } else {
                            "intestinal_pgp_inhibition"
                        },
                        cyp_enzyme: if affects_3a4 { "CYP3A4" } else { "P-gp" },
                        clinical_direction: "increased_victim_exposure",
                        severity: if affects_3a4 { "major" } else { "moderate" },
                        pmid: "11936570",
                    });
                }
            }
            "amiodarone" => {
                // Moderate-strong CYP3A4 & CYP2C9 inhibitor plus illustrative intestinal P-gp scaling
                // (Ohyama 2000 PMID 10718780 [CYP-expressing B-lymphoblastoid cell line microsomes;
                // DEA-mediated CYP2D6 inhibition intentionally omitted]; Heimark 1992 PMID 1563209).
                let affects_3a4 = is_3a4;
                let affects_2c9 = is_2c9;
                let affects_pgp = victim_is_oral && victim_pgp_efflux;
                let mut max_dev = 0.0_f64;
                if affects_3a4 {
                    let f_h = (1.0 / (1.0 + 0.61 * s)).clamp(0.25, 1.0);
                    m.cyp3a4_mult *= f_h;
                    max_dev = max_dev.max((f_h - 1.0).abs());
                    if victim_is_oral {
                        let f_g = (1.0 / (1.0 + 1.0 * s)).clamp(0.20, 1.0);
                        m.gut_cyp3a4_mult *= f_g;
                        max_dev = max_dev.max((f_g - 1.0).abs());
                    }
                }
                if affects_2c9 {
                    let f_2c9 = (1.0 / (1.0 + 1.75 * s)).clamp(0.20, 1.0);
                    m.cyp2c9_mult *= f_2c9;
                    max_dev = max_dev.max((f_2c9 - 1.0).abs());
                }
                if affects_pgp {
                    // Illustrative intestinal P-gp efflux scaling assumption
                    let f_p = (1.0 / (1.0 + 0.82 * s)).clamp(0.25, 1.0);
                    m.gut_pgp_mult *= f_p;
                    max_dev = max_dev.max((f_p - 1.0).abs());
                }
                if (affects_3a4 || affects_2c9 || affects_pgp)
                    && max_dev >= 0.01
                    && active.iter().all(|a: &ActiveDdiPerpetrator| a.perpetrator != "amiodarone")
                {
                    active.push(ActiveDdiPerpetrator {
                        perpetrator: "amiodarone",
                        mechanism: if affects_2c9 {
                            "cyp2c9_inhibition_anticoagulant_potentiation"
                        } else if affects_3a4 && affects_pgp {
                            "moderate_strong_cyp3a4_and_pgp_inhibition"
                        } else if affects_3a4 {
                            "moderate_strong_cyp3a4_inhibition"
                        } else {
                            "intestinal_pgp_inhibition"
                        },
                        cyp_enzyme: if affects_2c9 {
                            "CYP2C9"
                        } else if affects_3a4 {
                            "CYP3A4"
                        } else {
                            "P-gp"
                        },
                        clinical_direction: if victim_id == "warfarin" {
                            "increased_victim_exposure_bleeding_risk"
                        } else {
                            "increased_victim_exposure"
                        },
                        severity: if affects_2c9 { "major" } else { "moderate" },
                        pmid: if affects_2c9 { "1563209" } else { "10718780" },
                    });
                }
            }
            "rifampicin" => {
                // Strong hepatic & gut-wall CYP3A4, CYP2C9 & illustrative P-gp inducer
                // (Vishwanathan 2018 PMID 29381826; Niemi 2003 PMID 12882588; Heimark 1987 PMID 3665337)
                let affects_3a4 = is_3a4;
                let affects_2c9 = is_2c9;
                let affects_pgp = victim_is_oral && victim_pgp_efflux;
                let mut max_dev = 0.0_f64;
                if affects_3a4 {
                    max_dev = s;
                }
                if affects_2c9 {
                    let f_2c9 = (1.0 + 2.50 * s).clamp(1.0, 5.0);
                    m.cyp2c9_mult *= f_2c9;
                    max_dev = max_dev.max((f_2c9 - 1.0).abs());
                }
                if affects_pgp {
                    let f_p = (1.0 + 0.60 * s).clamp(1.0, 3.0);
                    m.gut_pgp_mult *= f_p;
                    max_dev = max_dev.max((f_p - 1.0).abs());
                }
                if (affects_3a4 || affects_2c9 || affects_pgp)
                    && max_dev >= 0.01
                    && active.iter().all(|a: &ActiveDdiPerpetrator| a.perpetrator != "rifampicin")
                {
                    active.push(ActiveDdiPerpetrator {
                        perpetrator: "rifampicin",
                        mechanism: if affects_2c9 {
                            "strong_cyp2c9_induction_anticoagulant_failure"
                        } else if affects_3a4 && affects_pgp {
                            "strong_hepatic_and_gut_cyp3a4_pgp_induction"
                        } else if affects_3a4 {
                            "strong_hepatic_and_gut_cyp3a4_induction"
                        } else {
                            "intestinal_pgp_induction"
                        },
                        cyp_enzyme: if affects_2c9 {
                            "CYP2C9"
                        } else if affects_3a4 {
                            "CYP3A4"
                        } else {
                            "P-gp"
                        },
                        clinical_direction: "decreased_victim_exposure_treatment_failure_risk",
                        severity: if affects_3a4 || affects_2c9 { "major" } else { "moderate" },
                        pmid: if affects_2c9 { "3665337" } else { "29381826" },
                    });
                }
            }
            _ => {}
        }
    }
    if victim_id=="atorvastatin" {m.oatp_mult/=1.+enzymes.uptake_inhibitor;}
    efflux.apply(&mut m, victim_is_oral);
    let [liver,gut] = enzymes.scales();
    m.cyp3a4_mult *= liver;
    if victim_is_oral { m.gut_cyp3a4_mult *= gut; }
    (m, active)
}

/// Compute leave-one-out `DdiModulation` excluding `exclude_perpetrator` so each perpetrator alert
/// is gated and attributed by its own independent marginal AUC shift (`|marginal - 1.0| >= 0.05`).
pub fn compute_ddi_excluding_perpetrator(
    victim_id: &str,
    victim_cyp_pathway: &str,
    victim_pgp_efflux: bool,
    victim_is_oral: bool,
    active_drugs: &[(&str, f64)],
    exclude_perpetrator: &str,
) -> DdiModulation {
    compute_ddi_excluding_perpetrator_at(victim_id, victim_cyp_pathway, victim_pgp_efflux, victim_is_oral, active_drugs, exclude_perpetrator, (&[],0.))
}

pub(crate) fn compute_ddi_excluding_perpetrator_at(
    victim_id: &str,
    victim_cyp_pathway: &str,
    victim_pgp_efflux: bool,
    victim_is_oral: bool,
    active_drugs: &[(&str, f64)],
    exclude_perpetrator: &str,
    clock: (&[crate::living_body::LivingDrugInput], f64),
) -> DdiModulation {
    let filtered: Vec<(&str, f64)> = active_drugs
        .iter()
        .copied()
        .filter(|&(id, _)| id != exclude_perpetrator)
        .collect();
    compute_ddi_for_victim_at(
        victim_id,
        victim_cyp_pathway,
        victim_pgp_efflux,
        victim_is_oral,
        &filtered, clock,
    )
    .0
}

pub fn format_ddi_alert_with_marginal(
    perp: &ActiveDdiPerpetrator,
    victim_id: &str,
    net_auc_ratio_vs_monotherapy: f64,
    marginal_auc_ratio: f64,
) -> Value {
    json!({
        "perpetrator": perp.perpetrator,
        "victim": victim_id,
        "mechanism": perp.mechanism,
        "cyp_enzyme": perp.cyp_enzyme,
        "auc_ratio_vs_monotherapy": round3(net_auc_ratio_vs_monotherapy),
        "net_auc_ratio_vs_monotherapy": round3(net_auc_ratio_vs_monotherapy),
        "marginal_auc_ratio": round3(marginal_auc_ratio),
        "ratio_basis": "steady_state_exposure_ratio",
        "clinical_direction": perp.clinical_direction,
        "severity": perp.severity,
        "pmid": perp.pmid,
    })
}

pub fn format_ddi_alert(
    perp: &ActiveDdiPerpetrator,
    victim_id: &str,
    auc_ratio_vs_monotherapy: f64,
) -> Value {
    format_ddi_alert_with_marginal(perp, victim_id, auc_ratio_vs_monotherapy, auc_ratio_vs_monotherapy)
}

// Same input units as sim/pk/run_first.py and data/routes/pk/compounds.json.
// Wood 2017 (PMID 28887366), Morse 2019 (31250974), Poulin (22009717).
// The reference liver masses come from the two segmented bodies. Systemic
// Q is live here, unlike the resting Python IV development grid.
fn probe_capacity(
    id: &str,
    male: bool,
    fu: f64,
    pgx: &PharmacogenomicsInput,
) -> Option<(f64, f64)> {
    let grams = if male { 1810.2252 } else { 2274.72 };
    let hep = |x: f64, free: f64| x * 0.099 / free; // 99 million cells/g, uL -> mL
    let neutral = |x, free, mic| {
        let a = hep(x, free);
        let b = mic / (21.4 * 0.93);
        (a - b) / f64::ln(a / b)
    };
    let albumin = |pka: f64| {
        let fi = (1.0 + 10f64.powf(7.0 - pka)) / (1.0 + 10f64.powf(7.4 - pka));
        13.3 * fi / (1.0 + 12.3 * fu * fi)
    };
    let (capacity, rb) = match id {
        "caffeine" | "caffeine_oral" => (
            neutral(2.064, 0.96, 0.4) * (0.021 + 0.979 * pgx.cyp1a2_activity),
            1.046,
        ),
        "antipyrine" => (neutral(0.506, 0.95, 0.13), 1.0),
        "diclofenac" => (hep(65.421, 0.94) * albumin(3.99), 0.55),
        "atorvastatin" => {
            // Preserve passive diffusion. The partition of combined active
            // uptake between 1B1 and 1B3 is unknown; use a 1B1-dominant proxy.
            let passive = hep(13.0, 1.0);
            let met = 77.3 * 0.032;
            (
                (hep(63.0, 1.0) * pgx.slco1b1_activity + passive) * met / (met + passive)
                    * albumin(4.46),
                0.55,
            )
        }
        _ => return None,
    };
    Some((capacity * grams, rb))
}

fn distribution_l(id: &str, is_custom: bool, male: bool, mw: f64, log_p: f64, fu: f64) -> f64 {
    disposition::volume(if is_custom { "" } else { id }, male, mw, log_p, fu)
}

mod disposition;

/// Finite administration train. Amount, oral availability, Vd, elimination
/// and BBB partition come from the same patient PK calculation as micro-PK.
/// The first-order effect compartment is a proxy, not a dosing prediction.
#[derive(Debug, Clone, PartialEq, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct CnsCourse {
    id: String,
    #[serde(with = "cns_decimal")]
    first_h: f64,
    #[serde(with = "cns_decimal")]
    tau_h: f64,
    doses: u32,
    #[serde(with = "cns_decimal")]
    brain_peak_um: f64,
    #[serde(with = "cns_decimal")]
    elimination_h: f64,
    oral: bool,
    #[serde(with = "cns_decimal")]
    equilibration_h: f64,
    #[serde(with = "cns_decimal")]
    ec50_um: f64,
}

impl CnsCourse {
    // Exact finite geometric sum, evaluated from most recent eligible dose.
    fn concentrations(&self, day: f64) -> (f64, f64) {
        let h = day * 24.0 - self.first_h;
        if h < 0.0 || self.doses == 0 {
            return (0.0, 0.0);
        }
        let n = (1.0 + (h / self.tau_h).floor()).min(f64::from(self.doses));
        let age = (h - (n - 1.0) * self.tau_h).max(0.0);
        let sum =
            |k: f64| (-age * k).exp() * (-n * k * self.tau_h).exp_m1() / (-k * self.tau_h).exp_m1();
        let e = self.equilibration_h;
        // Convolution with e exp(-et), using the limiting divided difference
        // if a patient's clearance makes the two eigenvalues coincide.
        let lag = |k: f64| {
            if (k - e).abs() < 1e-7 * e {
                let a = (-e * self.tau_h).exp();
                let b = (-n * e * self.tau_h).exp();
                e * sum(e) * (age + self.tau_h * (a / (1.0 - a) - n * b / (1.0 - b)))
            } else {
                e * (sum(k) - sum(e)) / (e - k)
            }
        };
        let k = self.elimination_h;
        let concentration = |f: &dyn Fn(f64) -> f64| {
            let ka = enteric::ka(&self.id);
            let v = if !self.oral {
                f(k)
            } else if (ka - k).abs() < 1e-6 {
                ka * (f(ka - 1e-6) - f(ka + 1e-6)) / 2e-6
            } else {
                ka * (f(k) - f(ka)) / (ka - k)
            };
            self.brain_peak_um * v.max(0.0)
        };
        (concentration(&sum), concentration(&lag))
    }
}

// A prescription is repeated on resume, but its first dose must not be.
// An identical course keeps its phase and finite administration limit.
// A changed prescription starts a new window relative to the cut. Old
// delivered trains retain their original PK for washout.
#[derive(Clone, Debug, PartialEq, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Prescription {
    first_us: u64,
    delay_us: u64,
    scale: String,
    count: Option<u32>,
}

#[derive(Default, Clone, Debug, PartialEq, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct BrainExposure {
    courses: Vec<CnsCourse>,
    plans: std::collections::BTreeMap<String, Prescription>,
}

const CNS_DAY: u64 = 86_400_000_000;
const HOUR: f64 = 3_600_000_000.;

impl CnsCourse {
    fn through(&self, us: u64) -> u32 {
        let first = (self.first_h * HOUR).round() as u64;
        if us < first {
            return 0;
        }
        let interval = (self.tau_h * HOUR).round() as u64;
        u64::from(self.doses).min(1 + (us - first) / interval) as u32
    }

    fn adjacent(&self, next: &Self) -> bool {
        self.id == next.id
            && self.tau_h == next.tau_h
            && self.oral == next.oral
            && self.brain_peak_um == next.brain_peak_um
            && self.elimination_h == next.elimination_h
            && self.equilibration_h == next.equilibration_h
            && self.ec50_um == next.ec50_um
            && ((self.first_h + self.tau_h * f64::from(self.doses) - next.first_h) * HOUR).abs()
                < 0.5
    }
}

impl BrainExposure {
    pub(crate) fn active_scale(&self, d: &crate::living_body::LivingDrugInput, end_us: u64) -> f64 {
        let Some(p) = self.plans.get(&d.id) else { return 0.; };
        let interval = lookup_drug_biophysics(&d.id).unwrap().dosing_interval_days;
        let period = (interval * CNS_DAY as f64).round() as u64;
        if end_us < p.first_us || p.count.is_some_and(|n| end_us - p.first_us >= u64::from(n) * period) {
            0.
        } else {
            d.dose_scale
        }
    }

    pub(crate) fn checkpoint(&self) -> Option<Self> {
        (!self.plans.is_empty() || !self.courses.is_empty()).then(|| self.clone())
    }

    pub(crate) fn validate(&self, now: u64) -> Result<(), String> {
        let invalid = "invalid regional PK checkpoint";
        if self.courses.len() > 512 || self.plans.len() > 4 {
            return Err(invalid.into());
        }
        for (id, p) in &self.plans {
            if !cns_drug(id)
                || p.delay_us > 3650 * CNS_DAY
                || p.first_us < p.delay_us
                || p.first_us - p.delay_us > now
                || p.count.is_some_and(|n| !(1..=3651).contains(&n))
                || !p
                    .scale
                    .parse::<f64>()
                    .is_ok_and(|x| x.is_finite() && x > 0.)
            {
                return Err(invalid.into());
            }
        }
        for c in &self.courses {
            let bp = lookup_drug_biophysics(&c.id).ok_or(invalid)?;
            if !cns_drug(&c.id)
                || c.oral != bp.is_oral_route()
                || c.tau_h != bp.dosing_interval_days * 24.
                || c.doses == 0
                || c.first_h < 0.
                || !c.first_h.is_finite()
                || !(0.0..=1e10).contains(&c.brain_peak_um)
                || ![c.elimination_h, c.equilibration_h, c.ec50_um]
                    .iter()
                    .all(|v| v.is_finite() && *v > 0.)
                || c.through(now) != c.doses
            {
                return Err(invalid.into());
            }
        }
        Ok(())
    }

    pub(crate) fn fingerprint(&self, as_of: u64) -> String {
        if self.courses.is_empty() && self.plans.is_empty() {
            return String::new();
        }
        // A later observation may include additional doses or DDI partitions.
        // Hash the actual dose/interval, disposition, and only delivered PK to date.
        let mut prefix = self.clone();
        prefix.courses.retain_mut(|c| {
            c.doses = c.through(as_of);
            c.doses > 0
        });
        prefix.plans.retain(|_, p| p.first_us <= as_of);
        if prefix.courses.is_empty() && prefix.plans.is_empty() {
            return String::new();
        }
        crate::sha256::sha256_hex(&serde_json::to_vec(&prefix).expect("finite CNS course"))
    }

    pub(crate) fn onset_us(&self, id: &str) -> Option<u64> {
        self.plans.get(id).map(|p| p.first_us)
    }
}

// Preserve the exact dose train coefficients through JS and the fast JSON
// parser. Keeping a rounded plasma measurement here would change future PK.
mod cns_decimal {
    use serde::{Deserialize, Deserializer, Serializer};
    pub fn serialize<S: Serializer>(v: &f64, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&v.to_string())
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        String::deserialize(d)?
            .parse()
            .map_err(serde::de::Error::custom)
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn regional_exposure(
    drugs: &[crate::living_body::LivingDrugInput],
    offset_us: u64,
    horizon: f64,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb: f64,
    pen: f64,
    gut: GutFirstPassInput,
    previous: Option<&BrainExposure>,
    age_at: Option<&dyn Fn(f64) -> ClosedLoopClinicalState>,
) -> Result<BrainExposure, String> {
    if previous.is_none() && !drugs.iter().any(|d| cns_drug(&d.id) && d.dose_scale > 0.) {
        return Ok(BrainExposure::default());
    }
    let end_us = offset_us + (horizon * CNS_DAY as f64).round() as u64;
    let mut result = BrainExposure::default();
    if let Some(prev) = previous {
        result.courses.clone_from(&prev.courses);
    }
    let mut absolute = drugs.to_vec();
    for d in &mut absolute {
        let delay_us = (d.start_day * CNS_DAY as f64).round() as u64;
        let first_us = offset_us + delay_us;
        d.start_day = first_us as f64 / CNS_DAY as f64;
        if !cns_drug(&d.id) || d.dose_scale <= 0. {
            continue;
        }
        let mut plan = Prescription {
            first_us,
            delay_us,
            scale: d.dose_scale.to_string(),
            count: d.dose_count,
        };
        if let Some(old) = previous.and_then(|p| p.plans.get(&d.id)) {
            if old.scale == plan.scale
                && old.count == plan.count
                && (old.delay_us == delay_us || old.first_us == first_us)
            {
                plan = old.clone();
                d.start_day = plan.first_us as f64 / CNS_DAY as f64;
            }
        }
        result.plans.insert(d.id.clone(), plan);
    }
    let incoming = brain_exposure_at(
        &absolute,
        end_us as f64 / CNS_DAY as f64,
        phys,
        pgx,
        bbb,
        pen,
        gut,
        age_at,
    )?;
    for mut course in incoming.courses {
        if previous.and_then(|p| p.plans.get(&course.id)) == result.plans.get(&course.id) {
            let delivered = course.through(offset_us);
            if delivered == course.doses {
                continue;
            }
            course.first_h += f64::from(delivered) * course.tau_h;
            course.doses -= delivered;
        }
        // Rejoin compatible pieces so an observation cannot alter either
        // summation order or checkpoint representation.
        if let Some(tail) = result
            .courses
            .iter_mut()
            .rev()
            .find(|c| c.id == course.id && c.adjacent(&course))
        {
            tail.doses += course.doses;
        } else {
            result.courses.push(course);
        }
    }
    result
        .courses
        .sort_by(|a, b| a.id.cmp(&b.id).then(a.first_h.total_cmp(&b.first_h)));
    result.validate(end_us)?;
    Ok(result)
}

#[derive(Clone, Debug, serde::Serialize)]
pub(crate) struct EffectSite {
    brain_unbound_um: f64,
    ec50_um: f64,
    effect_site_um: f64,
    equilibration_rate_per_h: f64,
    pub(crate) response_01: f64,
    scope: &'static str,
}

impl BrainExposure {
    pub fn effect(&self, id: &str, day: f64) -> f64 {
        let drive: f64 = self
            .courses
            .iter()
            .filter(|c| c.id == id)
            .map(|c| c.concentrations(day).1 / c.ec50_um)
            .sum();
        drive / (1.0 + drive)
    }

    pub(crate) fn snapshot(&self, day: f64) -> BTreeMap<String, EffectSite> {
        let mut result = BTreeMap::new();
        for c in &self.courses {
            if day * 24.0 < c.first_h || result.contains_key(&c.id) {
                continue;
            }
            let (brain, site) = self
                .courses
                .iter()
                .filter(|b| b.id == c.id)
                .map(|b| b.concentrations(day))
                .fold((0.0, 0.0), |(x, y), (a, b)| (x + a, y + b));
            result.insert(c.id.clone(), EffectSite {
                brain_unbound_um: brain,
                ec50_um: c.ec50_um,
                effect_site_um: site,
                equilibration_rate_per_h: c.equilibration_h,
                response_01: self.effect(&c.id, day),
                scope: "illustrative finite-dose effect site",
            });
        }
        result
    }
}

pub(crate) fn cns_drug(id: &str) -> bool {
    matches!(id, "levodopa" | "lecanemab" | "diazepam" | "fluoxetine")
}

pub(crate) fn brain_exposure(
    drugs: &[crate::living_body::LivingDrugInput],
    horizon: f64,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb: f64,
    pen: f64,
    gut: GutFirstPassInput,
) -> Result<BrainExposure, String> {
    brain_exposure_at(drugs, horizon, phys, pgx, bbb, pen, gut, None)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn brain_exposure_at(
    drugs: &[crate::living_body::LivingDrugInput],
    horizon: f64,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb: f64,
    pen: f64,
    gut: GutFirstPassInput,
    age_at: Option<&dyn Fn(f64) -> ClosedLoopClinicalState>,
) -> Result<BrainExposure, String> {
    let mut courses = Vec::new();
    for d in drugs
        .iter()
        .filter(|d| cns_drug(&d.id) && d.dose_scale > 0.0 && d.start_day <= horizon)
    {
        let bp = lookup_drug_biophysics(&d.id).ok_or("CNS entry missing PK")?;
        // Illustrative response kinetics. Levodopa models the slower dopamine
        // response, not a claim that plasma levodopa has this half-life.
        let (rate, ec50) = match bp.id {
            "levodopa" => (0.07, 0.08),
            "lecanemab" => (0.01, 0.00030),
            "diazepam" => (0.8, bp.ic50_um),
            "fluoxetine" => (0.04, bp.ic50_um),
            _ => unreachable!(),
        };
        let tau = bp.dosing_interval_days;
        let count = d
            .dose_count
            .unwrap_or(u32::MAX)
            .min(1 + (((horizon * CNS_DAY as f64).round() - (d.start_day * CNS_DAY as f64).round())
                / (tau * CNS_DAY as f64).round()).floor() as u32);
        // Partition at co-medication changes. Freeze disposition at each dose,
        // never give an earlier dose a later perpetrator's clearance.
        let mut boundaries = vec![0, count];
        // Age-dependent clearance is sampled at the first administration
        // of each treatment year, never at an arbitrary observation date.
        if age_at.is_some() {
            let mut year = 1;
            while (f64::from(year) * 365.25 / tau).ceil() < f64::from(count) {
                boundaries.push((f64::from(year) * 365.25 / tau).ceil() as u32);
                year += 1;
            }
        }
        for other in drugs {
            let first = ((other.start_day - d.start_day) / tau).ceil() as u32;
            if first > 0 && first < count {
                boundaries.push(first);
            }
            if let Some(n) = other.dose_count {
                let interval = lookup_drug_biophysics(&other.id)
                    .ok_or("missing interval")?
                    .dosing_interval_days;
                let end =
                    ((other.start_day + f64::from(n) * interval - d.start_day) / tau).ceil() as u32;
                if end > 0 && end < count {
                    boundaries.push(end);
                }
            }
        }
        boundaries.sort_unstable();
        boundaries.dedup();
        for pair in boundaries.windows(2) {
            let start = d.start_day + f64::from(pair[0]) * tau;
            let aged = age_at.map(|f| f(start));
            let phys = aged.as_ref().unwrap_or(phys);
            let active: Vec<_> = drugs
                .iter()
                .filter(|a| {
                    a.start_day <= start
                        && a.dose_scale > 0.0
                        && a.dose_count.is_none_or(|n| {
                            start
                                < a.start_day
                                    + f64::from(n)
                                        * lookup_drug_biophysics(&a.id)
                                            .unwrap()
                                            .dosing_interval_days
                        })
                })
                .map(|a| (a.id.as_str(), a.dose_scale))
                .collect();
            let (ddi, _) = compute_ddi_for_victim_at(
                bp.id,
                bp.cyp_pathway,
                bp.pgp_efflux,
                bp.is_oral_route(),
                &active,(drugs,start),
            );
            let pk = evaluate_catalog_drug_pk_pd_with_ddi(
                bp.id,
                d.dose_scale,
                "brain",
                phys,
                pgx,
                bbb,
                pen,
                gut,
                ddi,
            )?
            .ok_or("missing CNS drug")?;
            let vd = distribution_l(
                bp.id,
                false,
                phys.reference_male,
                bp.mw_da,
                bp.log_p,
                bp.fu_p,
            ) * phys.vd_scale(bp.log_p);
            let renal = bp.f_renal * bp.cl_total_healthy_ml_min * phys.cl_renal_scale;
            let avail = if bp.is_oral_route() {
                (1.0 - (pk.cl_patient_ml_min - renal) / (phys.hepatic_blood_flow_ml_min*enteric::rb(bp.id)))
                    * pk.fg_ratio_vs_baseline * enteric::fa(bp.id,bp.pgp_efflux)
                    * enteric::fg(bp.id,bp.cyp_pathway=="CYP3A4",1.,1.)
            } else {
                1.0
            };
            courses.push(CnsCourse {
                id: bp.id.to_owned(),
                first_h: start * 24.0,
                tau_h: tau * 24.0,
                doses: pair[1] - pair[0],
                brain_peak_um: bp.typical_dose_mg * d.dose_scale * avail / vd * 1000.0
                    / bp.mw_da
                    * pk.fu_effective
                    * pk.kp_uu_organ
                    * pk.stroma_penetration_factor,
                elimination_h: pk.cl_patient_ml_min * 0.06 / vd,
                oral: bp.is_oral_route(),
                equilibration_h: rate,
                ec50_um: ec50,
            });
        }
    }
    Ok(BrainExposure { courses, ..BrainExposure::default() })
}

// Convert blood flow to the plasma basis before applying plasma fu.
// Keep the calibrated inverse-CL path only for entries without IVIVE inputs.
struct HepaticInput {
    flow: f64,
    reference_flow: f64,
    healthy_cl: f64,
    capacity: f64,
    reference_capacity: f64,
    renal: f64,
}

fn hepatic_input(
    id: &str,
    custom: bool,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    fu: f64,
    anchor: f64,
    renal_fraction: f64,
) -> HepaticInput {
    let q = phys.hepatic_blood_flow_ml_min;
    let q0 = 1450.0;
    if !custom {
        if let Some((capacity, rb)) = probe_capacity(id, phys.reference_male, fu, pgx) {
            let (reference_capacity, _) =
                probe_capacity(id, phys.reference_male, fu, &Default::default()).unwrap();
            let reference_flow = q0 * rb;
            let healthy_cl = reference_flow * fu * reference_capacity
                / (reference_flow + fu * reference_capacity);
            return HepaticInput {
                flow: q * rb,
                reference_flow,
                healthy_cl,
                capacity,
                reference_capacity,
                renal: 0.0,
            };
        }
    }
    let renal = renal_fraction.clamp(0.0, 1.0);
    if !custom && id=="remifentanil" {
        // Non-specific tissue and blood esterase clearance, outside Qh.
        return HepaticInput {flow:q,reference_flow:q0,healthy_cl:anchor,
            capacity:0.,reference_capacity:0.,renal:0.};
    }
    let rb=if custom {1.} else {enteric::rb(id)};
    let (q,q0)=(q*rb,q0*rb);
    let hepatic = (anchor * (1.0 - renal)).min(q0 * (1.-1e-6));
    let capacity = if hepatic > 1e-9 {
        q0 * hepatic / (q0 - hepatic) / fu.max(1e-4)
    } else {
        0.0
    };
    HepaticInput {
        flow: q,
        reference_flow: q0,
        healthy_cl: anchor,
        capacity,
        reference_capacity: capacity,
        // The reduced paroxetine probe has a small parent renal route.
        // As in adult_pk, express its reference clearance per free parent
        // before live GFR scaling. Keep the 2% route even in poor metabolizers.
        renal: if !custom && id == "paroxetine" {
            anchor * renal * (albumin_unbound(fu, phys.albumin_g_dl) / fu)
        } else {
            anchor * renal
        },
    }
}

#[allow(clippy::too_many_arguments)]
fn evaluate_pk_core(
    drug_id: String,
    is_custom: bool,
    is_prodrug: bool,
    is_oral: bool,
    mw_da: f64,
    log_p: f64,
    fu_0: f64,
    f_renal: f64,
    cl_healthy_total_ml_min: f64,
    cyp_pathway: &str,
    pgp_efflux: bool,
    ic50_um: f64,
    dose_mg: f64,
    dosing_interval_days: f64,
    kp_override: Option<f64>,
    target_organ: &str,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
    gut_fp: GutFirstPassInput,
    ddi: DdiModulation,
) -> Result<DrugPkPdResult, String> {
    let HepaticInput {flow:q_h, reference_flow:q_h0, healthy_cl:cl_healthy_total_ml_min,
        capacity, reference_capacity:cl_int_0, renal:cl_r0} =
        hepatic_input(&drug_id,is_custom,phys,pgx,fu_0,cl_healthy_total_ml_min,f_renal);

    // 1. Live albumin mass-action shift in unbound fraction (Verbeeck 2008 PMID 18762933)
    let fu_eff = albumin_unbound(fu_0, phys.albumin_g_dl);

    // 2. CYP pharmacogenomic + perpetrator DDI multiplier (Zanger & Schwab 2013; Mega 2009; IWPC Klein 2009; Sager 2014; Amsden 2002; Vishwanathan 2018; Gilard 2008; Heimark 1987/1992)
    let cyp_scale = metabolism(&drug_id, is_custom, cyp_pathway, pgx, ddi)?;

    // 3. Well-stirred hepatic + intact-nephron renal clearance (Rowland 1973; Bricker 1960)
    let f_ren = f_renal.clamp(0.0, 1.0);
    // Net pathway perturbations on baseline intrinsic capacity. For
    // diclofenac retain an illustrative parallel non-CYP (UGT) component.
    let pathway_scale = ddi.intrinsic_scale(&drug_id, is_custom, cyp_scale, pgx);
    let cl_int_eff = capacity * phys.cl_hepatic_scale * pathway_scale;
    let cl_h_eff = if cl_int_eff > 1e-9 {
        q_h * (fu_eff * cl_int_eff) / (q_h + fu_eff * cl_int_eff)
    } else {
        0.0
    };
    let cl_r_eff = cl_r0 * phys.cl_renal_scale * ddi.renal_scale();
    let esterase=if !is_custom && drug_id=="remifentanil"{cl_healthy_total_ml_min}else{0.};
    let cl_total_eff = (cl_h_eff + cl_r_eff+esterase).max(1e-4);

    // Rowland, Benet & Graham 1973 (PMID 4764426): explicit route metadata (`is_oral`) determines
    // hepatic & gut first-pass bioavailability (`F_h * F_g * F_a`), strictly sparing IV/SC/inhaled drugs!
    let fh_ratio = if is_oral && cl_int_0 > 1e-9 {
        let fh_0 = q_h0 / (q_h0 + fu_0 * cl_int_0);
        let fh_eff = q_h / (q_h + fu_eff * cl_int_eff);
        fh_eff / fh_0
    } else {
        1.0
    };
    let gut_fp=if is_custom{gut_fp}else{pgx.gut_activity(&drug_id,gut_fp)};
    let eff_gut_fp = ddi.apply_to_gut(gut_fp);
    let fg_ratio = gut_ratio(if is_custom {""} else {&drug_id},is_oral,cyp_pathway,pgp_efflux,eff_gut_fp,phys.hepatic_blood_flow_ml_min/1450.);

    // Prodrug bioactivation inversion (e.g. clopidogrel via CYP2C19; Mega 2009 PMID 19106084; Gilard 2008 PMID 18206732):
    // Reduced CYP activity or CYP inhibition DECREASES active-metabolite formation -> treatment failure,
    // opposite sign from parent-drug clearance substrates where reduced CYP causes toxicity.
    let (total_auc_fold, unbound_auc_fold, active_metabolite_fold, prodrug_activation_failure_flag) =
        if is_prodrug {
            let act_fold = if dose_mg <= 0.0 {
                0.0
            } else {
                (cyp_scale * phys.cl_hepatic_scale * fg_ratio).clamp(0.05, 3.0)
            };
            let fail = dose_mg > 0.0 && act_fold < 0.45;
            (act_fold, act_fold, Some(act_fold), fail)
        } else {
            let tot = (cl_healthy_total_ml_min / cl_total_eff) * fh_ratio * fg_ratio;
            // Unbound exposure fold (Verbeeck 2008: drives clinical efficacy & toxicity when albumin shifts)
            let unb = tot * (fu_eff / fu_0.max(1e-4));
            (tot, unb, None, false)
        };

    // Average steady-state unbound plasma concentration over dosing interval (uM):
    // C_ss_total (mg/mL) = Dose_mg / (CL_mL_min * 1440 * interval_days); convert mg/mL -> uM via * 1e6 / MW_Da
    // Absolute parent bioavailability matters for concentrations even
    // when it cancels in AUC ratios. Use the same baseline factors as the
    // gut response above, once only, before the variable first-pass ratio.
    let oral_reference = if is_oral {
        let id=if is_custom {""} else {&drug_id};
        enteric::fa(id,pgp_efflux) * enteric::fg(id,cyp_pathway.trim().eq_ignore_ascii_case("CYP3A4"),1.,1.)
            * q_h0 / (q_h0 + fu_0*cl_int_0)
    } else if is_custom { 1.0 } else { disposition::depot(&drug_id).0 };
    // The bowel-binding occupancy comparator below is local. Do not
    // report its surrogate concentration as circulating drug.
    let luminal = !is_custom && lookup_drug_biophysics(&drug_id).is_some_and(|bp|bp.route=="luminal");
    let c_total_healthy_um = (dose_mg * oral_reference
        / (cl_healthy_total_ml_min.max(0.05) * 1440.0 * dosing_interval_days.max(0.05)))
        * (1.0e6 / mw_da.max(30.0));
    let cu_plasma_healthy_um = c_total_healthy_um * fu_0;
    let cu_plasma_um = cu_plasma_healthy_um * unbound_auc_fold;

    // 4. Vascular barrier Kp,uu & CAF/ECM stroma penetration
    let target_is_brain = target_organ.trim().eq_ignore_ascii_case("brain");
    let kp_uu_organ = if target_is_brain {
        compute_kp_uu_bbb(mw_da, log_p, pgp_efflux, bbb_leakiness, kp_override)
    } else if mw_da >= 15_000.0 {
        // Illustrative peripheral interstitial proxy for mAbs (qualitative context: Shah & Betts 2013 PMID 23406896 mixed-species tissue/plasma ratios)
        0.15
    } else {
        0.85
    };
    let pen = stroma_penetration_factor.clamp(0.25, 1.0);
    let cu_tissue_um = cu_plasma_um * kp_uu_organ * pen;

    // 5. Hill-Langmuir Emax receptor occupancy (Holford & Sheiner 1981 PMID 7032803)
    // For warfarin, VKORC1 (-1639G>A) shifts target IC50 downward (IWPC Klein 2009 PMID 19228618; CPIC Johnson 2017 PMID 28198005).
    let eff_ic50_um = if drug_id == "warfarin" {
        ic50_um * pgx.vkorc1_ic50_mult()? * pgx.adult.vit_k
    } else {
        ic50_um
    };
    let target_occupancy_pct = if dose_mg <= 0.0 {
        0.0
    } else {
        (100.0 * cu_tissue_um / (eff_ic50_um + cu_tissue_um)).clamp(0.0, 100.0)
    };
    let (warfarin_inr, bleeding_risk_index, major_bleeding_risk, thromboembolic_failure_risk) =
        if drug_id == "warfarin" {
            if dose_mg <= 0.0 {
                (Some(1.0), Some(0.0), Some(false), Some(false))
            } else {
                // Illustrative vitamin-K clotting-factor depletion INR model: INR = 1 / (1 - E_max * occupancy)
                let inh = (target_occupancy_pct / 100.0).clamp(0.0, 0.99);
                // Thyroid-dependent factor turnover acts on the balance
                // of blocked vs available synthesis, not on CYP2C9 or dose.
                // Reduced PD sensitivity model (direction PMID 15251480).
                let deficit = 0.93 * inh;
                let inr = if phys.thyroid_turnover == 1. {
                    1.0 / (1.0 - deficit)
                } else {
                    1. + phys.thyroid_turnover * deficit / (1. - deficit)
                }.clamp(1.0, 12.0);
                let bleed = ((inr - 2.0).max(0.0) / 4.5).powf(1.35).clamp(0.0, 1.0);
                (Some(inr), Some(bleed), Some(inr > 4.0), Some(inr < 1.5))
            }
        } else {
            (None, None, None, None)
        };
    let bbb_excluded = target_is_brain && kp_uu_organ < 0.05;
    let renal_toxicity_flag = !is_prodrug && f_ren >= 0.45 && unbound_auc_fold >= 2.2;
    let hepatic_toxicity_flag =
        !is_prodrug && f_ren <= 0.35 && phys.cl_hepatic_scale < 0.65 && unbound_auc_fold >= 2.0;

    let size_adjusted_vd_l = (phys.mass_ratio != 1. || phys.lean_ratio != 1.).then(|| {
        if luminal { return 0.; }
        distribution_l(&drug_id, is_custom, phys.reference_male, mw_da, log_p, fu_0)
            * phys.vd_scale(log_p)
    });
    Ok(DrugPkPdResult {
        size_adjusted_vd_l,
        drug_id,
        is_custom,
        target_organ: target_organ.to_owned(),
        mw_da,
        fu_healthy: fu_0,
        fu_effective: fu_eff,
        cl_healthy_ml_min: cl_healthy_total_ml_min,
        cl_patient_ml_min: cl_total_eff,
        total_auc_fold: if luminal {0.} else {total_auc_fold},
        unbound_auc_fold: if luminal {0.} else {unbound_auc_fold},
        cu_plasma_um: if luminal {0.} else {cu_plasma_um},
        kp_uu_organ,
        stroma_penetration_factor: pen,
        cu_tissue_um,
        ic50_um: eff_ic50_um,
        target_occupancy_pct,
        fg_ratio_vs_baseline: fg_ratio,
        bbb_excluded,
        renal_toxicity_flag,
        hepatic_toxicity_flag,
        is_prodrug,
        active_metabolite_fold,
        prodrug_activation_failure_flag,
        warfarin_inr,
        bleeding_risk_index,
        major_bleeding_risk,
        thromboembolic_failure_risk,
    })
}

pub(crate) const BETA_IDS: [&str; 3] = ["metoprolol", "carvedilol", "bisoprolol"];

/// Competitive loads from unrounded patient unbound plasma (µM). These
/// binding proxies are separate from the functional cardiac EC50 values.
pub(crate) fn beta_antagonist_load(id: &str, free_um: f64) -> Option<[f64; 2]> {
    let kd = match id {
        // Baker, PMID 28400472. Log10 Kd in M, -9.75 and -10.62.
        "carvedilol" => [0.000178, 0.0000240],
        // Baker, PMID 15655528, beta1 log10 Kd -7.26. Retain the model's
        // 35-fold myocardial selectivity (PMID 10882399). The beta2
        // extrapolation is a proxy, not a measured airway affinity.
        "metoprolol" => {
            let beta1 = 10_f64.powf(-7.26 + 6.);
            [beta1, beta1 * 35.]
        }
        // Baker, PMID 15655528. Log10 Kd in M, -7.83 and -6.70.
        "bisoprolol" => [0.0148, 0.200],
        _ => return None,
    };
    Some(kd.map(|k| free_um / k))
}

/// Evaluate first-principles PK -> vascular barrier -> target occupancy for a catalog drug.
pub fn evaluate_catalog_drug_pk_pd(
    drug_id: &str,
    dose_scale: f64,
    target_organ: &str,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
) -> Result<Option<DrugPkPdResult>, String> {
    evaluate_catalog_drug_pk_pd_with_fg(
        drug_id,
        dose_scale,
        target_organ,
        phys,
        pgx,
        bbb_leakiness,
        stroma_penetration_factor,
        GutFirstPassInput::default(),
    )
}

#[allow(clippy::too_many_arguments)]
pub fn evaluate_catalog_drug_pk_pd_with_fg(
    drug_id: &str,
    dose_scale: f64,
    target_organ: &str,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
    gut_fp: GutFirstPassInput,
) -> Result<Option<DrugPkPdResult>, String> {
    evaluate_catalog_drug_pk_pd_with_ddi(
        drug_id,
        dose_scale,
        target_organ,
        phys,
        pgx,
        bbb_leakiness,
        stroma_penetration_factor,
        gut_fp,
        DdiModulation::none(),
    )
}

#[allow(clippy::too_many_arguments)]
pub fn evaluate_catalog_drug_pk_pd_with_ddi(
    drug_id: &str,
    dose_scale: f64,
    target_organ: &str,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
    gut_fp: GutFirstPassInput,
    ddi: DdiModulation,
) -> Result<Option<DrugPkPdResult>, String> {
    let Some(bp) = lookup_drug_biophysics(drug_id) else {
        return Ok(None);
    };
    if !(0.0..=10.0).contains(&dose_scale){return Err("dose_scale must be 0..=10".into());}
    let effective_scale=dose_scale;
    let dose_mg = bp.typical_dose_mg * effective_scale;
    Ok(Some(evaluate_pk_core(
        bp.id.to_owned(),
        false,
        bp.is_prodrug,
        bp.is_oral_route(),
        bp.mw_da,
        bp.log_p,
        bp.fu_p,
        bp.f_renal,
        bp.cl_total_healthy_ml_min,
        bp.cyp_pathway,
        bp.pgp_efflux,
        bp.ic50_um,
        dose_mg,
        bp.dosing_interval_days,
        bp.kp_uu_bbb_override,
        target_organ,
        phys,
        pgx,
        bbb_leakiness,
        stroma_penetration_factor,
        gut_fp,
        ddi,
    )?))
}

/// Evaluate first-principles PK -> vascular barrier -> target occupancy for a Custom BYO Hypothesis Drug.
pub fn evaluate_custom_drug_pk_pd(
    spec: &CustomDrugSpec,
    default_target_organ: &str,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
) -> Result<DrugPkPdResult, String> {
    evaluate_custom_drug_pk_pd_with_fg(
        spec,
        default_target_organ,
        phys,
        pgx,
        bbb_leakiness,
        stroma_penetration_factor,
        GutFirstPassInput::default(),
    )
}

pub fn evaluate_custom_drug_pk_pd_with_fg(
    spec: &CustomDrugSpec,
    default_target_organ: &str,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
    gut_fp: GutFirstPassInput,
) -> Result<DrugPkPdResult, String> {
    evaluate_custom_drug_pk_pd_with_ddi(
        spec,
        default_target_organ,
        phys,
        pgx,
        bbb_leakiness,
        stroma_penetration_factor,
        gut_fp,
        DdiModulation::none(),
    )
}

#[allow(clippy::too_many_arguments)]
pub fn evaluate_custom_drug_pk_pd_with_ddi(
    spec: &CustomDrugSpec,
    default_target_organ: &str,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
    gut_fp: GutFirstPassInput,
    ddi: DdiModulation,
) -> Result<DrugPkPdResult, String> {
    spec.validate()?;
    let target = spec
        .target_organ
        .as_deref()
        .map(str::trim)
        .unwrap_or(default_target_organ);
    // Compute healthy total clearance from custom CL_int & f_renal using Rowland well-stirred model
    let q_h0 = 1450.0_f64;
    let cl_h0 = q_h0 * (spec.fu_p * spec.cl_int_ml_min) / (q_h0 + spec.fu_p * spec.cl_int_ml_min);
    let cl_tot0 = if spec.f_renal >= 0.95 {
        spec.cl_int_ml_min.min(600.0)
    } else {
        (cl_h0 / (1.0 - spec.f_renal).max(0.05)).max(0.1)
    };
    let interval_d = spec
        .dosing_interval_days
        .unwrap_or(if spec.mw_da >= 15_000.0 { 14.0 } else { 1.0 });
    evaluate_pk_core(
        spec.name.clone(),
        true,
        false,
        spec.is_oral_route(),
        spec.mw_da,
        spec.log_p,
        spec.fu_p,
        spec.f_renal,
        cl_tot0,
        spec.cyp_pathway.as_str(),
        spec.pgp_efflux,
        spec.ic50_um,
        spec.dose_mg,
        interval_d,
        spec.kp_uu_bbb_override,
        target,
        phys,
        pgx,
        bbb_leakiness,
        stroma_penetration_factor,
        gut_fp,
        ddi,
    )
}

/// First-principles BBB CNS direct antitumor kill attenuation factor used by `research_oncology.rs`
/// for primary brain tumours (`organ == "brain"`, e.g. `cancer_gbm`) and brain metastatic sites.
///
/// Illustrative CNS potency attenuation factors for brain-target oncology (model assumptions informed
/// qualitatively by Shah & Betts 2013 PMID 23406896 [0.351% brain/plasma tissue distribution] and
/// Gilbert et al. 2014 NEJM PMID 24552317 [RTOG 0825 luminal VEGF-A]):
/// - `bevacizumab`: assumed `1.0` luminal endothelial VEGF-A neutralization without crossing parenchymal BBB.
/// - `pembrolizumab`: assumed `0.65` peripheral/meningeal T-cell priming & trafficking factor.
/// - Parenchymal-target large monoclonal antibodies (`MW >= 15,000 Da`, e.g. `cetuximab`, `trastuzumab`):
///   assumed attenuation `0.06` reflecting tight-junction BBB exclusion.
/// - CNS-penetrant small molecules (`temozolomide`, `osimertinib`): assumed `1.0`.
/// NOTE: These hardcoded potency factors are illustrative assumptions, NOT feedback from the micro-PK curve.
pub fn bbb_cns_potency_factor(drug_id: &str) -> f64 {
    match drug_id {
        "bevacizumab" => 1.0,
        "pembrolizumab" => 0.65,
        _ => {
            let Some(bp) = lookup_drug_biophysics(drug_id) else {
                return 1.0;
            };
            if bp.mw_da >= 15_000.0 {
                0.06
            } else {
                let kp = compute_kp_uu_bbb(bp.mw_da, bp.log_p, bp.pgp_efflux, 0.45, bp.kp_uu_bbb_override);
                if kp >= 0.30 {
                    1.0
                } else {
                    (kp / 0.30).clamp(0.35, 1.0)
                }
            }
        }
    }
}

fn apply_steady_state_superposition(pk: &mut PkInput, tau_s: f64) {
    for term in &mut pk.terms {
        if term.rate_s_inv > 1e-12 {
            let denom = -(-term.rate_s_inv * tau_s).exp_m1();
            term.amp_mg_l /= denom;
        }
    }
}

/// First-principles clinical-unit (`mg/L`, `0-24 h`) microvascular PK time-course coupling
/// `living_body` closed-loop physiology directly into `crate::gen::drugflow::{PkInput, DrugParams}`.
#[allow(clippy::too_many_arguments)]
pub fn compute_micro_pk_profile(
    drug_id: &str,
    dose_scale: f64,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    is_male: bool,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
    custom_drug: Option<&CustomDrugSpec>,
) -> Result<Value, String> {
    compute_micro_pk_profile_with_fg(
        drug_id,
        dose_scale,
        phys,
        pgx,
        is_male,
        bbb_leakiness,
        stroma_penetration_factor,
        custom_drug,
        GutFirstPassInput::default(),
    )
}

#[allow(clippy::too_many_arguments)]
pub fn compute_micro_pk_profile_with_fg(
    drug_id: &str,
    dose_scale: f64,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    is_male: bool,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
    custom_drug: Option<&CustomDrugSpec>,
    gut_fp: GutFirstPassInput,
) -> Result<Value, String> {
    compute_micro_pk_profile_with_ddi(
        drug_id,
        dose_scale,
        phys,
        pgx,
        is_male,
        bbb_leakiness,
        stroma_penetration_factor,
        custom_drug,
        gut_fp,
        &[],
    )
}

#[allow(clippy::too_many_arguments)]
pub fn compute_micro_pk_profile_with_ddi(
    drug_id: &str,
    dose_scale: f64,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    is_male: bool,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
    custom_drug: Option<&CustomDrugSpec>,
    gut_fp: GutFirstPassInput,
    active_drugs: &[(&str, f64)],
) -> Result<Value, String> {
    compute_micro_pk_profile_with_ddi_at(drug_id, dose_scale, phys, pgx, is_male, bbb_leakiness, stroma_penetration_factor, custom_drug, gut_fp, active_drugs, (&[],0.))
}

pub(crate) fn compute_micro_pk_profile_with_ddi_at(
    drug_id: &str,
    dose_scale: f64,
    phys: &ClosedLoopClinicalState,
    pgx: &PharmacogenomicsInput,
    is_male: bool,
    bbb_leakiness: f64,
    stroma_penetration_factor: f64,
    custom_drug: Option<&CustomDrugSpec>,
    gut_fp: GutFirstPassInput,
    active_drugs: &[(&str, f64)],
    clock: (&[crate::living_body::LivingDrugInput], f64),
) -> Result<Value, String> {
    if !(0.0..=10.0).contains(&dose_scale){return Err("dose_scale must be 0..=10".into());}
    let effective_scale=dose_scale;
    let (
        resolved_id,
        is_custom,
        is_prodrug,
        is_oral,
        mw_da,
        log_p,
        fu_0,
        f_renal,
        cl_healthy_ml_min,
        cyp_pathway,
        pgp_efflux,
        base_dose_mg,
        dose_mg,
        interval_d,
        kp_override,
    ) = if let Some(cd) = custom_drug.filter(|c| drug_id == "custom" || c.name == drug_id) {
        cd.validate()?;
        let q_h0 = 1450.0_f64;
        let cl_h0 = q_h0 * (cd.fu_p * cd.cl_int_ml_min) / (q_h0 + cd.fu_p * cd.cl_int_ml_min);
        let cl_tot0 = if cd.f_renal >= 0.95 {
            cd.cl_int_ml_min.min(600.0)
        } else {
            (cl_h0 / (1.0 - cd.f_renal).max(0.05)).max(0.1)
        };
        let iv_d = cd
            .dosing_interval_days
            .unwrap_or(if cd.mw_da >= 15_000.0 { 14.0 } else { 1.0 });
        (
            cd.name.clone(),
            true,
            false,
            cd.is_oral_route(),
            cd.mw_da,
            cd.log_p,
            cd.fu_p,
            cd.f_renal,
            cl_tot0,
            cd.cyp_pathway.as_str(),
            cd.pgp_efflux,
            cd.dose_mg,
            cd.dose_mg * effective_scale,
            iv_d,
            cd.kp_uu_bbb_override,
        )
    } else {
        let bp = lookup_drug_biophysics(drug_id)
            .ok_or_else(|| format!("unknown drug_id '{drug_id}' for micro-PK profile"))?;
        (
            bp.id.to_owned(),
            false,
            bp.is_prodrug,
            bp.is_oral_route(),
            bp.mw_da,
            bp.log_p,
            bp.fu_p,
            bp.f_renal,
            bp.cl_total_healthy_ml_min,
            bp.cyp_pathway,
            bp.pgp_efflux,
            bp.typical_dose_mg,
            bp.typical_dose_mg * effective_scale,
            bp.dosing_interval_days,
            bp.kp_uu_bbb_override,
        )
    };

    let (ddi, active_perps) = if dose_mg > 0.0 && !active_drugs.is_empty() {
        compute_ddi_for_victim_at(&resolved_id, cyp_pathway, pgp_efflux, is_oral, active_drugs,clock)
    } else {
        (DdiModulation::none(), Vec::new())
    };

    let HepaticInput {flow:q_h, reference_flow:q_h0, healthy_cl:cl_healthy_ml_min,
        capacity, reference_capacity:cl_int_0, renal:cl_r0} =
        hepatic_input(&resolved_id,is_custom,phys,pgx,fu_0,cl_healthy_ml_min,f_renal);
    let fu_eff = albumin_unbound(fu_0, phys.albumin_g_dl);
    let cyp_scale = metabolism(&resolved_id, is_custom, cyp_pathway, pgx, ddi)?;
    let cyp_scale_mono = metabolism(&resolved_id, is_custom, cyp_pathway, pgx, DdiModulation::none())?;

    let f_ren = f_renal.clamp(0.0, 1.0);
    let intrinsic = |scale: f64, modulation:DdiModulation| {
        let scale = modulation.intrinsic_scale(&resolved_id,is_custom,scale,pgx);
        capacity * phys.cl_hepatic_scale * scale
    };
    let cl_int_eff = if is_prodrug { cl_int_0 } else { intrinsic(cyp_scale,ddi) };
    let cl_h_eff = if cl_int_eff > 1e-9 {
        q_h * (fu_eff * cl_int_eff) / (q_h + fu_eff * cl_int_eff)
    } else {
        0.0
    };
    let cl_r_eff = cl_r0 * phys.cl_renal_scale * ddi.renal_scale();
    let esterase=if !is_custom && resolved_id=="remifentanil"{cl_healthy_ml_min}else{0.};
    let cl_total_eff = (cl_h_eff + cl_r_eff+esterase).max(1e-4);

    let fh_0 = if is_oral && cl_int_0 > 1e-9 {
        (q_h0 / (q_h0 + fu_0 * cl_int_0)).clamp(0.05, 1.0)
    } else {
        1.0
    };
    let gut_fp=if is_custom{gut_fp}else{pgx.gut_activity(&resolved_id,gut_fp)};
    let eff_gut_fp = ddi.apply_to_gut(gut_fp);
    let fg_ratio = gut_ratio(if is_custom {""} else {&resolved_id},is_oral,cyp_pathway,pgp_efflux,eff_gut_fp,phys.hepatic_blood_flow_ml_min/1450.);
    let fh_eff = if is_prodrug {
        (fh_0 * (cyp_scale * phys.cl_hepatic_scale * fg_ratio).clamp(0.05, 3.0)).clamp(0.01, 3.0)
    } else if is_oral && cl_int_eff > 1e-9 {
        (q_h / (q_h + fu_eff * cl_int_eff)) * fg_ratio
    } else {
        fg_ratio
    };

    // Steady-state exposure ratio helper for leave-one-out marginal DDI alert attribution.
    // Each perpetrator is gated independently on `|marginal_auc_ratio - 1.0| >= DDI_ALERT_MIN_SHIFT` (5%)
    // so trace perpetrators alongside strong perpetrators never piggyback onto another perpetrator's alert,
    // while opposing full-strength perpetrators report both their true marginal ratio and the net ratio.
    let steady_state_ratio_for = |mod_ddi: DdiModulation| -> f64 {
        let cyp_s = metabolism(&resolved_id, is_custom, cyp_pathway, pgx, mod_ddi)
            .expect("phenotype checked by the two preceding calls");
        let g_eff = mod_ddi.apply_to_gut(gut_fp);
        let fg_s = gut_ratio(if is_custom {""} else {&resolved_id},is_oral,cyp_pathway,pgp_efflux,g_eff,phys.hepatic_blood_flow_ml_min/1450.);
        let fg_mono = gut_ratio(if is_custom {""} else {&resolved_id},is_oral,cyp_pathway,pgp_efflux,gut_fp,phys.hepatic_blood_flow_ml_min/1450.);
        if is_prodrug {
            let act_mono = (cyp_scale_mono * phys.cl_hepatic_scale * fg_mono).clamp(0.05, 3.0);
            let act_s = (cyp_s * phys.cl_hepatic_scale * fg_s).clamp(0.05, 3.0);
            (act_s / act_mono.max(1e-6)).clamp(0.05, 10.0)
        } else {
            let cl_int_mono = intrinsic(cyp_scale_mono,DdiModulation::none());
            let cl_h_mono = if cl_int_mono > 1e-9 {
                q_h * (fu_eff * cl_int_mono) / (q_h + fu_eff * cl_int_mono)
            } else {
                0.0
            };
            let cl_tot_mono = (cl_h_mono + cl_r0 * phys.cl_renal_scale).max(1e-4);
            let fh_mono = if is_oral && cl_int_mono > 1e-9 {
                (q_h / (q_h + fu_eff * cl_int_mono)) * fg_mono
            } else {
                fg_mono
            };
            let cl_int_s = intrinsic(cyp_s,mod_ddi);
            let cl_h_s = if cl_int_s > 1e-9 {
                q_h * (fu_eff * cl_int_s) / (q_h + fu_eff * cl_int_s)
            } else {
                0.0
            };
            let cl_tot_s = (cl_h_s + cl_r0 * phys.cl_renal_scale * mod_ddi.renal_scale()).max(1e-4);
            let fh_s = if is_oral && cl_int_s > 1e-9 {
                (q_h / (q_h + fu_eff * cl_int_s)) * fg_s
            } else {
                fg_s
            };
            (cl_tot_mono / cl_tot_s) * (fh_s / fh_mono.max(1e-12))
        }
    };
    let ddi_alerts: Vec<Value> = if !active_perps.is_empty() && dose_mg > 0.0 {
        let net_ratio = steady_state_ratio_for(ddi);
        let mut alerts = Vec::new();
        for p in &active_perps {
            let without_p = compute_ddi_excluding_perpetrator_at(
                &resolved_id,
                cyp_pathway,
                pgp_efflux,
                is_oral,
                active_drugs,
                p.perpetrator,
                clock,
            );
            let marginal_ratio = if without_p.is_neutral() {
                net_ratio
            } else {
                let ratio_without_p = steady_state_ratio_for(without_p).max(1e-6);
                net_ratio / ratio_without_p
            };
            if (marginal_ratio - 1.0).abs() >= DDI_ALERT_MIN_SHIFT {
                alerts.push(format_ddi_alert_with_marginal(
                    p,
                    &resolved_id,
                    net_ratio,
                    marginal_ratio,
                ));
            }
        }
        alerts
    } else {
        Vec::new()
    };

    let vd_l = distribution_l(&resolved_id, is_custom, is_male, mw_da, log_p, fu_0)
        * phys.vd_scale(log_p);

    let cl_healthy_l_s = cl_healthy_ml_min / 60_000.0;
    let cl_patient_l_s = cl_total_eff / 60_000.0;
    let id = if is_custom { "" } else { &resolved_id };
    let route = if is_custom {
        if is_oral { "oral" } else { "iv" }
    } else {
        lookup_drug_biophysics(id).expect("resolved drug").route
    };
    let luminal = route == "luminal";
    let (depot_f, depot_ka) = disposition::depot(id);
    let ka = if is_oral { enteric::ka(id) } else { depot_ka };
    let tau_s = (interval_d.max(0.05)) * 86_400.0;

    // Keep dose scaling outside the exponential basis so very small
    // positive doses retain meaningful ratios. Only oral inputs see gut F.
    let reference = if is_oral {
        enteric::fa(id, pgp_efflux) * enteric::fg(id, cyp_pathway.trim().eq_ignore_ascii_case("CYP3A4"), 1., 1.)
    } else if luminal { 0. } else { depot_f };
    let two = dynamic::supported(id) || id == "diclofenac";
    let availability = |fh: f64| if is_oral { reference * fh } else { reference };
    let input = |fh: f64, cl: f64| {
        let f = availability(fh);
        if two { dynamic::pulse(id, vd_l, base_dose_mg * f, cl * 3600., is_oral) }
        else if ka > 0. { PkInput::oral_1comp(base_dose_mg, f, ka / 3600., vd_l, cl) }
        else { PkInput::iv_bolus_1comp(base_dose_mg * f, vd_l, cl) }
    };
    let mut pk_healthy_unit = input(fh_0, cl_healthy_l_s);
    let mut pk_patient_unit = input(fh_eff, cl_patient_l_s);
    let f = availability(fh_eff);
    let cl_h = cl_patient_l_s * 3600.;
    let ke = cl_h / vd_l;
    let beta = if two { pk_patient_unit.terms[1].rate_s_inv * 3600. } else { ke };
    let terminal = std::f64::consts::LN_2 / beta;
    let observed = if ka > 0. { std::f64::consts::LN_2 / beta.min(ka) } else { terminal };
    let (t_peak, peak) = disposition::peak(&pk_patient_unit, f64::INFINITY);
    let single = (!luminal).then(|| json!({
        "bioavailability": f, "tmax_h": if dose_mg > 0. {t_peak} else {0.}, "cmax_mg_l":peak * effective_scale,
        "auc_inf_mg_h_l": dose_mg * f / cl_h,
        "mixed_reference_mg_l": if two {dose_mg*f/vd_l*(-ke*t_peak).exp()} else {peak*effective_scale},
        "cl_over_f_l_h": cl_h/f, "vd_over_f_l": vd_l/f, "vz_over_f_l":cl_h/(beta*f),
        "disposition_half_h": terminal, "terminal_half_h":observed,
        "basis":match (route, two) {
            ("iv",true) => "iv_central_2comp", ("iv",false) => "iv_post_mixing_1comp",
            ("oral",true) => "oral_parent_2comp", ("oral",false) => "oral_parent_1comp",
            _ => "extravascular_depot_1comp"
        }
    }));
    let early=two.then(||json!({
        "basis":"two_compartment_single_administration",
        "c0_mg_l":pk_patient_unit.plasma_conc_at(0.)*effective_scale,
        "c5min_mg_l":pk_patient_unit.plasma_conc_at(300.)*effective_scale,
        "auc_inf_mg_h_l":pk_patient_unit.auc_inf_mg_s_l()*effective_scale/3600.,
        "terminal_half_h":std::f64::consts::LN_2/pk_patient_unit.terms[1].rate_s_inv/3600.
    }));
    apply_steady_state_superposition(&mut pk_healthy_unit, tau_s);
    apply_steady_state_superposition(&mut pk_patient_unit, tau_s);

    // Construct real `crate::gen::drugflow::DrugParams` for liver sinusoid & kidney tubule
    let liv_vol_ml = if is_male { 1714.0 } else { 1333.0 };
    let kid_ctx_vol_ml = if is_male { 210.0 } else { 185.0 };
    let ps_liv_v = if mw_da >= 15_000.0 { 0.002 } else { 1.5 };
    let ps_kid_v = if mw_da >= 15_000.0 { 0.001 } else { 1.2 };
    let clint_liv_v = (cl_int_eff / 60.0) / liv_vol_ml;
    let clint_kid_v = ((cl_r_eff / fu_eff.max(1e-4)) / 60.0) / kid_ctx_vol_ml;
    // Unbound tissue partitioning: tissue binding is albumin-independent so Kp scales with fu_eff / fu_0 (Verbeeck 2008)
    let fu_ratio = (fu_eff / fu_0.max(1e-4)).clamp(0.5, 5.0);
    let kp_liv_0 = if mw_da >= 15_000.0 { 0.15 } else { (1.0 + 0.6 * log_p.max(0.0)).clamp(0.6, 4.0) };
    let kp_kid_0 = if mw_da >= 15_000.0 { 0.12 } else { (1.0 + 0.8 * f_ren).clamp(0.6, 2.5) };

    let liver_params = DrugParams {
        fu_p: fu_eff,
        r_b: 1.0,
        rbc_fast_equilibration: mw_da < 15_000.0,
        kp: kp_liv_0 * fu_ratio,
        ps_per_vol: ps_liv_v,
        clint_per_vol: clint_liv_v,
        tissue_diffusivity: if mw_da >= 15_000.0 { 1.5e-11 } else { 2.0e-10 },
        filtration_fraction: 0.0,
        glomerular_filtration_active: false,
        cortex_flow_fraction: 1.0,
        transient_wall_loading: true,
        pk_input: pk_patient_unit.clone(),
    };
    let kidney_params = DrugParams {
        fu_p: fu_eff,
        r_b: 1.0,
        rbc_fast_equilibration: false,
        kp: kp_kid_0 * fu_ratio,
        ps_per_vol: ps_kid_v,
        clint_per_vol: clint_kid_v,
        tissue_diffusivity: if mw_da >= 15_000.0 { 1.5e-11 } else { 2.0e-10 },
        filtration_fraction: (phys.gfr_ml_min / 600.0).clamp(0.03, 0.25),
        glomerular_filtration_active: f_ren > 0.10 && mw_da < 15_000.0,
        cortex_flow_fraction: 0.90,
        transient_wall_loading: true,
        pk_input: pk_patient_unit.clone(),
    };

    let kp_uu_bbb = compute_kp_uu_bbb(mw_da, log_p, pgp_efflux, bbb_leakiness, kp_override);
    let pen = stroma_penetration_factor.clamp(0.25, 1.0);

    let t_hours: [f64; 15] = [
        0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0, 24.0,
    ];
    let mut plasma_mg_l = Vec::with_capacity(t_hours.len());
    let mut unbound_plasma_mg_l = Vec::with_capacity(t_hours.len());
    let mut liver_sinusoid_mg_l = Vec::with_capacity(t_hours.len());
    let mut kidney_tubule_mg_l = Vec::with_capacity(t_hours.len());
    let mut brain_unbound_mg_l = Vec::with_capacity(t_hours.len());

    let k_in_liv = liver_params.k_in();
    let k_tot_liv = liver_params.k_tot();
    let k_in_kid = kidney_params.k_in();
    let k_tot_kid = kidney_params.k_tot();
    // Solve Ct(tau)=Ct(0) even for long intervals. This makes the
    // integrated tissue source and sink close over each complete cycle.
    let is_short_interval = tau_s < 86_400.;
    let initial = |kin: f64, kout: f64| {
        kin * pk_patient_unit.convolve_exp(kout, tau_s) / (-(-kout * tau_s).exp_m1())
    };
    let c0_liv_u = initial(k_in_liv, k_tot_liv);
    let c0_kid_u = initial(k_in_kid, k_tot_kid);

    for &th in &t_hours {
        let ts = th * 3600.0;
        let t = if is_short_interval { ts % tau_s } else { ts };
        let cp = pk_patient_unit.plasma_conc_at(t) * effective_scale;
        let cup = cp * fu_eff;
        let tissue = |c0: f64, kin: f64, kout: f64| {
            (c0 * (-kout * t).exp() + kin * pk_patient_unit.convolve_exp(kout,t)) * effective_scale
        };
        let c_liv = tissue(c0_liv_u, k_in_liv, k_tot_liv);
        let c_kid = tissue(c0_kid_u, k_in_kid, k_tot_kid);
        let c_brain_u = cup * kp_uu_bbb * pen;

        plasma_mg_l.push(round4(cp));
        unbound_plasma_mg_l.push(round4(cup));
        liver_sinusoid_mg_l.push(round4(c_liv));
        kidney_tubule_mg_l.push(round4(c_kid));
        brain_unbound_mg_l.push(round4(c_brain_u));
    }

    // The 15 time samples are display points only, never quadrature nodes.
    let patient = disposition::Window::new(&pk_patient_unit, tau_s);
    let healthy = disposition::Window::new(&pk_healthy_unit, tau_s);
    let auc_0_24 = patient.auc * effective_scale;
    let unbound_auc_0_24 = auc_0_24 * fu_eff;
    let healthy_auc_0_24 = healthy.auc * effective_scale;
    let healthy_unbound_auc_0_24 = healthy_auc_0_24 * fu_0;
    let auc_ratio = if dose_mg > 0. && healthy.auc > 0. { patient.auc / healthy.auc } else { 0. };
    let unbound_auc_ratio = auc_ratio * fu_eff / fu_0;
    let cmax_mg_l = patient.cmax * effective_scale;
    let liver_sinusoid_auc_0_24 = patient.tissue_auc(&pk_patient_unit,k_in_liv,k_tot_liv,c0_liv_u) * effective_scale;
    let kidney_tubule_auc_0_24 = patient.tissue_auc(&pk_patient_unit,k_in_kid,k_tot_kid,c0_kid_u) * effective_scale;
    let brain_unbound_auc_0_24 = unbound_auc_0_24 * kp_uu_bbb * pen;
    // The legacy IV probe interface promises a mixed Vss/CL half-time.
    // Disposition beta and absorption-limited terminal times are separate.
    let t_half_h = if is_iv_probe(id) { std::f64::consts::LN_2/ke } else { terminal };

    let mut profile=json!({
        "drug_id": resolved_id,
        "single_administration": single,
        "is_custom": is_custom,
        "dose_mg": round3(dose_mg),
        "dosing_interval_days": round3(interval_d),
        "vd_l": round3(if luminal {0.} else {vd_l}),
        "hepatic_cl_plasma_ml_min": cl_h_eff,
        "renal_cl_plasma_ml_min": cl_r_eff,
        "effective_intrinsic_ml_min": cl_int_eff,
        "hepatic_extraction": cl_h_eff/q_h,
        "fu_healthy": round4(fu_0),
        "fu_effective": round4(fu_eff),
        "kp_uu_bbb": round4(kp_uu_bbb),
        "t_hours": t_hours,
        "plasma_mg_l": plasma_mg_l,
        "unbound_plasma_mg_l": unbound_plasma_mg_l,
        "liver_sinusoid_mg_l": liver_sinusoid_mg_l,
        "kidney_tubule_mg_l": kidney_tubule_mg_l,
        "brain_unbound_mg_l": brain_unbound_mg_l,
        "cmax_mg_l": round4(cmax_mg_l),
        "t_half_h": round3(if luminal {0.} else {t_half_h}),
        "auc_0_24_mg_h_l": round4(auc_0_24),
        "unbound_auc_0_24_mg_h_l": round4(unbound_auc_0_24),
        "liver_sinusoid_auc_0_24_mg_h_l": round4(liver_sinusoid_auc_0_24),
        "kidney_tubule_auc_0_24_mg_h_l": round4(kidney_tubule_auc_0_24),
        "brain_unbound_auc_0_24_mg_h_l": round4(brain_unbound_auc_0_24),
        "healthy_baseline_auc_0_24_mg_h_l": round4(healthy_auc_0_24),
        "healthy_baseline_unbound_auc_0_24_mg_h_l": round4(healthy_unbound_auc_0_24),
        "auc_ratio_vs_healthy": round3(auc_ratio),
        "unbound_auc_ratio_vs_healthy": round3(unbound_auc_ratio),
        "integrated_24h_auc_ratio_vs_healthy": round3(auc_ratio),
        "integrated_24h_unbound_auc_ratio_vs_healthy": round3(unbound_auc_ratio),
        "ddi_alerts": ddi_alerts,
        "drugflow_coupling": {
            "liver_k_in_s_inv": round4(k_in_liv),
            "liver_k_tot_s_inv": round4(k_tot_liv),
            "kidney_filtration_fraction": round4(kidney_params.filtration_fraction),
            "kidney_k_in_s_inv": round4(k_in_kid),
            "kidney_k_tot_s_inv": round4(k_tot_kid),
        },
        "pmids": PK_BARRIER_PMIDS,
        "role": "illustrative_closed_loop_micro_pk_profile",
    });
    profile["half_life_basis"] = json!(if luminal {"not_systemic"} else if is_iv_probe(id) {"mixed_vss_over_cl"} else {"disposition_terminal"});
    profile["administration_route"] = json!(route);
    profile["ka_per_h"] = json!(ka);
    profile["systemic_availability"] = json!(f);
    profile["tmax_h"] = json!(if dose_mg > 0. {patient.tmax} else {0.});
    profile["disposition_half_h"] = json!((!luminal).then_some(terminal));
    profile["terminal_half_h"] = json!((!luminal).then_some(observed));
    profile["first_pass"]=json!({"fa_fg_ref":if is_oral {reference} else {1.},"primary_fm":if is_custom {1.} else {enteric::fm(id)},"fh":if is_oral {1.-cl_h_eff/q_h} else {1.},
            "rb":q_h0/1450.,"cyp3a_liver":ddi.cyp3a4_mult,"cyp3a_gut":ddi.gut_cyp3a4_mult,
            "fg":if is_oral {enteric::fg(id,cyp_pathway.trim().eq_ignore_ascii_case("CYP3A4"),eff_gut_fp.gut_cyp3a4_scale,phys.hepatic_blood_flow_ml_min/1450.)} else {1.}});
    if id == "digoxin" {
        profile["first_pass"]["fa"] = json!(1. / (1. + (1. / 0.72 - 1.) * eff_gut_fp.gut_pgp_scale));
        profile["first_pass"]["pgp"] = json!({"enterocyte":ddi.gut_pgp_mult,
            "tubular":ddi.renal_pgp_mult,"canalicular":ddi.biliary_pgp_mult});
    }
    profile["route"] = json!(match (route, two) {
        ("luminal", _) => "luminal_nonabsorbed",
        ("sc", _) => "sc_depot_1comp_steady_state",
        ("inhaled", _) => "inhaled_depot_1comp_steady_state",
        ("oral", true) => "oral_2comp_steady_state",
        ("oral", false) => "oral_1comp_steady_state",
        (_, true) => "iv_bolus_2comp_steady_state",
        (_, false) => "iv_bolus_1comp_steady_state",
    });
    profile["early_distribution"]=json!(early);
    profile["esterase_cl_plasma_ml_min"]=json!(esterase);
    Ok(profile)
}

// Opt-in substrate challenges. Phenotypes are supplied, never inferred from
// aliases or clinical outcomes. Coefficients are synthetic, not CPIC dose rules.
#[derive(Debug, Clone, Copy, Deserialize, serde::Serialize)]
pub enum TacDiplotype {
    #[serde(rename = "*1/*1")]
    Two,
    #[serde(rename = "*1/*3", alias = "*3/*1")]
    One,
    #[serde(rename = "*3/*3")]
    Zero,
}

#[derive(Debug, Clone, Copy, Deserialize, serde::Serialize)]
pub enum EfavirenzPhenotype {
    NM,
    IM,
    PM,
}

#[derive(Debug, Clone, Copy, Deserialize, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Acetylator {
    Rapid,
    Intermediate,
    Slow,
}

#[derive(Debug, Clone, Copy, Deserialize, serde::Serialize)]
#[serde(tag = "drug", rename_all = "snake_case", deny_unknown_fields)]
pub enum ClearanceProbe {
    Tacrolimus { cyp3a5: TacDiplotype },
    Efavirenz {
        cyp2b6: EfavirenzPhenotype,
        #[serde(default)]
        disable_induction: bool,
    },
    Hydralazine { nat2: Acetylator },
    Isoniazid { nat2: Acetylator },
}

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ExtendedPkInput {
    #[serde(default = "crate::living_body::challenge_default")]
    pub active: bool,
    pub probe: Option<ClearanceProbe>,
    pub dose_mg: f64,
    pub interval_min: u32,
    pub start_min: u32,
    pub intravenous: bool,
}

impl ExtendedPkInput {
    pub fn validate(&self, days: f64) -> Result<(), String> {
        if self.active && (self.probe.is_none() || !self.dose_mg.is_finite()
            || !(0.0..=2000.0).contains(&self.dose_mg)
            || !(60..=10080).contains(&self.interval_min)
            || self.start_min > 129600 || days > 90.0) {
            return Err("extended_pk requires a typed probe, 0..2000 mg, interval 60..10080 min and a window within 90 days".into());
        }
        Ok(())
    }
}

// Each probe has one target, a parallel residual route and renal removal.
// CLint and Q in L/h, V in L relative to whole blood. Fg is handled once.
struct ProbeRates {
    target: f64,
    parallel: f64,
    renal: f64,
    fu: f64,
    vd: f64,
    fg: f64,
    blood_plasma: f64,
    enzyme: &'static str,
    metabolite: &'static str,
    parallel_owner: &'static str,
    cpic: &'static str,
    induction: bool,
}

impl ClearanceProbe {
    fn rates(self, host: &ClosedLoopClinicalState, cyp3a4: f64, gut3a4: f64) -> ProbeRates {
        match self {
            Self::Tacrolimus { cyp3a5 } => {
                let copies = match cyp3a5 {
                    TacDiplotype::Two => 2.0,
                    TacDiplotype::One => 1.0,
                    TacDiplotype::Zero => 0.0,
                };
                // Explicit RBC/plasma partition rather than equating blood and plasma.
                let bp = 1.0 + host.hct_fraction * (25.0 - 1.0);
                ProbeRates {
                    target: 900.0 * copies, parallel: 1800.0 * cyp3a4, renal: 0.04,
                    fu: 0.025 / bp, vd: 110.0, blood_plasma: bp,
                    fg: 1.0 / (1.0 + 0.8 * gut3a4 + 0.25 * copies),
                    enzyme: "CYP3A5", parallel_owner: "CYP3A4",
                    metabolite: "tacrolimus_oxidation_products", cpic: "A", induction: false,
                }
            }
            Self::Efavirenz { cyp2b6, disable_induction } => {
                let fraction = match cyp2b6 {
                    EfavirenzPhenotype::NM => 1.0,
                    EfavirenzPhenotype::IM => 0.55,
                    EfavirenzPhenotype::PM => 0.15,
                };
                ProbeRates {
                    target: 1400.0 * fraction, parallel: 220.0, renal: 0.06,
                    fu: 0.005, vd: 300.0, blood_plasma: 1.0, fg: 1.0,
                    enzyme: "CYP2B6", parallel_owner: "residual_including_CYP2A6",
                    metabolite: "8_hydroxy_efavirenz", cpic: "A", induction: !disable_induction,
                }
            }
            Self::Hydralazine { nat2 } | Self::Isoniazid { nat2 } => {
                // Separate substrate turnover. No microsomal CYP switch here.
                let hyd = matches!(self, Self::Hydralazine { .. });
                let (hyd_capacity, inh_capacity) = match nat2 {
                    Acetylator::Rapid => (220.0, 28.0),
                    Acetylator::Intermediate => (125.0, 16.0),
                    Acetylator::Slow => (42.0, 5.0),
                };
                ProbeRates {
                    target: if hyd { hyd_capacity } else { inh_capacity },
                    parallel: if hyd { 12.0 } else { 2.0 },
                    renal: if hyd { 3.0 } else { 5.0 },
                    fu: if hyd { 0.15 } else { 0.9 },
                    vd: if hyd { 110.0 } else { 45.0 },
                    blood_plasma: 1.0, fg: 1.0, enzyme: "cytosolic_NAT2",
                    parallel_owner: "non_acetylation",
                    metabolite: if hyd { "hydralazine_acetyl_products" } else { "acetyl_isoniazid" },
                    cpic: if hyd { "A" } else { "C" }, induction: false,
                }
            }
        }
    }
}

/// Independent labelled tracer challenge in the evaluated host context.
/// Left-limit observation: sample immediately BEFORE any dose due at end.
/// All stocks and sinks in mg of parent equivalents, with no product MW mixing.
pub fn evaluate_extended_pk(
    input: &ExtendedPkInput, days: f64, host: &ClosedLoopClinicalState,
    cyp3a4: f64, gut3a4: f64,
) -> Result<Value, String> {
    input.validate(days)?;
    let probe = input.probe.ok_or("missing PK challenge")?;
    let r = probe.rates(host, cyp3a4, gut3a4);
    let q = host.hepatic_blood_flow_ml_min * 0.06;
    if !q.is_finite() || q <= 0.0 {
        return Err("extended_pk requires positive hepatic blood flow".into());
    }
    let renal = r.renal * host.cl_renal_scale;
    let fg = if input.intravenous { 1.0 } else { r.fg };
    let mut induction = 1.0;
    let clearance = |fold: f64| r.hepatic(host, fold);
    let mut parent = 0.0;
    let mut product = 0.0;
    let mut product_out = 0.0;
    let mut parallel_out = 0.0;
    let mut gut_out = 0.0;
    let mut renal_out = 0.0;
    let mut auc = 0.0;
    let mut interval_auc = 0.0;
    let mut count = 0u32;
    let start = f64::from(input.start_min);
    let interval = f64::from(input.interval_min);
    let end = days * 1440.0;
    let mut t = start;
    let mut next = start;
    // Dose boundaries are integer minutes. Tick origin is the first dose.
    while t < end {
        let (clh, share) = clearance(induction);
        if t == next {
            let portal = input.dose_mg * fg;
            let extracted = if input.intravenous { 0.0 } else { portal * clh / q };
            gut_out += input.dose_mg - portal;
            product += extracted * share;
            parallel_out += extracted * (1.0 - share);
            parent += portal - extracted;
            next += interval;
            count += 1;
            interval_auc = 0.0;
        }
        let stop = (t + 10.0).min(next).min(end);
        let dt = (stop - t) / 60.0;
        let cl = clh + renal;
        // Exact integrated AUC at frozen within-tick rates, in mg h/L.
        let dose_auc = parent * -(-cl * dt / r.vd).exp_m1() / cl;
        let plasma_auc = dose_auc / r.blood_plasma;
        auc += plasma_auc;
        interval_auc += plasma_auc;
        parent -= cl * dose_auc;
        renal_out += renal * dose_auc;
        product += clh * dose_auc * share;
        parallel_out += clh * dose_auc * (1.0 - share);
        let eliminated = product * -(-0.10 * host.cl_renal_scale * dt).exp_m1();
        product -= eliminated;
        product_out += eliminated;
        if r.induction {
            let concentration = plasma_auc / dt;
            let target = 1.0 + concentration / (2.0 + concentration);
            induction += (target - induction) * -(-dt / 72.0).exp_m1();
        }
        t = stop;
    }
    let (clh, _) = clearance(induction);
    let given = f64::from(count) * input.dose_mg;
    let residual = (given - (parent + product + product_out + parallel_out + gut_out + renal_out)).abs()
        / given.max(1.0);
    if !residual.is_finite() || residual >= 1e-9 {
        return Err("extended_pk parent-equivalent imbalance".into());
    }
    let blood = 1000.0 * parent / r.vd;
    let predose = count > 0 && next == end;
    Ok(json!({
        "fixed_host_sha256":crate::sha256::sha256_hex(format!("{q}/{}/{}/{}/{}/{fg}",
            host.hct_fraction,host.cl_renal_scale,host.cl_hepatic_scale,r.parallel).as_bytes()),
        "role":"experimental_tracer_v1", "probe":probe, "cpic_level":r.cpic,
        "scope":"Illustrative fixed-host probe. CPIC context only. No dose or outcome recommendation.",
        "target_owner":r.enzyme, "parallel_owner":r.parallel_owner,
        "target_clint_l_h":r.target * induction, "parallel_clint_l_h":r.parallel,
        "hepatic_clearance_l_h":clh, "renal_clearance_l_h":renal, "hepatic_flow_l_h":q,
        "hepatic_availability":if input.intravenous {1.0} else {1.0 - clh/q},
        "gut_availability":fg, "autoinduction_fold":induction,
        "hct_fraction":host.hct_fraction, "blood_plasma_ratio":r.blood_plasma,
        "sample_min":end, "dose_count":count, "predose":predose,
        "whole_blood_c0_ng_ml":(predose && matches!(probe, ClearanceProbe::Tacrolimus{..})).then_some(blood),
        "plasma_ng_ml":blood/r.blood_plasma, "plasma_auc_ug_h_ml":auc,
        "last_interval_auc_ug_h_ml":predose.then_some(interval_auc),
        "product":r.metabolite, "parent_equivalent_mg":{
            "given":given, "parent":parent, "product":product, "product_out":product_out,
            "parallel_out":parallel_out, "gut_out":gut_out, "renal_out":renal_out,
        },
        "relative_error":residual
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_volume_iron_oxygen_keeps_dissolved_and_bound_terms_separate() {
        for (male, normal) in [(false, 13.5), (true, 15.)] {
            for pressure in [0., 15., 26.8, 95., 500.] {
                assert!(iron_reference_oxygen(male, pressure, normal).is_none());
                let (empty, matched) = iron_reference_oxygen(male, pressure, 0.).unwrap();
                let (half, same) = iron_reference_oxygen(male, pressure, normal / 2.).unwrap();
                assert!((empty - 0.003 * pressure).abs() < 1e-12);
                assert_eq!(matched, same);
                assert!((2. * (half - empty) - (matched - empty)).abs() < 1e-12);
                if pressure > 0. {
                    assert!(empty < half && half < matched);
                }
            }
        }
        let (at_p50, _) = iron_reference_oxygen(false, 26.8, 8.).unwrap();
        assert!((at_p50 - (1.34 * 4. + 0.003 * 26.8)).abs() < 1e-12);
    }

    #[test]
    fn fixed_volume_iron_oxygen_rejects_invalid_inputs() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.] {
            assert!(iron_reference_oxygen(false, bad, 8.).is_none());
            assert!(iron_reference_oxygen(true, 95., bad).is_none());
        }
    }

    #[test]
    fn insufficient_supply_is_a_bound_and_missing_is_not_zero() {
        assert_eq!(oxygen_supply_gap(12., Some(5.), Some(700.)), Some((600., 100.)));
        assert_eq!(oxygen_supply_gap(12., Some(5.), Some(600.)), None);
        assert_eq!(oxygen_supply_gap(12., Some(0.), Some(1.)), Some((0., 1.)));
        assert_eq!(oxygen_supply_gap(12., None, Some(1.)), None);
        assert_eq!(oxygen_supply_gap(12., Some(5.), None), None);
        assert_eq!(oxygen_supply_gap(f64::NAN, Some(5.), Some(1.)), None);
        assert_eq!(oxygen_supply_gap(12., Some(-1.), Some(1.)), None);
    }

    #[test]
    fn healthy_closed_loop_physiology_uses_real_severinghaus_curve() {
        let m = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        assert_eq!(m.dlco_ml_min_mmhg, 28.0);
        assert_eq!(m.pao2_mmhg, 95.0);
        assert!((m.sao2_pct - 100.0 * hill_so2(95.0)).abs() < 1e-9);
        assert_eq!(m.epo_mu_ml, 10.0);
        assert_eq!(m.hct_fraction, 0.44);
        assert_eq!(m.gfr_ml_min, 105.0);
        assert_eq!(m.albumin_g_dl, 4.3);

        // Severe emphysema drops DLCO & PaO2, raises EPO & secondary Hct/viscosity
        let copd = ClosedLoopClinicalState::evaluate(true, 0.45, 0.35, 58.0, 0.0, 105.0, 1.0, 1.0);
        assert!(copd.dlco_ml_min_mmhg < 13.0);
        assert!(copd.pao2_mmhg < 75.0);
        assert!(copd.sao2_pct < m.sao2_pct - 3.0);
        assert!(copd.epo_mu_ml > 25.0);
        assert!(copd.hct_fraction > 0.49);
        assert!(copd.blood_viscosity_mpa_s > m.blood_viscosity_mpa_s + 0.5);
    }

    #[test]
    fn emergent_bbb_exclusion_cetuximab_fails_in_gbm_while_temozolomide_penetrates() {
        let phys = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();
        let cet_gbm = evaluate_catalog_drug_pk_pd("cetuximab", 1.0, "brain", &phys, &pgx, 0.45, 0.90)
            .unwrap()
            .unwrap();
        let cet_crc = evaluate_catalog_drug_pk_pd("cetuximab", 1.0, "colon", &phys, &pgx, 0.0, 0.90)
            .unwrap()
            .unwrap();
        let tmz = evaluate_catalog_drug_pk_pd("temozolomide", 1.0, "brain", &phys, &pgx, 0.45, 0.90)
            .unwrap()
            .unwrap();
        assert!(cet_gbm.bbb_excluded, "150 kDa cetuximab must be BBB-excluded in GBM");
        assert!(cet_gbm.target_occupancy_pct < 5.0, "cetuximab occupancy in brain must be <5%, got {}", cet_gbm.target_occupancy_pct);
        assert!(!cet_crc.bbb_excluded && cet_crc.target_occupancy_pct > 50.0, "cetuximab must engage peripheral CRC ({}%)", cet_crc.target_occupancy_pct);
        assert!(!tmz.bbb_excluded, "194 Da temozolomide must penetrate BBB");
        assert!(tmz.target_occupancy_pct > 55.0, "temozolomide occupancy in GBM must be >55%, got {}", tmz.target_occupancy_pct);
    }

    #[test]
    fn hepatic_parent_binding_separates_total_and_free_exposure() {
        // Same synthetic parent, with and without hepatic first pass.
        let pgx = PharmacogenomicsInput::default();
        for male in [false, true] {
            let reference = ClosedLoopClinicalState::evaluate(male, 1., 0., 60., 0., 105., 1., 1.);
            for route in ["oral", "iv"] {
                let spec: CustomDrugSpec = serde_json::from_value(serde_json::json!({
                    "name": "binding_control", "route": route, "mw_da": 300., "log_p": 2.,
                    "fu_p": 0.1, "f_renal": 0., "cl_int_ml_min": 5000.,
                    "ic50_um": 1., "dose_mg": 1.
                })).unwrap();
                let run = |albumin, gfr| {
                    let mut host = reference;
                    host.albumin_g_dl = albumin;
                    host.gfr_ml_min = gfr;
                    host.cl_renal_scale = gfr / 105.;
                    evaluate_custom_drug_pk_pd(&spec, "liver", &host, &pgx, 0., 1.).unwrap()
                };
                let x = spec.fu_p * spec.cl_int_ml_min;
                let extraction = x / (reference.hepatic_blood_flow_ml_min + x);
                for ratio in [0.9, 1., 1.1] {
                    let albumin = reference.albumin_g_dl * ratio;
                    let a = run(albumin, 105.);
                    let b = run(albumin, 25.);
                    assert_eq!(a.total_auc_fold, b.total_auc_fold);
                    assert_eq!(a.unbound_auc_fold, b.unbound_auc_fold);

                    // Oral Fh/CLh = 1/(fu CLint). IV 1/CLh adds 1/Q.
                    let inverse_fu_ratio = spec.fu_p + (1. - spec.fu_p) * ratio;
                    let total = if route == "oral" {
                        inverse_fu_ratio
                    } else {
                        extraction + (1. - extraction) * inverse_fu_ratio
                    };
                    assert!((a.total_auc_fold - total).abs() < 1e-12);
                    assert!((a.unbound_auc_fold - total / inverse_fu_ratio).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn ckd_renal_vs_hepatic_specificity_negative_control() {
        let ckd = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 25.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();
        let met = evaluate_catalog_drug_pk_pd("metformin", 1.0, "liver", &ckd, &pgx, 0.0, 1.0).unwrap().unwrap();
        let lis = evaluate_catalog_drug_pk_pd("lisinopril", 1.0, "kidney", &ckd, &pgx, 0.0, 1.0).unwrap().unwrap();
        let atv = evaluate_catalog_drug_pk_pd("atorvastatin", 1.0, "liver", &ckd, &pgx, 0.0, 1.0).unwrap().unwrap();
        assert!(met.unbound_auc_fold > 2.5 && met.renal_toxicity_flag);
        assert!(lis.unbound_auc_fold > 2.5 && lis.renal_toxicity_flag);
        assert!((atv.unbound_auc_fold - 1.0).abs() < 0.05 && !atv.renal_toxicity_flag);
    }

    #[test]
    fn cirrhosis_spikes_hepatically_cleared_drugs_and_shifts_albumin_fu() {
        let cirrh = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.80, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();
        assert!(cirrh.albumin_g_dl < 3.0);
        assert!(cirrh.cl_hepatic_scale < 0.45);
        let sor = evaluate_catalog_drug_pk_pd("sorafenib", 1.0, "liver", &cirrh, &pgx, 0.0, 1.0).unwrap().unwrap();
        let osi = evaluate_catalog_drug_pk_pd("osimertinib", 1.0, "lungs", &cirrh, &pgx, 0.0, 1.0).unwrap().unwrap();
        assert!(sor.fu_effective > sor.fu_healthy * 1.3);
        assert!(sor.unbound_auc_fold > 2.0 && sor.hepatic_toxicity_flag);
        assert!(osi.unbound_auc_fold > 2.0 && osi.hepatic_toxicity_flag);
    }

    #[test]
    fn metoprolol128_resolves_catalytic_activity_before_inhibition() {
        for (ph, pair, activity) in [
            ("PM", "*4/*4", 0.), ("IM", "*10/*10", 0.0891),
            ("IM", "*41/*41", 0.25), ("IM", "*1/*4", 0.5),
            ("EM", "*10/*1", 0.54455), ("EM", "*1/*1", 1.),
        ] {
            let mut pg = PharmacogenomicsInput {
                cyp2d6: ph.into(), cyp2d6_diplotype: Some(pair.into()), ..Default::default()
            };
            assert!((pg.metoprolol_scale().unwrap() - activity).abs() < 1e-12);
            let mut ddi = DdiModulation::none();
            for left in [0., 0.1, 1.] {
                ddi.cyp2d6_mult = left;
                let scale = metabolism("metoprolol", false, "CYP2D6", &pg, ddi).unwrap();
                assert!((scale - (0.20 + 0.80 * activity * left)).abs() < 1e-12);
                let other = metabolism("carvedilol", false, "CYP2D6", &pg, ddi).unwrap();
                assert_eq!(other, pathway_2d6(pg.cyp2d6_scale().unwrap() * left));
            }
            pg.cyp2d6 = if ph == "IM" { "EM" } else { "IM" }.into();
            assert!(pg.metoprolol_scale().is_err());
        }
    }

    #[test]
    fn metoprolol128_no_reverse_inhibition_with_matched_host() {
        let (reverse, alerts) = compute_ddi_for_victim("paroxetine", "CYP2D6", false, true,
            &[("paroxetine", 1.), ("metoprolol", 1.)]);
        assert!(alerts.is_empty());
        for male in [false, true] {
            let mut host = ClosedLoopClinicalState::evaluate(male, 1., 0., 60., 0., 105., 1., 1.);
            host.albumin_g_dl = 4.15;
            for ph in ["PM", "IM", "EM", "UM"] {
                let pg = PharmacogenomicsInput { cyp2d6: ph.into(), ..Default::default() };
                let run = |host: &ClosedLoopClinicalState, ddi| {
                    evaluate_catalog_drug_pk_pd_with_ddi("paroxetine", 1., "liver", host, &pg,
                        0., 1., GutFirstPassInput::default(), ddi).unwrap().unwrap()
                };
                let alone = run(&host, DdiModulation::none());
                assert_eq!(alone.to_json(), run(&host, reverse).to_json());
                let mut reduced = host;
                reduced.cl_renal_scale *= 0.5;
                let delta = alone.cl_patient_ml_min - run(&reduced, reverse).cl_patient_ml_min;
                assert!((delta - 0.5 * 500. * 0.02 * alone.fu_effective / 0.05).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn cyp2d6_pm_vs_um_and_custom_byo_drug_bbb_contrast() {
        let phys = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pm = PharmacogenomicsInput {
            cyp2d6: "PM".into(),
            ..PharmacogenomicsInput::default()
        };
        let um = PharmacogenomicsInput {
            cyp2d6: "UM".into(),
            ..PharmacogenomicsInput::default()
        };
        let m_pm = evaluate_catalog_drug_pk_pd("metoprolol", 1.0, "heart", &phys, &pm, 0.0, 1.0).unwrap().unwrap();
        let m_um = evaluate_catalog_drug_pk_pd("metoprolol", 1.0, "heart", &phys, &um, 0.0, 1.0).unwrap().unwrap();
        assert!(m_pm.unbound_auc_fold > m_um.unbound_auc_fold * 2.5);

        let small = CustomDrugSpec {
            name: "byo_small_cns".into(),
            mw_da: 320.0,
            log_p: 2.5,
            fu_p: 0.15,
            f_renal: 0.10,
            cl_int_ml_min: 1800.0,
            cyp_pathway: "CYP3A4".into(),
            ic50_um: 0.05,
            dose_mg: 100.0,
            dosing_interval_days: None,
            pgp_efflux: false,
            kp_uu_bbb_override: None,
            target_organ: Some("brain".into()),
            route: None,
            targets: BTreeMap::new(),
        };
        let mab = CustomDrugSpec {
            name: "byo_biologic_mab".into(),
            mw_da: 145_000.0,
            log_p: -3.0,
            fu_p: 0.95,
            f_renal: 0.0,
            cl_int_ml_min: 1.0,
            cyp_pathway: "none".into(),
            ic50_um: 0.05,
            dose_mg: 300.0,
            dosing_interval_days: None,
            pgp_efflux: false,
            kp_uu_bbb_override: None,
            target_organ: Some("brain".into()),
            route: None,
            targets: BTreeMap::new(),
        };
        let r_sm = evaluate_custom_drug_pk_pd(&small, "brain", &phys, &PharmacogenomicsInput::default(), 0.2, 1.0).unwrap();
        let r_mb = evaluate_custom_drug_pk_pd(&mab, "brain", &phys, &PharmacogenomicsInput::default(), 0.2, 1.0).unwrap();
        assert!(!r_sm.bbb_excluded && r_sm.target_occupancy_pct>r_mb.target_occupancy_pct);
        let expected=100.*r_sm.cu_tissue_um/(0.05+r_sm.cu_tissue_um);
        assert!((expected-r_sm.target_occupancy_pct).abs()<1e-12);
        let iv=CustomDrugSpec{route:Some("iv".into()),..small.clone()};
        let iv_pk=evaluate_custom_drug_pk_pd(&iv,"brain",&phys,&Default::default(),0.2,1.).unwrap();
        let first_pass=1450./(1450.+0.15*1800.)*enteric::fg("",true,1.,1.);
        assert!((r_sm.cu_plasma_um/iv_pk.cu_plasma_um-first_pass).abs()<1e-12);
        assert!(r_mb.bbb_excluded && r_mb.target_occupancy_pct < 10.0);
    }

    #[test]
    fn micro_pk_profile_ckd_metformin_vs_atorvastatin_negative_control() {
        let ckd = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 30.0, 1.0, 1.0);
        let healthy = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();
        let met_ckd = compute_micro_pk_profile("metformin", 1.0, &ckd, &pgx, true, 0.0, 1.0, None).unwrap();
        let met_h = compute_micro_pk_profile("metformin", 1.0, &healthy, &pgx, true, 0.0, 1.0, None).unwrap();
        let atv_ckd = compute_micro_pk_profile("atorvastatin", 1.0, &ckd, &pgx, true, 0.0, 1.0, None).unwrap();
        assert!(met_ckd["auc_ratio_vs_healthy"].as_f64().unwrap() > 2.5);
        assert!(
            met_ckd["kidney_tubule_auc_0_24_mg_h_l"].as_f64().unwrap()
                > met_h["kidney_tubule_auc_0_24_mg_h_l"].as_f64().unwrap() * 2.5
        );
        assert!((atv_ckd["auc_ratio_vs_healthy"].as_f64().unwrap() - 1.0).abs() < 0.06);
    }

    #[test]
    fn micro_pk_profile_cirrhosis_sorafenib_and_gbm_bbb_exclusion() {
        let cirrh = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.80, 105.0, 1.0, 1.0);
        let healthy = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();
        let sor_c = compute_micro_pk_profile("sorafenib", 1.0, &cirrh, &pgx, true, 0.0, 1.0, None).unwrap();
        let sor_h = compute_micro_pk_profile("sorafenib", 1.0, &healthy, &pgx, true, 0.0, 1.0, None).unwrap();
        assert!(sor_c["unbound_auc_ratio_vs_healthy"].as_f64().unwrap() > 2.0);
        assert!(
            sor_c["liver_sinusoid_auc_0_24_mg_h_l"].as_f64().unwrap()
                > sor_h["liver_sinusoid_auc_0_24_mg_h_l"].as_f64().unwrap() * 2.0
        );

        let cet = compute_micro_pk_profile("cetuximab", 1.0, &healthy, &pgx, true, 0.45, 0.90, None).unwrap();
        let tmz = compute_micro_pk_profile("temozolomide", 1.0, &healthy, &pgx, true, 0.45, 0.90, None).unwrap();
        let cet_ratio = cet["brain_unbound_auc_0_24_mg_h_l"].as_f64().unwrap()
            / cet["auc_0_24_mg_h_l"].as_f64().unwrap().max(1e-9);
        assert!(cet_ratio < 0.01, "cetuximab brain/plasma ratio must be <0.01, got {cet_ratio}");
        let tmz_brain_peak = tmz["brain_unbound_mg_l"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .fold(0.0_f64, f64::max);
        assert!(tmz_brain_peak > 1.0, "temozolomide brain peak must reach active mg/L (>1.0), got {tmz_brain_peak}");
    }

    #[test]
    fn bbb_cns_potency_distinguishes_endothelial_bevacizumab_from_parenchymal_mabs() {
        assert_eq!(bbb_cns_potency_factor("bevacizumab"), 1.0);
        assert_eq!(bbb_cns_potency_factor("temozolomide"), 1.0);
        assert_eq!(bbb_cns_potency_factor("osimertinib"), 1.0);
        assert!(bbb_cns_potency_factor("cetuximab") < 0.10);
        assert!(bbb_cns_potency_factor("trastuzumab") < 0.10);
    }

    #[test]
    fn cns_five_drugs_pk_and_bbb_contrast() {
        let phys = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();
        let ldopa = compute_micro_pk_profile("levodopa", 1.0, &phys, &pgx, true, 0.0, 1.0, None).unwrap();
        let diaz = compute_micro_pk_profile("diazepam", 1.0, &phys, &pgx, true, 0.0, 1.0, None).unwrap();
        let fluox = compute_micro_pk_profile("fluoxetine", 1.0, &phys, &pgx, true, 0.0, 1.0, None).unwrap();
        let leca = compute_micro_pk_profile("lecanemab", 1.0, &phys, &pgx, true, 0.0, 1.0, None).unwrap();
        let alt = evaluate_catalog_drug_pk_pd("alteplase", 1.0, "brain", &phys, &pgx, 0.0, 1.0).unwrap().unwrap();

        assert!(ldopa["kp_uu_bbb"].as_f64().unwrap() > 0.35, "levodopa LAT1 Kp,uu must exceed 0.35");
        assert!(diaz["kp_uu_bbb"].as_f64().unwrap() > 0.50, "diazepam lipophilic Kp,uu must exceed 0.50");
        assert!(fluox["kp_uu_bbb"].as_f64().unwrap() > 0.30, "fluoxetine Kp,uu must exceed 0.30");
        assert!(leca["kp_uu_bbb"].as_f64().unwrap() <= 0.005, "lecanemab mAb Kp,uu must stay <=0.005");
        assert_eq!(alt.kp_uu_organ, 0.0);

        let ratio_ldopa = ldopa["brain_unbound_auc_0_24_mg_h_l"].as_f64().unwrap()
            / ldopa["unbound_auc_0_24_mg_h_l"].as_f64().unwrap().max(1e-9);
        let ratio_leca = leca["brain_unbound_auc_0_24_mg_h_l"].as_f64().unwrap()
            / leca["unbound_auc_0_24_mg_h_l"].as_f64().unwrap().max(1e-9);
        assert!(ratio_ldopa > ratio_leca * 100.0, "LAT1 levodopa brain/plasma ratio must dwarf mAb lecanemab");
    }

    #[test]
    fn gut_wall_cyp3a4_inhibition_raises_oral_substrates_and_spares_iv_biologics() {
        let phys = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();
        let gut_inhib = GutFirstPassInput {
            gut_cyp3a4_scale: 0.15,
            gut_pgp_scale: 1.0,
            microbiome_drug_metab_scale: 1.0,
            oral_fa_scale: 1.0,
        };
        let atv = evaluate_catalog_drug_pk_pd_with_fg("atorvastatin", 1.0, "liver", &phys, &pgx, 0.0, 1.0, gut_inhib).unwrap().unwrap();
        let osi = evaluate_catalog_drug_pk_pd_with_fg("osimertinib", 1.0, "lungs", &phys, &pgx, 0.0, 1.0, gut_inhib).unwrap().unwrap();
        let cet = evaluate_catalog_drug_pk_pd_with_fg("cetuximab", 1.0, "colon", &phys, &pgx, 0.0, 1.0, gut_inhib).unwrap().unwrap();
        let bev = evaluate_catalog_drug_pk_pd_with_fg("bevacizumab", 1.0, "lungs", &phys, &pgx, 0.0, 1.0, gut_inhib).unwrap().unwrap();
        assert!(atv.unbound_auc_fold > 1.50 && atv.fg_ratio_vs_baseline > 1.50);
        let q=18.*3.24/(18.+3.24);
        let expected=(q+0.5)/(q+0.15*0.5);
        assert!((osi.unbound_auc_fold-expected).abs()<1e-12);
        assert!((osi.fg_ratio_vs_baseline-expected).abs()<1e-12);
        assert_eq!(cet.fg_ratio_vs_baseline, 1.0);
        assert_eq!(bev.fg_ratio_vs_baseline, 1.0);
    }

    #[test]
    fn micro_pk_zero_dose_returns_exact_zero_exposure_and_short_intervals_are_periodic() {
        let phys_f = ClosedLoopClinicalState::evaluate(false, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let phys_m = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();

        // Blocker 1 regression: explicit dose_scale == 0.0 must emit exact 0.0 dose/Cmax/AUC/concentrations
        for drug in ["metformin", "temozolomide", "levodopa", "alteplase", "lecanemab"] {
            for (is_male, phys) in [(false, &phys_f), (true, &phys_m)] {
                let z = compute_micro_pk_profile(drug, 0.0, phys, &pgx, is_male, 0.0, 1.0, None).unwrap();
                assert_eq!(z["dose_mg"], 0.0, "{drug} zero dose_mg");
                assert_eq!(z["cmax_mg_l"], 0.0, "{drug} zero cmax");
                assert_eq!(z["auc_0_24_mg_h_l"], 0.0, "{drug} zero auc");
                assert_eq!(z["unbound_auc_0_24_mg_h_l"], 0.0, "{drug} zero unbound auc");
                assert_eq!(z["auc_ratio_vs_healthy"], 0.0, "{drug} zero ratio");
                for key in [
                    "plasma_mg_l",
                    "unbound_plasma_mg_l",
                    "liver_sinusoid_mg_l",
                    "kidney_tubule_mg_l",
                    "brain_unbound_mg_l",
                ] {
                    assert!(
                        z[key].as_array().unwrap().iter().all(|v| v.as_f64() == Some(0.0)),
                        "{drug} {key} must be all exact zeros at dose_scale=0"
                    );
                }
            }
        }

        // Blocker 2 regression: short repeat intervals (12 h and 6 h) satisfy exact t vs t+tau periodicity on both sexes
        for (interval_d, pairs) in [
            (0.5_f64, vec![(0usize, 11usize), (11, 14), (7, 12), (9, 13)]), // 0=12=24, 4=16, 8=20
            (0.25_f64, vec![(0, 8), (8, 11), (11, 14), (5, 9), (9, 13), (7, 10), (10, 12)]), // 0=6=12=24, 2=8=20, 4=10=16
        ] {
            let spec = CustomDrugSpec {
                name: "bid_probe".into(),
                mw_da: 310.0,
                log_p: 2.0,
                fu_p: 0.25,
                f_renal: 0.35,
                cl_int_ml_min: 900.0,
                cyp_pathway: "CYP3A4".into(),
                ic50_um: 0.1,
                dose_mg: 100.0,
                pgp_efflux: false,
                target_organ: Some("liver".into()),
                route: None,
                dosing_interval_days: Some(interval_d),
                kp_uu_bbb_override: None,
                targets: BTreeMap::new(),
            };
            for (is_male, phys) in [(false, &phys_f), (true, &phys_m)] {
                let p = compute_micro_pk_profile("bid_probe", 1.0, phys, &pgx, is_male, 0.0, 1.0, Some(&spec))
                    .unwrap();
                for key in [
                    "plasma_mg_l",
                    "unbound_plasma_mg_l",
                    "liver_sinusoid_mg_l",
                    "kidney_tubule_mg_l",
                    "brain_unbound_mg_l",
                ] {
                    let arr = p[key].as_array().unwrap();
                    for &(i, j) in &pairs {
                        let a = arr[i].as_f64().unwrap();
                        let b = arr[j].as_f64().unwrap();
                        assert!(
                            (a - b).abs() < 1e-6,
                            "interval={interval_d}d is_male={is_male} {key}[{i}]={a} != [{j}]={b}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn polypharmacy_ddi_phenoconversion_inhibition_induction_and_negative_controls() {
        let phys = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();
        let gut = GutFirstPassInput::default();

        // 1. Fluoxetine -> Metoprolol (CYP2D6 phenoconversion 2.5-3.8x), spares atorvastatin & metformin
        let (ddi_met, perps_met) = compute_ddi_for_victim("metoprolol", "CYP2D6", false, true, &[("metoprolol", 1.0), ("fluoxetine", 1.0)]);
        assert_eq!(perps_met.len(), 1);
        let met_ddi = evaluate_catalog_drug_pk_pd_with_ddi("metoprolol", 1.0, "heart", &phys, &pgx, 0.0, 1.0, gut, ddi_met).unwrap().unwrap();
        assert!(met_ddi.unbound_auc_fold >= 2.5 && met_ddi.unbound_auc_fold <= 3.8, "metoprolol+fluoxetine={}", met_ddi.unbound_auc_fold);

        let (ddi_atv_flx, perps_atv_flx) = compute_ddi_for_victim("atorvastatin", "CYP3A4", true, true, &[("atorvastatin", 1.0), ("fluoxetine", 1.0)]);
        assert!(perps_atv_flx.is_empty() && ddi_atv_flx.is_neutral());

        // 2. Distinct extraction for Atorvastatin and Osimertinib, spares metformin & IV cetuximab
        let (ddi_atv_clr, perps_atv_clr) = compute_ddi_for_victim("atorvastatin", "CYP3A4", true, true, &[("atorvastatin", 1.0), ("clarithromycin", 1.0)]);
        assert_eq!(perps_atv_clr.len(), 1);
        let atv_clr = evaluate_catalog_drug_pk_pd_with_ddi("atorvastatin", 1.0, "liver", &phys, &pgx, 0.0, 1.0, gut, ddi_atv_clr).unwrap().unwrap();
        assert!(atv_clr.unbound_auc_fold >= 2.0 && atv_clr.unbound_auc_fold <= 4.0, "atorvastatin+clarithromycin={}", atv_clr.unbound_auc_fold);

        let (ddi_osi_clr, _) = compute_ddi_for_victim("osimertinib", "CYP3A4", false, true, &[("osimertinib", 1.0), ("clarithromycin", 1.0)]);
        let osi_clr = evaluate_catalog_drug_pk_pd_with_ddi("osimertinib", 1.0, "lungs", &phys, &pgx, 0.0, 1.0, gut, ddi_osi_clr).unwrap().unwrap();
        assert!(osi_clr.unbound_auc_fold>1. && osi_clr.unbound_auc_fold<atv_clr.unbound_auc_fold);
        let expected=0.25+0.75*ddi_osi_clr.cyp3a4_mult;
        let h0=240.*0.98;
        let clint=h0/(1.-h0/1450.);
        let fh=1450./(1450.+clint*expected);
        let ratio=240./(4.8+fh*clint*expected)*fh/(1.-h0/1450.)*osi_clr.fg_ratio_vs_baseline;
        assert!((osi_clr.unbound_auc_fold-ratio).abs()<1e-12);

        let (ddi_cet_clr, perps_cet_clr) = compute_ddi_for_victim("cetuximab", "none", false, false, &[("cetuximab", 1.0), ("clarithromycin", 1.0)]);
        assert!(perps_cet_clr.is_empty() && ddi_cet_clr.is_neutral());

        // 3. Rifampicin -> Osimertinib, Atorvastatin, Diazepam (substrate-specific), spares metformin & IV cetuximab
        for (drug, target, pgp) in [("osimertinib", "lungs", false), ("atorvastatin", "liver", true), ("diazepam", "brain", false)] {
            let (ddi_rif, perps_rif) = compute_ddi_for_victim(drug, "CYP3A4", pgp, true, &[(drug, 1.0), ("rifampicin", 1.0)]);
            assert_eq!(perps_rif.len(), 1);
            let res = evaluate_catalog_drug_pk_pd_with_ddi(drug, 1.0, target, &phys, &pgx, 0.0, 1.0, gut, ddi_rif).unwrap().unwrap();
            assert!(res.unbound_auc_fold>0. && res.unbound_auc_fold<0.45);
            let micro=compute_micro_pk_profile_with_ddi(drug,1.,&phys,&pgx,true,0.,1.,None,gut,&[(drug,1.),("rifampicin",1.)]).unwrap();
            let ratio=micro["ddi_alerts"][0]["net_auc_ratio_vs_monotherapy"].as_f64().unwrap();
            assert!((ratio-res.unbound_auc_fold).abs()<0.00051);
        }

        // 4. Zero-dose perpetrator negative control: exact neutral modulation (0 alerts, 1.0x)
        let (ddi_zero, perps_zero) = compute_ddi_for_victim("metoprolol", "CYP2D6", false, true, &[("metoprolol", 1.0), ("fluoxetine", 0.0)]);
        assert!(perps_zero.is_empty() && ddi_zero.is_neutral());
        let mp_zero = compute_micro_pk_profile_with_ddi("metoprolol", 1.0, &phys, &pgx, true, 0.0, 1.0, None, gut, &[("metoprolol", 1.0), ("fluoxetine", 0.0)]).unwrap();
        let mp_flx = compute_micro_pk_profile_with_ddi("metoprolol", 1.0, &phys, &pgx, true, 0.0, 1.0, None, gut, &[("metoprolol", 1.0), ("fluoxetine", 1.0)]).unwrap();
        assert!(mp_zero["ddi_alerts"].as_array().unwrap().is_empty());
        assert_eq!(mp_flx["ddi_alerts"].as_array().unwrap().len(), 1);
        assert!(mp_flx["auc_0_24_mg_h_l"].as_f64().unwrap() > mp_zero["auc_0_24_mg_h_l"].as_f64().unwrap() * 2.5);
    }

    #[test]
    fn cyp2c19_clopidogrel_prodrug_inversion_omeprazole_ddi_and_near_zero_guard() {
        let phys = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let em = PharmacogenomicsInput::default();
        let pm = PharmacogenomicsInput {
            cyp2c19_phenotype: "PM".into(),
            ..PharmacogenomicsInput::default()
        };
        let gut = GutFirstPassInput::default();

        // Prodrug inversion: CYP2C19 PM lowers clopidogrel active metabolite (<0.40x) and P2Y12 occupancy,
        // opposite direction from parent-drug CYP2D6 PM metoprolol toxicity!
        let c_em = evaluate_catalog_drug_pk_pd("clopidogrel", 1.0, "heart", &phys, &em, 0.0, 1.0).unwrap().unwrap();
        let c_pm = evaluate_catalog_drug_pk_pd("clopidogrel", 1.0, "heart", &phys, &pm, 0.0, 1.0).unwrap().unwrap();
        assert!(c_em.is_prodrug && c_pm.is_prodrug);
        assert!((c_em.active_metabolite_fold.unwrap() - 1.0).abs() < 1e-6);
        assert!(c_pm.active_metabolite_fold.unwrap() < 0.40, "PM active fold={:?}", c_pm.active_metabolite_fold);
        assert!(c_pm.prodrug_activation_failure_flag && !c_em.prodrug_activation_failure_flag);
        assert!(c_pm.target_occupancy_pct < c_em.target_occupancy_pct - 30.0);

        // Omeprazole DDI impairs clopidogrel bioactivation (<0.40x) while sparing aspirin & metformin
        let (ddi_ome, perps_ome) = compute_ddi_for_victim("clopidogrel", "CYP2C19", false, true, &[("clopidogrel", 1.0), ("omeprazole", 1.0)]);
        assert_eq!(perps_ome.len(), 1);
        let c_ome = evaluate_catalog_drug_pk_pd_with_ddi("clopidogrel", 1.0, "heart", &phys, &em, 0.0, 1.0, gut, ddi_ome).unwrap().unwrap();
        assert!(c_ome.active_metabolite_fold.unwrap() < 0.40 && c_ome.prodrug_activation_failure_flag);
        assert!(c_ome.target_occupancy_pct < c_em.target_occupancy_pct - 20.0);

        let (ddi_asp, perps_asp) = compute_ddi_for_victim("aspirin", "none", false, true, &[("aspirin", 1.0), ("omeprazole", 1.0)]);
        assert!(ddi_asp.is_neutral() && perps_asp.is_empty());
        let asp_pm = evaluate_catalog_drug_pk_pd("aspirin", 1.0, "heart", &phys, &pm, 0.0, 1.0).unwrap().unwrap();
        assert!((asp_pm.unbound_auc_fold - 1.0).abs() < 1e-6);

        // Near-zero perpetrator continuity guard across all 5 perpetrators (1e-9 -> ~1.000x & 0 alerts!)
        for (perp, victim, cyp, pgp) in [
            ("fluoxetine", "metoprolol", "CYP2D6", false),
            ("clarithromycin", "atorvastatin", "CYP3A4", true),
            ("amiodarone", "warfarin", "CYP2C9", false),
            ("rifampicin", "warfarin", "CYP2C9", false),
            ("omeprazole", "clopidogrel", "CYP2C19", false),
        ] {
            let (_ddi_eps, perps_eps) = compute_ddi_for_victim(victim, cyp, pgp, true, &[(victim, 1.0), (perp, 1e-9)]);
            assert!(perps_eps.is_empty(), "{perp} @ 1e-9 must emit 0 alerts on {victim}");
            let mp_eps = compute_micro_pk_profile_with_ddi(victim, 1.0, &phys, &em, true, 0.0, 1.0, None, gut, &[(victim, 1.0), (perp, 1e-9)]).unwrap();
            assert!(mp_eps["ddi_alerts"].as_array().unwrap().is_empty(), "{perp} @ 1e-9 micro-PK must emit 0 alerts");
        }
    }

    #[test]
    fn cyp2c9_vkorc1_warfarin_inr_and_bidirectional_ddis() {
        let phys = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let em = PharmacogenomicsInput::default();
        let cyp2c9_pm = PharmacogenomicsInput {
            cyp2c9_phenotype: "PM".into(),
            ..PharmacogenomicsInput::default()
        };
        let vkorc1_high = PharmacogenomicsInput {
            vkorc1_sensitivity: "high".into(),
            ..PharmacogenomicsInput::default()
        };
        let gut = GutFirstPassInput::default();

        // Zero-dose warfarin -> exact INR 1.0 & zero bleeding risk
        let w_zero = evaluate_catalog_drug_pk_pd("warfarin", 0.0, "liver", &phys, &em, 0.0, 1.0).unwrap().unwrap();
        assert_eq!(w_zero.warfarin_inr, Some(1.0));
        assert_eq!(w_zero.bleeding_risk_index, Some(0.0));
        assert_eq!(w_zero.major_bleeding_risk, Some(false));
        assert_eq!(w_zero.thromboembolic_failure_risk, Some(false));

        // EM + normal VKORC1 -> therapeutic INR 2.2-2.8
        let w_em = evaluate_catalog_drug_pk_pd("warfarin", 1.0, "liver", &phys, &em, 0.0, 1.0).unwrap().unwrap();
        let inr_em = w_em.warfarin_inr.unwrap();
        assert!((2.2..=2.8).contains(&inr_em), "EM warfarin INR={inr_em}");
        assert_eq!(w_em.major_bleeding_risk, Some(false));
        assert_eq!(w_em.thromboembolic_failure_risk, Some(false));

        // CYP2C9 PM OR high VKORC1 -> supratherapeutic INR > 4.0 & major_bleeding_risk = true
        let w_pm = evaluate_catalog_drug_pk_pd("warfarin", 1.0, "liver", &phys, &cyp2c9_pm, 0.0, 1.0).unwrap().unwrap();
        assert!(w_pm.warfarin_inr.unwrap() > 4.0 && w_pm.major_bleeding_risk == Some(true));
        let w_vk = evaluate_catalog_drug_pk_pd("warfarin", 1.0, "liver", &phys, &vkorc1_high, 0.0, 1.0).unwrap().unwrap();
        assert!(w_vk.warfarin_inr.unwrap() > 4.0 && w_vk.major_bleeding_risk == Some(true));

        // Amiodarone CYP2C9 inhibition -> supratherapeutic INR > 4.0
        let (ddi_amio, perps_amio) = compute_ddi_for_victim("warfarin", "CYP2C9", false, true, &[("warfarin", 1.0), ("amiodarone", 1.0)]);
        assert_eq!(perps_amio.len(), 1);
        let w_amio = evaluate_catalog_drug_pk_pd_with_ddi("warfarin", 1.0, "liver", &phys, &em, 0.0, 1.0, gut, ddi_amio).unwrap().unwrap();
        assert!(w_amio.warfarin_inr.unwrap() > 4.0 && w_amio.major_bleeding_risk == Some(true), "amiodarone INR={:?}", w_amio.warfarin_inr);

        // Rifampicin CYP2C9 induction -> subtherapeutic INR < 1.5
        let (ddi_rif, perps_rif) = compute_ddi_for_victim("warfarin", "CYP2C9", false, true, &[("warfarin", 1.0), ("rifampicin", 1.0)]);
        assert_eq!(perps_rif.len(), 1);
        let w_rif = evaluate_catalog_drug_pk_pd_with_ddi("warfarin", 1.0, "liver", &phys, &em, 0.0, 1.0, gut, ddi_rif).unwrap().unwrap();
        assert!(w_rif.warfarin_inr.unwrap() < 1.5 && w_rif.thromboembolic_failure_risk == Some(true), "rifampicin INR={:?}", w_rif.warfarin_inr);

        // Invalid phenotypes fail closed
        assert!(PharmacogenomicsInput { cyp2c19_phenotype: "BOGUS".into(), ..Default::default() }.cyp2c19_scale().is_err());
        assert!(PharmacogenomicsInput { cyp2c9_phenotype: "BOGUS".into(), ..Default::default() }.cyp2c9_scale().is_err());
        assert!(PharmacogenomicsInput { vkorc1_sensitivity: "BOGUS".into(), ..Default::default() }.vkorc1_ic50_mult().is_err());
    }

    #[test]
    fn peer_ddi_pgx_leave_one_out_marginal_attribution_and_low_dose_micro_pk() {
        let phys = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let em = PharmacogenomicsInput::default();
        let gut = GutFirstPassInput::default();

        // 1. Trace rifampicin (0.005) + full amiodarone (1.0) on warfarin -> ONLY amiodarone alert!
        let mp_trace = compute_micro_pk_profile_with_ddi(
            "warfarin",
            1.0,
            &phys,
            &em,
            true,
            0.0,
            1.0,
            None,
            gut,
            &[("warfarin", 1.0), ("amiodarone", 1.0), ("rifampicin", 0.005)],
        )
        .unwrap();
        let alerts = mp_trace["ddi_alerts"].as_array().unwrap();
        assert_eq!(alerts.len(), 1, "trace rifampicin must not piggyback onto amiodarone alert: {alerts:?}");
        assert_eq!(alerts[0]["perpetrator"], "amiodarone");
        assert!(alerts[0]["marginal_auc_ratio"].as_f64().unwrap() > 2.0);

        // 2. Opposing full-strength amiodarone + rifampicin on warfarin -> both emitted with true distinct marginal ratios
        let mp_opp = compute_micro_pk_profile_with_ddi(
            "warfarin",
            1.0,
            &phys,
            &em,
            true,
            0.0,
            1.0,
            None,
            gut,
            &[("warfarin", 1.0), ("amiodarone", 1.0), ("rifampicin", 1.0)],
        )
        .unwrap();
        let opp_alerts = mp_opp["ddi_alerts"].as_array().unwrap();
        assert_eq!(opp_alerts.len(), 2);
        let amio = opp_alerts.iter().find(|a| a["perpetrator"] == "amiodarone").unwrap();
        let rif = opp_alerts.iter().find(|a| a["perpetrator"] == "rifampicin").unwrap();
        assert!(amio["marginal_auc_ratio"].as_f64().unwrap() > 2.0);
        assert!(rif["marginal_auc_ratio"].as_f64().unwrap() < 0.4);
        assert_eq!(amio["net_auc_ratio_vs_monotherapy"], rif["net_auc_ratio_vs_monotherapy"]);

        // 3. Dose-normalized micro-PK integrated AUC ratios remain exact (~0.300) across 1e-20..1.0 and 0.0 at 0.0
        for &scale in &[0.0_f64, 1e-20, 1e-17, 1e-9, 0.01, 1.0] {
            let mp_clop = compute_micro_pk_profile_with_ddi(
                "clopidogrel",
                scale,
                &phys,
                &em,
                true,
                0.0,
                1.0,
                None,
                gut,
                &[("clopidogrel", scale), ("omeprazole", 1.0)],
            )
            .unwrap();
            let tot_r = mp_clop["auc_ratio_vs_healthy"].as_f64().unwrap();
            let unb_r = mp_clop["unbound_auc_ratio_vs_healthy"].as_f64().unwrap();
            if scale == 0.0 {
                assert_eq!(tot_r, 0.0, "zero-dose clopidogrel total ratio must be 0.0");
                assert_eq!(unb_r, 0.0, "zero-dose clopidogrel unbound ratio must be 0.0");
            } else {
                assert!(
                    (0.28..=0.32).contains(&tot_r) && (0.28..=0.32).contains(&unb_r),
                    "clopidogrel scale={scale} + omeprazole ratios must be ~0.300, got tot={tot_r}, unb={unb_r}"
                );
            }
        }

        // 4. PEER_DDI_R2 / PEER_PGX_R2: sub-1% opposing perpetrator (rifampicin 0.0039) MUST NOT suppress
        //    amiodarone's true leave-one-out marginal alert (>= 1.05) on warfarin across {0, 0.0039, 0.004, 0.005}!
        for &rif_scale in &[0.0_f64, 0.0039, 0.004, 0.005] {
            let mp_edge = compute_micro_pk_profile_with_ddi(
                "warfarin",
                1.0,
                &phys,
                &em,
                true,
                0.0,
                1.0,
                None,
                gut,
                &[("warfarin", 1.0), ("amiodarone", 0.031), ("rifampicin", rif_scale)],
            )
            .unwrap();
            let edge_alerts = mp_edge["ddi_alerts"].as_array().unwrap();
            assert_eq!(
                edge_alerts.len(),
                1,
                "rifampicin={rif_scale} must preserve amiodarone alert on warfarin: {edge_alerts:?}"
            );
            assert_eq!(edge_alerts[0]["perpetrator"], "amiodarone");
            assert!(
                edge_alerts[0]["marginal_auc_ratio"].as_f64().unwrap() >= 1.05,
                "amiodarone marginal ratio at rif={rif_scale}: {:?}",
                edge_alerts[0]
            );
        }
    }

    #[test]
    fn custom_drug_spec_denies_unknown_fields_and_preserves_supported_metadata() {
        let valid_byo_json = r#"{
            "name": "byo_lead_cns",
            "mw_da": 385.0,
            "log_p": 2.8,
            "fu_p": 0.08,
            "f_renal": 0.15,
            "cl_int_ml_min": 420.0,
            "cyp_pathway": "cyp3a4",
            "ic50_um": 0.04,
            "dose_mg": 120.0,
            "kp_uu_bbb_override": null,
            "targets": { "EGFR": 0.5, "KRAS": 0.2 }
        }"#;
        let parsed: CustomDrugSpec = serde_json::from_str(valid_byo_json).unwrap();
        assert!(parsed.validate().is_ok());
        assert!(parsed.is_oral_route());
        assert_eq!(parsed.targets.get("EGFR"), Some(&0.5));
        assert_eq!(parsed.targets.get("KRAS"), Some(&0.2));

        let defaults_json = r#"{
            "mw_da": 320.0,
            "log_p": 2.5,
            "fu_p": 0.15,
            "f_renal": 0.10,
            "cl_int_ml_min": 900.0,
            "ic50_um": 0.05,
            "dose_mg": 100.0
        }"#;
        let defaulted: CustomDrugSpec = serde_json::from_str(defaults_json).unwrap();
        assert!(defaulted.validate().is_ok());
        assert_eq!(defaulted.name, "custom_hypothesis_drug");
        assert_eq!(defaulted.cyp_pathway, "none");

        for bad_json in [
            r#"{"mw_da":320,"log_p":2.5,"fu_p":0.15,"f_renal":0.1,"cl_int_ml_min":900,"ic50_um":0.05,"dose_mg":100,"unknown_pk":1}"#,
            r#"{"mw_da":320,"log_p":2.5,"fu_p":0.15,"f_renal":0.1,"cl_int_ml_min":900,"ic50_um":0.05,"dose_mg":100,"cyp":"CYP3A4"}"#,
            r#"{"mw_da":320,"log_p":2.5,"fu_p":0.15,"f_renal":0.1,"cl_int_ml_min":900,"ic50_um":0.05,"dose_mg":100,"bioavailability":0.5}"#,
            r#"{"schema":"kc.byo.drug.v1","spec_hash":"kc-deadbeef","mw_da":320,"log_p":2.5,"fu_p":0.15,"f_renal":0.1,"cl_int_ml_min":900,"ic50_um":0.05,"dose_mg":100}"#,
        ] {
            let err = serde_json::from_str::<CustomDrugSpec>(bad_json).unwrap_err();
            assert!(
                err.to_string().contains("unknown field"),
                "expected unknown field error for {bad_json}, got: {err}"
            );
        }
    }

    #[test]
    fn custom_drug_spec_rejects_typo_routes_and_unsupported_cyp_pathways() {
        let base = CustomDrugSpec {
            name: "probe_cyp".into(),
            mw_da: 320.0,
            log_p: 2.5,
            fu_p: 0.15,
            f_renal: 0.10,
            cl_int_ml_min: 1800.0,
            cyp_pathway: "CYP3A4".into(),
            ic50_um: 0.05,
            dose_mg: 100.0,
            dosing_interval_days: None,
            pgp_efflux: false,
            kp_uu_bbb_override: None,
            target_organ: Some("liver".into()),
            route: None,
            targets: BTreeMap::new(),
        };

        for (route, expect_oral) in [
            (None, true),
            (Some("oral"), true),
            (Some("PO"), true),
            (Some(" oral "), true),
            (Some("iv"), false),
            (Some("Intravenous"), false),
            (Some(" IV "), false),
        ] {
            let s = CustomDrugSpec {
                route: route.map(str::to_owned),
                ..base.clone()
            };
            assert!(s.validate().is_ok(), "route {:?} should be valid", route);
            assert_eq!(s.is_oral_route(), expect_oral);
        }

        let mab_default = CustomDrugSpec {
            mw_da: 145_000.0,
            cyp_pathway: "none".into(),
            route: None,
            ..base.clone()
        };
        assert!(mab_default.validate().is_ok());
        assert!(!mab_default.is_oral_route());

        let phys_f = ClosedLoopClinicalState::evaluate(false, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let phys_m = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();
        let gut = GutFirstPassInput::default();

        for bad_route in ["", "   ", "orla", "oral_typo", "sc", "subcutaneous", "im", "inhaled"] {
            let s = CustomDrugSpec {
                route: Some(bad_route.into()),
                ..base.clone()
            };
            let err = s.validate().unwrap_err();
            assert!(err.contains("custom_drug.route"), "unexpected error for '{bad_route}': {err}");
            for (is_male, phys) in [(false, &phys_f), (true, &phys_m)] {
                assert!(evaluate_custom_drug_pk_pd_with_ddi(
                    &s, "liver", phys, &pgx, 0.0, 1.0, gut, DdiModulation::none()
                )
                .is_err());
                assert!(compute_micro_pk_profile_with_ddi_at(
                    &s.name, 1.0, phys, &pgx, is_male, 0.0, 1.0, Some(&s), gut, &[], (&[], 0.0)
                )
                .is_err());
            }
        }

        for good_cyp in ["none", "NONE", " none ", "cyp3a4", "CYP3A4", " CYP3A4 ", "CYP2D6", "cyp2c9", "CYP2C19"] {
            let s = CustomDrugSpec {
                cyp_pathway: good_cyp.into(),
                ..base.clone()
            };
            assert!(s.validate().is_ok(), "pathway '{good_cyp}' should be valid");
        }

        for bad_cyp in ["", "   ", "CYP1A2", "mixed", "CYP3A5", "CYP2B6", "NAT2", "cyp999", "cyp3a4_typo"] {
            let s = CustomDrugSpec {
                cyp_pathway: bad_cyp.into(),
                ..base.clone()
            };
            let err = s.validate().unwrap_err();
            assert!(err.contains("custom_drug.cyp_pathway"), "unexpected error for '{bad_cyp}': {err}");
            for (is_male, phys) in [(false, &phys_f), (true, &phys_m)] {
                assert!(evaluate_custom_drug_pk_pd_with_ddi(
                    &s, "liver", phys, &pgx, 0.0, 1.0, gut, DdiModulation::none()
                )
                .is_err());
                assert!(compute_micro_pk_profile_with_ddi_at(
                    &s.name, 1.0, phys, &pgx, is_male, 0.0, 1.0, Some(&s), gut, &[], (&[], 0.0)
                )
                .is_err());
            }
        }

        assert!(CustomDrugSpec { name: "   ".into(), ..base.clone() }.validate().is_err());
        assert!(CustomDrugSpec { target_organ: Some("   ".into()), ..base.clone() }.validate().is_err());

        let mut bad_targets = BTreeMap::new();
        bad_targets.insert("EGFR".into(), -0.5);
        assert!(CustomDrugSpec { targets: bad_targets, ..base.clone() }.validate().is_err());

        let mut nan_targets = BTreeMap::new();
        nan_targets.insert("EGFR".into(), f64::NAN);
        assert!(CustomDrugSpec { targets: nan_targets, ..base.clone() }.validate().is_err());

        let mut empty_key_targets = BTreeMap::new();
        empty_key_targets.insert("  ".into(), 1.0);
        assert!(CustomDrugSpec { targets: empty_key_targets, ..base }.validate().is_err());
    }

    #[test]
    fn custom_drug_spec_case_insensitive_brain_and_cyp3a4_fg_consistency() {
        let phys_f = ClosedLoopClinicalState::evaluate(false, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let phys_m = ClosedLoopClinicalState::evaluate(true, 1.0, 0.0, 60.0, 0.0, 105.0, 1.0, 1.0);
        let pgx = PharmacogenomicsInput::default();

        let brain_lower = CustomDrugSpec {
            name: "brain_probe".into(),
            mw_da: 145_000.0,
            log_p: -2.0,
            fu_p: 0.95,
            f_renal: 0.0,
            cl_int_ml_min: 10.0,
            cyp_pathway: "none".into(),
            ic50_um: 0.05,
            dose_mg: 300.0,
            dosing_interval_days: None,
            pgp_efflux: false,
            kp_uu_bbb_override: None,
            target_organ: Some("brain".into()),
            route: None,
            targets: BTreeMap::new(),
        };
        let brain_upper = CustomDrugSpec {
            target_organ: Some(" BRAIN ".into()),
            ..brain_lower.clone()
        };

        let cyp_upper = CustomDrugSpec {
            name: "cyp3a4_probe".into(),
            mw_da: 320.0,
            log_p: 2.5,
            fu_p: 0.15,
            f_renal: 0.10,
            cl_int_ml_min: 1800.0,
            cyp_pathway: "CYP3A4".into(),
            ic50_um: 0.05,
            dose_mg: 100.0,
            dosing_interval_days: None,
            pgp_efflux: false,
            kp_uu_bbb_override: None,
            target_organ: Some("liver".into()),
            route: Some("oral".into()),
            targets: BTreeMap::new(),
        };
        let cyp_lower = CustomDrugSpec {
            cyp_pathway: " cyp3a4 ".into(),
            ..cyp_upper.clone()
        };

        for (is_male, phys) in [(false, &phys_f), (true, &phys_m)] {
            let b_lo = evaluate_custom_drug_pk_pd(&brain_lower, "liver", phys, &pgx, 0.0, 1.0).unwrap();
            let b_hi = evaluate_custom_drug_pk_pd(&brain_upper, "liver", phys, &pgx, 0.0, 1.0).unwrap();
            assert!(b_lo.bbb_excluded && b_hi.bbb_excluded);
            assert!((b_lo.kp_uu_organ - b_hi.kp_uu_organ).abs() < 1e-12);

            let c_hi = evaluate_custom_drug_pk_pd(&cyp_upper, "liver", phys, &pgx, 0.0, 1.0).unwrap();
            let c_lo = evaluate_custom_drug_pk_pd(&cyp_lower, "liver", phys, &pgx, 0.0, 1.0).unwrap();
            assert!((c_hi.cu_plasma_um - c_lo.cu_plasma_um).abs() < 1e-12);

            let m_hi = compute_micro_pk_profile(&cyp_upper.name, 1.0, phys, &pgx, is_male, 0.0, 1.0, Some(&cyp_upper)).unwrap();
            let m_lo = compute_micro_pk_profile(&cyp_lower.name, 1.0, phys, &pgx, is_male, 0.0, 1.0, Some(&cyp_lower)).unwrap();
            let fg_hi = m_hi["first_pass"]["fg"].as_f64().unwrap();
            let fg_lo = m_lo["first_pass"]["fg"].as_f64().unwrap();
            assert!(fg_hi < 0.99 && (fg_hi - fg_lo).abs() < 1e-12);
            let ref_hi = m_hi["first_pass"]["fa_fg_ref"].as_f64().unwrap();
            let ref_lo = m_lo["first_pass"]["fa_fg_ref"].as_f64().unwrap();
            assert!((ref_hi - ref_lo).abs() < 1e-12);
        }
    }
}

impl ProbeRates {
    fn hepatic(&self, host: &ClosedLoopClinicalState, fold: f64) -> (f64, f64) {
        let q = host.hepatic_blood_flow_ml_min * 0.06;
        let target = self.target * fold;
        let intrinsic = target + self.parallel;
        let effective = self.fu * intrinsic * host.cl_hepatic_scale;
        (q * effective / (q + effective), target / intrinsic)
    }
}

/// Reference enzyme capacity is present before the first dose. The probe
/// names identify substrates only, never a presumed genotype or treatment.
pub(crate) fn capacities(host: &ClosedLoopClinicalState, cyp3a4: f64, gut: f64) -> Capacities {
    use ClearanceProbe::*;
    let mut capacity = BTreeMap::new();
    for (key, probe) in [
        (
            "tacrolimus",
            Tacrolimus {
                cyp3a5: TacDiplotype::Two,
            },
        ),
        (
            "efavirenz",
            Efavirenz {
                cyp2b6: EfavirenzPhenotype::NM,
                disable_induction: false,
            },
        ),
        (
            "hydralazine",
            Hydralazine {
                nat2: Acetylator::Rapid,
            },
        ),
        (
            "isoniazid",
            Isoniazid {
                nat2: Acetylator::Rapid,
            },
        ),
    ] {
        let r = probe.rates(host, cyp3a4, gut);
        capacity.insert(
            key,
            Capacity {
                enzyme: r.enzyme,
                gut_escape: r.fg,
                hepatic_l_h: r.hepatic(host, 1.).0,
                renal_l_h: r.renal * host.cl_renal_scale,
            },
        );
    }
    Capacities {
        active: true,
        capacity,
        dose_mg: 0.,
        role: "undosed_reference_capacity",
    }
}

#[derive(serde::Serialize)]
pub(crate) struct Capacities {
    active: bool,
    pub(crate) capacity: BTreeMap<&'static str, Capacity>,
    dose_mg: f64,
    role: &'static str,
}
#[derive(serde::Serialize)]
pub(crate) struct Capacity {
    enzyme: &'static str,
    gut_escape: f64,
    pub(crate) hepatic_l_h: f64,
    renal_l_h: f64,
}
