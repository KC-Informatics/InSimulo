//! Tier 2.3 & 2.8 — Biliary Tree / Gallbladder CCK & Enterohepatic Drug Recirculation +
//! Hepatic Urea Cycle Ammonia Encephalopathy, Bilirubin & UGT1A1*28 Irinotecan (`biliary_and_hepatic_detox.rs`).
//!
//! Pure-Rust, deterministic, molar- and atom-conserving hepatobiliary & detoxification solver
//! implementing Section 3 of `TIER1_T2_FINAL_BATCH_SPEC.md`:
//! - **T2.3 Biliary & Enterohepatic Cycling**: duodenal fat/protein-driven CCK relaxation
//!   (Froehlich 1995 PMID 7895538; Yamamura 1988 PMID 3344757), separate cystic vs common-duct
//!   obstruction with negative pressure feedback and basolateral efflux (Keppler 2011 PMID 22139880),
//!   conserved bile-acid steroid-core pools (Koopman 1988 PMID 3044647; Ticho 2019 PMID 31853951),
//!   formulation-specific micellar dissolution multiplier (Wuyts 2013 PMID 23939880), and labelled
//!   enterohepatic parent-equivalent drug recycling (Staatz 2007 PMID 17201457; Mohamed 2026 PMID 41649771).
//! - **T2.8 Nitrogen / Urea / Bilirubin / UGT1A1*28**: atom-conserving nitrogen ledger (2 N per
//!   urea molecule: 1 NH3-N + 1 Asp-N) with portosystemic shunt splitting (Olde Damink 2002
//!   PMID 12395326; Vilstrup 2024 PMID 39621237), separate periportal urea vs pericentral
//!   scavenging capacities, delayed brain ammonia exposure index strictly separated from clinical
//!   West Haven grading (Ong 2003 PMID 12637132; Gundling 2013 PMID 23293201; Bernal 2007
//!   PMID 17685471), conserved bilirubin species (Bosma 1995 PMID 7565971; Sticova 2013
//!   PMID 24151358), and explicit UGT1A1 diplotype (`*1/*1`, `*1/*28`, `*28/*28`, `unknown`)
//!   governing irinotecan -> SN-38 -> SN-38G disposition (Iyer 2002 PMID 11990381; Hu 2010
//!   PMID 20562211).
//!
//! All 17 cited PMIDs are live-verified retraction/erratum-free (`CITATION_AUDIT.tsv`).
//! Role: `illustrative_mechanism` (`synthetic_mechanism_v1`); never clinical HE grading or dosing.

pub(crate) mod urea;

use serde::Deserialize;
use serde_json::{json, Value};

pub const BILIARY_HEPATIC_PMIDS: &[&str] = &[
    "7895538",  // Froehlich 1995 Dig Dis Sci (fat & CCK gallbladder emptying)
    "3344757",  // Yamamura 1988 Am J Med Sci (GB EF 44% fatty vs 17% fat-restricted, water/sham)
    "31853951", // Ticho 2019 Compr Physiol (saturable ileal bile acid transport)
    "3044647",  // Koopman 1988 Clin Chim Acta (human CDCA/CA pool sizes and turnover)
    "22139880", // Keppler 2011 Z Gastroenterol (cholestasis basolateral efflux)
    "23939880", // Wuyts 2013 J Pharm Sci (human intestinal fluid bile micellar solubility)
    "17201457", // Staatz 2007 Clin Pharmacokinet (MPA enterohepatic recirculation secondary peak)
    "41649771", // Mohamed 2026 Clin Pharmacokinet (MPA enterohepatic recirculation PK)
    "12395326", // Olde Damink 2002 Hepatology (cirrhosis/TIPSS interorgan ammonia & shunt)
    "39621237", // Vilstrup 2024 Metab Brain Dis (hepatic ureagenesis vs ammonia disposal)
    "12637132", // Ong 2003 Am J Med (ammonia correlation with HE)
    "23293201", // Gundling 2013 Ann Hepatol (24/59 discordant West Haven vs ammonia)
    "17685471", // Bernal 2007 Hepatology (ALF arterial ammonia & intracranial hypertension)
    "7565971",  // Bosma 1995 N Engl J Med (UGT1A1*28 Gilbert reduced expression)
    "24151358", // Sticova 2013 World J Gastroenterol (bilirubin metabolism & cholestasis)
    "11990381", // Iyer 2002 Pharmacogenomics J (UGT1A1*28 irinotecan/SN-38 disposition)
    "20562211", // Hu 2010 Clin Cancer Res (dose-dependent UGT1A1*28 irinotecan neutropenia)
];

fn hill(x: f64, k: f64) -> f64 {
    let xp = x.max(0.0);
    if xp <= 0.0 {
        0.0
    } else {
        xp / (k + xp)
    }
}

fn moved(amount: f64, rate: f64, dt: f64) -> f64 {
    if amount <= 0.0 || rate <= 0.0 || dt <= 0.0 {
        0.0
    } else {
        amount * (-(-rate * dt).exp_m1())
    }
}

fn round4(x: f64) -> f64 {
    let v = (x * 10000.0).round() / 10000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn round6(x: f64) -> f64 {
    let v = (x * 1_000_000.0).round() / 1_000_000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn explicit_duration<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Option<f64>, D::Error> {
    f64::deserialize(d).map(Some)
}

fn default_elapsed_min() -> f64 {
    720.0 // 12 h window captures postprandial CCK & 6-12 h MPA secondary peak
}

fn default_one() -> f64 {
    1.0
}

fn default_meal_duration() -> f64 {
    30.0
}

fn default_ugt_diplotype() -> String {
    "unknown".to_string()
}

fn default_heme_prod() -> f64 {
    0.35 // ~500 umol/day (~290 mg/day) bilirubin production
}

fn default_portal_nh3_in() -> f64 {
    12.0 // umol N/min gut-derived portal ammonia flux
}

fn default_asp_pool() -> f64 {
    50000.0 // umol labile aspartate-N donor pool
}

/// Optional experimental transporter challenges. Residual activity, not
/// penetrance. Phenotype labels describe the supplied protocol, never diagnosis.
#[derive(Debug, Clone, Copy, Default, Deserialize, serde::Serialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum BsepContext {
    #[default]
    Functional,
    Pfic2Childhood,
    Bric2Episode,
}

#[derive(Debug, Clone, Copy, Default, Deserialize, serde::Serialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum Mdr3Context {
    #[default]
    Functional,
    Pfic3,
    Lpac,
    IcpPregnancy,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CanalicularTransport {
    #[serde(default = "crate::living_body::challenge_default")]
    pub active: bool,
    #[serde(default = "default_one")]
    pub bsep_activity: f64,
    #[serde(default)]
    pub bsep_context: BsepContext,
    #[serde(default)]
    pub episode_min: Option<[f64; 2]>,
    #[serde(default = "default_one")]
    pub mdr3_activity: f64,
    #[serde(default)]
    pub mdr3_context: Mdr3Context,
    #[serde(default = "default_one")]
    pub mrp2_activity: f64,
    /// Separate OATP reuptake gate, never implied by an ABCC2 loss.
    #[serde(default = "default_one")]
    pub slco1b1_activity: f64,
    #[serde(default = "default_one")]
    pub slco1b3_activity: f64,
    #[serde(default = "default_one")]
    pub sn38g_activity: f64,
}

impl Default for CanalicularTransport {
    fn default() -> Self {
        Self {
            active: true, bsep_context: BsepContext::Functional, bsep_activity: 1.,
            episode_min: None, mdr3_context: Mdr3Context::Functional, mdr3_activity: 1.,
            mrp2_activity: 1., slco1b1_activity: 1., slco1b3_activity: 1., sn38g_activity: 1.,
        }
    }
}

impl CanalicularTransport {
    fn validate(&self) -> Result<(), String> {
        for v in [self.bsep_activity, self.mdr3_activity, self.mrp2_activity,
            self.slco1b1_activity, self.slco1b3_activity, self.sn38g_activity] {
            if !v.is_finite() || !(0.0..=1.0).contains(&v) {
                return Err("transport_v2 residual activity must be finite in [0,1]".into());
            }
        }
        match (self.bsep_context, self.episode_min) {
            (BsepContext::Bric2Episode, Some([a,b])) if a >= 0.0 && a < b && b <= 4320.0 => (),
            (BsepContext::Functional | BsepContext::Pfic2Childhood, None) => (),
            _ => return Err("only bric2_episode requires episode_min [start,end) within 0..4320".into()),
        }
        if (self.bsep_context != BsepContext::Functional && self.bsep_activity == 1.0)
            || (self.mdr3_context != Mdr3Context::Functional && self.mdr3_activity == 1.0) {
            return Err("a loss context requires reduced residual activity".into());
        }
        Ok(())
    }

    fn bsep_at(&self, minute: f64) -> f64 {
        match self.episode_min {
            Some([start,end]) if minute < start || minute >= end => 1.0,
            _ => self.bsep_activity,
        }
    }
}

// Rates and reference PC/BA are synthetic. The pool is replenished from a
// counted hepatic source. Exported PC is a cumulative canalicular sink.
#[derive(Default)]
struct TransportLedger {
    salt_umol: f64,
    diverted_umol: f64,
    pc_umol: f64,
    pc_synth_umol: f64,
    pc_out_umol: f64,
    unshielded_umol: f64,
    bili_return_umol: f64,
    sn38g_out_umol: f64,
}
impl TransportLedger {
    const PC_PER_SALT: f64 = 0.2;
    const INITIAL_PC: f64 = 500.0;

    fn export(&mut self, salt: f64, activity: f64, dt: f64) {
        let add = moved((Self::INITIAL_PC - self.pc_umol).max(0.0), 0.05, dt);
        self.pc_synth_umol += add;
        self.pc_umol += add;
        let need = Self::PC_PER_SALT * salt;
        let pc = (need * activity).min(self.pc_umol);
        self.pc_umol -= pc;
        self.pc_out_umol += pc;
        self.salt_umol += salt;
        self.unshielded_umol += (need - pc).max(0.0) / Self::PC_PER_SALT;
    }

    fn residual(&self) -> f64 {
        let input = Self::INITIAL_PC + self.pc_synth_umol;
        (input - self.pc_umol - self.pc_out_umol).abs() / input
    }

    fn output(&self, t: &CanalicularTransport, minutes: f64, systemic: f64, volume: f64) -> Value {
        let pc = self.pc_out_umol;
        let ba = self.salt_umol;
        let unshielded = self.unshielded_umol;
        let ggt_pattern = if ba == 0.0 && minutes == 0.0 {
            "unobserved"
        } else if unshielded == 0.0 {
            "normal"
        } else if t.mdr3_context == Mdr3Context::Lpac || t.mdr3_context == Mdr3Context::IcpPregnancy {
            "variable"
        } else {
            "high_ggt_tendency"
        };
        json!({
            "role":"experimental_residual_activity_v1",
            "scope":"Illustrative transport flux and qualitative GGT tendency only. Context is supplied, not inferred.",
            "bsep_context":t.bsep_context, "bsep_activity":t.bsep_at(minutes),
            "mdr3_context":t.mdr3_context, "mdr3_activity":t.mdr3_activity,
            "mrp2_activity":t.mrp2_activity, "sn38g_activity":t.sn38g_activity,
            "serum_bile_acid_umol_l":systemic / volume, "distribution_volume_l":volume,
            "bsep_export_umol":ba, "basolateral_bile_acid_umol":self.diverted_umol,
            "pc_initial_umol":Self::INITIAL_PC, "pc_pool_umol":self.pc_umol,
            "pc_synth_umol":self.pc_synth_umol, "pc_export_umol":pc,
            "mdr3_pc_flux_umol_min":(minutes>0.0).then(|| pc/minutes),
            "bile_salt_to_pc_molar":(pc>0.0).then(|| ba/pc),
            "pc_to_bile_salt_molar":(ba>0.0).then(|| pc/ba),
            "unshielded_bile_salt_umol":unshielded,
            "detergent_injury_fraction":(ba>0.0).then(|| unshielded/ba),
            "ggt_pattern":ggt_pattern, "pc_relative_error":self.residual(),
            "conjugate_reuptake_umol":self.bili_return_umol,
            "sn38g_export_umol":self.sn38g_out_umol,
        })
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BiliaryHepaticInput {
    #[serde(default)]
    pub transport_v2: Option<CanalicularTransport>,
    #[serde(default)]
    pub biliary_enabled: bool,
    #[serde(default)]
    pub hepatic_detox_enabled: bool,
    /// Explicit acute assay window. Omission permits host clock binding.
    #[serde(default, deserialize_with = "explicit_duration")]
    pub elapsed_min: Option<f64>,
    /// Exposure time in hours for callers supplying the host clock directly.
    #[serde(default, deserialize_with = "explicit_duration")]
    pub horizon_hours: Option<f64>,

    // --- T2.3 Biliary Tree, CCK & Enterohepatic Drug Recirculation ---
    /// Duodenal meal fat mass (g, 0..=150; 0 suppresses nutrient fat CCK drive).
    #[serde(default)]
    pub meal_fat_g: f64,
    /// Duodenal meal protein mass (g, 0..=150).
    #[serde(default)]
    pub meal_protein_g: f64,
    /// Causal meal start time (min).
    #[serde(default)]
    pub meal_start_min: Option<f64>,
    /// Meal duodenal delivery duration (min, 1..=240, default 30).
    #[serde(default = "default_meal_duration")]
    pub meal_duration_min: f64,
    /// Independent non-nutrient water / cephalic neural GB drive [0..=1].
    #[serde(default)]
    pub water_neural_drive: f64,
    /// Cystic duct obstruction fraction o_cyst [0..=1] (1 blocks GB fill & empty, preserves direct duct).
    #[serde(default)]
    pub cystic_obstruction: f64,
    /// Common bile duct obstruction fraction o_common [0..=1] (1 blocks duct-to-gut delivery).
    #[serde(default)]
    pub common_duct_obstruction: f64,
    /// Optional causal time (min) when obstruction is released to 0.0 (B2 bounded release).
    #[serde(default)]
    pub obstruction_release_min: Option<f64>,
    /// Post-cholecystectomy state (GB volume = 0, no GB storage or EF).
    #[serde(default)]
    pub post_cholecystectomy: bool,
    /// De novo hepatic bile acid synthesis scale [0..=2] (0 for B4 closed-pool conservation).
    #[serde(default = "default_one")]
    pub bile_synthesis_scale: f64,
    /// External faecal/renal bile loss scale [0..=2] (0 for B4 closed-pool conservation).
    #[serde(default = "default_one")]
    pub bile_external_loss_scale: f64,
    /// Luminal bile/conjugate sequestrant (e.g., cholestyramine) diversion fraction [0..=1].
    #[serde(default)]
    pub sequestrant_binding_fraction: f64,
    /// Recycling drug initial plasma pulse (umol parent equivalents, 0..=5000).
    #[serde(default)]
    pub recycling_drug_dose_umol: f64,
    /// Fraction of hepatic drug clearance routed into recoverable biliary conjugate [0..=0.95].
    #[serde(default)]
    pub recycling_biliary_fraction: f64,
    /// Microbial gut deconjugation rate scale [0..=3] (0 blocks deconjugation, B3).
    #[serde(default = "default_one")]
    pub drug_deconjugation_scale: f64,
    /// Ileal re-entry uptake scale for deconjugated parent [0..=3] (0 blocks re-entry, B3).
    #[serde(default = "default_one")]
    pub drug_ileal_reuptake_scale: f64,
    /// Non-recoverable drug elimination scale [0..=2] (0 for B4 exact closed parent pool).
    #[serde(default = "default_one")]
    pub drug_external_loss_scale: f64,
    /// Optional drug-specific micellar bile solubility sensitivity a >= 0 [0..=5].
    #[serde(default)]
    pub micellar_solubilisation_a: f64,

    // --- T2.8 Hepatic Urea Cycle, Ammonia, Bilirubin & UGT1A1*28 Irinotecan ---
    /// Gut-derived portal ammonia-N input rate (umol N/min, 0..=200; default 12).
    #[serde(default = "default_portal_nh3_in")]
    pub portal_ammonia_input_umol_min: f64,
    /// Optional acute portal ammonia bolus pulse (umol N, 0..=10000; D1 tracer test).
    #[serde(default)]
    pub portal_ammonia_bolus_umol: f64,
    /// Portosystemic shunt fraction [0..=1] (1 bypasses portal flow completely, D1).
    #[serde(default)]
    pub portosystemic_shunt_fraction: f64,
    /// Hepatic arterial blood flow scale [0..=2] (0 removes arterial ammonia supply, D1).
    #[serde(default = "default_one")]
    pub hepatic_arterial_flow_scale: f64,
    /// Periportal urea cycle functional capacity [0..=2] (default 1.0).
    #[serde(default = "default_one")]
    pub periportal_urea_capacity: f64,
    /// Pericentral zone-3 glutamine-synthetase scavenging capacity [0..=2] (separate from periportal!).
    #[serde(default = "default_one")]
    pub pericentral_scavenging_capacity: f64,
    /// Initial hepatic aspartate-N donor pool (umol N, 0..=500000).
    #[serde(default = "default_asp_pool")]
    pub initial_aspartate_n_umol: f64,
    /// Causal start time for acute hepatic injury (e.g. APAP zone-3 drop; min).
    #[serde(default)]
    pub acute_injury_start_min: Option<f64>,
    /// Acute injury severity [0..=1] applied strictly after `acute_injury_start_min`.
    #[serde(default)]
    pub acute_injury_severity: f64,
    /// Independently observed clinical West Haven grade (0..=4); MUST remain None unless supplied!
    #[serde(default)]
    pub observed_west_haven_grade: Option<u8>,

    /// Explicit UGT1A1 diplotype ("*1/*1", "*1/*28", "*28/*28", "unknown"). Never inferred from sex!
    #[serde(default = "default_ugt_diplotype")]
    pub ugt1a1_diplotype: String,
    /// Heme breakdown bilirubin production rate (umol/min, 0..=20; 0 for zero-substrate D3 test).
    #[serde(default = "default_heme_prod")]
    pub heme_bilirubin_prod_umol_min: f64,
    /// Initial unconjugated bilirubin pool override (umol, 0..=2000; None = healthy baseline).
    #[serde(default)]
    pub initial_unconj_bilirubin_umol: Option<f64>,
    /// Canalicular bilirubin conjugate export obstruction [0..=1] (cholestasis D3).
    #[serde(default)]
    pub bilirubin_export_obstruction: f64,
    /// Substrate-specific impediment to SN-38 glucuronide export. A bilirubin
    /// transport defect alone is not evidence of impaired drug transport.
    #[serde(default)]
    pub sn38g_export_obstruction: f64,

    /// Irinotecan dose pulse (umol parent equivalents, 0..=5000; 0 = none).
    #[serde(default)]
    pub irinotecan_dose_umol: f64,
    /// Carboxylesterase activation scale (irinotecan -> SN-38) [0..=2] (0 blocks activation, D4).
    #[serde(default = "default_one")]
    pub sn38_activation_scale: f64,
    /// Optional explicit SN-38 UGT1A1 activity override g_SN [0.05..=2.0] (separate from g_B).
    #[serde(default)]
    pub sn38_ugt_activity_override: Option<f64>,
    /// UGT-independent comparator tracer pulse (umol, 0..=1000; zero genotype effect, D4).
    #[serde(default)]
    pub ugt_independent_tracer_umol: f64,
}

impl Default for BiliaryHepaticInput {
    fn default() -> Self {
        Self {
            transport_v2: None,
            biliary_enabled: false,
            hepatic_detox_enabled: false,
            elapsed_min: None,
            horizon_hours: None,
            meal_fat_g: 0.0,
            meal_protein_g: 0.0,
            meal_start_min: None,
            meal_duration_min: default_meal_duration(),
            water_neural_drive: 0.0,
            cystic_obstruction: 0.0,
            common_duct_obstruction: 0.0,
            obstruction_release_min: None,
            post_cholecystectomy: false,
            bile_synthesis_scale: 1.0,
            bile_external_loss_scale: 1.0,
            sequestrant_binding_fraction: 0.0,
            recycling_drug_dose_umol: 0.0,
            recycling_biliary_fraction: 0.0,
            drug_deconjugation_scale: 1.0,
            drug_ileal_reuptake_scale: 1.0,
            drug_external_loss_scale: 1.0,
            micellar_solubilisation_a: 0.0,
            portal_ammonia_input_umol_min: default_portal_nh3_in(),
            portal_ammonia_bolus_umol: 0.0,
            portosystemic_shunt_fraction: 0.0,
            hepatic_arterial_flow_scale: 1.0,
            periportal_urea_capacity: 1.0,
            pericentral_scavenging_capacity: 1.0,
            initial_aspartate_n_umol: default_asp_pool(),
            acute_injury_start_min: None,
            acute_injury_severity: 0.0,
            observed_west_haven_grade: None,
            ugt1a1_diplotype: default_ugt_diplotype(),
            heme_bilirubin_prod_umol_min: default_heme_prod(),
            initial_unconj_bilirubin_umol: None,
            bilirubin_export_obstruction: 0.0,
            sn38g_export_obstruction: 0.0,
            irinotecan_dose_umol: 0.0,
            sn38_activation_scale: 1.0,
            sn38_ugt_activity_override: None,
            ugt_independent_tracer_umol: 0.0,
        }
    }
}

pub(crate) fn parse_ugt1a1_diplotype(s: &str) -> Result<(f64, f64, &'static str), String> {
    match s.trim() {
        "*1/*1" => Ok((1.0, 1.0, "*1/*1")),
        "*1/*28" => Ok((0.68, 0.65, "*1/*28")),
        "*28/*28" => Ok((0.30, 0.32, "*28/*28")),
        "unknown" | "" => Ok((1.0, 1.0, "unknown")),
        pair if pair.split('/').count()==2 && pair.split('/').all(|v|
            matches!(v,"*1"|"*36"|"*28"|"*6"|"*27"|"*37"|"*80+*28"|"*80+*37")) =>
            Ok(match pair.split('/').filter(|s|!matches!(*s,"*1"|"*36")).count(){
                0=>(1.,1.,"normal_function_proxy"),
                1=>(0.68,0.65,"intermediate_function_proxy"),
                _=>(0.30,0.32,"poor_function_proxy"),
            }),
        other => Err(format!(
            "biliary_and_hepatic_detox.ugt1a1_diplotype '{other}' is unsupported (expected *1/*1, *1/*28, *28/*28, or unknown)"
        )),
    }
}

impl BiliaryHepaticInput {
    /// A specific assay clock wins. The acute transport and nitrogen
    /// protocols are defined for at most 72 hours.
    pub fn bind_host_hours(&mut self, hours: f64) {
        if self.elapsed_min.is_none() && self.horizon_hours.is_none() {
            self.horizon_hours = Some(hours.clamp(0., 72.));
        }
    }

    fn duration_min(&self) -> f64 {
        self.elapsed_min.or_else(|| self.horizon_hours.map(|h| h * 60.))
            .unwrap_or_else(default_elapsed_min)
    }

    pub fn active_transport(&self) -> Option<&CanalicularTransport> {
        self.transport_v2.as_ref().filter(|t| t.active)
    }

    pub fn is_biliary_engaged(&self) -> bool {
        self.active_transport().is_some() || self.biliary_enabled
            || self.meal_fat_g > 0.0
            || self.meal_protein_g > 0.0
            || self.water_neural_drive > 0.0
            || self.cystic_obstruction > 0.0
            || self.common_duct_obstruction > 0.0
            || self.post_cholecystectomy
            || self.sequestrant_binding_fraction > 0.0
            || self.recycling_drug_dose_umol > 0.0
    }

    pub fn is_detox_engaged(&self) -> bool {
        self.active_transport().is_some() || self.hepatic_detox_enabled
            || self.common_duct_obstruction > 0.
            || self.initial_unconj_bilirubin_umol.is_some()
            || self.heme_bilirubin_prod_umol_min != default_heme_prod()
            || self.portal_ammonia_input_umol_min != default_portal_nh3_in()
            || self.periportal_urea_capacity != 1.
            || self.pericentral_scavenging_capacity != 1.
            || self.portal_ammonia_bolus_umol > 0.0
            || self.portosystemic_shunt_fraction > 0.0
            || self.acute_injury_severity > 0.0
            || self.observed_west_haven_grade.is_some()
            || self.ugt1a1_diplotype != "unknown"
            || self.bilirubin_export_obstruction > 0.0
            || self.sn38g_export_obstruction > 0.0
            || self.irinotecan_dose_umol > 0.0
            || self.ugt_independent_tracer_umol > 0.0
    }

    pub fn is_engaged(&self) -> bool {
        self.is_biliary_engaged() || self.is_detox_engaged()
    }

    pub fn validate(&self) -> Result<(), String> {
        let check = |v: f64, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(lo..=hi).contains(&v) {
                return Err(format!(
                    "biliary_and_hepatic_detox.{name} must be finite and within {lo}..={hi}"
                ));
            }
            Ok(())
        };
        let check_opt = |opt: Option<f64>, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if let Some(v) = opt {
                check(v, lo, hi, name)?;
            }
            Ok(())
        };
        if let Some(t) = self.active_transport() {
            t.validate()?;
        }
        check_opt(self.elapsed_min, 0.0, 4320.0, "elapsed_min")?;
        check_opt(self.horizon_hours, 0.0, 72.0, "horizon_hours")?;
        if self.elapsed_min.is_some() && self.horizon_hours.is_some() {
            return Err("specify only one biliary clock".into());
        }
        check(self.meal_fat_g, 0.0, 150.0, "meal_fat_g")?;
        check(self.meal_protein_g, 0.0, 150.0, "meal_protein_g")?;
        check_opt(self.meal_start_min, 0.0, 4320.0, "meal_start_min")?;
        check(self.meal_duration_min, 1.0, 240.0, "meal_duration_min")?;
        check(self.water_neural_drive, 0.0, 1.0, "water_neural_drive")?;
        check(self.cystic_obstruction, 0.0, 1.0, "cystic_obstruction")?;
        check(
            self.common_duct_obstruction,
            0.0,
            1.0,
            "common_duct_obstruction",
        )?;
        check_opt(
            self.obstruction_release_min,
            0.0,
            4320.0,
            "obstruction_release_min",
        )?;
        check(self.bile_synthesis_scale, 0.0, 2.0, "bile_synthesis_scale")?;
        check(
            self.bile_external_loss_scale,
            0.0,
            2.0,
            "bile_external_loss_scale",
        )?;
        check(
            self.sequestrant_binding_fraction,
            0.0,
            1.0,
            "sequestrant_binding_fraction",
        )?;
        check(
            self.recycling_drug_dose_umol,
            0.0,
            5000.0,
            "recycling_drug_dose_umol",
        )?;
        check(
            self.recycling_biliary_fraction,
            0.0,
            0.95,
            "recycling_biliary_fraction",
        )?;
        check(
            self.drug_deconjugation_scale,
            0.0,
            3.0,
            "drug_deconjugation_scale",
        )?;
        check(
            self.drug_ileal_reuptake_scale,
            0.0,
            3.0,
            "drug_ileal_reuptake_scale",
        )?;
        check(
            self.drug_external_loss_scale,
            0.0,
            2.0,
            "drug_external_loss_scale",
        )?;
        check(
            self.micellar_solubilisation_a,
            0.0,
            5.0,
            "micellar_solubilisation_a",
        )?;
        check(
            self.portal_ammonia_input_umol_min,
            0.0,
            200.0,
            "portal_ammonia_input_umol_min",
        )?;
        check(
            self.portal_ammonia_bolus_umol,
            0.0,
            10000.0,
            "portal_ammonia_bolus_umol",
        )?;
        check(
            self.portosystemic_shunt_fraction,
            0.0,
            1.0,
            "portosystemic_shunt_fraction",
        )?;
        check(
            self.hepatic_arterial_flow_scale,
            0.0,
            2.0,
            "hepatic_arterial_flow_scale",
        )?;
        check(
            self.periportal_urea_capacity,
            0.0,
            2.0,
            "periportal_urea_capacity",
        )?;
        check(
            self.pericentral_scavenging_capacity,
            0.0,
            2.0,
            "pericentral_scavenging_capacity",
        )?;
        check(
            self.initial_aspartate_n_umol,
            0.0,
            500000.0,
            "initial_aspartate_n_umol",
        )?;
        check_opt(
            self.acute_injury_start_min,
            0.0,
            4320.0,
            "acute_injury_start_min",
        )?;
        check(
            self.acute_injury_severity,
            0.0,
            1.0,
            "acute_injury_severity",
        )?;
        if let Some(g) = self.observed_west_haven_grade {
            if g > 4 {
                return Err("biliary_and_hepatic_detox.observed_west_haven_grade must be 0..=4".into());
            }
        }
        parse_ugt1a1_diplotype(&self.ugt1a1_diplotype)?;
        check(
            self.heme_bilirubin_prod_umol_min,
            0.0,
            20.0,
            "heme_bilirubin_prod_umol_min",
        )?;
        check_opt(
            self.initial_unconj_bilirubin_umol,
            0.0,
            2000.0,
            "initial_unconj_bilirubin_umol",
        )?;
        check(self.sn38g_export_obstruction, 0.0, 1.0, "sn38g_export_obstruction")?;
        check(
            self.bilirubin_export_obstruction,
            0.0,
            1.0,
            "bilirubin_export_obstruction",
        )?;
        check(
            self.irinotecan_dose_umol,
            0.0,
            5000.0,
            "irinotecan_dose_umol",
        )?;
        check(
            self.sn38_activation_scale,
            0.0,
            2.0,
            "sn38_activation_scale",
        )?;
        check_opt(
            self.sn38_ugt_activity_override,
            0.05,
            2.0,
            "sn38_ugt_activity_override",
        )?;
        check(
            self.ugt_independent_tracer_umol,
            0.0,
            1000.0,
            "ugt_independent_tracer_umol",
        )?;
        Ok(())
    }
}

#[derive(Debug, Clone, Copy)]
pub struct BiliaryHepaticContext {
    pub is_male: bool,
    pub plasma_volume_l: f64,
    pub portal_flow_ml_min: f64,
    pub liver_fibrosis_scar: f64,
    pub host_cholestyramine_occ: f64,
}

#[derive(Debug, Clone)]
pub struct BiliaryHepaticOutput {
    // Passive observation only, in µmol of steroid cores. Initial colonic
    // pool, ileal supply, portal return, faecal loss, final colonic pool.
    pub(crate) colonic_bile: Option<[f64; 5]>,
    pub active: bool,
    pub max_conservation_error: f64,
    pub json: Value,
}

fn push_unique_bp(bps: &mut Vec<f64>, t: f64, end: f64) {
    if t > 0.0 && t < end {
        bps.push(t);
    }
}

// Bilirubin amounts (umol). Conjugated pigment distributes into a plasma
// and exchangeable albumin space. Only plasma pigment can be filtered or
// taken back up. Aggregate gut + faecal recovery at the duct outlet.
// Structural motivation: Levitt & Levitt, PMCID PMC4159128. The effective
// volumes, clearance and conductance below are illustrative model priors.
const VD_RATIO: f64 = 2.;
const BASO: f64 = 0.003;
const URINARY: f64 = 0.0005; // min^-1 of plasma pool (1.2?1.5 mL/min)

#[derive(Clone, Copy, Debug)]
struct Pigment {
    free: f64,
    hepatic: f64,
    circulating: f64,
    duct_out: f64,
    urinary: f64,
    returned: f64,
}

impl Pigment {
    fn reference(vp: f64, scar: f64) -> Self {
        let source = default_heme_prod();
        let free = vp * 15. * source / (1.8 * (1. - 0.55 * scar.clamp(0., 1.)) - source);
        let hepatic = source / (0.08 + BASO * URINARY / (0.008 + URINARY));
        let circulating = VD_RATIO * hepatic * BASO / (0.008 + URINARY);
        Self { free, hepatic, circulating, duct_out: 0., urinary: 0., returned: 0. }
    }

    fn total(self) -> f64 {
        self.free + self.hepatic + self.circulating + self.duct_out + self.urinary
    }

    // Exact affine two-pool propagation for constant UGT delivery J:
    // H' = J - (a+b)H + rC, C' = bH - (r+u)C. Integrate both donor
    // amounts as well as endpoints, so the output ledger is independent.
    fn conjugates(&mut self, dt: f64, j: f64, a: f64, b: f64, r: f64) {
        let u = URINARY / VD_RATIO;
        let sum = a + b + r + u;
        let det = a * (r + u) + b * u;
        let fast = 0.5 * (sum + ((a + b - r - u).powi(2) + 4. * r * b).sqrt());
        let slow = det / fast;
        let sf = -(-fast * dt).exp_m1();
        let ss = -(-slow * dt).exp_m1();
        let propagate = |x: f64, eq: f64, slope: f64| {
            let h = (slope + fast * (x - eq)) / (fast - slow);
            let g = x - eq - h;
            let end = x - (h * ss + g * sf);
            let integral = eq * dt + h * (ss / slow) + g * (sf / fast);
            (end, integral)
        };
        let (h, c) = (self.hepatic, self.circulating);
        let (next_h, ih) = propagate(h, j * (r + u) / det, j - (a + b) * h + r * c);
        let (next_c, ic) = propagate(c, j * b / det, b * h - (r + u) * c);
        self.hepatic = next_h;
        self.circulating = next_c;
        self.duct_out += a * ih;
        self.urinary += u * ic;
        self.returned += r * ic;
    }

    fn evolve(&mut self, input: &BiliaryHepaticInput, ctx: BiliaryHepaticContext,
              activity: f64, start: f64, end: f64) {
        let vp = ctx.plasma_volume_l.max(1.5);
        let t = input.active_transport();
        let mrp2 = t.map_or(1., |x| x.mrp2_activity);
        let r = 0.004 * t.map_or(2., |x| x.slco1b1_activity + x.slco1b3_activity) / VD_RATIO;
        let prod = input.heme_bilirubin_prod_umol_min;
        let release = input.obstruction_release_min.unwrap_or(f64::INFINITY);
        let injury = input.acute_injury_start_min.unwrap_or(0.);
        let base = 1.8 * (1. - 0.55 * ctx.liver_fibrosis_scar.clamp(0., 1.));
        let mut now = start;
        while now < end {
            let mut until = end;
            let mut vmax = base * activity;
            if now < injury {
                until = until.min(injury);
            } else {
                vmax *= 1. - 0.4 * input.acute_injury_severity;
            }
            let duct = if now < release {
                until = until.min(release);
                input.common_duct_obstruction
            } else {
                0.
            };
            // Residual duct area squared (Poiseuille). Selective transport
            // loss remains after mechanical relief. Cystic obstruction alone
            // does not block the direct secretory route.
            let export = (1. - input.bilirubin_export_obstruction) * (1. - duct).powi(2);
            let a = 0.08 * mrp2 * export;
            let b = BASO + 0.035 * (1. - export);
            let conjugation = vmax * hill(self.free / vp, 15.);
            // Normal production and UGT equilibrium need just one exact
            // propagation per event. Preserve nonlinear UGT kinetics when
            // substrate, genotype or injury moves the donor off equilibrium.
            let (dt, j) = if (prod - conjugation).abs() <= 4. * f64::EPSILON * prod {
                (until - now, prod)
            } else {
                let dt = (until - now).min(0.25);
                let mid = self.free + 0.5 * dt * (prod - conjugation);
                let rate = (vmax * hill(mid / vp, 15.)).min(prod + self.free / dt);
                self.free += (prod - rate) * dt;
                (dt, rate)
            };
            self.conjugates(dt, j, a, b, r);
            now += dt;
        }
    }
}
pub fn evaluate_biliary_and_hepatic_detox(
    input: &BiliaryHepaticInput,
    ctx: BiliaryHepaticContext,
) -> BiliaryHepaticOutput {
    if !input.is_engaged() {
        let json = json!({
            "active": false,
            "role": "illustrative_mechanism",
            "parameter_revision": "synthetic_mechanism_v1",
            "as_of_min": 0.0,
            "pmids": BILIARY_HEPATIC_PMIDS,
        });
        return BiliaryHepaticOutput {
            colonic_bile: None,
            active: false,
            max_conservation_error: 0.0,
            json,
        };
    }

    let body_kg = if ctx.is_male { 75.0 } else { 63.0 };
    let vp_l = ctx.plasma_volume_l.max(1.5);
    let tbw_l = if ctx.is_male { 42.0 } else { 32.0 };
    let vh_l = if ctx.is_male { 1.55 } else { 1.30 }; // liver distribution volume
    let t_end = input.duration_min();
    let transport = input.active_transport();
    let mut ledger = TransportLedger {
        pc_umol: TransportLedger::INITIAL_PC,
        ..TransportLedger::default()
    };
    let mut systemic_ba = 0.0;

    let mut max_err = 0.0_f64;

    // ==================== PART 3.1: BILIARY & ENTEROHEPATIC CYCLING ====================
    let mut colonic_bile = None;
    let biliary_json = if input.is_biliary_engaged() {
        let cck0 = 1.5_f64; // pmol/L fasting baseline
        let tau_cck = 12.0_f64; // min
        let g_fat = 11.5_f64; // pmol/L
        let k_fat = 0.25_f64; // g/min
        let g_prot = 4.2_f64; // pmol/L
        let k_prot = 0.45_f64; // g/min

        let v_gb_fast = if input.post_cholecystectomy {
            0.0
        } else if ctx.is_male {
            32.0
        } else {
            28.0
        };
        let v_gb_max: f64 = if input.post_cholecystectomy { 0.0 } else { 55.0 };
        let mut v_gb = v_gb_fast;
        let mut v_duct = 3.5_f64;
        let v_duct_ref = 3.5_f64;
        let q_h0 = 0.45_f64; // mL/min hepatic bile secretion (~650 mL/day)

        // Conserved bile acid steroid-core inventory (~50 umol/kg -> ~3200-3750 umol; Koopman 1988)
        let total_ba_init = 50.0 * body_kg;
        let mut ba_h = 0.08 * total_ba_init;
        let mut ba_g = if input.post_cholecystectomy {
            0.0
        } else {
            0.52 * total_ba_init
        };
        let mut ba_d = if input.post_cholecystectomy {
            0.16 * total_ba_init
        } else {
            0.04 * total_ba_init
        };
        let mut ba_j = if input.post_cholecystectomy {
            0.52 * total_ba_init
        } else {
            0.12 * total_ba_init
        };
        let mut ba_i = 0.14 * total_ba_init;
        let mut ba_c = 0.06 * total_ba_init;
        let mut ba_p = 0.03 * total_ba_init;
        let mut ba_s = 0.01 * total_ba_init;
        let mut ba_faecal = 0.0_f64;
        let initial_colon = ba_c;
        let (mut to_colon, mut colon_return) = (0., 0.);
        let mut ba_renal = 0.0_f64;
        let mut ba_synth_cum = 0.0_f64;

        // Enterohepatic recycling drug pools (umol parent equivalents)
        let mut dr_plasma = input.recycling_drug_dose_umol;
        let mut dr_liver_c = 0.0_f64;
        let mut dr_gb_c = 0.0_f64;
        let mut dr_duct_c = 0.0_f64;
        let mut dr_gut_c = 0.0_f64;
        let mut dr_gut_free = 0.0_f64;
        let mut dr_portal = 0.0_f64;
        let mut dr_lost_nonrecov = 0.0_f64;
        let mut dr_lost_stool = 0.0_f64;
        let mut dr_returned_cum = 0.0_f64;
        let mut dr_auc_umol_min = 0.0_f64;

        let mut cck = cck0;
        let mut peak_cck = cck0;
        let mut min_v_gb = v_gb;
        let mut gb_fill_cum_ml = 0.0_f64;
        let mut gb_empty_cum_ml = 0.0_f64;
        let mut duct_to_gut_cum_ml = 0.0_f64;
        let mut duct_to_gut_after_rel_ml = 0.0_f64;
        let mut cholestatic_burden_umol_min = 0.0_f64;

        // Secondary peak tracking (nadir then subsequent rebound)
        let mut min_plasma_so_far = dr_plasma;
        let mut seen_nadir_time = 0.0_f64;
        let mut best_rebound_prominence = 0.0_f64;
        let mut best_rebound_time: Option<f64> = None;

        let t_meal_s = input.meal_start_min.unwrap_or(0.0);
        let t_meal_e = t_meal_s + input.meal_duration_min;
        let t_rel = input.obstruction_release_min.unwrap_or(f64::INFINITY);
        let seq_frac = input
            .sequestrant_binding_fraction
            .max(ctx.host_cholestyramine_occ)
            .clamp(0.0, 1.0);

        let mut bps = vec![0.0_f64, t_end];
        if let Some([start, end]) = transport.and_then(|t| t.episode_min) {
            push_unique_bp(&mut bps, start, t_end);
            push_unique_bp(&mut bps, end, t_end);
        }
        push_unique_bp(&mut bps, t_meal_s, t_end);
        push_unique_bp(&mut bps, t_meal_e, t_end);
        push_unique_bp(&mut bps, t_rel, t_end);
        bps.sort_by(|a, b| a.total_cmp(b));
        bps.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

        let mut cur_t = 0.0_f64;
        for &next_t in bps.iter().skip(1) {
            let seg = next_t - cur_t;
            if seg <= 0.0 {
                continue;
            }
            let steps = ((seg / 0.25).ceil() as usize).max(1);
            let dt = seg / (steps as f64);
            let bsep = transport.map_or(1.0, |t| t.bsep_at(cur_t));
            let in_meal = cur_t + 1e-12 >= t_meal_s && next_t - 1e-12 <= t_meal_e;
            let o_cyst = if cur_t + 1e-12 >= t_rel {
                0.0
            } else {
                input.cystic_obstruction
            };
            let o_comm = if cur_t + 1e-12 >= t_rel {
                0.0
            } else {
                input.common_duct_obstruction
            };
            let fat_rate = if in_meal {
                input.meal_fat_g / input.meal_duration_min
            } else {
                0.0
            };
            let prot_rate = if in_meal {
                input.meal_protein_g / input.meal_duration_min
            } else {
                0.0
            };

            for _ in 0..steps {
                // CCK relaxation
                let cck_target =
                    cck0 + g_fat * hill(fat_rate, k_fat) + g_prot * hill(prot_rate, k_prot);
                cck += -(-dt / tau_cck).exp_m1() * (cck_target - cck);
                peak_cck = peak_cck.max(cck);

                // Duct pressure feedback & basolateral reflux under obstruction
                let duct_excess = (v_duct - v_duct_ref).max(0.0);
                let q_h = q_h0 * (1.0 - 0.85 * hill(duct_excess, 8.0));
                let q_reflux = 0.04 * duct_excess;
                let q_fill = if input.post_cholecystectomy {
                    0.0
                } else {
                    q_h * 0.65 * (1.0 - o_cyst) * (1.0 - v_gb / v_gb_max).max(0.0)
                };
                let q_empty = if input.post_cholecystectomy {
                    0.0
                } else {
                    let cck_excess = (cck - cck0).max(0.0);
                    let k_e_cck = 0.045 * hill(cck_excess, 3.5);
                    let k_e_neural = 0.008 * input.water_neural_drive;
                    (k_e_cck + k_e_neural) * v_gb * (1.0 - o_cyst)
                };
                let q_out = 0.16 * v_duct * (1.0 - o_comm);

                let d_fill = (q_fill * dt).min((v_gb_max - v_gb).max(0.0));
                let d_empty = (q_empty * dt).min(v_gb);
                let d_out = (q_out * dt).min(v_duct);
                let d_reflux = (q_reflux * dt).min((v_duct - d_out).max(0.0));

                if !input.post_cholecystectomy {
                    v_gb = (v_gb + d_fill - d_empty).clamp(0.0, v_gb_max);
                    min_v_gb = min_v_gb.min(v_gb);
                }
                v_duct = (v_duct + q_h * dt - d_fill + d_empty - d_out - d_reflux).max(0.1);
                gb_fill_cum_ml += d_fill;
                gb_empty_cum_ml += d_empty;
                duct_to_gut_cum_ml += d_out;
                if cur_t + 1e-12 >= t_rel {
                    duct_to_gut_after_rel_ml += d_out;
                }

                // --- Conserved Bile Acid Steroid-Core Transfers ---
                let syn = 0.35 * input.bile_synthesis_scale * dt;
                ba_h += syn;
                ba_synth_cum += syn;

                let potential = moved(ba_h, 0.015 * (q_h / q_h0), dt);
                let ba_sec = potential * bsep;
                if let Some(t) = transport {
                    // Partition a bounded donor amount. Only a fraction of
                    // rejected canalicular flux escapes into systemic blood.
                    let diverted = 0.25 * (potential - ba_sec);
                    ba_h -= diverted;
                    ba_s += diverted;
                    ledger.diverted_umol += diverted;
                    ledger.export(ba_sec, t.mdr3_activity, dt);
                }
                let frac_to_gb = if q_h > 1e-9 {
                    (q_fill / q_h).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let ba_to_gb = ba_sec * frac_to_gb;
                let ba_to_d = ba_sec - ba_to_gb;
                let ba_gb_out = if v_gb > 1e-6 && d_empty > 0.0 {
                    ba_g * (d_empty / (v_gb + d_empty)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let ba_d_out = if v_duct > 1e-6 && d_out > 0.0 {
                    ba_d * (d_out / (v_duct + d_out)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let ba_d_reflux = if v_duct > 1e-6 && d_reflux > 0.0 {
                    (ba_d - ba_d_out).max(0.0) * (d_reflux / (v_duct + d_reflux)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let ba_j_to_i = moved(ba_j, 0.020, dt);

                // Saturable ileal uptake + passive + sequestrant diversion vs distal transit
                let k_ile_up = (0.045 / (1.0 + ba_i / 600.0) + 0.004) * (1.0 - seq_frac);
                let k_ile_col = 0.004 + 0.025 * seq_frac;
                let ba_i_out = moved(ba_i, k_ile_up + k_ile_col, dt);
                let ba_ile_portal = ba_i_out * (k_ile_up / (k_ile_up + k_ile_col));
                let ba_ile_col = ba_i_out - ba_ile_portal;

                let k_col_abs = 0.002 * (1.0 - seq_frac);
                let k_col_faec = 0.003 * input.bile_external_loss_scale;
                let ba_c_out = moved(ba_c, k_col_abs + k_col_faec, dt);
                let (ba_c_portal, ba_c_faec) = if k_col_abs + k_col_faec > 0.0 {
                    (
                        ba_c_out * (k_col_abs / (k_col_abs + k_col_faec)),
                        ba_c_out * (k_col_faec / (k_col_abs + k_col_faec)),
                    )
                } else {
                    (0.0, 0.0)
                };

                let ba_p_out = moved(ba_p, 0.25, dt);
                let ba_p_hep = ba_p_out * 0.90;
                let ba_p_sys = ba_p_out - ba_p_hep;

                let k_s_hep = 0.06;
                let k_s_ren = 0.003 * input.bile_external_loss_scale;
                let ba_s_out = moved(ba_s, k_s_hep + k_s_ren, dt);
                let ba_s_hep = ba_s_out * (k_s_hep / (k_s_hep + k_s_ren));
                let ba_s_ren = ba_s_out - ba_s_hep;

                ba_h = (ba_h - ba_sec + ba_p_hep + ba_s_hep).max(0.0);
                ba_g = (ba_g + ba_to_gb - ba_gb_out).max(0.0);
                ba_d = (ba_d + ba_to_d + ba_gb_out - ba_d_out - ba_d_reflux).max(0.0);
                ba_j = (ba_j + ba_d_out - ba_j_to_i).max(0.0);
                ba_i = (ba_i + ba_j_to_i - ba_ile_portal - ba_ile_col).max(0.0);
                ba_c = (ba_c + ba_ile_col - ba_c_portal - ba_c_faec).max(0.0);
                ba_p = (ba_p + ba_ile_portal + ba_c_portal - ba_p_out).max(0.0);
                ba_s = (ba_s + ba_p_sys + ba_d_reflux - ba_s_out).max(0.0);
                ba_faecal += ba_c_faec;
                to_colon += ba_ile_col;
                colon_return += ba_c_portal;
                ba_renal += ba_s_ren;

                cholestatic_burden_umol_min += (ba_s - 0.01 * total_ba_init).max(0.0) * dt;

                // --- Enterohepatic Drug Recirculation (exact parent equivalents) ---
                if input.recycling_drug_dose_umol > 0.0 {
                    let k_elim_recov = 0.008 * input.recycling_biliary_fraction;
                    let k_elim_nonrecov =
                        0.008 * (1.0 - input.recycling_biliary_fraction) * input.drug_external_loss_scale;
                    let dr_p_out = moved(dr_plasma, k_elim_recov + k_elim_nonrecov, dt);
                    let (dr_to_hep, dr_to_nonrecov) = if k_elim_recov + k_elim_nonrecov > 0.0 {
                        (
                            dr_p_out * (k_elim_recov / (k_elim_recov + k_elim_nonrecov)),
                            dr_p_out * (k_elim_nonrecov / (k_elim_recov + k_elim_nonrecov)),
                        )
                    } else {
                        (0.0, 0.0)
                    };

                    let dr_h_sec = moved(dr_liver_c, 0.04 * (q_h / q_h0), dt);
                    let dr_to_gb = dr_h_sec * frac_to_gb;
                    let dr_to_duct = dr_h_sec - dr_to_gb;

                    let dr_gb_out = if v_gb > 1e-6 && d_empty > 0.0 {
                        dr_gb_c * (d_empty / (v_gb + d_empty)).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    let dr_d_out = if v_duct > 1e-6 && d_out > 0.0 {
                        dr_duct_c * (d_out / (v_duct + d_out)).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };

                    // Microbial deconjugation vs stool washout / sequestrant
                    let k_deconj = 0.022 * input.drug_deconjugation_scale * (1.0 - seq_frac);
                    let k_conj_stool =
                        (0.003 + 0.04 * seq_frac) * input.drug_external_loss_scale;
                    let dr_gc_out = moved(dr_gut_c, k_deconj + k_conj_stool, dt);
                    let (dr_deconj, dr_gc_stool) = if k_deconj + k_conj_stool > 0.0 {
                        (
                            dr_gc_out * (k_deconj / (k_deconj + k_conj_stool)),
                            dr_gc_out * (k_conj_stool / (k_deconj + k_conj_stool)),
                        )
                    } else {
                        (0.0, 0.0)
                    };

                    // Free luminal parent ileal re-entry vs stool loss
                    let k_reup = 0.035 * input.drug_ileal_reuptake_scale * (1.0 - seq_frac);
                    let k_free_stool =
                        (0.004 + 0.04 * seq_frac) * input.drug_external_loss_scale;
                    let dr_gf_out = moved(dr_gut_free, k_reup + k_free_stool, dt);
                    let (dr_reup, dr_gf_stool) = if k_reup + k_free_stool > 0.0 {
                        (
                            dr_gf_out * (k_reup / (k_reup + k_free_stool)),
                            dr_gf_out * (k_free_stool / (k_reup + k_free_stool)),
                        )
                    } else {
                        (0.0, 0.0)
                    };

                    let dr_port_return = moved(dr_portal, 0.25, dt);

                    dr_plasma = (dr_plasma - dr_p_out + dr_port_return).max(0.0);
                    dr_liver_c = (dr_liver_c + dr_to_hep - dr_h_sec).max(0.0);
                    dr_gb_c = (dr_gb_c + dr_to_gb - dr_gb_out).max(0.0);
                    dr_duct_c = (dr_duct_c + dr_to_duct + dr_gb_out - dr_d_out).max(0.0);
                    dr_gut_c = (dr_gut_c + dr_d_out - dr_deconj - dr_gc_stool).max(0.0);
                    dr_gut_free = (dr_gut_free + dr_deconj - dr_reup - dr_gf_stool).max(0.0);
                    dr_portal = (dr_portal + dr_reup - dr_port_return).max(0.0);
                    dr_lost_nonrecov += dr_to_nonrecov;
                    dr_lost_stool += dr_gc_stool + dr_gf_stool;
                    dr_returned_cum += dr_port_return;
                    dr_auc_umol_min += dr_plasma * dt;

                    if dr_plasma < min_plasma_so_far {
                        min_plasma_so_far = dr_plasma;
                        seen_nadir_time = cur_t + dt;
                    } else if cur_t > seen_nadir_time + 5.0 {
                        let prom = dr_plasma - min_plasma_so_far;
                        if prom > best_rebound_prominence {
                            best_rebound_prominence = prom;
                            best_rebound_time = Some(cur_t + dt);
                        }
                    }
                }
                cur_t += dt;
            }
        }

        systemic_ba = ba_s;
        let ba_total_now =
            ba_h + ba_g + ba_d + ba_j + ba_i + ba_c + ba_p + ba_s + ba_faecal + ba_renal;
        let ba_scale = (total_ba_init + ba_synth_cum).max(1.0);
        let ba_residual = (ba_total_now - (total_ba_init + ba_synth_cum)).abs();
        let ba_rel_residual = ba_residual / ba_scale;
        let dr_total_now = dr_plasma
            + dr_liver_c
            + dr_gb_c
            + dr_duct_c
            + dr_gut_c
            + dr_gut_free
            + dr_portal
            + dr_lost_nonrecov
            + dr_lost_stool;
        let dr_scale = input.recycling_drug_dose_umol.max(1.0);
        let dr_residual = (dr_total_now - input.recycling_drug_dose_umol).abs();
        let dr_rel_residual = dr_residual / dr_scale;
        max_err = max_err.max(ba_rel_residual).max(dr_rel_residual);

        let gb_ef_pct: Option<f64> = if input.post_cholecystectomy || v_gb_fast <= 0.0 {
            None
        } else {
            Some(((v_gb_fast - min_v_gb) / v_gb_fast * 100.0).clamp(0.0, 100.0))
        };
        colonic_bile = Some([initial_colon, to_colon, colon_return, ba_faecal, ba_c]);
        let cb_mmol_l = ba_j / 250.0; // proximal luminal bile acid conc proxy (mM)
        let cb0_mmol_l = (0.12 * total_ba_init) / 250.0;
        let k_dis_mult = if input.micellar_solubilisation_a > 0.0 {
            (1.0 + input.micellar_solubilisation_a * hill(cb_mmol_l, 5.0))
                / (1.0 + input.micellar_solubilisation_a * hill(cb0_mmol_l, 5.0))
        } else {
            1.0
        };

        json!({
            "active": true,
            "cck_final_pmol_l": round4(cck),
            "cck_peak_pmol_l": round4(peak_cck),
            "cck_nutrient_increment_pmol_l": round4((peak_cck - cck0).max(0.0)),
            "gb_volume_final_ml": round4(v_gb),
            "gb_volume_min_ml": round4(min_v_gb),
            "gb_ejection_fraction_pct": gb_ef_pct.map(round4),
            "gb_fill_cum_ml": round4(gb_fill_cum_ml),
            "gb_empty_cum_ml": round4(gb_empty_cum_ml),
            "duct_to_gut_cum_ml": round4(duct_to_gut_cum_ml),
            "duct_to_gut_after_release_ml": round4(duct_to_gut_after_rel_ml),
            "bile_synthesised_umol":ba_synth_cum,
            "bile_acid_systemic_umol": round4(ba_s),
            "bile_acid_faecal_lost_umol": round4(ba_faecal),
            "cholestatic_burden_umol_min": round4(cholestatic_burden_umol_min),
            "micellar_dissolution_mult": round6(k_dis_mult),
            "recycling_drug": {
                "plasma_final_umol": round6(dr_plasma),
                "returned_to_plasma_umol": round6(dr_returned_cum),
                "stool_lost_umol": round6(dr_lost_stool),
                "plasma_auc_umol_min": round4(dr_auc_umol_min),
                "secondary_peak_detected": best_rebound_prominence > 1e-4 * input.recycling_drug_dose_umol.max(1.0),
                "secondary_peak_time_min": best_rebound_time.map(round4),
                "secondary_peak_prominence_umol": round6(best_rebound_prominence),
            },
            "conservation": {
                "bile_core_residual_umol": ba_residual,
                "drug_parent_equiv_residual_umol": dr_residual,
            }
        })
    } else {
        json!({ "active": false })
    };

    // ==================== PART 3.2: HEPATIC UREA, AMMONIA, BILIRUBIN & UGT1A1 ====================
    let detox_json = if input.is_detox_engaged() {
        let (g_b, g_sn_default, diplotype_norm) =
            parse_ugt1a1_diplotype(&input.ugt1a1_diplotype).unwrap_or((1.0, 1.0, "unknown"));
        let g_sn = input.sn38_ugt_activity_override.unwrap_or(g_sn_default);

        use urea::Nitrogen as Dd;

        // Nitrogen ledger pools (umol N) — explicit, rate-independent initial conditions so
        // 0 -> 1e-9 on portal ammonia rate or bolus is strictly C0 continuous at t=0 and t>0!
        const DT_DETOX: f64 = 0.25;
        let q_portal_l_min = (ctx.portal_flow_ml_min / 1000.0).clamp(0.4, 2.2);
        let q_art_0 = 0.35_f64;
        let q_art_l_min = q_art_0 * input.hepatic_arterial_flow_scale;
        let v_portal_l = 0.6_f64;

        // Local assay references: 30 umol/L ammonia and 5 mmol/L urea.
        // The original turnover comparator (PMID 1325313) concerns daily
        // nitrogen, not a GFR-dependent clearance. Formation precedes
        // clearance within each step, so these are not exact fixed points.
        let n_sys_0 = 30.0 * vp_l;
        let f_art_0_rate = moved(n_sys_0, q_art_0 / vp_l, DT_DETOX) / DT_DETOX;
        let musc_0 = moved(n_sys_0, 0.025, DT_DETOX);
        let ren_nh4_0 = moved((n_sys_0 - musc_0).max(0.0), 0.015, DT_DETOX);
        let out_sys_0_rate = f_art_0_rate + (musc_0 + ren_nh4_0) / DT_DETOX;
        let k_spill_0 = (q_portal_l_min + q_art_0) / vh_l;
        let n_liv_0 = out_sys_0_rate / k_spill_0;
        let c_liv_0 = n_liv_0 / vh_l;
        let scav_0_rate = 0.08 * n_liv_0;

        let mut n_portal = Dd::from_f64(45.0 * v_portal_l + input.portal_ammonia_bolus_umol);
        let mut n_liver_nh3 = Dd::from_f64(n_liv_0);
        let mut n_liver_asp = Dd::from_f64(input.initial_aspartate_n_umol);
        let mut n_sys_nh3 = Dd::from_f64(n_sys_0);
        let mut n_muscle_gln = Dd::from_f64(12000.0_f64);
        let mut pool = urea::Pool::new(5.0, tbw_l);
        let mut n_urine_nh4 = Dd::default();
        let n_initial_total = n_portal
            .add(n_liver_nh3)
            .add(n_liver_asp)
            .add(n_sys_nh3)
            .add(n_muscle_gln)
            .add(pool.retained_n());
        let mut n_input_cum = Dd::default();
        let mut n_portal_delivered_to_liver = 0.0_f64;
        let mut n_portal_shunted = 0.0_f64;
        let mut urea_molecules_formed_umol = 0.0_f64;
        let mut brain_nh3_index = 0.0_f64;
        let mut peak_art_nh3_umol_l = n_sys_nh3.val() / vp_l;

        // Basal whole-body amino-N turnover balanced against resting renal urea clearance
        // Exact 1 NH3-N + 1 Asp-N -> 2 Urea-N atom balance holds at every substep!
        let v_urea_0 = 0.5 * (pool.loss_umol_n(DT_DETOX) / DT_DETOX);
        let hill_nh3_0 = hill(c_liv_0, 45.0);
        let hill_asp_0 = hill(default_asp_pool() / vh_l, 200.0);
        let vmax_urea_base = v_urea_0 / (hill_nh3_0 * hill_asp_0);
        let basal_aa_nh3_rate =
            (v_urea_0 + scav_0_rate + out_sys_0_rate - f_art_0_rate - default_portal_nh3_in())
                .max(0.0);
        let basal_aa_asp_rate = v_urea_0;

        // Start from the same steady stocks as the resting readout.
        let mut pigment = Pigment::reference(vp_l, ctx.liver_fibrosis_scar);
        if let Some(u) = input.initial_unconj_bilirubin_umol {
            pigment.free = u;
            if u == 0. {
                pigment.hepatic = 0.;
                pigment.circulating = 0.;
            }
        }
        let bili_init_total = pigment.total();
        let bili_prod_cum = input.heme_bilirubin_prod_umol_min * t_end;
        pigment.evolve(input, ctx, g_b, 0., t_end);
        ledger.bili_return_umol = pigment.returned;

        // Irinotecan / SN-38 / SN-38G pools (umol parent equivalents)
        let mut irino = input.irinotecan_dose_umol;
        let mut sn38 = 0.0_f64;
        let mut sn38g_hep = 0.0_f64;
        let mut sn38g_gut = 0.0_f64;
        let mut sn38_lost_other = 0.0_f64;
        let mut sn38_stool = 0.0_f64;
        let mut sn38_auc_umol_min = 0.0_f64;
        let mut marrow_stress_index = 0.0_f64;
        let mut ugt_indep = input.ugt_independent_tracer_umol;
        let mut ugt_indep_lost = 0.0_f64;
        let mut ugt_indep_auc = 0.0_f64;

        let t_inj = input.acute_injury_start_min.unwrap_or(0.0);
        let mut bps = vec![0.0_f64, t_end];
        push_unique_bp(&mut bps, t_inj, t_end);
        bps.sort_by(|a, b| a.total_cmp(b));
        bps.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

        let reserve_base = (1.0 - 0.55 * ctx.liver_fibrosis_scar.clamp(0.0, 1.0)).clamp(0.25, 1.0);
        let mut cur_t = 0.0_f64;
        for &next_t in bps.iter().skip(1) {
            let seg = next_t - cur_t;
            if seg <= 0.0 {
                continue;
            }
            let inj_now = if cur_t + 1e-12 >= t_inj {
                input.acute_injury_severity
            } else {
                0.0
            };
            let periportal_eff =
                (input.periportal_urea_capacity * reserve_base * (1.0 - 0.5 * inj_now)).max(0.0);
            let pericentral_eff =
                (input.pericentral_scavenging_capacity * (1.0 - 0.85 * inj_now)).max(0.0);
            let ugt_reserve = (reserve_base * (1.0 - 0.4 * inj_now)).max(0.05);

            let full_steps = (seg / DT_DETOX).floor() as usize;
            let rem_dt = seg - (full_steps as f64) * DT_DETOX;
            let total_steps = full_steps + usize::from(rem_dt > 1e-12);
            for step_i in 0..total_steps {
                let dt = if step_i < full_steps {
                    DT_DETOX
                } else {
                    rem_dt
                };
                // --- 1) Nitrogen & Urea Cycle (exact 1 NH3-N + 1 Asp-N -> 2 Urea-N, double-double exact) ---
                let n_liv_pre = n_liver_nh3.val().max(0.0);
                let c_nh3_pre = n_liv_pre / vh_l;
                let c_asp_pre = n_liver_asp.val().max(0.0) / vh_l;

                let gut_in = input.portal_ammonia_input_umol_min * dt;
                let basal_nh3_in = basal_aa_nh3_rate * dt;
                let basal_asp_in = basal_aa_asp_rate * dt;
                n_portal.add_f64(gut_in);
                n_liver_nh3.add_f64(basal_nh3_in);
                n_liver_asp.add_f64(basal_asp_in);
                n_input_cum.add_f64(gut_in);
                n_input_cum.add_f64(basal_nh3_in);
                n_input_cum.add_f64(basal_asp_in);

                let f_n_port = moved(n_portal.val().max(0.0), q_portal_l_min / v_portal_l, dt);
                let bypass = input.portosystemic_shunt_fraction * f_n_port;
                let deliv = f_n_port - bypass;
                n_portal.add_f64(-bypass);
                n_portal.add_f64(-deliv);
                n_sys_nh3.add_f64(bypass);
                n_liver_nh3.add_f64(deliv);
                n_portal_shunted += bypass;
                n_portal_delivered_to_liver += deliv;

                // Hepatic arterial ammonia supply
                let f_art = if q_art_l_min > 0.0 {
                    moved(n_sys_nh3.val().max(0.0), q_art_l_min / vp_l, dt)
                } else {
                    0.0
                };
                n_sys_nh3.add_f64(-f_art);
                n_liver_nh3.add_f64(f_art);

                // Competing periportal ureagenesis, pericentral glutamine scavenging, and hepatic
                // venous spillover integrated via exact exponential Rosenbrock/steady-state update:
                // hold the competing rates fixed over this substep.
                let k_urea = periportal_eff
                    * vmax_urea_base
                    * hill(c_asp_pre, 200.0)
                    / (vh_l * (c_nh3_pre + 45.0));
                let k_scav = 0.08 * pericentral_eff;
                let k_spill = (q_portal_l_min * (1.0 - input.portosystemic_shunt_fraction)
                    + q_art_l_min)
                    / vh_l;
                let k_all = k_urea + k_scav + k_spill;
                let (v_urea, to_gln, to_sys) = if k_all > 0.0 && dt > 0.0 {
                    let inflow_step = basal_nh3_in + deliv + f_art;
                    let n_ss = (inflow_step / dt) / k_all;
                    let exp_decay = -(-k_all * dt).exp_m1();
                    let out_total = (inflow_step + (n_liv_pre - n_ss) * exp_decay)
                        .clamp(0.0, n_liver_nh3.val().max(0.0));
                    let vu = (out_total * (k_urea / k_all)).min(n_liver_asp.val().max(0.0));
                    let tg = out_total * (k_scav / k_all);
                    let ts = out_total * (k_spill / k_all);
                    (vu, tg, ts)
                } else {
                    (0.0, 0.0, 0.0)
                };
                n_liver_nh3.add_f64(-v_urea);
                n_liver_nh3.add_f64(-to_gln);
                n_liver_nh3.add_f64(-to_sys);
                n_liver_asp.add_f64(-v_urea);
                n_muscle_gln.add_f64(to_gln);
                n_sys_nh3.add_f64(to_sys);
                urea_molecules_formed_umol += v_urea;

                // Muscle glutamine buffering & renal NH4+ / urea excretion
                let sys_pos = n_sys_nh3.val().max(0.0);
                let musc_buf = moved(sys_pos, 0.025, dt);
                let ren_nh4 = moved((sys_pos - musc_buf).max(0.0), 0.015, dt);
                n_sys_nh3.add_f64(-musc_buf);
                n_sys_nh3.add_f64(-ren_nh4);
                n_muscle_gln.add_f64(musc_buf);
                n_urine_nh4.add_f64(ren_nh4);

                // v_urea has already been debited from both hepatic donors.
                pool = pool.advance(v_urea, dt);

                let art_nh3_umol_l = n_sys_nh3.val() / vp_l;
                peak_art_nh3_umol_l = peak_art_nh3_umol_l.max(art_nh3_umol_l);
                let br_target = hill((art_nh3_umol_l - 45.0).max(0.0), 60.0);
                brain_nh3_index += -(-dt / 180.0).exp_m1() * (br_target - brain_nh3_index);

                // --- 3) Irinotecan -> SN-38 -> SN-38G (UGT1A1*28) ---
                if input.irinotecan_dose_umol > 0.0 {
                    let k_act = 0.006 * input.sn38_activation_scale;
                    let k_ir_other = 0.004;
                    let ir_out = moved(irino, k_act + k_ir_other, dt);
                    let to_sn38 = ir_out * (k_act / (k_act + k_ir_other));
                    let ir_lost = ir_out - to_sn38;
                    irino -= ir_out;
                    sn38 += to_sn38;
                    sn38_lost_other += ir_lost;

                    let k_sn_ugt = 0.018 * ugt_reserve * g_sn / (1.0 + (sn38 / vp_l) / 40.0);
                    let k_sn_other = 0.003;
                    let sn_out = moved(sn38, k_sn_ugt + k_sn_other, dt);
                    let to_sng = sn_out * (k_sn_ugt / (k_sn_ugt + k_sn_other));
                    let sn_other = sn_out - to_sng;
                    sn38 -= sn_out;
                    sn38g_hep += to_sng;
                    sn38_lost_other += sn_other;

                    // Intrinsic transporter capacity and selective SN-38G obstruction.
                    // Bilirubin obstruction has no effect on this substrate.
                    let gate = transport.map_or(1.0, |t| t.sn38g_activity)
                        * (1.0 - input.sn38g_export_obstruction);
                    let sng_bile = moved(sn38g_hep, 0.03 * gate, dt);
                    ledger.sn38g_out_umol += sng_bile;
                    sn38g_hep -= sng_bile;
                    sn38g_gut += sng_bile;

                    let k_sng_dec = 0.006;
                    let k_sng_stool = 0.012;
                    let sng_g_out = moved(sn38g_gut, k_sng_dec + k_sng_stool, dt);
                    let sng_back = sng_g_out * (k_sng_dec / (k_sng_dec + k_sng_stool));
                    let sng_stl = sng_g_out - sng_back;
                    sn38g_gut -= sng_g_out;
                    sn38 += sng_back;
                    sn38_stool += sng_stl;

                    sn38_auc_umol_min += sn38 * dt;
                    let m_target = hill(sn38_auc_umol_min / 2500.0, 1.0);
                    marrow_stress_index += -(-dt / 120.0).exp_m1() * (m_target - marrow_stress_index);
                }

                // UGT-independent comparator tracer (strictly independent of UGT1A1 genotype!)
                if input.ugt_independent_tracer_umol > 0.0 {
                    let u_out = moved(ugt_indep, 0.008, dt);
                    ugt_indep -= u_out;
                    ugt_indep_lost += u_out;
                    ugt_indep_auc += ugt_indep * dt;
                }
            }
            cur_t = next_t;
        }

        // Double-double exact total & separate absolute + relative nitrogen closure
        let n_final_total = n_portal
            .add(n_liver_nh3)
            .add(n_liver_asp)
            .add(n_sys_nh3)
            .add(n_muscle_gln)
            .add(pool.retained_n())
            .add(pool.urinary_n())
            .add(n_urine_nh4);
        let n_expected_total = n_initial_total.add(n_input_cum);
        let n_scale = n_expected_total.val().max(1.0);
        let n_residual = n_final_total.sub(n_expected_total).val().abs();
        let n_rel_residual = n_residual / n_scale;

        let bili_final_total = pigment.total();
        let bili_scale = (bili_init_total + bili_prod_cum).max(1.0);
        let bili_residual = (bili_final_total - (bili_init_total + bili_prod_cum)).abs();
        let bili_rel_residual = bili_residual / bili_scale;

        let sn38_total = irino + sn38 + sn38g_hep + sn38g_gut + sn38_lost_other + sn38_stool;
        let sn38_scale = input.irinotecan_dose_umol.max(1.0);
        let sn38_residual = (sn38_total - input.irinotecan_dose_umol).abs();
        let sn38_rel_residual = sn38_residual / sn38_scale;
        let ugt_indep_res = (ugt_indep + ugt_indep_lost - input.ugt_independent_tracer_umol).abs();
        let ugt_indep_rel = ugt_indep_res / input.ugt_independent_tracer_umol.max(1.0);

        max_err = max_err
            .max(n_residual)
            .max(n_rel_residual)
            .max(bili_residual)
            .max(bili_rel_residual)
            .max(sn38_residual)
            .max(sn38_rel_residual)
            .max(ugt_indep_res)
            .max(ugt_indep_rel);

        let art_nh3_umol_l = n_sys_nh3.val() / vp_l;
        let urea_mmol_l = pool.concentration_mmol_l(tbw_l);
        let unconj_umol_l = pigment.free / vp_l;
        let conj_umol_l = pigment.circulating / (VD_RATIO * vp_l);
        let total_bili_umol_l = unconj_umol_l + conj_umol_l;

        json!({
            "active": true,
            "nitrogen_and_ammonia": {
                "arterial_ammonia_umol_l": round4(art_nh3_umol_l),
                "peak_arterial_ammonia_umol_l": round4(peak_art_nh3_umol_l),
                "urea_mmol_l": round6(urea_mmol_l),
                "urea_formed_umol_molecules": round4(urea_molecules_formed_umol),
                "portal_n_delivered_to_liver_umol": round4(n_portal_delivered_to_liver),
                "portal_n_shunted_umol": round4(n_portal_shunted),
                "brain_ammonia_exposure_index": round6(brain_nh3_index),
                "west_haven_grade": input.observed_west_haven_grade,
                "encephalopathy_guardrail_note": if input.observed_west_haven_grade.is_some() {
                    "Independently supplied ordinal West Haven observation; ammonia chemistry is unaffected."
                } else {
                    "Unavailable: no ammonia-only West Haven classifier (Gundling 2013 PMID 23293201: 24/59 discordant)."
                },
            },
            "bilirubin_and_ugt1a1": {
                "ugt1a1_diplotype": diplotype_norm,
                "g_bilirubin_activity": round4(g_b),
                "unconjugated_bilirubin_umol_l": round4(unconj_umol_l),
                "conjugated_bilirubin_umol_l": round4(conj_umol_l),
                "hepatic_conjugated_bilirubin_umol": round4(pigment.hepatic),
                "duct_export_umol": pigment.duct_out,
                "urinary_export_umol": pigment.urinary,
                "initial_umol": bili_init_total,
                "production_umol": bili_prod_cum,
                "unconjugated_umol": pigment.free,
                "exchangeable_conjugated_umol": pigment.circulating,
                "hepatic_conjugated_umol": pigment.hepatic,
                "total_bilirubin_umol_l": round4(total_bili_umol_l),
                "total_bilirubin_mg_dl": round4(total_bili_umol_l / 17.1),
                "clinical_jaundice_declared": Value::Null,
            },
            "irinotecan_sn38": {
                "g_sn38_activity": round4(g_sn),
                "sn38_free_final_umol": round6(sn38),
                "sn38_free_auc_umol_min": round4(sn38_auc_umol_min),
                "sn38g_hepatic_umol": round6(sn38g_hep),
                "marrow_stress_index": round6(marrow_stress_index),
                "ugt_independent_tracer_auc_umol_min": round4(ugt_indep_auc),
            },
            "conservation": {
                "nitrogen_residual_umol_n": n_residual,
                "absolute_nitrogen_residual_umol": n_residual,
                "relative_nitrogen_residual": n_rel_residual,
                "bilirubin_residual_umol": bili_residual,
                "irinotecan_sn38_residual_umol": sn38_residual,
                "ugt_independent_residual_umol": ugt_indep_res,
            }
        })
    } else {
        json!({ "active": false })
    };

    if transport.is_some() {
        max_err = max_err.max(ledger.residual());
    }
    let mut json = json!({
        "active": true,
        "role": "illustrative_mechanism",
        "parameter_revision": "synthetic_mechanism_v1",
        "as_of_min": round4(t_end),
        "subject_sex": if ctx.is_male { "male_ref" } else { "female_ref" },
        "biliary": biliary_json,
        "hepatic_detox": detox_json,
        "max_conservation_error": max_err,
        "pmids": BILIARY_HEPATIC_PMIDS,
    });

    if let Some(t) = transport {
        json["transport_v2"] = ledger.output(t, t_end, systemic_ba, vp_l);
    }
    BiliaryHepaticOutput {
        colonic_bile,
        active: true,
        max_conservation_error: max_err,
        json,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ctx(is_male: bool) -> BiliaryHepaticContext {
        BiliaryHepaticContext {
            is_male,
            plasma_volume_l: if is_male { 3.1 } else { 2.6 },
            portal_flow_ml_min: 1050.0,
            liver_fibrosis_scar: 0.0,
            host_cholestyramine_occ: 0.0,
        }
    }

    #[test]
    fn common_duct_pressure_and_exact_pigment_balance() {
        for male in [false, true] {
            let host = ctx(male);
            let reference = Pigment::reference(host.plasma_volume_l, 0.);
            let mut prior = [0.; 4];
            for obstruction in [0., 0.4, 0.7, 0.95, 1.] {
                let mut input = BiliaryHepaticInput {
                    common_duct_obstruction: obstruction,
                    hepatic_detox_enabled: true,
                    ..Default::default()
                };
                input.bind_host_hours(24.);
                assert_eq!(input.duration_min(), 1440.);
                let mut previous = 0.;
                for (i, hour) in [6., 24., 48., 72.].iter().enumerate() {
                    let mut p = reference;
                    p.evolve(&input, host, 1., 0., hour * 60.);
                    assert!((p.total() - reference.total() - hour * 60. * 0.35).abs() < 1e-10);
                    assert_eq!(p.free, reference.free);
                    if obstruction == 0. {
                        assert!((p.circulating - reference.circulating).abs() < 1e-13);
                    } else {
                        assert!(p.circulating > previous);
                    }
                    assert!(p.circulating > prior[i]);
                    if obstruction == 1. { assert_eq!(p.duct_out, 0.); }
                    previous = p.circulating;
                    prior[i] = p.circulating;
                }
                input.obstruction_release_min = Some(1321.125);
                let mut direct = reference;
                direct.evolve(&input, host, 1., 0., 4320.);
                for step in [60., 30., 15.] {
                    let mut split = reference;
                    for i in 0..(4320. / step) as usize {
                        split.evolve(&input, host, 1., i as f64 * step, (i+1) as f64 * step);
                    }
                    assert!((direct.circulating - split.circulating).abs() < 1e-10);
                    assert!((direct.duct_out - split.duct_out).abs() < 1e-9);
                    assert!((direct.urinary - split.urinary).abs() < 1e-9);
                }
                if obstruction > 0. { assert!(direct.circulating < previous); }
            }
        }
    }

    #[test]
    fn clock_binding_preserves_explicit_assay_and_ammonia_mass() {
        for male in [false, true] {
            let mut input = BiliaryHepaticInput {
                portosystemic_shunt_fraction: 0.65, ..Default::default()
            };
            input.bind_host_hours(6.);
            let a = evaluate_biliary_and_hepatic_detox(&input, ctx(male));
            input.horizon_hours = Some(24.);
            let b = evaluate_biliary_and_hepatic_detox(&input, ctx(male));
            assert_eq!(a.json["as_of_min"], 360.);
            assert_eq!(b.json["as_of_min"], 1440.);
            for out in [&a,&b] {
                assert!(out.json["hepatic_detox"]["conservation"]["nitrogen_residual_umol_n"]
                    .as_f64().unwrap() < 1e-10);
            }
            assert_ne!(a.json["hepatic_detox"]["nitrogen_and_ammonia"]["portal_n_shunted_umol"],
                b.json["hepatic_detox"]["nitrogen_and_ammonia"]["portal_n_shunted_umol"]);
            let mut assay = BiliaryHepaticInput { elapsed_min: Some(720.), ..Default::default() };
            assay.bind_host_hours(72.);
            assert_eq!(assay.duration_min(), 720.);
        }
    }

    #[test]
    fn b1_b2_b3_b4_biliary_and_enterohepatic_controls() {
        // B1: Zero fat/protein -> exact 0 nutrient CCK increment
        let fast = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                biliary_enabled: true,
                elapsed_min: Some(180.0),
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(fast.json["biliary"]["cck_nutrient_increment_pmol_l"], 0.0);

        let fatty = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                biliary_enabled: true,
                elapsed_min: Some(180.0),
                meal_fat_g: 40.0,
                meal_protein_g: 20.0,
                meal_start_min: Some(10.0),
                ..Default::default()
            },
            ctx(false),
        );
        assert!(fatty.json["biliary"]["cck_nutrient_increment_pmol_l"].as_f64().unwrap() > 4.0);
        assert!(fatty.json["biliary"]["gb_ejection_fraction_pct"].as_f64().unwrap() > 25.0);

        // B2: Cystic block zeros GB fill & empty while direct duct persists; common block zeros duct-to-gut
        let oc = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                biliary_enabled: true,
                elapsed_min: Some(180.0),
                meal_fat_g: 40.0,
                meal_start_min: Some(10.0),
                cystic_obstruction: 1.0,
                ..Default::default()
            },
            ctx(true),
        );
        assert_eq!(oc.json["biliary"]["gb_fill_cum_ml"], 0.0);
        assert_eq!(oc.json["biliary"]["gb_empty_cum_ml"], 0.0);
        assert!(oc.json["biliary"]["duct_to_gut_cum_ml"].as_f64().unwrap() > 10.0);

        let ocomm = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                biliary_enabled: true,
                elapsed_min: Some(180.0),
                meal_fat_g: 40.0,
                meal_start_min: Some(10.0),
                common_duct_obstruction: 1.0,
                ..Default::default()
            },
            ctx(true),
        );
        assert_eq!(ocomm.json["biliary"]["duct_to_gut_cum_ml"], 0.0);

        // B3 & B4: Recycling drug return vs blocked deconjugation & closed-pool conservation
        let rec = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                biliary_enabled: true,
                elapsed_min: Some(720.0),
                meal_fat_g: 45.0,
                meal_start_min: Some(360.0),
                recycling_drug_dose_umol: 100.0,
                recycling_biliary_fraction: 0.70,
                bile_synthesis_scale: 0.0,
                bile_external_loss_scale: 0.0,
                drug_external_loss_scale: 0.0,
                ..Default::default()
            },
            ctx(false),
        );
        let no_dec = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                biliary_enabled: true,
                elapsed_min: Some(720.0),
                meal_fat_g: 45.0,
                meal_start_min: Some(360.0),
                recycling_drug_dose_umol: 100.0,
                recycling_biliary_fraction: 0.70,
                drug_deconjugation_scale: 0.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert!(rec.json["biliary"]["recycling_drug"]["returned_to_plasma_umol"].as_f64().unwrap() > 10.0);
        assert_eq!(no_dec.json["biliary"]["recycling_drug"]["returned_to_plasma_umol"], 0.0);
        assert!(rec.max_conservation_error < 1e-10);
    }

    #[test]
    fn d1_d2_d3_d4_urea_ammonia_bilirubin_ugt1a1_controls() {
        // D1: Complete shunt + zero arterial flow -> zero hepatic delivery from portal bolus; exact N closure
        let shunt = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                hepatic_detox_enabled: true,
                elapsed_min: Some(120.0),
                portal_ammonia_input_umol_min: 0.0,
                portal_ammonia_bolus_umol: 500.0,
                portosystemic_shunt_fraction: 1.0,
                hepatic_arterial_flow_scale: 0.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(shunt.json["hepatic_detox"]["nitrogen_and_ammonia"]["portal_n_delivered_to_liver_umol"], 0.0);
        assert!(shunt.max_conservation_error < 1e-10);

        // D2: Same ammonia with/without West Haven grade -> identical chemistry, null when absent
        let no_wh = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                hepatic_detox_enabled: true,
                elapsed_min: Some(360.0),
                portosystemic_shunt_fraction: 0.7,
                ..Default::default()
            },
            ctx(true),
        );
        let with_wh = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                hepatic_detox_enabled: true,
                elapsed_min: Some(360.0),
                portosystemic_shunt_fraction: 0.7,
                observed_west_haven_grade: Some(2),
                ..Default::default()
            },
            ctx(true),
        );
        assert!(no_wh.json["hepatic_detox"]["nitrogen_and_ammonia"]["west_haven_grade"].is_null());
        assert_eq!(with_wh.json["hepatic_detox"]["nitrogen_and_ammonia"]["west_haven_grade"], 2);
        assert_eq!(
            no_wh.json["hepatic_detox"]["nitrogen_and_ammonia"]["arterial_ammonia_umol_l"],
            with_wh.json["hepatic_detox"]["nitrogen_and_ammonia"]["arterial_ammonia_umol_l"]
        );

        // D3 & D4: UGT1A1 *28/*28 raises unconjugated bilirubin & SN-38 AUC, zero effect on UGT-independent tracer
        let wt = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                hepatic_detox_enabled: true,
                elapsed_min: Some(720.0),
                ugt1a1_diplotype: "*1/*1".into(),
                irinotecan_dose_umol: 200.0,
                ugt_independent_tracer_umol: 100.0,
                ..Default::default()
            },
            ctx(false),
        );
        let mut28 = evaluate_biliary_and_hepatic_detox(
            &BiliaryHepaticInput {
                hepatic_detox_enabled: true,
                elapsed_min: Some(720.0),
                ugt1a1_diplotype: "*28/*28".into(),
                irinotecan_dose_umol: 200.0,
                ugt_independent_tracer_umol: 100.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert!(mut28.json["hepatic_detox"]["bilirubin_and_ugt1a1"]["unconjugated_bilirubin_umol_l"].as_f64().unwrap()
            > wt.json["hepatic_detox"]["bilirubin_and_ugt1a1"]["unconjugated_bilirubin_umol_l"].as_f64().unwrap() * 1.4);
        assert!(mut28.json["hepatic_detox"]["irinotecan_sn38"]["sn38_free_auc_umol_min"].as_f64().unwrap()
            > wt.json["hepatic_detox"]["irinotecan_sn38"]["sn38_free_auc_umol_min"].as_f64().unwrap() * 1.6);
        assert_eq!(
            mut28.json["hepatic_detox"]["irinotecan_sn38"]["ugt_independent_tracer_auc_umol_min"],
            wt.json["hepatic_detox"]["irinotecan_sn38"]["ugt_independent_tracer_auc_umol_min"]
        );
        assert!(mut28.max_conservation_error < 1e-10);
    }
}

/// Resting fluxes per minute. No meal or tracer is injected. The reference
/// hepatic bile pool turns over by BSEP and recycles the excess over de novo
/// synthesis. Solve the MRP2 / sinusoidal return loop at steady state.
pub(crate) fn resting(male: bool, scar: f64, plasma_l: f64) -> Value {
    let t = CanalicularTransport::default();
    let salt = resting_salt(male);
    let pc = salt * TransportLedger::PC_PER_SALT * t.mdr3_activity;
    let heme = default_heme_prod();
    let baseline = Pigment::reference(plasma_l, scar);
    let unconj = baseline.free / plasma_l;
    let k_return = 0.004 * (t.slco1b1_activity + t.slco1b3_activity);
    let k_can = 0.08 * t.mrp2_activity;
    let hepatic = baseline.hepatic;
    let plasma = baseline.circulating / VD_RATIO;
    let conjugated = plasma / plasma_l;
    let error = (heme - k_can * hepatic - URINARY * plasma).abs();
    json!({
        "active":true, "role":"resting_fluxes_at_reference_pool", "max_conservation_error":error,
        "biliary":{"active":true,"hepatic_bile_ml_min":0.45},
        "transport_v2":{"bsep_activity":t.bsep_activity,"mdr3_activity":t.mdr3_activity,
            "mrp2_activity":t.mrp2_activity,"bsep_export_umol_min":salt,
            "mdr3_pc_flux_umol_min":pc,"pc_to_bile_salt_molar":pc/salt,
            "mrp2_bilirubin_umol_min":k_can * hepatic,"reuptake_umol_min":k_return*plasma,
            "urinary_bilirubin_umol_min":URINARY*plasma,"heme_input_umol_min":heme},
        "hepatic_detox":{"active":true, "bilirubin_and_ugt1a1":{
            "ugt1a1_diplotype":"unknown","unconjugated_bilirubin_umol_l":unconj,
            "conjugated_bilirubin_umol_l":conjugated,"total_bilirubin_umol_l":unconj+conjugated,
            "total_bilirubin_mg_dl":(unconj+conjugated)/17.1}}
    })
}
pub(crate) fn resting_salt(male: bool) -> f64 {
    let kg = if male { 75. } else { 63. };
    0.015 * 0.08 * 50. * kg * CanalicularTransport::default().bsep_at(0.)
}

// Daily meals use the accepted duodenal stream rather than another timed
// rectangular meal. Volumes in mL, concentrations in pmol/L, acids in umol.
#[derive(Clone, Copy, Debug, serde::Serialize)]
pub(crate) struct MealBile {
    pub cck_pmol_l: f64,
    pub peak_cck_pmol_l: f64,
    pub gallbladder_ml: f64,
    pub min_gallbladder_ml: f64,
    /// Clock minutes from the start of this daily ledger.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_gallbladder_min: Option<f64>,
    #[serde(skip)]
    fast_cck: f64,
    pub duodenal_bile_acid_rel: f64,
    pub hepatic_umol: f64,
    pub gallbladder_umol: f64,
    pub duodenal_umol: f64,
    pub intestinal_umol: f64,
    pub faecal_umol: f64,
    pub synthesized_umol: f64,
    pub retained_umol: f64,
    pub initial_umol: f64,
    #[serde(skip)]
    fast_ml: f64,
    #[serde(skip)]
    carry: [f64; 7],
}
impl MealBile {
    /// Mutable donor coordinates, including errors omitted from telemetry.
    /// The fixed fasting volume and initial inventory come from the subject.
    pub(crate) fn visit_state(&mut self, mut visit: impl FnMut(&mut f64)) {
        let mut minimum = self.min_gallbladder_min.unwrap_or(-1.);
        for v in [
            &mut self.cck_pmol_l,
            &mut self.fast_cck,
            &mut self.peak_cck_pmol_l,
            &mut self.gallbladder_ml,
            &mut self.min_gallbladder_ml,
            &mut minimum,
            &mut self.duodenal_bile_acid_rel,
            &mut self.hepatic_umol,
            &mut self.gallbladder_umol,
            &mut self.duodenal_umol,
            &mut self.intestinal_umol,
            &mut self.faecal_umol,
            &mut self.synthesized_umol,
            &mut self.retained_umol,
        ] {
            visit(v);
        }
        self.min_gallbladder_min = (minimum >= 0.).then_some(minimum);
        for v in &mut self.carry {
            visit(v);
        }
    }
    pub(crate) fn new(male: bool, b: &BiliaryHepaticInput) -> Self {
        let fast_ml = if male { 32. } else { 28. };
        let v = if b.post_cholecystectomy { 0. } else { fast_ml };
        let total = 50. * if male { 73. } else { 60. };
        let gb = if v == 0. { 0. } else { 0.52 * total };
        Self {
            cck_pmol_l: 1.5,
            peak_cck_pmol_l: 1.5,
            gallbladder_ml: v,
            min_gallbladder_ml: v,
            min_gallbladder_min: None,
            fast_cck: 0.,
            fast_ml,
            carry: [0.; 7],
            hepatic_umol: total - gb,
            gallbladder_umol: gb,
            duodenal_umol: 0.,
            retained_umol: 0.,
            initial_umol: total,
            duodenal_bile_acid_rel: 0.,
            intestinal_umol: 0.,
            faecal_umol: 0.,
            synthesized_umol: 0.,
        }
    }
    pub(crate) fn advance(
        &mut self,
        b: &BiliaryHepaticInput,
        minute: f64,
        dt: f64,
        fat: f64,
        protein: f64,
        dispersed: f64,
    ) {
        let take = |x: f64, k: f64| x * -(-k * dt).exp_m1();
        // Emulsified lipid elicits faster, stronger duodenal signals
        // (PMID 10421388). Reduced assumption: twice the accessible
        // interface, i.e. half-saturation at 0.125 rather than 0.25 g/min.
        // Regular and dispersed lipid compete for the same I-cell capacity.
        let dispersed = dispersed.clamp(0., fat);
        let bulk = fat - dispersed;
        let denom = 0.25 + bulk + 2. * dispersed;
        let target = 1.5 + 11.5 * bulk / denom + 4.2 * protein / (0.45 + protein);
        let slow = self.cck_pmol_l - self.fast_cck;
        // Fast CCK disappearance, min^-1, PMC5192972 Table 3.
        self.fast_cck += take(11.5 * (2. * dispersed) / denom - self.fast_cck, 0.355);
        self.cck_pmol_l = (slow + take(target - slow, 1. / 12.)) + self.fast_cck;
        self.peak_cck_pmol_l = self.peak_cck_pmol_l.max(self.cck_pmol_l);
        let cyst = if b.post_cholecystectomy {
            0.
        } else {
            1. - b.cystic_obstruction
        };
        let open = if b.obstruction_release_min.is_some_and(|t| minute >= t) {
            1.
        } else {
            1. - b.common_duct_obstruction
        };
        let neural = 0.008 * b.water_neural_drive;
        // Reduced pressure-volume relation shared by all food forms.
        // At fixed duct pressure V_eq = V_fast * E_fast/E. Approximate
        // E/E_fast by CCK relative to fasting. Apply the chemical signal
        // once through that pressure imbalance. Both basal turnover
        // (0.0618/min, PMC5192972 Table 3) and contractile emptying
        // (0.045/min, existing duct law) relax the same displacement.
        // Neural stimulation still has its own outward term.
        let turnover = 0.0618 + 0.045;
        let target = self.fast_ml * (1.5 / self.cck_pmol_l) * (turnover / (turnover + neural));
        let net = take(self.gallbladder_ml - target, cyst * (turnover + neural));
        // Bound NET filling by the available hepatic fluid. If both
        // inflow and outflow occur in the same cell, limit their common
        // part equally. Capping gross inflow alone drives V below V_eq.
        let supply = 0.45 * dt * cyst;
        let simultaneous = supply * 0.65 * (1. - self.gallbladder_ml / 55.).max(0.);
        let fill = simultaneous.max(-net).min(supply);
        let empty = (net + fill).clamp(0., self.gallbladder_ml);
        let eject = if self.gallbladder_ml > 0. { empty / self.gallbladder_ml } else { 0. };
        self.gallbladder_ml += fill - empty;
        if self.gallbladder_ml < self.min_gallbladder_ml {
            self.min_gallbladder_ml = self.gallbladder_ml;
            self.min_gallbladder_min = Some(minute + dt);
        }
        let acid = self.gallbladder_umol * eject;
        let hepatic = take(self.hepatic_umol, 0.45 / self.fast_ml);
        let stored = hepatic * fill / (0.45 * dt);
        (self.gallbladder_umol, self.carry[0]) =
            crate::conservation_bus::credited(self.gallbladder_umol, stored - acid, self.carry[0]);
        let offer = hepatic - stored + acid;
        // Reflux is retained outside the secretable inventory. A blocked
        // fraction must not be offered again every 7.5 seconds. After
        // explicit relief, wash it out with the existing duct outflow law.
        let release = if open == 1. {
            take(self.retained_umol, 0.16)
        } else {
            0.
        };
        let delivered = open * offer + release;
        (self.retained_umol, self.carry[6]) =
            crate::conservation_bus::credited(self.retained_umol, offer - delivered, self.carry[6]);
        let distal = take(self.duodenal_umol, 1. / 18.);
        let ileal = take(self.intestinal_umol, 1. / (96. + 108.));
        let bound = b.sequestrant_binding_fraction;
        let loss = ileal * (bound + (1. - bound) * 0.05 * b.bile_external_loss_scale).min(1.);
        let synthesis = loss * b.bile_synthesis_scale;
        (self.faecal_umol, self.carry[1]) =
            crate::conservation_bus::credited(self.faecal_umol, loss, self.carry[1]);
        (self.synthesized_umol, self.carry[2]) =
            crate::conservation_bus::credited(self.synthesized_umol, synthesis, self.carry[2]);
        (self.hepatic_umol, self.carry[3]) = crate::conservation_bus::credited(
            self.hepatic_umol,
            ileal - loss + synthesis - hepatic,
            self.carry[3],
        );
        (self.intestinal_umol, self.carry[4]) =
            crate::conservation_bus::credited(self.intestinal_umol, distal - ileal, self.carry[4]);
        (self.duodenal_umol, self.carry[5]) = crate::conservation_bus::credited(
            self.duodenal_umol,
            delivered - distal,
            self.carry[5],
        );
    }
    pub(crate) fn emulsification(&mut self, fed_ref: &Self, bound: f64) -> f64 {
        self.duodenal_bile_acid_rel = if fed_ref.duodenal_umol > 0. {
            (self.duodenal_umol / fed_ref.duodenal_umol * (1. - bound)).clamp(0., 1.5)
        } else {
            0.
        };
        let x = self.duodenal_bile_acid_rel.powf(1.8);
        x / (x + 0.22_f64.powf(1.8))
    }
}

#[cfg(test)]
mod unified_meal_tests;
