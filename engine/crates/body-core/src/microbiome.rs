//! Bidirectional host-gene <-> commensal microbiome mechanistic engine (pure Rust, native + WASM).
//!
//! Zero extra Cargo dependencies (uses only `serde` and `serde_json`), embeds
//! `data/routes/microbiome/commensals.json` via `include_str!`, and mirrors the Python master
//! (`sim/microbiome/engine.py`) to < 1e-12 across both `male_ref` and `female_ref`.
//!
//! 4 anatomical niches (colon, oral, skin, female-only vaginal) x 9 commensal guilds
//! coupled bidirectionally to 12 host genes:
//!   FUT2, LCT, MUC2, NOD2, ATG16L1, DEFA5, TLR4, NOS2, SLC16A1, NR1H4, CYP3A4, UGT1A1.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::OnceLock;

pub const COMMENSALS_RAW: &str = include_str!("../../../../data/routes/microbiome/commensals.json");

pub const GUILD_IDS: [&str; 9] = [
    "bacteroides",
    "butyrate_producers",
    "bile_clostridia",
    "bifidobacterium",
    "akkermansia",
    "enterobacteriaceae",
    "oral_nitrate_reducers",
    "skin_commensals",
    "vaginal_lactobacillus",
];

pub const GENE_IDS: [&str; 12] = [
    "FUT2", "LCT", "MUC2", "NOD2", "ATG16L1", "DEFA5", "TLR4", "NOS2", "SLC16A1", "NR1H4",
    "CYP3A4", "UGT1A1",
];

const I_BAC: usize = 0;
const I_BUT: usize = 1;
const I_BIL: usize = 2;
const I_BIF: usize = 3;
const I_AKK: usize = 4;
const I_ENT: usize = 5;
const I_ORA: usize = 6;
const I_SKI: usize = 7;
const I_VAG: usize = 8;

const G_FUT2: usize = 0;
const G_LCT: usize = 1;
const G_MUC2: usize = 2;
const G_NOD2: usize = 3;
const G_ATG16L1: usize = 4;
const G_DEFA5: usize = 5;
const G_TLR4: usize = 6;
const G_NOS2: usize = 7;
const G_SLC16A1: usize = 8;
const G_NR1H4: usize = 9;
const G_CYP3A4: usize = 10;
const G_UGT1A1: usize = 11;

#[derive(Debug, Clone, Deserialize)]
struct ValRec {
    value: f64,
}

#[derive(Debug, Clone, Deserialize)]
struct SubjectCfg {
    sex: String,
    has_vaginal_niche: bool,
    colon_contents_g: ValRec,
    salivary_glands_g: ValRec,
    colon_bacteria_total: ValRec,
    oral_bacteria_total: ValRec,
    skin_bacteria_total: ValRec,
    vaginal_bacteria_total: ValRec,
}

#[derive(Debug, Clone, Deserialize)]
struct GuildCfg {
    id: String,
    niche: String,
    baseline_share: ValRec,
    growth_rate_per_day: ValRec,
    abx_kill_per_day: ValRec,
}

#[derive(Debug, Clone, Deserialize)]
struct PhysiologyCfg {
    antibiotic_duration_days: ValRec,
}

#[derive(Debug, Clone, Deserialize)]
struct PresetCfg {
    #[serde(default)]
    label: String,
    #[serde(default)]
    description: String,
    #[serde(default)]
    scope_caveat: String,
    #[serde(default)]
    role: String,
    #[serde(default)]
    pmids: Vec<String>,
    diet_fiber_g_day: f64,
    mouthwash: bool,
    #[serde(default)]
    gene_scales: BTreeMap<String, f64>,
    #[serde(default)]
    guild_scales: BTreeMap<String, f64>,
}

#[derive(Debug, Clone, Deserialize)]
struct MetaCfg {
    #[serde(default)]
    references: BTreeMap<String, String>,
}

#[derive(Debug, Clone, Deserialize)]
struct CommensalsData {
    #[serde(default)]
    meta: Option<MetaCfg>,
    subjects: BTreeMap<String, SubjectCfg>,
    guilds: Vec<GuildCfg>,
    physiology: PhysiologyCfg,
    presets: BTreeMap<String, PresetCfg>,
}

fn commensals_data() -> &'static CommensalsData {
    static DATA: OnceLock<CommensalsData> = OnceLock::new();
    DATA.get_or_init(|| {
        serde_json::from_str(COMMENSALS_RAW).expect("embedded commensals.json must be valid JSON")
    })
}

/// Strict map deserializer that rejects BOTH literal duplicate JSON keys (e.g. `{"LCT":0.25,"LCT":2}`)
/// AND case-insensitive collisions (e.g. `{"LCT":0.25,"lct":2}`) directly during raw JSON parsing.
fn deserialize_unique_scale_map<'de, D>(
    deserializer: D,
    field_name: &'static str,
) -> Result<BTreeMap<String, f64>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    struct UniqueScaleMapVisitor(&'static str);

    impl<'de> serde::de::Visitor<'de> for UniqueScaleMapVisitor {
        type Value = BTreeMap<String, f64>;

        fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            f.write_str("a JSON object mapping unique keys to numeric scale factors")
        }

        fn visit_map<A>(self, mut access: A) -> Result<Self::Value, A::Error>
        where
            A: serde::de::MapAccess<'de>,
        {
            let mut map = BTreeMap::new();
            let mut seen_norm = std::collections::BTreeSet::new();
            while let Some((k, v)) = access.next_entry::<String, f64>()? {
                let norm = k.trim().to_ascii_lowercase();
                if map.contains_key(&k) || !seen_norm.insert(norm) {
                    return Err(serde::de::Error::custom(format!(
                        "Duplicate {} key {:?}",
                        self.0, k
                    )));
                }
                map.insert(k, v);
            }
            Ok(map)
        }
    }

    deserializer.deserialize_map(UniqueScaleMapVisitor(field_name))
}

fn deserialize_unique_gene_scales<'de, D>(
    deserializer: D,
) -> Result<BTreeMap<String, f64>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    deserialize_unique_scale_map(deserializer, "gene_scales")
}

fn deserialize_unique_guild_scales<'de, D>(
    deserializer: D,
) -> Result<BTreeMap<String, f64>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    deserialize_unique_scale_map(deserializer, "guild_scales")
}

#[derive(Debug, Clone, Deserialize)]
pub struct PerturbRequest {
    #[serde(default = "default_subject")]
    pub subject: String,
    #[serde(default, deserialize_with = "deserialize_unique_gene_scales")]
    pub gene_scales: BTreeMap<String, f64>,
    #[serde(default, deserialize_with = "deserialize_unique_guild_scales")]
    pub guild_scales: BTreeMap<String, f64>,
    #[serde(default = "default_fiber")]
    pub diet_fiber_g_day: f64,
    #[serde(default)]
    pub mouthwash: bool,
}

fn default_subject() -> String {
    "male_ref".to_owned()
}

fn default_fiber() -> f64 {
    20.0
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MicrobiomeInputs {
    pub diet_fiber_g_day: f64,
    pub mouthwash: bool,
    pub gene_scales: BTreeMap<String, f64>,
    pub guild_scales: BTreeMap<String, f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MicrobiomeTotals {
    pub colon_bacteria_cells: f64,
    pub colon_biomass_ratio: f64,
    pub total_bacteria_cells: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GuildState {
    pub niche: String,
    pub relative_abundance: f64,
    pub cells: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub colon_fraction: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ColonocyteBarrier {
    pub acetate_mmol_day: f64,
    pub propionate_mmol_day: f64,
    pub butyrate_mmol_day: f64,
    pub total_scfa_mmol_day: f64,
    pub colonocyte_atp_from_butyrate_pct: f64,
    pub luminal_po2_mmhg: f64,
    pub mucus_thickness_ratio: f64,
    pub barrier_integrity: f64,
    pub mucosal_il6_tnf_fold: f64,
    pub crypt_turnover_multiplier: f64,
    pub colonic_secretory_motility_risk: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MetabolicHepatic {
    pub portal_propionate_mmol_day: f64,
    pub portal_acetate_mmol_day: f64,
    pub secondary_bile_acid_fraction: f64,
    pub fxr_fgf19_tone: f64,
    pub hepatic_cyp7a1_fold: f64,
    pub glp1_insulin_sens_delta_pct: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CardiovascularHost {
    pub oral_nitrite_flux_umol_day: f64,
    pub resting_sbp_delta_mmhg: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SkinVaginalHost {
    pub skin_surface_ph: f64,
    pub skin_barrier_score: f64,
    pub vaginal_ph: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PharmacomicrobiomicsHost {
    pub gus_reactivation_index: f64,
    pub digoxin_inactivation_fraction: f64,
    pub cyp3a4_oral_bioavailability_shift_pct: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HostReadout {
    pub colonocyte_and_barrier: ColonocyteBarrier,
    pub metabolic_and_hepatic: MetabolicHepatic,
    pub cardiovascular: CardiovascularHost,
    pub skin_and_vaginal: SkinVaginalHost,
    pub pharmacomicrobiomics: PharmacomicrobiomicsHost,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MicrobiomeState {
    pub subject: String,
    pub sex: String,
    pub has_vaginal_niche: bool,
    pub inputs: MicrobiomeInputs,
    pub totals: MicrobiomeTotals,
    pub guilds: BTreeMap<String, GuildState>,
    pub host: HostReadout,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AntibioticMilestones {
    pub nadir_colon_biomass_ratio: f64,
    pub nadir_day: u32,
    pub peak_enterobacteriaceae_fold: f64,
    pub peak_enterobacteriaceae_day: u32,
    pub day4_colon_biomass_ratio: Option<f64>,
    pub day14_enterobacteriaceae_fold: Option<f64>,
    pub day42_colon_biomass_ratio: Option<f64>,
    pub final_colon_biomass_ratio: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AntibioticSeries {
    pub days: Vec<u32>,
    pub colon_biomass_ratio: Vec<f64>,
    pub butyrate_producers_rel: Vec<f64>,
    pub enterobacteriaceae_rel: Vec<f64>,
    pub total_scfa_mmol_day: Vec<f64>,
    pub luminal_po2_mmhg: Vec<f64>,
    pub mucosal_il6_tnf_fold: Vec<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AntibioticCourseResult {
    pub subject: String,
    pub days: u32,
    pub diet_fiber_g_day: f64,
    pub antibiotic_duration_days: f64,
    pub milestones: AntibioticMilestones,
    pub snapshots: BTreeMap<String, MicrobiomeState>,
    pub series: AntibioticSeries,
}

#[derive(Debug, Serialize)]
struct ErrorPayload {
    error: String,
}

#[inline]
fn clamp(v: f64, lo: f64, hi: f64) -> f64 {
    if v < lo {
        lo
    } else if v > hi {
        hi
    } else {
        v
    }
}

fn validate_subject(subject: &str) -> Result<String, String> {
    let s = subject.trim().to_ascii_lowercase();
    if s == "male_ref" || s == "female_ref" {
        Ok(s)
    } else {
        Err(format!(
            "Unknown subject {:?}; expected 'male_ref' or 'female_ref'",
            subject
        ))
    }
}

fn validate_fiber(fiber: f64) -> Result<f64, String> {
    if !fiber.is_finite() || !(5.0..=50.0).contains(&fiber) {
        return Err(format!(
            "diet_fiber_g_day must be finite in [5.0, 50.0], got {}",
            fiber
        ));
    }
    Ok(fiber)
}

fn parse_gene_vec(map: &BTreeMap<String, f64>) -> Result<[f64; 12], String> {
    let mut vec = [1.0_f64; 12];
    let mut seen = [false; 12];
    for (k, &v) in map {
        let ku = k.trim().to_ascii_uppercase();
        let idx = GENE_IDS
            .iter()
            .position(|&id| id == ku)
            .ok_or_else(|| format!("Unknown host gene {:?}", k))?;
        if seen[idx] {
            return Err(format!(
                "Duplicate gene_scales key {:?} (case-folded collision on {:?})",
                k, ku
            ));
        }
        seen[idx] = true;
        if !v.is_finite() || !(0.0..=3.0).contains(&v) {
            return Err(format!(
                "gene_scales[{:?}] must be finite in [0.0, 3.0], got {}",
                ku, v
            ));
        }
        vec[idx] = v;
    }
    Ok(vec)
}

fn parse_guild_vec(map: &BTreeMap<String, f64>) -> Result<[f64; 9], String> {
    let mut vec = [1.0_f64; 9];
    let mut seen = [false; 9];
    for (k, &v) in map {
        let kl = k.trim().to_ascii_lowercase();
        let idx = GUILD_IDS
            .iter()
            .position(|&id| id == kl)
            .ok_or_else(|| format!("Unknown guild {:?}", k))?;
        if seen[idx] {
            return Err(format!(
                "Duplicate guild_scales key {:?} (case-folded collision on {:?})",
                k, kl
            ));
        }
        seen[idx] = true;
        if !v.is_finite() || !(0.0..=5.0).contains(&v) {
            return Err(format!(
                "guild_scales[{:?}] must be finite in [0.0, 5.0], got {}",
                kl, v
            ));
        }
        vec[idx] = v;
    }
    Ok(vec)
}

fn host_readout(x: &[f64; 9], g: &[f64; 12], fiber: f64, subj: &SubjectCfg) -> HostReadout {
    let f_ratio = fiber / 20.0;
    let f_ferm = f_ratio.powf(0.35);
    let colon_scale = subj.colon_contents_g.value / 225.0;
    let saliv_scale = subj.salivary_glands_g.value / 85.0;
    let has_vag = subj.has_vaginal_niche;

    let acetate = colon_scale
        * f_ferm
        * (120.0 * x[I_BAC] + 65.0 * x[I_BIF] + 35.0 * x[I_BUT] + 20.0 * x[I_AKK]);
    let propionate = colon_scale * f_ferm * (55.0 * x[I_BAC] + 25.0 * x[I_AKK]);
    let butyrate = colon_scale * f_ferm * (72.0 * x[I_BUT] + 8.0 * x[I_BIF]);
    let total_scfa = acetate + propionate + butyrate;

    let but_ref = colon_scale * 80.0;
    let prop_ref = colon_scale * 80.0;
    let mct1 = g[G_SLC16A1];
    let u_but = (butyrate / but_ref) * (mct1 / (0.30 + 0.70 * mct1));
    let colonocyte_atp_pct = clamp(65.0 * (1.45 * u_but) / (0.45 + u_but), 5.0, 82.0);
    let luminal_po2 = clamp(
        3.0 + 18.0 * (1.0 - u_but).max(0.0) + 4.0 * (g[G_NOS2] - 1.0).max(0.0),
        1.5,
        35.0,
    );

    let mucus_ratio = clamp(g[G_MUC2] * (0.80 + 0.20 * x[I_AKK].min(1.5)), 0.10, 1.60);
    let barrier = clamp(
        0.40 * mucus_ratio.min(1.10) + 0.35 * u_but.min(1.15) + 0.25 * x[I_AKK].min(1.15),
        0.10,
        1.0,
    );
    let lps_load = (0.85 * x[I_ENT] + 0.15 * x[I_BAC]) * (1.0 + 2.5 * (1.0 - barrier));
    let treg_brake = 0.65 + 0.35 * u_but.min(1.5);
    let raw_excess = ((lps_load / treg_brake) - 1.0).max(0.0);
    let il6_tnf_fold = 1.0 + g[G_TLR4] * (raw_excess / (1.0 + 0.12 * raw_excess));
    let crypt_turnover_mult = clamp(
        1.0 + 0.22 * (il6_tnf_fold - 1.0).max(0.0) - 0.15 * (1.0 - u_but).max(0.0),
        0.65,
        2.50,
    );

    let sec_ba_frac = clamp(0.35 * (1.40 * x[I_BIL]) / (0.40 + x[I_BIL]), 0.02, 0.70);
    let fxr_tone = g[G_NR1H4] * (0.55 + 0.45 * (sec_ba_frac / 0.35));
    let cyp7a1_fold = clamp(1.0 / (0.35 + 0.65 * fxr_tone), 0.40, 2.85);
    let raw_sec = 0.42 * (cyp7a1_fold - 1.0).max(0.0)
        + 0.25 * (il6_tnf_fold - 1.0).max(0.0)
        + 0.80 * (1.0 - barrier)
        + 0.35 * (1.0 - u_but).max(0.0);
    let secretory_motility_risk = clamp(raw_sec / (1.0 + 0.65 * raw_sec), 0.0, 1.0);
    let portal_propionate = 0.90 * propionate;
    let portal_acetate = 0.70 * acetate;
    let glp1_ins_delta_pct = clamp(
        8.0 * (propionate / prop_ref - 1.0)
            + 6.0 * (butyrate / but_ref - 1.0)
            + 5.0 * (x[I_AKK].min(1.5) - 1.0)
            - 4.0 * (il6_tnf_fold - 1.0).max(0.0),
        -35.0,
        25.0,
    );

    let oral_nitrite_umol_day = 600.0 * saliv_scale * x[I_ORA];
    let sbp_delta = if x[I_ORA] < 1.0 {
        clamp(3.05 * (1.0 - x[I_ORA]), 0.0, 4.0)
    } else {
        let excess = x[I_ORA] - 1.0;
        clamp(-4.0 * excess / (0.60 + excess), -5.0, 0.0)
    };

    let skin_ph = clamp(4.90 + 1.10 * (1.0 - x[I_SKI].min(1.20)), 4.50, 6.50);
    let skin_barrier = clamp(
        0.75 + 0.25 * x[I_SKI].min(1.20) - 0.05 * (il6_tnf_fold - 1.0).max(0.0),
        0.20,
        1.0,
    );
    let vaginal_ph = if has_vag {
        Some(clamp(4.10 + 1.65 * (1.0 - x[I_VAG].min(1.15)), 3.80, 6.20))
    } else {
        None
    };

    let gus_index = (0.70 * x[I_BAC] + 0.30 * x[I_ENT]) * (0.50 + 0.50 * g[G_UGT1A1]);
    let digoxin_inact_frac = clamp(0.10 * (2.0 * x[I_BIL]) / (1.0 + x[I_BIL]), 0.0, 0.40);
    let cyp3a4_bioavail_shift_pct = clamp(
        20.0 * (1.0 - g[G_CYP3A4]) + 4.0 * (il6_tnf_fold - 1.0).max(0.0),
        -30.0,
        40.0,
    );

    HostReadout {
        colonocyte_and_barrier: ColonocyteBarrier {
            acetate_mmol_day: acetate,
            propionate_mmol_day: propionate,
            butyrate_mmol_day: butyrate,
            total_scfa_mmol_day: total_scfa,
            colonocyte_atp_from_butyrate_pct: colonocyte_atp_pct,
            luminal_po2_mmhg: luminal_po2,
            mucus_thickness_ratio: mucus_ratio,
            barrier_integrity: barrier,
            mucosal_il6_tnf_fold: il6_tnf_fold,
            crypt_turnover_multiplier: crypt_turnover_mult,
            colonic_secretory_motility_risk: secretory_motility_risk,
        },
        metabolic_and_hepatic: MetabolicHepatic {
            portal_propionate_mmol_day: portal_propionate,
            portal_acetate_mmol_day: portal_acetate,
            secondary_bile_acid_fraction: sec_ba_frac,
            fxr_fgf19_tone: fxr_tone,
            hepatic_cyp7a1_fold: cyp7a1_fold,
            glp1_insulin_sens_delta_pct: glp1_ins_delta_pct,
        },
        cardiovascular: CardiovascularHost {
            oral_nitrite_flux_umol_day: oral_nitrite_umol_day,
            resting_sbp_delta_mmhg: sbp_delta,
        },
        skin_and_vaginal: SkinVaginalHost {
            skin_surface_ph: skin_ph,
            skin_barrier_score: skin_barrier,
            vaginal_ph,
        },
        pharmacomicrobiomics: PharmacomicrobiomicsHost {
            gus_reactivation_index: gus_index,
            digoxin_inactivation_fraction: digoxin_inact_frac,
            cyp3a4_oral_bioavailability_shift_pct: cyp3a4_bioavail_shift_pct,
        },
    }
}

#[allow(clippy::too_many_arguments)]
fn carrying_capacities(
    x: &[f64; 9],
    g: &[f64; 12],
    m: &[f64; 9],
    fiber: f64,
    mouthwash: bool,
    has_vag: bool,
    po2: f64,
    il6_tnf: f64,
) -> [f64; 9] {
    let f = fiber / 20.0;
    let infl_ex = (il6_tnf - 1.0).max(0.0);
    let po2_ex = (po2 - 3.0).max(0.0);

    let k_bac = m[I_BAC]
        * f.powf(0.40)
        * (0.70 + 0.30 * g[G_FUT2])
        * (0.85 + 0.15 * g[G_MUC2])
        / (1.0 + 0.04 * infl_ex);
    let k_bif = m[I_BIF]
        * f.powf(0.45)
        * (0.45 + 0.55 * g[G_FUT2])
        * (1.0 + 0.65 * (1.0 - g[G_LCT]).max(0.0));
    let k_but = m[I_BUT] * f.powf(0.55) * (0.80 + 0.20 * x[I_BIF].min(2.0))
        / ((1.0 + 0.025 * po2_ex) * (1.0 + 0.06 * infl_ex));
    let k_akk = m[I_AKK] * (0.25 + 0.75 * g[G_MUC2]) * f.powf(0.20) / (1.0 + 0.06 * infl_ex);
    let k_bil =
        m[I_BIL] * f.powf(0.25) * (0.80 + 0.20 / g[G_NR1H4].max(0.35)) / (1.0 + 0.02 * po2_ex);

    let amp_def = 0.40 * g[G_NOD2] + 0.30 * g[G_ATG16L1] + 0.30 * g[G_DEFA5];
    let n_res = 1.0 + 1.80 * (g[G_NOS2] - 1.0).max(0.0) + 0.14 * po2_ex + 0.45 * infl_ex;
    let r_col = 0.50 + 0.50 * (0.60 * x[I_BUT].min(1.5) + 0.40 * x[I_BAC].min(1.5));
    let k_ent = m[I_ENT]
        * ((n_res * (1.0 + 2.20 * (1.0 - amp_def).max(0.0))) / (0.35 + 0.65 * r_col)).min(12.0);

    let mw_fac = if mouthwash { 0.08 } else { 1.0 };
    let k_ora = m[I_ORA] * mw_fac * (0.85 + 0.15 * f.powf(0.30));
    let k_ski = m[I_SKI] * (0.90 + 0.10 * g[G_DEFA5].min(2.0));
    let k_vag = if has_vag {
        m[I_VAG] / (1.0 + 0.15 * infl_ex)
    } else {
        0.0
    };

    [k_bac, k_but, k_bil, k_bif, k_akk, k_ent, k_ora, k_ski, k_vag]
}

fn format_state(
    subject: &str,
    x: &[f64; 9],
    g: &[f64; 12],
    m: &[f64; 9],
    fiber: f64,
    mouthwash: bool,
    data: &CommensalsData,
) -> MicrobiomeState {
    let subj = &data.subjects[subject];
    let has_vag = subj.has_vaginal_niche;
    let colon_ref = subj.colon_bacteria_total.value;
    let oral_ref = subj.oral_bacteria_total.value;
    let skin_ref = subj.skin_bacteria_total.value;
    let vag_ref = subj.vaginal_bacteria_total.value;

    let mut guilds_out = BTreeMap::new();
    let mut colon_cells_sum = 0.0;
    let mut total_cells_sum = 0.0;
    let mut colon_keys: Vec<(String, f64)> = Vec::with_capacity(6);

    for (idx, gcfg) in data.guilds.iter().enumerate() {
        let rel = if gcfg.niche != "vaginal" || has_vag {
            x[idx]
        } else {
            0.0
        };
        let share = gcfg.baseline_share.value;
        let cells = match gcfg.niche.as_str() {
            "colon" => {
                let c = colon_ref * share * rel;
                colon_cells_sum += c;
                colon_keys.push((gcfg.id.clone(), c));
                c
            }
            "oral" => oral_ref * share * rel,
            "skin" => skin_ref * share * rel,
            _ => vag_ref * share * rel,
        };
        total_cells_sum += cells;
        guilds_out.insert(
            gcfg.id.clone(),
            GuildState {
                niche: gcfg.niche.clone(),
                relative_abundance: rel,
                cells,
                colon_fraction: None,
            },
        );
    }

    for (gid, cells) in colon_keys {
        if let Some(st) = guilds_out.get_mut(&gid) {
            st.colon_fraction = Some(if colon_cells_sum > 0.0 {
                cells / colon_cells_sum
            } else {
                0.0
            });
        }
    }

    let mut gene_scales = BTreeMap::new();
    for (i, &id) in GENE_IDS.iter().enumerate() {
        gene_scales.insert(id.to_owned(), g[i]);
    }
    let mut guild_scales = BTreeMap::new();
    for (i, &id) in GUILD_IDS.iter().enumerate() {
        guild_scales.insert(id.to_owned(), m[i]);
    }

    let host = host_readout(x, g, fiber, subj);
    MicrobiomeState {
        subject: subject.to_owned(),
        sex: subj.sex.clone(),
        has_vaginal_niche: has_vag,
        inputs: MicrobiomeInputs {
            diet_fiber_g_day: fiber,
            mouthwash,
            gene_scales,
            guild_scales,
        },
        totals: MicrobiomeTotals {
            colon_bacteria_cells: colon_cells_sum,
            colon_biomass_ratio: colon_cells_sum / colon_ref,
            total_bacteria_cells: total_cells_sum,
        },
        guilds: guilds_out,
        host,
    }
}

pub fn baseline(subject: &str) -> Result<MicrobiomeState, String> {
    let subj = validate_subject(subject)?;
    let data = commensals_data();
    let has_vag = data.subjects[&subj].has_vaginal_niche;
    let x = [
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        if has_vag { 1.0 } else { 0.0 },
    ];
    let g = [1.0; 12];
    let m = [1.0; 9];
    Ok(format_state(&subj, &x, &g, &m, 20.0, false, data))
}

fn solve_perturb_vec(
    subj: &str,
    g: &[f64; 12],
    m: &[f64; 9],
    fiber: f64,
    mouthwash: bool,
    data: &CommensalsData,
) -> [f64; 9] {
    let subj_cfg = &data.subjects[subj];
    let has_vag = subj_cfg.has_vaginal_niche;
    let mut x = [
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        if has_vag { 1.0 } else { 0.0 },
    ];
    let alpha = 0.35;
    for _ in 0..80 {
        let host = host_readout(&x, g, fiber, subj_cfg);
        let cb = &host.colonocyte_and_barrier;
        let k = carrying_capacities(
            &x,
            g,
            m,
            fiber,
            mouthwash,
            has_vag,
            cb.luminal_po2_mmhg,
            cb.mucosal_il6_tnf_fold,
        );
        for i in 0..9 {
            x[i] = ((1.0 - alpha) * x[i] + alpha * k[i]).max(0.0);
        }
        if !has_vag {
            x[I_VAG] = 0.0;
        }
    }
    x
}

pub fn perturb(req: &PerturbRequest) -> Result<MicrobiomeState, String> {
    let subj = validate_subject(&req.subject)?;
    let fiber = validate_fiber(req.diet_fiber_g_day)?;
    let g = parse_gene_vec(&req.gene_scales)?;
    let m = parse_guild_vec(&req.guild_scales)?;
    let data = commensals_data();
    let x = solve_perturb_vec(&subj, &g, &m, fiber, req.mouthwash, data);
    Ok(format_state(&subj, &x, &g, &m, fiber, req.mouthwash, data))
}

pub fn preset(preset_name: &str, subject: &str) -> Result<MicrobiomeState, String> {
    let pname = preset_name.trim().to_ascii_lowercase();
    let data = commensals_data();
    let pcfg = data.presets.get(&pname).ok_or_else(|| {
        format!(
            "Unknown preset {:?}; supported: {:?}",
            preset_name,
            data.presets.keys().collect::<Vec<_>>()
        )
    })?;
    let req = PerturbRequest {
        subject: subject.to_owned(),
        gene_scales: pcfg.gene_scales.clone(),
        guild_scales: pcfg.guild_scales.clone(),
        diet_fiber_g_day: pcfg.diet_fiber_g_day,
        mouthwash: pcfg.mouthwash,
    };
    perturb(&req)
}

pub fn antibiotic_course(
    subject: &str,
    days: u32,
    fiber_g_day: f64,
) -> Result<AntibioticCourseResult, String> {
    let subj = validate_subject(subject)?;
    if !(4..=180).contains(&days) {
        return Err(format!("days must be in [4, 180], got {}", days));
    }
    let fiber = validate_fiber(fiber_g_day)?;
    let g = [1.0; 12];
    let m = [1.0; 9];
    let data = commensals_data();
    let subj_cfg = &data.subjects[&subj];
    let has_vag = subj_cfg.has_vaginal_niche;

    let mut r_grow = [0.0; 9];
    let mut k_kill = [0.0; 9];
    for (i, gc) in data.guilds.iter().enumerate() {
        r_grow[i] = gc.growth_rate_per_day.value;
        k_kill[i] = gc.abx_kill_per_day.value;
    }
    let abx_dur = data.physiology.antibiotic_duration_days.value;
    let eps_seed = 0.008;

    let mut x = solve_perturb_vec(&subj, &g, &m, fiber, false, data);

    let deriv = |t_cur: f64, st: &[f64; 9]| -> [f64; 9] {
        let host = host_readout(st, &g, fiber, subj_cfg);
        let cb = &host.colonocyte_and_barrier;
        let k_cap = carrying_capacities(
            st,
            &g,
            &m,
            fiber,
            false,
            has_vag,
            cb.luminal_po2_mmhg,
            cb.mucosal_il6_tnf_fold,
        );
        let abx_on = if t_cur < abx_dur { 1.0 } else { 0.0 };
        let mut dx = [0.0; 9];
        for i in 0..9 {
            if i == I_VAG && !has_vag {
                dx[i] = 0.0;
                continue;
            }
            let xi = st[i].max(1e-6);
            let ki = k_cap[i].max(1e-6);
            let growth = r_grow[i] * xi * (1.0 - xi / ki) + eps_seed * (ki - xi);
            let kill = abx_on * k_kill[i] * xi;
            dx[i] = growth - kill;
        }
        dx
    };

    let dt = 0.25;
    let steps_per_day: u32 = 4;
    let n_steps = days * steps_per_day;

    let mut series_days = Vec::with_capacity((days + 1) as usize);
    let mut series_biomass = Vec::with_capacity((days + 1) as usize);
    let mut series_but = Vec::with_capacity((days + 1) as usize);
    let mut series_ent = Vec::with_capacity((days + 1) as usize);
    let mut series_scfa = Vec::with_capacity((days + 1) as usize);
    let mut series_po2 = Vec::with_capacity((days + 1) as usize);
    let mut series_il6 = Vec::with_capacity((days + 1) as usize);
    let mut snapshots = BTreeMap::new();

    let mut record_day = |day_idx: u32, st: &[f64; 9]| {
        let formatted = format_state(&subj, st, &g, &m, fiber, false, data);
        series_days.push(day_idx);
        series_biomass.push(formatted.totals.colon_biomass_ratio);
        series_but.push(formatted.guilds["butyrate_producers"].relative_abundance);
        series_ent.push(formatted.guilds["enterobacteriaceae"].relative_abundance);
        series_scfa.push(formatted.host.colonocyte_and_barrier.total_scfa_mmol_day);
        series_po2.push(formatted.host.colonocyte_and_barrier.luminal_po2_mmhg);
        series_il6.push(formatted.host.colonocyte_and_barrier.mucosal_il6_tnf_fold);
        if day_idx == 0 || day_idx == 4 || day_idx == 14 || day_idx == 42 || day_idx == days {
            snapshots.insert(day_idx.to_string(), formatted);
        }
    };

    record_day(0, &x);
    for step in 1..=n_steps {
        let t0 = f64::from(step - 1) * dt;
        let k1 = deriv(t0, &x);
        let mut x2 = [0.0; 9];
        for i in 0..9 {
            x2[i] = (x[i] + 0.5 * dt * k1[i]).max(0.0);
        }
        let k2 = deriv(t0 + 0.5 * dt, &x2);
        let mut x3 = [0.0; 9];
        for i in 0..9 {
            x3[i] = (x[i] + 0.5 * dt * k2[i]).max(0.0);
        }
        let k3 = deriv(t0 + 0.5 * dt, &x3);
        let mut x4 = [0.0; 9];
        for i in 0..9 {
            x4[i] = (x[i] + dt * k3[i]).max(0.0);
        }
        let k4 = deriv(t0 + dt, &x4);
        for i in 0..9 {
            x[i] = (x[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])).max(0.0);
        }
        if !has_vag {
            x[I_VAG] = 0.0;
        }
        if step % steps_per_day == 0 {
            record_day(step / steps_per_day, &x);
        }
    }

    let mut nadir_biomass = f64::INFINITY;
    let mut nadir_day = 0_u32;
    let mut peak_ent = f64::NEG_INFINITY;
    let mut peak_ent_day = 0_u32;
    for (idx, &d) in series_days.iter().enumerate() {
        if series_biomass[idx] < nadir_biomass {
            nadir_biomass = series_biomass[idx];
            nadir_day = d;
        }
        if series_ent[idx] > peak_ent {
            peak_ent = series_ent[idx];
            peak_ent_day = d;
        }
    }

    let milestones = AntibioticMilestones {
        nadir_colon_biomass_ratio: nadir_biomass,
        nadir_day,
        peak_enterobacteriaceae_fold: peak_ent,
        peak_enterobacteriaceae_day: peak_ent_day,
        day4_colon_biomass_ratio: series_biomass.get(4).copied(),
        day14_enterobacteriaceae_fold: series_ent.get(14).copied(),
        day42_colon_biomass_ratio: series_biomass.get(42).copied(),
        final_colon_biomass_ratio: *series_biomass.last().unwrap_or(&0.0),
    };

    Ok(AntibioticCourseResult {
        subject: subj,
        days,
        diet_fiber_g_day: fiber,
        antibiotic_duration_days: abx_dur,
        milestones,
        snapshots,
        series: AntibioticSeries {
            days: series_days,
            colon_biomass_ratio: series_biomass,
            butyrate_producers_rel: series_but,
            enterobacteriaceae_rel: series_ent,
            total_scfa_mmol_day: series_scfa,
            luminal_po2_mmhg: series_po2,
            mucosal_il6_tnf_fold: series_il6,
        },
    })
}

fn to_json_result<T: Serialize>(res: Result<T, String>) -> String {
    match res {
        Ok(val) => serde_json::to_string(&val).unwrap_or_else(|e| {
            serde_json::to_string(&ErrorPayload {
                error: e.to_string(),
            })
            .unwrap_or_else(|_| "{\"error\":\"serialize failure\"}".to_owned())
        }),
        Err(msg) => serde_json::to_string(&ErrorPayload { error: msg })
            .unwrap_or_else(|_| "{\"error\":\"invalid request\"}".to_owned()),
    }
}

/// JSON entrypoint exported to WASM (`microbiome_baseline`).
pub fn baseline_json(subject: &str) -> String {
    to_json_result(baseline(subject))
}

/// JSON entrypoint exported to WASM (`microbiome_perturb`).
pub fn perturb_json(req_json: &str) -> String {
    match serde_json::from_str::<PerturbRequest>(req_json) {
        Ok(req) => to_json_result(perturb(&req)),
        Err(e) => to_json_result::<MicrobiomeState>(Err(format!("Invalid JSON request: {}", e))),
    }
}

/// JSON entrypoint exported to WASM (`microbiome_preset`).
pub fn preset_json(preset_name: &str, subject: &str) -> String {
    to_json_result(preset(preset_name, subject))
}

#[derive(Debug, Clone, Serialize)]
pub struct PresetCitation {
    pub pmid: String,
    pub text: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct PresetInfo {
    pub id: String,
    pub label: String,
    pub description: String,
    pub scope_caveat: String,
    pub role: String,
    pub citations: Vec<PresetCitation>,
    pub diet_fiber_g_day: f64,
    pub mouthwash: bool,
    pub gene_scales: BTreeMap<String, f64>,
    pub guild_scales: BTreeMap<String, f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct PresetCatalog {
    pub presets: Vec<PresetInfo>,
}

/// Display order of the named presets (any preset added to the data file follows, alphabetically).
const PRESET_ORDER: [&str; 6] = ["healthy", "ibs_d", "high_fiber", "mouthwash", "fut2_nonsecretor", "nod2_risk"];

/// Everything the viewer needs to show a named preset: its canonical slider values, the primary-literature
/// citations (resolved from `meta.references`) and the honest scope caveat. One source: `commensals.json`.
pub fn preset_catalog() -> PresetCatalog {
    let data = commensals_data();
    let refs = data.meta.as_ref().map(|m| &m.references);
    let mut ids: Vec<&String> = data.presets.keys().collect();
    ids.sort_by_key(|id| {
        PRESET_ORDER
            .iter()
            .position(|p| p == &id.as_str())
            .unwrap_or(PRESET_ORDER.len())
    });
    let presets = ids
        .into_iter()
        .map(|id| {
            let c = &data.presets[id];
            PresetInfo {
                id: id.clone(),
                label: c.label.clone(),
                description: c.description.clone(),
                scope_caveat: c.scope_caveat.clone(),
                role: c.role.clone(),
                citations: c
                    .pmids
                    .iter()
                    .map(|k| PresetCitation {
                        pmid: k.clone(),
                        text: refs.and_then(|r| r.get(k)).cloned().unwrap_or_else(|| k.clone()),
                    })
                    .collect(),
                diet_fiber_g_day: c.diet_fiber_g_day,
                mouthwash: c.mouthwash,
                gene_scales: c.gene_scales.clone(),
                guild_scales: c.guild_scales.clone(),
            }
        })
        .collect();
    PresetCatalog { presets }
}

/// JSON entrypoint exported to WASM (`microbiome_preset_catalog`).
pub fn preset_catalog_json() -> String {
    to_json_result(Ok(preset_catalog()))
}

/// Validate JS/f64 antibiotic course `days` as a finite integer in `[4, 180]` BEFORE unsigned conversion.
pub fn validate_antibiotic_days(days: f64) -> Result<u32, String> {
    if !days.is_finite() || days.fract() != 0.0 || !(4.0..=180.0).contains(&days) {
        return Err(format!(
            "days must be a finite integer in [4, 180], got {}",
            days
        ));
    }
    Ok(days as u32)
}

/// JSON entrypoint exported to WASM (`microbiome_antibiotic_course`) accepting JS `f64` days cleanly.
pub fn antibiotic_course_f64_json(subject: &str, days: f64, fiber_g_day: f64) -> String {
    to_json_result(validate_antibiotic_days(days).and_then(|d| antibiotic_course(subject, d, fiber_g_day)))
}

/// JSON entrypoint accepting already-validated `u32` days.
pub fn antibiotic_course_json(subject: &str, days: u32, fiber_g_day: f64) -> String {
    to_json_result(antibiotic_course(subject, days, fiber_g_day))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;

    const PARITY_RAW: &str =
        include_str!("../../../../data/routes/microbiome/parity_vectors.json");

    fn max_json_diff(a: &Value, b: &Value, path: &str, max_err: &mut f64, worst: &mut String) {
        match (a, b) {
            (Value::Number(na), Value::Number(nb)) => {
                let fa = na.as_f64().unwrap_or(0.0);
                let fb = nb.as_f64().unwrap_or(0.0);
                let scale = fa.abs().max(fb.abs()).max(1.0);
                // Check absolute error for O(1) quantities and relative-scaled error for ~1e13 cell counts
                let err = if scale > 1e6 {
                    (fa - fb).abs() / scale
                } else {
                    (fa - fb).abs()
                };
                if err > *max_err {
                    *max_err = err;
                    *worst = format!("{}: rust={} py={} err={:e}", path, fa, fb, err);
                }
            }
            (Value::Bool(ba), Value::Bool(bb)) => assert_eq!(ba, bb, "bool mismatch at {}", path),
            (Value::String(sa), Value::String(sb)) => {
                assert_eq!(sa, sb, "string mismatch at {}", path)
            }
            (Value::Null, Value::Null) => {}
            (Value::Object(oa), Value::Object(ob)) => {
                for (k, vb) in ob {
                    let va = oa
                        .get(k)
                        .unwrap_or_else(|| panic!("missing key {}.{}", path, k));
                    max_json_diff(va, vb, &format!("{}.{}", path, k), max_err, worst);
                }
            }
            (Value::Array(aa), Value::Array(ab)) => {
                assert_eq!(aa.len(), ab.len(), "array len mismatch at {}", path);
                for (i, (va, vb)) in aa.iter().zip(ab.iter()).enumerate() {
                    max_json_diff(va, vb, &format!("{}[{}]", path, i), max_err, worst);
                }
            }
            _ => panic!("type mismatch at {}: rust={:?} py={:?}", path, a, b),
        }
    }

    #[test]
    fn rust_python_exact_parity_all_vectors() {
        let doc: Value = serde_json::from_str(PARITY_RAW).expect("valid parity_vectors.json");
        let mut max_err = 0.0_f64;
        let mut worst = String::new();

        // 1. Baselines for both male_ref and female_ref
        for subj in ["male_ref", "female_ref"] {
            let rust_val: Value =
                serde_json::from_str(&baseline_json(subj)).expect("valid baseline JSON");
            max_json_diff(
                &rust_val,
                &doc["baselines"][subj],
                &format!("baseline.{}", subj),
                &mut max_err,
                &mut worst,
            );
        }

        // 2. All 18 perturbations (9 scenarios x 2 subjects)
        let perts = doc["perturbations"].as_array().expect("perturbations array");
        assert_eq!(perts.len(), 18);
        for item in perts {
            let case = item["case"].as_str().unwrap();
            let req_str = serde_json::to_string(&item["request"]).unwrap();
            let rust_val: Value =
                serde_json::from_str(&perturb_json(&req_str)).expect("valid perturb JSON");
            max_json_diff(&rust_val, &item["expected"], case, &mut max_err, &mut worst);
        }

        // 3. Both 60-day antibiotic courses (milestones + days 0/4/14/42/60)
        let abxs = doc["antibiotic_courses"]
            .as_array()
            .expect("antibiotic_courses array");
        assert_eq!(abxs.len(), 2);
        for item in abxs {
            let case = item["case"].as_str().unwrap();
            let subj = item["subject"].as_str().unwrap();
            let days = item["days"].as_u64().unwrap() as u32;
            let fiber = item["fiber_g_day"].as_f64().unwrap();
            let rust_val: Value = serde_json::from_str(&antibiotic_course_json(subj, days, fiber))
                .expect("valid abx JSON");
            max_json_diff(
                &rust_val["milestones"],
                &item["expected_milestones"],
                &format!("{}.milestones", case),
                &mut max_err,
                &mut worst,
            );
            for d in ["0", "4", "14", "42", "60"] {
                max_json_diff(
                    &rust_val["snapshots"][d],
                    &item["expected_days"][d],
                    &format!("{}.day{}", case, d),
                    &mut max_err,
                    &mut worst,
                );
            }
        }

        // 4. All 12 named preset vectors (6 presets x 2 subjects, including ibs_d)
        let presets = doc["presets"].as_array().expect("presets array");
        assert_eq!(presets.len(), 12);
        for item in presets {
            let case = item["case"].as_str().unwrap();
            let pname = item["preset"].as_str().unwrap();
            let subj = item["subject"].as_str().unwrap();
            let rust_val: Value =
                serde_json::from_str(&preset_json(pname, subj)).expect("valid preset JSON");
            max_json_diff(&rust_val, &item["expected"], case, &mut max_err, &mut worst);
        }

        assert!(
            max_err < 1e-6,
            "Rust<->Python parity exceeded 1e-6: max_err={:e} at {}",
            max_err,
            worst
        );
    }

    #[test]
    fn sex_specific_vaginal_niche_and_error_guards() {
        let m = baseline("male_ref").unwrap();
        let f = baseline("female_ref").unwrap();
        assert!(!m.has_vaginal_niche);
        assert_eq!(m.guilds["vaginal_lactobacillus"].relative_abundance, 0.0);
        assert_eq!(m.guilds["vaginal_lactobacillus"].cells, 0.0);
        assert!(m.host.skin_and_vaginal.vaginal_ph.is_none());

        assert!(f.has_vaginal_niche);
        assert!(f.host.skin_and_vaginal.vaginal_ph.unwrap() < 4.5);

        assert!(baseline("invalid").is_err());
        assert!(antibiotic_course("male_ref", 2, 20.0).is_err());
        assert!(perturb_json("{bad json").contains("\"error\""));
    }

    #[test]
    fn preset_catalog_matches_the_presets_the_model_runs() {
        let cat = preset_catalog();
        let ids: Vec<&str> = cat.presets.iter().map(|p| p.id.as_str()).collect();
        assert_eq!(ids, ["healthy", "ibs_d", "high_fiber", "mouthwash", "fut2_nonsecretor", "nod2_risk"]);
        for subject in ["female_ref", "male_ref"] {
            for p in &cat.presets {
                // the catalog's slider values, sent as an ordinary perturbation, reproduce `preset()` exactly
                let req = PerturbRequest {
                    subject: subject.to_owned(),
                    gene_scales: p.gene_scales.clone(),
                    guild_scales: p.guild_scales.clone(),
                    diet_fiber_g_day: p.diet_fiber_g_day,
                    mouthwash: p.mouthwash,
                };
                let a = serde_json::to_string(&perturb(&req).unwrap()).unwrap();
                let b = serde_json::to_string(&preset(&p.id, subject).unwrap()).unwrap();
                assert_eq!(a, b, "{} / {}", p.id, subject);
                assert!(!p.citations.is_empty() && p.citations.iter().all(|c| c.text.len() > c.pmid.len()), "{}", p.id);
            }
        }
        let ibs = cat.presets.iter().find(|p| p.id == "ibs_d").unwrap();
        for who in ["Pittayanon R et al. (2019)", "Mars RAT et al. (2020)", "Camilleri M (2015)", "Walters JRF et al. (2009)"] {
            assert!(ibs.citations.iter().any(|c| c.text.starts_with(who)), "{who}");
        }
        assert!(ibs.scope_caveat.contains("outside v1 scope"));
        assert!(preset_catalog_json().starts_with("{\"presets\":["));
    }

    #[test]
    fn strict_validation_rejects_bad_antibiotic_days_and_case_folded_duplicates() {
        for bad in [4.75, 4294967300.0, -4294967292.0, f64::NAN, f64::INFINITY, 3.0, 181.0] {
            let out = antibiotic_course_f64_json("female_ref", bad, 20.0);
            assert!(out.contains("\"error\""), "expected error for days={bad}, got {out}");
        }
        assert!(!antibiotic_course_f64_json("female_ref", 60.0, 20.0).contains("\"error\""));

        let dup_gene = perturb_json(r#"{"subject":"female_ref","gene_scales":{"LCT":0.25,"lct":2.0}}"#);
        assert!(dup_gene.contains("\"error\""), "expected duplicate gene error, got {dup_gene}");

        let dup_guild = perturb_json(r#"{"subject":"male_ref","guild_scales":{"Bacteroides":0.25,"bacteroides":2.0}}"#);
        assert!(dup_guild.contains("\"error\""), "expected duplicate guild error, got {dup_guild}");

        // Exact literal duplicate JSON keys MUST fail closed directly in serde MapAccess (PEER_CORE_MODULES_R2)
        let lit_gene = perturb_json(r#"{"subject":"female_ref","gene_scales":{"LCT":0.25,"LCT":2.0}}"#);
        assert!(lit_gene.contains("\"error\""), "expected literal duplicate gene error, got {lit_gene}");
        let lit_guild = perturb_json(r#"{"subject":"male_ref","guild_scales":{"Bacteroides":0.5,"Bacteroides":2.0}}"#);
        assert!(lit_guild.contains("\"error\""), "expected literal duplicate guild error, got {lit_guild}");
    }
}
