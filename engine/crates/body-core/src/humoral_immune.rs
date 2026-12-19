//! Tier 1.3 — Adaptive Humoral Immunity, Complement, FcRn mAb Recycling & Cytokine Storm (CRS)
//! (`humoral_immune.rs`).
//!
//! Pure-Rust, deterministic, mass- and molar-conserving physiological mechanism model implementing
//! Section 1 of `TIER1_T2_FINAL_BATCH_SPEC.md`:
//! - **Adaptive B-cell / IgM / IgG / Memory kinetics**: sterile abstract antigen impulse, finite
//!   eligible precursor pool `B_available`, T-helper-dependent class switching (`Pm` IgM vs `Pg`
//!   IgG), recall memory `M`, and explicit antigen-antibody capture without mass conversion of IgM
//!   into IgG (Korver 1984 PMID 6501888; Ferbas 2013 PMID 23731388).
//! - **FcRn Salvage & Product-Specific ADA**: dual Fc-bearing species (`species_a`, `species_b`)
//!   plus non-FcRn-recycled `IgM` control tracer, shared saturable `R_free = R_tot - sum(R_i) - R_blk`,
//!   receptor-bound FcRn blocker state (Ulrichts 2018 PMID 30040076; Morell 1970 PMID 5443170
//!   measured 21-day turnover for endogenous IgG subclasses — matched by the challenge IgG decay
//!   constant — whereas generic `mab_a`/`mab_b` are synthetic FcRn tracers that do not inherit
//!   endogenous IgG subclass clinical validation),
//!   and strictly product-specific 1:1 ADA complexation (`Bartelds 2011 PMID 21486979`) with exact
//!   `< 1e-12` mass closure across `D + E + R + X + lost`.
//! - **Complement Cascade**: classical, lectin, and alternative pathways with C3b amplification loop
//!   (Ricklin 2010 PMID 20720586; Younger 2010 PMID 20370773; Abe 2020 PMID 31917735), 1:1 molar
//!   cleavage (`C3 -> C3a + C3b`, `C5 -> C5a + C5b`) and molecular-weight mass conservation.
//! - **Cytokine Release Syndrome (CRS)**: separate T-cell (`U_T`) and sepsis (`U_S`) drives,
//!   production-only glucocorticoid suppression (Topp 2021 PMID 34590303; Brudno 2019 PMID 30528964),
//!   and explicit separation of circulating free IL-6 concentration (`il6_free_pg_ml`) from active
//!   IL-6 receptor signalling (`il6_receptor_signal = (1 - theta) * H(c6, K6)`), reproducing the
//!   paradoxical rise in free IL-6 with falling receptor signalling under tocilizumab blockade
//!   (Nishimoto 2008 PMID 18784373; Teachey 2016 PMID 27076371).
//!
//! All 12 cited PMIDs are live-verified retraction/erratum-free (`CITATION_AUDIT.tsv`).
//! Role: `illustrative_mechanism` (`synthetic_mechanism_v1`); never clinical CRS grading or dosing.

use serde::Deserialize;
use serde_json::{json, Value};
mod history;
pub(crate) use history::{blood_fraction, plasma_l, HostHistory, MAX_WINDOW_US};

pub const HUMORAL_IMMUNE_PMIDS: &[&str] = &[
    "6501888",  // Korver 1984 J Immunol Methods (human KLH primary IgM/IgG assay)
    "23731388", // Ferbas 2013 Br J Clin Pharmacol (human KLH B-cell response)
    "5443170",  // Morell 1970 J Clin Invest (human IgG1/2/4 21 d vs IgG3 7.1 d half-lives)
    "30040076", // Ulrichts 2018 J Clin Invest (efgartigimod FcRn blockade spares albumin/IgM)
    "21486979", // Bartelds 2011 JAMA (anti-adalimumab ADA lowers drug concentration)
    "20720586", // Ricklin 2010 Nat Immunol (classical, lectin, alternative complement)
    "20370773", // Younger 2010 Acad Emerg Med (ED sepsis C3a 11.6x, C5a 1.8x)
    "31917735", // Abe 2020 Shock (complement activation in sepsis coagulopathy)
    "18784373", // Nishimoto 2008 Blood (tocilizumab raises free IL-6 while lowering signalling)
    "27076371", // Teachey 2016 Cancer Discov (CAR-T CRS IL-6/IFN-gamma biomarkers)
    "34590303", // Topp 2021 Br J Haematol (earlier steroid management in axi-cel CRS)
    "30528964", // Brudno 2019 Blood Rev (CAR-T toxicity mechanisms and management)
];

const MW_C3_KDA: f64 = 185.0;
const MW_C3A_KDA: f64 = 9.0;
const MW_C3B_KDA: f64 = 176.0;
const MW_C5_KDA: f64 = 190.0;
const MW_C5A_KDA: f64 = 11.0;
const MW_C5B_KDA: f64 = 179.0;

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

fn default_elapsed_min() -> f64 {
    1440.0
}

fn default_one() -> f64 {
    1.0
}

fn default_b_precursor() -> f64 {
    100.0
}

fn default_c3_initial() -> f64 {
    18000.0 // ~6000 nmol/L * 3 L plasma (~1.1 g/L)
}

fn default_c5_initial() -> f64 {
    1200.0 // ~400 nmol/L * 3 L plasma (~75 mg/L)
}

fn default_fcrn_sites() -> f64 {
    400.0 // nmol effective endosomal FcRn binding sites
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HumoralImmuneInput {
    #[serde(default)]
    pub enabled: bool,
    /// Simulation window duration in minutes (0..=43200, default 1440 = 24 h).
    #[serde(default = "default_elapsed_min")]
    pub elapsed_min: f64,

    /// Longitudinal clock for vaccination and the separate biologic assay.
    /// Acute FcRn, complement and CRS challenges retain their own minute window.
    #[serde(default)]
    pub horizon_days: Option<f64>,
    #[serde(default)]
    pub calcineurin_inhibition: f64,
    /// Fractional priming by the specified biologic, never inferred from its name.
    #[serde(default)]
    pub ada_immunogenicity: Option<f64>,
    #[serde(default)]
    pub ada_product: Option<Biologic>,
    /// Single exposure in the product-specific clearance experiment. This
    /// is separate from the two passive FcRn tracers and preformed anti-A.
    #[serde(default)]
    pub biologic_initial_nmol: f64,

    // --- Adaptive B-cell / IgM / IgG / Memory ---
    /// Primary sterile abstract antigen impulse (declared antigen equivalents, 0..=1000).
    #[serde(default)]
    pub antigen_impulse_equiv: f64,
    /// Causal start time for primary antigen impulse (min; >= elapsed_min means zero action).
    #[serde(default)]
    pub antigen_start_min: Option<f64>,
    /// Optional secondary/recall sterile antigen impulse (0..=1000).
    #[serde(default)]
    pub second_antigen_impulse_equiv: f64,
    /// Causal start time for secondary antigen impulse (min).
    #[serde(default)]
    pub second_antigen_start_min: Option<f64>,
    /// Eligible naive B-cell precursor pool (cell-equivalents, 0..=1e6; 0 disables de novo response).
    #[serde(default = "default_b_precursor")]
    pub b_precursor_initial: f64,
    /// Pre-existing antigen-specific memory B cells (cell-equivalents, 0..=1e6).
    #[serde(default)]
    pub initial_memory_cells: f64,
    /// T-helper fraction [0..=1] (0 removes class-switched IgG flux).
    #[serde(default = "default_one")]
    pub helper_fraction: f64,
    /// General adaptive immune suppression fraction [0..=1].
    #[serde(default)]
    pub immune_suppression: f64,

    // --- FcRn mAb Salvage & Product-Specific ADA ---
    /// Initial circulating mAb / IgG species A (nmol, 0..=50000).
    #[serde(default)]
    pub mab_a_initial_nmol: f64,
    /// Initial circulating mAb / IgG species B (nmol, 0..=50000).
    #[serde(default)]
    pub mab_b_initial_nmol: f64,
    /// Initial circulating IgM control tracer (nmol, 0..=50000; NO FcRn recycling!).
    #[serde(default)]
    pub igm_tracer_initial_nmol: f64,
    /// Total endosomal FcRn effective binding sites (nmol, 0..=50000; 0 = FcRn absent).
    #[serde(default = "default_fcrn_sites")]
    pub fcrn_total_sites_nmol: f64,
    /// Exogenous FcRn blocker (e.g., efgartigimod) free endosomal drive (nmol/L, 0..=10000).
    #[serde(default)]
    pub fcrn_blocker_conc_nm: f64,
    /// Causal start time for FcRn blocker (min).
    #[serde(default)]
    pub fcrn_blocker_start_min: Option<f64>,
    /// Relative FcRn binding affinity for species A [0..=5] (1.0 = IgG1/2/4-like; 0.15 = IgG3-like).
    #[serde(default = "default_one")]
    pub mab_a_fcrn_affinity_scale: f64,
    /// Relative FcRn binding affinity for species B [0..=5].
    #[serde(default = "default_one")]
    pub mab_b_fcrn_affinity_scale: f64,
    /// Initial free product-specific anti-A ADA (nmol, 0..=50000). Never binds species B!
    #[serde(default)]
    pub ada_anti_a_initial_nmol: f64,
    /// Association rate scale for anti-A ADA [0..=10] (0 disables ADA binding).
    #[serde(default = "default_one")]
    pub ada_anti_a_affinity_scale: f64,
    /// Neutralising fraction of ADA-drug complex [0..=1].
    #[serde(default = "default_one")]
    pub ada_neutralising_fraction: f64,

    // --- Complement (C3, C3a, C3b, C5, C5a, C5b) ---
    /// Initial intact C3 pool (nmol, 0..=200000; 0 disables C3/C3b -> no C5a on pathway).
    #[serde(default = "default_c3_initial")]
    pub c3_initial_nmol: f64,
    /// Optional preformed C3b pool (nmol, 0..=50000).
    #[serde(default)]
    pub c3b_initial_nmol: f64,
    /// Initial intact C5 pool (nmol, 0..=50000; 0 = C5 depletion while leaving C3 intact).
    #[serde(default = "default_c5_initial")]
    pub c5_initial_nmol: f64,
    /// Classical pathway activation drive U_cl [0..=1].
    #[serde(default)]
    pub complement_classical_drive: f64,
    /// Lectin pathway activation drive U_lect [0..=1].
    #[serde(default)]
    pub complement_lectin_drive: f64,
    /// Alternative pathway activation drive U_alt [0..=1].
    #[serde(default)]
    pub complement_alternative_drive: f64,
    /// C3b alternative amplification gain a [0..=1].
    #[serde(default = "default_one")]
    pub complement_amplification_gain: f64,

    // --- Cytokine Release Syndrome (CRS) ---
    /// Dimensionless T-cell / CAR-T activation trace U_T [0..=1].
    #[serde(default)]
    pub t_cell_activation_drive: f64,
    /// Dimensionless sepsis inflammatory drive U_S [0..=1] (separate from U_T).
    #[serde(default)]
    pub sepsis_inflammation_drive: f64,
    /// Free anti-IL-6R (tocilizumab) receptor occupancy theta [0..=1].
    #[serde(default)]
    pub il6r_blockade_theta: f64,
    /// Causal start time for IL-6R blockade (min).
    #[serde(default)]
    pub il6r_blockade_start_min: Option<f64>,
    /// Production-only glucocorticoid suppression I_steroid [0..=1].
    #[serde(default)]
    pub steroid_suppression: f64,
    /// Causal start time for steroid suppression (min).
    #[serde(default)]
    pub steroid_start_min: Option<f64>,
    /// When true, couples host `living_body` sepsis & catalog tocilizumab/dexamethasone into drives.
    #[serde(default)]
    pub couple_host_context: bool,
}

impl Default for HumoralImmuneInput {
    fn default() -> Self {
        Self {
            enabled: false,
            elapsed_min: default_elapsed_min(),
            horizon_days: None,
            ada_immunogenicity: None,
            ada_product: None,
            biologic_initial_nmol: 0.,
            calcineurin_inhibition: 0.,
            antigen_impulse_equiv: 0.0,
            antigen_start_min: None,
            second_antigen_impulse_equiv: 0.0,
            second_antigen_start_min: None,
            b_precursor_initial: default_b_precursor(),
            initial_memory_cells: 0.0,
            helper_fraction: 1.0,
            immune_suppression: 0.0,
            mab_a_initial_nmol: 0.0,
            mab_b_initial_nmol: 0.0,
            igm_tracer_initial_nmol: 0.0,
            fcrn_total_sites_nmol: default_fcrn_sites(),
            fcrn_blocker_conc_nm: 0.0,
            fcrn_blocker_start_min: None,
            mab_a_fcrn_affinity_scale: 1.0,
            mab_b_fcrn_affinity_scale: 1.0,
            ada_anti_a_initial_nmol: 0.0,
            ada_anti_a_affinity_scale: 1.0,
            ada_neutralising_fraction: 1.0,
            c3_initial_nmol: default_c3_initial(),
            c3b_initial_nmol: 0.0,
            c5_initial_nmol: default_c5_initial(),
            complement_classical_drive: 0.0,
            complement_lectin_drive: 0.0,
            complement_alternative_drive: 0.0,
            complement_amplification_gain: 1.0,
            t_cell_activation_drive: 0.0,
            sepsis_inflammation_drive: 0.0,
            il6r_blockade_theta: 0.0,
            il6r_blockade_start_min: None,
            steroid_suppression: 0.0,
            steroid_start_min: None,
            couple_host_context: false,
        }
    }
}

impl HumoralImmuneInput {
    /// Scale eligible naive cells once. Existing memory, helper, FcRn and
    /// complement inputs keep their own units and trajectories.
    pub(crate) fn bind_btk_fraction(&mut self, observed_fraction: f64) -> Result<(), String> {
        if self.b_precursor_initial != default_b_precursor() {
            return Err("BTK conflicts with an independent b_precursor_initial override".into());
        }
        self.b_precursor_initial = default_b_precursor() * observed_fraction;
        Ok(())
    }

    /// Integrator adapter. Preserve explicitly timed local challenges.
    pub fn at_host(&self, days: f64, calcineurin: f64) -> Self {
        let mut x = self.clone();
        if self.elapsed_min == default_elapsed_min() && x.horizon_days.is_none() {
            x.horizon_days = Some(days);
        }
        if self.couple_host_context {
            x.calcineurin_inhibition = x.calcineurin_inhibition.max(calcineurin.clamp(0., 1.));
        }
        x
    }

    pub fn is_engaged(&self) -> bool {
        self.enabled
            || self.ada_immunogenicity.is_some()
            || self.ada_product.is_some()
            || self.initial_memory_cells > 0.
            || self.antigen_impulse_equiv > 0.0
            || self.second_antigen_impulse_equiv > 0.0
            || self.mab_a_initial_nmol > 0.0
            || self.mab_b_initial_nmol > 0.0
            || self.igm_tracer_initial_nmol > 0.0
            || self.fcrn_blocker_conc_nm > 0.0
            || self.ada_anti_a_initial_nmol > 0.0
            || self.complement_classical_drive > 0.0
            || self.complement_lectin_drive > 0.0
            || self.complement_alternative_drive > 0.0
            || self.t_cell_activation_drive > 0.0
            || self.sepsis_inflammation_drive > 0.0
            || self.il6r_blockade_theta > 0.0
            || self.steroid_suppression > 0.0
            || self.couple_host_context
    }

    pub fn validate(&self) -> Result<(), String> {
        let check = |v: f64, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(lo..=hi).contains(&v) {
                return Err(format!(
                    "humoral_immune.{name} must be finite and within {lo}..={hi}"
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
        check_opt(self.horizon_days, 0., 3650., "horizon_days")?;
        check_opt(self.ada_immunogenicity, 0., 1., "ada_immunogenicity")?;
        check(self.calcineurin_inhibition, 0., 1., "calcineurin_inhibition")?;
        check(self.biologic_initial_nmol, 0., 50000., "biologic_initial_nmol")?;
        if self.biologic_initial_nmol > 0. && self.ada_product.is_none() {
            return Err("specify ada_product for the biologic challenge".into());
        }
        check(self.elapsed_min, 0.0, 43200.0, "elapsed_min")?;
        check(self.antigen_impulse_equiv, 0.0, 1000.0, "antigen_impulse_equiv")?;
        check_opt(self.antigen_start_min, 0.0, 3650. * DAY, "antigen_start_min")?;
        check(
            self.second_antigen_impulse_equiv,
            0.0,
            1000.0,
            "second_antigen_impulse_equiv",
        )?;
        check_opt(
            self.second_antigen_start_min,
            0.0,
            3650. * DAY,
            "second_antigen_start_min",
        )?;
        check(self.b_precursor_initial, 0.0, 1e6, "b_precursor_initial")?;
        check(self.initial_memory_cells, 0.0, 1e6, "initial_memory_cells")?;
        check(self.helper_fraction, 0.0, 1.0, "helper_fraction")?;
        check(self.immune_suppression, 0.0, 1.0, "immune_suppression")?;
        check(self.mab_a_initial_nmol, 0.0, 50000.0, "mab_a_initial_nmol")?;
        check(self.mab_b_initial_nmol, 0.0, 50000.0, "mab_b_initial_nmol")?;
        check(
            self.igm_tracer_initial_nmol,
            0.0,
            50000.0,
            "igm_tracer_initial_nmol",
        )?;
        check(
            self.fcrn_total_sites_nmol,
            0.0,
            50000.0,
            "fcrn_total_sites_nmol",
        )?;
        check(
            self.fcrn_blocker_conc_nm,
            0.0,
            10000.0,
            "fcrn_blocker_conc_nm",
        )?;
        check_opt(
            self.fcrn_blocker_start_min,
            0.0,
            43200.0,
            "fcrn_blocker_start_min",
        )?;
        check(
            self.mab_a_fcrn_affinity_scale,
            0.0,
            5.0,
            "mab_a_fcrn_affinity_scale",
        )?;
        check(
            self.mab_b_fcrn_affinity_scale,
            0.0,
            5.0,
            "mab_b_fcrn_affinity_scale",
        )?;
        check(
            self.ada_anti_a_initial_nmol,
            0.0,
            50000.0,
            "ada_anti_a_initial_nmol",
        )?;
        check(
            self.ada_anti_a_affinity_scale,
            0.0,
            10.0,
            "ada_anti_a_affinity_scale",
        )?;
        check(
            self.ada_neutralising_fraction,
            0.0,
            1.0,
            "ada_neutralising_fraction",
        )?;
        check(self.c3_initial_nmol, 0.0, 200000.0, "c3_initial_nmol")?;
        check(self.c3b_initial_nmol, 0.0, 50000.0, "c3b_initial_nmol")?;
        check(self.c5_initial_nmol, 0.0, 50000.0, "c5_initial_nmol")?;
        check(
            self.complement_classical_drive,
            0.0,
            1.0,
            "complement_classical_drive",
        )?;
        check(
            self.complement_lectin_drive,
            0.0,
            1.0,
            "complement_lectin_drive",
        )?;
        check(
            self.complement_alternative_drive,
            0.0,
            1.0,
            "complement_alternative_drive",
        )?;
        check(
            self.complement_amplification_gain,
            0.0,
            1.0,
            "complement_amplification_gain",
        )?;
        check(
            self.t_cell_activation_drive,
            0.0,
            1.0,
            "t_cell_activation_drive",
        )?;
        check(
            self.sepsis_inflammation_drive,
            0.0,
            1.0,
            "sepsis_inflammation_drive",
        )?;
        check(self.il6r_blockade_theta, 0.0, 1.0, "il6r_blockade_theta")?;
        check_opt(
            self.il6r_blockade_start_min,
            0.0,
            43200.0,
            "il6r_blockade_start_min",
        )?;
        check(self.steroid_suppression, 0.0, 1.0, "steroid_suppression")?;
        check_opt(self.steroid_start_min, 0.0, 3650. * DAY, "steroid_start_min")?;
        Ok(())
    }
}

#[derive(Debug, Clone, Copy)]
pub struct HumoralContext {
    pub is_male: bool,
    pub plasma_volume_l: f64,
    pub host_sepsis_drive: f64,
    pub host_tocilizumab_occ: f64,
    pub host_glucocorticoid_suppression: f64,
}

#[derive(Debug, Clone)]
pub struct HumoralOutput {
    pub active: bool,
    pub il6_free_pg_ml: f64,
    pub(crate) effective_blockade: f64,
    pub il6_receptor_signal: f64,
    pub ifng_pg_ml: f64,
    pub c5a_nmol_l: f64,
    pub mab_a_remaining_nmol: f64,
    pub mab_b_remaining_nmol: f64,
    pub max_conservation_error: f64,
    pub json: Value,
}

#[derive(Debug, Clone)]
struct HumoralState {
    // FcRn & ADA: species A, species B, blocker, IgM control
    d_a: f64,
    e_a: f64,
    r_a: f64,
    x_a: f64,
    lost_cat_a: f64,
    lost_ada_a: f64,
    d_b: f64,
    e_b: f64,
    r_b: f64,
    x_b: f64,
    lost_cat_b: f64,
    lost_ada_b: f64,
    r_blk: f64,
    ada_free_a: f64,
    ada_lost_a: f64,
    igm_tr: f64,
    igm_tr_lost: f64,
    // Complement
    z_conv: f64,
    c3: f64,
    c3_cleaved: f64,
    c3a: f64,
    c3a_cleared: f64,
    c3b: f64,
    c3b_cleared: f64,
    c5: f64,
    c5_cleaved: f64,
    c5a: f64,
    c5a_cleared: f64,
    c5b: f64,
    c5b_cleared: f64,
    // Cytokines (challenge increments in pg)
    ifng_pg: f64,
    il6_pg: f64,
}

fn push_unique_bp(bps: &mut Vec<f64>, t: f64, end: f64) {
    if t > 0.0 && t < end {
        bps.push(t);
    }
}

/// Name the challenge product explicitly. The class-level response is not
/// an estimate of any product's clinical immunogenicity or dosing schedule.
#[derive(Clone, Copy, Debug, Deserialize, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Biologic {
    Lecanemab,
    Pembrolizumab,
    Tocilizumab,
}

const DAY: f64 = 1440.;
const KG: f64 = std::f64::consts::LN_2 / 21.;
const KM: f64 = std::f64::consts::LN_2 / 5.;

// Per-day turnover of presented antigen/committed precursors, blasts,
// germinal centres, IgM/IgG plasma cells, long-lived cells, memory,
// recall precursors/plasma cells and three separate antibody inventories.
// Lifetimes and cell yields are illustrative. No IgM mass becomes IgG.
const RATES: [f64; 12] = [0.9, 0.45, 0.25, 0.26, 0.12, 0.002, 0.0006, 1.6, 0.95, KM, KG, KG];
const PRESENT: usize = 0;
const BLAST: usize = 1;
const GC: usize = 2;
const PM: usize = 3;
const PG: usize = 4;
const LONG: usize = 5;
const MEMORY: usize = 6;
const PRIMED: usize = 7;
const RECALL: usize = 8;
const IGM: usize = 9;
const IGG: usize = 10;
const MATURE: usize = 11;

#[derive(Default)]
struct Response {
    pools: [f64; 12],
    naive: f64,
    antigen: f64,
    delivered: f64,
    captured: f64,
    cleared: f64,
    produced_m: f64,
    produced_g: f64,
    auc_g: f64,
}

impl Response {
    fn new(naive: f64, memory: f64) -> Self {
        let mut r = Self { naive, ..Default::default() };
        r.pools[MEMORY] = memory;
        r
    }

    fn igg(&self) -> f64 {
        self.pools[IGG] + self.pools[MATURE]
    }

    // Feedback at exposure. Pre-existing antibodies sequester the new
    // antigen; both free antigen and immune complexes can be presented.
    // Recall recruits only memory already present at the pulse.
    fn pulse(&mut self, dose: f64, activity: f64) {
        let ab = self.pools[IGM] + self.igg();
        let captured = (dose * hill(ab, 10.)).min(ab);
        if ab > 0. {
            for i in [IGM, IGG, MATURE] {
                self.pools[i] *= 1. - captured / ab;
            }
        }
        self.captured += captured;
        self.delivered += dose;
        self.antigen += dose - captured;
        let presented = dose - 0.5 * captured;
        let primary = self.naive * activity * hill(presented, 10.);
        let recall = self.pools[MEMORY] * activity * hill(presented, 2.);
        self.naive -= primary;
        self.pools[MEMORY] -= recall;
        self.pools[PRESENT] += primary;
        self.pools[PRIMED] += recall;
    }

    // Exact linear ODE propagation between exposure and steroid edges.
    // Each donor contributes a sum of exponentials; convolution with
    // recipient loss k_i maps mode j to (exp(-k_j t)-exp(-k_i t))/(k_i-k_j).
    // The equal IgG loss rates occur only on independent terminal branches.
    fn advance(&mut self, days: f64, help: f64, output: f64) {
        if days <= 0. { return; }
        let cleared = moved(self.antigen, RATES[PRESENT], days);
        self.antigen -= cleared;
        self.cleared += cleared;
        let decay = RATES.map(|k| -(-k * days).exp_m1());
        let mut modes = [[0.; 12]; 12];
        let mut integral = [0.; 12];
        for i in 0..12 {
            let mut initial = self.pools[i];
            let mut receive = |donor: usize, k: f64| {
                for j in 0..=donor {
                    let w = k * modes[donor][j] / (RATES[i] - RATES[j]);
                    modes[i][j] += w;
                    initial -= w;
                }
            };
            match i {
                BLAST => receive(PRESENT, 0.9),
                GC => receive(BLAST, 0.25 * help),
                PM => receive(BLAST, 0.15),
                PG => receive(GC, 0.16),
                LONG => receive(GC, 0.004),
                MEMORY => receive(GC, 0.075),
                RECALL => receive(PRIMED, 1.6 * help),
                IGM => {
                    receive(PM, output);
                    receive(RECALL, 0.15 * output);
                }
                IGG => {
                    receive(PG, output);
                    receive(LONG, output);
                }
                // A larger plasmablast burst and greater binding potency
                // represent expansion of affinity-selected memory clones.
                MATURE => receive(RECALL, 40. * output),
                _ => {}
            }
            modes[i][i] = initial;
            let mut delta = 0.;
            for j in 0..=i {
                let lost = modes[i][j] * decay[j];
                delta += lost;
                integral[i] += lost / RATES[j];
            }
            self.pools[i] = (self.pools[i] - delta).max(0.);
        }
        self.produced_m += output * (integral[PM] + 0.15 * integral[RECALL]).max(0.);
        self.produced_g += output * (integral[PG] + integral[LONG] + 40. * integral[RECALL]).max(0.);
        self.auc_g += (integral[IGG] + integral[MATURE]).max(0.);
    }

    fn simulate(input: &HumoralImmuneInput, days: f64, steroid: f64, product: bool) -> Self {
        let mut response = Self::new(input.b_precursor_initial,
            if product { 0. } else { input.initial_memory_cells });
        let mut pulses = if product {
            [(0., input.biologic_initial_nmol), (f64::INFINITY, 0.)]
        } else {
            [(input.antigen_start_min.unwrap_or(0.) / DAY, input.antigen_impulse_equiv),
             (input.second_antigen_start_min.unwrap_or(f64::INFINITY) / DAY,
              input.second_antigen_impulse_equiv)]
        };
        if pulses[1].0 < pulses[0].0 { pulses.swap(0, 1); }
        let steroid_day = input.steroid_start_min.unwrap_or(0.) / DAY;
        let help = input.helper_fraction * (1. - input.calcineurin_inhibition);
        let mut clock = 0.;
        for (time, dose) in pulses.into_iter().chain([(days, 0.)]) {
            if time > days || (dose == 0. && time != days) { continue; }
            if clock < steroid_day && steroid_day < time && steroid > 0. {
                response.advance(steroid_day - clock, help, 1.);
                clock = steroid_day;
            }
            let output = if clock >= steroid_day { 1. - steroid } else { 1. };
            response.advance(time - clock, help, output);
            clock = time;
            if time < days && dose > 0. {
                let specific = if product { input.ada_immunogenicity.unwrap_or(0.) } else { 1. };
                response.pulse(dose, (1. - input.immune_suppression) * specific);
            }
        }
        response
    }
}

pub fn evaluate_humoral_immune(input: &HumoralImmuneInput, ctx: HumoralContext) -> HumoralOutput {
    evaluate_at(input, ctx, 0., &[], None)
}

pub(crate) fn evaluate_at(
    input: &HumoralImmuneInput, ctx: HumoralContext, catalog_start_min: f64,
    sepsis_edges: &[(f64, f64)],
    host_history: Option<&HostHistory>,
) -> HumoralOutput {
    if !input.is_engaged() {
        let json = json!({
            "active": false,
            "role": "illustrative_mechanism",
            "parameter_revision": "synthetic_mechanism_v1",
            "as_of_min": 0.0,
            "crs_clinical_grade": Value::Null,
            "pmids": HUMORAL_IMMUNE_PMIDS,
        });
        return HumoralOutput {
            active: false,
            il6_free_pg_ml: 0.0,
            effective_blockade: 0.,
            il6_receptor_signal: 0.0,
            ifng_pg_ml: 0.0,
            c5a_nmol_l: 0.0,
            mab_a_remaining_nmol: 0.0,
            mab_b_remaining_nmol: 0.0,
            max_conservation_error: 0.0,
            json,
        };
    }

    let points = host_history.map_or(&[][..], |trace| trace.points.as_slice());
    let mut vp_l = points.first().map_or(ctx.plasma_volume_l.max(1.5), |p| p.plasma_l);

    let combined = |host: f64| if input.couple_host_context {
        (1.0 - (1.0 - input.sepsis_inflammation_drive) * (1.0 - host))
            .clamp(0.0, 1.0)
    } else {
        input.sepsis_inflammation_drive
    };
    let mut u_s_eff = combined(ctx.host_sepsis_drive);
    let catalog = if input.couple_host_context { ctx.host_tocilizumab_occ } else { 0. };
    let steroid_base = if input.couple_host_context {
        input
            .steroid_suppression
            .max(ctx.host_glucocorticoid_suppression)
    } else {
        input.steroid_suppression
    };

    let t_end = input.elapsed_min;
    let days = input.horizon_days.unwrap_or(t_end / DAY);
    let antigen_active = input.antigen_impulse_equiv > 0. || input.second_antigen_impulse_equiv > 0.
        || input.initial_memory_cells > 0.;
    let adaptive = if antigen_active {
        Response::simulate(input, days, steroid_base, false)
    } else {
        Response::new(input.b_precursor_initial, 0.)
    };
    let t_blk = input.fcrn_blocker_start_min.unwrap_or(0.0);
    let t_toci = input.il6r_blockade_start_min.unwrap_or(0.0);
    let t_ster = input.steroid_start_min.unwrap_or(0.0);

    let mut st = HumoralState {
        d_a: input.mab_a_initial_nmol,
        e_a: 0.0,
        r_a: 0.0,
        x_a: 0.0,
        lost_cat_a: 0.0,
        lost_ada_a: 0.0,
        d_b: input.mab_b_initial_nmol,
        e_b: 0.0,
        r_b: 0.0,
        x_b: 0.0,
        lost_cat_b: 0.0,
        lost_ada_b: 0.0,
        r_blk: 0.0,
        ada_free_a: input.ada_anti_a_initial_nmol,
        ada_lost_a: 0.0,
        igm_tr: input.igm_tracer_initial_nmol,
        igm_tr_lost: 0.0,
        z_conv: 0.0,
        c3: input.c3_initial_nmol,
        c3_cleaved: 0.0,
        c3a: 0.0,
        c3a_cleared: 0.0,
        c3b: input.c3b_initial_nmol,
        c3b_cleared: 0.0,
        c5: input.c5_initial_nmol,
        c5_cleaved: 0.0,
        c5a: 0.0,
        c5a_cleared: 0.0,
        c5b: 0.0,
        c5b_cleared: 0.0,
        ifng_pg: 0.0,
        il6_pg: 0.0,
    };


    // Collect exact event breakpoints ONLY for active non-zero schedules (inert zero-exposure
    // schedules NEVER insert a knot and leave histories bit-identical!).
    let mut bps = vec![0.0_f64, t_end];
    if input.fcrn_blocker_conc_nm > 0.0 {
        push_unique_bp(&mut bps, t_blk, t_end);
    }
    if input.il6r_blockade_theta > 0.0 {
        push_unique_bp(&mut bps, t_toci, t_end);
    }
    for &(minute, _) in sepsis_edges {
        push_unique_bp(&mut bps, minute, t_end);
    }
    for point in points {
        push_unique_bp(&mut bps, point.at_us as f64 / 60_000_000., t_end);
    }
    if catalog > 0. {
        push_unique_bp(&mut bps, catalog_start_min, t_end);
    }
    if input.steroid_suppression > 0.0 || (points.is_empty() && steroid_base > 0.0) {
        push_unique_bp(&mut bps, t_ster, t_end);
    }
    bps.sort_by(|a, b| a.total_cmp(b));
    bps.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

    // Declared illustrative mechanism parameters (synthetic_mechanism_v1, per min):
    let k_igm_decay = 9.6e-5_f64; // passive tracer, no FcRn salvage

    // FcRn kinetics (per min)
    let k_pin = 1.2e-3_f64;
    let k_on_fcrn = 4.0e-4_f64; // L / (nmol*min)
    let k_off_fcrn = 4.0e-3_f64;
    let k_recy = 2.5e-2_f64;
    let k_cat = 1.8e-2_f64;
    let k_on_blk = 6.0e-4_f64;
    let k_off_blk = 2.0e-3_f64;
    // ADA kinetics
    let k_on_ada = 5.0e-4_f64 * input.ada_anti_a_affinity_scale;
    let k_off_ada = 1.5e-4_f64;
    let k_x_loss = 4.0e-3_f64;

    // Complement kinetics
    let tau_z = 5.0_f64;
    let k_b_amp = 400.0_f64;
    let k_b5 = 250.0_f64;
    let k3_rate = 1.2e-3_f64;
    let k5_rate = 1.6e-3_f64;
    let k_c3a_clear = 0.04_f64;
    let k_c3b_clear = 0.015_f64;
    let k_c5a_clear = 0.05_f64;
    let k_c5b_clear = 0.01_f64;

    // CRS kinetics (pg/min, pg/mL)
    let s_t_g = 420.0_f64;
    let s_s_g = 110.0_f64;
    let k_gamma = 0.008_f64;
    let s_t_6 = 900.0_f64;
    let s_s_6 = 650.0_f64;
    let s_g_6 = 500.0_f64;
    let k_g_half = 80.0_f64; // pg/mL
    let s_5_6 = 280.0_f64;
    let k_5_half = 10.0_f64; // nmol/L
    let k0_il6 = 0.004_f64; // non-receptor clearance /min
    let vmax_r_il6 = 2400.0_f64; // pg/min receptor-mediated IL-6R internalisation
    let k6_half = 25.0_f64; // pg/mL

    let mut min_r_free = input.fcrn_total_sites_nmol;
    let mut peak_il6_pg_ml = 0.0_f64;
    let mut peak_il6_signal = 0.0_f64;
    let mut peak_ifng_pg_ml = 0.0_f64;
    let mut peak_c5a_nmol_l = 0.0_f64;
    let mut il6_signal_auc_min = 0.0_f64;
    let mut mab_a_auc_nmol_min = 0.0_f64;
    let mut mab_b_auc_nmol_min = 0.0_f64;

    // With no fast drive all fast pools are stationary. Never integrate a
    // year of quarter-minute FcRn/CRS ticks to observe a vaccine response.
    if input.mab_a_initial_nmol == 0. && input.mab_b_initial_nmol == 0.
        && input.igm_tracer_initial_nmol == 0. && input.fcrn_blocker_conc_nm == 0.
        && input.complement_classical_drive == 0. && input.complement_lectin_drive == 0.
        && input.complement_alternative_drive == 0. && input.c3b_initial_nmol == 0.
        && input.t_cell_activation_drive == 0. && u_s_eff == 0. && points.is_empty()
    {
        bps.clear();
    }
    let mut edges = sepsis_edges.iter().copied().peekable();
    let mut host = points.iter().peekable();
    let mut host_suppression = 0.0_f64;
    let mut prev_t = 0.0_f64;
    for &next_t in bps.iter().skip(1) {
        let seg_len = next_t - prev_t;
        if seg_len <= 0.0 {
            continue;
        }
        while let Some(&(minute, drive)) = edges.peek() {
            if minute > prev_t { break; }
            u_s_eff = combined(drive);
            edges.next();
        }
        let blk_conc = if prev_t + 1e-12 >= t_blk {
            input.fcrn_blocker_conc_nm
        } else {
            0.0
        };
        // Left edge for integration, strict right edge for observation.
        let theta_now = (if prev_t >= t_toci { input.il6r_blockade_theta } else { 0. })
            .max(if prev_t >= catalog_start_min { catalog } else { 0. });
        while let Some(point) = host.peek() {
            if point.at_us as f64 / 60_000_000. > prev_t { break; }
            vp_l = point.plasma_l;
            host_suppression = point.suppression;
            host.next();
        }
        let vp_ml = vp_l * 1000.0;
        let v_endo_l = 0.015 * vp_l;
        // A prescribed start gates only that prescription. The endogenous
        // host input is already evaluated on its own exposure clock.
        let prescribed = if prev_t + 1e-12 >= t_ster {
            if points.is_empty() { steroid_base } else { input.steroid_suppression }
        } else { 0.0 };
        let ster_now = prescribed.max(host_suppression);

        // Fixed uniform time step (DT_FIXED = 0.25 min) with exact fractional remainder step per
        // segment: guarantees strict prefix invariance across t_end (e.g. 60 -> 60.000001 -> 120)
        // and strictly monotone non-decreasing cumulative losses!
        const DT_FIXED: f64 = 0.25;
        let full_steps = (seg_len / DT_FIXED).floor() as usize;
        let rem_dt = seg_len - (full_steps as f64) * DT_FIXED;
        let total_steps = full_steps + usize::from(rem_dt > 1e-12);

        for step_idx in 0..total_steps {
            let dt = if step_idx < full_steps {
                DT_FIXED
            } else {
                rem_dt
            };
            // --- 2) FcRn salvage & product-specific ADA ---
            let r_free = (input.fcrn_total_sites_nmol - st.r_a - st.r_b - st.r_blk).max(0.0);
            min_r_free = min_r_free.min(r_free);

            let pin_a = moved(st.d_a, k_pin, dt);
            let pin_b = moved(st.d_b, k_pin, dt);

            // Competing endosomal FcRn binding AND catabolism integrated simultaneously against
            // the SAME available pool (proportional competing flux split, capped conservatively at r_free).
            let k_bind_a = if r_free > 0.0 && input.mab_a_fcrn_affinity_scale > 0.0 {
                (k_on_fcrn * input.mab_a_fcrn_affinity_scale / v_endo_l) * r_free
            } else {
                0.0
            };
            let k_tot_ea = k_bind_a + k_cat;
            let ea_out = moved(st.e_a, k_tot_ea, dt);
            let bind_a_raw = if k_tot_ea > 0.0 {
                ea_out * (k_bind_a / k_tot_ea)
            } else {
                0.0
            };
            let cat_a = ea_out - bind_a_raw;

            let k_bind_b = if r_free > 0.0 && input.mab_b_fcrn_affinity_scale > 0.0 {
                (k_on_fcrn * input.mab_b_fcrn_affinity_scale / v_endo_l) * r_free
            } else {
                0.0
            };
            let k_tot_eb = k_bind_b + k_cat;
            let eb_out = moved(st.e_b, k_tot_eb, dt);
            let bind_b_raw = if k_tot_eb > 0.0 {
                eb_out * (k_bind_b / k_tot_eb)
            } else {
                0.0
            };
            let cat_b = eb_out - bind_b_raw;

            let bind_blk_raw = if r_free > 0.0 && blk_conc > 0.0 {
                moved(r_free, k_on_blk * blk_conc, dt)
            } else {
                0.0
            };
            let sum_bind = bind_a_raw + bind_b_raw + bind_blk_raw;
            let bind_scale = if sum_bind > r_free && sum_bind > 0.0 {
                r_free / sum_bind
            } else {
                1.0
            };
            let bind_a = bind_a_raw * bind_scale;
            let bind_b = bind_b_raw * bind_scale;
            let bind_blk = bind_blk_raw * bind_scale;

            // Competing exit from R (off + recycle)
            let k_r_a = k_off_fcrn + k_recy;
            let r_a_out = moved(st.r_a, k_r_a, dt);
            let off_a = r_a_out * (k_off_fcrn / k_r_a);
            let recy_a = r_a_out * (k_recy / k_r_a);

            let k_r_b = k_off_fcrn + k_recy;
            let r_b_out = moved(st.r_b, k_r_b, dt);
            let off_b = r_b_out * (k_off_fcrn / k_r_b);
            let recy_b = r_b_out * (k_recy / k_r_b);

            let off_blk = moved(st.r_blk, k_off_blk, dt);

            // Product-specific ADA binding to species A ONLY (never binds species B!)
            let d_a_avail = (st.d_a - pin_a).max(0.0);
            let ada_bind_raw = if k_on_ada > 0.0 && st.ada_free_a > 0.0 && d_a_avail > 0.0 {
                moved(d_a_avail, (k_on_ada / vp_l) * st.ada_free_a, dt).min(st.ada_free_a)
            } else {
                0.0
            };
            let x_out_tot = moved(st.x_a, k_off_ada + k_x_loss, dt);
            let ada_off = x_out_tot * (k_off_ada / (k_off_ada + k_x_loss));
            let x_clear = x_out_tot * (k_x_loss / (k_off_ada + k_x_loss));

            // Commit FcRn & ADA conservatively
            st.d_a = (st.d_a - pin_a + recy_a - ada_bind_raw + ada_off).max(0.0);
            st.e_a = (st.e_a + pin_a - bind_a + off_a - cat_a).max(0.0);
            st.r_a = (st.r_a + bind_a - off_a - recy_a).max(0.0);
            st.x_a = (st.x_a + ada_bind_raw - ada_off - x_clear).max(0.0);
            st.lost_cat_a += cat_a;
            st.lost_ada_a += x_clear;
            st.ada_free_a = (st.ada_free_a - ada_bind_raw + ada_off).max(0.0);
            st.ada_lost_a += x_clear;

            st.d_b = (st.d_b - pin_b + recy_b).max(0.0);
            st.e_b = (st.e_b + pin_b - bind_b + off_b - cat_b).max(0.0);
            st.r_b = (st.r_b + bind_b - off_b - recy_b).max(0.0);
            st.lost_cat_b += cat_b;

            st.r_blk = (st.r_blk + bind_blk - off_blk).max(0.0);

            // IgM control tracer (strictly NO FcRn recycling)
            let igm_tr_loss = moved(st.igm_tr, k_igm_decay, dt);
            st.igm_tr -= igm_tr_loss;
            st.igm_tr_lost += igm_tr_loss;

            // Active (non-neutralised) circulating drug AUC
            let active_a = st.d_a + (1.0 - input.ada_neutralising_fraction) * st.x_a;
            mab_a_auc_nmol_min += active_a * dt;
            mab_b_auc_nmol_min += st.d_b * dt;

            // --- 3) Complement cascade ---
            // Sepsis inflammation can engage alternative/lectin complement even with zero CAR-T
            let u_alt_eff = (1.0
                - (1.0 - input.complement_alternative_drive) * (1.0 - 0.55 * u_s_eff))
                .clamp(0.0, 1.0);
            let u_cl = input.complement_classical_drive;
            let u_lect = input.complement_lectin_drive;
            let amp = input.complement_amplification_gain * hill(st.c3b, k_b_amp);
            let z_target = 1.0 - (1.0 - u_cl) * (1.0 - u_lect) * (1.0 - u_alt_eff) * (1.0 - amp);
            let alpha_z = -(-dt / tau_z).exp_m1();
            st.z_conv = (st.z_conv + alpha_z * (z_target - st.z_conv)).clamp(0.0, 1.0);

            let v3 = moved(st.c3, k3_rate * st.z_conv, dt);
            let c5_conv_act = st.z_conv * hill(st.c3b, k_b5);
            let v5 = moved(st.c5, k5_rate * c5_conv_act, dt);

            let c3a_clr = moved(st.c3a, k_c3a_clear, dt);
            let c3b_clr = moved(st.c3b, k_c3b_clear, dt);
            let c5a_clr = moved(st.c5a, k_c5a_clear, dt);
            let c5b_clr = moved(st.c5b, k_c5b_clear, dt);

            st.c3 -= v3;
            st.c3_cleaved += v3;
            st.c3a = (st.c3a + v3 - c3a_clr).max(0.0);
            st.c3a_cleared += c3a_clr;
            st.c3b = (st.c3b + v3 - c3b_clr).max(0.0);
            st.c3b_cleared += c3b_clr;

            st.c5 -= v5;
            st.c5_cleaved += v5;
            st.c5a = (st.c5a + v5 - c5a_clr).max(0.0);
            st.c5a_cleared += c5a_clr;
            st.c5b = (st.c5b + v5 - c5b_clr).max(0.0);
            st.c5b_cleared += c5b_clr;

            let c5a_nm = st.c5a / vp_l;
            peak_c5a_nmol_l = peak_c5a_nmol_l.max(c5a_nm);

            // --- 4) Cytokine Release Syndrome (CRS) ---
            let prod_ifng =
                (s_t_g * input.t_cell_activation_drive + s_s_g * u_s_eff) * (1.0 - ster_now);
            let ifng_loss = moved(st.ifng_pg, k_gamma, dt);
            st.ifng_pg = (st.ifng_pg + prod_ifng * dt - ifng_loss).max(0.0);
            let c_gamma_pg_ml = st.ifng_pg / vp_ml;

            let prod_il6 = (s_t_6 * input.t_cell_activation_drive
                + s_s_6 * u_s_eff
                + s_g_6 * hill(c_gamma_pg_ml, k_g_half)
                + s_5_6 * hill(c5a_nm, k_5_half))
                * (1.0 - ster_now);
            let c6_pg_ml = st.il6_pg / vp_ml;
            let h_c6 = hill(c6_pg_ml, k6_half);
            let il6_rec_clear_rate = if st.il6_pg > 0.0 {
                vmax_r_il6 * (1.0 - theta_now) * h_c6 / st.il6_pg
            } else {
                0.0
            };
            let il6_loss = moved(st.il6_pg, k0_il6 + il6_rec_clear_rate, dt);
            st.il6_pg = (st.il6_pg + prod_il6 * dt - il6_loss).max(0.0);

            let c6_after = st.il6_pg / vp_ml;
            let sig_after = (1.0 - theta_now) * hill(c6_after, k6_half);
            peak_ifng_pg_ml = peak_ifng_pg_ml.max(c_gamma_pg_ml);
            peak_il6_pg_ml = peak_il6_pg_ml.max(c6_after);
            peak_il6_signal = peak_il6_signal.max(sig_after);
            il6_signal_auc_min += sig_after * dt;
        }
        prev_t = next_t;
    }

    // Final exact conservation ledgers
    let ag_res =
        (adaptive.antigen + adaptive.captured + adaptive.cleared - adaptive.delivered).abs();
    let mab_a_res =
        (st.d_a + st.e_a + st.r_a + st.x_a + st.lost_cat_a + st.lost_ada_a - input.mab_a_initial_nmol)
            .abs();
    let mab_b_res =
        (st.d_b + st.e_b + st.r_b + st.x_b + st.lost_cat_b + st.lost_ada_b - input.mab_b_initial_nmol)
            .abs();
    let ada_a_res = (st.ada_free_a + st.x_a + st.ada_lost_a - input.ada_anti_a_initial_nmol).abs();
    let igm_tr_res = (st.igm_tr + st.igm_tr_lost - input.igm_tracer_initial_nmol).abs();
    let c3_molar_res = (st.c3 + st.c3_cleaved - input.c3_initial_nmol).abs();
    let c3a_molar_res = (st.c3a + st.c3a_cleared - st.c3_cleaved).abs();
    let c3b_molar_res = (st.c3b + st.c3b_cleared - (input.c3b_initial_nmol + st.c3_cleaved)).abs();
    let c5_molar_res = (st.c5 + st.c5_cleaved - input.c5_initial_nmol).abs();
    let c5a_molar_res = (st.c5a + st.c5a_cleared - st.c5_cleaved).abs();
    let c5b_molar_res = (st.c5b + st.c5b_cleared - st.c5_cleaved).abs();
    // Molecular weight closure (kDa * nmol = ug-scale)
    let c3_mw_res = (st.c3 * MW_C3_KDA
        + (st.c3a + st.c3a_cleared) * MW_C3A_KDA
        + (st.c3b + st.c3b_cleared - input.c3b_initial_nmol) * MW_C3B_KDA
        - input.c3_initial_nmol * MW_C3_KDA)
        .abs();
    let c5_mw_res = (st.c5 * MW_C5_KDA
        + (st.c5a + st.c5a_cleared) * MW_C5A_KDA
        + (st.c5b + st.c5b_cleared) * MW_C5B_KDA
        - input.c5_initial_nmol * MW_C5_KDA)
        .abs();

    let max_err = [
        ag_res,
        mab_a_res,
        mab_b_res,
        ada_a_res,
        igm_tr_res,
        c3_molar_res,
        c3a_molar_res,
        c3b_molar_res,
        c5_molar_res,
        c5a_molar_res,
        c5b_molar_res,
        c3_mw_res / MW_C3_KDA,
        c5_mw_res / MW_C5_KDA,
    ]
    .into_iter()
    .fold(0.0_f64, f64::max);

    // Explicit occupancy at the origin is an initial condition. A catalog
    // dose and any later scheduled onset still require elapsed exposure.
    let initial = t_end == 0. && t_toci == 0.;
    let theta_final = (if initial || t_end > t_toci { input.il6r_blockade_theta } else { 0. })
        .max(if t_end > catalog_start_min { catalog } else { 0. });
    let vp_ml = vp_l * 1000.0;
    let il6_free_pg_ml = st.il6_pg / vp_ml;
    let il6_receptor_signal = (1.0 - theta_final) * hill(il6_free_pg_ml, k6_half);
    let ifng_pg_ml = st.ifng_pg / vp_ml;
    let c3a_nmol_l = st.c3a / vp_l;
    let c5a_nmol_l = st.c5a / vp_l;
    let mab_a_remaining = st.d_a + st.e_a + st.r_a;
    let mab_b_remaining = st.d_b + st.e_b + st.r_b;
    let active_mab_a_nmol = st.d_a + (1.0 - input.ada_neutralising_fraction) * st.x_a;

    let mut json = json!({
        "active": true,
        "role": "illustrative_mechanism",
        "parameter_revision": "synthetic_mechanism_v1",
        "as_of_min": round4(t_end),
        "subject_sex": if ctx.is_male { "male_ref" } else { "female_ref" },
        "plasma_volume_l": round4(vp_l),
        "adaptive_humoral": {
            "antigen_remaining_equiv": round6(adaptive.antigen),
            "antigen_captured_equiv": round6(adaptive.captured),
            "b_precursor_remaining": round4(adaptive.naive),
            "b_activated_cells": round4(adaptive.pools[BLAST]),
            "plasma_igm_cells": round4(adaptive.pools[PM]),
            "plasma_igg_cells": round4(adaptive.pools[PG] + adaptive.pools[LONG] + adaptive.pools[RECALL]),
            "memory_b_cells": round4(adaptive.pools[MEMORY]),
            "challenge_igm_nmol": round6(adaptive.pools[IGM]),
            "challenge_igg_nmol": round6(adaptive.igg()),
            "challenge_igm_produced_nmol": round6(adaptive.produced_m),
            "challenge_igg_produced_nmol": round6(adaptive.produced_g),
        },
        "fcrn_and_ada": {
            "mab_a_circulating_nmol": round6(st.d_a),
            "mab_a_active_nmol": round6(active_mab_a_nmol),
            "mab_a_remaining_total_nmol": round6(mab_a_remaining),
            "mab_a_ada_complex_nmol": round6(st.x_a),
            "mab_a_catabolised_nmol": round6(st.lost_cat_a),
            "mab_a_active_auc_nmol_min": round4(mab_a_auc_nmol_min),
            "mab_b_circulating_nmol": round6(st.d_b),
            "mab_b_remaining_total_nmol": round6(mab_b_remaining),
            "mab_b_ada_complex_nmol": round6(st.x_b),
            "mab_b_auc_nmol_min": round4(mab_b_auc_nmol_min),
            "ada_anti_a_free_nmol": round6(st.ada_free_a),
            "fcrn_blocker_bound_nmol": round6(st.r_blk),
            "fcrn_min_free_sites_nmol": round6(min_r_free),
            "igm_tracer_remaining_nmol": round6(st.igm_tr),
        },
        "complement": {
            "c3_convertase_activity": round6(st.z_conv),
            "c3_intact_nmol": round4(st.c3),
            "c3_cleaved_events_nmol": round6(st.c3_cleaved),
            "c3a_nmol_l": round6(c3a_nmol_l),
            "c3b_nmol": round6(st.c3b),
            "c5_intact_nmol": round4(st.c5),
            "c5_cleaved_events_nmol": round6(st.c5_cleaved),
            "c5a_nmol_l": round6(c5a_nmol_l),
            "peak_c5a_nmol_l": round6(peak_c5a_nmol_l),
            "c5b_nmol": round6(st.c5b),
        },
        "cytokine_storm": {
            "il6_free_pg_ml": round6(il6_free_pg_ml),
            "peak_il6_free_pg_ml": round6(peak_il6_pg_ml),
            "il6_receptor_signal": round6(il6_receptor_signal),
            "peak_il6_receptor_signal": round6(peak_il6_signal),
            "il6_receptor_signal_auc_min": round6(il6_signal_auc_min),
            "ifng_pg_ml": round6(ifng_pg_ml),
            "peak_ifng_pg_ml": round6(peak_ifng_pg_ml),
            "il6r_blockade_theta_effective": round6(theta_final),
            "crs_clinical_grade": Value::Null,
            "guardrail_note": "Free IL-6 concentration is separated from IL-6R signalling (Nishimoto 2008 PMID 18784373); cytokine thresholds are never mapped to a clinical CRS grade.",
        },
        "conservation": {
            "antigen_residual_equiv": ag_res,
            "mab_a_residual_nmol": mab_a_res,
            "mab_b_residual_nmol": mab_b_res,
            "ada_a_residual_nmol": ada_a_res,
            "igm_tracer_residual_nmol": igm_tr_res,
            "c3_molar_residual_nmol": c3_molar_res,
            "c3a_molar_residual_nmol": c3a_molar_res,
            "c3b_molar_residual_nmol": c3b_molar_res,
            "c5_molar_residual_nmol": c5_molar_res,
            "c5a_molar_residual_nmol": c5a_molar_res,
            "c5b_molar_residual_nmol": c5b_molar_res,
            "c3_mw_residual_equiv_nmol": c3_mw_res / MW_C3_KDA,
            "c5_mw_residual_equiv_nmol": c5_mw_res / MW_C5_KDA,
            "max_residual": max_err,
        },
        "pmids": HUMORAL_IMMUNE_PMIDS,
    });

    if antigen_active {
        let a = &mut json["adaptive_humoral"];
        a["days"] = json!(days);
        a["presentation_cells"] = json!(adaptive.pools[PRESENT]);
        a["germinal_center_cells"] = json!(adaptive.pools[GC]);
        a["long_lived_plasma_cells"] = json!(adaptive.pools[LONG]);
        a["high_affinity_igg_nmol"] = json!(adaptive.pools[MATURE]);
    }
    if input.ada_immunogenicity.is_some() || input.ada_product.is_some() {
        let anti = Response::simulate(input, days, steroid_base, true);
        // Single-dose IgG-class challenge, distinct from passive A/B tracers.
        // Unsaturated immune complex elimination is proportional to both
        // antibody concentration and remaining drug (PMID 31365482). Use the
        // integral of the anti-product response for survival, never a terminal
        // fold extrapolated back to time zero. Illustrative concentration scale.
        let binding = 1. / (50. * vp_l);
        let fold = 1. + binding * anti.igg();
        let remaining = input.biologic_initial_nmol * (-KG * (days + binding * anti.auc_g)).exp();
        let f = &mut json["fcrn_and_ada"];
        f["ada_product"] = json!(input.ada_product);
        f["days"] = json!(days);
        f["induced_ada_nmol"] = json!(anti.igg());
        f["cl_ada_fold"] = json!(fold);
        f["biologic_remaining_nmol"] = json!(remaining);
        f["biologic_eliminated_nmol"] = json!(input.biologic_initial_nmol - remaining);
        f["scope"] = json!("illustrative single-dose product-specific IgG challenge");
    }

    HumoralOutput {
        active: true,
        il6_free_pg_ml,
        effective_blockade: theta_final,
        il6_receptor_signal,
        ifng_pg_ml,
        c5a_nmol_l,
        mab_a_remaining_nmol: mab_a_remaining,
        mab_b_remaining_nmol: mab_b_remaining,
        max_conservation_error: max_err,
        json,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ctx(is_male: bool) -> HumoralContext {
        HumoralContext {
            is_male,
            plasma_volume_l: if is_male { 3.1 } else { 2.6 },
            host_sepsis_drive: 0.0,
            host_tocilizumab_occ: 0.0,
            host_glucocorticoid_suppression: 0.0,
        }
    }

    #[test]
    fn adaptive_primary_recall_feedback_and_partition_invariance() {
        let mut x = HumoralImmuneInput {
            antigen_impulse_equiv: 50., ..Default::default()
        };
        let at = |x: &HumoralImmuneInput, days| Response::simulate(x, days, 0., false);
        let peak = |idx:usize| (0..60).max_by(|i, j|
            at(&x, *i as f64).pools[idx].total_cmp(&at(&x, *j as f64).pools[idx])
        ).unwrap();
        assert!((7..=10).contains(&peak(IGM)));
        assert!((14..=28).contains(&peak(IGG)));
        let first = at(&x, 90.);
        assert!(first.pools[MEMORY] > 0. && first.pools[LONG] > 0.);
        x.second_antigen_impulse_equiv = 50.;
        x.second_antigen_start_min = Some(90. * DAY);
        assert_eq!(at(&x, 90.).pools, first.pools);
        let boosted = at(&x, 95.);
        assert!(boosted.captured > 0. && boosted.pools[MATURE] > at(&x, 5.).igg());
        assert!(boosted.pools[MATURE] > at(&x, 97.).pools[MATURE]);
        assert!(at(&x, 365.).igg() < boosted.igg());
        for step in [1., 0.5, 0.25] {
            let mut split = Response::new(100., 0.);
            for day in 0..(95. / step) as usize {
                let t = day as f64 * step;
                if t == 0. || t == 90. { split.pulse(50., 1.); }
                split.advance(step, 1., 1.);
                assert!(split.pools.iter().all(|v| v.is_finite() && *v >= 0.));
            }
            for (a,b) in split.pools.iter().zip(boosted.pools) {
                assert!((a-b).abs() < 1e-9, "{a} vs {b}");
            }
            assert!((split.auc_g - boosted.auc_g).abs() < 1e-8);
        }
    }

    #[test]
    fn product_specific_induced_clearance_and_rest() {
        for male in [false, true] {
            for day in [1., 7., 14., 28., 90., 365.] {
                let empty = HumoralImmuneInput { enabled: true, ..Default::default() }
                    .at_host(day, 0.);
                let rest = evaluate_humoral_immune(&empty, ctx(male));
                assert_eq!(rest.json["adaptive_humoral"]["challenge_igg_nmol"], 0.);
                let x = HumoralImmuneInput {
                    ada_immunogenicity: Some(0.),
                    ada_product: Some(Biologic::Tocilizumab), biologic_initial_nmol: 100., ..empty
                };
                let base = evaluate_humoral_immune(&x, ctx(male));
                let treated = evaluate_humoral_immune(&HumoralImmuneInput {
                    ada_immunogenicity: Some(0.8), ..x
                }, ctx(male));
                let a = &base.json["fcrn_and_ada"];
                let b = &treated.json["fcrn_and_ada"];
                assert_eq!(a["cl_ada_fold"], 1.);
                assert!(b["cl_ada_fold"].as_f64().unwrap() >= 1.);
                assert!(b["biologic_remaining_nmol"].as_f64().unwrap()
                    < a["biologic_remaining_nmol"].as_f64().unwrap());
                assert_eq!(base.json["adaptive_humoral"], treated.json["adaptive_humoral"]);
            }
        }
    }

    #[test]
    fn btk_preserves_passive_product_and_memory_recall() {
        for male in [false, true] {
            let mut input = HumoralImmuneInput {
                enabled: true, elapsed_min: 2880.0, antigen_impulse_equiv: 50.0,
                mab_a_initial_nmol: 100.0, ..Default::default()
            };
            let reference = evaluate_humoral_immune(&input, ctx(male));
            input.bind_btk_fraction(0.0).unwrap();
            let absent = evaluate_humoral_immune(&input, ctx(male));
            assert_eq!(reference.json["fcrn_and_ada"], absent.json["fcrn_and_ada"]);
            assert_eq!(absent.json["adaptive_humoral"]["challenge_igg_produced_nmol"], 0.0);
            input.initial_memory_cells = 10.0;
            let recall = evaluate_humoral_immune(&input, ctx(male));
            assert!(recall.json["adaptive_humoral"]["challenge_igg_produced_nmol"].as_f64().unwrap() > 0.0);
        }
    }

    #[test]
    fn h1_zero_antigen_no_precursor_and_zero_helper() {
        // No antigen, empty response pools, no inflammation -> exact 0 outputs
        let base = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 2880.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(base.json["adaptive_humoral"]["challenge_igm_nmol"], 0.0);
        assert_eq!(base.json["adaptive_humoral"]["challenge_igg_nmol"], 0.0);
        assert_eq!(base.c5a_nmol_l, 0.0);
        assert_eq!(base.il6_free_pg_ml, 0.0);
        assert_eq!(base.ifng_pg_ml, 0.0);

        // No B precursor or memory -> no de novo response even with antigen
        let no_b = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 2880.0,
                antigen_impulse_equiv: 50.0,
                b_precursor_initial: 0.0,
                initial_memory_cells: 0.0,
                ..Default::default()
            },
            ctx(true),
        );
        assert_eq!(no_b.json["adaptive_humoral"]["challenge_igm_nmol"], 0.0);
        assert_eq!(no_b.json["adaptive_humoral"]["challenge_igg_nmol"], 0.0);

        // Zero helper removes new class-switched IgG flux
        let no_help = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 2880.0,
                antigen_impulse_equiv: 50.0,
                helper_fraction: 0.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert!(no_help.json["adaptive_humoral"]["challenge_igm_produced_nmol"].as_f64().unwrap() > 0.0);
        assert_eq!(no_help.json["adaptive_humoral"]["challenge_igg_produced_nmol"], 0.0);
        assert!(no_help.max_conservation_error < 1e-10);
    }

    #[test]
    fn h2_fcrn_blockade_spares_igm_and_ada_is_product_specific() {
        let base = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 4320.0,
                mab_a_initial_nmol: 100.0,
                mab_b_initial_nmol: 100.0,
                igm_tracer_initial_nmol: 100.0,
                ..Default::default()
            },
            ctx(false),
        );
        let blk = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 4320.0,
                mab_a_initial_nmol: 100.0,
                mab_b_initial_nmol: 100.0,
                igm_tracer_initial_nmol: 100.0,
                fcrn_blocker_conc_nm: 800.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert!(blk.mab_a_remaining_nmol < base.mab_a_remaining_nmol * 0.85);
        assert_eq!(
            blk.json["fcrn_and_ada"]["igm_tracer_remaining_nmol"],
            base.json["fcrn_and_ada"]["igm_tracer_remaining_nmol"]
        );

        // Anti-A ADA binds A only, leaves B untouched; zero affinity -> zero complex
        let with_ada = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 1440.0,
                mab_a_initial_nmol: 100.0,
                mab_b_initial_nmol: 100.0,
                ada_anti_a_initial_nmol: 80.0,
                ..Default::default()
            },
            ctx(true),
        );
        let no_aff = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 1440.0,
                mab_a_initial_nmol: 100.0,
                mab_b_initial_nmol: 100.0,
                ada_anti_a_initial_nmol: 80.0,
                ada_anti_a_affinity_scale: 0.0,
                ..Default::default()
            },
            ctx(true),
        );
        assert!(with_ada.json["fcrn_and_ada"]["mab_a_active_auc_nmol_min"].as_f64().unwrap()
            < no_aff.json["fcrn_and_ada"]["mab_a_active_auc_nmol_min"].as_f64().unwrap());
        assert_eq!(with_ada.json["fcrn_and_ada"]["mab_b_ada_complex_nmol"], 0.0);
        assert_eq!(no_aff.json["fcrn_and_ada"]["mab_a_ada_complex_nmol"], 0.0);
        assert!(with_ada.max_conservation_error < 1e-10);
    }

    #[test]
    fn h3_complement_c3_c5_controls_and_nonnegative_fcrn_sites() {
        // No C3 and no preformed C3b -> exact 0 C5a
        let no_c3 = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 180.0,
                c3_initial_nmol: 0.0,
                c3b_initial_nmol: 0.0,
                complement_classical_drive: 0.9,
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(no_c3.c5a_nmol_l, 0.0);

        // C5 depletion leaves C3 cleavage intact
        let full = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 180.0,
                complement_classical_drive: 0.8,
                ..Default::default()
            },
            ctx(true),
        );
        let no_c5 = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 180.0,
                c5_initial_nmol: 0.0,
                complement_classical_drive: 0.8,
                ..Default::default()
            },
            ctx(true),
        );
        assert_eq!(
            full.json["complement"]["c3_cleaved_events_nmol"],
            no_c5.json["complement"]["c3_cleaved_events_nmol"]
        );
        assert_eq!(no_c5.c5a_nmol_l, 0.0);
        assert!(full.c5a_nmol_l > 0.0);
        assert!(full.max_conservation_error < 1e-10);
    }

    #[test]
    fn h4_il6r_blockade_raises_free_il6_while_lowering_signal_and_causality() {
        let crs = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 720.0,
                t_cell_activation_drive: 0.85,
                ..Default::default()
            },
            ctx(false),
        );
        let toci = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 720.0,
                t_cell_activation_drive: 0.85,
                il6r_blockade_theta: 0.92,
                ..Default::default()
            },
            ctx(false),
        );
        // Nishimoto 2008 guardrail: free IL-6 RISES while IL-6R signalling FALLS!
        assert!(toci.il6_free_pg_ml > crs.il6_free_pg_ml * 1.2);
        assert!(toci.il6_receptor_signal < crs.il6_receptor_signal * 0.25);
        assert!(toci.json["cytokine_storm"]["crs_clinical_grade"].is_null());

        // Future intervention at t == elapsed_min must yield bit-exact parity with no intervention
        let fut = evaluate_humoral_immune(
            &HumoralImmuneInput {
                enabled: true,
                elapsed_min: 720.0,
                t_cell_activation_drive: 0.85,
                il6r_blockade_theta: 0.92,
                il6r_blockade_start_min: Some(720.0),
                steroid_suppression: 0.8,
                steroid_start_min: Some(720.0),
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(fut.il6_free_pg_ml, crs.il6_free_pg_ml);
        assert_eq!(fut.il6_receptor_signal, crs.il6_receptor_signal);
        assert_eq!(fut.ifng_pg_ml, crs.ifng_pg_ml);
    }

    #[test]
    fn validation_rejects_bad_inputs() {
        let mut bad = HumoralImmuneInput::default();
        bad.il6r_blockade_theta = 1.5;
        assert!(bad.validate().is_err());
        bad.il6r_blockade_theta = f64::NAN;
        assert!(bad.validate().is_err());
    }
}
