//! Unified native tissue-microenvironment engine (pure Rust, zero RNG, zero runtime APIs).
//!
//! Eliminates the artificial silo between normal tissue homeostasis/fibroblasts, ECM remodeling,
//! dynamic vascular angiogenic switching, multi-mechanism immune evasion, and 4-gate metastatic
//! escape. Driven natively by 31 curated genes already present in `research_graph.json` across
//! healthy tissue, inflamed/fibrotic tissue, and tumour-bearing organs.
//!
//! Live NCBI PubMed-verified mixed-evidence biological grounding (human clinical studies,
//! review syntheses, and experimental/preclinical mechanistic models):
//! - Hanahan & Weinberg 2011 Cell (PMID 21376230, review): Hallmarks of Cancer (Next Generation).
//! - Kalluri 2016 Nat Rev Cancer (PMID 27550820, review): Biology and function of fibroblasts in cancer (CAFs).
//! - Mariathasan et al. 2018 Nature (PMID 29443960, human clinical/translational): TGFbeta CAF/ECM T-cell exclusion barrier.
//! - Levental et al. 2009 Cell (PMID 19931152, experimental) & Erler & Giaccia 2006 Cancer Res (PMID 17079439, review discussing animal models):
//!   LOX collagen matrix cross-linking and stiffening.
//! - Egeblad & Werb 2002 Nat Rev Cancer (PMID 11990853): MMP9 vs TIMP1 basement-membrane proteolysis.
//! - Folkman 1971 NEJM (PMID 4938153) & Bergers & Benjamin 2003 Nat Rev Cancer (PMID 12778130):
//!   Avascular hypoxia -> HIF/VEGF angiogenic switch & leaky tumour neovasculature.
//! - Quail & Joyce 2013 Nat Med (PMID 24202395): Microenvironmental regulation of tumour progression.
//! - Schreiber, Old & Smyth 2011 Science (PMID 21436444): Cancer immunoediting (elimination/equilibrium/escape).
//! - Reck et al. 2016 NEJM (PMID 27718847): PD-1 checkpoint blockade (pembrolizumab).
//! - Hurwitz 2004 (PMID 15479481): Anti-VEGFA vascular normalization (bevacizumab).
//!
//! Scope: Illustrative coupled mechanistic tissue-microenvironment ODE; unitless indices and
//! fractional capacities have no patient-specific prognostic or clinical dosing interpretation.

use serde_json::{json, Value};

/// Verified PMIDs backing the unified stroma, vascular, immune, and ECM dynamics.
pub const TME_PMIDS: [&str; 10] = [
    "21376230", // Hanahan & Weinberg 2011 Cell
    "27550820", // Kalluri 2016 Nat Rev Cancer (CAFs)
    "29443960", // Mariathasan et al. 2018 Nature (TGFb/CAF T-cell exclusion)
    "19931152", // Levental et al. 2009 Cell (experimental: LOX matrix crosslinking & stiffness)
    "11990853", // Egeblad & Werb 2002 Nat Rev Cancer (MMPs/TIMP1)
    "4938153",  // Folkman 1971 NEJM (Tumour angiogenesis)
    "12778130", // Bergers & Benjamin 2003 Nat Rev Cancer (Angiogenic switch)
    "24202395", // Quail & Joyce 2013 Nat Med (TME regulation)
    "21436444", // Schreiber, Old & Smyth 2011 Science (Cancer immunoediting)
    "27718847", // Reck et al. 2016 NEJM (PD-1 blockade)
];

/// Continuous cellular, matrix, vascular, and immune state shared across healthy, injured,
/// and tumour-bearing tissue.
#[derive(Debug, Clone, Copy)]
pub struct TissueStromaState {
    /// Active stromal fibroblast / myofibroblast pool (basal ~0.10 in healthy rest, rises in repair/TME).
    pub fibroblast_activity: f64,
    /// Cancer-associated fibroblast (CAF) polarization [0, 1] (0 in healthy tissue).
    pub caf_activation: f64,
    /// Extracellular matrix collagen / fibronectin density (1.0 = normal basal tissue).
    pub ecm_collagen: f64,
    /// LOX-crosslinked fibrotic matrix stiffness (1.0 = normal compliant tissue; >1.5 = stiff desmoplasia).
    pub ecm_stiffness: f64,
    /// Basement-membrane barrier integrity [0, 1] (1.0 = intact; degraded by MMP9 > TIMP1).
    pub bm_integrity: f64,
    /// Local microvascular density (1.0 = normal normoxic tissue; starts ~0.15 in avascular solid nodule).
    pub vessel_density: f64,
    /// Abnormal endothelial permeability / leakiness [0, 1] (~0.05 healthy; high in VEGF-driven neovessels).
    pub vascular_leakiness: f64,
    /// Local tissue hypoxia index [0, 1] (0.0 healthy normoxia; peaks in avascular tumour before switch).
    pub hypoxia_index: f64,
    /// Live cytotoxic CD8+ T-cell / NK effector activation [0, 2.0].
    pub t_cell_effector: f64,
}

impl TissueStromaState {
    /// Quiet basal healthy tissue (normoxic, intact basement membrane, compliant ECM, basal fibroblasts).
    pub fn healthy_basal() -> Self {
        Self {
            fibroblast_activity: 0.10,
            caf_activation: 0.0,
            ecm_collagen: 1.0,
            ecm_stiffness: 1.0,
            bm_integrity: 1.0,
            vessel_density: 1.0,
            vascular_leakiness: 0.05,
            hypoxia_index: 0.0,
            t_cell_effector: 0.20,
        }
    }

    /// Initial state of an emerging tumour nodule (avascular/hypovascular if `solid`, fenestrated sinusoids if marrow).
    pub fn tumour_initial(solid: bool) -> Self {
        Self {
            fibroblast_activity: 0.20,
            caf_activation: if solid { 0.08 } else { 0.02 },
            ecm_collagen: 1.0,
            ecm_stiffness: 1.0,
            bm_integrity: if solid { 0.96 } else { 0.35 },
            vessel_density: if solid { 0.15 } else { 0.85 },
            vascular_leakiness: if solid { 0.06 } else { 0.35 },
            hypoxia_index: if solid { 0.55 } else { 0.15 },
            t_cell_effector: 0.35,
        }
    }
}

/// Gene-expression-driven and drug-modulated microenvironment parameters extracted once per run
/// from the 31 native stroma / vascular / immune / EMT genes already in `research_graph.json`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MicroenvDrivers {
    pub solid: bool,
    pub extracranial_seeding_scale: f64,
    // Fibroblasts / CAFs / ECM (COL1A1, COL1A2, COL3A1, FN1, LOX, MMP9, TIMP1, ACTA2, CCN2, YAP1)
    pub caf_drive: f64,
    pub collagen_syn_mult: f64,
    pub lox_crosslink_mult: f64,
    pub mmp9_drive: f64,
    pub timp1_brake: f64,
    // Vasculature / Hypoxia (VEGFA, KDR, FLT1, HIF1A, EPAS1, VHL, PDGFB, PDGFRB, NOS3, NOTCH1)
    pub hif_gene_drive: f64,
    pub vegf_angio_drive: f64,
    pub vessel_maturation: f64,
    pub anti_angiogenic_block: f64,
    // Immune Evasion vs Surveillance (CD274, PDCD1, CTLA4, TGFB1, IL10, FOXP3, IFNG, STAT3, NFKB1)
    pub checkpoint_gene_drive: f64,
    pub treg_cytokine_drive: f64,
    pub ifng_effector_drive: f64,
    pub checkpoint_blockade: f64,
    // EMT / Invasion (CDH1, MET, TGFB1, YAP1)
    pub emt_detachment_drive: f64,
}

/// Live derived immune shields, 4-gate metastatic escape breakdown, and feedback signals at time `t`.
#[derive(Debug, Clone, Copy)]
pub struct MicroenvReadout {
    pub checkpoint_shield: f64,
    pub treg_cytokine_shield: f64,
    pub caf_ecm_wall_shield: f64,
    pub hypoxia_shield: f64,
    pub t_cell_infiltration: f64,
    pub immune_evasion_index: f64,
    pub immune_kill_rate: f64,
    pub drug_penetration_factor: f64,
    pub vascular_growth_factor: f64,
    pub gate_emt: f64,
    pub gate_bm_breach: f64,
    pub gate_vascular_escape: f64,
    pub gate_immune_survival: f64,
    pub ctc_flux: f64,
}

fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

/// Extract all 31 native stroma/vascular/immune/EMT drivers from propagated log2 fold-changes `x(gene)`
/// and active drug IDs (at unit `1.0` scale).
pub fn extract_drivers(
    solid: bool,
    extracranial_seeding_scale: f64,
    drug_ids: &[&str],
    x: &impl Fn(&str) -> f64,
) -> MicroenvDrivers {
    let scaled: Vec<(&str, f64)> = drug_ids.iter().map(|&id| (id, 1.0)).collect();
    extract_drivers_scaled(solid, extracranial_seeding_scale, &scaled, x)
}

/// Dose-continuous driver extraction: VEGF/VEGFR and checkpoint drugs scale linearly from `0.0`
/// to `1.0` with `dose_scale` (eliminating discontinuous jumps at tiny positive `dose_scale -> 0`
/// while preserving `dose_scale >= 1.0` bit-identically!).
pub fn extract_drivers_scaled(
    solid: bool,
    extracranial_seeding_scale: f64,
    drug_scales: &[(&str, f64)],
    x: &impl Fn(&str) -> f64,
) -> MicroenvDrivers {
    let scale_of = |id: &str| -> f64 {
        drug_scales
            .iter()
            .find(|&&(d, _)| d == id)
            .map(|&(_, s)| s.clamp(0.0, 1.0))
            .unwrap_or(0.0)
    };

    // 1. Fibroblasts / CAFs / ECM genes
    let tgfb = x("TGFB1");
    let acta2 = x("ACTA2");
    let ccn2 = x("CCN2");
    let yap1 = x("YAP1");
    let pdgfb = x("PDGFB");
    let col_avg = 0.30 * x("COL1A1") + 0.25 * x("COL1A2") + 0.25 * x("COL3A1") + 0.20 * x("FN1");
    let lox = x("LOX");
    let mmp9 = x("MMP9");
    let timp1 = x("TIMP1");

    let caf_raw = 0.35 * tgfb + 0.25 * acta2 + 0.18 * ccn2 + 0.12 * yap1 + 0.10 * pdgfb;
    let caf_drive = (1.0 + 0.75 * caf_raw.tanh()).clamp(0.20, 2.20);
    let collagen_syn_mult = (1.0 + 0.65 * col_avg.tanh()).clamp(0.30, 2.20);
    let lox_crosslink_mult = (1.0 + 0.85 * lox.tanh()).clamp(0.20, 2.50);
    let mmp9_drive = (1.0 + 0.85 * mmp9.tanh()).clamp(0.15, 2.60);
    let timp1_brake = (1.0 + 0.85 * timp1.tanh()).clamp(0.20, 2.80);

    // 2. Vasculature / Hypoxia / Angiogenic Switch genes
    let vhl_loss = (-x("VHL")).max(0.0);
    let hif_raw = 0.45 * x("HIF1A") + 0.35 * x("EPAS1") + 0.35 * vhl_loss;
    let hif_gene_drive = (1.0 + 0.80 * hif_raw.tanh()).clamp(0.20, 2.40);

    let vegf_raw = 0.45 * x("VEGFA") + 0.35 * x("KDR") + 0.20 * x("FLT1");
    let vegf_angio_drive = (1.0 + 0.85 * vegf_raw.tanh()).clamp(0.15, 2.50);

    let mat_raw = 0.35 * x("PDGFB") + 0.30 * x("PDGFRB") + 0.20 * x("NOTCH1") + 0.15 * x("NOS3");
    let vessel_maturation = (1.0 + 0.45 * mat_raw.tanh()).clamp(0.45, 1.65);

    // Direct anti-angiogenic pathway inhibition scaled smoothly with dose_scale in [0, 1]
    let anti_angio: f64 = 0.62 * scale_of("bevacizumab")
        + 0.50 * scale_of("sunitinib")
        + 0.45 * scale_of("sorafenib")
        + 0.40 * scale_of("belzutifan");
    let anti_angiogenic_block = anti_angio.min(0.85);

    // 3. Immune Evasion vs Surveillance genes
    let cp_raw = 0.48 * x("CD274") + 0.30 * x("PDCD1") + 0.22 * x("CTLA4");
    let checkpoint_gene_drive = (1.0 + 0.85 * cp_raw.tanh()).clamp(0.20, 2.40);

    let treg_raw = 0.32 * x("FOXP3")
        + 0.28 * tgfb
        + 0.18 * x("IL10")
        + 0.14 * x("STAT3")
        + 0.08 * x("NFKB1");
    let treg_cytokine_drive = (1.0 + 0.85 * treg_raw.tanh()).clamp(0.20, 2.40);

    let ifng_effector_drive = (1.0 + 0.70 * x("IFNG").tanh()).clamp(0.30, 2.20);

    let checkpoint_blockade = 0.78 * scale_of("pembrolizumab");

    // 4. EMT / Detachment genes (CDH1 E-cadherin loss unlocks detachment; raising CDH1 blocks it)
    let emt_raw = -0.55 * x("CDH1") + 0.25 * x("MET") + 0.20 * tgfb + 0.15 * yap1;
    let emt_detachment_drive = (0.55 + 0.45 * emt_raw.tanh()).clamp(0.08, 1.0);

    MicroenvDrivers {
        solid,
        extracranial_seeding_scale,
        caf_drive,
        collagen_syn_mult,
        lox_crosslink_mult,
        mmp9_drive,
        timp1_brake,
        hif_gene_drive,
        vegf_angio_drive,
        vessel_maturation,
        anti_angiogenic_block,
        checkpoint_gene_drive,
        treg_cytokine_drive,
        ifng_effector_drive,
        checkpoint_blockade,
        emt_detachment_drive,
    }
}

/// Evaluate live derived immune shields, drug barrier, vascular growth support, and 4-gate CTC flux.
pub fn readout(
    st: &TissueStromaState,
    d: &MicroenvDrivers,
    tumour_burden: f64,
) -> MicroenvReadout {
    let b = tumour_burden.clamp(0.0, 1.0);

    // 4 distinct mechanistic immune-evasion shields
    // 1. Checkpoint exhaustion (PD-L1/PD-1/CTLA-4, broken directly by pembrolizumab)
    let cp_base = (0.42 * (0.40 + 0.60 * b) * d.checkpoint_gene_drive).clamp(0.0, 0.92);
    let checkpoint_shield = (cp_base * (1.0 - d.checkpoint_blockade)).clamp(0.0, 0.95);

    // 2. Treg / immunosuppressive cytokine shield (FOXP3, TGFB1, IL10, STAT3)
    let treg_cytokine_shield =
        (0.34 * (0.35 + 0.65 * b) * d.treg_cytokine_drive).clamp(0.0, 0.90);

    // 3. Working CAF / LOX-stiffened ECM physical T-cell exclusion wall (Mariathasan 2018 PMID 29443960)
    let caf_ecm_wall_shield = (0.85 * (st.ecm_stiffness - 1.0).max(0.0)).tanh().clamp(0.0, 0.90);

    // 4. Hypoxic metabolic suppression of cytotoxic T-cells
    let hypoxia_shield = (0.60 * st.hypoxia_index).clamp(0.0, 0.60);

    // Live T-cell infiltration into parenchyma: needs vasculature + penetration past CAF wall & hypoxia;
    // PD-1/PD-L1 checkpoint blockade increases intratumoural CD8+ presence (qualitative association in
    // responding metastatic melanoma: Tumeh et al. 2014 Nature PMID 25428505; the 0.45 recruitment gain
    // and 1.45 kill gain below are illustrative model assumptions; exact 1.0 when checkpoint_blockade == 0.0).
    let v_access = 0.25 + 0.75 * st.vessel_density.clamp(0.0, 1.0);
    let cp_recruit = 1.0 + 0.45 * d.checkpoint_blockade * (st.t_cell_effector / 1.2).clamp(0.0, 1.0);
    let t_cell_infiltration =
        (v_access * (1.0 - 0.72 * caf_ecm_wall_shield) * (1.0 - 0.35 * hypoxia_shield) * cp_recruit)
            .clamp(0.03, 1.0);

    // Combined immune evasion index (multiplicative escape across the 4 shields)
    let survival_through_shields = (1.0 - 0.60 * checkpoint_shield)
        * (1.0 - 0.45 * treg_cytokine_shield)
        * (1.0 - 0.58 * caf_ecm_wall_shield)
        * (1.0 - 0.35 * hypoxia_shield);
    let immune_evasion_index = (1.0 - survival_through_shields).clamp(0.0, 0.98);

    // Live cytotoxic T-cell / NK tumour-killing rate (per day) fed directly back into clonal ODE.
    // Illustrative checkpoint-blockade kill gain (+1.45x at full blockade; qualitative association only).
    let cp_boost = 1.0 + 1.45 * d.checkpoint_blockade;
    let immune_kill_rate = (0.0055
        * cp_boost
        * st.t_cell_effector
        * t_cell_infiltration
        * (1.0 - 0.80 * immune_evasion_index))
        .clamp(0.0, 0.025);

    // Desmoplastic CAF/LOX ECM stiffness physically impedes drug penetration (0.55..1.0)
    let drug_penetration_factor =
        (1.0 / (1.0 + 0.42 * (st.ecm_stiffness - 1.0).max(0.0))).clamp(0.55, 1.0);

    // Avascular tumour growth throttling (Folkman 1971 PMID 4938153; Bergers & Benjamin 2003 PMID 12778130):
    // Hill-2 angiogenic switch holds hypovascular nodules (~0.15) at ~0.41x growth until switch (~0.45 -> ~0.83x)
    let vascular_growth_factor = if d.solid {
        let v2 = st.vessel_density * st.vessel_density;
        let hill = v2 / (0.28 * 0.28 + v2);
        (0.22 + 0.85 * hill).clamp(0.24, 1.04)
    } else {
        1.0
    };

    // Genuine 4-Gate Mechanistic Metastatic Escape (ctc_flux):
    // Gate 1: EMT detachment (CDH1 loss, MET, TGFB1, YAP1 + hypoxic EMT induction)
    let gate_emt = (d.emt_detachment_drive * (0.80 + 0.25 * st.hypoxia_index)).clamp(0.05, 1.0);
    // Gate 2: Basement membrane breach (1 - bm_integrity, driven by MMP9 vs TIMP1)
    let gate_bm_breach = if d.solid {
        (0.04 + 0.96 * (1.0 - st.bm_integrity)).clamp(0.04, 1.0)
    } else {
        1.0
    };
    // Gate 3: Vascular intravasation window (locked near zero while avascular/hypovascular!)
    let gate_vascular_escape = if d.solid {
        // Smoothly unlocks as vessel_density rises above ~0.22 and leakiness opens endothelial gaps
        let v_gate = ((st.vessel_density - 0.14).max(0.0) / 0.55).clamp(0.0, 1.0);
        let v_smooth = v_gate * v_gate * (3.0 - 2.0 * v_gate);
        let leak_gate = (0.18 + 0.82 * st.vascular_leakiness).clamp(0.0, 1.0);
        (0.015 + 0.985 * v_smooth * leak_gate).clamp(0.015, 1.0)
    } else {
        0.85
    };
    // Gate 4: CTC immune survival (inversely gated by active cytotoxic surveillance)
    let gate_immune_survival =
        (0.18 + 0.82 * immune_evasion_index * (1.0 - 0.35 * d.checkpoint_blockade))
            .clamp(0.08, 1.0);

    let ctc_flux = if d.extracranial_seeding_scale <= 0.0 {
        0.0
    } else {
        (2.4 * d.extracranial_seeding_scale
            * gate_emt
            * gate_bm_breach
            * gate_vascular_escape
            * gate_immune_survival)
            .clamp(0.0, 1.5)
    };

    MicroenvReadout {
        checkpoint_shield,
        treg_cytokine_shield,
        caf_ecm_wall_shield,
        hypoxia_shield,
        t_cell_infiltration,
        immune_evasion_index,
        immune_kill_rate,
        drug_penetration_factor,
        vascular_growth_factor,
        gate_emt,
        gate_bm_breach,
        gate_vascular_escape,
        gate_immune_survival,
        ctc_flux,
    }
}

/// Time derivatives `d(TissueStromaState)/dt` (per day) sharing fibroblast recruitment, collagen
/// deposition, and MMP-mediated matrix turnover kinetics with `homeostasis.rs`.
pub fn deriv(
    st: &TissueStromaState,
    d: &MicroenvDrivers,
    tumour_burden: f64,
    wound_signal: f64,
) -> TissueStromaState {
    let b = tumour_burden.clamp(0.0, 1.0);
    let w = wound_signal.clamp(0.0, 1.0);

    // 1. Live hypoxia algebraic relaxation toward demand/perfusion balance
    let h_target = if b > 1e-4 && d.solid {
        ((0.80 * b.powf(0.65) + 0.28 * (d.hif_gene_drive - 0.60).max(0.0))
            / (0.18 + 1.45 * st.vessel_density))
            .clamp(0.0, 1.0)
    } else if b > 1e-4 {
        (0.20 * b).clamp(0.0, 0.50)
    } else {
        0.0
    };
    let d_hypoxia = 0.08 * (h_target - st.hypoxia_index);

    // 2. Dynamic vasculature & angiogenic switch (Folkman 1971; Bergers & Benjamin 2003)
    // Hypoxia + HIF1A/EPAS1/VHL-loss + VEGFA/KDR drive sprouting; anti-angiogenics suppress it!
    let angio_drive = (0.35 + 1.25 * st.hypoxia_index * d.hif_gene_drive)
        * d.vegf_angio_drive
        * (1.0 - d.anti_angiogenic_block);
    let v_target = if d.solid && b > 1e-4 {
        // Starts hypovascular (~0.15); crosses angiogenic switch (~0.45) when angio_drive overcomes threshold
        let drive_excess = (angio_drive - 0.42).max(0.0);
        (0.15 + 0.92 * (1.25 * drive_excess).tanh() * (0.25 + 0.75 * b.powf(0.45)))
            .clamp(0.12, 1.25)
    } else if !d.solid && b > 1e-4 {
        (0.85 + 0.25 * (angio_drive - 0.5).clamp(0.0, 1.0)).clamp(0.60, 1.20)
    } else {
        1.0
    };
    let d_vessel = 0.012 * (v_target - st.vessel_density);

    // Vascular leakiness: high VEGF/KDR relative to pericyte maturation makes chaotic leaky vessels;
    // anti-angiogenic blockade ("vascular normalization") lowers leakiness.
    let leak_target = if b > 1e-4 {
        (0.06 + 0.78 * (0.85 * angio_drive / d.vessel_maturation).tanh() * (st.vessel_density / 0.65).min(1.0))
            .clamp(0.05, 0.95)
    } else {
        0.05
    };
    let d_leak = 0.025 * (leak_target - st.vascular_leakiness);

    // 3. Working native fibroblasts & CAF polarization (shared homeostasis.rs rates + Kalluri 2016)
    let fib_recruit = 0.045 * (0.10 + 0.90 * w + 0.85 * b * d.caf_drive) - 0.045 * st.fibroblast_activity;
    let caf_target = if b > 1e-4 {
        (0.95 * (0.95 * b.powf(0.45) * d.caf_drive * (0.75 + 0.40 * st.hypoxia_index)).tanh())
            .clamp(0.0, 0.98)
    } else {
        0.0
    };
    let d_caf = 0.022 * (caf_target - st.caf_activation);

    // 4. Extracellular matrix collagen density & LOX cross-linked stiffness (experimental context: Levental 2009 PMID 19931152)
    let basal_turn = 0.015;
    let mmp_ratio = (d.mmp9_drive / d.timp1_brake).clamp(0.08, 6.0);
    let col_syn = basal_turn * 1.0
        + 0.030 * d.collagen_syn_mult * (0.50 * w + st.caf_activation) * (2.6 - st.ecm_collagen).max(0.0);
    let col_deg = basal_turn * st.ecm_collagen
        + 0.010 * b * mmp_ratio * st.ecm_collagen.max(0.0);
    let d_collagen = col_syn - col_deg;

    // LOX cross-linking amplified by hypoxia + CAF/myofibroblast activity stiffens deposited collagen
    let lox_effective = d.lox_crosslink_mult * (1.0 + 0.65 * st.hypoxia_index);
    let myofib_excess = (st.fibroblast_activity - 0.10).max(0.0);
    let stiff_target = (st.ecm_collagen
        * (1.0 + (0.55 * st.caf_activation + 0.20 * myofib_excess) * lox_effective))
        .clamp(0.25, 3.5);
    let d_stiffness = 0.028 * (stiff_target - st.ecm_stiffness);

    // 5. Basement-membrane integrity (Egeblad & Werb 2002 PMID 11990853: MMP9 degrades, TIMP1 preserves)
    let bm_deg = if d.solid && b > 1e-4 {
        0.014 * b.powf(0.45) * mmp_ratio * (0.45 + 0.55 * st.caf_activation) * st.bm_integrity
    } else {
        0.0
    };
    let bm_repair = 0.008 * (1.0 - st.bm_integrity) * (1.0 - 0.70 * b);
    let d_bm = bm_repair - bm_deg;

    // 6. Cytotoxic CD8+ T-cell / NK effector recruitment & exhaustion (Schreiber 2011 PMID 21436444)
    let cp_relief = 1.0 + 0.90 * d.checkpoint_blockade;
    let e_target = if b > 1e-4 {
        let antigen = 0.25 + 1.15 * b.powf(0.40) * d.ifng_effector_drive * cp_relief;
        let exhaust = 1.0
            + 0.55 * d.checkpoint_gene_drive * (1.0 - d.checkpoint_blockade)
            + 0.35 * d.treg_cytokine_drive;
        (antigen / exhaust).clamp(0.10, 2.0)
    } else {
        0.20 * d.ifng_effector_drive
    };
    let d_tcell = 0.035 * (e_target - st.t_cell_effector);

    TissueStromaState {
        fibroblast_activity: fib_recruit,
        caf_activation: d_caf,
        ecm_collagen: d_collagen,
        ecm_stiffness: d_stiffness,
        bm_integrity: d_bm,
        vessel_density: d_vessel,
        vascular_leakiness: d_leak,
        hypoxia_index: d_hypoxia,
        t_cell_effector: d_tcell,
    }
}

/// Add `scale * k` to state `s` and clamp to biological domain bounds.
pub fn add_scaled(s: &TissueStromaState, k: &TissueStromaState, scale: f64) -> TissueStromaState {
    TissueStromaState {
        fibroblast_activity: (s.fibroblast_activity + scale * k.fibroblast_activity).clamp(0.0, 3.0),
        caf_activation: (s.caf_activation + scale * k.caf_activation).clamp(0.0, 1.0),
        ecm_collagen: (s.ecm_collagen + scale * k.ecm_collagen).clamp(0.10, 3.0),
        ecm_stiffness: (s.ecm_stiffness + scale * k.ecm_stiffness).clamp(0.10, 3.5),
        bm_integrity: (s.bm_integrity + scale * k.bm_integrity).clamp(0.0, 1.0),
        vessel_density: (s.vessel_density + scale * k.vessel_density).clamp(0.05, 1.5),
        vascular_leakiness: (s.vascular_leakiness + scale * k.vascular_leakiness).clamp(0.0, 1.0),
        hypoxia_index: (s.hypoxia_index + scale * k.hypoxia_index).clamp(0.0, 1.0),
        t_cell_effector: (s.t_cell_effector + scale * k.t_cell_effector).clamp(0.0, 2.0),
    }
}

/// Single RK4 substep of `TissueStromaState` over `h` days.
pub fn rk4_step(
    st: &TissueStromaState,
    d: &MicroenvDrivers,
    b0: f64,
    b_mid: f64,
    b1: f64,
    wound_signal: f64,
    h: f64,
) -> TissueStromaState {
    let k1 = deriv(st, d, b0, wound_signal);
    let s2 = add_scaled(st, &k1, 0.5 * h);
    let k2 = deriv(&s2, d, b_mid, wound_signal);
    let s3 = add_scaled(st, &k2, 0.5 * h);
    let k3 = deriv(&s3, d, b_mid, wound_signal);
    let s4 = add_scaled(st, &k3, h);
    let k4 = deriv(&s4, d, b1, wound_signal);

    TissueStromaState {
        fibroblast_activity: (st.fibroblast_activity
            + h / 6.0 * (k1.fibroblast_activity + 2.0 * k2.fibroblast_activity + 2.0 * k3.fibroblast_activity + k4.fibroblast_activity))
            .clamp(0.0, 3.0),
        caf_activation: (st.caf_activation
            + h / 6.0 * (k1.caf_activation + 2.0 * k2.caf_activation + 2.0 * k3.caf_activation + k4.caf_activation))
            .clamp(0.0, 1.0),
        ecm_collagen: (st.ecm_collagen
            + h / 6.0 * (k1.ecm_collagen + 2.0 * k2.ecm_collagen + 2.0 * k3.ecm_collagen + k4.ecm_collagen))
            .clamp(0.10, 3.0),
        ecm_stiffness: (st.ecm_stiffness
            + h / 6.0 * (k1.ecm_stiffness + 2.0 * k2.ecm_stiffness + 2.0 * k3.ecm_stiffness + k4.ecm_stiffness))
            .clamp(0.10, 3.5),
        bm_integrity: (st.bm_integrity
            + h / 6.0 * (k1.bm_integrity + 2.0 * k2.bm_integrity + 2.0 * k3.bm_integrity + k4.bm_integrity))
            .clamp(0.0, 1.0),
        vessel_density: (st.vessel_density
            + h / 6.0 * (k1.vessel_density + 2.0 * k2.vessel_density + 2.0 * k3.vessel_density + k4.vessel_density))
            .clamp(0.05, 1.5),
        vascular_leakiness: (st.vascular_leakiness
            + h / 6.0 * (k1.vascular_leakiness + 2.0 * k2.vascular_leakiness + 2.0 * k3.vascular_leakiness + k4.vascular_leakiness))
            .clamp(0.0, 1.0),
        hypoxia_index: (st.hypoxia_index
            + h / 6.0 * (k1.hypoxia_index + 2.0 * k2.hypoxia_index + 2.0 * k3.hypoxia_index + k4.hypoxia_index))
            .clamp(0.0, 1.0),
        t_cell_effector: (st.t_cell_effector
            + h / 6.0 * (k1.t_cell_effector + 2.0 * k2.t_cell_effector + 2.0 * k3.t_cell_effector + k4.t_cell_effector))
            .clamp(0.0, 2.0),
    }
}

pub(crate) fn distant_state(
    drug_scales: &[(&str, f64)],
    horizon_days: f64,
    site_burden: f64,
    x: &impl Fn(&str) -> f64,
) -> (TissueStromaState, MicroenvReadout, Option<f64>) {
    let d = extract_drivers_scaled(true, 0.0, drug_scales, x);
    let mut st = if site_burden > 0.005 {
        TissueStromaState::tumour_initial(true)
    } else {
        TissueStromaState::healthy_basal()
    };
    let settle_days = horizon_days.clamp(0.0, 730.0);
    let steps = if settle_days <= 1e-12 {
        0
    } else {
        (settle_days / 4.0).ceil().max(1.0) as usize
    };
    let h = if steps > 0 { settle_days / steps as f64 } else { 0.0 };
    let mut switch_day: Option<f64> = None;
    let mut t = 0.0;
    for _ in 0..steps {
        let frac = ((t + 0.5 * h) / settle_days).clamp(0.0, 1.0);
        let b_cur = (site_burden * frac).clamp(0.0, 1.0);
        st = rk4_step(&st, &d, b_cur, b_cur, b_cur, 0.0, h);
        t += h;
        if site_burden > 0.01 && switch_day.is_none() && st.vessel_density >= 0.45 {
            switch_day = Some(t.round());
        }
    }
    let ro = readout(&st, &d, site_burden);
    (st, ro, switch_day)
}

// Match the public snapshot's four-decimal readouts, including the
// previous null fallback for a non-finite JSON number.
pub(crate) fn tile_readout(st: &TissueStromaState, ro: &MicroenvReadout) -> [f64; 6] {
    let field = |v, fallback| {
        let rounded = round4(v);
        if rounded.is_finite() { rounded } else { fallback }
    };
    [
        field(st.caf_activation, 0.), field(st.ecm_stiffness, 1.),
        field(st.bm_integrity, 1.), field(st.vessel_density, 1.),
        field(st.vascular_leakiness, 0.05), field(ro.t_cell_infiltration, 1.),
    ]
}

/// Evaluate a unified native tissue-stroma snapshot for a distant metastatic niche organ
/// colonized to `site_burden` [0, 1] using unit drug scales (`1.0`).
#[allow(clippy::too_many_arguments)]
pub fn evaluate_distant_metastatic_snapshot(
    organ_id: &str,
    primary_organ: &str,
    drug_ids: &[&str],
    organ_delta_pct: f64,
    horizon_days: f64,
    site_burden: f64,
    tropism_weight: f64,
    relapse_driven: bool,
    tropism_pmid: &str,
    x: &impl Fn(&str) -> f64,
) -> Value {
    let scaled: Vec<(&str, f64)> = drug_ids.iter().map(|&id| (id, 1.0)).collect();
    evaluate_distant_metastatic_snapshot_scaled(
        organ_id,
        primary_organ,
        &scaled,
        organ_delta_pct,
        horizon_days,
        site_burden,
        tropism_weight,
        relapse_driven,
        tropism_pmid,
        x,
    )
}

/// Dose-continuous distant metastatic niche snapshot: drug actions scale continuously with
/// `(id, dose_scale)` as `dose_scale -> 0`, eliminating jumps at tiny positive exposures.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_distant_metastatic_snapshot_scaled(
    organ_id: &str,
    primary_organ: &str,
    drug_scales: &[(&str, f64)],
    organ_delta_pct: f64,
    horizon_days: f64,
    site_burden: f64,
    tropism_weight: f64,
    relapse_driven: bool,
    tropism_pmid: &str,
    x: &impl Fn(&str) -> f64,
) -> Value {
    let (st, ro, switch_day) = distant_state(drug_scales, horizon_days, site_burden, x);
    json!({
        "organ_id": organ_id,
        "context": "distant_metastatic_niche",
        "primary_organ": primary_organ,
        "metastatic_site": {
            "end_burden": round4(site_burden),
            "tropism_weight": tropism_weight,
            "relapse_driven": relapse_driven,
            "pmid": tropism_pmid,
        },
        "organ_impact_delta_pct": round3(organ_delta_pct),
        "fibroblasts": {
            "fibroblast_activity": round4(st.fibroblast_activity),
            "caf_activation": round4(st.caf_activation),
            "ecm_collagen": round4(st.ecm_collagen),
            "ecm_stiffness": round4(st.ecm_stiffness),
            "bm_integrity": round4(st.bm_integrity),
        },
        "vasculature": {
            "vessel_density": round4(st.vessel_density),
            "vascular_leakiness": round4(st.vascular_leakiness),
            "hypoxia_index": round4(st.hypoxia_index),
            "angiogenic_switch_day": switch_day,
        },
        "immune": {
            "t_cell_effector": round4(st.t_cell_effector),
            "t_cell_infiltration": round4(ro.t_cell_infiltration),
            "immune_evasion_index": round4(ro.immune_evasion_index),
            "immune_kill_rate": round4(ro.immune_kill_rate),
            "shields": {
                "checkpoint": round4(ro.checkpoint_shield),
                "treg_cytokine": round4(ro.treg_cytokine_shield),
                "caf_ecm_wall": round4(ro.caf_ecm_wall_shield),
                "hypoxia": round4(ro.hypoxia_shield),
            }
        },
        "metastatic_escape": {
            "ctc_flux": 0.0,
            "drug_penetration_barrier_factor": round4(ro.drug_penetration_factor),
            "gates": {
                "emt": round4(ro.gate_emt),
                "bm_breach": round4(ro.gate_bm_breach),
                "vascular_escape": round4(ro.gate_vascular_escape),
                "immune_survival": round4(ro.gate_immune_survival),
            }
        },
        "pmids": TME_PMIDS,
        "role": "illustrative_mechanistic_tissue_microenvironment",
    })
}

/// Evaluate a unified native tissue-stroma snapshot for ANY non-tumour (healthy, inflamed,
/// fibrotic, or gene-perturbed) organ using unit drug scales (`1.0`).
pub fn evaluate_native_organ_snapshot(
    organ_id: &str,
    drug_ids: &[&str],
    organ_delta_pct: f64,
    horizon_days: f64,
    x: &impl Fn(&str) -> f64,
) -> Value {
    let scaled: Vec<(&str, f64)> = drug_ids.iter().map(|&id| (id, 1.0)).collect();
    evaluate_native_organ_snapshot_scaled(organ_id, &scaled, organ_delta_pct, horizon_days, x)
}

pub(crate) fn native_state(
    drug_scales: &[(&str, f64)],
    horizon_days: f64,
    x: &impl Fn(&str) -> f64,
) -> (TissueStromaState, MicroenvReadout, bool) {
    let d = extract_drivers_scaled(true, 0.0, drug_scales, x);
    // Non-tumour inflammatory / fibrotic tissue remodeling driven by native fibroblasts & ECM genes
    let fib_signal = ((0.40 * x("TGFB1") + 0.25 * x("CCN2") + 0.20 * x("ACTA2") + 0.15 * x("COL1A1"))
        .max(0.0))
        .tanh();
    let infl_signal = ((0.45 * x("IL6") + 0.35 * x("TNF") + 0.20 * x("NFKB1")).max(0.0)).tanh();
    let wound_or_fib = (0.65 * fib_signal + 0.35 * infl_signal).clamp(0.0, 1.0);
    let settle_days = horizon_days.clamp(0.0, 365.0);
    let steps = if settle_days <= 1e-12 {
        0
    } else {
        (settle_days / 2.0).ceil().max(1.0) as usize
    };
    let h = if steps > 0 { settle_days / steps as f64 } else { 0.0 };
    // Several organs share the same forcing and basal initial condition.
    // Reuse only the autonomous integral. Organ identity, organ impact,
    // metastatic burden and final readouts are never part of its state.
    type Entry = (MicroenvDrivers, f64, usize, f64, TissueStromaState);
    thread_local! {
        static INTEGRALS: std::cell::RefCell<std::collections::VecDeque<Entry>> =
            const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
    }
    let st = INTEGRALS.with(|recent| {
        let mut values = recent.borrow_mut();
        if let Some(row) = values.iter().find(|r|
            r.0 == d && r.1 == wound_or_fib && r.2 == steps && r.3 == h) {
            return row.4;
        }
        let mut st = TissueStromaState::healthy_basal();
        for _ in 0..steps {
            st = rk4_step(&st, &d, 0.0, 0.0, 0.0, wound_or_fib, h);
        }
        if values.len() >= 16 { values.pop_front(); }
        values.push_back((d, wound_or_fib, steps, h, st));
        st
    });
    let ro = readout(&st, &d, 0.0);
    (st, ro, wound_or_fib > 0.15)
}

/// Dose-continuous non-tumour native organ tissue-stroma snapshot.
pub fn evaluate_native_organ_snapshot_scaled(
    organ_id: &str,
    drug_scales: &[(&str, f64)],
    organ_delta_pct: f64,
    horizon_days: f64,
    x: &impl Fn(&str) -> f64,
) -> Value {
    let (st, ro, remodeling) = native_state(drug_scales, horizon_days, x);
    json!({
        "organ_id": organ_id,
        "context": if remodeling { "remodeling_or_inflammatory_tissue" } else { "healthy_homeostatic_tissue" },
        "organ_impact_delta_pct": round3(organ_delta_pct),
        "fibroblasts": {
            "fibroblast_activity": round4(st.fibroblast_activity),
            "caf_activation": round4(st.caf_activation),
            "ecm_collagen": round4(st.ecm_collagen),
            "ecm_stiffness": round4(st.ecm_stiffness),
            "bm_integrity": round4(st.bm_integrity),
        },
        "vasculature": {
            "vessel_density": round4(st.vessel_density),
            "vascular_leakiness": round4(st.vascular_leakiness),
            "hypoxia_index": round4(st.hypoxia_index),
            "angiogenic_switch_day": Value::Null,
        },
        "immune": {
            "t_cell_effector": round4(st.t_cell_effector),
            "t_cell_infiltration": round4(ro.t_cell_infiltration),
            "immune_evasion_index": round4(ro.immune_evasion_index),
            "immune_kill_rate": round4(ro.immune_kill_rate),
            "shields": {
                "checkpoint": round4(ro.checkpoint_shield),
                "treg_cytokine": round4(ro.treg_cytokine_shield),
                "caf_ecm_wall": round4(ro.caf_ecm_wall_shield),
                "hypoxia": round4(ro.hypoxia_shield),
            }
        },
        "metastatic_escape": {
            "ctc_flux": 0.0,
            "drug_penetration_barrier_factor": round4(ro.drug_penetration_factor),
            "gates": {
                "emt": round4(ro.gate_emt),
                "bm_breach": round4(ro.gate_bm_breach),
                "vascular_escape": round4(ro.gate_vascular_escape),
                "immune_survival": round4(ro.gate_immune_survival),
            }
        },
        "pmids": TME_PMIDS,
        "role": "illustrative_mechanistic_tissue_microenvironment",
    })
}

/// Format recorded tumour microenvironment time series and summary into JSON for `long_horizon.oncology.tissue_microenv`.
#[allow(clippy::too_many_arguments)]
pub fn build_oncology_json(
    fib_series: Vec<f64>,
    caf_series: Vec<f64>,
    ecm_collagen_series: Vec<f64>,
    ecm_stiffness_series: Vec<f64>,
    bm_series: Vec<f64>,
    vessel_series: Vec<f64>,
    leak_series: Vec<f64>,
    hypoxia_series: Vec<f64>,
    tcell_eff_series: Vec<f64>,
    tcell_inf_series: Vec<f64>,
    evasion_series: Vec<f64>,
    ctc_flux_series: Vec<f64>,
    angiogenic_switch_day: Option<f64>,
    end_readout: &MicroenvReadout,
) -> Value {
    json!({
        "fibroblast_activity": fib_series,
        "caf_activation": caf_series,
        "ecm_collagen": ecm_collagen_series,
        "ecm_stiffness": ecm_stiffness_series,
        "bm_integrity": bm_series,
        "vessel_density": vessel_series,
        "vascular_leakiness": leak_series,
        "hypoxia_index": hypoxia_series,
        "t_cell_effector": tcell_eff_series,
        "t_cell_infiltration": tcell_inf_series,
        "immune_evasion_index": evasion_series,
        "ctc_flux": ctc_flux_series,
        "angiogenic_switch_day": angiogenic_switch_day.map(|d| d.round()),
        "drug_penetration_barrier_factor": round4(end_readout.drug_penetration_factor),
        "immune_kill_rate": round4(end_readout.immune_kill_rate),
        "shields": {
            "checkpoint": round4(end_readout.checkpoint_shield),
            "treg_cytokine": round4(end_readout.treg_cytokine_shield),
            "caf_ecm_wall": round4(end_readout.caf_ecm_wall_shield),
            "hypoxia": round4(end_readout.hypoxia_shield),
        },
        "escape_gates": {
            "emt": round4(end_readout.gate_emt),
            "bm_breach": round4(end_readout.gate_bm_breach),
            "vascular_escape": round4(end_readout.gate_vascular_escape),
            "immune_survival": round4(end_readout.gate_immune_survival),
        },
        "pmids": TME_PMIDS,
        "role": "illustrative_mechanistic_tissue_microenvironment",
        "scope": "Unified native tissue-stroma-vascular-immune ODE coupled to 31 research_graph.json genes (CAFs/ECM/LOX/MMP9-TIMP1, avascular->angiogenic switch, 4 immune evasion shields, and 4-gate metastatic escape). Illustrative mechanistic dynamics, not patient prognosis."
    })
}


// Adult challenge trajectories. These are reduced, illustrative phenotypes.
// No conversion of normalized effects to clinical treatment doses. The
// checkpoint is the existing reserve protocol digest and absolute cursor.
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Mash {
    #[serde(default)]
    pub caloric_excess: f64,
    #[serde(default)]
    pub insulin_resistance: f64,
    #[serde(default)]
    pub weight_loss_fraction: f64,
    #[serde(default)]
    pub ppar_activation: f64,
    #[serde(default)]
    pub thr_beta_activation: f64,
    #[serde(default)]
    pub therapy_start_day: f64,
    #[serde(default = "week")]
    pub max_step_days: f64,
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Ipf {
    #[serde(default)]
    pub recurrent_injury: f64,
    #[serde(default)]
    pub pdgfr_inhibition: f64,
    #[serde(default)]
    pub tgf_beta_inhibition: f64,
    #[serde(default)]
    pub therapy_start_day: f64,
    #[serde(default = "week")]
    pub max_step_days: f64,
}

fn week() -> f64 {
    7.
}

fn protocol(step: f64, start: f64, drives: &[f64]) -> Result<(), String> {
    if !(0.25..=7.).contains(&step)
        || !(0.0..=36525.).contains(&start)
        || drives.iter().any(|x| !(0.0..=1.).contains(x))
    {
        return Err("reserve_v2: invalid chronic challenge drive, start or time step".into());
    }
    Ok(())
}

// SSP-RK2 for slower lipid turnover and SSP-RK3 for the faster
// epithelial/TGF relay. All forward and reverse transition probabilities
// are below 1 at the maximum step. Each Euler update maps [0,1] into
// itself, and subsequent stages are convex combinations of those states.
// Split at both external changes so the new therapy never acts before
// the observation clock reaches it. No state clipping or stage feedback.
#[inline]
fn progress<const N: usize, const THIRD_ORDER: bool>(
    days: f64,
    step: f64,
    start: f64,
    second: f64,
    rates: impl Fn([f64; N], bool, bool) -> [f64; N],
) -> [f64; N] {
    let mut x = [0.; N];
    let mut t = 0.;
    while t < days {
        let mut end = (t + step).min(days);
        if start > t {
            end = end.min(start);
        }
        if second > t {
            end = end.min(second);
        }
        let dt = end - t;
        let f = |y| rates(y, t >= start, t >= second);
        let k = f(x);
        let mid = std::array::from_fn(|i| x[i] + dt * k[i]);
        let k2 = f(mid);
        let second: [f64; N] = std::array::from_fn(|i| mid[i] + dt * k2[i]);
        x = if THIRD_ORDER {
            let stage = std::array::from_fn(|i| 0.75 * x[i] + 0.25 * second[i]);
            let k3 = f(stage);
            std::array::from_fn(|i| (x[i] + 2. * (stage[i] + dt * k3[i])) / 3.)
        } else {
            std::array::from_fn(|i| 0.5 * (x[i] + second[i]))
        };
        t = end;
    }
    x
}

impl Mash {
    pub fn validate(self) -> Result<(), String> {
        if !(0.0..=0.35).contains(&self.weight_loss_fraction) {
            return Err("reserve_v2.mash: invalid weight loss fraction".into());
        }
        protocol(
            self.max_step_days,
            self.therapy_start_day,
            &[
                self.caloric_excess,
                self.insulin_resistance,
                self.ppar_activation,
                self.thr_beta_activation,
            ],
        )
    }

    // Excess hepatocyte TG storage is a buffer, not a toxin. Unbuffered
    // fatty acid supply drives ER/oxidative stress and HSC activation.
    // Inflammation impairs insulin sensitivity and matrix favours activated
    // stellate cells. THR-beta increases oxidation, PPAR also improves
    // insulin sensitivity. Lifestyle and GLP-1 share one weight trajectory.
    // Mechanistic context: 38451123, 33128017. Direction: 38324483, 40305708.
    fn state(self, days: f64, load: f64, glp1: f64, onset: f64) -> [f64; 5] {
        let calories = load + (1. - load) * self.caloric_excess;
        let ir = load + (1. - load) * self.insulin_resistance;
        progress::<5, false>(
            days,
            self.max_step_days,
            self.therapy_start_day,
            onset,
            |[weight_loss, tg, stress, hsc, collagen], treated, glp| {
                let (loss, ppar, thr) = if treated {
                    (
                        self.weight_loss_fraction,
                        self.ppar_activation,
                        self.thr_beta_activation,
                    )
                } else {
                    (0., 0., 0.)
                };
                let target = loss + (0.35 - loss) * if glp { 0.50 * glp1 } else { 0. };
                let resistance = (ir + (1. - ir) * 0.3 * stress) * (1. - 0.5 * ppar);
                let supply = (0.55 * calories + 0.45 * resistance) / (1. + 12. * weight_loss);
                let oxidation = 1. + 2.5 * thr + 1.5 * ppar;
                let overflow = supply * tg / oxidation;
                let toxic_drive = overflow * overflow / (0.09 + overflow * overflow);
                let stellate_drive = stress * (1. + 0.5 * collagen);
                [
                    (target - weight_loss) / 100.,
                    (1.7 * supply * (1. - tg) - oxidation * tg) / 56.,
                    (toxic_drive - stress) / 18.,
                    (stellate_drive * (1. - hsc) - 0.45 * hsc) / 40.,
                    // Activated HSC abundance determines capacity, while
                    // current injury sustains matrix synthesis. Resolution
                    // releases inhibition of fibrolysis before the activated
                    // population disappears. Dense matrix clears more slowly.
                    0.0022 * hsc * stress * (1. - collagen)
                        - 0.0018 * (1. - stress) * collagen / (1. + collagen),
                ]
            },
        )
    }
    pub fn evaluate(self, days: f64, load: f64, glp1: f64, onset: f64) -> Value {
        let [loss, tg, stress, hsc, collagen] = self.state(days, load, glp1, onset);
        // Ordinal bins of the simulated excess matrix pool only. This is
        // not biopsy staging or a mechanism for reversing established scars.
        let stage = [0.08, 0.22, 0.40, 0.60]
            .iter()
            .filter(|&&v| collagen >= v)
            .count();
        json!({"weight_loss_fraction":loss,"excess_triglyceride_fraction":tg,
            "hepatic_fat_fraction":0.03+0.40*tg,"lipotoxic_er_stress":stress,
            "hsc_activation":hsc,"collagen_fraction":collagen,
            "fibrosis_stage_proxy":format!("F{stage}"),"alt_u_l":20.+90.*stress,
            "evidence_status":"illustrative","evidence_pmids":["38451123","33128017","38324483","40305708"]})
    }
}

impl Ipf {
    pub fn validate(self) -> Result<(), String> {
        protocol(
            self.max_step_days,
            self.therapy_start_day,
            &[
                self.recurrent_injury,
                self.pdgfr_inhibition,
                self.tgf_beta_inhibition,
            ],
        )
    }

    // Persistent epithelial injury recruits fibroblasts through TGF-beta.
    // Matrix stiffness sustains myofibroblasts and impairs repair. PDGFR
    // inhibition limits expansion, TGF-beta attenuation limits activation.
    // These fractional effects are neither exposures nor trial estimates.
    // Mechanism 40343813. Direction of FVC response 24836310, 24836312.
    fn state(self, days: f64) -> [f64; 4] {
        progress::<4, true>(
            days,
            self.max_step_days,
            self.therapy_start_day,
            f64::INFINITY,
            |[injury, tgf, myo, collagen], treated, _| {
                let (pdgf, block) = if treated {
                    (self.pdgfr_inhibition, self.tgf_beta_inhibition)
                } else {
                    (0., 0.)
                };
                let drive = self.recurrent_injury;
                let recruitment = (tgf + 0.65 * myo * collagen) * (1. - pdgf);
                [
                    (drive * (1. - injury) - injury / (1. + collagen)) / 20.,
                    ((injury + 0.35 * collagen) * (1. - block) * (1. - tgf) - tgf) / 16.,
                    (recruitment * (1. - myo) - 0.4 * myo) / 30.,
                    0.0012 * myo * (1. - collagen) - 0.00025 * collagen,
                ]
            },
        )
    }
    pub fn evaluate(self, days: f64) -> Value {
        let [injury, tgf, myo, collagen] = self.state(days);
        // Parallel unaffected and stiff units. Reduced volume and increased
        // barrier thickness contribute separately to loss of diffusion.
        let compliance = 1. / (1. + collagen);
        let volume = 0.55 + 0.45 * compliance;
        let diffusion = volume / (1. + 0.65 * collagen + 0.06 * injury);
        json!({"alveolar_injury":injury,"tgf_beta1":tgf,"myofibroblast_fraction":myo,
            "interstitial_collagen":collagen,"relative_compliance":compliance,
            "fvc_pct_predicted":100.*volume,"dlco_pct_predicted":100.*diffusion,
            "evidence_status":"illustrative","evidence_pmids":["40343813","24836310","24836312"]})
    }
}

#[cfg(test)]
mod fibrosis_course_tests {
    use super::*;
    use std::{hint::black_box, time::Instant};
    #[test]
    fn bounded_feedback_and_timing() {
        let q = Mash {
            caloric_excess: 1.,
            insulin_resistance: 1.,
            weight_loss_fraction: 0.,
            ppar_activation: 0.,
            thr_beta_activation: 0.,
            therapy_start_day: 0.,
            max_step_days: 7.,
        };
        let p = Ipf {
            recurrent_injury: 1.,
            pdgfr_inhibition: 0.,
            tgf_beta_inhibition: 0.,
            therapy_start_day: 0.,
            max_step_days: 7.,
        };
        for day in [0., 30., 90., 180., 365., 730., 1095., 3650., 36525.] {
            let a = q.state(day, 0., 0., 0.);
            let b = p.state(day);
            assert!(a.iter().chain(&b).all(|x| (0.0..=1.).contains(x)));
            println!("day={day} mash={a:?} ipf={b:?}");
        }
        let mut m = [0.; 5];
        let mut l = [0.; 5];
        for i in 0..5 {
            let t = Instant::now();
            for j in 0..500 {
                black_box(q.state(1095., 0., black_box(j as f64 / 500.), 365.));
            }
            m[i] = t.elapsed().as_secs_f64() * 2000.;
            let t = Instant::now();
            for j in 0..500 {
                black_box(
                    Ipf {
                        recurrent_injury: black_box(j as f64 / 500.),
                        ..p
                    }
                    .state(730.),
                );
            }
            l[i] = t.elapsed().as_secs_f64() * 2000.;
        }
        println!("MASH 1095d kernel us/course {m:?}");
        println!("IPF 730d kernel us/course {l:?}");
    }
}
