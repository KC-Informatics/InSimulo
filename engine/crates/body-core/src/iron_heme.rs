//! Tier 1.6 — Iron Homeostasis, Transferrin, Ferritin, Hepcidin & Full Erythropoiesis / Haemolysis.
//!
//! Pure-Rust, deterministic, strictly `as-of` causal, $C^0$-continuous model of:
//! - Hepcidin-ferroportin iron gating (`serum_iron_umol_l`, `transferrin_sat_pct`, `ferritin_ng_ml`,
//!   `hepcidin_ng_ml`, `oral_iron_absorption_fraction`).
//! - Inflammatory IL-6 / sepsis / advanced-cancer hepcidin surge -> macrophage iron sequestration
//!   (high ferritin, low transferrin saturation, functional iron deficiency / anaemia of chronic
//!   disease, >85% blockade of oral iron while IV iron partially bypasses gut ferroportin).
//! - CKD + hepcidin-mediated EPO resistance (`epo_resistance_index`) coupled to live `gfr_ml_min`
//!   and `epo_mu_ml`.
//! - Chronic GI / trauma blood loss -> true iron-deficiency anaemia (low ferritin, low TSAT,
//!   suppressed hepcidin, microcytic low MCV, rescued by oral or IV iron).
//! - Chemotherapy myelosuppression coupling -> crashed `reticulocyte_pct` with preserved/high ferritin
//!   (iron supplementation alone cannot rescue acute doxorubicin marrow aplasia).
//! - Sex-specific healthy haemoglobin reference baselines (`~13.5 g/dL` F vs `~15.0 g/dL` M).
//!
//! Literature grounding (all PMIDs live-verified retraction/erratum-free via NCBI EFetch XML):
//! - Nemeth et al. 2004 *Science* (PMID 15514116; experimental: hepcidin internalizes ferroportin)
//! - Nemeth et al. 2004 *J Clin Invest* (PMID 15124018; human/experimental: IL-6 induces hepcidin & hypoferraemia)
//! - Weiss & Goodnough 2005 *N Engl J Med* (PMID 15758012; review: anemia of chronic disease)
//! - Camaschella 2015 *N Engl J Med* (PMID 25946282; review: iron-deficiency anemia)
//! - Beutler & Waalen 2006 *Blood* (PMID 16189263; review: haemoglobin lower reference limits; ferritin/iron/hepcidin baselines here are illustrative)
//! - Ganz 2011 *Blood* (PMID 21346250; review: hepcidin and iron regulation)
//! - Macdougall et al. 2014 *Nephrol Dial Transplant* (PMID 24891437; RCT: FIND-CKD IV vs oral iron)
//! - Bregman et al. 2013 *Am J Hematol* (PMID 23335357; human study: hepcidin predicts oral iron nonresponsiveness)

mod recovery;
use serde::Deserialize;
use serde_json::{json, Value};

pub const IRON_HEME_PMIDS: &[&str] = &[
    "15514116",
    "15124018",
    "15758012",
    "25946282",
    "16189263",
    "21346250",
    "24891437",
    "23335357",
];

pub mod flux;

fn round3(x: f64) -> f64 {
    let v = (x * 1000.0).round() / 1000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn round4(x: f64) -> f64 {
    let v = (x * 10000.0).round() / 10000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn deserialize_non_null_opt_f64<'de, D>(deserializer: D) -> Result<Option<f64>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    match Option::<f64>::deserialize(deserializer)? {
        Some(v) => Ok(Some(v)),
        None => Err(serde::de::Error::custom(
            "iron_therapy_start_day cannot be null; omit the field for pre-existing chronic therapy",
        )),
    }
}

/// A dimensionless, already present oxidative burden, not a drug dose or
/// an infection diagnosis. No implicit trigger from medication names or sepsis.
#[derive(Debug, Clone, Copy, Deserialize, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Oxidant {
    Primaquine,
    Dapsone,
    Fava,
    Infection,
}

#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OxidantChallenge {
    pub kind: Oxidant,
    pub load_01: f64,
    /// Pre-exposure red-cell enzyme activity, as % of matched laboratory normal.
    pub measured_activity_pct: Option<f64>,
}

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IronHemeInput {
    #[serde(skip)]
    chronic: Option<ChronicLoss>,
    #[serde(skip)]
    g6pd: Option<(Oxidant, f64, f64)>,
    /// Single whole-blood withdrawal at t=0. Hb concentration accounts for subsequent refill.
    #[serde(default)]
    pub donation_ml: f64,
    /// Sustained altitude from t=0 for this observation.
    #[serde(default)]
    pub altitude_m: f64,
    /// Measured starting reserve for the recovery submodel.
    #[serde(default)]
    pub recovery_store_mg: Option<f64>,
    #[serde(default)]
    pub active: bool,
    /// Chronic systemic inflammatory IL-6 load driving hepcidin (0..=2.0).
    #[serde(default)]
    pub inflammation_il6_load: f64,
    /// Chronic occult blood loss in mL/day (0..=150.0; e.g., GI bleed / heavy menstrual loss).
    #[serde(default)]
    pub chronic_blood_loss_ml_day: f64,
    /// Haemolysis severity shortening RBC lifespan (0..=1.0).
    #[serde(default)]
    pub haemolysis_severity: f64,
    /// Oral elemental iron replacement load (0..=2.0; strictly gated by gut ferroportin/hepcidin).
    #[serde(default)]
    pub oral_iron_load: f64,
    /// Intravenous iron replacement load (0..=2.0; bypasses enterocyte ferroportin blockade).
    #[serde(default)]
    pub iv_iron_load: f64,
    /// Optional causal start day (0..=3650) for oral/IV iron replacement.
    /// Omitted (`None`) = pre-existing chronic therapy; explicit `Some(sd)` (including `0.0`) ramps smoothly from `0` for `t > sd`.
    #[serde(default, deserialize_with = "deserialize_non_null_opt_f64")]
    pub iron_therapy_start_day: Option<f64>,
}

/// Single shared RBC survival budget. Deficits are independent sensitivity
/// axes, not fitted rates, measured enzyme activities or extra Hb penalties.
#[derive(Debug, Clone, Copy)]
struct ChronicLoss {
    pk_r: f64,
    membrane: f64,
    gardos: f64,
    splenectomized: bool,
}

impl ChronicLoss {
    fn severity(self) -> f64 {
        // PMID 18641031 supports direction only. Illustrative residual 10%
        // applies to HS clearance alone, never to glycolytic or oxidative loss.
        let hs = self.membrane * if self.splenectomized { 0.1 } else { 1.0 };
        let prior = self.pk_r + (1.0 - self.pk_r) * hs;
        // Only surviving cells can be lost through the Gardos channel.
        prior + (1.0 - prior) * self.gardos
    }
}

impl IronHemeInput {
    fn haemolysis(&self) -> f64 {
        // Manual severity already describes total background haemolysis. Never
        // recharge the same lesion. Only the remaining pool is at oxidative risk.
        let baseline = self.chronic.map_or(self.haemolysis_severity, |loss| {
            self.haemolysis_severity.max(loss.severity())
        });
        match self.g6pd {
            Some((_, load, activity)) => baseline + (1.0 - baseline) * load * (1.0 - activity),
            None => baseline,
        }
    }

    pub(crate) fn bind_chronic_loss(
        &mut self, pk_r: f64, membrane: f64, splenectomized: bool, gardos: f64,
    ) {
        self.chronic = (pk_r > 0.0 || membrane > 0.0 || gardos > 0.0).then_some(ChronicLoss {
            gardos,
            pk_r,
            membrane,
            splenectomized: splenectomized && membrane > 0.0,
        });
    }

    pub(crate) fn bind_g6pd(
        &mut self,
        class: &str,
        challenge: Option<OxidantChallenge>,
    ) -> Result<(), String> {
        let Some(c) = challenge else { return Ok(()) };
        if !(0.0..=1.0).contains(&c.load_01)
            || c.measured_activity_pct.is_some_and(|p| !(0.0..=100.0).contains(&p))
        {
            return Err("invalid G6PD load_01 or measured_activity_pct".into());
        }
        let activity = match class {
            "ref" if c.measured_activity_pct.unwrap_or(100.0) == 100.0 => 1.0,
            "heterozygous_mosaic" if c.load_01 == 0.0 => return Ok(()),
            "heterozygous_mosaic" => {
                c.measured_activity_pct.ok_or("G6PD mosaic requires measured_activity_pct")? / 100.0
            }
            // Illustrative severe reference challenge, not inferred enzyme measurements.
            "hemizygous_deficient" | "homozygous_deficient" => {
                c.measured_activity_pct.unwrap_or(10.0) / 100.0
            }
            _ => return Err("incompatible G6PD class or activity".into()),
        };
        if c.load_01 > 0.0 && activity < 1.0 {
            self.g6pd = Some((c.kind, c.load_01, activity));
        }
        Ok(())
    }

    pub(crate) fn recovery_requested(&self) -> bool {
        self.donation_ml > 0. || self.altitude_m > 0.
    }

    pub fn is_engaged(&self) -> bool {
        self.active
            || self.donation_ml > 0.0 || self.altitude_m > 0.0
            || self.inflammation_il6_load > 0.0
            || self.chronic_blood_loss_ml_day > 0.0
            || self.haemolysis_severity > 0.0
            || self.chronic.is_some()
            || self.oral_iron_load > 0.0
            || self.iv_iron_load > 0.0
    }

    pub fn validate(&self) -> Result<(), String> {
        let check = |v: f64, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(lo..=hi).contains(&v) {
                return Err(format!("iron_heme.{name} must be finite and within {lo}..={hi}"));
            }
            Ok(())
        };
        check(self.donation_ml, 0.0, 600.0, "donation_ml")?;
        check(self.altitude_m, 0.0, 4000.0, "altitude_m")?;
        if let Some(s) = self.recovery_store_mg { check(s, 0.0, 2500.0, "recovery_store_mg")?; }
        check(self.inflammation_il6_load, 0.0, 2.0, "inflammation_il6_load")?;
        check(
            self.chronic_blood_loss_ml_day,
            0.0,
            150.0,
            "chronic_blood_loss_ml_day",
        )?;
        check(self.haemolysis_severity, 0.0, 1.0, "haemolysis_severity")?;
        check(self.oral_iron_load, 0.0, 2.0, "oral_iron_load")?;
        check(self.iv_iron_load, 0.0, 2.0, "iv_iron_load")?;
        if let Some(sd) = self.iron_therapy_start_day {
            if !sd.is_finite() || !(0.0..=3650.0).contains(&sd) {
                return Err(
                    "iron_heme.iron_therapy_start_day must be finite and within 0..=3650".into(),
                );
            }
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy)]
pub struct IronHemeContext {
    pub is_male: bool,
    pub horizon_days: f64,
    pub gfr_ml_min: f64,
    pub epo_mu_ml: f64,
    pub sepsis_severity: f64,
    pub cancer_burden: f64,
    pub il6_gene_l2: f64,
    pub chemo_myelosuppression: f64,
    /// External permanent haemorrhage volume (mL; permanent iron loss from body).
    pub trauma_blood_loss_ml: f64,
    /// Internal fracture haematoma sequestration (mL; reduces circulating Hb acutely, iron recycled by macrophages over weeks).
    pub trauma_fracture_hematoma_ml: f64,
}

#[derive(Debug, Clone)]
pub struct IronHemeOutput {
    pub active: bool,
    pub serum_iron_umol_l: f64,
    pub transferrin_sat_pct: f64,
    pub ferritin_ng_ml: f64,
    pub hepcidin_ng_ml: f64,
    pub oral_iron_absorption_fraction: f64,
    pub reticulocyte_pct: f64,
    pub hb_g_dl: f64,
    pub mcv_fl: f64,
    pub epo_resistance_index: f64,
    pub anaemia_phenotype: &'static str,
    pub json: Value,
}

impl IronHemeOutput {
    /// Keep the isolated post-refill comparison separate from live marrow.
    pub(crate) fn attach_recovery_reference(&mut self, input: &IronHemeInput, ctx: IronHemeContext) {
        self.json["recovery"] = recovery::solve(input, &ctx).0;
    }

    /// Donation/altitude owns the post-refill response, never a second RBC
    /// iron debit. Apply once to the selected background or acute observation.
    pub(crate) fn apply_recovery(&mut self, input: &IronHemeInput, ctx: IronHemeContext) {
        if !input.recovery_requested() {
            return;
        }
        let (recovery, hb_ratio, retic_ratio) = recovery::solve(input, &ctx);
        self.hb_g_dl = (self.hb_g_dl * hb_ratio).clamp(4.2, 20.5);
        self.reticulocyte_pct = (self.reticulocyte_pct * retic_ratio).clamp(0.05, 18.);
        let reference = if ctx.is_male { 15. } else { 13.5 };
        if self.anaemia_phenotype == "normal_erythropoiesis" && self.hb_g_dl < reference - 1.2 {
            self.anaemia_phenotype = "post_donation_anaemia";
        }
        self.json["recovery"] = recovery;
        self.json["hb_g_dl"] = json!(round3(self.hb_g_dl));
        self.json["reticulocyte_pct"] = json!(round3(self.reticulocyte_pct));
        self.json["anaemia_phenotype"] = json!(self.anaemia_phenotype);
        self.json["iron_v2"]["scope"] = json!("background iron only; separate post-refill recovery balance");
    }
}

fn causal_onset(horizon_days: f64, start_day: Option<f64>, tau_days: f64) -> f64 {
    match start_day {
        None => 1.0,
        Some(sd) if horizon_days <= sd => 0.0,
        Some(sd) => {
            let dt = (horizon_days - sd).max(0.0);
            (-(-dt / tau_days.max(0.25)).exp_m1()).clamp(0.0, 1.0)
        }
    }
}

// Observation ages for the legacy relative-load assay. Physical iron mass
// is owned solely by flux. A new therapy cannot erase ongoing chronic loss.
#[derive(Clone, Copy, Debug, Deserialize, serde::Serialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct AssayHistory {
    loss_rate: f64,
    loss_us: u64,
    therapy: (f64, f64, Option<f64>),
    therapy_us: u64,
}

impl AssayHistory {
    pub(crate) fn advance(input: &IronHemeInput, saved: Option<Self>, start: u64, dt: u64)
        -> Result<Option<Self>, String>
    {
        if saved.is_some_and(|p| p.loss_us > start || p.therapy_us > start) {
            return Err("iron assay clock exceeds elapsed history".into());
        }
        let loss_rate = input.chronic_blood_loss_ml_day;
        let therapy = (input.oral_iron_load, input.iv_iron_load, input.iron_therapy_start_day);
        let dated = therapy.2.is_some() && (therapy.0 > 0. || therapy.1 > 0.);
        if input.recovery_requested() || (loss_rate == 0. && !dated) {
            return Ok(None);
        }
        let loss_us = if loss_rate > 0. {
            saved.filter(|p| p.loss_rate == loss_rate).map_or(0, |p| p.loss_us)
                .checked_add(dt).ok_or("iron loss clock overflow")?
        } else { 0 };
        let therapy_us = if dated {
            saved.filter(|p| p.therapy == therapy).map_or(0, |p| p.therapy_us)
                .checked_add(dt).ok_or("iron assay therapy clock overflow")?
        } else { 0 };
        Ok(Some(Self { loss_rate, loss_us, therapy, therapy_us }))
    }
}

pub fn evaluate_iron_heme(input: &IronHemeInput, ctx: IronHemeContext) -> IronHemeOutput {
    evaluate_assay(input, ctx, None)
}

pub(crate) fn evaluate_assay(input: &IronHemeInput, ctx: IronHemeContext, history: Option<AssayHistory>) -> IronHemeOutput {
    let gfr = ctx.gfr_ml_min.clamp(5.0, 160.0);
    let ckd_frac = ((65.0 - gfr).max(0.0) / 55.0).clamp(0.0, 1.0);
    let sepsis = ctx.sepsis_severity.clamp(0.0, 1.0);
    let cancer = ctx.cancer_burden.clamp(0.0, 1.0);
    let il6_pos = ctx.il6_gene_l2.max(0.0);
    let chemo = ctx.chemo_myelosuppression.clamp(0.0, 1.0);
    let trauma_ext_loss_ml = ctx.trauma_blood_loss_ml.clamp(0.0, 4000.0);
    let trauma_frac_seq_ml = ctx.trauma_fracture_hematoma_ml.clamp(0.0, 4000.0);
    let trauma_circulating_loss_ml = (trauma_ext_loss_ml + trauma_frac_seq_ml).clamp(0.0, 4000.0);

    let haemolysis = input.haemolysis();
    let engaged = input.is_engaged()
        || input.g6pd.is_some()
        || ckd_frac > 0.0
        || sepsis > 0.0
        || cancer > 0.0
        || il6_pos > 0.0
        || chemo > 0.0
        || trauma_circulating_loss_ml > 0.0;

    // Sex-specific healthy reference baselines (Beutler & Waalen 2006 PMID 16189263)
    let base_hb = if ctx.is_male { 15.0 } else { 13.5 };
    let base_ferritin = if ctx.is_male { 135.0 } else { 75.0 };
    let base_iron = if ctx.is_male { 21.0 } else { 18.0 };
    let base_tsat = if ctx.is_male { 32.0 } else { 28.0 };
    let base_hepcidin = if ctx.is_male { 26.0 } else { 22.0 };
    let base_mcv = if ctx.is_male { 90.0 } else { 89.0 };
    let base_stores_mg = if ctx.is_male { 950.0 } else { 420.0 };

    // Systemic inflammatory IL-6 drive (Nemeth 2004 JCI PMID 15124018)
    let infl_drive = (input.inflammation_il6_load
        + 1.15 * sepsis
        + 0.72 * cancer
        + 0.32 * il6_pos.tanh())
    .clamp(0.0, 2.8);

    // Cumulative permanent iron loss from chronic bleed & external haemorrhage (~0.45 mg Fe/mL);
    // internal fracture haematoma iron is transiently sequestered in tissue macrophages and
    // recycled (NOT permanently eliminated from total body iron stores!).
    let loss_days = history.map_or(ctx.horizon_days, |p| p.loss_us as f64 / 86_400_000_000.);
    let eff_bleed_days = loss_days.clamp(0.0, 365.0);
    let recycled_hematoma_frac = (-ctx.horizon_days.max(0.0) / 21.0).exp();
    let permanent_loss_mg =
        (input.chronic_blood_loss_ml_day * eff_bleed_days + trauma_ext_loss_ml) * 0.45;
    let transient_seq_mg = trauma_frac_seq_ml * 0.45 * 0.25 * recycled_hematoma_frac;
    let cumulative_loss_mg = permanent_loss_mg + transient_seq_mg;
    let raw_store_depletion = (cumulative_loss_mg / (base_stores_mg + 220.0)).clamp(0.0, 1.0);

    // 1. Hepcidin (ng/mL): raised by IL-6 inflammation & reduced renal clearance in CKD;
    //    suppressed by true iron store depletion & compensatory erythropoietic erythroferrone!
    let hepcidin_infl_mult = 1.0 + 5.20 * infl_drive + 2.20 * ckd_frac;
    let hepcidin_ida_supp = (-2.60 * raw_store_depletion).exp();
    let hepcidin_haem_supp = 1.0 - 0.55 * haemolysis;
    let hepcidin_ng_ml =
        (base_hepcidin * hepcidin_infl_mult * hepcidin_ida_supp * hepcidin_haem_supp)
            .clamp(1.2, 340.0);

    // 2. Enterocyte ferroportin oral iron absorption gating (Nemeth 2004 Science; Bregman 2013)
    // Healthy hepcidin ~24 -> ~0.72 relative access; low hepcidin in IDA -> ~1.0; high hepcidin >120 -> <0.08!
    let oral_fpn_gate = (1.0 / (1.0 + (hepcidin_ng_ml / 36.0).powi(2))).clamp(0.04, 1.0);
    let baseline_fpn_gate = 1.0 / (1.0 + (base_hepcidin / 36.0).powi(2));
    let oral_iron_absorption_fraction = (0.14 * (oral_fpn_gate / baseline_fpn_gate)).clamp(0.008, 0.42);

    // Causal iron therapy onset (illustrative equilibration tau = 14 d for oral, 4 d for IV)
    let therapy_days = history.map_or(ctx.horizon_days, |p| p.therapy_us as f64 / 86_400_000_000.);
    let oral_eff = input.oral_iron_load * causal_onset(therapy_days, input.iron_therapy_start_day, 14.0);
    let iv_eff = input.iv_iron_load * causal_onset(therapy_days, input.iron_therapy_start_day, 4.0);

    // Bioavailable iron delivered: oral is tightly throttled by hepcidin/ferroportin, IV bypasses gut!
    let oral_bioavail = oral_eff * (oral_fpn_gate / baseline_fpn_gate).clamp(0.05, 1.40);
    let iv_bioavail = 1.15 * iv_eff;
    let net_store_depletion = (raw_store_depletion * (-0.95 * oral_bioavail - 1.35 * iv_bioavail).exp())
        .clamp(0.0, 1.0);

    // 3. Ferritin (ng/mL): falls deeply in true IDA; RISES in inflammation/ACD (macrophage iron trapping
    //    + acute-phase ferritin induction), haemolysis, and chemo marrow arrest (unused iron)!
    let acute_phase_ferritin =
        1.0 + 2.35 * infl_drive + 0.55 * ckd_frac + 0.45 * haemolysis + 0.35 * chemo;
    let iron_repletion_ferritin = 1.0 + 0.45 * oral_bioavail + 0.95 * iv_bioavail;
    let ferritin_ng_ml = (base_ferritin
        * (1.0 - 0.91 * net_store_depletion)
        * acute_phase_ferritin
        * iron_repletion_ferritin)
        .clamp(4.0, 1800.0);

    // 4. Macrophage ferroportin trapping (functional iron deficiency) -> drops plasma iron & TSAT!
    let hepcidin_excess = ((hepcidin_ng_ml - base_hepcidin).max(0.0) / 90.0).clamp(0.0, 3.0);
    let res_trap_factor = (1.0 / (1.0 + 0.85 * hepcidin_excess)).clamp(0.24, 1.0);
    // IV iron directly loads circulating transferrin & labile RES iron, partially overcoming ACD block
    let iv_plasma_rescue = 1.0 + 0.52 * iv_eff * (1.0 - res_trap_factor) + 0.14 * iv_eff;
    let oral_plasma_rescue = 1.0 + 0.18 * oral_bioavail;
    let true_ida_iron_drop = 1.0 - 0.78 * net_store_depletion;
    let tsat_factor = (true_ida_iron_drop * res_trap_factor * iv_plasma_rescue * oral_plasma_rescue)
        .clamp(0.10, 2.20);
    let serum_iron_umol_l = (base_iron * tsat_factor).clamp(2.0, 52.0);
    let transferrin_sat_pct = (base_tsat * tsat_factor).clamp(3.0, 92.0);

    // 5. EPO resistance & erythropoiesis (Weiss & Goodnough 2005; Ganz 2011; Macdougall 2014)
    let epo_resistance_index = (0.45 * (0.85 * infl_drive).tanh()
        + 0.35 * (hepcidin_excess / 1.4).tanh()
        + 0.25 * ckd_frac)
        .clamp(0.0, 0.95);
    let epo_signal = (ctx.epo_mu_ml / 12.0).clamp(0.25, 12.0);
    let effective_epo_drive =
        (1.0 + 0.45 * (epo_signal - 1.0).max(0.0) * (1.0 - 0.75 * epo_resistance_index))
            * (1.0 - 0.38 * ckd_frac * (1.0 - 0.40 * (epo_signal - 1.0).clamp(0.0, 1.0)));

    // Iron-limited marrow synthesis (TSAT < 20% restricts haem assembly)
    let iron_supply_factor = (transferrin_sat_pct / base_tsat).clamp(0.18, 1.10).powf(0.55);
    // Chemotherapy myelosuppression directly shuts down marrow erythroid precursors (iron alone CANNOT rescue!)
    let marrow_capacity = (1.0 - 0.88 * chemo).clamp(0.08, 1.0);

    // Reticulocyte percentage (healthy baseline = 1.20%):
    // Surges strongly in haemolysis (if marrow & iron permit); crashes under chemo aplasia or low-iron/high-hepcidin arrest!
    let haem_drive = 1.0 + 6.20 * haemolysis;
    let reticulocyte_pct = (1.20
        * marrow_capacity
        * iron_supply_factor
        * effective_epo_drive.clamp(0.45, 2.6)
        * haem_drive
        * (1.0 - 0.30 * epo_resistance_index))
        .clamp(0.05, 18.0);

    // 6. Haemoglobin (g/dL; exact sex-specific healthy baseline when all perturbations == 0)
    let haemolysis_hb_drop = 4.6 * haemolysis * (1.0 - 0.25 * marrow_capacity * iron_supply_factor);
    let ida_hb_drop = 5.4 * net_store_depletion;
    let acd_hb_drop =
        3.4 * (1.0 - res_trap_factor) * (1.0 - 0.62 * (iv_eff / (0.45 + iv_eff)))
            + 1.6 * ckd_frac * (1.0 - 0.42 * (iv_eff / (0.45 + iv_eff)));
    let chemo_hb_drop = 3.8 * chemo;
    let acute_bleed_hb_drop = 3.5 * (trauma_circulating_loss_ml / 2500.0).clamp(0.0, 1.0);
    let hb_g_dl = (base_hb
        - ida_hb_drop
        - acd_hb_drop
        - haemolysis_hb_drop
        - chemo_hb_drop
        - acute_bleed_hb_drop)
        .clamp(4.2, 20.5);

    // 7. MCV (fL): drops microcytically in true IDA; mild macrocytic reticulocytosis in haemolysis
    let mcv_fl = (base_mcv - 19.0 * net_store_depletion + 5.5 * haemolysis * marrow_capacity)
        .clamp(62.0, 112.0);

    let anaemia_phenotype = if hb_g_dl >= base_hb - 1.2 {
        "normal_erythropoiesis"
    } else if chemo >= 0.45 {
        "chemotherapy_myelosuppression_anaemia"
    } else if haemolysis >= 0.30 {
        "haemolytic_anaemia_reticulocytosis"
    } else if net_store_depletion >= 0.35 && ferritin_ng_ml < 30.0 {
        "true_iron_deficiency_microcytic_anaemia"
    } else if hepcidin_ng_ml > 60.0 && ferritin_ng_ml > 120.0 {
        "anaemia_of_inflammation_high_hepcidin"
    } else if ckd_frac >= 0.35 {
        "ckd_epo_deficient_anaemia"
    } else {
        "mild_anaemia"
    };

    let mut json = json!({
        "active": engaged,
        "subject_sex": if ctx.is_male { "male_ref" } else { "female_ref" },
        "anaemia_phenotype": anaemia_phenotype,
        "hb_g_dl": round3(hb_g_dl),
        "mcv_fl": round3(mcv_fl),
        "reticulocyte_pct": round3(reticulocyte_pct),
        "serum_iron_umol_l": round3(serum_iron_umol_l),
        "transferrin_sat_pct": round3(transferrin_sat_pct),
        "ferritin_ng_ml": round3(ferritin_ng_ml),
        "hepcidin_ng_ml": round3(hepcidin_ng_ml),
        "oral_iron_absorption_fraction": round4(oral_iron_absorption_fraction),
        "epo_resistance_index": round4(epo_resistance_index),
        "coupled_gfr_ml_min": round3(gfr),
        "coupled_epo_mu_ml": round3(ctx.epo_mu_ml),
        "coupled_chemo_myelosuppression": round4(chemo),
        "pmids": IRON_HEME_PMIDS,
        "role": "illustrative_mechanistic_iron_erythropoiesis_model",
        "scope": "Illustrative iron-hepcidin-ferroportin and erythropoiesis model grounded in human sex-specific Hb reference ranges and hepcidin/IL-6 physiology. Kinetic constants are illustrative mechanistic assumptions, never clinical haematology diagnosis."
    });

    annotate_survival(input, &mut json);
    IronHemeOutput {
        active: engaged,
        serum_iron_umol_l,
        transferrin_sat_pct,
        ferritin_ng_ml,
        hepcidin_ng_ml,
        oral_iron_absorption_fraction,
        reticulocyte_pct,
        hb_g_dl,
        mcv_fl,
        epo_resistance_index,
        anaemia_phenotype,
        json,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn healthy_ctx(is_male: bool, horizon_days: f64) -> IronHemeContext {
        IronHemeContext {
            is_male,
            horizon_days,
            gfr_ml_min: if is_male { 115.0 } else { 105.0 },
            epo_mu_ml: 12.0,
            sepsis_severity: 0.0,
            cancer_burden: 0.0,
            il6_gene_l2: 0.0,
            chemo_myelosuppression: 0.0,
            trauma_blood_loss_ml: 0.0,
            trauma_fracture_hematoma_ml: 0.0,
        }
    }

    #[test]
    fn gardos_spends_only_residual_survival() {
        let levels = [0.0, 1e-9, 0.25, 0.7, 1.0];
        for pk_r in levels {
            for membrane in levels {
                for gardos in levels {
                    let loss = ChronicLoss { pk_r, membrane, gardos, splenectomized: false };
                    let expected = 1.0 - (1.0 - pk_r) * (1.0 - membrane) * (1.0 - gardos);
                    assert!((loss.severity() - expected).abs() < 1e-15);
                    assert!((0.0..=1.0).contains(&loss.severity()));
                }
            }
        }
    }

    #[test]
    fn joint_loss_stays_bounded_and_never_double_charges_background() {
        let levels = [0.0, 1e-9, 0.25, 0.7, 1.0];
        for pk_r in levels {
            for membrane in levels {
                for splenectomized in [false, true] {
                    let h = ChronicLoss { pk_r, membrane, splenectomized, gardos: 0.0 }.severity();
                    let hs = membrane * if splenectomized { 0.1 } else { 1.0 };
                    assert!((h - (1.0 - (1.0 - pk_r) * (1.0 - hs))).abs() < 1e-15);
                    assert!((0.0..=1.0).contains(&h));
                    for male in [false, true] {
                        let mut input = IronHemeInput::default();
                        input.bind_chronic_loss(pk_r, membrane, splenectomized, 0.0);
                        let eval = |i: &IronHemeInput| evaluate_iron_heme(i, healthy_ctx(male, 30.0));
                        let chronic = eval(&input);
                        input.haemolysis_severity = h;
                        assert_eq!(eval(&input).json, chronic.json);
                        for load in levels {
                            input.g6pd = Some((Oxidant::Fava, load, 0.0));
                            let combined = eval(&input);
                            let severity = combined.json["experimental_g3"]["haemolysis_severity"]
                                .as_f64().unwrap();
                            assert!((h..=1.0).contains(&severity));
                            assert!(combined.hb_g_dl <= chronic.hb_g_dl);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn sex_specific_healthy_baselines_are_exact() {
        let f = evaluate_iron_heme(&IronHemeInput::default(), healthy_ctx(false, 90.0));
        let m = evaluate_iron_heme(&IronHemeInput::default(), healthy_ctx(true, 90.0));
        assert!(!f.active && !m.active);
        assert!((f.hb_g_dl - 13.5).abs() < 1e-6);
        assert!((m.hb_g_dl - 15.0).abs() < 1e-6);
        assert!(m.hb_g_dl > f.hb_g_dl + 1.0);
        assert!((f.epo_resistance_index).abs() < 1e-9);
    }

    #[test]
    fn high_hepcidin_acd_blocks_oral_iron_while_iv_iron_bypasses() {
        let acd = evaluate_iron_heme(
            &IronHemeInput {
                inflammation_il6_load: 1.5,
                ..Default::default()
            },
            healthy_ctx(false, 90.0),
        );
        let acd_oral = evaluate_iron_heme(
            &IronHemeInput {
                inflammation_il6_load: 1.5,
                oral_iron_load: 1.0,
                ..Default::default()
            },
            healthy_ctx(false, 90.0),
        );
        let acd_iv = evaluate_iron_heme(
            &IronHemeInput {
                inflammation_il6_load: 1.5,
                iv_iron_load: 1.0,
                ..Default::default()
            },
            healthy_ctx(false, 90.0),
        );
        assert!(acd.hepcidin_ng_ml > 140.0 && acd.ferritin_ng_ml > 250.0 && acd.transferrin_sat_pct < 16.0);
        assert!(acd.oral_iron_absorption_fraction < 0.025);
        // IV iron must outperform oral iron substantially in high-hepcidin inflammatory anaemia!
        assert!(acd_iv.hb_g_dl > acd_oral.hb_g_dl + 0.8);
        assert!(acd_iv.transferrin_sat_pct > acd_oral.transferrin_sat_pct + 4.0);
    }

    #[test]
    fn chronic_blood_loss_ida_vs_chemo_myelosuppression_negative_control() {
        let ida = evaluate_iron_heme(
            &IronHemeInput {
                chronic_blood_loss_ml_day: 12.0,
                ..Default::default()
            },
            healthy_ctx(false, 120.0),
        );
        let ida_oral = evaluate_iron_heme(
            &IronHemeInput {
                chronic_blood_loss_ml_day: 12.0,
                oral_iron_load: 1.5,
                ..Default::default()
            },
            healthy_ctx(false, 120.0),
        );
        assert!(ida.ferritin_ng_ml < 20.0 && ida.hepcidin_ng_ml < 6.0 && ida.mcv_fl < 78.0);
        assert!(ida_oral.hb_g_dl > ida.hb_g_dl + 2.0 && ida_oral.mcv_fl > ida.mcv_fl + 7.0);

        // Negative control: iron supplementation alone cannot rescue acute doxorubicin marrow aplasia!
        let chemo_ctx = IronHemeContext {
            chemo_myelosuppression: 0.90,
            ..healthy_ctx(true, 14.0)
        };
        let chemo = evaluate_iron_heme(&IronHemeInput::default(), chemo_ctx);
        let chemo_iron = evaluate_iron_heme(
            &IronHemeInput {
                oral_iron_load: 1.5,
                iv_iron_load: 1.5,
                ..Default::default()
            },
            chemo_ctx,
        );
        assert!(chemo.reticulocyte_pct < 0.30 && chemo.ferritin_ng_ml >= 135.0);
        assert!(chemo_iron.reticulocyte_pct < 0.35, "iron alone must not rescue chemo marrow aplasia");
    }

    #[test]
    fn continuity_and_fail_closed_validation() {
        let base = evaluate_iron_heme(&IronHemeInput::default(), healthy_ctx(false, 90.0));
        let eps = evaluate_iron_heme(
            &IronHemeInput {
                inflammation_il6_load: 1e-9,
                chronic_blood_loss_ml_day: 1e-9,
                ..Default::default()
            },
            healthy_ctx(false, 90.0),
        );
        assert!((eps.hepcidin_ng_ml - base.hepcidin_ng_ml).abs() < 1e-5);
        assert!((eps.hb_g_dl - base.hb_g_dl).abs() < 1e-6);

        assert!(IronHemeInput {
            chronic_blood_loss_ml_day: -1.0,
            ..Default::default()
        }
        .validate()
        .is_err());
        assert!(IronHemeInput {
            iv_iron_load: f64::NAN,
            ..Default::default()
        }
        .validate()
        .is_err());
    }
}

fn annotate_survival(input: &IronHemeInput, json: &mut serde_json::Value) {
    let haemolysis = input.haemolysis();
    if let Some((kind, load, activity)) = input.g6pd {
        json["experimental_g3"] = json!({
            "oxidant": kind, "load_01": load, "activity_fraction": activity,
            "haemolysis_severity": haemolysis,
            "scope": "Illustrative oxidative challenge at sampling. No basal debit or dose prediction."
        });
    }
    if let Some(loss) = input.chronic {
        let ledger = &mut json["experimental_g3"];
        ledger["pk_r_deficit_01"] = json!(loss.pk_r);
        ledger["membrane_survival_deficit_01"] = json!(loss.membrane);
        if loss.gardos > 0.0 {
            ledger["gardos_survival_deficit_01"] = json!(loss.gardos);
            ledger["gardos_guard"] = json!("HS splenectomy rescue blocked: DHS thrombosis concern. No individual thrombosis prediction or MCHC threshold.");
        }
        ledger["splenectomized"] = json!(loss.splenectomized);
        ledger["haemolysis_severity"] = json!(haemolysis);
        ledger["scope"] = json!("Illustrative shared survival budget. No fitted allele or treatment effect.");
    }
}
