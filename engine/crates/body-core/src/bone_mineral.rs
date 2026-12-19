//! Tier 1.5 — PTH / Vitamin D / Ca2+ / PO4 3- & Osteoblast/Osteoclast Bone Remodeling Engine.
//!
//! Pure-Rust, deterministic, strictly `as-of` causal, $C^0$-continuous model of systemic mineral
//! homeostasis and trabecular/cortical bone turnover:
//! - Calcium-phosphate-PTH-calcitriol feedback loop (`serum_ca_mmol_l`, `serum_po4_mmol_l`,
//!   `pth_pg_ml`, `vit_d_25oh_ng_ml`, `calcitriol_pg_ml`, `rankl_opg_ratio`,
//!   `osteoclast_activity`, `osteoblast_activity`, `bone_mineral_density_t_score`).
//! - Live CKD-Mineral Bone Disorder (CKD-MBD) coupled directly to `closed_loop.gfr_ml_min`:
//!   falling GFR impairs renal 1-alpha-hydroxylase calcitriol activation and phosphate excretion,
//!   driving secondary hyperparathyroidism and renal osteodystrophy.
//! - Sex-gated post-menopausal oestrogen loss (`female_ref` ONLY; strict no-op on `male_ref`)
//!   raising `RANKL/OPG` and osteoclast resorption, attenuated by `alendronate_load` or `denosumab_load`.
//! - Live osteolytic bone metastasis coupling (`PTHrP`/RANKL osteoclast surge & hypercalcaemia of
//!   malignancy with appropriately suppressed intact PTH).
//!
//! Literature grounding (all PMIDs live-verified retraction/erratum-free via NCBI EFetch XML):
//! - Moe et al. 2006 *Kidney Int* (PMID 16641930; KDIGO CKD-MBD position statement)
//! - Kestenbaum et al. 2005 *J Am Soc Nephrol* (PMID 15615819; human cohort: serum phosphate in CKD)
//! - Holick 2007 *N Engl J Med* (PMID 17634462; review: vitamin D deficiency & osteomalacia)
//! - Black et al. 1996 *Lancet* (PMID 8950879; RCT: FIT alendronate in postmenopausal women)
//! - McClung et al. 2006 *N Engl J Med* (PMID 16495394; RCT: denosumab in postmenopausal low BMD)
//! - Khosla 2001 *Endocrinology* (PMID 11713196; minireview: OPG/RANKL/RANK & oestrogen)
//! - Mundy 2002 *Nat Rev Cancer* (PMID 12154351; review: osteolytic bone metastasis & hypercalcaemia)

use serde::Deserialize;
use serde_json::{json, Value};

pub const BONE_MINERAL_PMIDS: &[&str] = &[
    "16641930",
    "15615819",
    "17634462",
    "8950879",
    "16495394",
    "11713196",
    "12154351",
];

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
            "therapy_start_day cannot be null; omit the field for pre-existing chronic therapy",
        )),
    }
}

/// Structural probes only. No KL, PHEX, FGF23 or NaPi-IIc genotype.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RenalChallenge {
    // A requested hormone challenge must supply local membrane competence.
    // Missing or explicitly null competence withholds the endocrine increment.
    #[serde(default, deserialize_with = "competence_or_zero")]
    pub renal_membrane_klotho_competence: f64,
    #[serde(default)]
    pub intact_fgf23_excess_01: f64,
    #[serde(default)]
    pub direct_tubular_loss_01: f64,
}

fn competence_or_zero<'de, D: serde::Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
    Ok(Option::<f64>::deserialize(d)?.unwrap_or(0.0))
}

impl Default for RenalChallenge {
    fn default() -> Self {
        Self {
            renal_membrane_klotho_competence: 1.0,
            intact_fgf23_excess_01: 0.0,
            direct_tubular_loss_01: 0.0,
        }
    }
}

impl RenalChallenge {
    fn loss_fraction(&self, signal: f64) -> f64 {
        self.direct_tubular_loss_01 + (1.0 - self.direct_tubular_loss_01) * signal
    }

    fn endocrine_signal(&self, ckd: f64) -> f64 {
        // Illustrative loss of available cofactor with CKD. Only incremental
        // intact hormone is gated. No independent CKD or KLB penalty.
        self.intact_fgf23_excess_01 * self.renal_membrane_klotho_competence * (1.0 - ckd)
    }
}

/// Two independent pools in illustrative pmol. No cross-assay conversion.
/// The relative C-terminal readout detects both intact and cleaved epitopes.
#[derive(Debug, Clone, Copy, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct FgfPools {
    intact: f64,
    fragments: f64,
    synthesis: f64,
    cleavage: f64,
    cleared: f64,
}

impl Default for FgfPools {
    fn default() -> Self {
        Self {
            intact: 4.0,
            fragments: 6.0,
            synthesis: 0.0,
            cleavage: 0.0,
            cleared: 0.0,
        }
    }
}

/// The two decay factors depend only on the duration, never on pool stocks.
#[derive(Clone, Copy)]
pub(crate) struct FgfStep {
    dt: f64,
    intact: f64,
    fragments: f64,
}
impl FgfStep {
    pub(crate) fn new(dt: f64) -> Self {
        Self { dt, intact: -(-8.0 * dt).exp_m1(), fragments: -(-12.0 * dt).exp_m1() }
    }
}

impl FgfPools {
    pub(crate) fn intact_pool(self) -> f64 { self.intact }
    pub(crate) fn at_reference(self) -> bool {
        self.intact == 4. && self.fragments == 6.
    }

    fn excess(self) -> f64 {
        (self.intact / 4.0 - 1.0).clamp(0.0, 1.0)
    }
    fn residual(self) -> f64 {
        self.intact + self.fragments - 10.0 - self.synthesis + self.cleared
    }
    pub(crate) fn valid(self) -> bool {
        [
            self.intact,
            self.fragments,
            self.synthesis,
            self.cleavage,
            self.cleared,
        ]
        .iter()
        .all(|x| (0.0..1e10).contains(x))
            && self.cleavage <= self.synthesis
            && self.residual().abs() < 1e-9 * (10.0 + self.synthesis)
    }

    pub(crate) fn advance(&mut self, dt: f64, iron_deficit: f64, adhr: bool, xlh: bool, kl: f64) {
        self.advance_step(FgfStep::new(dt), iron_deficit, adhr, xlh, kl);
    }

    pub(crate) fn advance_step(&mut self, step: FgfStep, iron_deficit: f64, adhr: bool, xlh: bool, kl: f64) {
        let dt = step.dt;
        // Feedback samples the previous tick's endocrine drive. XLH changes
        // synthesis only, not cleavage. ADHR protects a fraction of the extra
        // iron-driven production from processing (PMIDs 21880793, 24325979).
        let feedback = 1.0 / (1.0 + 0.15 * kl * self.excess());
        let extra = 64.0 * iron_deficit * feedback;
        let xlh_drive = if xlh { 28.0 * feedback } else { 0.0 };
        let protected = if adhr { 0.5 * extra } else { 0.0 };
        let intact_rate = 32.0 + xlh_drive + protected;
        let fragment_rate = 72.0 + extra - protected;
        // Exact constant-input solution, distinct turnover for each species.
        let di = (intact_rate / 8.0 - self.intact) * step.intact;
        let df = (fragment_rate / 12.0 - self.fragments) * step.fragments;
        let produced = (intact_rate + fragment_rate) * dt;
        self.intact += di;
        self.fragments += df;
        self.synthesis += produced;
        self.cleavage += fragment_rate * dt;
        self.cleared += produced - di - df;
    }

    /// In the absence of ADHR and XLH with reference intact FGF23,
    /// feedback is one. Integrate the same post-tick deficiency samples
    /// both unweighted (days) and with the fragment turnover kernel.
    pub(crate) fn integrate_fragments(&mut self, dt: f64, deficiency: f64, weighted: f64) {
        let old = self.fragments;
        self.fragments = 6. + (old - 6.) * (-12. * dt).exp() + 64. / 12. * weighted;
        let cleaved = 72. * dt + 64. * deficiency;
        self.synthesis += 32. * dt + cleaved;
        self.cleavage += cleaved;
        self.cleared += 32. * dt + cleaved - (self.fragments - old);
    }

    pub(crate) fn minerals(
        self,
        input: &BoneMineralInput,
        ctx: BoneMineralContext<'_>,
        iron: &crate::iron_heme::IronHemeOutput,
    ) -> BoneMineralOutput {
        let mut b = input.clone();
        // An explicit intact-FGF23 challenge is an observed clamp, not
        // another source to add to the endogenous pool.
        if b.renal_challenge.intact_fgf23_excess_01 == 0. {
            b.renal_challenge.intact_fgf23_excess_01 = self.excess();
        }
        let probe = b.renal_challenge;
        let gfr = ctx.gfr_ml_min.clamp(5.0, 160.0);
        let signal = probe.endocrine_signal(((65.0 - gfr) / 55.0).clamp(0.0, 1.0));
        let mut out = evaluate_bone_mineral(&b, ctx);
        // One proximal phosphate budget. Absolute GFR in mL/min. Model
        // filterability and baseline reabsorption are illustrative fractions.
        let filtered = 1.44 * ctx.gfr_ml_min * out.serum_po4_mmol_l;
        let trp = input.acute.map_or_else(|| 0.85 - 0.30 * probe.loss_fraction(signal), |(_, rates)| {
            if filtered > 0. { 1. - rates.urine[0] * 1440. / filtered } else { 0. }
        });
        let reabsorbed = filtered * trp;
        out.json["fgf23_v2"] = json!({
            "iron_as_of":{"ferritin_ng_ml":iron.ferritin_ng_ml,"hepcidin_ng_ml":iron.hepcidin_ng_ml,
                "transferrin_sat_pct":iron.transferrin_sat_pct},
            "intact_pool_pmol":self.intact,"fragment_pool_pmol":self.fragments,
            "synthesized_pmol":self.synthesis,"cleaved_pmol":self.cleavage,"cleared_pmol":self.cleared,
            "balance_error_pmol":self.residual(),"intact_relative":self.intact/4.0,
            "c_terminal_relative":(self.intact+self.fragments)/10.0,
            "intact_pg_ml":null,"c_terminal_ru_ml":null,
            "assay_status":"Relative sensitivity only. No assay calibration or age-specific scoring.",
            "endocrine_signal":signal,"renal_membrane_klotho_competence":probe.renal_membrane_klotho_competence,
            "filtered_po4_mmol_day":filtered,"reabsorbed_po4_mmol_day":reabsorbed,
            "urinary_po4_mmol_day":filtered-reabsorbed,"trp_pct":100.0*trp,
        });
        out
    }
}

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BoneMineralInput {
    // Endpoint observation only. Never replay the terminal mineral values
    // into earlier skeletal turnover quadrature points.
    #[serde(skip)]
    pub(crate) acute: Option<(crate::bus_mineral_electrolytes::MineralSample,
        crate::bus_mineral_electrolytes::RenalFlux)>,
    #[serde(default)]
    pub renal_challenge: RenalChallenge,
    #[serde(skip)]
    pub(crate) casr_shift: Option<i8>,
    #[serde(skip)]
    pub(crate) cyp27b1_null: bool,
    #[serde(skip)]
    pub(crate) window: Window,
    #[serde(default)]
    pub active: bool,
    /// Nutritional / sunlight 25(OH)D deficiency severity (0..=1.0).
    #[serde(default)]
    pub vitamin_d_deficiency_severity: f64,
    /// Exogenous cholecalciferol/ergocalciferol replacement load (0..=2.0).
    #[serde(default)]
    pub vitamin_d_replacement_load: f64,
    /// Post-menopausal oestrogen loss severity (0..=1.0; strictly inactive on `male_ref`).
    #[serde(default)]
    pub postmenopausal_estrogen_loss: f64,
    /// Bisphosphonate osteoclast inhibition load (0..=2.0).
    #[serde(default)]
    pub alendronate_load: f64,
    /// Anti-RANKL monoclonal antibody load (0..=2.0).
    #[serde(default)]
    pub denosumab_load: f64,
    /// Primary autonomous parathyroid adenoma severity (0..=1.0).
    #[serde(default)]
    pub primary_hyperparathyroidism_severity: f64,
    /// Optional causal start day (0..=3650) for vitamin D / alendronate / denosumab therapy.
    /// Omitted (`None`) = pre-existing chronic therapy; explicit `Some(sd)` (including `0.0`) ramps smoothly from `0` for `t > sd`.
    #[serde(default, deserialize_with = "deserialize_non_null_opt_f64")]
    pub therapy_start_day: Option<f64>,
}

// Only prescribed stationary drivers can be replayed from an earlier
// anchor. Never include a sampled PTH, the terminal GFR or a tumour endpoint
// in that key. Keep exact prefix loss, not the displayed rounded T score.
const DAY_US: f64 = 86_400_000_000.;

#[derive(Clone, Debug, Deserialize, serde::Serialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Turnover {
    as_of_us: u64,
    segment_us: u64,
    adrenal_end_us: Option<u64>,
    therapy_us: u64,
    deficiency_us: u64,
    driver: String,
    therapy: String,
    opening: String,
    through: String,
    checksum: String,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Window {
    days: Option<f64>,
    opening: f64,
    deficiency_offset: f64,
    hpa_origin_us: Option<u64>,
    held: bool,
}

impl Turnover {
    fn digest(&self, male: bool) -> String {
        let bytes = json!(["bone.v1", male, self.as_of_us, self.segment_us, self.adrenal_end_us, self.therapy_us,
            self.deficiency_us, self.driver, self.therapy, self.opening, self.through]);
        crate::sha256::sha256_hex(bytes.to_string().as_bytes())
    }

    fn check(&self, male: bool, start_us: u64) -> Result<(f64, f64), String> {
        let decode = |s: &str| s.parse::<f64>().ok().filter(|v| (0.0..=4.5).contains(v))
            .ok_or("invalid saved bone loss");
        let a = decode(&self.opening)?;
        let b = decode(&self.through)?;
        if self.as_of_us != start_us || self.segment_us > start_us || self.therapy_us > start_us
            || self.deficiency_us > start_us || a > b || self.checksum != self.digest(male)
        {
            return Err("invalid bone turnover history".into());
        }
        Ok((a, b))
    }

    pub(crate) fn finish(mut self, male: bool, out: &BoneMineralOutput) -> Self {
        self.through = out.loss.to_string();
        self.checksum = self.digest(male);
        self
    }
}

impl BoneMineralInput {
    /// A clipped course reuses the original event-split quadrature. A real
    /// prescription change seals the old integral before the new exposure.
    pub(crate) fn resume(
        &mut self, old: Option<&Turnover>, ctx: BoneMineralContext<'_>,
        start_us: u64, dt_us: u64, hpa_entry_us: u64, endpoint_only: bool,
    ) -> Result<Option<Turnover>, String> {
        let (prefix, through) = old.map(|p| p.check(ctx.is_male, start_us))
            .transpose()?.unwrap_or_default();
        let Some(e) = ctx.endocrine_input else { return Ok(None) };
        let hpa = e.adrenal_engaged(0., 0.);
        let estrogen = if ctx.is_male { 0. } else { self.postmenopausal_estrogen_loss };
        let prescribed = self.primary_hyperparathyroidism_severity > 0. || estrogen > 0.
            || self.vitamin_d_deficiency_severity > 0. || hpa
            || self.alendronate_load > 0. || self.denosumab_load > 0. || self.vitamin_d_replacement_load > 0.;
        // Leave unsupported stand-alone assays untouched. If a known stock
        // exists, hold it rather than inventing the course of an acute shock,
        // changing CKD, metastasis or terminal age-derived menopause drive.
        let held = endpoint_only || ctx.gfr_ml_min < 65. || ctx.bone_metastasis_burden > 0.
            || ctx.sepsis_severity > 0. || ctx.trauma_stress > 0.;
        if old.is_none() && (held || !prescribed) {
            return Ok(None);
        }
        let therapy = json!([self.vitamin_d_replacement_load, self.alendronate_load,
            self.denosumab_load, self.therapy_start_day]).to_string();
        let driver = if held { String::new() } else {
            json!([self.primary_hyperparathyroidism_severity, estrogen,
                self.vitamin_d_deficiency_severity, therapy, e.cushing_severity,
                e.adrenal_insufficiency_severity, e.surgical_stress_load, e.dexamethasone_load,
                e.prednisone_load, e.hydrocortisone_load, e.steroid_therapy_start_day,
                e.solver_refinement]).to_string()
        };
        let same = old.filter(|p| !held && p.driver == driver);
        if hpa && same.is_some_and(|p| p.adrenal_end_us != Some(hpa_entry_us)) {
            return Err("bone and adrenal clocks disagree".into());
        }
        let past = same.map_or(0, |p| p.segment_us);
        let tx = old.filter(|p| p.therapy == therapy).map_or(0, |p| p.therapy_us);
        let deficit = if self.vitamin_d_deficiency_severity > 0. {
            old.map_or(0, |p| p.deficiency_us)
        } else { 0 };
        let hpa_origin = if hpa {
            hpa_entry_us.checked_sub(past).ok_or("bone and adrenal clocks disagree")?
        } else { 0 };
        let opening = if same.is_some() { prefix } else { through };
        let segment_us = if held { 0 } else { past + dt_us };
        // Keep ongoing therapy and nutrient age across unrelated changes.
        // This is a private clone. Never mutate a saved prescription.
        let tx_offset = tx.checked_sub(past).ok_or("invalid bone therapy age")? as f64 / DAY_US;
        self.therapy_start_day = self.therapy_start_day.map(|day| day - tx_offset);
        self.window = Window {
            days: Some(if held { ctx.horizon_days } else { segment_us as f64 / DAY_US }),
            opening,
            deficiency_offset: deficit.saturating_sub(past) as f64 / DAY_US,
            hpa_origin_us: Some(hpa_origin),
            held,
        };
        Ok(Some(Turnover {
            as_of_us: start_us + dt_us, segment_us, therapy_us: tx + dt_us,
            adrenal_end_us: hpa.then_some(hpa_entry_us + dt_us),
            deficiency_us: if self.vitamin_d_deficiency_severity > 0. { deficit + dt_us } else { 0 },
            driver, therapy, opening: opening.to_string(), through: String::new(), checksum: String::new(),
        }))
    }
}

impl BoneMineralInput {
    pub fn is_engaged_for_sex(&self, is_male: bool) -> bool {
        let eff_meno = if is_male {
            0.0
        } else {
            self.postmenopausal_estrogen_loss
        };
        self.active
            || self.vitamin_d_deficiency_severity > 0.0
            || self.vitamin_d_replacement_load > 0.0
            || eff_meno > 0.0
            || self.alendronate_load > 0.0
            || self.denosumab_load > 0.0
            || self.primary_hyperparathyroidism_severity > 0.0
    }

    pub fn is_engaged(&self) -> bool {
        self.is_engaged_for_sex(false)
    }

    pub fn validate(&self) -> Result<(), String> {
        let check01 = |v: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(0.0..=1.0).contains(&v) {
                return Err(format!("bone_mineral.{name} must be finite and within 0..=1"));
            }
            Ok(())
        };
        let check02 = |v: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(0.0..=2.0).contains(&v) {
                return Err(format!("bone_mineral.{name} must be finite and within 0..=2"));
            }
            Ok(())
        };
        let probe = self.renal_challenge;
        check01(probe.renal_membrane_klotho_competence, "renal_membrane_klotho_competence")?;
        check01(probe.intact_fgf23_excess_01, "intact_fgf23_excess_01")?;
        check01(probe.direct_tubular_loss_01, "direct_tubular_loss_01")?;
        check01(self.vitamin_d_deficiency_severity, "vitamin_d_deficiency_severity")?;
        check02(self.vitamin_d_replacement_load, "vitamin_d_replacement_load")?;
        check01(self.postmenopausal_estrogen_loss, "postmenopausal_estrogen_loss")?;
        check02(self.alendronate_load, "alendronate_load")?;
        check02(self.denosumab_load, "denosumab_load")?;
        check01(
            self.primary_hyperparathyroidism_severity,
            "primary_hyperparathyroidism_severity",
        )?;
        if let Some(sd) = self.therapy_start_day {
            if !sd.is_finite() || !(0.0..=3650.0).contains(&sd) {
                return Err(
                    "bone_mineral.therapy_start_day must be finite and within 0..=3650".into(),
                );
            }
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy)]
pub struct BoneMineralContext<'a> {
    pub is_male: bool,
    pub horizon_days: f64,
    pub gfr_ml_min: f64,
    pub bone_metastasis_burden: f64,
    pub glucocorticoid_excess: f64,
    /// Optional live endocrine input & stress context for time-resolved HPA steroid integration.
    pub endocrine_input: Option<&'a crate::endocrine_axes::EndocrineAxesInput>,
    pub sepsis_severity: f64,
    pub trauma_stress: f64,
}

#[derive(Debug, Clone)]
pub struct BoneMineralOutput {
    pub active: bool,
    pub serum_ca_mmol_l: f64,
    pub serum_po4_mmol_l: f64,
    pub pth_pg_ml: f64,
    pub vit_d_25oh_ng_ml: f64,
    pub calcitriol_pg_ml: f64,
    pub rankl_opg_ratio: f64,
    pub osteoclast_activity: f64,
    pub osteoblast_activity: f64,
    pub bone_mineral_density_t_score: f64,
    loss: f64,
    pub fracture_risk_multiplier: f64,
    pub hypercalcaemia_of_malignancy: bool,
    pub json: Value,
    // Same-day context only. No checkpoint stock or inferred PTH history.
    pth_assay: PthAssay,
}

#[derive(Clone, Copy, Debug)]
struct PthAssay {
    day: f64,
    reference_pth: f64,
    estrogen_loss: f64,
    pthrp_drive: f64,
    gc_excess: f64,
    rankl_block: f64,
    oc_block: f64,
}

impl PthAssay {
    // Shared with every legacy quadrature point. Hold context and therapy
    // fixed when comparing the two PTH inputs at the time of observation.
    fn response(self, pth_pg_ml: f64) -> (f64, f64) {
        let pth_excess_norm = ((pth_pg_ml - 36.0).max(0.0) / 160.0).clamp(0.0, 3.0);
        let raw_rankl_opg = 1.0
            + 1.15 * self.estrogen_loss
            + 0.68 * pth_excess_norm
            + 0.95 * self.pthrp_drive
            + 0.45 * (0.8 * self.gc_excess).tanh();
        let rankl = (raw_rankl_opg * (1.0 - self.rankl_block)).clamp(0.15, 5.5);
        let oc = (rankl * (1.0 - self.oc_block)).clamp(0.12, 5.5);
        (rankl, oc)
    }
}

impl BoneMineralOutput {
    // PTH exposure pattern matters (PMID 21544866). FHH can elevate PTH
    // without the BMD phenotype of primary hyperparathyroidism (PMID 19250271).
    // A matched input contrast must not drive osteolysis tiles or ageing.
    fn record_pth_response(&mut self, source: &str) {
        let (rankl, oc) = self.pth_assay.response(self.pth_pg_ml);
        self.json["pth_response"] = json!({
            "source": source,
            "request_day": self.pth_assay.day,
            "sample_pth_pg_ml": self.pth_pg_ml,
            "reference_pth_pg_ml": self.pth_assay.reference_pth,
            "rankl_opg_drive": rankl,
            "osteoclast_drive": oc,
            "used_in_turnover_history": false,
            "clinical_skeletal_effect": null,
            "scope": "Same-day PTH sensitivity only. Turnover history, BMD, fracture and osteolysis retain the reference pathway. No clinical bone effect inferred."
        });
    }

    /// Call after a downstream renal assay commits its final PTH. Replace
    /// the observation, without adding either signal to the reference drive.
    pub fn refresh_renal_pth_response(&mut self) {
        if self.pth_pg_ml != self.pth_assay.reference_pth
            || self.json.get("pth_response").is_some()
        {
            self.record_pth_response("renal_transport");
        }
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

#[derive(Clone, Copy)]
struct MineralSnapshot {
    vit_d_25oh_ng_ml: f64,
    vitd_def_net: f64,
    calcitriol_pg_ml: f64,
    serum_po4_mmol_l: f64,
    serum_ca_mmol_l: f64,
    pth_pg_ml: f64,
    rankl_opg_ratio: f64,
    osteoclast_activity: f64,
    osteoblast_activity: f64,
    net_resorption: f64,
    pth_assay: PthAssay,
}

// One calcium and parathyroid response for the bone model and the
// proximal assay. Only the incremental surplus term comes from the
// tubular sensitivity model. No new fit to calcium or PTH endpoints.
pub(crate) fn calcium_feedback(
    input: &BoneMineralInput, experimental: bool, ckd_frac: f64,
    serum_po4_mmol_l: f64, calcitriol_pg_ml: f64, malig_ca_surge: f64,
    surplus: f64,
) -> (f64,f64) {
    let calcitriol_deficit = ((42.0 - calcitriol_pg_ml).max(0.0) / 42.0).clamp(0.0, 1.0);
    let po4_excess = (serum_po4_mmol_l - 1.10).max(0.0);
    // Opposite CaSR perturbations of one equilibrium. Partial compensation
    // moves calcium towards, but not all the way to, the new set point.
    let shift = if experimental { input.casr_shift.unwrap_or(0) as f64 } else { 0.0 };
    let ca_setpoint = 2.35 + 0.30 * shift;
    let serum_ca_mmol_l = (2.35 + 0.24 * shift
        - 0.26 * calcitriol_deficit
        - 0.14 * po4_excess
        + 0.48 * input.primary_hyperparathyroidism_severity
        + malig_ca_surge + surplus)
        .clamp(1.45, 3.85);

    let ca_hypo_drive = ((ca_setpoint - serum_ca_mmol_l).max(0.0) / 0.35).clamp(0.0, 2.0);
    let ca_hyper_supp = if input.primary_hyperparathyroidism_severity > 0.0 {
        1.0
    } else {
        (-3.6 * (serum_ca_mmol_l - ca_setpoint).max(0.0)).exp()
    };
    let secondary_pth_mult =
        1.0 + 4.80 * ckd_frac.powf(1.25) + 2.40 * po4_excess + 1.85 * calcitriol_deficit + 1.40 * ca_hypo_drive;
    let pth_pg_ml =
        (36.0 * (secondary_pth_mult + 4.50 * input.primary_hyperparathyroidism_severity) * ca_hyper_supp)
            .clamp(4.0, 950.0);

    (serum_ca_mmol_l, pth_pg_ml)
}

fn eval_mineral_state_at(
    input: &BoneMineralInput,
    eff_estrogen_loss: f64,
    ckd_frac: f64,
    bone_met: f64,
    gc_excess: f64,
    t_day: f64,
    experimental: bool,
) -> MineralSnapshot {
    let tx_onset = causal_onset(t_day, input.therapy_start_day, 21.0);
    let vitd_tx = input.vitamin_d_replacement_load * tx_onset;
    let alen_eff = input.alendronate_load * tx_onset;
    let deno_eff = input.denosumab_load * tx_onset;

    let vit_d_25oh_ng_ml =
        (36.0 * (1.0 - 0.80 * input.vitamin_d_deficiency_severity) + 28.0 * vitd_tx).clamp(4.0, 120.0);
    let substrate_ratio = (vit_d_25oh_ng_ml / 36.0).clamp(0.12, 1.35);

    let probe = if experimental { input.renal_challenge } else { RenalChallenge::default() };
    let signal = probe.endocrine_signal(ckd_frac);
    let null = experimental && input.cyp27b1_null;
    // Only a typed biallelic null bypasses both legacy floors. This is
    // the renal contribution only, without extra-renal synthesis or therapy.
    let renal_1alpha = if null {
        0.0
    } else {
        ((1.0 - 0.72 * ckd_frac.powf(1.15)) * (1.0 - 0.50 * signal)).clamp(0.18, 1.0)
    };
    let calcitriol_pg_ml =
        (42.0 * renal_1alpha * substrate_ratio.powf(0.85) * (1.0 + 0.18 * input.primary_hyperparathyroidism_severity))
            .clamp(if null { 0.0 } else { 6.0 }, 110.0);

    let vitd_def_net = ((36.0 - vit_d_25oh_ng_ml).max(0.0) / 36.0).clamp(0.0, 1.0);
    let serum_po4_mmol_l = (1.10
        + 1.18 * ckd_frac.powf(1.45)
        - 0.28 * vitd_def_net * (1.0 - 0.85 * ckd_frac)
        - 0.24 * input.primary_hyperparathyroidism_severity * (1.0 - 0.85 * ckd_frac)
        // Illustrative challenge, not an identified transport coefficient.
        // Hormone suppression acts only on residual direct transport.
        - 0.40 * probe.loss_fraction(signal))
        .clamp(0.45, 3.20);

    let denosumab_rankl_block = (0.82 * deno_eff / (0.45 + deno_eff)).clamp(0.0, 0.88);
    let alendronate_oc_block = (0.62 * alen_eff / (0.55 + alen_eff)).clamp(0.0, 0.72);
    let pthrp_drive = 1.95 * bone_met;

    let malig_ca_surge =
        0.58 * bone_met * (1.0 - 0.65 * denosumab_rankl_block - 0.45 * alendronate_oc_block).max(0.15);
    let (serum_ca_mmol_l, pth_pg_ml) = calcium_feedback(
        input, experimental, ckd_frac, serum_po4_mmol_l, calcitriol_pg_ml, malig_ca_surge, 0.);
    let pth_assay = PthAssay {
        day: t_day,
        reference_pth: pth_pg_ml,
        estrogen_loss: eff_estrogen_loss,
        pthrp_drive,
        gc_excess,
        rankl_block: denosumab_rankl_block,
        oc_block: alendronate_oc_block,
    };
    let (rankl_opg_ratio, osteoclast_activity) = pth_assay.response(pth_pg_ml);
    let osteoblast_activity = ((1.0 + 0.25 * (osteoclast_activity - 1.0).max(0.0))
        * (1.0 - 0.38 * (0.75 * gc_excess).tanh())
        * (1.0 - 0.22 * vitd_def_net))
        .clamp(0.35, 1.80);

    let net_resorption = (osteoclast_activity - osteoblast_activity).max(0.0);
    MineralSnapshot {
        vit_d_25oh_ng_ml,
        vitd_def_net,
        calcitriol_pg_ml,
        serum_po4_mmol_l,
        serum_ca_mmol_l,
        pth_pg_ml,
        rankl_opg_ratio,
        osteoclast_activity,
        osteoblast_activity,
        net_resorption,
        pth_assay,
    }
}

pub fn evaluate_bone_mineral(
    input: &BoneMineralInput,
    ctx: BoneMineralContext<'_>,
) -> BoneMineralOutput {
    // Sex-gated negative control: mask postmenopausal oestrogen loss BEFORE checking engagement!
    let eff_estrogen_loss = if ctx.is_male {
        0.0
    } else {
        input.postmenopausal_estrogen_loss
    };
    let gfr = ctx.gfr_ml_min.clamp(5.0, 160.0);
    // Smooth CKD-MBD activation strictly below GFR 65 mL/min (zero at healthy GFR 105/115)
    let ckd_frac = ((65.0 - gfr).max(0.0) / 55.0).clamp(0.0, 1.0);
    let bone_met = ctx.bone_metastasis_burden.clamp(0.0, 1.0);
    let gc_excess_end = ctx.glucocorticoid_excess.clamp(0.0, 4.0);

    let w = input.window;
    let days = w.days.unwrap_or(ctx.horizon_days);
    let engaged = input.is_engaged_for_sex(ctx.is_male)
        || w.opening > 0.
        || ckd_frac > 0.0
        || bone_met > 0.0
        || gc_excess_end > 0.0;

    // Therapy uses segment time. The matched PTH assay below stays request-local.
    let end_snap = eval_mineral_state_at(
        input,
        eff_estrogen_loss,
        ckd_frac,
        bone_met,
        gc_excess_end,
        days,
        false,
    );
    // Biochemical contrasts alone do not establish adult skeletal or fracture
    // outcomes. Preserve the incumbent remodelling trajectory and event model.
    let probe = input.renal_challenge;
    let signal = probe.endocrine_signal(ckd_frac);
    let changed = input.casr_shift.unwrap_or(0) != 0 || input.cyp27b1_null
        || signal > 0.0 || probe.direct_tubular_loss_01 > 0.0;
    let chemistry = if changed {
        eval_mineral_state_at(input, eff_estrogen_loss, ckd_frac, bone_met, gc_excess_end, days, true)
    } else {
        end_snap
    };
    let vit_d_25oh_ng_ml = end_snap.vit_d_25oh_ng_ml;
    let (serum_ca_mmol_l, serum_po4_mmol_l, pth_pg_ml, calcitriol_pg_ml) =
        if let Some((m, _)) = input.acute {
            (m.serum_ca_mmol_l, m.serum_po4_mmol_l, m.pth_pg_ml, m.calcitriol_pg_ml)
        } else {
            (chemistry.serum_ca_mmol_l, chemistry.serum_po4_mmol_l,
                chemistry.pth_pg_ml, chemistry.calcitriol_pg_ml)
        };
    let (rankl_opg_ratio, osteoclast_activity) = if input.acute.is_some() {
        end_snap.pth_assay.response(pth_pg_ml)
    } else {
        (end_snap.rankl_opg_ratio, end_snap.osteoclast_activity)
    };
    let osteoblast_activity = end_snap.osteoblast_activity;

    // 8. Strictly causal event-split cumulative BMD history integration over [0, horizon_days]
    // Late antiresorptive therapy (e.g. denosumab at day 1818) slows only subsequent loss and
    // NEVER erases prior accumulated bone loss; late steroid (day 1824) causes only 1 day of loss!
    let h_cap = if w.held { 0. } else { days.clamp(0.0, 3650.0) };
    let mut bmd_loss = 0.0_f64;
    // When a dated steroid course is known, sample it even if the
    // instantaneous terminal excess has already decayed to zero.
    let dated_hpa = w.hpa_origin_us.is_some()
        && ctx.endocrine_input.is_some_and(|e| e.adrenal_engaged(0., 0.));
    if (engaged || dated_hpa) && h_cap > 0.0 {
        let mut knots = vec![0.0_f64];
        if let Some(sd) = input.therapy_start_day {
            if sd > 0.0 && sd < h_cap {
                knots.push(sd);
            }
        }
        let adrenal = ctx.endocrine_input.cloned().map(|mut e| {
            if let Some(origin) = w.hpa_origin_us {
                e.elapsed_us_at_start = origin;
            }
            e
        });
        if let Some(endo_in) = &adrenal {
            if let Some(sd) = endo_in.steroid_therapy_start_day {
                let sd = sd - w.hpa_origin_us.unwrap_or(0) as f64 / DAY_US;
                if sd > 0.0 && sd < h_cap {
                    knots.push(sd);
                }
            }
        }
        knots.push(h_cap);
        knots.sort_by(|a, b| a.total_cmp(b));
        knots.dedup_by(|a, b| (*a - *b).abs() < 1e-12);

        let gc_at = |t_day: f64| -> f64 {
            if let Some(endo_in) = &adrenal {
                crate::endocrine_axes::glucocorticoid_excess_at_day(
                    endo_in,
                    ctx.sepsis_severity,
                    ctx.trauma_stress,
                    t_day,
                )
                .clamp(0.0, 4.0)
            } else {
                gc_excess_end
            }
        };

        for seg in knots.windows(2) {
            let t0 = seg[0];
            let t1 = seg[1];
            let seg_len = t1 - t0;
            if seg_len <= 0.0 {
                continue;
            }
            // Fixed <= 5-day midpoint quadrature (<= 1 day near rapid onset windows)
            let dt_target = if seg_len <= 60.0 { 1.0 } else { 5.0 };
            let n_steps = (seg_len / dt_target).ceil().max(1.0) as usize;
            let dt = seg_len / (n_steps as f64);
            let du = dt / 365.0;
            for k in 0..n_steps {
                let t_mid = t0 + (k as f64 + 0.5) * dt;
                let u_mid = (w.deficiency_offset + t_mid) / 365.0;
                let snap = eval_mineral_state_at(
                    input,
                    eff_estrogen_loss,
                    ckd_frac,
                    bone_met,
                    gc_at(t_mid),
                    t_mid,
                    false,
                );
                // Exact derivative of 0.32 * vitd_def_net * (u / (0.5 + u)) is 0.32 * vitd_def_net * 0.5 / (0.5 + u)^2
                let osteo_rate = 0.32 * snap.vitd_def_net * (0.5 / (0.5 + u_mid).powi(2));
                bmd_loss += (0.48 * snap.net_resorption + osteo_rate) * du;
            }
        }
    }
    let bmd_loss = (w.opening + bmd_loss).clamp(0.0, 4.5);
    let engaged = engaged || bmd_loss > 0.;
    let bone_mineral_density_t_score = if bmd_loss <= 1e-12 { 0.0 } else { -bmd_loss };
    // Epidemiological fracture risk ~1.6-2.0x per SD BMD T-score drop (exact 1.000 at T-score = 0.0)
    let fracture_risk_multiplier =
        (1.85_f64.powf(bmd_loss) * (1.0 + 0.55 * bone_met)).clamp(1.0, 16.0);

    let hypercalcaemia_of_malignancy = bone_met > 0.05 && serum_ca_mmol_l >= 2.65 && pth_pg_ml < 25.0;
    let ckd_mbd_active = ckd_frac > 0.15 && (pth_pg_ml > 65.0 || serum_po4_mmol_l > 1.45);

    let mut json = json!({
        "active": engaged || changed,
        "subject_sex": if ctx.is_male { "male_ref" } else { "female_ref" },
        "serum_ca_mmol_l": round3(serum_ca_mmol_l),
        "serum_po4_mmol_l": round3(serum_po4_mmol_l),
        "pth_pg_ml": round3(pth_pg_ml),
        "vit_d_25oh_ng_ml": round3(vit_d_25oh_ng_ml),
        "calcitriol_pg_ml": round3(calcitriol_pg_ml),
        "rankl_opg_ratio": round4(rankl_opg_ratio),
        "osteoclast_activity": round4(osteoclast_activity),
        "osteoblast_activity": round4(osteoblast_activity),
        "bone_mineral_density_t_score": round3(bone_mineral_density_t_score),
        "fracture_risk_multiplier": round3(fracture_risk_multiplier),
        "postmenopausal_estrogen_loss_effective": round4(eff_estrogen_loss),
        "ckd_mbd_active": ckd_mbd_active,
        "hypercalcaemia_of_malignancy": hypercalcaemia_of_malignancy,
        "coupled_gfr_ml_min": round3(gfr),
        "coupled_bone_metastasis_burden": round4(bone_met),
        "pmids": BONE_MINERAL_PMIDS,
        "role": "illustrative_mechanistic_bone_mineral_model",
        "scope": "Illustrative calcium-phosphate-PTH-calcitriol and RANKL/OPG osteoclast-osteoblast remodeling model coupled to live renal GFR, sex-gated post-menopausal oestrogen loss, glucocorticoid excess, and osteolytic bone metastases. Illustrative mechanistic outputs, never clinical DEXA diagnosis."
    });

    if let Some((m, rates)) = input.acute {
        json["mineral_owner"] = json!("conservation_bus");
        json["ionized_ca_mmol_l"] = json!(m.ionized_ca_mmol_l);
        json["albumin_corrected_ca_mmol_l"] = json!(m.albumin_corrected_ca_mmol_l);
        json["magnesium_mmol_l"] = json!(m.magnesium_mmol_l);
        json["fgf23_ru_ml"] = json!(m.fgf23_ru_ml);
        json["pi_avail"] = json!(m.pi_avail);
        json["renal_minerals"] = json!({
            "tmp_gfr_mmol_l":rates.tmp_gfr,
            "po4_mmol_min":rates.urine[0], "mg_mmol_min":rates.urine[1], "ca_mmol_min":rates.urine[2],
            "scope":"Equivalent one-minute flux at the committed sample. Acute FGF23 is an illustrative regulatory drive. Iron-associated pmol pools have no calibrated assay conversion."
        });
    } else if !engaged && !changed && serum_ca_mmol_l == 2.35 && serum_po4_mmol_l == 1.10
        && pth_pg_ml == 36. && calcitriol_pg_ml == 42. {
        // Constant reference is the analytical zero-flux solution. Do not
        // start a new ledger just to observe these fields at normal rest.
        use crate::bus_mineral_electrolytes as mineral;
        json["mineral_owner"] = json!("conservation_bus");
        json["ionized_ca_mmol_l"] = json!(mineral::ICA0);
        json["albumin_corrected_ca_mmol_l"] = json!(mineral::CA0);
        json["magnesium_mmol_l"] = json!(mineral::MG0);
        json["fgf23_ru_ml"] = json!(mineral::FGF0);
        json["pi_avail"] = json!(mineral::pi_avail(mineral::PO4_0, 20.));
    }
    if w.held {
        json["turnover_scope"] = json!("Prior density loss held. No dated exposure history for this interval.");
    }
    if changed || input.casr_shift.is_some() || probe.renal_membrane_klotho_competence != 1.0 {
        let mut details = json!({
            "scope": "Illustrative serum and clearance contrasts only. No adult event-rate extrapolation.",
            "renal_membrane_klotho_competence": probe.renal_membrane_klotho_competence,
            "intact_fgf23_signal": signal,
            "direct_tubular_loss_01": probe.direct_tubular_loss_01,
            "cyp27b1_null": input.cyp27b1_null,
        });
        if let Some(direction) = input.casr_shift {
            // Illustrative fractional excretion of the filterable calcium pool.
            // A 60% filterable fraction, 40.078 mg/mmol and L/day from mL/min.
            let fe_ca = match direction {
                1 => 0.007,
                -1 => 0.04,
                _ => 0.02,
            };
            let filtered_mmol_day = 1.44 * gfr * serum_ca_mmol_l * 0.60;
            details["calcium_setpoint_mmol_l"] = json!(round3(2.35 + 0.30 * direction as f64));
            details["filterable_calcium_excreted_fraction"] = json!(fe_ca);
            details["urinary_calcium_mg_day"] = json!(round3(filtered_mmol_day * fe_ca * 40.078));
        }
        json["experimental_g3"] = details;
    }

    let mut out = BoneMineralOutput {
        active: engaged || changed,
        serum_ca_mmol_l,
        serum_po4_mmol_l,
        pth_pg_ml,
        vit_d_25oh_ng_ml,
        calcitriol_pg_ml,
        rankl_opg_ratio,
        osteoclast_activity,
        osteoblast_activity,
        bone_mineral_density_t_score,
        fracture_risk_multiplier,
        hypercalcaemia_of_malignancy,
        json,
        loss: bmd_loss,
        pth_assay: PthAssay { day: ctx.horizon_days, ..end_snap.pth_assay },
    };
    if changed {
        out.record_pth_response("bone_before_optional_renal_transport");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn healthy_ctx(is_male: bool, horizon_days: f64) -> BoneMineralContext<'static> {
        BoneMineralContext {
            is_male,
            horizon_days,
            gfr_ml_min: if is_male { 115.0 } else { 105.0 },
            bone_metastasis_burden: 0.0,
            glucocorticoid_excess: 0.0,
            endocrine_input: None,
            sepsis_severity: 0.0,
            trauma_stress: 0.0,
        }
    }

    #[test]
    fn renal_pth_refresh_replaces_the_probe_without_replaying_the_interval() {
        use crate::renal_tubular::{couple_challenge, RenalInput};
        for male in [false, true] {
            let ctx = healthy_ctx(male, 365.);
            let mut reference = evaluate_bone_mineral(&BoneMineralInput::default(), ctx);
            reference.refresh_renal_pth_response();
            assert!(reference.json.get("pth_response").is_none());

            let mut loss = RenalInput::resting(&reference);
            loss.cyp27b1_activity = 0.;
            couple_challenge(&mut loss, &mut reference, ctx.gfr_ml_min, &BoneMineralInput::default()).unwrap();
            reference.refresh_renal_pth_response();
            assert!(reference.pth_pg_ml > 36.);
            assert!(reference.json["pth_response"]["osteoclast_drive"].as_f64().unwrap() > 1.);
            assert_eq!(reference.osteoclast_activity, 1.);
            assert_eq!(reference.bone_mineral_density_t_score, 0.);

            let input = BoneMineralInput {
                cyp27b1_null: true,
                denosumab_load: 1.,
                therapy_start_day: Some(350.),
                ..Default::default()
            };
            let mut out = evaluate_bone_mineral(&input, ctx);
            let before = out.json["pth_response"].clone();
            let mut r = RenalInput::resting(&out);
            r.clamp_calcitriol = true;
            couple_challenge(&mut r, &mut out, ctx.gfr_ml_min, &input).unwrap();
            let after_transport = out.clone();
            out.refresh_renal_pth_response();
            let sample = &out.json["pth_response"];
            assert_eq!(sample["sample_pth_pg_ml"], out.pth_pg_ml);
            assert_eq!(sample["source"], "renal_transport");
            assert!(
                sample["rankl_opg_drive"].as_f64().unwrap()
                    < before["rankl_opg_drive"].as_f64().unwrap()
            );
            assert_eq!(out.osteoclast_activity, after_transport.osteoclast_activity);
            assert_eq!(
                out.bone_mineral_density_t_score,
                after_transport.bone_mineral_density_t_score
            );
            assert_eq!(out.fracture_risk_multiplier, after_transport.fracture_risk_multiplier);
            let once = out.json.clone();
            out.refresh_renal_pth_response();
            assert_eq!(out.json, once);
        }
    }

    #[test]
    fn structural_gate_controls_only_incremental_endocrine_signalling() {
        let baseline: BoneMineralInput = serde_json::from_str("{}").unwrap();
        assert_eq!(baseline.renal_challenge.renal_membrane_klotho_competence, 1.0);
        for male in [false, true] {
            let mut ctx = healthy_ctx(male, 365.0);
            let mut probe = baseline.clone();
            probe.renal_challenge.intact_fgf23_excess_01 = 1.0;
            probe.renal_challenge.direct_tubular_loss_01 = 0.5;
            let on = evaluate_bone_mineral(&probe, ctx);
            probe.renal_challenge.renal_membrane_klotho_competence = 0.0;
            let off = evaluate_bone_mineral(&probe, ctx);
            let healthy = evaluate_bone_mineral(&baseline, ctx);
            assert!(on.serum_po4_mmol_l < off.serum_po4_mmol_l);
            assert!(off.serum_po4_mmol_l < healthy.serum_po4_mmol_l);
            assert_eq!(off.calcitriol_pg_ml, healthy.calcitriol_pg_ml);
            assert_eq!(on.fracture_risk_multiplier, healthy.fracture_risk_multiplier);
            ctx.gfr_ml_min = 37.5;
            probe.renal_challenge.renal_membrane_klotho_competence = 1.0;
            let ckd = evaluate_bone_mineral(&probe, ctx);
            assert_eq!(ckd.json["experimental_g3"]["intact_fgf23_signal"], 0.5);
        }
    }

    #[test]
    fn null_bypasses_floors_without_reclassifying_nutritional_deficiency() {
        for male in [true, false] {
            let mut ctx = healthy_ctx(male, 3650.0);
            ctx.gfr_ml_min = 5.0;
            let mut input = BoneMineralInput {
                vitamin_d_deficiency_severity: 1.0,
                ..Default::default()
            };
            let legacy = evaluate_bone_mineral(&input, ctx);
            assert_eq!(legacy.calcitriol_pg_ml, 6.0);
            input.cyp27b1_null = true;
            let null = evaluate_bone_mineral(&input, ctx);
            assert_eq!(null.calcitriol_pg_ml, 0.0);
            assert_eq!(legacy.fracture_risk_multiplier, null.fracture_risk_multiplier);
        }
    }

    #[test]
    fn healthy_baseline_and_male_postmenopausal_noop() {
        let f_base = evaluate_bone_mineral(&BoneMineralInput::default(), healthy_ctx(false, 1825.0));
        assert!(!f_base.active);
        assert!((f_base.serum_ca_mmol_l - 2.35).abs() < 1e-6);
        assert!((f_base.serum_po4_mmol_l - 1.10).abs() < 1e-6);
        assert!((f_base.pth_pg_ml - 36.0).abs() < 1e-6);
        assert!((f_base.bone_mineral_density_t_score).abs() < 1e-9);

        // Negative control: postmenopausal_estrogen_loss is a strict no-op on male_ref!
        let m_base = evaluate_bone_mineral(&BoneMineralInput::default(), healthy_ctx(true, 1825.0));
        let m_meno = evaluate_bone_mineral(
            &BoneMineralInput {
                postmenopausal_estrogen_loss: 1.0,
                ..Default::default()
            },
            healthy_ctx(true, 1825.0),
        );
        assert!((m_meno.rankl_opg_ratio - m_base.rankl_opg_ratio).abs() < 1e-9);
        assert!((m_meno.bone_mineral_density_t_score - m_base.bone_mineral_density_t_score).abs() < 1e-9);

        // On female_ref, postmenopausal oestrogen loss drives RANKL/OPG + BMD loss, rescued by alendronate/denosumab
        let f_meno = evaluate_bone_mineral(
            &BoneMineralInput {
                postmenopausal_estrogen_loss: 1.0,
                ..Default::default()
            },
            healthy_ctx(false, 1825.0),
        );
        let f_alen = evaluate_bone_mineral(
            &BoneMineralInput {
                postmenopausal_estrogen_loss: 1.0,
                alendronate_load: 1.0,
                ..Default::default()
            },
            healthy_ctx(false, 1825.0),
        );
        let f_deno = evaluate_bone_mineral(
            &BoneMineralInput {
                postmenopausal_estrogen_loss: 1.0,
                denosumab_load: 1.0,
                ..Default::default()
            },
            healthy_ctx(false, 1825.0),
        );
        assert!(f_meno.rankl_opg_ratio > 2.0 && f_meno.bone_mineral_density_t_score < -1.5);
        assert!(f_alen.bone_mineral_density_t_score > f_meno.bone_mineral_density_t_score + 1.0);
        assert!(f_deno.rankl_opg_ratio < f_meno.rankl_opg_ratio * 0.5);
        assert!(f_deno.bone_mineral_density_t_score > f_meno.bone_mineral_density_t_score + 1.2);
    }

    #[test]
    fn ckd_mbd_and_vitd_negative_control_and_bone_met_hypercalcaemia() {
        let ckd5 = BoneMineralContext {
            gfr_ml_min: 12.0,
            ..healthy_ctx(false, 730.0)
        };
        let mbd = evaluate_bone_mineral(&BoneMineralInput::default(), ckd5);
        let mbd_vitd = evaluate_bone_mineral(
            &BoneMineralInput {
                vitamin_d_replacement_load: 1.5,
                ..Default::default()
            },
            ckd5,
        );
        assert!(mbd.serum_po4_mmol_l > 1.9 && mbd.pth_pg_ml > 250.0 && mbd.calcitriol_pg_ml < 20.0);
        // Vitamin D alone cannot normalize Stage 5 CKD hyperphosphataemia!
        assert!(mbd_vitd.serum_po4_mmol_l > 1.9);

        // Osteolytic bone metastasis -> hypercalcaemia of malignancy + suppressed intact PTH
        let bmet = evaluate_bone_mineral(
            &BoneMineralInput::default(),
            BoneMineralContext {
                gfr_ml_min: 110.0,
                bone_metastasis_burden: 0.70,
                ..healthy_ctx(true, 365.0)
            },
        );
        assert!(bmet.serum_ca_mmol_l >= 2.70 && bmet.pth_pg_ml < 20.0);
        assert!(bmet.hypercalcaemia_of_malignancy);
    }

    #[test]
    fn continuity_and_validation() {
        let base = evaluate_bone_mineral(&BoneMineralInput::default(), healthy_ctx(false, 365.0));
        let eps = evaluate_bone_mineral(
            &BoneMineralInput {
                vitamin_d_deficiency_severity: 1e-9,
                postmenopausal_estrogen_loss: 1e-9,
                ..Default::default()
            },
            healthy_ctx(false, 365.0),
        );
        assert!((eps.pth_pg_ml - base.pth_pg_ml).abs() < 1e-6);
        assert!((eps.bone_mineral_density_t_score - base.bone_mineral_density_t_score).abs() < 1e-6);

        assert!(BoneMineralInput {
            postmenopausal_estrogen_loss: -0.1,
            ..Default::default()
        }
        .validate()
        .is_err());
        assert!(BoneMineralInput {
            alendronate_load: f64::INFINITY,
            ..Default::default()
        }
        .validate()
        .is_err());
    }
}

// Apply to each accepted meal interval using opening bus calcitriol.
pub(crate) fn dietary_fractions(calcitriol_pg_ml: f64) -> [f64; 3] {
    let c = (calcitriol_pg_ml / 45.).clamp(0.15, 2.);
    // The meal ledger posts *net* gut-to-ECF transfer. The passive limb is
    // bidirectional. Resolve it as exchange at balance, not as a second net
    // source on top of active uptake. At reference intake its 15% corresponds
    // to 132/150 mg/d, comparable to endogenous faecal loss (~2.1 mg/kg/d,
    // IOM DRI Calcium, 2011, ch 2). This reduced tracer model cannot book
    // fasting GI secretion or predict its dependence on dietary load.
    [
        0.30 * c / (c + 0.60),
        (0.55 + 0.20 * c / (c + 0.50)).clamp(0.50, 0.80),
        0.35,
    ]
}
