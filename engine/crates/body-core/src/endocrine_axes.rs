//! Tier 1.4 — Thyroid (HPT) & Adrenal Stress (HPA Cortisol + Catecholamines) Axes.
//!
//! Pure-Rust, deterministic, strictly `as-of` causal, $C^0$-continuous mechanistic models of:
//! - Hypothalamic-Pituitary-Thyroid (HPT) negative feedback (`TRH/TSH <-> fT4/fT3`), overt/subclinical
//!   hypothyroidism (`levothyroxine` replacement) and hyperthyroidism/Graves' (`methimazole` blockade,
//!   elevated BMR, resting tachycardia, atrial fibrillation risk index, accelerated LDL clearance).
//! - Hypothalamic-Pituitary-Adrenal (HPA) axis (`CRH -> ACTH -> Cortisol` + catecholamines),
//!   acute surgical/sepsis/trauma stress hyperglycaemia and T-cell immunosuppression, exogenous
//!   glucocorticoid (`dexamethasone`/`prednisone`) suppression of endogenous ACTH/cortisol, and
//!   primary adrenal insufficiency (Addison's / refractory septic shock hypotension) rescued by
//!   stress-dose hydrocortisone.
//!
//! Literature grounding (all PMIDs live-verified retraction/erratum-free via NCBI EFetch XML):
//! - Sawin et al. 1994 *N Engl J Med* (PMID 7935681; human cohort in older adults: low TSH & atrial fibrillation; illustrative AF index here is model-specific)
//! - Klein & Ojamaa 2001 *N Engl J Med* (PMID 11172193; review: thyroid hormone & cardiovascular system)
//! - Chaker et al. 2017 *Lancet* (PMID 28336049; review: hypothyroidism & levothyroxine replacement)
//! - De Leo et al. 2016 *Lancet* (PMID 27038492; review: hyperthyroidism & antithyroid therapy)
//! - Mastorakos et al. 1995 *Ann N Y Acad Sci* (PMID 8597420; review: immune/inflammatory HPA activation)
//! - Bornstein et al. 2016 *J Clin Endocrinol Metab* (PMID 26760044; guideline: primary adrenal insufficiency)
//! - Annane et al. 2018 *N Engl J Med* (PMID 29490185; RCT: hydrocortisone plus fludrocortisone in septic shock)
//! - Broersen et al. 2015 *J Clin Endocrinol Metab* (PMID 25844620; meta-analysis: steroid-induced adrenal suppression)
//!
//! Illustrative kinetic constants (onset time constants and dimensionless sensitivity slopes) are
//! calibrated for mechanistic directionality and physiological reference ranges, not patient diagnosis.

use serde::Deserialize;
use serde_json::{json, Value};

pub const ENDOCRINE_PMIDS: &[&str] = &[
    "7935681", "11172193", "28336049", "27038492", "8597420", "26760044", "29490185", "25844620",
];

fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

fn round4(x: f64) -> f64 {
    let v = (x * 10000.0).round() / 10000.0;
    if v == 0.0 {
        0.0
    } else {
        v
    }
}

fn deserialize_non_null_opt_f64<'de, D>(deserializer: D) -> Result<Option<f64>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    match Option::<f64>::deserialize(deserializer)? {
        Some(v) => Ok(Some(v)),
        None => Err(serde::de::Error::custom(
            "start_day cannot be null; omit the field for pre-existing chronic therapy",
        )),
    }
}

/// Optional input parameters for Thyroid (HPT) & Adrenal Stress (HPA) axes.
/// All fields default to `0.0` / `false` / `None` -> exact healthy euthyroid/eucortisolemic baseline.
/// Setting any non-zero severity/load automatically engages the axis even when `active` is omitted.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EndocrineAxesInput {
    #[serde(default)]
    pub active: bool,
    /// Elapsed microseconds from the same exposure origin for replay of
    /// an unchanged challenge. An explicit resume value must match the saved age.
    #[serde(default)]
    pub elapsed_us_at_start: u64,
    /// ACTH-independent adrenal cortisol production (unitless, 0..=1).
    #[serde(default)]
    pub cushing_severity: f64,
    /// Optional numerical verification. Subdivide both controller grids.
    #[serde(default)]
    pub solver_refinement: Option<u8>,
    /// Primary thyroid synthetic loss (0..=1; e.g., Hashimoto's hypothyroidism).
    #[serde(default)]
    pub hypothyroid_severity: f64,
    /// Autonomous excess thyroid hormone synthesis (0..=1; e.g., Graves' hyperthyroidism).
    #[serde(default)]
    pub hyperthyroid_severity: f64,
    /// Exogenous T4 replacement load (0..=2.0; 1.0 = full physiological replacement).
    #[serde(default)]
    pub levothyroxine_load: f64,
    /// Thionamide thyroid peroxidase inhibition load (0..=2.0).
    #[serde(default)]
    pub methimazole_load: f64,
    /// Optional causal start day (0..=3650) for levothyroxine/methimazole therapy.
    /// Omitted (`None`) = pre-existing chronic therapy; explicit `Some(sd)` (including `0.0`) ramps smoothly from `0` for `t > sd`.
    #[serde(default, deserialize_with = "deserialize_non_null_opt_f64")]
    pub thyroid_therapy_start_day: Option<f64>,
    /// Acute surgical / physical HPA stress load (0..=1.0).
    #[serde(default)]
    pub surgical_stress_load: f64,
    /// Primary adrenal cortical loss (0..=1.0; Addison's disease).
    #[serde(default)]
    pub adrenal_insufficiency_severity: f64,
    /// Potent exogenous glucocorticoid suppressing endogenous ACTH/cortisol (0..=2.0).
    #[serde(default)]
    pub dexamethasone_load: f64,
    /// Exogenous oral glucocorticoid load (0..=2.0).
    #[serde(default)]
    pub prednisone_load: f64,
    /// Stress-dose cortisol replacement load rescuing Addison's / septic shock (0..=2.0).
    #[serde(default)]
    pub hydrocortisone_load: f64,
    /// Optional causal start day (0..=3650) for glucocorticoid / hydrocortisone therapy.
    /// Omitted (`None`) = pre-existing chronic therapy; explicit `Some(sd)` (including `0.0`) ramps smoothly from `0` for `t > sd`.
    #[serde(default, deserialize_with = "deserialize_non_null_opt_f64")]
    pub steroid_therapy_start_day: Option<f64>,
}

impl EndocrineAxesInput {
    fn step(&self) -> f64 {
        0.25 / self.solver_refinement.unwrap_or(1).max(1) as f64
    }

    pub(crate) fn thyroid_engaged(&self, sepsis: f64) -> bool {
        self.hypothyroid_severity > 0.0
            || self.hyperthyroid_severity > 0.0
            || self.levothyroxine_load > 0.0
            || self.methimazole_load > 0.0
            || sepsis > 0.0
    }

    pub(crate) fn adrenal_engaged(&self, sepsis: f64, trauma: f64) -> bool {
        self.surgical_stress_load > 0.0
            || self.adrenal_insufficiency_severity > 0.0
            || self.cushing_severity > 0.0
            || self.dexamethasone_load > 0.0
            || self.prednisone_load > 0.0
            || self.hydrocortisone_load > 0.0
            || sepsis > 0.0
            || trauma > 0.0
    }

    pub fn is_engaged(&self) -> bool {
        self.active || self.thyroid_engaged(0.0) || self.adrenal_engaged(0.0, 0.0)
    }

    pub fn validate(&self) -> Result<(), String> {
        let check01 = |v: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(0.0..=1.0).contains(&v) {
                return Err(format!(
                    "endocrine_axes.{name} must be finite and within 0..=1"
                ));
            }
            Ok(())
        };
        let check02 = |v: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(0.0..=2.0).contains(&v) {
                return Err(format!(
                    "endocrine_axes.{name} must be finite and within 0..=2"
                ));
            }
            Ok(())
        };
        if self.elapsed_us_at_start > 3650 * 86_400_000_000 {
            return Err("invalid endocrine replay clock".into());
        }
        if !matches!(self.solver_refinement, None | Some(1 | 2 | 4)) {
            return Err("solver_refinement must be 1, 2 or 4".into());
        }
        check01(self.cushing_severity, "cushing_severity")?;
        check01(self.hypothyroid_severity, "hypothyroid_severity")?;
        check01(self.hyperthyroid_severity, "hyperthyroid_severity")?;
        check02(self.levothyroxine_load, "levothyroxine_load")?;
        check02(self.methimazole_load, "methimazole_load")?;
        check01(self.surgical_stress_load, "surgical_stress_load")?;
        check01(
            self.adrenal_insufficiency_severity,
            "adrenal_insufficiency_severity",
        )?;
        check02(self.dexamethasone_load, "dexamethasone_load")?;
        check02(self.prednisone_load, "prednisone_load")?;
        check02(self.hydrocortisone_load, "hydrocortisone_load")?;
        if let Some(sd) = self.thyroid_therapy_start_day {
            if !sd.is_finite() || !(0.0..=3650.0).contains(&sd) {
                return Err(
                    "endocrine_axes.thyroid_therapy_start_day must be finite and within 0..=3650"
                        .into(),
                );
            }
        }
        if let Some(sd) = self.steroid_therapy_start_day {
            if !sd.is_finite() || !(0.0..=3650.0).contains(&sd) {
                return Err(
                    "endocrine_axes.steroid_therapy_start_day must be finite and within 0..=3650"
                        .into(),
                );
            }
        }
        Ok(())
    }
}

/// Live cross-organ physiological inputs coupled into the endocrine axes.
#[derive(Debug, Clone, Copy)]
pub struct EndocrineContext {
    pub is_male: bool,
    pub horizon_days: f64,
    pub sepsis_severity: f64,
    pub trauma_stress: f64,
}

#[derive(Debug, Clone)]
pub struct EndocrineAxesOutput {
    pub active: bool,
    pub tsh_miu_l: f64,
    pub free_t4_pmol_l: f64,
    pub free_t3_pmol_l: f64,
    pub bmr_fold: f64,
    pub resting_hr_delta_bpm: f64,
    pub svr_log_delta: f64,
    pub atrial_fibrillation_risk_index: f64,
    pub ldl_clearance_fold: f64,
    pub acth_pmol_l: f64,
    pub cortisol_nmol_l: f64,
    pub catecholamine_fold: f64,
    pub stress_hyperglycemia_mmol_l_delta: f64,
    pub t_cell_immunosuppression_index: f64,
    pub vasopressor_sensitivity_index: f64,
    pub hypotension_risk_index: f64,
    pub total_glucocorticoid_excess: f64,
    pub json: Value,
}

/// Strictly causal, $C^0$-continuous therapy onset multiplier in `[0, 1]`.
/// `None` (omitted) represents pre-existing chronic equilibrated therapy (`1.0`).
/// Any supplied `Some(sd)` (including `0.0`) starts at exact `0.0` for `horizon_days <= sd`
/// and ramps smoothly via `-expm1(-(t - sd) / tau)` for `t > sd` (zero day-0 discontinuity!).
pub fn causal_onset(horizon_days: f64, start_day: Option<f64>, tau_days: f64) -> f64 {
    match start_day {
        None => 1.0,
        Some(sd) if horizon_days <= sd => 0.0,
        Some(sd) => {
            let dt = (horizon_days - sd).max(0.0);
            (-(-dt / tau_days.max(0.25)).exp_m1()).clamp(0.0, 1.0)
        }
    }
}

// Reference-normalized first-order pools. Exponential midpoint uses the
// exact constant-source turnover for each pool and evaluates feedback at
// the trial midpoint. Lifetimes of controller pools are effective response
// times. Gains and receptor affinities are illustrative adult assumptions.
#[derive(Clone, Copy, Debug)]
struct Thyroid {
    log_trh: f64,
    log_tsh: f64,
    t4: f64,
    t3: f64,
}
impl Thyroid {
    const REST: Self = Self {
        log_trh: 0.,
        log_tsh: 0.,
        t4: 1.,
        t3: 1.,
    };
    fn source(self, x: &EndocrineAxesInput, sepsis: f64, lt4: f64, mmi: f64, d1_starv: f64) -> Self {
        let error = 0.65 * (self.t4 - 1.) + 0.35 * (self.t3 - 1.);
        // Saturable TSH-receptor stimulation plus autonomous secretion.
        let stimulated = 0.5 + 1. / (1. + (-self.log_tsh).exp());
        let gland = ((1. - 0.85 * x.hypothyroid_severity) * stimulated
            + 1.95 * x.hyperthyroid_severity)
            * (1. - 0.90 * mmi / (0.55 + mmi));
        // T4 clearance includes deiodination. The converted T3 sources
        // are scaled to the T3 pool, not a second supply of intact T4.
        let dio1 = 0.55 * self.t4;
        let dio2 = 0.5 * self.t4 / (1. + self.t4);
        // Starvation low-T3 / non-thyroidal adaptation: low leptin suppresses
        // hypothalamic TRH (keeping TSH low-normal rather than hypothyroid-high)
        // and inhibits peripheral 5'-deiodinase T4->T3 conversion (`d1_starv == 1.0`
        // at neutral energy balance preserves exact resting parity).
        let trh_starv = -4.2 * (1. - d1_starv).max(0.) + 0.6 * (d1_starv - 1.).max(0.);
        Self {
            log_trh: -1.6 * error + trh_starv,
            log_tsh: self.log_trh - 4.6 * error,
            t4: gland + 0.85 * lt4,
            t3: 0.2 * gland + (dio1 + dio2) * (1. - 0.35 * sepsis) * d1_starv,
        }
    }
    fn relax(self, goal: Self, g: [f64; 4]) -> Self {
        Self {
            log_trh: self.log_trh + g[0] * (goal.log_trh - self.log_trh),
            log_tsh: self.log_tsh + g[1] * (goal.log_tsh - self.log_tsh),
            t4: self.t4 + g[2] * (goal.t4 - self.t4),
            t3: self.t3 + g[3] * (goal.t3 - self.t3),
        }
    }
}

fn thyroid(x: &EndocrineAxesInput, sepsis: f64, days: f64, step: f64, d1_starv: f64) -> Thyroid {
    let mut a = Thyroid::REST;
    if x.hypothyroid_severity
        + x.hyperthyroid_severity
        + x.levothyroxine_load
        + x.methimazole_load
        + sepsis
        + (d1_starv - 1.).abs()
        == 0.
    {
        return a;
    }
    let gains = |h: f64| {
        [
            1. / 0.4,
            1. / 0.6,
            std::f64::consts::LN_2 / 7.,
            std::f64::consts::LN_2,
        ]
        .map(|rate| -(-rate * h).exp_m1())
    };
    // Resolve the fast controller after every forcing change, then use
    // longer intervals as T4 turnover becomes the limiting timescale.
    let fast = (gains(step * 0.25), gains(step * 0.5));
    let medium = (fast.1, gains(step));
    let slow = (gains(step * 2.), gains(step * 4.));
    let onset = x.thyroid_therapy_start_day.unwrap_or(0.);
    // Split exactly at the intervention. A chronic prescription is already
    // available, while a new prescription enters the gland and T4 pool
    // only after its start. Long constant exposures reach a fixed point.
    for (mut t, end, treated) in [(0., onset.min(days), false), (onset, days, true)] {
        if t >= end {
            continue;
        }
        let lt = if treated { x.levothyroxine_load } else { 0. };
        let mm = if treated { x.methimazole_load } else { 0. };
        if a.t4 == 1.
            && a.t3 == 1.
            && x.hypothyroid_severity
                + x.hyperthyroid_severity
                + lt
                + mm
                + sepsis
                + (d1_starv - 1.).abs()
                == 0.
        {
            continue;
        }
        let start = t;
        while t < end {
            let (nominal, g) = if t - start < 2. {
                (step * 0.5, fast)
            } else if t - start < 10. {
                (step, medium)
            } else {
                (4. * step, slow)
            };
            let h = nominal.min(end - t);
            let (g1, g2) = if h == nominal {
                g
            } else {
                (gains(h * 0.5), gains(h))
            };
            let availability = if treated && x.thyroid_therapy_start_day.is_some() {
                -(-(t + 0.5 * h - onset) / 0.75).exp_m1()
            } else {
                1.
            };
            let source = |y: Thyroid| y.source(x, sepsis, lt * availability, mm * availability, d1_starv);
            let mid = a.relax(source(a), g1);
            let next = a.relax(source(mid), g2);
            let change = (next.log_trh - a.log_trh).abs()
                + (next.log_tsh - a.log_tsh).abs()
                + (next.t4 - a.t4).abs()
                + (next.t3 - a.t3).abs();
            a = next;
            t += h;
            if change < 1e-13 && availability == 1. {
                break;
            }
        }
    }
    a
}

#[derive(Debug, Clone, Copy)]
struct Adrenal {
    crh: f64,
    acth: f64,
    cortisol: f64,
}
impl Adrenal {
    const REST: Self = Self {
        crh: 1.,
        acth: 1.,
        cortisol: 1.,
    };
    fn relax(self, goal: Self, g: [f64; 3]) -> Self {
        Self {
            crh: self.crh + g[0] * (goal.crh - self.crh),
            acth: self.acth + g[1] * (goal.acth - self.acth),
            cortisol: self.cortisol + g[2] * (goal.cortisol - self.cortisol),
        }
    }
}

// The peripheral lipid history samples this value on its own absolute
// clock. Receptor expression follows the chronic treatment load, while
// serum hormones and cardiac effects follow the explicit HPT solution.
fn chronic_ldlr(x: &EndocrineAxesInput, days: f64) -> f64 {
    let available = causal_onset(days, x.thyroid_therapy_start_day, 14.);
    let lt = available * x.levothyroxine_load;
    let mm = available * x.methimazole_load;
    if x.hypothyroid_severity + x.hyperthyroid_severity + lt + mm == 0. {
        return 1.;
    }
    // At equilibrium log(TSH/TSH0) = -6.2 * feedback error.
    // Gland secretion increases monotonically with log TSH.
    let mut log_tsh = 0.;
    let mut t3 = 1.;
    let inhibition = 1. - 0.90 * mm / (0.55 + mm);
    let capacity = (1. - 0.85 * x.hypothyroid_severity) * inhibition;
    for _ in 0..10 {
        let binding = 1. / (1. + f64::exp(-log_tsh));
        let gland = capacity * (0.5 + binding) + 1.95 * x.hyperthyroid_severity * inhibition;
        let t4 = gland + 0.85 * lt;
        t3 = 0.2 * gland + 0.55 * t4 + 0.5 * t4 / (1. + t4);
        let error = 0.65 * (t4 - 1.) + 0.35 * (t3 - 1.);
        let residual = log_tsh + 6.2 * error;
        if residual.abs() < 1e-12 {
            break;
        }
        let slope =
            capacity * binding * (1. - binding) * (0.65 + 0.35 * (0.75 + 0.5 / (1. + t4).powi(2)));
        log_tsh -= residual / (1. + 6.2 * slope);
    }
    (1. + 0.42 * (t3 - 1.).clamp(-0.70, 1.60)).clamp(0.62, 1.68)
}

fn steroid_load(x: &EndocrineAxesInput, days: f64) -> (f64, f64) {
    let available = causal_onset(days, x.steroid_therapy_start_day, 1.);
    (
        ((1.45 * x.dexamethasone_load + 0.65 * x.prednisone_load) * available).min(3.5),
        x.hydrocortisone_load * available,
    )
}

fn adrenal(x: &EndocrineAxesInput, stress: f64, days: f64, step: f64) -> Adrenal {
    let loss = x.adrenal_insufficiency_severity;
    let excess = x.cushing_severity;
    let (exo, hc) = steroid_load(x, days);
    if stress + loss + excess + exo + hc == 0. {
        return Adrenal::REST;
    }
    let end = days * 24.;
    // Resolve the most recent 24 h (>19 cortisol half-lives).
    // Slow steroid absorption and stress habituation use absolute time.
    let chronic = (exo + hc) > 0. && x.steroid_therapy_start_day.is_none();
    let mut t = (end - 24.).max(if chronic { -24. } else { 0. });
    let mut a = Adrenal::REST;
    let gains = |h: f64| {
        [1. / 0.35, 1. / 0.45, std::f64::consts::LN_2 / 1.25].map(|rate| -(-rate * h).exp_m1())
    };
    let fast = (gains(step * 0.125), gains(step * 0.25));
    let normal = (gains(step * 0.5), gains(step));
    let onset = x.steroid_therapy_start_day.unwrap_or(0.) * 24.;
    while t < end {
        let (nominal, g) = if (0.0..2.).contains(&t) {
            (step * 0.25, fast)
        } else {
            (step, normal)
        };
        let mut h = nominal.min(end - t);
        if t < onset {
            h = h.min(onset - t);
        }
        let (g1, g2) = if h == nominal {
            g
        } else {
            (gains(h * 0.5), gains(h))
        };
        let hour = t + 0.5 * h;
        let (drug, replacement) = steroid_load(x, hour / 24.);
        let receptor = 1.65 * drug + 420. / 340. * replacement;
        let load = if t < 0. { 0. } else { stress };
        // Clock-modulated CRH response relative to the same-phase healthy
        // reference. The resting control remains exactly one at all phases.
        let phase = ((hour - 2.) * std::f64::consts::TAU / 24.).sin();
        let circadian = 1. + 0.22 * phase * (load + loss + excess + receptor).min(1.);
        let drive = if load == 0. {
            circadian
        } else {
            circadian * (1. + 3.5 * load * (1. + 0.25 * (-hour.max(0.) / 48.).exp()))
        };
        let source = |v: Adrenal| {
            let gc = v.cortisol + receptor;
            let feedback = (1.275 * (1. - gc) / (1. + 0.5 * gc)).exp();
            Adrenal {
                crh: drive * feedback,
                acth: v.crh * feedback,
                cortisol: (1. - loss) * (1. + 0.8 * load) * 2. * v.acth / (1. + v.acth)
                    + 1.9 * excess,
            }
        };
        let mid = a.relax(source(a), g1);
        a = a.relax(source(mid), g2);
        t += h;
    }
    a
}

const DAY_US: f64 = 86_400_000_000.;

fn axis_time(input: &EndocrineAxesInput, days: f64) -> f64 {
    (input.elapsed_us_at_start as f64 + (days * DAY_US).round()) / DAY_US
}

/// Evaluate exact instantaneous HPA total glucocorticoid excess at an arbitrary time `t_day`,
/// used by `bone_mineral.rs` for strictly causal event-split cumulative BMD history integration.
pub fn glucocorticoid_excess_at_day(
    input: &EndocrineAxesInput,
    sepsis_severity: f64,
    trauma_stress: f64,
    t_day: f64,
) -> f64 {
    let sepsis = sepsis_severity.clamp(0.0, 1.0);
    let trauma = trauma_stress.clamp(0.0, 1.0);
    let stress = (input.surgical_stress_load + 0.95 * sepsis + 0.60 * trauma).clamp(0., 2.2);
    let t = axis_time(input, t_day);
    let (exo, hc) = steroid_load(input, t);
    let a = adrenal(input, stress, t, input.step());
    ((a.cortisol + 420. / 340. * hc + 1.65 * exo).min(6.5) - 1.).max(0.)
}

pub fn evaluate_endocrine_axes(
    input: &EndocrineAxesInput,
    ctx: EndocrineContext,
) -> EndocrineAxesOutput {
    // The lipid integrator already supplies absolute exposure age.
    if input.elapsed_us_at_start == 0 {
        evaluate_with_reserve(input, ctx, None, None)
    } else {
        let mut absolute = input.clone();
        absolute.elapsed_us_at_start = 0;
        evaluate_with_reserve(&absolute, ctx, None, None)
    }
}

/// Single-owner starvation low-T3 thyroid readout `(free_t3_pmol_l, tsh_miu_l, bmr_fold)`
/// evaluated directly through `Thyroid::source` so circadian/neuroendocrine telemetry and
/// `endocrine_axes` share one adaptive-thermogenesis law (`(5.0, 1.8, 1.0)` exact at `d1_starv == 1.0`).
pub(crate) fn starvation_thyroid_readout(d1_starv: f64, sepsis: f64) -> (f64, f64, f64) {
    let x = EndocrineAxesInput::default();
    let y = thyroid(&x, sepsis.clamp(0.0, 1.0), 30.0, x.step(), d1_starv.clamp(0.45, 1.2));
    let tsh_miu_l = 1.8 * y.log_tsh.exp();
    let free_t3_pmol_l = 5. * y.t3;
    let occupancy = y.t3 / (2. + y.t3);
    let action = 3. * occupancy - 1.;
    let bmr_fold = 1. + 0.50 * action;
    (free_t3_pmol_l, tsh_miu_l, bmr_fold)
}

pub(crate) fn evaluate_with_reserve(
    input: &EndocrineAxesInput,
    ctx: EndocrineContext,
    hpa_horizon_days: Option<f64>,
    reserve: Option<&crate::endocrine_respiratory::AdrenalResult>,
) -> EndocrineAxesOutput {
    evaluate_with_starvation(input, ctx, hpa_horizon_days, reserve, 1.0)
}

pub(crate) fn evaluate_with_starvation(
    input: &EndocrineAxesInput,
    ctx: EndocrineContext,
    hpa_horizon_days: Option<f64>,
    reserve: Option<&crate::endocrine_respiratory::AdrenalResult>,
    d1_starv: f64,
) -> EndocrineAxesOutput {
    let sepsis = ctx.sepsis_severity.clamp(0.0, 1.0);
    let trauma = ctx.trauma_stress.clamp(0.0, 1.0);
    let d1 = d1_starv.clamp(0.45, 1.2);
    let engaged =
        reserve.is_some() || input.is_engaged() || sepsis > 0.0 || trauma > 0.0 || (d1 - 1.0).abs() > 1e-12;

    let days = axis_time(input, ctx.horizon_days);
    let hpa_days = hpa_horizon_days.map_or(days, |h| axis_time(input, h));
    let thy_onset = causal_onset(days, input.thyroid_therapy_start_day, 0.75);
    let lt4_eff = input.levothyroxine_load * thy_onset;
    let mmi_eff = input.methimazole_load * thy_onset;
    let thy_days = if (d1 - 1.0).abs() > 1e-12 && !input.thyroid_engaged(sepsis) {
        days.max(30.0)
    } else {
        days
    };
    let y = thyroid(input, sepsis, thy_days, input.step(), d1);
    let tsh_miu_l = 1.8 * y.log_tsh.exp();
    let free_t4_pmol_l = 16. * y.t4;
    let free_t3_pmol_l = 5. * y.t3;

    // Saturable tissue receptor response, Kd = 2x reference free T3.
    let occupancy = y.t3 / (2. + y.t3);
    let action = 3. * occupancy - 1.;
    let bmr_fold = 1. + 0.50 * action;
    let resting_hr_delta_bpm = 46. * action;
    let svr_log_delta = -0.24 * action;
    // Excess fT4/fT3 + suppressed TSH drives atrial fibrillation risk (exact 0.0 when euthyroid)
    let hyper_excess = ((free_t4_pmol_l - 16.0).max(0.0) / 18.0).clamp(0.0, 2.0);
    let tsh_supp_factor = ((1.80 - tsh_miu_l).max(0.0) / 1.80).clamp(0.0, 1.0);
    let atrial_fibrillation_risk_index =
        (0.78 * (0.85 * hyper_excess * (0.35 + 0.65 * tsh_supp_factor)).tanh()).clamp(0.0, 0.92);
    // The lipid integrator holds the untreated clearance between events.
    // Its chronic receptor target uses the same HPT equilibrium law.
    let ldl_clearance_fold = chronic_ldlr(input, days);

    let pai = input.adrenal_insufficiency_severity;
    let stress_drive = (input.surgical_stress_load + 0.95 * sepsis + 0.60 * trauma).clamp(0., 2.2);
    let (exo_gc_potency, hc_eff) = steroid_load(input, hpa_days);
    let hpa = adrenal(input, stress_drive, hpa_days, input.step());
    let acth_pmol_l = 5.5 * hpa.acth;
    let endo_cortisol_nmol_l = 340. * hpa.cortisol;
    let cortisol_nmol_l = endo_cortisol_nmol_l + 420. * hc_eff;

    // One owner for acute challenge steroids. Do not add chronic HPA output.
    let (acth_pmol_l, endo_cortisol_nmol_l, cortisol_nmol_l) = match reserve {
        Some(r) => (r.acth, r.endogenous, r.endogenous + r.exogenous),
        None => (acth_pmol_l, endo_cortisol_nmol_l, cortisol_nmol_l),
    };
    // Total effective glucocorticoid receptor activity relative to healthy baseline (= 1.0 at baseline)
    let total_gc_activity = (cortisol_nmol_l / 340.0 + 1.65 * exo_gc_potency).clamp(0.04, 6.5);
    let total_glucocorticoid_excess = (total_gc_activity - 1.0).max(0.0);

    // Sympathoadrenal catecholamines (exact 1.0 at healthy baseline)
    let catecholamine_fold = (1.0 + 2.40 * stress_drive + 0.65 * hyper_excess).clamp(1.0, 6.0);

    // Stress & glucocorticoid-induced hyperglycaemia (exact 0.0 at healthy baseline)
    let stress_hyperglycemia_mmol_l_delta = (2.25 * (0.75 * total_glucocorticoid_excess).tanh()
        + 1.65 * (0.65 * stress_drive).tanh())
    .clamp(0.0, 7.5);

    // Glucocorticoid & stress-mediated T-cell immunosuppression (exact 0.0 at healthy baseline)
    let t_cell_immunosuppression_index =
        (0.76 * (0.62 * total_glucocorticoid_excess + 0.25 * sepsis).tanh()).clamp(0.0, 0.85);

    // Permissive cortisol effect on vascular alpha-1 adrenergic vasopressor tone (Annane 2018; Bornstein 2016)
    let cortisol_deficit = ((1.0 - total_gc_activity).max(0.0)).clamp(0.0, 1.0);
    let relative_adrenal_deficit =
        (cortisol_deficit + 0.35 * sepsis * (1.0 - hc_eff.min(1.0)) * pai).clamp(0.0, 1.0);
    let vasopressor_sensitivity_index = (1.0 - 0.56 * relative_adrenal_deficit).clamp(0.35, 1.0);
    let hypotension_risk_index = (0.92
        * (1.25 * cortisol_deficit + 0.75 * sepsis * (0.45 + 0.55 * (1.0 - hc_eff.min(1.0))))
            .tanh())
    .clamp(0.0, 0.96);

    let thyroid_status = if free_t4_pmol_l < 11.5 && tsh_miu_l > 4.5 {
        "overt_hypothyroid"
    } else if free_t4_pmol_l > 22.5 && tsh_miu_l < 0.35 {
        "overt_hyperthyroid"
    } else if tsh_miu_l > 4.5 {
        "subclinical_hypothyroid"
    } else if tsh_miu_l < 0.35 {
        "subclinical_hyperthyroid"
    } else {
        "euthyroid"
    };

    let adrenal_status = if reserve.is_some() {
        "illustrative_adrenal_challenge"
    } else if cortisol_nmol_l < 140.0 && exo_gc_potency < 0.15 {
        "adrenal_insufficiency"
    } else if exo_gc_potency >= 0.25 && acth_pmol_l < 2.0 {
        "exogenous_glucocorticoid_hpa_suppression"
    } else if input.cushing_severity > 0. && cortisol_nmol_l > 600. {
        "autonomous_hypercortisolism"
    } else if cortisol_nmol_l > 600.0 {
        "acute_stress_hypercortisolemia"
    } else {
        "eucortisolemic"
    };

    let reported_days = if !input.thyroid_engaged(sepsis) && input.adrenal_engaged(sepsis, trauma) {
        hpa_days
    } else {
        days
    };
    let json = json!({
        "active": engaged,
        "elapsed_us": (reported_days*DAY_US).round() as u64,
        "subject_sex": if ctx.is_male { "male_ref" } else { "female_ref" },
        "hpt_thyroid": {
            "status": thyroid_status,
            "trh_fold": y.log_trh.exp(),
            "t3_receptor_occupancy": occupancy,
            "svr_log_delta": svr_log_delta,
            "tsh_miu_l": round3(tsh_miu_l),
            "free_t4_pmol_l": round3(free_t4_pmol_l),
            "free_t3_pmol_l": round3(free_t3_pmol_l),
            "bmr_fold": round4(bmr_fold),
            "resting_hr_delta_bpm": round3(resting_hr_delta_bpm),
            "atrial_fibrillation_risk_index": round4(atrial_fibrillation_risk_index),
            "ldl_clearance_fold": round4(ldl_clearance_fold),
            "levothyroxine_effective_load": round4(lt4_eff),
            "methimazole_effective_load": round4(mmi_eff),
        },
        "hpa_adrenal": {
            "status": adrenal_status,
            "crh_fold": reserve.is_none().then_some(hpa.crh),
            "acth_pmol_l": round3(acth_pmol_l),
            "cortisol_nmol_l": round3(cortisol_nmol_l),
            "endogenous_cortisol_nmol_l": round3(endo_cortisol_nmol_l),
            "catecholamine_fold": round4(catecholamine_fold),
            "total_glucocorticoid_activity_fold": round4(total_gc_activity),
            "stress_hyperglycemia_mmol_l_delta": round3(stress_hyperglycemia_mmol_l_delta),
            "t_cell_immunosuppression_index": round4(t_cell_immunosuppression_index),
            "vasopressor_sensitivity_index": round4(vasopressor_sensitivity_index),
            "hypotension_risk_index": round4(hypotension_risk_index),
            "hydrocortisone_effective_load": round4(hc_eff),
        },
        "pmids": ENDOCRINE_PMIDS,
        "role": "illustrative_mechanistic_endocrine_axes_model",
        "scope": "Illustrative HPT (thyroid) and HPA (adrenal cortisol/catecholamine) negative-feedback axes grounded in human endocrine reference ranges and primary clinical literature; kinetic onset constants and risk indices are illustrative mechanistic outputs, never clinical diagnosis."
    });

    EndocrineAxesOutput {
        active: engaged,
        tsh_miu_l,
        free_t4_pmol_l,
        free_t3_pmol_l,
        bmr_fold,
        resting_hr_delta_bpm,
        svr_log_delta,
        atrial_fibrillation_risk_index,
        ldl_clearance_fold,
        acth_pmol_l,
        cortisol_nmol_l,
        catecholamine_fold,
        stress_hyperglycemia_mmol_l_delta,
        t_cell_immunosuppression_index,
        vasopressor_sensitivity_index,
        hypotension_risk_index,
        total_glucocorticoid_excess,
        json,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn healthy_ctx() -> EndocrineContext {
        EndocrineContext {
            is_male: false,
            horizon_days: 90.0,
            sepsis_severity: 0.0,
            trauma_stress: 0.0,
        }
    }

    #[test]
    fn healthy_baseline_is_exact_euthyroid_eucortisolemic() {
        let out = evaluate_endocrine_axes(&EndocrineAxesInput::default(), healthy_ctx());
        assert!(!out.active);
        assert!((out.tsh_miu_l - 1.80).abs() < 1e-6);
        assert!((out.free_t4_pmol_l - 16.0).abs() < 1e-6);
        assert!((out.free_t3_pmol_l - 5.0).abs() < 1e-6);
        assert!((out.bmr_fold - 1.0).abs() < 1e-6);
        assert!((out.atrial_fibrillation_risk_index).abs() < 1e-9);
        assert!((out.acth_pmol_l - 5.5).abs() < 1e-6);
        assert!((out.cortisol_nmol_l - 340.0).abs() < 1e-6);
        assert!((out.stress_hyperglycemia_mmol_l_delta).abs() < 1e-9);
        assert!((out.t_cell_immunosuppression_index).abs() < 1e-9);
        assert!((out.vasopressor_sensitivity_index - 1.0).abs() < 1e-9);
    }

    #[test]
    fn hypothyroid_lt4_rescue_and_graves_afib_methimazole() {
        let hypo = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                hypothyroid_severity: 0.90,
                ..Default::default()
            },
            healthy_ctx(),
        );
        assert!(hypo.tsh_miu_l > 40.0 && hypo.free_t4_pmol_l < 8.0 && hypo.bmr_fold < 0.85);
        let rescued = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                hypothyroid_severity: 0.90,
                levothyroxine_load: 0.90,
                ..Default::default()
            },
            healthy_ctx(),
        );
        assert!(
            rescued.tsh_miu_l < 4.0
                && rescued.free_t4_pmol_l > 13.0
                && rescued.free_t4_pmol_l < 20.0
        );

        let graves = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                hyperthyroid_severity: 0.85,
                ..Default::default()
            },
            healthy_ctx(),
        );
        assert!(graves.tsh_miu_l < 0.1 && graves.free_t4_pmol_l > 30.0);
        assert!(graves.atrial_fibrillation_risk_index > 0.40 && graves.resting_hr_delta_bpm > 20.0);
        let mmi = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                hyperthyroid_severity: 0.85,
                methimazole_load: 1.0,
                ..Default::default()
            },
            healthy_ctx(),
        );
        assert!(mmi.free_t4_pmol_l < graves.free_t4_pmol_l - 10.0);
        assert!(mmi.atrial_fibrillation_risk_index < graves.atrial_fibrillation_risk_index - 0.15);
    }

    #[test]
    fn dexamethasone_suppresses_acth_and_lt4_does_not_rescue_addisons() {
        let dex = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                dexamethasone_load: 1.0,
                ..Default::default()
            },
            healthy_ctx(),
        );
        assert!(
            dex.acth_pmol_l < 1.0,
            "dexamethasone must suppress endogenous ACTH"
        );
        assert!(dex.stress_hyperglycemia_mmol_l_delta > 1.5);
        assert!(dex.t_cell_immunosuppression_index > 0.35);

        let addison = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                adrenal_insufficiency_severity: 0.95,
                ..Default::default()
            },
            healthy_ctx(),
        );
        let addison_lt4 = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                adrenal_insufficiency_severity: 0.95,
                levothyroxine_load: 1.0,
                ..Default::default()
            },
            healthy_ctx(),
        );
        let addison_hc = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                adrenal_insufficiency_severity: 0.95,
                hydrocortisone_load: 1.0,
                ..Default::default()
            },
            healthy_ctx(),
        );
        assert!(addison.cortisol_nmol_l < 80.0 && addison.acth_pmol_l > 25.0);
        assert!((addison_lt4.cortisol_nmol_l - addison.cortisol_nmol_l).abs() < 1e-9);
        assert!((addison_lt4.hypotension_risk_index - addison.hypotension_risk_index).abs() < 1e-9);
        assert!(addison_hc.cortisol_nmol_l > 350.0);
        assert!(addison_hc.hypotension_risk_index < addison.hypotension_risk_index - 0.50);
    }

    #[test]
    fn continuity_causality_and_fail_closed_validation() {
        let base = evaluate_endocrine_axes(&EndocrineAxesInput::default(), healthy_ctx());
        let eps = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                hypothyroid_severity: 1e-9,
                dexamethasone_load: 1e-9,
                ..Default::default()
            },
            healthy_ctx(),
        );
        assert!((eps.tsh_miu_l - base.tsh_miu_l).abs() < 1e-6);
        assert!((eps.acth_pmol_l - base.acth_pmol_l).abs() < 1e-6);

        let fut = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                hypothyroid_severity: 0.9,
                levothyroxine_load: 1.0,
                thyroid_therapy_start_day: Some(90.0),
                ..Default::default()
            },
            healthy_ctx(),
        );
        let no_tx = evaluate_endocrine_axes(
            &EndocrineAxesInput {
                hypothyroid_severity: 0.9,
                ..Default::default()
            },
            healthy_ctx(),
        );
        assert!((fut.tsh_miu_l - no_tx.tsh_miu_l).abs() < 1e-9);

        assert!(EndocrineAxesInput {
            hypothyroid_severity: -0.1,
            ..Default::default()
        }
        .validate()
        .is_err());
        assert!(EndocrineAxesInput {
            dexamethasone_load: f64::NAN,
            ..Default::default()
        }
        .validate()
        .is_err());
        assert!(EndocrineAxesInput {
            steroid_therapy_start_day: Some(4000.0),
            ..Default::default()
        }
        .validate()
        .is_err());
    }
}

#[cfg(test)]
mod feedback_tests {
    use super::*;

    #[test]
    fn controller_refinement_and_causal_therapy() {
        for sex in [true, false] {
            for mut x in [
                EndocrineAxesInput {
                    hypothyroid_severity: 0.9,
                    ..Default::default()
                },
                EndocrineAxesInput {
                    hyperthyroid_severity: 0.85,
                    ..Default::default()
                },
                EndocrineAxesInput {
                    cushing_severity: 0.85,
                    ..Default::default()
                },
                EndocrineAxesInput {
                    adrenal_insufficiency_severity: 0.95,
                    ..Default::default()
                },
                EndocrineAxesInput {
                    surgical_stress_load: 0.85,
                    ..Default::default()
                },
            ] {
                let mut errors = [0_f64; 2];
                for horizon_days in [1. / 24., 0.25, 1., 7., 30., 90.] {
                    let ctx = EndocrineContext {
                        is_male: sex,
                        horizon_days,
                        sepsis_severity: 0.,
                        trauma_stress: 0.,
                    };
                    let rows = [1, 2, 4].map(|n| {
                        x.solver_refinement = Some(n);
                        let y = evaluate_endocrine_axes(&x, ctx);
                        [
                            y.tsh_miu_l,
                            y.free_t4_pmol_l,
                            y.free_t3_pmol_l,
                            y.acth_pmol_l,
                            y.cortisol_nmol_l,
                            y.bmr_fold,
                        ]
                    });
                    for (i, pair) in rows.windows(2).enumerate() {
                        for (a, b) in pair[0].iter().zip(pair[1]) {
                            errors[i] = errors[i].max((a - b).abs() / b);
                        }
                    }
                }
                assert!(errors[0] < 0.01 && errors[1] < errors[0], "{errors:?}");
            }
        }
    }

    #[test]
    fn feedback_acts_in_both_directions() {
        let x = EndocrineAxesInput::default();
        for delta in [-0.25, 0.25] {
            let y = Thyroid {
                t4: 1. + delta,
                t3: 1. + delta,
                ..Thyroid::REST
            }
            .source(&x, 0., 0., 0., 1.);
            assert!(delta * y.log_tsh < 0. && delta * y.log_trh < 0.);
            let z = Thyroid {
                log_tsh: delta,
                ..Thyroid::REST
            }
            .source(&x, 0., 0., 0., 1.);
            assert!(delta * (z.t4 - 1.) > 0.);
        }
        let c = EndocrineAxesInput {
            cushing_severity: 0.85,
            ..Default::default()
        };
        let a = adrenal(&c, 0., 1., c.step());
        assert!(a.crh < 1. && a.acth < 1. && a.cortisol > 1.);
        let stress = |h| adrenal(&x, 0.85, h / 24., x.step()).cortisol;
        assert!(stress(32.) > stress(44.));
        for days in [0., 1., 3650.] {
            let healthy = adrenal(&x, 0., days, x.step());
            assert_eq!((healthy.crh, healthy.acth, healthy.cortisol), (1., 1., 1.));
        }
    }

    #[test]
    fn separated_hpt_and_hpa_clocks_do_not_backdate_late_adrenal_stress() {
        for is_male in [false, true] {
            let thy_only = EndocrineAxesInput {
                hypothyroid_severity: 0.7,
                levothyroxine_load: 1.0,
                ..Default::default()
            };
            let adr_only = EndocrineAxesInput {
                surgical_stress_load: 0.8,
                ..Default::default()
            };
            let combined = EndocrineAxesInput {
                surgical_stress_load: 0.8,
                ..thy_only.clone()
            };
            for hpa_h in [1.0, 6.0, 24.0] {
                let hpa_d = hpa_h / 24.0;
                let hpt_d = 30.0 + hpa_d;
                let ref_thy = evaluate_with_reserve(
                    &thy_only,
                    EndocrineContext { is_male, horizon_days: hpt_d, sepsis_severity: 0., trauma_stress: 0. },
                    None,
                    None,
                );
                let ref_adr = evaluate_with_reserve(
                    &adr_only,
                    EndocrineContext { is_male, horizon_days: hpa_d, sepsis_severity: 0., trauma_stress: 0. },
                    None,
                    None,
                );
                let split = evaluate_with_reserve(
                    &combined,
                    EndocrineContext { is_male, horizon_days: hpt_d, sepsis_severity: 0., trauma_stress: 0. },
                    Some(hpa_d),
                    None,
                );
                assert!((split.tsh_miu_l - ref_thy.tsh_miu_l).abs() < 1e-12);
                assert!((split.free_t4_pmol_l - ref_thy.free_t4_pmol_l).abs() < 1e-12);
                assert!((split.cortisol_nmol_l - ref_adr.cortisol_nmol_l).abs() < 1e-12);
                assert!((split.acth_pmol_l - ref_adr.acth_pmol_l).abs() < 1e-12);
            }
        }
    }
}
