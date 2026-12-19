//! Tier 1.2 — Revised Starling Filtration, Lymphatic Drainage, Cargo & Sentinel Lymph-Node Axis.
//!
//! Pure-Rust, deterministic, exact water- and protein-conserving two-bed (peripheral + splanchnic)
//! microvascular filtration & lymphatic transport model implementing Section 3 of the specification:
//! - Revised Starling subglycocalyx filtration (`Jv = Kf * [Pc - Pi - sigma * (pi(Cp) - pi(Cg(J)))]+`)
//!   with bisection root-finding and exact resting equilibrium algebra (Levick 2010 PMID 20200043).
//! - Saturating lymphatic drainage (`L = (1 - obs) * Lmax * d / (R - 1 + d)`), splanchnic overflow
//!   into peritoneal ascites (`O = Gspill * [Pi_spl - Pabd - Popen]+`), and exact albumin + total
//!   protein mass conservation (Levitt 2016 PMID 27486341; Morissette 1977 PMID 851930).
//! - Dietary long-chain lipid chylomicron lacteal transport (Kayden 1967 PMID 6061744), SC vs IV
//!   biologic lymphatic uptake (Richter 2014 PMID 25100673; Varkhede 2018 PMID 30011390), and
//!   sentinel lymph-node tumour seeding & two-stage CD8+ priming (Thompson 1995 PMID 7496161;
//!   Prokhnevska 2023 PMID 36580918).
//!
//! All cited PMIDs are live-verified retraction/erratum-free (`CITATION_AUDIT.tsv`):
//! 37269161, 851930, 8229810, 27486341, 9524601, 20200043, 34266581, 12472943, 20721463,
//! 22718186, 6061744, 25100673, 30011390, 7496161, 36580918.

use serde::Deserialize;
use serde_json::{json, Value};

pub const LYMPHATICS_PMIDS: &[&str] = &[
    "37269161", // Thorup 2023 Physiol Rep (human lymphatic transport systematic review)
    "851930",   // Morissette 1977 Can Med Assoc J (human plasma colloid osmotic pressure)
    "8229810",  // Gamble 1993 J Physiol (human limb microvascular Kf)
    "27486341", // Levitt 2016 Int J Gen Med (human albumin turnover & synthesis)
    "9524601",  // Manfredi 1997 Radiol Med (human portal flow pre/post meal MRA)
    "20200043", // Levick 2010 Cardiovasc Res (revised Starling principle)
    "34266581", // Itkin 2021 J Am Coll Cardiol (lymphatic system in heart failure)
    "12472943", // De Franchis 2002 J Gastroenterol Hepatol (ascites pathogenesis)
    "20721463", // Dittrich 2010 Arq Gastroenterol (portal pressure gradient & ascites)
    "22718186", // Siddall 2012 Kidney Int (nephrotic syndrome oedema)
    "6061744",  // Kayden 1967 J Clin Invest (human fat absorption lymphatic route)
    "25100673", // Richter 2014 Drug Metab Dispos (subcutaneous biotherapeutic absorption)
    "30011390", // Varkhede 2018 J Pharm Pharm Sci (SC mAb minimal PBPK)
    "7496161",  // Thompson 1995 Melanoma Res (sentinel lymph node metastasis)
    "36580918", // Prokhnevska 2023 Immunity (two-stage CD8+ priming in lymph nodes)
];

// Resting conventions shared by the isolated two-bed assay and the
// lumped plasma/interstitial albumin exchange. No assay stocks are copied.
pub(crate) const REST_LYMPH_ML_DAY: f64 = 8000.;
pub(crate) const ISF_PLASMA_PROTEIN_RATIO: f64 = 0.45;

fn hill(x: f64, k: f64) -> f64 {
    let xp = x.max(0.0);
    if xp <= 0.0 { 0.0 } else { xp / (k + xp) }
}

/// Landis-Pappenheimer cubic total-protein colloid osmotic pressure (mmHg) from total C in g/dL.
pub fn oncotic_mmhg(c_total_g_dl: f64) -> f64 {
    let c = c_total_g_dl.max(0.0);
    2.1 * c + 0.16 * c * c + 0.009 * c * c * c
}

/// Solve steady revised Starling filtration rate J (mL/min) via exact bisection on `[0, Kf*[Pc-Pi]+]`.
pub fn solve_revised_starling_j(
    kf: f64,
    ps: f64,
    sigma: f64,
    pc: f64,
    pi: f64,
    cp: f64,
) -> (f64, f64) {
    if kf <= 0.0 {
        return (0.0, cp);
    }
    let dp = (pc - pi).max(0.0);
    if dp <= 0.0 {
        return (0.0, cp);
    }
    if sigma <= 0.0 {
        return (kf * dp, cp);
    }
    let cg_of = |j: f64| -> f64 {
        if sigma >= 1.0 - 1e-12 {
            if ps <= 0.0 { 0.0 } else { cp / (1.0 + j / ps) }
        } else if ps <= 0.0 {
            cp * (1.0 - sigma)
        } else {
            let e = -(-j * (1.0 - sigma) / ps).exp_m1();
            cp * (1.0 - sigma) / ((1.0 - sigma) + sigma * e)
        }
    };
    let pi_p = oncotic_mmhg(cp);
    let f = |j: f64| -> f64 {
        let cg = cg_of(j);
        let rhs = kf * (dp - sigma * (pi_p - oncotic_mmhg(cg))).max(0.0);
        j - rhs
    };
    let hi = kf * dp;
    if f(0.0) >= 0.0 {
        return (0.0, cg_of(0.0));
    }
    let mut lo = 0.0_f64;
    let mut upper = hi;
    for _ in 0..64 {
        let mid = 0.5 * (lo + upper);
        if f(mid) < 0.0 {
            lo = mid;
        } else {
            upper = mid;
        }
    }
    let j = 0.5 * (lo + upper);
    (j, cg_of(j))
}

fn round3(x: f64) -> f64 {
    let v = (x * 1000.0).round() / 1000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn round4(x: f64) -> f64 {
    let v = (x * 10000.0).round() / 10000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn default_elapsed_min() -> f64 {
    1440.0
}

fn default_one() -> f64 {
    1.0
}

/// Reduced tumour-draining node challenge. Time is relative to the supplied
/// initial target, independent of the short Starling collection clock.
/// Blockade is supplied PD-1/PD-L1 relief, not an inferred drug dose.
#[derive(Debug, Clone, Copy, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct TdlnInput {
    pub elapsed_days: f64,
    pub initial_target_01: Option<f64>,
    pub pd1_blockade_01: f64,
    pub blockade_start_day: f64,
    pub treg_01: f64,
    pub mdsc_01: f64,
    pub hypoxia_01: f64,
}

// Dimensionless pools. Rates (/day) are illustrative, not fitted parameters.
// QSP-IO compartment structure: PMC7499194. Human lymph-node priming and
// subsequent local effector differentiation: PMID 36580918. No survival fit.
type Cycle = [f64; 11];

#[derive(Clone, Copy, Debug, serde::Serialize)]
struct NodeReport {
    elapsed_days: f64,
    viable_target: f64,
    soluble_antigen: f64,
    mature_tumour_dc: f64,
    migratory_node_dc: f64,
    naive_cd8: f64,
    primed_node_cd8: f64,
    blood_cd8: f64,
    infiltrating_cd8: f64,
    effector_cd8: f64,
    clonal_births: f64,
    cd8_losses: f64,
    cd8_balance_error: f64,
    target_killed: f64,
    pd1_relief_01: f64,
    scope: &'static str,
}

impl TdlnInput {
    // Resolve the fast DC transit first, then take daily RK4 steps. Split at
    // blockade onset so no intermediate stage samples a future intervention.
    #[inline(never)]
    fn solve(self, initial: f64, antigen: f64, flow: f64, costim: f64, refine: u32) -> NodeReport {
        let mut y = [0.; 11];
        y[0] = initial;
        y[4] = 1.;
        let migrate = 0.65 * hill(flow, 0.5);
        let access = 1. - 0.75 * self.hypoxia_01;
        let maturation = 0.65 / (1. + 3. * self.mdsc_01);
        let priming = 0.19 / (1. + 4. * self.treg_01);
        let suppression = 1. / (1. + 2. * self.treg_01 + 2. * self.mdsc_01);
        let mut t = 0.;
        for (until, relief) in [
            (self.elapsed_days.min(self.blockade_start_day), 0.),
            (self.elapsed_days, self.pd1_blockade_01),
        ] {
            let checkpoint = 0.4 + 0.6 * relief;
            let differentiate = 0.55 * costim * checkpoint * suppression;
            let rhs = |state: Cycle| {
                let [target, ag, dc, node, naive, primed, blood, tissue, eff, _, _] = state;
                // Killing supplies new antigen and depletes the same finite
                // target. Do not subtract this proxy from host tumour mass.
                let kill = 0.29 * access * checkpoint * hill(eff, 0.10) * target;
                let mature = maturation * hill(ag, 0.03) * (1. - dc);
                let transit = migrate * dc;
                let presented = hill(node, 0.12);
                let prime = priming * naive * presented;
                let births = 0.58 * checkpoint * presented * primed / (1. + primed);
                let exit = 0.22 * primed;
                let home = 0.38 * access * blood;
                let recirculate = 0.06 * tissue;
                let activate = differentiate * tissue;
                let losses = 0.09 * primed + 0.12 * blood + 0.09 * tissue + 0.14 * eff;
                [
                    -kill,
                    0.10 * target + kill + antigen - 0.70 * ag,
                    mature - transit - 0.20 * dc,
                    transit - 0.38 * node,
                    -prime,
                    prime + births - exit - 0.09 * primed,
                    exit + recirculate - home - 0.12 * blood,
                    home - recirculate - activate - 0.09 * tissue,
                    activate - 0.14 * eff,
                    births,
                    losses,
                ]
            };
            while t < until {
                let (stop, step) = if t < 2. {
                    (2., 0.125)
                } else if t < 7. {
                    (7., 0.25)
                } else if t < 14. {
                    (14., 0.5)
                } else {
                    (until, 1.)
                };
                let next = (t + step / f64::from(refine)).min(stop).min(until);
                let h = next - t;
                let add = |k: Cycle, dt: f64| std::array::from_fn(|i| y[i] + dt * k[i]);
                let a = rhs(y);
                let b = rhs(add(a, h * 0.5));
                let c = rhs(add(b, h * 0.5));
                let d = rhs(add(c, h));
                for i in 0..y.len() {
                    y[i] += h / 6. * (a[i] + 2. * (b[i] + c[i]) + d[i]);
                }
                debug_assert!(y.iter().all(|v| v.is_finite() && *v >= 0.));
                t = next;
            }
        }
        NodeReport {
            elapsed_days: t,
            viable_target: y[0], soluble_antigen: y[1],
            mature_tumour_dc: y[2], migratory_node_dc: y[3],
            naive_cd8: y[4], primed_node_cd8: y[5], blood_cd8: y[6],
            infiltrating_cd8: y[7], effector_cd8: y[8],
            clonal_births: y[9], cd8_losses: y[10],
            cd8_balance_error: (y[4..9].iter().sum::<f64>() + y[10] - y[9] - 1.).abs(),
            target_killed: initial - y[0],
            pd1_relief_01: if t > self.blockade_start_day { self.pd1_blockade_01 } else { 0. },
            scope: "Illustrative normalized challenge from initial or host target and sampled lymph flow. Explicit checkpoint relief, no drug PK. No clinical outcome prediction.",
        }
    }
}

// The gel buffers small increments before excess freely mobile fluid
// accumulates. Match pressure on both sides of the zero-pressure knee.
fn peripheral_pressure(dv: f64, rest: f64, low: f64, high: f64) -> f64 {
    let knee = -rest * low;
    rest + dv.min(knee) / low + (dv - knee).max(0.) / high
}

// Both ducts use this same bounded capacity in the water/protein ledger.
// 6x and 3 mmHg are the existing model assumptions, not measured limits.
fn drainage(pi: f64, rest: f64, downstream: f64, baseline: f64, obstruction: f64) -> f64 {
    let drive = (1. + (pi - rest - 0.15 * downstream) / 3.).max(0.);
    (1. - obstruction) * (baseline * 6.) * drive / (5. + drive)
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LymphaticsInput {
    /// Optional slow DC / CD8 challenge, independent of the cargo clock.
    #[serde(default)]
    pub tdln: Option<TdlnInput>,
    /// Measured initial excess in the peripheral interstitium, included
    /// in the initial water and protein inventories, not a hidden inflow.
    #[serde(default)]
    pub initial_peripheral_excess_ml: f64,
    #[serde(default)]
    pub enabled: bool,
    /// Duration of microvascular/lymphatic integration window in minutes (0..=4320).
    #[serde(default = "default_elapsed_min")]
    pub elapsed_min: f64,
    /// Systemic venous pressure offset ΔPven (mmHg, -5..=25; e.g., right-heart congestion).
    #[serde(default)]
    pub delta_pven_mmhg: f64,
    /// Relative portal vascular resistance multiplier Rportal/R0 (0.25..=6.0; >1.0 in cirrhosis).
    #[serde(default = "default_one")]
    pub portal_resistance_mult: f64,
    /// Relative portal flow override multiplier Qportal/Q0 (0.25..=4.0; defaults to live host portal flow).
    #[serde(default)]
    pub portal_flow_override_mult: Option<f64>,
    /// Peripheral lymphatic obstruction fraction [0..=1.0] (1.0 = complete thoracic/collector block).
    #[serde(default)]
    pub peripheral_obstruction: f64,
    /// Splanchnic / peritoneal lymphatic obstruction fraction [0..=1.0].
    #[serde(default)]
    pub splanchnic_obstruction: f64,
    /// Splanchnic peritoneal spill conductance multiplier [0..=3.0] (0.0 disables ascites spill for L2).
    #[serde(default = "default_one")]
    pub spill_conductance_scale: f64,
    /// Disable all microvascular filtration & return (for L1 zero-exchange control).
    #[serde(default)]
    pub disable_exchange: bool,
    /// Absorbed dietary long-chain fat load entering enterocytes (g, 0..=200).
    #[serde(default)]
    pub dietary_long_chain_fat_g: f64,
    /// Declared subcutaneous biologic depot dose (mg, 0..=1000).
    #[serde(default)]
    pub sc_biologic_dose_mg: f64,
    /// Declared intravenous biologic bolus dose (mg, 0..=1000; zero SC delay despite obstruction!).
    #[serde(default)]
    pub iv_biologic_dose_mg: f64,
    /// Afferent tumour lymphatic shedding drive (model cell equivalents/min, 0..=10.0).
    #[serde(default)]
    pub afferent_tumour_shedding: f64,
    /// Tumour antigen delivery drive (model units/min, 0..=10.0).
    #[serde(default)]
    pub tumour_antigen_drive: f64,
    /// Afferent lymphatic flow multiplier [0..=2.0] (0.0 blocks afferent nodal inflow for L4 control).
    #[serde(default = "default_one")]
    pub afferent_flow_scale: f64,
    /// Local intratumoural co-stimulation factor [0..=1.0] (0.0 prevents effector differentiation for L4).
    #[serde(default = "default_one")]
    pub local_costimulation: f64,
    /// Optional explicit standalone synthetic sentinel-node challenge override (default false;
    /// when false, unsupported/absent primary basins including CNS report 0 viable load & priming!).
    #[serde(default)]
    pub allow_standalone_sentinel_challenge: bool,
}

impl Default for LymphaticsInput {
    fn default() -> Self {
        Self {
            tdln: None,
            initial_peripheral_excess_ml: 0.,
            enabled: false,
            elapsed_min: 1440.0,
            delta_pven_mmhg: 0.0,
            portal_resistance_mult: 1.0,
            portal_flow_override_mult: None,
            peripheral_obstruction: 0.0,
            splanchnic_obstruction: 0.0,
            spill_conductance_scale: 1.0,
            disable_exchange: false,
            dietary_long_chain_fat_g: 0.0,
            sc_biologic_dose_mg: 0.0,
            iv_biologic_dose_mg: 0.0,
            afferent_tumour_shedding: 0.0,
            tumour_antigen_drive: 0.0,
            afferent_flow_scale: 1.0,
            local_costimulation: 1.0,
            allow_standalone_sentinel_challenge: false,
        }
    }
}

impl LymphaticsInput {
    pub fn is_engaged(&self) -> bool {
        self.enabled
            || self.tdln.is_some()
            || self.initial_peripheral_excess_ml > 0.
            || self.delta_pven_mmhg != 0.0
            || (self.portal_resistance_mult - 1.0).abs() > 0.0
            || self.portal_flow_override_mult.is_some()
            || self.peripheral_obstruction > 0.0
            || self.splanchnic_obstruction > 0.0
            || self.dietary_long_chain_fat_g > 0.0
            || self.sc_biologic_dose_mg > 0.0
            || self.iv_biologic_dose_mg > 0.0
            || self.afferent_tumour_shedding > 0.0
            || self.tumour_antigen_drive > 0.0
    }

    pub fn validate(&self) -> Result<(), String> {
        let check = |v: f64, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(lo..=hi).contains(&v) {
                return Err(format!("lymphatics.{name} must be finite and within {lo}..={hi}"));
            }
            Ok(())
        };
        check(self.initial_peripheral_excess_ml, 0., 12_000., "initial_peripheral_excess_ml")?;
        if let Some(q) = self.tdln {
            check(q.elapsed_days, 0., 365., "tdln.elapsed_days")?;
            check(q.blockade_start_day, 0., 365., "tdln.blockade_start_day")?;
            if let Some(t) = q.initial_target_01 {
                check(t, 0., 1., "tdln.initial_target_01")?;
            }
            check(q.pd1_blockade_01, 0., 1., "tdln.pd1_blockade_01")?;
            check(q.mdsc_01, 0., 1., "tdln.mdsc_01")?;
            check(q.treg_01, 0., 1., "tdln.treg_01")?;
            check(q.hypoxia_01, 0., 1., "tdln.hypoxia_01")?;
        }
        check(self.elapsed_min, 0.0, 4320.0, "elapsed_min")?;
        check(self.delta_pven_mmhg, -5.0, 25.0, "delta_pven_mmhg")?;
        check(self.portal_resistance_mult, 0.25, 6.0, "portal_resistance_mult")?;
        if let Some(q) = self.portal_flow_override_mult {
            check(q, 0.25, 4.0, "portal_flow_override_mult")?;
        }
        check(self.peripheral_obstruction, 0.0, 1.0, "peripheral_obstruction")?;
        check(self.splanchnic_obstruction, 0.0, 1.0, "splanchnic_obstruction")?;
        check(self.spill_conductance_scale, 0.0, 3.0, "spill_conductance_scale")?;
        check(self.dietary_long_chain_fat_g, 0.0, 200.0, "dietary_long_chain_fat_g")?;
        check(self.sc_biologic_dose_mg, 0.0, 1000.0, "sc_biologic_dose_mg")?;
        check(self.iv_biologic_dose_mg, 0.0, 1000.0, "iv_biologic_dose_mg")?;
        check(self.afferent_tumour_shedding, 0.0, 10.0, "afferent_tumour_shedding")?;
        check(self.tumour_antigen_drive, 0.0, 10.0, "tumour_antigen_drive")?;
        check(self.afferent_flow_scale, 0.0, 2.0, "afferent_flow_scale")?;
        check(self.local_costimulation, 0.0, 1.0, "local_costimulation")?;
        Ok(())
    }
}

#[derive(Debug, Clone, Copy)]
pub struct LymphaticsContext {
    pub is_male: bool,
    pub hct_fraction: f64,
    pub albumin_g_dl: f64,
    pub portal_flow_ml_min: f64,
    pub liver_fibrosis_scar: f64,
    pub lvef_pct: f64,
    pub primary_cancer_organ: Option<&'static str>,
    pub cancer_burden: f64,
}

#[derive(Debug, Clone)]
pub struct LymphaticsOutput {
    pub active: bool,
    pub jv_total_ml_min: f64,
    pub lymph_return_total_ml_min: f64,
    pub peripheral_oedema_ml: f64,
    pub ascites_volume_ml: f64,
    pub final_albumin_g_dl: f64,
    pub lipid_delivered_g: f64,
    pub sc_biologic_delivered_mg: f64,
    pub iv_biologic_delivered_mg: f64,
    pub sentinel_node_viable_load: f64,
    pub primed_cd8_effectors: f64,
    pub water_balance_residual_ml: f64,
    pub protein_balance_residual_g: f64,
    pub json: Value,
}

pub fn evaluate_lymphatics(
    input: &LymphaticsInput,
    ctx: LymphaticsContext,
) -> LymphaticsOutput {
    evaluate_with_delivery(input, ctx, |_, _| {})
}

/// Observe the existing dietary ledger without repartitioning the meal.
/// The portal balance is available at zero, duct increments at step end.
pub(crate) fn evaluate_with_delivery(
    input: &LymphaticsInput,
    ctx: LymphaticsContext,
    mut deliver: impl FnMut(u64, f64),
) -> LymphaticsOutput {
    let engaged = input.is_engaged();
    let j0_total = REST_LYMPH_ML_DAY / 1440.;
    let alb_init = ctx.albumin_g_dl.clamp(1.2, 6.0);

    if !engaged {
        let json = json!({
            "active": false,
            "parameter_set": "mechanism_test_v1",
            "jv_total_ml_min": round4(j0_total),
            "lymph_return_total_ml_min": round4(j0_total),
            "peripheral_oedema_ml": 0.0,
            "ascites_volume_ml": 0.0,
            "final_albumin_g_dl": round3(alb_init),
            "water_balance_residual_ml": 0.0,
            "protein_balance_residual_g": 0.0,
            "pmids": LYMPHATICS_PMIDS,
            "role": "illustrative_mechanistic_lymphatics_model",
            "scope": "Disabled/default baseline readout. Enable `lymphatics.enabled = true` to run revised Starling filtration, ascites/oedema, cargo, and sentinel lymph-node dynamics."
        });
        return LymphaticsOutput {
            active: false,
            jv_total_ml_min: j0_total,
            lymph_return_total_ml_min: j0_total,
            peripheral_oedema_ml: 0.0,
            ascites_volume_ml: 0.0,
            final_albumin_g_dl: alb_init,
            lipid_delivered_g: 0.0,
            sc_biologic_delivered_mg: 0.0,
            iv_biologic_delivered_mg: 0.0,
            sentinel_node_viable_load: 0.0,
            primed_cd8_effectors: 0.0,
            water_balance_residual_ml: 0.0,
            protein_balance_residual_g: 0.0,
            json,
        };
    }

    // Spec Section 3 inherited baseline equilibrium constants (Cp0 = 7.0 = 4.3 host albumin + 2.7 non-albumin)
    let cp0 = 7.0_f64;
    let alb0 = 4.3_f64;
    let other_protein_g_dl = 2.7_f64;
    let sigma = 0.90_f64;
    let r0 = ISF_PLASMA_PROTEIN_RATIO;
    let pi0 = -2.0_f64; // mmHg
    let vi0_total = 12000.0_f64; // mL
    let kf_total = 2.562_f64; // mL/min/mmHg (Gamble 1993 extrapolation note disclosed in spec)
    let c_lo_total = 700.0_f64;
    let c_hi_total = 7000.0_f64;

    // Partition extensively: 75% peripheral, 25% splanchnic
    let f_per = 0.75_f64;
    let f_spl = 0.25_f64;
    let j0_per = j0_total * f_per;
    let j0_spl = j0_total * f_spl;
    let kf_per = if input.disable_exchange { 0.0 } else { kf_total * f_per };
    let kf_spl = if input.disable_exchange { 0.0 } else { kf_total * f_spl };
    let vi0_per = vi0_total * f_per;
    let vi0_spl = vi0_total * f_spl;
    let c_lo_per = c_lo_total * f_per;
    let c_hi_per = c_hi_total * f_per;
    let c_lo_spl = c_lo_total * f_spl;
    // Hepatic/splanchnic Glisson-capsule compliance is stiffer than loose limb subcutis,
    // enabling portal-hypertension interstitial pressure rise & peritoneal spill into ascites.
    let c_hi_spl = 320.0_f64;

    let ps_total = j0_total * (1.0 - sigma) / (-((1.0 - (1.0 - sigma) / r0) / sigma).ln());
    let ps_per = ps_total * f_per;
    let ps_spl = ps_total * f_spl;
    let pc0 = pi0 + sigma * (oncotic_mmhg(cp0) - oncotic_mmhg(r0 * cp0)) + j0_total / kf_total;

    // Reference plasma volume (mL)
    let vb_ml = if ctx.is_male { 5200.0 } else { 4300.0 };
    let mut vp = vb_ml * (1.0 - ctx.hct_fraction.clamp(0.15, 0.65));
    let mut vi_per = vi0_per + input.initial_peripheral_excess_ml;
    let mut vi_spl = vi0_spl;
    let mut v_ascites = 0.0_f64;

    // Protein mass inventories (g): albumin initialized from live host albumin, non-albumin constant 2.7 g/dL
    let mut m_alb_p = vp * alb_init / 100.0;
    let mut m_oth_p = vp * other_protein_g_dl / 100.0;
    let c_i0_alb = r0 * alb0;
    let c_i0_oth = r0 * other_protein_g_dl;
    let mut m_alb_per = vi_per * c_i0_alb / 100.0;
    let mut m_oth_per = vi_per * c_i0_oth / 100.0;
    let mut m_alb_spl = vi_spl * c_i0_alb / 100.0;
    let mut m_oth_spl = vi_spl * c_i0_oth / 100.0;
    let mut m_alb_asc = 0.0_f64;
    let mut m_oth_asc = 0.0_f64;

    let init_water = vp + vi_per + vi_spl + v_ascites;
    let init_protein =
        m_alb_p + m_oth_p + m_alb_per + m_oth_per + m_alb_spl + m_oth_spl + m_alb_asc + m_oth_asc;

    // Portal pressure contribution: proportional to Qportal * Rportal - Q0 * R0 (Spec L2 invariance!)
    let q0_portal = 1050.0_f64; // exact match to healthy ClosedLoopClinicalState::portal_flow_ml_min
    let r0_portal = 0.008_f64; // mmHg*min/mL (illustrative baseline -> Q0*R0 = 8.4 mmHg)
    let q_portal = match input.portal_flow_override_mult {
        Some(m) => q0_portal * m,
        None => ctx.portal_flow_ml_min.max(200.0),
    };
    let r_portal = r0_portal * input.portal_resistance_mult * (1.0 + 1.40 * ctx.liver_fibrosis_scar);
    let dp_portal = (q_portal * r_portal - q0_portal * r0_portal).max(0.0);

    // Venous congestion: explicit input + mild heart failure coupling when LVEF < 50%
    let hf_dpven = ((50.0 - ctx.lvef_pct).max(0.0) / 30.0) * 6.0;
    let dp_ven = input.delta_pven_mmhg + hf_dpven;

    let pc_per = pc0 + 0.80 * dp_ven;
    let pc_spl = pc0 + 0.80 * dp_ven + 0.75 * dp_portal;

    // Cargo & sentinel lymph-node inventories
    let f_lymph_lipid = 0.80_f64;
    let mut lipid_ent = input.dietary_long_chain_fat_g * f_lymph_lipid;
    let mut lipid_lac = 0.0_f64;
    let mut lipid_delivered = 0.0_f64;
    let lipid_portal_balance = input.dietary_long_chain_fat_g * (1.0 - f_lymph_lipid);
    deliver(0, lipid_portal_balance);

    let mut sc_depot = input.sc_biologic_dose_mg;
    let mut sc_lymph = 0.0_f64;
    let mut sc_delivered = 0.0_f64;
    let mut sc_catab_loss = 0.0_f64;
    let iv_delivered = input.iv_biologic_dose_mg; // Immediate IV systemic input, exact zero SC delay!

    let mut node_viable = 0.0_f64;
    let mut node_cum_captured = 0.0_f64;
    let mut node_antigen = 0.0_f64;
    let mut node_primed_p = 0.0_f64;
    let mut primed_cd8_effectors = 0.0_f64;

    let total_min = input.elapsed_min;
    let mut last_jv_tot = j0_total;
    let mut last_l_tot = j0_total;
    let mut last_j_per = j0_per;
    let mut last_j_spl = j0_spl;
    let mut last_l_per = j0_per;
    let mut last_l_spl = j0_spl;

    let is_exact_rest = !input.disable_exchange
        && (alb_init - alb0).abs() < 1e-12
        && dp_ven.abs() < 1e-12
        && dp_portal.abs() < 1e-12
        && input.peripheral_obstruction == 0.0
        && input.splanchnic_obstruction == 0.0
        && input.dietary_long_chain_fat_g == 0.0
        && input.sc_biologic_dose_mg == 0.0
        && input.afferent_tumour_shedding == 0.0
        && input.initial_peripheral_excess_ml == 0.
        && (input.tumour_antigen_drive == 0.0 || input.tdln.is_some());

    if total_min > 0.0 && !is_exact_rest {
        let dt_target = 1.0_f64;
        let n_steps = (total_min / dt_target).ceil().max(1.0) as usize;
        let dt = total_min / (n_steps as f64);

        let g_spill = 0.35 * input.spill_conductance_scale; // mL/min/mmHg
        let p_abd0 = 2.0_f64;
        let c_abd = 1200.0_f64; // mL/mmHg
        let p_open = -3.8_f64; // so at rest Pi_spl = -2.0, Pabd = 2.0 -> Pi - Pabd - Popen = -0.2 <= 0 (exact zero rest spill!)

        for step in 0..n_steps {
            let cp = if vp > 1e-6 {
                100.0 * (m_alb_p + m_oth_p) / vp
            } else {
                0.0
            };
            let alb_frac_p = if m_alb_p + m_oth_p > 1e-12 {
                m_alb_p / (m_alb_p + m_oth_p)
            } else {
                0.6
            };

            let dv_per = vi_per - vi0_per;
            let pi_per = peripheral_pressure(dv_per, pi0, c_lo_per, c_hi_per);
            let dv_spl = vi_spl - vi0_spl;
            let pi_spl = pi0 + dv_spl.min(0.0) / c_lo_spl + dv_spl.max(0.0) / c_hi_spl;

            let (j_per, cg_per) =
                solve_revised_starling_j(kf_per, ps_per, sigma, pc_per, pi_per, cp);
            let (j_spl, cg_spl) =
                solve_revised_starling_j(kf_spl, ps_spl, sigma, pc_spl, pi_spl, cp);

            let (l_per, l_spl, spill_o, l_asc) = if input.disable_exchange {
                (0.0, 0.0, 0.0, 0.0)
            } else {
                let l_p = drainage(pi_per, pi0, dp_ven, j0_per, input.peripheral_obstruction);
                let l_s = drainage(pi_spl, pi0, dp_ven, j0_spl, input.splanchnic_obstruction);

                let p_abd = p_abd0 + v_ascites / c_abd;
                let o_sp = g_spill * (pi_spl - p_abd - p_open).max(0.0);
                let l_a = 1.2
                    * hill(v_ascites, 250.0)
                    * (1.0 - input.splanchnic_obstruction)
                    / (1.0 + dp_ven.max(0.0) / 8.0);
                (l_p, l_s, o_sp, l_a)
            };

            // Bound water transfers by available donor volumes so no pool goes negative!
            let max_from_vp = (vp - 500.0).max(0.0);
            let req_from_vp = (j_per + j_spl) * dt;
            let vp_scale = if req_from_vp > max_from_vp && req_from_vp > 0.0 {
                max_from_vp / req_from_vp
            } else {
                1.0
            };
            let dj_per = j_per * dt * vp_scale;
            let dj_spl = j_spl * dt * vp_scale;

            let dl_per = (l_per * dt).min(vi_per);
            let req_spl_out = (l_spl + spill_o) * dt;
            let spl_scale = if req_spl_out > vi_spl && req_spl_out > 0.0 {
                vi_spl / req_spl_out
            } else {
                1.0
            };
            let dl_spl = l_spl * dt * spl_scale;
            let do_spl = spill_o * dt * spl_scale;
            let dl_asc = (l_asc * dt).min(v_ascites);

            // Protein transfers = water flux * donor concentration / 100 (clamped to donor mass!)
            let dm_alb_jper = (dj_per * cg_per * alb_frac_p / 100.0).min(m_alb_p);
            let dm_oth_jper = (dj_per * cg_per * (1.0 - alb_frac_p) / 100.0).min(m_oth_p);
            let dm_alb_jspl = (dj_spl * cg_spl * alb_frac_p / 100.0).min((m_alb_p - dm_alb_jper).max(0.0));
            let dm_oth_jspl = (dj_spl * cg_spl * (1.0 - alb_frac_p) / 100.0).min((m_oth_p - dm_oth_jper).max(0.0));

            let dm_alb_lper = if vi_per > 1e-9 { (dl_per * m_alb_per / vi_per).min(m_alb_per) } else { 0.0 };
            let dm_oth_lper = if vi_per > 1e-9 { (dl_per * m_oth_per / vi_per).min(m_oth_per) } else { 0.0 };

            let dm_alb_lspl = if vi_spl > 1e-9 { (dl_spl * m_alb_spl / vi_spl).min(m_alb_spl) } else { 0.0 };
            let dm_oth_lspl = if vi_spl > 1e-9 { (dl_spl * m_oth_spl / vi_spl).min(m_oth_spl) } else { 0.0 };
            let dm_alb_ospl = if vi_spl > 1e-9 {
                (do_spl * m_alb_spl / vi_spl).min((m_alb_spl - dm_alb_lspl).max(0.0))
            } else {
                0.0
            };
            let dm_oth_ospl = if vi_spl > 1e-9 {
                (do_spl * m_oth_spl / vi_spl).min((m_oth_spl - dm_oth_lspl).max(0.0))
            } else {
                0.0
            };

            let dm_alb_lasc = if v_ascites > 1e-9 { (dl_asc * m_alb_asc / v_ascites).min(m_alb_asc) } else { 0.0 };
            let dm_oth_lasc = if v_ascites > 1e-9 { (dl_asc * m_oth_asc / v_ascites).min(m_oth_asc) } else { 0.0 };

            // Exact transactional water & protein booking (one debit, one credit!)
            vp += dl_per + dl_spl + dl_asc - dj_per - dj_spl;
            vi_per += dj_per - dl_per;
            vi_spl += dj_spl - dl_spl - do_spl;
            v_ascites += do_spl - dl_asc;

            m_alb_p += dm_alb_lper + dm_alb_lspl + dm_alb_lasc - dm_alb_jper - dm_alb_jspl;
            m_oth_p += dm_oth_lper + dm_oth_lspl + dm_oth_lasc - dm_oth_jper - dm_oth_jspl;
            m_alb_per += dm_alb_jper - dm_alb_lper;
            m_oth_per += dm_oth_jper - dm_oth_lper;
            m_alb_spl += dm_alb_jspl - dm_alb_lspl - dm_alb_ospl;
            m_oth_spl += dm_oth_jspl - dm_oth_lspl - dm_oth_ospl;
            m_alb_asc += dm_alb_ospl - dm_alb_lasc;
            m_oth_asc += dm_oth_ospl - dm_oth_lasc;

            // Dietary long-chain lipid transport (E -> lacteal B -> thoracic duct outflow)
            let l_gut = 0.65 * l_spl;
            if lipid_ent > 0.0 || lipid_lac > 0.0 {
                let d_pack = lipid_ent * (-(-0.015 * dt).exp_m1());
                let k_out_lac = l_gut / 35.0; // mL/min / Veff_mL
                let d_out = lipid_lac * (-(-k_out_lac * dt).exp_m1());
                lipid_ent -= d_pack;
                lipid_lac += d_pack - d_out;
                lipid_delivered += d_out;
                if d_out > 0.0 {
                    deliver(((step + 1) as f64 * dt * 60_000_000.0).round() as u64, d_out);
                }
            }

            // SC biologic depot -> local lymph -> systemic (vanishes when local drainage blocked!)
            let l_local = l_per;
            if sc_depot > 0.0 || sc_lymph > 0.0 {
                let k_up = 0.0028 * hill(l_local, 0.80);
                let k_cat = 0.00035;
                let k_tot = k_up + k_cat;
                let lost_depot = sc_depot * (-(-k_tot * dt).exp_m1());
                let to_lymph = if k_tot > 0.0 { lost_depot * (k_up / k_tot) } else { 0.0 };
                let to_cat = lost_depot - to_lymph;
                sc_depot -= lost_depot;
                sc_catab_loss += to_cat;

                let k_sys = l_local / 180.0;
                let k_nloss = 0.00015;
                let k_ltot = k_sys + k_nloss;
                let out_l = sc_lymph * (-(-k_ltot * dt).exp_m1());
                let to_sys = if k_ltot > 0.0 { out_l * (k_sys / k_ltot) } else { 0.0 };
                let to_nloss = out_l - to_sys;
                sc_lymph += to_lymph - out_l;
                sc_delivered += to_sys;
                sc_catab_loss += to_nloss;
            }

            // Sentinel lymph-node tumour seeding & two-stage CD8+ priming (Prokhnevska 2023)
            // Strictly gated on a supported non-CNS primary basin (unless standalone synthetic challenge is explicitly requested).
            let sentinel_supported = matches!(
                ctx.primary_cancer_organ,
                Some(org) if org != "brain"
            ) || input.allow_standalone_sentinel_challenge;
            if sentinel_supported {
                let l_aff = l_per * input.afferent_flow_scale;
                let flow_gate = hill(l_aff, 0.50);
                let q_shed = input.afferent_tumour_shedding;
                let arrive = 0.65 * q_shed * flow_gate;
                let d_node = (arrive - 0.0012 * node_viable) * dt;
                node_viable = (node_viable + d_node).max(0.0);
                node_cum_captured += arrive * dt;

                // Only one priming model may feed the host.
                let ag_in = if input.tdln.is_none() { input.tumour_antigen_drive * flow_gate } else { 0. };
                node_antigen = (node_antigen + (ag_in - 0.004 * node_antigen) * dt).max(0.0);
                let d_prime = (0.015 * hill(node_antigen, 1.5) * (10.0 - node_primed_p).max(0.0)
                    - 0.005 * node_primed_p)
                    * dt;
                node_primed_p = (node_primed_p + d_prime).clamp(0.0, 10.0);
                let d_eff =
                    (0.004 * node_primed_p * input.local_costimulation - 0.002 * primed_cd8_effectors) * dt;
                primed_cd8_effectors = (primed_cd8_effectors + d_eff).max(0.0);
            }

            last_j_per = j_per;
            last_j_spl = j_spl;
            last_l_per = l_per;
            last_l_spl = l_spl;
            last_jv_tot = j_per + j_spl;
            last_l_tot = l_per + l_spl + l_asc;
        }
    }

    let final_water = vp + vi_per + vi_spl + v_ascites;
    let final_protein =
        m_alb_p + m_oth_p + m_alb_per + m_oth_per + m_alb_spl + m_oth_spl + m_alb_asc + m_oth_asc;
    let water_balance_residual_ml = (final_water - init_water).abs();
    let protein_balance_residual_g = (final_protein - init_protein).abs();
    let final_albumin_g_dl = if vp > 1e-6 { 100.0 * m_alb_p / vp } else { 0.0 };
    let peripheral_oedema_ml = (vi_per - vi0_per).max(0.0);
    let lipid_residual_g =
        (lipid_ent + lipid_lac + lipid_delivered + lipid_portal_balance - input.dietary_long_chain_fat_g)
            .abs();
    let sc_residual_mg =
        (sc_depot + sc_lymph + sc_delivered + sc_catab_loss - input.sc_biologic_dose_mg).abs();

    let sentinel_basin = match ctx.primary_cancer_organ {
        Some("breast") => "axillary_sentinel_nodes",
        Some("lungs") => "hilar_mediastinal_nodes",
        Some("colon") | Some("gut") => "mesenteric_nodes",
        Some("skin") => "regional_draining_basin",
        Some("prostate") => "pelvic_iliac_nodes",
        Some("brain") => "unavailable_cns_no_classic_sentinel_node",
        Some(_) => "regional_draining_nodes",
        None => "no_active_primary_tumour",
    };

    // Endpoint flows use the same constitutive laws as the ledger. Split
    // peripheral outflow 3:1 between the two duct routes (illustrative).
    // This partitions one return and never adds a second plasma inflow.
    let pi_per = peripheral_pressure(vi_per - vi0_per, pi0, c_lo_per, c_hi_per);
    let dv = vi_spl - vi0_spl;
    let pi_spl = pi0 + dv.min(0.) / c_lo_spl + dv.max(0.) / c_hi_spl;
    if input.disable_exchange {
        last_l_per = 0.;
        last_l_spl = 0.;
        last_l_tot = 0.;
        last_j_per = 0.;
        last_j_spl = 0.;
        last_jv_tot = 0.;
    } else if !is_exact_rest {
        last_l_per = drainage(pi_per, pi0, dp_ven, j0_per, input.peripheral_obstruction);
        last_l_spl = drainage(pi_spl, pi0, dp_ven, j0_spl, input.splanchnic_obstruction);
        let ascites = 1.2 * hill(v_ascites, 250.) * (1. - input.splanchnic_obstruction)
            / (1. + dp_ven.max(0.) / 8.);
        last_l_tot = last_l_per + last_l_spl + ascites;
        if total_min == 0. {
            let cp = alb_init + other_protein_g_dl;
            last_j_per = solve_revised_starling_j(kf_per, ps_per, sigma, pc_per, pi_per, cp).0;
            last_j_spl = solve_revised_starling_j(kf_spl, ps_spl, sigma, pc_spl, pi_spl, cp).0;
            last_jv_tot = last_j_per + last_j_spl;
        }
    }
    let right = 0.25 * last_l_per;
    let node = input.tdln.map(|q| {
        let supported = input.allow_standalone_sentinel_challenge
            || matches!(ctx.primary_cancer_organ, Some(org) if org != "brain" && org != "bone_marrow");
        let target = q.initial_target_01.unwrap_or(ctx.cancer_burden.clamp(0., 1.));
        let source = 0.1 * hill(input.tumour_antigen_drive, 1.);
        let flow = input.afferent_flow_scale * last_l_per;
        let state = if supported {
            q.solve(target, source, flow, input.local_costimulation, 1)
        } else {
            q.solve(0., 0., 0., 0., 1)
        };
        // Preserve the existing ten-unit host normalization and the hard
        // local co-stimulation gate. The systemic clone solver owns growth.
        node_primed_p = 10. * hill(state.primed_node_cd8, 0.25);
        primed_cd8_effectors = 10. * hill(state.effector_cd8, 0.25);
        state
    });

    let mut json = json!({
        "active": true,
        "parameter_set": "mechanism_test_v1",
        "elapsed_min": round3(total_min),
        "baseline_algebra": {
            "ps_total_ml_min": round4(ps_total),
            "pc0_mmhg": round4(pc0),
            "j0_total_ml_min": round4(j0_total),
        },
        "starling_filtration": {
            "jv_total_ml_min": round4(last_jv_tot),
            "jv_peripheral_ml_min": round4(last_j_per),
            "jv_splanchnic_ml_min": round4(last_j_spl),
            "lymph_return_total_ml_min": round4(last_l_tot),
            "lymph_return_peripheral_ml_min": round4(last_l_per),
            "lymph_return_splanchnic_ml_min": round4(last_l_spl),
            "pc_peripheral_mmhg": round3(pc_per),
            "pc_splanchnic_mmhg": round3(pc_spl),
            "portal_pressure_delta_mmhg": round3(dp_portal),
            "peripheral_interstitial_pressure_mmhg": pi_per,
            "thoracic_duct_ml_min": last_l_tot - right,
            "right_lymphatic_duct_ml_min": right,
            "peripheral_return_ceiling_ml_min": if input.disable_exchange {0.} else {6.*j0_per*(1.-input.peripheral_obstruction)},
            "peripheral_free_fluid_ml": (vi_per - vi0_per + pi0*c_lo_per).max(0.),
        },
        "fluid_compartments": {
            "plasma_volume_ml": round3(vp),
            "peripheral_interstitial_ml": round3(vi_per),
            "splanchnic_interstitial_ml": round3(vi_spl),
            "peripheral_oedema_ml": round3(peripheral_oedema_ml),
            "ascites_volume_ml": round3(v_ascites),
            "final_albumin_g_dl": round3(final_albumin_g_dl),
            "water_balance_residual_ml": water_balance_residual_ml,
            "protein_balance_residual_g": protein_balance_residual_g,
        },
        "cargo_transport": {
            "lipid_enterocyte_g": round4(lipid_ent),
            "lipid_lacteal_g": round4(lipid_lac),
            "lipid_delivered_g": round4(lipid_delivered),
            "lipid_portal_balance_g": round4(lipid_portal_balance),
            "lipid_residual_g": lipid_residual_g,
            "sc_biologic_depot_mg": round4(sc_depot),
            "sc_biologic_lymph_mg": round4(sc_lymph),
            "sc_biologic_delivered_mg": round4(sc_delivered),
            "sc_biologic_presystemic_loss_mg": round4(sc_catab_loss),
            "sc_biologic_residual_mg": sc_residual_mg,
            "iv_biologic_delivered_mg": round4(iv_delivered),
        },
        "sentinel_lymph_node": {
            "basin": sentinel_basin,
            "coupled_cancer_burden": round4(ctx.cancer_burden),
            "viable_nodal_load": round4(node_viable),
            "cumulative_captured_load": round4(node_cum_captured),
            "nodal_antigen_pool": round4(node_antigen),
            "primed_cd8_precursors": round4(node_primed_p),
            "differentiated_cd8_effectors": round4(primed_cd8_effectors),
        },
        "pmids": LYMPHATICS_PMIDS,
        "role": "illustrative_mechanistic_lymphatics_model",
        "scope": "Revised Starling subglycocalyx filtration, two-bed water/protein-conserving oedema/ascites dynamics, dietary lipid/SC biologic lymphatic cargo, and two-stage sentinel lymph-node CD8+ priming. Steady revised Starling omits transient post-haemorrhage resorption; illustrative mechanistic outputs."
    });

    if let Some(state) = node {
        let sentinel = &mut json["sentinel_lymph_node"];
        // The old antigen field describes a different pool and unit.
        sentinel.as_object_mut().unwrap().remove("nodal_antigen_pool");
        sentinel["tdln"] = serde_json::to_value(state).expect("finite lymph-node trajectory");
    }

    LymphaticsOutput {
        active: true,
        jv_total_ml_min: last_jv_tot,
        lymph_return_total_ml_min: last_l_tot,
        peripheral_oedema_ml,
        ascites_volume_ml: v_ascites,
        final_albumin_g_dl,
        lipid_delivered_g: lipid_delivered,
        sc_biologic_delivered_mg: sc_delivered,
        iv_biologic_delivered_mg: iv_delivered,
        sentinel_node_viable_load: node_viable,
        primed_cd8_effectors,
        water_balance_residual_ml,
        protein_balance_residual_g,
        json,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base_ctx(is_male: bool) -> LymphaticsContext {
        LymphaticsContext {
            is_male,
            hct_fraction: if is_male { 0.44 } else { 0.40 },
            albumin_g_dl: 4.3,
            portal_flow_ml_min: 1050.0,
            liver_fibrosis_scar: 0.0,
            lvef_pct: 62.0,
            primary_cancer_organ: None,
            cancer_burden: 0.0,
        }
    }

    #[test]
    fn tdln_refinement_ledger_and_timing() {
        let mut worst = [0_f64; 2];
        let mut residual = 0_f64;
        for (pd1, treg, mdsc, hypoxia) in [
            (0., 0., 0., 0.), (1., 0., 0., 0.), (1., 1., 0., 0.), (1., 1., 1., 1.)
        ] {
            for elapsed_days in [1., 7., 14., 28., 60., 365.] {
                let q = TdlnInput {
                    elapsed_days, pd1_blockade_01: pd1, treg_01: treg,
                    mdsc_01: mdsc, hypoxia_01: hypoxia, ..Default::default()
                };
                let values = |refine| {
                    let s = q.solve(0.25, 0., 8000. / 1440. * 0.75, 1., refine);
                    assert!(s.cd8_balance_error < 1e-12);
                    [s.viable_target, s.soluble_antigen, s.mature_tumour_dc, s.migratory_node_dc,
                     s.naive_cd8, s.primed_node_cd8, s.blood_cd8, s.infiltrating_cd8,
                     s.effector_cd8, s.clonal_births, s.cd8_losses]
                };
                let fine = values(16);
                for (index, refine) in [1, 2].into_iter().enumerate() {
                    for (v, reference) in values(refine).into_iter().zip(fine) {
                        assert!(v.is_finite() && v >= 0.);
                        worst[index] = worst[index].max((v - reference).abs());
                    }
                }
                residual = residual.max(q.solve(0.25, 0., 8000. / 1440. * 0.75, 1., 1).cd8_balance_error);
            }
        }
        assert!(worst[0] < 1e-4 && worst[1] < worst[0] / 8.);
        eprintln!("TDLN_REFINEMENT max_abs={worst:?} budget={residual:e}");
        let t = std::time::Instant::now();
        for i in 0..1000 {
            let q = TdlnInput { elapsed_days: 60. - (i % 20) as f64 * 0.001,
                               pd1_blockade_01: 0.85, ..Default::default() };
            std::hint::black_box(q.solve(0.25, 0., 4.166, 1., 1));
        }
        eprintln!("TDLN_NATIVE day60_ns={}",t.elapsed().as_nanos()/1000);
    }

    #[test]
    fn pressure_reserve_saturates_and_free_fluid_has_a_continuous_onset() {
        let mut prev = 0.;
        for p in [-2., -1., 0., 2., 5., 20., 200., 2000.] {
            let flow = drainage(p, -2., 0., 4., 0.);
            assert!(flow > prev && flow < 24.);
            assert_eq!(drainage(p, -2., 0., 4., 1.), 0.);
            prev = flow;
        }
        let p = |v| peripheral_pressure(v,-2.,525.,5250.);
        assert_eq!(p(1050.),0.);
        assert!((p(1051.) - p(1050.)) < (p(1050.) - p(1049.)));
    }

    #[test]
    fn spec_starling_math_checks_and_l1_equilibrium() {
        let j0 = 8000.0 / 1440.0;
        let ps = j0 * 0.1_f64 / (-((1.0_f64 - 0.1_f64 / 0.45_f64) / 0.9_f64).ln());
        let pc0 = -2.0 + 0.9 * (oncotic_mmhg(7.0) - oncotic_mmhg(0.45 * 7.0)) + j0 / 2.562;
        assert!((ps - 3.80638).abs() < 1e-4, "PS={ps}");
        assert!((pc0 - 15.59723).abs() < 1e-4, "Pc0={pc0}");

        let (j_low_prot, _) = solve_revised_starling_j(2.562, ps, 0.9, pc0, -2.0, 6.0);
        assert!((j_low_prot - 9.58108).abs() < 1e-3, "J(Cp=6)={j_low_prot}");
        let (j_hi_pc, _) = solve_revised_starling_j(2.562, ps, 0.9, pc0 + 1.0, -2.0, 7.0);
        assert!((j_hi_pc - 6.39900).abs() < 1e-3, "J(Pc+1)={j_hi_pc}");

        // L1: exact 24h equilibrium -> zero excess, exact water/protein conservation
        let eq = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                elapsed_min: 1440.0,
                ..Default::default()
            },
            base_ctx(false),
        );
        assert_eq!(eq.peripheral_oedema_ml, 0.0);
        assert_eq!(eq.ascites_volume_ml, 0.0);
        assert!(eq.water_balance_residual_ml < 1e-9);
        assert!(eq.protein_balance_residual_g < 1e-9);

        // Raised Pven and lowered albumin each independently increase peripheral oedema
        let hi_pv = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                delta_pven_mmhg: 10.0,
                ..Default::default()
            },
            base_ctx(false),
        );
        let lo_alb = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                ..Default::default()
            },
            LymphaticsContext {
                albumin_g_dl: 2.2,
                ..base_ctx(false)
            },
        );
        assert!(hi_pv.peripheral_oedema_ml > 50.0);
        assert!(lo_alb.peripheral_oedema_ml > 100.0);
        assert!(hi_pv.water_balance_residual_ml < 1e-9);
        assert!(lo_alb.protein_balance_residual_g < 1e-9);
    }

    #[test]
    fn l2_portal_invariance_and_zero_spill_ascites_control() {
        let a = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                portal_flow_override_mult: Some(2.0),
                portal_resistance_mult: 0.5,
                ..Default::default()
            },
            base_ctx(true),
        );
        let b = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                portal_flow_override_mult: Some(1.0),
                portal_resistance_mult: 1.0,
                ..Default::default()
            },
            base_ctx(true),
        );
        assert!((a.jv_total_ml_min - b.jv_total_ml_min).abs() < 1e-9);

        // Zero spill conductance -> no ascites even under severe portal resistance
        let no_spill = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                portal_resistance_mult: 4.0,
                spill_conductance_scale: 0.0,
                ..Default::default()
            },
            base_ctx(true),
        );
        let with_spill = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                portal_resistance_mult: 4.0,
                spill_conductance_scale: 1.0,
                ..Default::default()
            },
            base_ctx(true),
        );
        assert_eq!(no_spill.ascites_volume_ml, 0.0);
        assert!(with_spill.ascites_volume_ml > 100.0);
    }

    #[test]
    fn l3_cargo_obstruction_vs_iv_invariance_and_l4_sentinel_node() {
        let open = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                dietary_long_chain_fat_g: 40.0,
                sc_biologic_dose_mg: 100.0,
                iv_biologic_dose_mg: 100.0,
                ..Default::default()
            },
            base_ctx(false),
        );
        let blocked = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                peripheral_obstruction: 1.0,
                splanchnic_obstruction: 1.0,
                dietary_long_chain_fat_g: 40.0,
                sc_biologic_dose_mg: 100.0,
                iv_biologic_dose_mg: 100.0,
                ..Default::default()
            },
            base_ctx(false),
        );
        assert!(open.lipid_delivered_g > 20.0 && blocked.lipid_delivered_g == 0.0);
        assert!(open.sc_biologic_delivered_mg > 20.0 && blocked.sc_biologic_delivered_mg == 0.0);
        assert_eq!(open.iv_biologic_delivered_mg, blocked.iv_biologic_delivered_mg);

        // L4: shut off afferent flow -> zero node occupancy & zero priming; antigen-only -> priming with 0 viable load
        let no_aff = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                afferent_tumour_shedding: 2.0,
                tumour_antigen_drive: 2.0,
                afferent_flow_scale: 0.0,
                ..Default::default()
            },
            base_ctx(false),
        );
        assert_eq!(no_aff.sentinel_node_viable_load, 0.0);
        assert_eq!(no_aff.primed_cd8_effectors, 0.0);

        let mut luad_ctx = base_ctx(false);
        luad_ctx.primary_cancer_organ = Some("lungs");
        let ag_only = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                afferent_tumour_shedding: 0.0,
                tumour_antigen_drive: 3.0,
                ..Default::default()
            },
            luad_ctx,
        );
        assert_eq!(ag_only.sentinel_node_viable_load, 0.0);
        assert!(ag_only.primed_cd8_effectors > 0.5);

        // Unsupported basins (no primary or CNS/brain) must NOT fabricate sentinel colonies!
        let no_primary = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                afferent_tumour_shedding: 2.0,
                tumour_antigen_drive: 3.0,
                ..Default::default()
            },
            base_ctx(false),
        );
        assert_eq!(no_primary.sentinel_node_viable_load, 0.0);
        assert_eq!(no_primary.primed_cd8_effectors, 0.0);

        let no_costim = evaluate_lymphatics(
            &LymphaticsInput {
                enabled: true,
                tumour_antigen_drive: 3.0,
                local_costimulation: 0.0,
                ..Default::default()
            },
            luad_ctx,
        );
        assert_eq!(no_costim.primed_cd8_effectors, 0.0);
    }
}

// Only long-chain substrate uses lymph. Both donor amounts are pre-step grams.
#[derive(Default, Clone, Copy, serde::Serialize)]
pub(crate) struct DietaryTransit {
    pub enterocyte_g: f64,
    pub thoracic_duct_g: f64,
    #[serde(skip)]
    carry: [f64; 2],
}
impl DietaryTransit {
    pub(crate) fn advance(&mut self, lcfa_g: f64, dt: f64, obstruction: f64) -> f64 {
        let packaged = self.enterocyte_g * -(-0.015 * dt).exp_m1();
        let released = self.thoracic_duct_g * -(-0.025 * (1. - obstruction) * dt).exp_m1();
        use crate::conservation_bus::credited;
        (self.enterocyte_g, self.carry[0]) =
            credited(self.enterocyte_g, lcfa_g - packaged, self.carry[0]);
        (self.thoracic_duct_g, self.carry[1]) =
            credited(self.thoracic_duct_g, packaged - released, self.carry[1]);
        released
    }
}
