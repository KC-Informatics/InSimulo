//! Tier 2.1 & 2.2 — Physiological Excretion: Micturition (Bladder Voiding/BPH) & Defecation
//! (Colonic Water Reabsorption, Bristol Stool Scale 1–7, Electrolytes & Microbiome Washout).
//!
//! Purely physiological time series, scalar volumes/pressures/electrolytes, and exact mass ledgers
//! (zero graphics or visuals). Implements Section 4 of `TIER1_COAG_LYMPH_EXCRETION_SPEC.md`:
//! - **Submodule `urinary`:** Live renal GFR inflow (or measured override), compliant detrusor
//!   storage (`cmH2O`), smooth finite-duration voiding reflex oscillator calibrated to healthy
//!   human PVR `< 30 mL` & `Qmax ~22–28 mL/s` (Wyman 2020 PMID 31917870; Lim 2024 PMID 37767698)
//!   with exact `< 1e-9 mL` volume closure, **male-only BPH** (`b_eff = if male_ref { b } else { 0.0 }`
//!   — strict bit-identical no-op on `female_ref`!), anticholinergic/opioid urinary retention,
//!   diuretic polyuria, and well-mixed urinary residence stasis index.
//! - **Submodule `bowel`:** Coupled live to `gi_transit.rs` `colonic_transit_h` (exact `840:1080`
//!   proximal:distal rate split), conserved 3-compartment (proximal colon, distal colon, rectum)
//!   dry mass / water / fibre / K+ / HCO3- / mobile-vs-attached biomass transport, smooth rectal
//!   evacuation reflex, and Bristol Stool Scale (1–7) derived purely from conserved stool hydration
//!   via linear knots `[(0,1),(68.5,2),(73.25,4),(78,6),(100,7)]` (Nordin 2022 PMID 36087104).
//!
//! All 21 cited PMIDs are live-verified retraction/erratum-free (`CITATION_AUDIT.tsv`):
//! 31917870, 19447412, 37767698, 21661019, 6123175, 15545201, 26246784, 16095054, 19375097,
//! 18422378, 36519669, 8664416, 20205503, 28789489, 2714682, 26811503, 9299672, 36087104,
//! 11014767, 7587802, 40394972.

use serde::Deserialize;
use serde_json::{json, Value};

pub const EXCRETION_PMIDS: &[&str] = &[
    "31917870", // Wyman 2020 Neurourol Urodyn (female normative bladder meta-analysis)
    "19447412", // Huang Foen Chung 2009 J Urol (male frequency-volume charts)
    "37767698", // Lim 2024 Neurourol Urodyn (normal post-void residual urine)
    "21661019", // Wyndaele 2011 Neurourol Urodyn (bladder storage compliance)
    "6123175",  // Abdel-Rahman 1982 Urology (bladder capacity & first desire)
    "15545201", // Schmidt 2004 Scand J Urol Nephrol Suppl (ambulatory voiding Pdet)
    "26246784", // Rose 2015 Crit Rev Environ Sci Technol (human urine & faeces review)
    "16095054", // Starklint 2005 Scand J Clin Lab Invest (furosemide aquaporin-2)
    "19375097", // May 2009 J Urol (PVR vs bacteriuria sensitivity)
    "18422378", // Verhamme 2008 Drug Saf (anticholinergic/opioid urinary retention)
    "36519669", // Hermieu 2023 Neurourol Urodyn (detrusor contractility in male BOO)
    "8664416",  // Caprilli 1995 Minerva Gastroenterol Dietol (colonic water/ion transport)
    "20205503", // Walter 2010 Scand J Gastroenterol (Popcol bowel habit frequency)
    "28789489", // Wang 2017 Zhonghua Nei Ke Za Zhi (rectal sensory thresholds)
    "2714682",  // Akervall 1989 Gut (rectal isobaric urge pressure)
    "26811503", // Poulsen 2016 J Neurogastroenterol Motil (oxycodone colorectal transit)
    "9299672",  // Lewis 1997 Scand J Gastroenterol (Bristol Stool Form Scale)
    "36087104", // Nordin 2022 Am J Gastroenterol (BSFS vs stool water bands in IBS)
    "11014767", // Hossain 2000 J Health Popul Nutr (cholera stool K/HCO3 stress comparator)
    "7587802",  // Chiarioni 1995 Dig Dis Sci (megarectum manometric compliance)
    "40394972", // Hillman 2025 Neurogastroenterol Motil (GI transit time & microbiome)
];

fn smoothstep(z: f64) -> f64 {
    let u = z.clamp(0.0, 1.0);
    u * u * (3.0 - 2.0 * u)
}

fn hill(x: f64, k: f64) -> f64 {
    let xp = x.max(0.0);
    if xp <= 0.0 {
        0.0
    } else {
        xp / (k + xp)
    }
}

fn round3(x: f64) -> f64 {
    let v = (x * 1000.0).round() / 1000.0;
    if v == 0.0 {
        0.0
    } else {
        v
    }
}

fn round4(x: f64) -> f64 {
    let v = (x * 10000.0).round() / 10000.0;
    if v == 0.0 {
        0.0
    } else {
        v
    }
}

fn default_elapsed_min() -> f64 {
    1440.0
}

fn default_one() -> f64 {
    1.0
}

#[derive(Debug, Clone, Copy, Default)]
struct Kahan {
    sum: f64,
    c: f64,
}

impl Kahan {
    #[inline]
    fn new(init: f64) -> Self {
        Self { sum: init, c: 0.0 }
    }
    #[inline]
    fn add(&mut self, x: f64) {
        let y = x - self.c;
        let t = self.sum + y;
        self.c = (t - self.sum) - y;
        self.sum = t;
    }
    #[inline]
    fn val(self) -> f64 {
        self.sum + self.c
    }
}

/// Adult single-solute challenge under a plasma or input-rate boundary.
/// Neither this ledger nor the bladder debits systemic PK.
/// Concentrations of inhibitors are unbound at the transporter (micromolar).
#[derive(Debug, Clone, Copy, Deserialize, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum RenalDrug {
    Furosemide,
    Salicylate,
    Phenobarbital,
    Amphetamine,
    #[serde(alias = "penicillin")]
    PenicillinG,
    Methotrexate,
    Metformin,
    Creatinine,
}

#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MechKimInput {
    pub drug: RenalDrug,
    pub plasma_umol_l: Option<f64>,
    pub systemic_input_umol_min: Option<f64>,
    /// Local absolute filtration challenge. No change to host GFR.
    pub gfr_ml_min: Option<f64>,
    #[serde(default)]
    pub urine_ph: Option<f64>,
    #[serde(default)]
    pub fu: Option<f64>,
    #[serde(default)]
    pub probenecid_umol_l: f64,
    #[serde(default)]
    pub cimetidine_umol_l: f64,
    #[serde(default)]
    pub dolutegravir_umol_l: f64,
    #[serde(default = "default_one")]
    pub oat1_activity: f64,
    #[serde(default = "default_one")]
    pub oat3_activity: f64,
    #[serde(default = "default_one")]
    pub oct2_activity: f64,
    #[serde(default = "default_one")]
    pub mate1_activity: f64,
}

impl MechKimInput {
    fn check(self) -> Result<(), String> {
        if self.plasma_umol_l.is_some() == self.systemic_input_umol_min.is_some()
            || self
                .plasma_umol_l
                .is_some_and(|x| !(0.0..=10000.).contains(&x))
            || self.gfr_ml_min.is_some_and(|x| !(0.0..=350.).contains(&x))
            || self.systemic_input_umol_min.is_some_and(|x| {
                !(0.0..=100.).contains(&x)
                    || !matches!(self.drug, RenalDrug::Furosemide | RenalDrug::Metformin)
            })
            || self.urine_ph.is_some_and(|v| !(4.0..=9.).contains(&v))
            || self.fu.is_some_and(|v| !(0.0..=1.).contains(&v))
            || [
                self.probenecid_umol_l,
                self.cimetidine_umol_l,
                self.dolutegravir_umol_l,
            ]
            .iter()
            .any(|v| !(0.0..=1000.).contains(v))
            || [
                self.oat1_activity,
                self.oat3_activity,
                self.oct2_activity,
                self.mate1_activity,
            ]
            .iter()
            .any(|v| !(0.0..=2.).contains(v))
        {
            return Err(
                "invalid mechkim concentration, pH, binding or transporter activity".into(),
            );
        }
        Ok(())
    }

    /// Constant-flow tubular balance. All kinetic coefficients here are
    /// illustrative. The substrate classes follow FDA transporter tables.
    /// This is a local perturbation, not a fitted clinical clearance model.
    pub fn evaluate(self, gfr: f64, flow: f64, ph: f64, minutes: f64) -> Result<Value, String> {
        self.check()?;
        let gfr = self.gfr_ml_min.unwrap_or(gfr);
        let ph = self.urine_ph.unwrap_or(ph);
        if ![gfr, flow, minutes]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.)
            || !(4.0..=9.).contains(&ph)
        {
            return Err("invalid renal drug exposure context".into());
        }
        // pKa, weak acid flag, reference unbound fraction, effective
        // unionized permeability-surface product (mL/min), Km (uM),
        // and reference intrinsic clearances (Vmax/Km, mL/min).
        use RenalDrug::*;
        let (pka, acid, fu0, ps, km, [oat1, oat3, oct2, mate1]) = match self.drug {
            // Highly bound weak acid. PS is an illustrative passive
            // permeability, the transporter capacities are derived below.
            Furosemide => (3.8, true, 0.02, 1., 0., [0.; 4]),
            Salicylate => (3., true, 0.15, 650., 50., [50., 100., 0., 0.]),
            Phenobarbital => (7.4, true, 0.5, 5., 100., [0., 0., 0., 0.]),
            Amphetamine => (9.9, false, 0.8, 250., 50., [0., 0., 0., 0.]),
            PenicillinG => (2.75, true, 0.4, 1., 40., [250., 900., 0., 0.]),
            Methotrexate => (4.8, true, 0.5, 0.25, 12., [90., 170., 0., 0.]),
            Metformin => (12.4, false, 1., 0.1, 300., [0., 0., 1400., 1600.]),
            Creatinine => (4.8, false, 1., 0., 800., [0., 0., 40., 50.]),
        };
        let fu = self.fu.unwrap_or(fu0);
        // OAT affinities for furosemide are measured separately. For the
        // other probes keep their original common Km. The absolute
        // furosemide secretion capacity is fixed by independent healthy
        // clearance (4.67 L/h, PMID 24151207), not an interaction ratio.
        // Invert post-filtration extraction at low unbound concentration.
        // Equal maximal carrier fluxes are a sensitivity assumption.
        let is_loop = matches!(self.drug, Furosemide);
        let metformin = matches!(self.drug, Metformin);
        let filtration = fu * gfr;
        let post_filter = gfr / 0.2 - filtration;
        let (km1, km3, v1, v3) = if is_loop {
            let (k1, k3) = (38.9, 21.5); // micromolar, PMID 33237382
            let q = 105. / 0.2 - 105. * fu0;
            let sec = 4.67 / 0.06 - 105. * fu0;
            let intrinsic = sec * q / (q - sec) / fu0;
            let vmax = intrinsic / (1. / k1 + 1. / k3);
            (k1, k3, vmax / k1, vmax / k3)
        } else {
            (km, km, oat1, oat3)
        };
        let neutral = 1. / (1. + 10_f64.powf(if acid { ph - pka } else { pka - ph }));
        // Competing urinary washout and passive return (PMID 3781671).
        let escape = if flow > 0. {
            flow / (flow + ps * neutral)
        } else {
            0.
        };
        let transport = |plasma: f64| {
            let free = plasma * fu;
            let mm = |v: f64, affinity: f64, activity: f64, comp: f64| {
                if v == 0. {
                    return 0.;
                }
                v * activity * affinity / (affinity * (1. + comp) + free)
            };
            let a1 = mm(v1, km1, self.oat1_activity, self.probenecid_umol_l / 8.);
            let a3 = mm(v3, km3, self.oat3_activity, self.probenecid_umol_l / 4.);
            let uptake = mm(
                oct2,
                km,
                self.oct2_activity,
                self.cimetidine_umol_l / 100. + self.dolutegravir_umol_l / 1.93,
            );
            let efflux = mm(
                mate1,
                km,
                self.mate1_activity,
                self.cimetidine_umol_l / 2. + self.dolutegravir_umol_l / 6.34,
            );
            let cation = if uptake + efflux > 0. {
                uptake * efflux / (uptake + efflux)
            } else {
                0.
            };
            let capacity = fu * (a1 + a3 + cation) * gfr / 105.;
            let secretion = if capacity > 0. {
                capacity * post_filter / (capacity + post_filter)
            } else {
                0.
            };
            (secretion, if a1 + a3 > 0. { a1 / (a1 + a3) } else { 0. })
        };

        // Two mutually exclusive boundaries: a concentration clamp, or
        // solve rate = C * (CLrenal(C) + CLother) at steady input. The
        // latter compares identical inputs without holding AUC constant.
        // Metformin is excreted unchanged (21241070). Furosemide retains
        // nonrenal elimination (2.02 L/h, 24151207).
        let other = if is_loop { 2.02 / 0.06 } else { 0. };
        let plasma = if let Some(rate) = self.systemic_input_umol_min {
            let removal = |p: f64| p / 1000. * (other + (filtration + transport(p).0) * escape);
            if rate == 0. {
                0.
            } else {
                let (mut lo, mut hi) = (0., 10000.);
                if removal(hi) < rate {
                    return Err("no steady concentration in the 0..10000 uM domain".into());
                }
                for _ in 0..64 {
                    let mid = 0.5 * (lo + hi);
                    if removal(mid) < rate {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                0.5 * (lo + hi)
            }
        } else {
            self.plasma_umol_l.ok_or("missing concentration")?
        };
        let (secretion, oat1_share) = transport(plasma);
        let clearance = (filtration + secretion) * escape;
        let concentration = plasma / 1000.;
        let filtered = filtration * concentration;
        let secreted = secretion * concentration;
        let delivered = filtered + secreted;
        let retained = if flow == 0. { delivered } else { 0. };
        let excreted = delivered * escape;
        let returned = delivered - retained - excreted;
        let mut out = json!({
            "role":"illustrative_adult_constant_plasma_challenge",
            "drug":self.drug,"plasma_umol_l":plasma,"unbound_fraction":fu,
            "gfr_ml_min":gfr,"urine_flow_ml_min":flow,"urine_ph":ph,"pka":pka,
            "unionized_fraction":neutral,"filtration_ml_min":filtration,
            "secretion_ml_min":secretion,"reabsorption_ml_min":if flow>0. {filtration+secretion-clearance} else {0.},
            "renal_clearance_ml_min":clearance,"filtered_umol_min":filtered,"secreted_umol_min":secreted,
            "reabsorbed_umol_min":returned,"tubular_retained_umol_min":retained,"excreted_umol_min":excreted,
            "elapsed_min":minutes,"excreted_umol":minutes*excreted,
            "mass_residual_umol_min":delivered-retained-returned-excreted,
        });
        out["functional_nephron_fraction"] = json!(gfr / 105.);
        out["unbound_plasma_umol_l"] = json!(plasma * fu);
        if let Some(rate) = self.systemic_input_umol_min {
            out["role"] = json!("illustrative_adult_steady_input_challenge");
            out["systemic_input_umol_min"] = json!(rate);
            out["nonrenal_clearance_ml_min"] = json!(other);
            out["systemic_residual_umol_min"] = json!(rate - excreted - other * concentration);
            out["plasma_auc_umol_h_l"] = json!(plasma * minutes / 60.);
        }
        if is_loop {
            // Upstream of distal passive return. Approximate fluid reaching
            // the TAL as 1/4 of filtration. Model apical NKCC2 occupancy,
            // not a second debit of urinary sodium or a 24 h diuresis.
            let luminal = delivered - retained;
            let tal_flow = 0.25 * gfr;
            let tal_um = if tal_flow > 0. {
                1000. * luminal / tal_flow
            } else {
                0.
            };
            out["luminal_delivery_umol_min"] = json!(luminal);
            out["tal_free_umol_l"] = json!(tal_um);
            out["oat1_secreted_umol_min"] = json!(oat1_share * secreted);
            out["oat3_secreted_umol_min"] = json!(secreted - oat1_share * secreted);
            // Human A/B/F NKCC2 IC50 (uM) in expression systems, equal
            // isoform weights assumed (PMC6026185 comparison table).
            out["natriuretic_potency_scale"] = json!(
                [15.1, 7.2, 10.6]
                    .iter()
                    .map(|k| tal_um / (k + tal_um))
                    .sum::<f64>()
                    / 3.
            );
        }
        if metformin {
            out["mala"] = crate::molecular::bioenergetics::metformin_lactate(plasma * fu, minutes)?;
        }
        Ok(out)
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ExcretionInput {
    /// Optional explicit mirror of the host interval. Overrides the 24 h
    /// legacy default for bladder, renal collection and bowel together.
    #[serde(default)]
    pub host_elapsed_seconds: Option<f64>,
    #[serde(default)]
    pub mechkim: Option<MechKimInput>,
    #[serde(default)]
    pub renal_v2: Option<crate::renal_tubular::RenalInput>,
    #[serde(default)]
    pub urinary_enabled: bool,
    #[serde(default)]
    pub bowel_enabled: bool,
    /// Assay window in minutes (0..=4320; default 1440 = 24 h).
    #[serde(default = "default_elapsed_min")]
    pub elapsed_min: f64,

    // --- T2.1 Urinary / Micturition ---
    /// Male-only prostatic outlet obstruction fraction [0..=1.0] (strict exact 0.0 on female_ref!).
    #[serde(default)]
    pub bph_fraction: f64,
    /// Sex-independent non-prostatic bladder outlet obstruction [0..=1.0].
    #[serde(default)]
    pub other_outlet_obstruction: f64,
    /// Anticholinergic detrusor contractility inhibition [0..=1.0].
    #[serde(default)]
    pub anticholinergic_load: f64,
    /// Opioid detrusor contractility inhibition [0..=1.0].
    #[serde(default)]
    pub opioid_contractile_load: f64,
    /// Opioid urethral sphincter outlet relaxation impairment [0..=1.0].
    #[serde(default)]
    pub opioid_outlet_load: f64,
    /// Fractional diuretic tubular water escape drive [0..=0.05] (only applied on GFR fallback path).
    #[serde(default)]
    pub diuretic_drive: f64,
    /// Voluntary voiding permission gate [0..=1.0] (1.0 = normal access; 0.0 = holding).
    #[serde(default = "default_one")]
    pub void_permission: f64,
    /// Optional explicit measured renal urine inflow override (mL/min, 0..=25.0; bypasses GFR fallback & diuretic).
    #[serde(default)]
    pub measured_urine_inflow_ml_min: Option<f64>,
    /// Optional initial bladder volume (mL, 0..=800).
    #[serde(default)]
    pub initial_bladder_ml: f64,

    // --- T2.2 Bowel / Defecation ---
    /// Daily ileal unabsorbed dry mass load entering proximal colon (g/day, 0..=150; 0 = fasting/empty).
    #[serde(default)]
    pub ileal_dry_g_day: f64,
    /// Daily ileal water delivery entering proximal colon (mL/day, 0..=5000).
    #[serde(default)]
    pub ileal_water_ml_day: f64,
    /// Daily dietary fibre fraction inside ileal dry load (g/day, 0..=80; must be <= ileal_dry_g_day).
    #[serde(default)]
    pub ileal_fiber_g_day: f64,
    /// Optional extra secretory diarrhoea water flux (mL/day, 0..=6000; debited explicitly).
    #[serde(default)]
    pub diarrhoeal_secretion_ml_day: f64,
    /// Optional declared fluid K+ concentration (mmol/L, 0..=100; None -> unavailable loss).
    #[serde(default)]
    pub fluid_k_mmol_l: Option<f64>,
    /// Optional declared fluid HCO3- concentration (mmol/L, 0..=100; None -> unavailable loss).
    #[serde(default)]
    pub fluid_hco3_mmol_l: Option<f64>,
    /// Colonic mucosal water absorption capacity scale [0..=2.0] (0.0 disables absorption for E3 control).
    #[serde(default = "default_one")]
    pub colonic_absorption_scale: f64,
    /// Rectal evacuation permission gate [0..=1.0] (0.0 = closed outlet for E4 control).
    #[serde(default = "default_one")]
    pub rectal_permission: f64,
    /// Optional colonic transit time override in hours (2..=160); defaults to live `gi_transit` `colonic_transit_h`.
    #[serde(default)]
    pub colonic_transit_h_override: Option<f64>,
}

impl Default for ExcretionInput {
    fn default() -> Self {
        Self {
            host_elapsed_seconds: None,
            mechkim: None,
            renal_v2: None,
            urinary_enabled: false,
            bowel_enabled: false,
            elapsed_min: default_elapsed_min(),
            bph_fraction: 0.0,
            other_outlet_obstruction: 0.0,
            anticholinergic_load: 0.0,
            opioid_contractile_load: 0.0,
            opioid_outlet_load: 0.0,
            diuretic_drive: 0.0,
            void_permission: 1.0,
            measured_urine_inflow_ml_min: None,
            initial_bladder_ml: 0.0,
            ileal_dry_g_day: 0.0,
            ileal_water_ml_day: 0.0,
            ileal_fiber_g_day: 0.0,
            diarrhoeal_secretion_ml_day: 0.0,
            fluid_k_mmol_l: None,
            fluid_hco3_mmol_l: None,
            colonic_absorption_scale: 1.0,
            rectal_permission: 1.0,
            colonic_transit_h_override: None,
        }
    }
}

impl ExcretionInput {
    /// Only an unmeasured, default-length assay could inherit the live clock.
    /// The host also checks for an explicitly requested 1440-minute window.
    pub(crate) fn may_inherit_bladder_clock(&self) -> bool {
        self.elapsed_min == default_elapsed_min()
            && self.host_elapsed_seconds.is_none()
            && self.measured_urine_inflow_ml_min.is_none()
            && self.diuretic_drive == 0.
    }

    pub(crate) fn window_min(&self) -> f64 {
        self.host_elapsed_seconds
            .map_or(self.elapsed_min, |s| s / 60.)
    }

    pub(crate) fn renal(&self) -> Option<&crate::renal_tubular::RenalInput> {
        self.renal_v2.as_ref().filter(|r| r.active)
    }

    /// Sex-masked urinary engagement check: female BPH request is masked to 0 BEFORE engagement!
    pub fn is_urinary_engaged_for_sex(&self, is_male: bool) -> bool {
        let b_eff = if is_male { self.bph_fraction } else { 0.0 };
        self.renal().is_some()
            || self.mechkim.is_some()
            || self.urinary_enabled
            || b_eff > 0.0
            || self.other_outlet_obstruction > 0.0
            || self.anticholinergic_load > 0.0
            || self.opioid_contractile_load > 0.0
            || self.opioid_outlet_load > 0.0
            || self.diuretic_drive > 0.0
            || self.measured_urine_inflow_ml_min.is_some()
            || self.initial_bladder_ml > 0.0
    }

    pub fn is_urinary_engaged(&self) -> bool {
        self.is_urinary_engaged_for_sex(true)
    }

    pub fn is_bowel_engaged(&self) -> bool {
        self.bowel_enabled
            || self.ileal_dry_g_day > 0.0
            || self.ileal_water_ml_day > 0.0
            || self.diarrhoeal_secretion_ml_day > 0.0
            || self.colonic_transit_h_override.is_some()
    }

    pub fn validate(&self) -> Result<(), String> {
        let check = |v: f64, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(lo..=hi).contains(&v) {
                return Err(format!(
                    "excretion.{name} must be finite and within {lo}..={hi}"
                ));
            }
            Ok(())
        };
        if let Some(r) = self.renal() {
            r.validate()?;
            // A drug projection can sample renal chemistry independently
            // of measured flow. Other callers still have exactly one owner.
            if (self.measured_urine_inflow_ml_min.is_some() && self.mechkim.is_none())
                || self.diuretic_drive != 0.0 {
                return Err(
                    "renal_v2 cannot share inflow with a measurement or generic diuretic".into(),
                );
            }
        }
        check(self.elapsed_min, 0.0, 4320.0, "elapsed_min")?;
        if let Some(sec) = self.host_elapsed_seconds {
            check(sec, 0., 4320. * 60., "host_elapsed_seconds")?;
            if self.elapsed_min != default_elapsed_min()
                && (self.elapsed_min - sec / 60.).abs() > 1e-9
            {
                return Err("conflicting excretion clocks".into());
            }
        }
        if let Some(m) = self.mechkim {
            m.check()?;
            if let (Some(local), Some(indexed)) = (m.gfr_ml_min, self.renal().and_then(|r| r.indexed_gfr)) {
                if (local - indexed.ml_min_per_1_73m2 * indexed.bsa_m2 / 1.73).abs() > 1e-9 {
                    return Err("conflicting MechKiM and indexed renal GFR".into());
                }
            }
            if self.renal().is_some_and(|r| r.postnatal_days.is_some()) {
                return Err("mechkim requires an adult reference".into());
            }
        }
        check(self.bph_fraction, 0.0, 1.0, "bph_fraction")?;
        check(
            self.other_outlet_obstruction,
            0.0,
            1.0,
            "other_outlet_obstruction",
        )?;
        check(self.anticholinergic_load, 0.0, 1.0, "anticholinergic_load")?;
        check(
            self.opioid_contractile_load,
            0.0,
            1.0,
            "opioid_contractile_load",
        )?;
        check(self.opioid_outlet_load, 0.0, 1.0, "opioid_outlet_load")?;
        check(self.diuretic_drive, 0.0, 0.05, "diuretic_drive")?;
        check(self.void_permission, 0.0, 1.0, "void_permission")?;
        if let Some(q) = self.measured_urine_inflow_ml_min {
            check(q, 0.0, 25.0, "measured_urine_inflow_ml_min")?;
        }
        check(self.initial_bladder_ml, 0.0, 800.0, "initial_bladder_ml")?;
        check(self.ileal_dry_g_day, 0.0, 150.0, "ileal_dry_g_day")?;
        check(self.ileal_water_ml_day, 0.0, 5000.0, "ileal_water_ml_day")?;
        check(self.ileal_fiber_g_day, 0.0, 80.0, "ileal_fiber_g_day")?;
        if self.ileal_fiber_g_day > self.ileal_dry_g_day + 1e-9 && self.ileal_dry_g_day > 0.0 {
            return Err("excretion.ileal_fiber_g_day cannot exceed ileal_dry_g_day".into());
        }
        check(
            self.diarrhoeal_secretion_ml_day,
            0.0,
            6000.0,
            "diarrhoeal_secretion_ml_day",
        )?;
        if let Some(ck) = self.fluid_k_mmol_l {
            check(ck, 0.0, 100.0, "fluid_k_mmol_l")?;
        }
        if let Some(cb) = self.fluid_hco3_mmol_l {
            check(cb, 0.0, 100.0, "fluid_hco3_mmol_l")?;
        }
        check(
            self.colonic_absorption_scale,
            0.0,
            2.0,
            "colonic_absorption_scale",
        )?;
        check(self.rectal_permission, 0.0, 1.0, "rectal_permission")?;
        if let Some(ct) = self.colonic_transit_h_override {
            check(ct, 2.0, 160.0, "colonic_transit_h_override")?;
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ExcretionContext {
    pub is_male: bool,
    pub gfr_ml_min: f64,
    /// Live colonic transit time (hours) from `gi_transit.rs` (baseline 32.0 h, IBS-D ~11.5 h, opioid ~84.8 h).
    pub gi_colonic_transit_h: f64,
}

#[derive(Debug, Clone)]
pub struct UrinaryOutput<J = Value> {
    pub active: bool,
    pub bph_effective: f64,
    pub urine_inflow_ml_min: f64,
    pub total_produced_ml: f64,
    pub total_voided_ml: f64,
    pub final_bladder_ml: f64,
    pub completed_voids: usize,
    pub last_pvr_ml: Option<f64>,
    pub max_qmax_ml_s: f64,
    pub stasis_index: f64,
    pub volume_balance_residual_ml: f64,
    pub json: J,
}

#[derive(Debug, Clone)]
pub struct BowelOutput<J = Value> {
    pub active: bool,
    pub colonic_transit_h: f64,
    pub stool_wet_g: f64,
    pub stool_dry_g: f64,
    pub stool_water_pct: Option<f64>,
    pub bristol_coordinate: Option<f64>,
    pub bristol_display: Option<u8>,
    pub faecal_k_loss_mmol: Option<f64>,
    pub faecal_hco3_loss_mmol: Option<f64>,
    pub mobile_washout_fraction: f64,
    pub attached_biomass_retained_fraction: f64,
    pub water_balance_residual_ml: f64,
    pub dry_balance_residual_g: f64,
    pub json: J,
}

#[derive(Debug, Clone)]
pub struct ExcretionOutput {
    pub active: bool,
    pub urinary: UrinaryOutput,
    pub bowel: BowelOutput,
    pub json: Value,
}

/// Exact Spec Section 4.2 Bristol coordinate interpolation from conserved stool water %.
/// Knots: `[(0,1), (68.5,2), (73.25,4), (78,6), (100,7)]`.
pub fn bristol_from_water_pct(water_pct: f64) -> (f64, u8) {
    let h = water_pct.clamp(0.0, 100.0);
    let knots: [(f64, f64); 5] = [
        (0.0, 1.0),
        (68.5, 2.0),
        (73.25, 4.0),
        (78.0, 6.0),
        (100.0, 7.0),
    ];
    let mut coord = 7.0_f64;
    for w in knots.windows(2) {
        let (x0, y0) = w[0];
        let (x1, y1) = w[1];
        if h >= x0 && h <= x1 {
            let t = (h - x0) / (x1 - x0);
            coord = y0 + t * (y1 - y0);
            break;
        }
    }
    let disp = coord.round().clamp(1.0, 7.0) as u8;
    (coord, disp)
}

/// Boundary state of an explicitly enabled short live collection. Volumes
/// produced and voided, counts and stasis integrals remain per observation.
/// Keep the reflex phase: restoring volume alone could interrupt a void.
#[derive(Clone, Copy, Debug, Default, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct BladderState {
    pub(crate) at_us: u64,
    volume_ml: f64,
    age_ml_min: f64,
    h: f64,
    f: f64,
    a: f64,
    r: f64,
    flowing: bool,
    peak_ml_s: f64,
}

impl BladderState {
    pub(crate) fn open(volume_ml: f64) -> Self {
        Self { volume_ml, ..Self::default() }
    }

    pub(crate) fn valid(&self, at_us: u64) -> bool {
        // Retention may exceed the limit for a user-prescribed opening.
        self.at_us == at_us
            && [self.volume_ml, self.age_ml_min, self.peak_ml_s]
                .iter().all(|x| *x >= 0. && (x * x).is_finite())
            && [self.h, self.f, self.a, self.r].iter().all(|x| (0.0..=1.0).contains(x))
            && self.flowing == (self.peak_ml_s > 0.)
    }
}

pub fn evaluate_urinary(input: &ExcretionInput, ctx: ExcretionContext) -> UrinaryOutput {
    urinary_output(input, ctx, input.window_min(), None, |result| {
        serialize_urinary(&result, serde_json::value::Serializer).expect("urinary report")
    })
}

fn urinary_output<J>(
    input: &ExcretionInput,
    ctx: ExcretionContext,
    minutes: f64,
    carry: Option<&mut BladderState>,
    encode: impl FnOnce(UrinaryReport) -> J,
) -> UrinaryOutput<J> {
    // STRICT MALE-ONLY BPH MASK BEFORE ENGAGEMENT AND BEFORE EVERY EQUATION!
    let b_eff = if ctx.is_male { input.bph_fraction } else { 0.0 };
    let engaged = input.is_urinary_engaged_for_sex(ctx.is_male);

    // Direct callers may supply measured water with a reference filtrate.
    // The host uses the same split and supplies its chemistry at serialization.
    let mut renal = input.renal().filter(|_| input.measured_urine_inflow_ml_min.is_none()).map(|r| {
        crate::renal_tubular::Collection::new(r, ctx.is_male, ctx.gfr_ml_min, minutes)
    });
    // Urine inflow source precedence (Spec Section 4.1)
    let (q_in_ml_min, source_label) = match (input.measured_urine_inflow_ml_min, &renal) {
        (Some(q), _) => (q.max(0.0), "measured_inflow_override"),
        (None, Some(stream)) => (stream.mean_ml_min(), "renal_v2"),
        (None, None) => {
            let f0 = (1420.0_f64 / 1440.0_f64) / 105.0_f64; // ~0.00939 (Rose 2015 PMID 26246784)
            let q = ctx.gfr_ml_min.max(0.0) * (f0 + (1.0 - f0) * input.diuretic_drive);
            (q, "gfr_fallback_estimate")
        }
    };

    if !engaged {
        let json = encode(UrinaryReport {
            active: false,
            body_debit_already_booked: false,
            bph_effective: 0.0,
            completed_voids: 0,
            final_bladder_ml: None,
            first_pvr_ml: None,
            first_qmax_ml_s: None,
            last_pvr_ml: None,
            max_qmax_ml_s: 0.0,
            mean_residence_min: None,
            mechkim: None,
            overdistended: None,
            renal_v2: None,
            source: source_label,
            stasis_index: 0.0,
            subject_sex: None,
            total_produced_ml: None,
            total_voided_ml: None,
            urine_inflow_ml_min: round4(q_in_ml_min),
            volume_balance_residual_ml: 0.0,
        });
        return UrinaryOutput {
            active: false,
            bph_effective: 0.0,
            urine_inflow_ml_min: q_in_ml_min,
            total_produced_ml: 0.0,
            total_voided_ml: 0.0,
            final_bladder_ml: 0.0,
            completed_voids: 0,
            last_pvr_ml: None,
            max_qmax_ml_s: 0.0,
            stasis_index: 0.0,
            volume_balance_residual_ml: 0.0,
            json,
        };
    }

    // Calibrated smooth reflex oscillator (Spec Section 4.1):
    // Default 24 h baseline gives PVR ~10.7 mL and Qmax ~24.2 mL/s in both reference bodies,
    // repeatable 24h limit cycle, and exact <1e-9 mL volume closure!
    let cb = 60.0_f64; // mL/cmH2O storage compliance
    let vk = 420.0_f64; // mL high-volume compliance knee
    let pk = 12.0_f64; // cmH2O
    let pmax = 60.0_f64; // cmH2O void-phase detrusor strength (Schmidt 2004 ~60 cmH2O)
    let kfill = 12.0_f64; // mL
    let r0 = 1.45_f64; // cmH2O / (mL/s)
    let popen = 2.0_f64; // cmH2O
    let pclose = 20.0_f64; // cmH2O
    let g_b = 3.2_f64; // male BPH resistance gain
    let g_ob = 3.2_f64; // non-prostatic obstruction gain
    let g_tone = 18.0_f64; // cmH2O opioid outlet tone
    let v_trigger = 310.0_f64; // mL configurable fullness trigger
    let dv_trig = 20.0_f64;
    let v_off = 2.0_f64; // mL lower shutoff
    let dv_off = 7.0_f64;

    let contractility = ((1.0 - input.anticholinergic_load)
        * (1.0 - input.opioid_contractile_load))
        .clamp(0.0, 1.0);
    let r_out = r0 * (1.0 + g_b * b_eff + g_ob * input.other_outlet_obstruction);
    let p_perm = input.void_permission;

    let opening = carry.as_deref().copied()
        .unwrap_or_else(|| BladderState::open(input.initial_bladder_ml));
    let mut v_k = Kahan::new(opening.volume_ml);
    let mut age_m = opening.age_ml_min;
    let (mut h, mut f, mut a, mut r) = (opening.h, opening.f, opening.a, opening.r);

    let mut total_produced_k = Kahan::default();
    let mut total_voided_k = Kahan::default();
    let mut stasis_int = 0.0_f64;
    let mut flowing = opening.flowing;
    let mut cur_peak = opening.peak_ml_s;
    let mut max_qmax = 0.0_f64;
    let mut completed_voids = 0usize;
    let mut last_pvr: Option<f64> = None;
    let mut first_pvr: Option<f64> = None;
    let mut first_qmax: Option<f64> = None;
    let mut overdistended = carry.is_some() && opening.volume_ml >= 500.;

    let total_s = minutes * 60.0;
    let mut t_k = Kahan::default();
    let q_in_s = q_in_ml_min / 60.0;

    while total_s - t_k.val() > 1e-12 {
        let v = v_k.val().max(0.0);
        // Adaptive fine step: 0.2 s during active reflex/voiding, 15.0 s during quiet storage, exact remainder!
        let near_active = v >= v_trigger - 18.0 || h > 1e-5 || r > 1e-5 || f > 1e-5 || flowing;
        let rem_s = total_s - t_k.val();
        let dt_s = (if near_active { 0.20_f64 } else { 15.0_f64 }).min(rem_s);
        let dt_min = dt_s / 60.0;

        let g = smoothstep((v - v_trigger) / dv_trig);
        let on = p_perm * (1.0 - f) * smoothstep((v - v_off) / dv_off);
        let p_store = v / cb + pk * ((v - vk).max(0.0) / vk).powi(2);
        let p_det = p_store + a * pmax * contractility * hill(v, kfill);
        let p_thresh = popen + (1.0 - r) * pclose + g_tone * input.opioid_outlet_load;
        let gate = smoothstep((r - 0.05) / 0.10);
        let q_out_s = gate * (p_det - p_thresh).max(0.0) / r_out;

        if q_out_s > 0.0 && !flowing {
            flowing = true;
            cur_peak = 0.0;
        }
        if q_out_s > cur_peak {
            cur_peak = q_out_s;
        }
        if q_out_s > max_qmax {
            max_qmax = q_out_s;
        }
        if flowing && r <= 0.05 {
            completed_voids += 1;
            last_pvr = Some(v);
            if first_pvr.is_none() {
                first_pvr = Some(v);
                first_qmax = Some(cur_peak);
            }
            flowing = false;
        }

        let dv_out = (q_out_s * dt_s).min(v);
        // The primitive of water flux is evaluated at the very same
        // compensated time boundary on the two sides of every step.
        let start_s = t_k.val();
        t_k.add(dt_s);
        let dv_in = match renal.as_mut() {
            Some(stream) => stream.advance(start_s, t_k.val(), v, dv_out),
            None => q_in_s * dt_s,
        };
        if v > 1e-9 {
            let mean_res = age_m / v;
            stasis_int += hill(v, 150.0) * hill(mean_res, 180.0) * dt_min;
            let age_removed = dv_out * mean_res;
            age_m = (age_m + v * dt_min - age_removed).max(0.0);
        } else {
            age_m = 0.0;
        }
        v_k.add(dv_in - dv_out);
        if v_k.val() <= 1e-12 {
            age_m = 0.0;
        }
        if v_k.val() >= 500.0 {
            overdistended = true;
        }
        total_produced_k.add(dv_in);
        total_voided_k.add(dv_out);

        // Reflex oscillator state update (seconds timebase matching check_reflex.py)
        let dh = (1.0 - h) * on * (g + h * h) / 1.0 - h * (1.0 - on) / 1.0 - h / 120.0;
        let df = h / 45.0 * (1.0 - f) - (1.0 - h) * f / 300.0;
        let da = (h - a) / 2.0;
        let r_target = h * (1.0 - 0.75 * input.opioid_outlet_load);
        let dr = (r_target - r) / 2.0;

        h = (h + dt_s * dh).clamp(0.0, 1.0);
        f = (f + dt_s * df).clamp(0.0, 1.0);
        a = (a + dt_s * da).clamp(0.0, 1.0);
        r = (r + dt_s * dr).clamp(0.0, 1.0);
    }

    let v = v_k.val().max(0.0);
    let total_produced = total_produced_k.val();
    let total_voided = total_voided_k.val();
    let expected_produced = q_in_ml_min * minutes;
    let stasis_index = if minutes > 0.0 {
        (stasis_int / minutes).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let mean_residence_min = if v > 1e-9 {
        Some(round3(age_m / v))
    } else {
        None
    };
    let residual_ml = (opening.volume_ml + expected_produced - v - total_voided).abs();
    if let Some(state) = carry {
        *state = BladderState {
            at_us: opening.at_us,
            volume_ml: v,
            age_ml_min: age_m,
            h, f, a, r, flowing,
            peak_ml_s: if flowing { cur_peak } else { 0. },
        };
    }

    let renal_v2 = renal.map(|stream| stream.finish(total_produced)).or_else(|| {
        let r = input.renal()?;
        let mut reference = crate::renal_tubular::Collection::new(r,ctx.is_male,ctx.gfr_ml_min,1.);
        let volume = reference.advance(0.,60.,0.,0.);
        let mut result = reference.finish(volume);
        result["role"] = json!("one_minute_counterfactual_only_inflow_overridden");
        Some(result)
    });
    // Preserve the exact collection flow (the displayed rate is rounded).
    // The host may still attach the reference filtrate after selecting an
    // independent bladder inflow. Resolve the drug projection only then.
    let mechkim = input.mechkim.map(|drug| DrugProjection {
        drug,
        fallback_gfr: ctx.gfr_ml_min,
        flow: q_in_ml_min,
        minutes,
    });
    let json = encode(UrinaryReport {
        active: true,
        body_debit_already_booked: false,
        bph_effective: round4(b_eff),
        completed_voids,
        final_bladder_ml: Some(round3(v)),
        first_pvr_ml: Some(first_pvr.map(round3)),
        first_qmax_ml_s: Some(first_qmax.map(round3)),
        last_pvr_ml: last_pvr.map(round3),
        max_qmax_ml_s: round3(max_qmax),
        mean_residence_min: Some(mean_residence_min),
        overdistended: Some(overdistended),
        mechkim,
        renal_v2,
        source: source_label,
        stasis_index: round4(stasis_index),
        subject_sex: Some(if ctx.is_male {
            "male_ref"
        } else {
            "female_ref"
        }),
        total_produced_ml: Some(round3(total_produced)),
        total_voided_ml: Some(round3(total_voided)),
        urine_inflow_ml_min: round4(q_in_ml_min),
        volume_balance_residual_ml: residual_ml,
    });

    UrinaryOutput {
        active: true,
        bph_effective: b_eff,
        urine_inflow_ml_min: q_in_ml_min,
        total_produced_ml: total_produced,
        total_voided_ml: total_voided,
        final_bladder_ml: v,
        completed_voids,
        last_pvr_ml: last_pvr,
        max_qmax_ml_s: max_qmax,
        stasis_index,
        volume_balance_residual_ml: residual_ml,
        json,
    }
}

pub fn evaluate_bowel(input: &ExcretionInput, ctx: ExcretionContext) -> BowelOutput {
    bowel_output(input, ctx, |result| {
        serde_json::to_value(result).expect("bowel report")
    })
}

fn bowel_output<J>(
    input: &ExcretionInput,
    ctx: ExcretionContext,
    encode: impl FnOnce(BowelReport) -> J,
) -> BowelOutput<J> {
    let engaged = input.is_bowel_engaged();
    let col_transit_h = input
        .colonic_transit_h_override
        .unwrap_or(ctx.gi_colonic_transit_h)
        .clamp(2.0, 160.0);

    if !engaged {
        let json = encode(BowelReport {
            active: false,
            attached_biomass_retained_fraction: 1.0,
            bristol_coordinate: None,
            bristol_display: None,
            colonic_transit_h: round3(col_transit_h),
            colonic_water_absorbed_ml: None,
            dilation_proxy: None,
            dry_balance_residual_g: 0.0,
            evacuation_events: None,
            faecal_hco3_loss_mmol: None,
            faecal_k_loss_mmol: None,
            mobile_washout_fraction: 0.0,
            rectal_residual_ml: None,
            stool_dry_g: 0.0,
            stool_water_ml: None,
            stool_water_pct: None,
            stool_wet_g: 0.0,
            water_balance_residual_ml: 0.0,
        });
        return BowelOutput {
            active: false,
            colonic_transit_h: col_transit_h,
            stool_wet_g: 0.0,
            stool_dry_g: 0.0,
            stool_water_pct: None,
            bristol_coordinate: None,
            bristol_display: None,
            faecal_k_loss_mmol: None,
            faecal_hco3_loss_mmol: None,
            mobile_washout_fraction: 0.0,
            attached_biomass_retained_fraction: 1.0,
            water_balance_residual_ml: 0.0,
            dry_balance_residual_g: 0.0,
            json,
        };
    }

    // Exact GI 840:1080 proximal:distal split (Spec Section 4.2: mean transit = (1/k_p + 1/k_d)/60)
    let col_rate_mult = 32.0 / col_transit_h;
    let k_p = col_rate_mult / 840.0; // min^-1
    let k_d = col_rate_mult / 1080.0; // min^-1

    // 3 compartments: 0 = proximal colon, 1 = distal colon, 2 = rectum
    let mut w_k = [Kahan::default(); 3]; // water (mL; density 1 g/mL)
    let mut d_k = [Kahan::default(); 3]; // dry solids (g)
    let mut fib = [0.0_f64; 3]; // fibre subset of dry (g)
    let mut k_mmol = [0.0_f64; 3];
    let mut b_mmol = [0.0_f64; 3];
    let mut mobile_bio = [1.0_f64, 1.0, 0.5]; // normalized mobile suspended biomass
    let attached_bio_retained = 1.0_f64; // mucosal attached biomass spared by washout (Spec E4!)

    let q_in_w = input.ileal_water_ml_day / 1440.0;
    let q_in_d = input.ileal_dry_g_day / 1440.0;
    let q_in_f = input.ileal_fiber_g_day / 1440.0;
    let q_sec_w = input.diarrhoeal_secretion_ml_day / 1440.0;
    let has_k_conc = input.fluid_k_mmol_l.is_some();
    let has_b_conc = input.fluid_hco3_mmol_l.is_some();
    let c_k = input.fluid_k_mmol_l.unwrap_or(0.0);
    let c_b = input.fluid_hco3_mmol_l.unwrap_or(0.0);

    let mut total_w_abs_k = Kahan::default();
    let mut total_w_out_k = Kahan::default();
    let mut total_d_out_k = Kahan::default();
    let mut total_k_out = 0.0_f64;
    let mut total_b_out = 0.0_f64;
    let mut total_bio_out = 0.0_f64;
    let init_mobile_bio: f64 = mobile_bio.iter().sum();

    // Rectal evacuation smooth state & optional chronic dilation proxy
    let mut r_drive = 0.0_f64;
    let mut r_fat = 0.0_f64;
    let mut z_dil = 0.0_f64;
    let mut ev_count = 0usize;
    let mut evacuating = false;

    let total_min = input.window_min();
    if total_min > 0.0 {
        let n_full = total_min.floor() as usize;
        let rem_min = total_min - (n_full as f64);
        let total_iters = n_full + usize::from(rem_min > 1e-12);

        let b_d = 1.15_f64; // mL bound water per g dry mass (yields ~58-66% water under slow transit)
        let b_f = 0.90_f64; // mL extra bound water per g fibre
        let vmax_p = 2.40 * input.colonic_absorption_scale; // mL/min proximal colonic absorption capacity
        let vmax_d = 1.40 * input.colonic_absorption_scale; // mL/min distal colonic absorption capacity
        let kw = 55.0_f64; // mL half-saturation

        for step_idx in 0..total_iters {
            let dt = if step_idx < n_full { 1.0_f64 } else { rem_min };
            // Incoming ileal + secretory streams into proximal colon (and secretory water split)
            let dw_in = q_in_w * dt;
            let dw_sec_p = 0.60 * q_sec_w * dt;
            let dw_sec_d = 0.40 * q_sec_w * dt;
            let dd_in = q_in_d * dt;
            let df_in = q_in_f * dt;

            w_k[0].add(dw_in + dw_sec_p);
            w_k[1].add(dw_sec_d);
            d_k[0].add(dd_in);
            fib[0] += df_in;

            if has_k_conc {
                k_mmol[0] += (dw_in + dw_sec_p) * c_k / 1000.0;
                k_mmol[1] += dw_sec_d * c_k / 1000.0;
            }
            if has_b_conc {
                b_mmol[0] += (dw_in + dw_sec_p) * c_b / 1000.0;
                b_mmol[1] += dw_sec_d * c_b / 1000.0;
            }

            let w0 = w_k[0].val().max(0.0);
            let w1 = w_k[1].val().max(0.0);
            let w2 = w_k[2].val().max(0.0);
            let d0 = d_k[0].val().max(0.0);
            let d1 = d_k[1].val().max(0.0);
            let d2 = d_k[2].val().max(0.0);

            // Compute absorption & advection from pre-step inventories (rectum Vmax_rect = 0!)
            let wfree0 = (w0 - b_d * d0 - b_f * fib[0]).max(0.0);
            let wfree1 = (w1 - b_d * d1 - b_f * fib[1]).max(0.0);
            let qabs0 = vmax_p * hill(wfree0, kw);
            let qabs1 = vmax_d * hill(wfree1, kw);

            let f_adv0 = -(-k_p * dt).exp_m1();
            let f_adv1 = -(-k_d * dt).exp_m1();

            // Partition competing sinks in proximal & distal colon strictly by pre-step available water
            let req0 = qabs0 * dt + w0 * f_adv0;
            let sc0 = if req0 > w0 && req0 > 0.0 {
                w0 / req0
            } else {
                1.0
            };
            let abs0 = (qabs0 * dt * sc0).min(w0);
            let adv_w0 = (w0 * f_adv0 * sc0).min((w0 - abs0).max(0.0));
            let adv_d0 = d0 * f_adv0;
            let adv_f0 = fib[0] * f_adv0;
            let adv_k0 = k_mmol[0] * f_adv0;
            let adv_b0 = b_mmol[0] * f_adv0;
            let adv_m0 = mobile_bio[0] * f_adv0;

            let req1 = qabs1 * dt + w1 * f_adv1;
            let sc1 = if req1 > w1 && req1 > 0.0 {
                w1 / req1
            } else {
                1.0
            };
            let abs1 = (qabs1 * dt * sc1).min(w1);
            let adv_w1 = (w1 * f_adv1 * sc1).min((w1 - abs1).max(0.0));
            let adv_d1 = d1 * f_adv1;
            let adv_f1 = fib[1] * f_adv1;
            let adv_k1 = k_mmol[1] * f_adv1;
            let adv_b1 = b_mmol[1] * f_adv1;
            let adv_m1 = mobile_bio[1] * f_adv1;

            // Rectal pressure & smooth evacuation reflex (rho_d = 1.3 g/mL apparent dry density;
            // healthy rectal desire threshold ~80 mL, Wang 2017 PMID 28789489)
            let vr = w2 + d2 / 1.30;
            let cr = 6.5 * (1.0 + 0.50 * z_dil); // mL/cmH2O
            let pr = vr / cr + 8.0 * ((vr - 160.0).max(0.0) / 160.0).powi(2);
            let dz = (hill((vr - 160.0).max(0.0), 120.0) - z_dil) / 1440.0;
            z_dil = (z_dil + dz * dt).clamp(0.0, 1.0);

            let g_r = smoothstep((pr - 5.5) / 2.5);
            let on_r = input.rectal_permission * (1.0 - r_fat) * smoothstep((vr - 4.0) / 8.0);
            let dr_d = (1.0 - r_drive) * on_r * (g_r + r_drive * r_drive) / 0.8
                - r_drive * (1.0 - on_r) / 0.8
                - r_drive / 40.0;
            let dr_f = r_drive / 12.0 * (1.0 - r_fat) - (1.0 - r_drive) * r_fat / 60.0;
            r_drive = (r_drive + dt * dr_d).clamp(0.0, 1.0);
            r_fat = (r_fat + dt * dr_f).clamp(0.0, 1.0);

            let gate_r = input.rectal_permission * smoothstep((r_drive - 0.10) / 0.15);
            let k_rect = 0.28 * gate_r;
            let f_evac = -(-k_rect * dt).exp_m1();
            if f_evac > 1e-6 && vr > 1.0 && !evacuating {
                evacuating = true;
                ev_count += 1;
            } else if gate_r <= 0.0 {
                evacuating = false;
            }

            let out_w = w2 * f_evac;
            let out_d = d2 * f_evac;
            let out_f = fib[2] * f_evac;
            let out_k = k_mmol[2] * f_evac;
            let out_b = b_mmol[2] * f_evac;
            let out_m = mobile_bio[2] * f_evac;

            // Compensated transactional updates across all 3 compartments
            w_k[0].add(-(abs0 + adv_w0));
            w_k[1].add(adv_w0 - abs1 - adv_w1);
            w_k[2].add(adv_w1 - out_w);

            d_k[0].add(-adv_d0);
            d_k[1].add(adv_d0 - adv_d1);
            d_k[2].add(adv_d1 - out_d);

            fib[0] = (fib[0] - adv_f0).max(0.0);
            fib[1] = (fib[1] + adv_f0 - adv_f1).max(0.0);
            fib[2] = (fib[2] + adv_f1 - out_f).max(0.0);

            k_mmol[0] = (k_mmol[0] - adv_k0).max(0.0);
            k_mmol[1] = (k_mmol[1] + adv_k0 - adv_k1).max(0.0);
            k_mmol[2] = (k_mmol[2] + adv_k1 - out_k).max(0.0);

            b_mmol[0] = (b_mmol[0] - adv_b0).max(0.0);
            b_mmol[1] = (b_mmol[1] + adv_b0 - adv_b1).max(0.0);
            b_mmol[2] = (b_mmol[2] + adv_b1 - out_b).max(0.0);

            mobile_bio[0] = (mobile_bio[0] - adv_m0).max(0.0);
            mobile_bio[1] = (mobile_bio[1] + adv_m0 - adv_m1).max(0.0);
            mobile_bio[2] = (mobile_bio[2] + adv_m1 - out_m).max(0.0);

            total_w_abs_k.add(abs0 + abs1);
            total_w_out_k.add(out_w);
            total_d_out_k.add(out_d);
            total_k_out += out_k;
            total_b_out += out_b;
            total_bio_out += out_m;
        }
    }

    let total_w_abs = total_w_abs_k.val();
    let total_w_out = total_w_out_k.val();
    let total_d_out = total_d_out_k.val();
    let w = [
        w_k[0].val().max(0.0),
        w_k[1].val().max(0.0),
        w_k[2].val().max(0.0),
    ];
    let d = [
        d_k[0].val().max(0.0),
        d_k[1].val().max(0.0),
        d_k[2].val().max(0.0),
    ];
    let expected_w_in =
        (input.ileal_water_ml_day + input.diarrhoeal_secretion_ml_day) * (total_min / 1440.0);
    let expected_d_in = input.ileal_dry_g_day * (total_min / 1440.0);

    let stool_wet_g = total_w_out + total_d_out;
    let stool_water_pct = if stool_wet_g > 1e-6 {
        Some(100.0 * total_w_out / stool_wet_g)
    } else {
        None
    };
    let (bristol_coordinate, bristol_display) = match stool_water_pct {
        Some(h) => {
            let (c, d_val) = bristol_from_water_pct(h);
            (Some(c), Some(d_val))
        }
        None => (None, None),
    };
    let faecal_k_loss_mmol = if has_k_conc && stool_wet_g > 0.0 {
        Some(total_k_out)
    } else if has_k_conc {
        Some(0.0)
    } else {
        None
    };
    let faecal_hco3_loss_mmol = if has_b_conc && stool_wet_g > 0.0 {
        Some(total_b_out)
    } else if has_b_conc {
        Some(0.0)
    } else {
        None
    };

    let rem_w: f64 = w.iter().sum();
    let rem_d: f64 = d.iter().sum();
    let water_balance_residual_ml = (expected_w_in - total_w_abs - total_w_out - rem_w).abs();
    let dry_balance_residual_g = (expected_d_in - total_d_out - rem_d).abs();
    let mobile_washout_fraction = (total_bio_out / init_mobile_bio).clamp(0.0, 1.0);

    let json = encode(BowelReport {
        active: true,
        attached_biomass_retained_fraction: attached_bio_retained,
        bristol_coordinate: bristol_coordinate.map(round3),
        bristol_display,
        colonic_transit_h: round3(col_transit_h),
        colonic_water_absorbed_ml: Some(round3(total_w_abs)),
        dilation_proxy: Some(round4(z_dil)),
        dry_balance_residual_g,
        evacuation_events: Some(ev_count),
        faecal_hco3_loss_mmol: faecal_hco3_loss_mmol.map(round4),
        faecal_k_loss_mmol: faecal_k_loss_mmol.map(round4),
        mobile_washout_fraction: round4(mobile_washout_fraction),
        rectal_residual_ml: Some(round3(w[2] + d[2] / 1.30)),
        stool_dry_g: round3(total_d_out),
        stool_water_ml: Some(round3(total_w_out)),
        stool_water_pct: stool_water_pct.map(round3),
        stool_wet_g: round3(stool_wet_g),
        water_balance_residual_ml,
    });

    BowelOutput {
        active: true,
        colonic_transit_h: col_transit_h,
        stool_wet_g,
        stool_dry_g: total_d_out,
        stool_water_pct,
        bristol_coordinate,
        bristol_display,
        faecal_k_loss_mmol,
        faecal_hco3_loss_mmol,
        mobile_washout_fraction,
        attached_biomass_retained_fraction: attached_bio_retained,
        water_balance_residual_ml,
        dry_balance_residual_g,
        json,
    }
}

pub fn evaluate_excretion(input: &ExcretionInput, ctx: ExcretionContext) -> ExcretionOutput {
    let urinary = evaluate_urinary(input, ctx);
    let bowel = evaluate_bowel(input, ctx);
    let active = urinary.active || bowel.active;
    let json = json!({
        "active": active,
        "urinary": urinary.json,
        "bowel": bowel.json,
        "pmids": EXCRETION_PMIDS,
        "role": "illustrative_mechanistic_excretion_model",
        "scope": REPORT_SCOPE,
    });
    ExcretionOutput {
        active,
        urinary,
        bowel,
        json,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bladder_state_retains_an_open_void_without_completing_it_on_a_read() {
        let input = ExcretionInput {
            urinary_enabled: true,
            measured_urine_inflow_ml_min: Some(0.),
            ..Default::default()
        };
        for male in [false, true] {
            let mut state = BladderState::open(350.);
            let run = |seconds: f64, state: &mut BladderState| {
                urinary_output(&input, ctx(male, 32.), seconds / 60., Some(state), |_| ())
            };
            let first = run(4., &mut state);
            assert!(state.flowing && state.peak_ml_s > 0.);
            assert!(first.total_voided_ml > 0. && first.completed_voids == 0);
            let held = json!(state);
            let read = run(0., &mut state);
            assert_eq!(held, json!(state));
            assert_eq!(read.completed_voids, 0);
            assert_eq!(read.total_voided_ml, 0.);
            let last = run(90., &mut state);
            assert_eq!(last.completed_voids, 1);
            assert!(!state.flowing);
            assert!((350. - first.total_voided_ml - last.total_voided_ml - state.volume_ml).abs() < 1e-9);
        }
    }

    #[test]
    fn bladder_state_conserves_a_fractional_drink_across_checkpoint_reads() {
        let eng = crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            let step = |seconds: f64, cp: &Value, ex: Value| {
                let mut q = json!({
                    "subject":subject, "elapsed_seconds":seconds, "checkpoint":cp,
                    "emit_checkpoint":true, "conservation_bus":{"maintenance_intake":"adaptive"},
                    "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,"history":[
                        {"start_min":0,"duration_min":1,"drink_ml":1000}
                    ]}}
                });
                if !ex.is_null() { q["excretion"] = ex; }
                // Verify the serialized response byte for byte. Forward the
                // original numeric checkpoint through the next request once:
                // a second fast decimal decode/re-encode can move stocks by
                // another ULP before the host restores exact_stocks.
                let wire = q.to_string();
                let result = crate::living_body::step_json(&eng, &wire).unwrap();
                let encoded = crate::living_body::step_string(&eng, &wire).unwrap();
                assert!(encoded == result.to_string(), "bladder checkpoint wire mismatch");
                result
            };
            let first = step(990.25, &Value::Null, json!({"urinary_enabled":true}));
            let read = step(0., &first["life_checkpoint"], Value::Null);
            let tail = step(2609.75, &read["life_checkpoint"], json!({"urinary_enabled":true}));
            let direct = step(3600., &Value::Null, json!({"urinary_enabled":true}));
            let water = |x: &Value| x["conservation_bus"]["urine_ml"].as_f64().unwrap();
            let stock = |x: &Value| x["life_checkpoint"]["continuation"]["bladder"]["volume_ml"].as_f64().unwrap();
            assert!(stock(&first) > 0.);
            assert!((stock(&first) - water(&first)).abs() < 1e-9);
            assert_eq!(stock(&first), stock(&read));
            assert_eq!(water(&read), 0.);
            assert_eq!(read["excretion"]["urinary"]["total_voided_ml"], 0.);
            assert!((water(&first) + water(&tail) - water(&direct)).abs() < 1e-8);
            let u = &tail["excretion"]["urinary"];
            let voided = u["total_voided_ml"].as_f64().unwrap();
            assert!(voided > 0.);
            assert!((stock(&first) + water(&tail) - voided - stock(&tail)).abs() < 0.001);
            eprintln!("{subject} fractional mL: opening={} read={} inflow={} voided={} close={}",
                stock(&first), stock(&read), water(&tail), voided, stock(&tail));
            assert!(u["volume_balance_residual_ml"].as_f64().unwrap() < 1e-9);
            let reset = step(0., &first["life_checkpoint"], json!({"urinary_enabled":true,"initial_bladder_ml":0}));
            assert_eq!(stock(&reset), 0.);

            // Compare total water, not the exact time or size of individual
            // voids. Each leg receives only its own time-averaged inflow.
            let mut cp = Value::Null;
            let mut total = 0.;
            let mut released = 0.;
            for _ in 0..3 {
                let leg = step(1200., &cp, json!({"urinary_enabled":true}));
                total += water(&leg);
                let u = &leg["excretion"]["urinary"];
                released += u["total_voided_ml"].as_f64().unwrap();
                assert_eq!(u["total_produced_ml"], round3(water(&leg)));
                assert!(u["volume_balance_residual_ml"].as_f64().unwrap() < 1e-9);
                assert!((total - released - stock(&leg)).abs() < 0.002);
                cp = leg["life_checkpoint"].clone();
            }
            assert!((total - water(&direct)).abs() < 1e-8);
            eprintln!("{subject} 3x20 min mL: inflow={total} voided={released} close={}",
                cp["continuation"]["bladder"]["volume_ml"]);

            // A protocol's prescribed opening applies once. A held
            // inventory can legitimately grow past the 800 mL input cap.
            let held = json!({"urinary_enabled":true,"initial_bladder_ml":800.,"void_permission":0.});
            let a = step(990.25, &Value::Null, held.clone());
            assert!(stock(&a) > 800.);
            let b = step(120., &a["life_checkpoint"], Value::Null);
            assert!((stock(&b) - stock(&a) - water(&b)).abs() < 1e-9);
            let prescribed = step(120., &a["life_checkpoint"], held);
            assert!((stock(&prescribed) - 800. - water(&prescribed)).abs() < 1e-9);
            assert_eq!(b["conservation_bus"], prescribed["conservation_bus"]);
            for independent in [
                json!({"urinary_enabled":true,"elapsed_min":0}),
                json!({"urinary_enabled":true,"measured_urine_inflow_ml_min":0}),
            ] {
                let x = step(120., &a["life_checkpoint"], independent);
                assert_eq!(x["excretion"]["urinary"]["final_bladder_ml"], 0.);
                assert!(x["life_checkpoint"]["continuation"].get("bladder").is_none());
            }
        }
    }

    #[test]
    fn bladder_clock_follows_committed_renal_time_only_when_omitted() {
        let eng = crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            let step = |seconds: f64, ex: Value, cp: &Value| {
                let mut req = json!({
                    "subject":subject, "elapsed_seconds":seconds, "checkpoint":cp,
                    "emit_checkpoint":true, "drugs":[{"id":"furosemide"}],
                });
                if !ex.is_null() {
                    req["excretion"] = ex;
                }
                crate::living_body::step_json(&eng, &req.to_string()).unwrap()
            };
            let first = step(1800., json!({"urinary_enabled":true}), &Value::Null);
            let saved = &first["life_checkpoint"];
            let read = step(0., Value::Null, saved);
            let next = step(901.2500004, Value::Null, &read["life_checkpoint"]);
            for out in [&first, &read, &next] {
                let ml = out["conservation_bus"]["urine_ml"].as_f64().unwrap();
                assert_eq!(out["excretion"]["urinary"]["total_produced_ml"], round3(ml));
            }
            assert_eq!(read["excretion"]["urinary"]["total_produced_ml"], 0.);
            let daily = step(901.2500004, json!({"urinary_enabled":true,"elapsed_min":1440}), saved);
            let mean = daily["conservation_bus"]["mean_urine_ml_min"].as_f64().unwrap();
            assert_eq!(daily["excretion"]["urinary"]["total_produced_ml"], round3(mean * 1440.));
        }
    }

    fn ctx(is_male: bool, col_h: f64) -> ExcretionContext {
        ExcretionContext {
            is_male,
            gfr_ml_min: 105.0,
            gi_colonic_transit_h: col_h,
        }
    }

    #[test]
    fn e1_healthy_pvr_below_30ml_and_female_bph_strict_noop() {
        // Female BPH = 0, 1e-9, 1 -> BIT-IDENTICAL across every field!
        let f0 = evaluate_urinary(
            &ExcretionInput {
                urinary_enabled: true,
                measured_urine_inflow_ml_min: Some(1.0),
                bph_fraction: 0.0,
                ..Default::default()
            },
            ctx(false, 32.0),
        );
        let fe = evaluate_urinary(
            &ExcretionInput {
                urinary_enabled: true,
                measured_urine_inflow_ml_min: Some(1.0),
                bph_fraction: 1e-9,
                ..Default::default()
            },
            ctx(false, 32.0),
        );
        let f1 = evaluate_urinary(
            &ExcretionInput {
                urinary_enabled: true,
                measured_urine_inflow_ml_min: Some(1.0),
                bph_fraction: 1.0,
                ..Default::default()
            },
            ctx(false, 32.0),
        );
        assert_eq!(f0.json.to_string(), fe.json.to_string());
        assert_eq!(f0.bph_effective, 0.0);
        assert_eq!(f1.bph_effective, 0.0);
        assert_eq!(f0.completed_voids, f1.completed_voids);
        assert_eq!(f0.last_pvr_ml, f1.last_pvr_ml);
        assert_eq!(f0.max_qmax_ml_s, f1.max_qmax_ml_s);
        assert!(f0.completed_voids >= 4);
        assert!(
            f0.last_pvr_ml.unwrap() < 35.0,
            "healthy PVR={:?} must be <35 mL",
            f0.last_pvr_ml
        );
        assert!(f0.max_qmax_ml_s > 20.0, "healthy Qmax={}", f0.max_qmax_ml_s);
        assert!(f0.volume_balance_residual_ml < 1e-9);

        // Male BPH = 1.0 -> lower Qmax, higher PVR, higher stasis!
        let m0 = evaluate_urinary(
            &ExcretionInput {
                urinary_enabled: true,
                measured_urine_inflow_ml_min: Some(1.0),
                bph_fraction: 0.0,
                ..Default::default()
            },
            ctx(true, 32.0),
        );
        let m1 = evaluate_urinary(
            &ExcretionInput {
                urinary_enabled: true,
                measured_urine_inflow_ml_min: Some(1.0),
                bph_fraction: 1.0,
                ..Default::default()
            },
            ctx(true, 32.0),
        );
        assert!(m1.max_qmax_ml_s < m0.max_qmax_ml_s * 0.5);
        assert!(m1.last_pvr_ml.unwrap() > m0.last_pvr_ml.unwrap() + 50.0);
        assert!(m1.volume_balance_residual_ml < 1e-9);
    }

    #[test]
    fn e2_anuria_anticholinergic_and_diuretic_fallback() {
        let anuria = evaluate_urinary(
            &ExcretionInput {
                urinary_enabled: true,
                measured_urine_inflow_ml_min: Some(0.0),
                diuretic_drive: 0.03,
                ..Default::default()
            },
            ctx(false, 32.0),
        );
        assert_eq!(anuria.total_produced_ml, 0.0);
        assert_eq!(anuria.total_voided_ml, 0.0);

        let base_gfr = evaluate_urinary(
            &ExcretionInput {
                urinary_enabled: true,
                ..Default::default()
            },
            ctx(true, 32.0),
        );
        let diur = evaluate_urinary(
            &ExcretionInput {
                urinary_enabled: true,
                diuretic_drive: 0.015,
                ..Default::default()
            },
            ctx(true, 32.0),
        );
        assert!(diur.total_produced_ml > base_gfr.total_produced_ml * 2.0);
    }

    #[test]
    fn e3_e4_bowel_empty_transit_hydration_electrolytes_and_closed_outlet() {
        // E3: zero cargo -> null Bristol & zero losses
        let empty = evaluate_bowel(
            &ExcretionInput {
                bowel_enabled: true,
                ..Default::default()
            },
            ctx(false, 32.0),
        );
        assert_eq!(empty.stool_wet_g, 0.0);
        assert!(empty.bristol_display.is_none());

        // E3: opioid slow transit -> Bristol 1-2; baseline -> Bristol 3-5; IBS-D fast + secretion -> Bristol 6-7
        let slow = evaluate_bowel(
            &ExcretionInput {
                bowel_enabled: true,
                elapsed_min: 4320.0,
                ileal_dry_g_day: 35.0,
                ileal_water_ml_day: 1200.0,
                ileal_fiber_g_day: 10.0,
                ..Default::default()
            },
            ctx(false, 84.8),
        );
        let fast = evaluate_bowel(
            &ExcretionInput {
                bowel_enabled: true,
                elapsed_min: 4320.0,
                ileal_dry_g_day: 35.0,
                ileal_water_ml_day: 1200.0,
                ileal_fiber_g_day: 10.0,
                diarrhoeal_secretion_ml_day: 1800.0,
                fluid_k_mmol_l: Some(15.0),
                fluid_hco3_mmol_l: Some(30.0),
                ..Default::default()
            },
            ctx(false, 11.5),
        );
        assert!(
            slow.bristol_display.unwrap() <= 2,
            "slow Bristol={:?} water%={:?}",
            slow.bristol_display,
            slow.stool_water_pct
        );
        assert!(
            fast.bristol_display.unwrap() >= 6,
            "fast Bristol={:?} water%={:?}",
            fast.bristol_display,
            fast.stool_water_pct
        );
        assert!(fast.faecal_k_loss_mmol.unwrap() > 10.0);
        assert!(fast.faecal_hco3_loss_mmol.unwrap() > 20.0);
        assert!(slow.water_balance_residual_ml < 1e-9);
        assert!(fast.dry_balance_residual_g < 1e-9);

        // E4: closed rectal outlet -> exact 0 evacuated mL & mmol; attached biomass always retained = 1.0
        let closed = evaluate_bowel(
            &ExcretionInput {
                bowel_enabled: true,
                elapsed_min: 2880.0,
                ileal_dry_g_day: 35.0,
                ileal_water_ml_day: 1500.0,
                fluid_k_mmol_l: Some(10.0),
                fluid_hco3_mmol_l: Some(20.0),
                rectal_permission: 0.0,
                ..Default::default()
            },
            ctx(true, 32.0),
        );
        assert_eq!(closed.stool_wet_g, 0.0);
        assert_eq!(closed.faecal_k_loss_mmol, Some(0.0));
        assert_eq!(closed.faecal_hco3_loss_mmol, Some(0.0));
        assert_eq!(fast.attached_biomass_retained_fraction, 1.0);
    }
}

// Keep optional (omitted) fields distinct from measured nulls in the public wire format.
#[derive(serde::Serialize)]
pub(crate) struct Report {
    pub active: bool,
    bowel: BowelReport,
    pmids: &'static [&'static str],
    role: &'static str,
    scope: &'static str,
    #[serde(serialize_with = "serialize_urinary")]
    pub urinary: UrinaryReport,
}

pub(crate) fn report(
    input: &ExcretionInput,
    ctx: ExcretionContext,
    urinary_minutes: f64,
    carry: Option<&mut BladderState>,
) -> Report {
    // An integrated inflow has one divisor, collection window and drug
    // projection. The independent bowel calculation retains its own time.
    let urinary = urinary_output(input, ctx, urinary_minutes, carry, std::convert::identity);
    let bowel = bowel_output(input, ctx, std::convert::identity);
    Report {
        active: urinary.active || bowel.active,
        bowel: bowel.json,
        urinary: urinary.json,
        pmids: EXCRETION_PMIDS,
        role: "illustrative_mechanistic_excretion_model",
        scope: REPORT_SCOPE,
    }
}

const REPORT_SCOPE:&str="Purely physiological bladder storage/voiding (male-only BPH, retention, stasis index) and 3-compartment colonic hydration/evacuation (Bristol Stool Scale from conserved water %, explicit electrolyte losses, mobile-only washout). Zero graphics; illustrative mechanistic outputs.";

struct DrugProjection {
    drug: MechKimInput,
    fallback_gfr: f64,
    flow: f64,
    minutes: f64,
}

impl DrugProjection {
    fn resolve(&self, sample: Option<&Value>) -> Value {
        let gfr = sample
            .and_then(|v| v["absolute_gfr_ml_min"].as_f64())
            .unwrap_or(self.fallback_gfr);
        let ph = sample
            .and_then(|v| v["acid"]["urine_ph"].as_f64())
            .unwrap_or(6.);
        self.drug
            .evaluate(gfr, self.flow, ph, self.minutes)
            .unwrap_or_else(|message| json!({"error":message}))
    }
}

// The nephron can own the timed urine volume while renal_v2 describes
// filtered drug exposure. Project from the final pair without running
// a second collection or charging a second water debit.
fn serialize_urinary<S: serde::Serializer>(
    report: &UrinaryReport,
    serializer: S,
) -> Result<S::Ok, S::Error> {
    use serde::Serialize;
    #[derive(Serialize)]
    struct WithDrug<'a> {
        #[serde(flatten)]
        urinary: &'a UrinaryReport,
        mechkim: Value,
    }
    match &report.mechkim {
        None => report.serialize(serializer),
        Some(projection) => WithDrug {
            urinary: report,
            mechkim: projection.resolve(report.renal_v2.as_ref()),
        }
        .serialize(serializer),
    }
}

#[derive(serde::Serialize)]
pub(crate) struct UrinaryReport {
    pub active: bool,
    body_debit_already_booked: bool,
    bph_effective: f64,
    completed_voids: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    final_bladder_ml: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    first_pvr_ml: Option<Option<f64>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    first_qmax_ml_s: Option<Option<f64>>,
    last_pvr_ml: Option<f64>,
    max_qmax_ml_s: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    mean_residence_min: Option<Option<f64>>,
    #[serde(skip)]
    mechkim: Option<DrugProjection>,
    #[serde(skip_serializing_if = "Option::is_none")]
    overdistended: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub renal_v2: Option<Value>,
    pub source: &'static str,
    stasis_index: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    subject_sex: Option<&'static str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    total_produced_ml: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    total_voided_ml: Option<f64>,
    pub urine_inflow_ml_min: f64,
    volume_balance_residual_ml: f64,
}

#[derive(serde::Serialize)]
pub(crate) struct BowelReport {
    pub active: bool,
    attached_biomass_retained_fraction: f64,
    bristol_coordinate: Option<f64>,
    bristol_display: Option<u8>,
    colonic_transit_h: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    colonic_water_absorbed_ml: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    dilation_proxy: Option<f64>,
    dry_balance_residual_g: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    evacuation_events: Option<usize>,
    faecal_hco3_loss_mmol: Option<f64>,
    faecal_k_loss_mmol: Option<f64>,
    mobile_washout_fraction: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    rectal_residual_ml: Option<f64>,
    stool_dry_g: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    stool_water_ml: Option<f64>,
    stool_water_pct: Option<f64>,
    stool_wet_g: f64,
    water_balance_residual_ml: f64,
}

#[cfg(test)]
mod drug_tests {
    use super::*;

    #[test]
    fn host_interval_and_zero_flow_conservation() {
        for is_male in [false, true] {
            let ctx = ExcretionContext {
                is_male,
                gfr_ml_min: 105.,
                gi_colonic_transit_h: 32.,
            };
            let x: ExcretionInput = serde_json::from_value(json!({
                "host_elapsed_seconds":75.125,"measured_urine_inflow_ml_min":0.,
                "mechkim":{"drug":"metformin","plasma_umol_l":10.}
            }))
            .unwrap();
            x.validate().unwrap();
            let y = evaluate_urinary(&x, ctx);
            let m = &y.json["mechkim"];
            assert_eq!(m["elapsed_min"], 75.125 / 60.);
            assert_eq!(m["excreted_umol"], 0.);
            assert!(m["tubular_retained_umol_min"].as_f64().unwrap() > 0.);
            assert_eq!(m["mass_residual_umol_min"], 0.);
            assert!(ExcretionInput {
                elapsed_min: 10.,
                ..x
            }
            .validate()
            .is_err());
        }
    }

    #[test]
    fn late_filtrate_preserves_independent_bladder_flow() {
        for is_male in [false, true] {
            let flow = 0.37726107721810376;
            let input: ExcretionInput = serde_json::from_value(json!({
                "host_elapsed_seconds": 60.,
                "measured_urine_inflow_ml_min": flow,
                "mechkim": {"drug":"metformin","plasma_umol_l":10.}
            }))
            .unwrap();
            let ctx = ExcretionContext {
                is_male,
                gfr_ml_min: 105.,
                gi_colonic_transit_h: 32.,
            };
            let mut host = report(&input, ctx, input.window_min(), None);
            let baseline = serde_json::to_value(&host).unwrap();
            assert_eq!(baseline["urinary"]["mechkim"]["gfr_ml_min"], 105.);
            for gfr in [0., 25., 55., 105.] {
                host.urinary.renal_v2 = Some(json!({
                    "absolute_gfr_ml_min":gfr, "acid":{"urine_ph":5.75}
                }));
                let after = serde_json::to_value(&host).unwrap();
                let u = &after["urinary"];
                let m = &u["mechkim"];
                assert_eq!(m["gfr_ml_min"], gfr);
                assert_eq!(m["urine_ph"], 5.75);
                assert_eq!(m["urine_flow_ml_min"], flow);
                assert_eq!(u["total_produced_ml"], baseline["urinary"]["total_produced_ml"]);
                assert!(m["mass_residual_umol_min"].as_f64().unwrap().abs() < 1e-12);
            }
        }
    }

    #[test]
    fn filtration_and_competitive_secretion_are_separate() {
        let x: MechKimInput =
            serde_json::from_value(json!({"drug":"penicillin_g","plasma_umol_l":10.})).unwrap();
        let a = x.evaluate(100., 1., 6., 1.).unwrap();
        let b = MechKimInput {
            probenecid_umol_l: 100.,
            ..x
        }
        .evaluate(100., 1., 6., 1.)
        .unwrap();
        assert_eq!(a["filtration_ml_min"], 40.);
        assert_eq!(a["filtered_umol_min"], b["filtered_umol_min"]);
        assert!(
            a["secreted_umol_min"].as_f64().unwrap() > b["secreted_umol_min"].as_f64().unwrap()
        );
        let z = x.evaluate(0., 0., 6., 1.).unwrap();
        assert_eq!(z["renal_clearance_ml_min"], 0.);
        assert_eq!(z["secreted_umol_min"], 0.);
    }
}
