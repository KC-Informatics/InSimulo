//! Opt-in renal challenge. Illustrative functional perturbations in a fixed host,
//! not variant calls, diagnoses or treatment recommendations. Rates are synthetic.
//! Evidence boundaries and falsifiers are recorded in the Rank 2 audit.
//! All quantities internally use minutes, litres, kg water, mmol and mEq.

use crate::living_body::LivingBodyRequest;
use serde::Deserialize;
use serde_json::{json, Value};

#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Challenge {
    pub start_min: f64,
    pub drive: f64,
}

#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IndexedGfr {
    pub ml_min_per_1_73m2: f64,
    pub bsa_m2: f64,
}

/// Continuous activities are relative to reference. A partial value can describe
/// residual or mosaic function. No Fanconi diagnosis from a phosphate phenotype.
#[derive(Clone, Debug, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RenalInput {
    #[serde(default = "crate::living_body::challenge_default")]
    pub active: bool,
    // The host serum chemistry is supplied by bone/FGF23 unless this is a
    // specifically requested tubular challenge. Never infer a second serum.
    #[serde(skip)]
    host_minerals: Option<Mineral>,
    pub dietary_sodium: Option<DietarySodium>,
    pub indexed_gfr: Option<IndexedGfr>,
    pub postnatal_days: Option<f64>,
    pub slc34a1_activity: f64,
    pub slc34a3_activity: f64,
    pub kl_activity: f64,
    pub excess_intact_fgf23: f64,
    pub cyp24a1_activity: f64,
    pub cyp27b1_activity: f64,
    pub d25_ng_ml: f64,
    pub clamp_calcitriol: bool,
    pub slc12a1_activity: f64,
    pub kcnj1_activity: f64,
    pub slc12a3_activity: f64,
    pub clcnkb_activity: f64,
    pub tal_alternate_exit: f64,
    pub thiazide_block: f64,
    pub flow_k_reserve: f64,
    pub scnn1a_activity: f64,
    pub scnn1b_gain: f64,
    pub scnn1g_gain: f64,
    pub clamp_enac: bool,
    pub atp6v1b1_activity: f64,
    pub slc4a1_renal_activity: f64,
    pub slc4a1_erythroid_activity: f64,
    pub gi_bicarbonate_loss_meq_l: f64,
    pub avpr2_activity: f64,
    pub avpr2_constitutive: f64,
    pub endogenous_avp: f64,
    pub aqp2_activity: f64,
    pub plasma_osmolality_mosm_kg: f64,
    pub desmopressin: Option<Challenge>,
}
impl Default for RenalInput {
    fn default() -> Self {
        Self {
            active: false,
            host_minerals: None,
            dietary_sodium: None,
            indexed_gfr: None,
            postnatal_days: None,
            slc34a1_activity: 1.0,
            slc34a3_activity: 1.0,
            kl_activity: 1.0,
            excess_intact_fgf23: 0.0,
            cyp24a1_activity: 1.0,
            cyp27b1_activity: 1.0,
            d25_ng_ml: 36.0,
            clamp_calcitriol: false,
            slc12a1_activity: 1.0,
            kcnj1_activity: 1.0,
            slc12a3_activity: 1.0,
            clcnkb_activity: 1.0,
            tal_alternate_exit: 0.45,
            thiazide_block: 0.0,
            flow_k_reserve: 1.0,
            scnn1a_activity: 1.0,
            scnn1b_gain: 0.0,
            scnn1g_gain: 0.0,
            clamp_enac: false,
            atp6v1b1_activity: 1.0,
            slc4a1_renal_activity: 1.0,
            slc4a1_erythroid_activity: 1.0,
            gi_bicarbonate_loss_meq_l: 0.0,
            avpr2_activity: 1.0,
            avpr2_constitutive: 0.0,
            endogenous_avp: 0.85,
            aqp2_activity: 1.0,
            plasma_osmolality_mosm_kg: 290.0,
            desmopressin: None,
        }
    }
}

pub(crate) fn validate_host(req: &LivingBodyRequest) -> Result<(), String> {
    if req.excretion.renal().is_none() {
        return Ok(());
    }
    if req.excretion.renal().is_some_and(|r|r.dietary_sodium.is_some()) &&
        (req.nephron_segments.furosemide > 0. || req.nephron_segments.sglt2_inhibitor > 0.
            || req.nephron_segments.amiloride > 0.) {
        return Err("dietary_sodium cannot integrate a concurrent segment diuretic".into());
    }
    let old = &req.systemic_homeostasis_t2;
    if req
        .excretion
        .renal()
        .is_some_and(|r| r.dietary_sodium.is_some())
        && (old.heat_loss.physical_request() || req.excretion.elapsed_min > 1440.)
    {
        return Err("dietary_sodium uses a single final-day collection, without an overlapping physical exchange".into());
    }
    // A synchronized physical exchange owns bladder inflow, with the
    // tubular challenge retained only for counterfactual chemistry.
    let synchronized = req.excretion.elapsed_min > 0.
        && (old.heat_loss.elapsed_min - req.excretion.elapsed_min).abs() < 1e-9;
    // An estrogen-loss input on its own supplies a remodeling context.
    // It does not prescribe a second proximal mineral concentration.
    let mut other_bone = req.bone_mineral.clone();
    other_bone.postmenopausal_estrogen_loss = 0.;
    if other_bone.is_engaged()
        || (old.heat_loss.enabled && !synchronized)
        || old.acid_base.enabled
        || old.acid_base.rta_hco3_loss_cl_replace_meq_l != 0.0
    {
        return Err(
            "renal_v2 owns mineral, water and acid outputs. Disable overlapping legacy proxies"
                .into(),
        );
    }
    Ok(())
}
impl RenalInput {
    pub(crate) fn basal() -> Self {
        // Reference preventive water economy: use the pre-existing healthy
        // 1.42 L/day target at GFR 105 as the unstimulated feedback set point.
        // The measured AVP challenge keeps its supplied drive and its own clock.
        let mut r = Self::default();
        let m = mineral(&r);
        let a = acid(&r, m.phosphate);
        let s = salt(&r, &m, &a);
        let osm = 0.105 * (s.na + s.k + s.cl + s.ca + s.mg + m.phosphate
            + 0.0825 + a.nh4 + a.bicarbonate + s.fixed_anions.abs() + 2.);
        let inverse_target = 1.42 * Water::KG_PER_L / (1440. * osm);
        r.endogenous_avp = ((1./90. - inverse_target)/(1./90. - 1./1100.)).clamp(0.,1.);
        r
    }

    pub(crate) fn resting(b: &crate::bone_mineral::BoneMineralOutput) -> Self {
        // The common phosphate substrate is the effective filterable concentration.
        let serum = b.serum_po4_mmol_l;
        let filtered = serum;
        let recovered = filtered * b.json["fgf23_v2"]["trp_pct"].as_f64().unwrap_or(85.) / 100.;
        let m = Mineral {
            serum, iia: recovered * 50. / 86., iic: recovered * 26. / 86.,
            residual: recovered * 10. / 86., phosphate: filtered - recovered,
            ca: b.serum_ca_mmol_l, pth: b.pth_pg_ml, calcitriol: b.calcitriol_pg_ml,
            d24: 0.085 * b.vit_d_25oh_ng_ml,
        };
        Self { active: true, host_minerals: Some(m), d25_ng_ml: b.vit_d_25oh_ng_ml, ..Self::basal() }
    }

    pub(crate) fn validate(&self) -> Result<(), String> {
        if let Some(protocol) = self.dietary_sodium {
            protocol.validate()?;
            if self.postnatal_days.is_some()
                || self.desmopressin.is_some()
                || self.indexed_gfr.is_some()
                || self.gi_bicarbonate_loss_meq_l != 0.
                || self.atp6v1b1_activity != 1.
                || self.slc4a1_renal_activity != 1.
                || self.slc12a1_activity != 1.
                || self.kcnj1_activity != 1.
                || self.slc12a3_activity != 1.
                || self.clcnkb_activity != 1.
                || self.thiazide_block != 0.
                || self.scnn1a_activity != 1.
                || self.scnn1b_gain != 0.
                || self.scnn1g_gain != 0.
                || self.clamp_enac
            {
                return Err("dietary_sodium requires unperturbed adult distal transport".into());
            }
        }
        let unit = |v: &f64| (0.0..=1.0).contains(v);
        if ![
            self.slc34a1_activity,
            self.slc34a3_activity,
            self.kl_activity,
            self.excess_intact_fgf23,
            self.cyp24a1_activity,
            self.cyp27b1_activity,
            self.slc12a1_activity,
            self.kcnj1_activity,
            self.slc12a3_activity,
            self.clcnkb_activity,
            self.tal_alternate_exit,
            self.thiazide_block,
            self.flow_k_reserve,
            self.scnn1a_activity,
            self.scnn1b_gain,
            self.scnn1g_gain,
            self.atp6v1b1_activity,
            self.slc4a1_renal_activity,
            self.slc4a1_erythroid_activity,
            self.avpr2_activity,
            self.avpr2_constitutive,
            self.endogenous_avp,
            self.aqp2_activity,
        ]
        .iter()
        .all(unit)
            || !(0.0..=120.0).contains(&self.d25_ng_ml)
            || !(200.0..=400.0).contains(&self.plasma_osmolality_mosm_kg)
            || !(0.0..=8.0).contains(&self.gi_bicarbonate_loss_meq_l)
            || self
                .postnatal_days
                .is_some_and(|d| !(0.0..=43830.0).contains(&d))
            || self.indexed_gfr.is_some_and(|g| {
                !(0.0..=200.0).contains(&g.ml_min_per_1_73m2) || !(0.10..=3.0).contains(&g.bsa_m2)
            })
            || self
                .desmopressin
                .is_some_and(|d| !(0.0..=4320.0).contains(&d.start_min) || !unit(&d.drive))
        {
            return Err("renal_v2 input outside finite challenge range".into());
        }
        if self.avpr2_activity < 1.0 && self.avpr2_constitutive > 0.0 {
            return Err("separate AVPR2 resistance from constitutive activation".into());
        }
        Ok(())
    }
}

// Steady challenge per litre of filtrate. A fixed external phosphate supply plus
// linear exchange with a buffer meets the single urinary sink. Both apical
// carriers draw on this same filtered amount, including at concurrent losses.
#[derive(Debug, Clone, Copy)]
struct Mineral {
    serum: f64,
    iia: f64,
    iic: f64,
    residual: f64,
    phosphate: f64,
    ca: f64,
    pth: f64,
    calcitriol: f64,
    d24: f64,
}
fn mineral(r: &RenalInput) -> Mineral {
    if let Some(m) = r.host_minerals { return m; }
    let base = Mineral {
        serum:1.10, iia:1.10*0.50, iic:1.10*0.26, residual:1.10*0.10,
        phosphate:1.10*0.14, ca:2.35, pth:36., calcitriol:42., d24:0.085*36.,
    };
    relative_mineral(r, base, 105.)
}

// The challenge alters the filtered load of this host. Retain the same
// illustrative buffer gain and pathway shares. An endogenous FGF23 effect
// already embedded in the starting chemistry must not be imposed twice.
// The response is a sensitivity calculation, not a fitted genotype predictor.
fn relative_mineral(r: &RenalInput, host: Mineral, gfr: f64) -> Mineral {
    let signal = r.kl_activity * r.excess_intact_fgf23;
    let iia = host.iia * r.slc34a1_activity * (1.0 - 0.6 * signal);
    let iic = host.iic * r.slc34a3_activity * (1.0 - 0.6 * signal);
    let residual = host.residual;
    // Express the existing buffer slope (0.4 per reference filtrate)
    // as a clearance, independent of the current urinary flow. Equate
    // GFR * (capacity_change - serum_change) to buffer * serum_change.
    // The choice of 105 mL/min is an adult model convention. This is
    // a sensitivity scenario, not a measured buffer clearance.
    let delta = ((iia - host.iia) + (iic - host.iic)) * (gfr / (gfr + 0.4 * 105.));
    let serum = host.serum + delta;
    let phosphate = serum - (iia + iic + residual);
    let activation = r.cyp27b1_activity * (r.d25_ng_ml / 36.).sqrt()
        * (1. - 1.8 * delta / host.serum) / (1. + 1.4 * signal);
    let calcitriol = if r.clamp_calcitriol {
        42.0
    } else {
        host.calcitriol * activation / (0.32 + 0.68 * r.cyp24a1_activity)
    };
    let d24 = 0.085 * r.d25_ng_ml * r.cyp24a1_activity;
    let ca = host.ca + 0.42 * (((calcitriol - 42.) / 62.).tanh()
        - ((host.calcitriol - 42.) / 62.).tanh());
    let pth = host.pth * (-3.6 * (ca - host.ca)).exp();
    Mineral {
        serum,
        iia,
        iic,
        residual,
        phosphate,
        ca,
        pth,
        calcitriol,
        d24,
    }
}

// Fixed net acid demand normalized to filtration. A single serial capacity
// supplies both proton transfer and basolateral bicarbonate return. The
// erythroid SLC4A1 activity never enters this renal balance.
struct Acid {
    capacity: f64,
    ph: f64,
    nh4: f64,
    titratable: f64,
    bicarbonate: f64,
    net: f64,
    plasma_hco3: f64,
    plasma_cl: f64,
    phosphate_charge: f64,
}
// Reference equivalents per litre of filtrate used by the tubular assay.
// The oral diluting-capacity estimate can read these without running a
// separate assay or creating an additional nitrogen/acid transfer.
pub(crate) const REFERENCE_NH4_MMOL_L: f64 = 0.28;

pub(crate) fn reference_creatinine_mmol_l(male: bool) -> f64 {
    if male { 0.090 } else { 0.075 }
}

fn acid(r: &RenalInput, po4: f64) -> Acid {
    let capacity = r.atp6v1b1_activity.min(r.slc4a1_renal_activity);
    // Protonated phosphate fraction from its second dissociation. Solve the
    // pH corresponding to pump-dependent titration of the filtered buffer.
    let fraction = |ph: f64| 1.0 / (1.0 + 10_f64.powf(ph - 6.8));
    let initial = fraction(7.4);
    let demand = 0.40;
    let nh4 = REFERENCE_NH4_MMOL_L * capacity;
    let bicarbonate = 0.015 + 0.085 * (1.0 - capacity);
    let ph_goal = 5.3 - 0.06 * r.gi_bicarbonate_loss_meq_l;
    let titratable = po4 * capacity * (fraction(ph_goal) - initial);
    let achieved = initial + titratable / po4;
    let ph = 6.8 + ((1.0 - achieved) / achieved).log10();
    let net = nh4 + titratable - bicarbonate;
    // Reference adaptation removes the healthy offset at the same buffer load.
    let reference_net = REFERENCE_NH4_MMOL_L + po4 * (fraction(ph_goal) - initial) - 0.015;
    let retained = (reference_net - net) / demand;
    let loss = 12.0 * (retained * 0.85).tanh() + r.gi_bicarbonate_loss_meq_l;
    Acid {
        capacity,
        ph,
        nh4,
        titratable,
        bicarbonate,
        net,
        plasma_hco3: 24.0 - loss,
        plasma_cl: 104.0 + loss,
        phosphate_charge: 2.0 - achieved,
    }
}

// Na, K and Cl are mmol per litre of filtrate, before multiplication by GFR.
// The matched reference is adapted to the same filtration and input conditions.
struct Salt {
    delivery: f64,
    diet_flux_error: f64,
    nkcc: f64,
    recycle: f64,
    ncc: f64,
    adaptive: f64,
    enac: f64,
    conductance: f64,
    na: f64,
    k: f64,
    cl: f64,
    mg: f64,
    ca: f64,
    serum_mg: f64,
    serum_k: f64,
    maturity: f64,
    renin: f64,
    aldo: f64,
    map: f64,
    k_secreted: f64,
    romk_secreted: f64,
    fixed_anions: f64,
    charge_error: f64,
}
fn salt(r: &RenalInput, m: &Mineral, a: &Acid) -> Salt {
    // Apical NKCC2 uses 1 Na, 1 K and 2 Cl. ROMK returns most of the
    // luminal K. Alternate basolateral Cl exit in TAL is a pre-specified
    // functional input and is never inferred from the urine Ca phenotype.
    let tal_exit = r.clcnkb_activity + (1.0 - r.clcnkb_activity) * r.tal_alternate_exit;
    let k_in = 1.0;
    let recycle_capacity = 30.4 * r.kcnj1_activity;
    let nkcc = (31.0 * r.slc12a1_activity)
        .min(k_in - 0.35 + recycle_capacity)
        .min(31.0 * tal_exit);
    let recycle = (nkcc - 0.60).max(0.0).min(recycle_capacity);
    let k_delivered = k_in + recycle - nkcc;
    let ncc = 7.0 * (r.slc12a3_activity * (1.0 - r.thiazide_block)).min(r.clcnkb_activity);
    let loop_loss = 1.0 - nkcc / 31.0;
    let dct_loss = 1.0 - ncc / 7.0;
    // Compensatory bulk recovery (including greater proximal recovery) is
    // counted separately. The result is an adapted challenge, not an abrupt
    // whole-nephron knockout during an unadapted first pass.
    let adaptive = 0.90 * (31.0 - nkcc) + 0.82 * (7.0 - ncc);
    let cd_na = 42.0 - nkcc - ncc - adaptive;
    let conductance = if r.clamp_enac {
        1.0
    } else {
        r.scnn1a_activity * (1.0 + r.scnn1b_gain.max(r.scnn1g_gain))
    };
    // Single assembled channel with pressure natriuresis and renin feedback.
    // Solve the bounded fixed point on final distal delivery.
    let mut lo = 0.0;
    // Zero conductance has a singleton feasible set. Returning the
    // midpoint of a finite bisection bracket would leak residual uptake.
    let mut hi = if conductance == 0.0 { 0.0 } else { cd_na };
    for _ in 0..52 {
        let uptake = (lo + hi) * 0.5;
        let retained = 1.0 - (cd_na - uptake);
        let aldo_fold = (-1.4 * retained).exp().min(3.0);
        let target = cd_na * (1.0 - (-4_f64.ln() * conductance * (0.75 + 0.25 * aldo_fold)).exp());
        if uptake == target {
            lo = target;
            hi = target;
            break;
        }
        if uptake < target {
            lo = uptake
        } else {
            hi = uptake
        }
    }
    let enac = (lo + hi) * 0.5;
    let na = cd_na - enac;
    let retained = 1.0 - na;
    let renin = 18.0 * (-1.7 * retained).exp();
    let aldo = 120.0 * (-1.4 * retained).exp().min(3.0);
    let map = 92.0 + 14.0 * retained;
    let maturity = r
        .postnatal_days
        .map_or(1.0, |days| -(-days / 21.0).exp_m1());
    // In neonatal ROMK loss, initial secretory failure can precede increased
    // alternate flow-sensitive K secretion. NKCC2 loss alone preserves ROMK.
    let romk_secreted = 0.30 * r.kcnj1_activity * enac / 3.0;
    let k_secreted = romk_secreted
        + r.flow_k_reserve
            * maturity
            * (0.80 * loop_loss + 0.20 * dct_loss + 0.30 * (conductance - 1.0).max(0.0));
    let k = k_delivered + k_secreted;
    // Asymmetric, continuous response to the net K deficit. Early low
    // secretion permits a larger rise than the fall at high secretion.
    let k_imbalance = ((0.70 - k) / 0.29).tanh();
    let serum_k = 4.2 + k_imbalance * (2.4 + 0.95 * k_imbalance);
    let serum_mg = 0.84 - 0.28 * dct_loss - 0.045 * loop_loss;
    let mg = serum_mg * 0.70 * (0.04 + 0.08 * dct_loss + 0.02 * loop_loss);
    // Competing voltage-dependent TAL loss and distal calcium sparing.
    let ca = m.ca
        * 0.55
        * 0.022
        * (1.0 + 3.0 * loop_loss - 0.82 * dct_loss)
        * (1.0 + 0.85 * ((m.calcitriol - 42.0) / 50.0).tanh());
    // Solve electroneutrality with explicit urinary buffer and unmodelled
    // fixed strong ions. Additional counterions accompany large phosphate loads.
    let cations = na + k + 2.0 * (mg + ca) + a.nh4;
    let buffers = a.bicarbonate + m.phosphate * a.phosphate_charge;
    let fixed_anions = 0.40_f64.min(cations - buffers - 0.1);
    let cl = cations - buffers - fixed_anions;
    let charge_error = ((cl + fixed_anions + buffers) - cations).abs();
    Salt {
        delivery: 42.,
        diet_flux_error: 0.,
        nkcc,
        recycle,
        ncc,
        adaptive,
        enac,
        conductance,
        na,
        k,
        cl,
        mg,
        ca,
        serum_mg,
        serum_k,
        maturity,
        renin,
        aldo,
        map,
        k_secreted,
        romk_secreted,
        fixed_anions,
        charge_error,
    }
}

/// Analytic V2 response. Filtered solutes are fixed across the challenge.
/// Drive rises with 15 min onset and decays with 240 min washout. Integrating
/// the response exactly lets the voiding loop use arbitrary time steps.
struct Water {
    osmoles_min: f64,
    basal: f64,
    amplitude: f64,
    start: f64,
    basal_water: f64,
    water_change: f64,
    posm: f64,
}
// The same collecting-duct response time used by the AVPR2 assay.
pub(crate) const DUCT_RESPONSE_MIN: f64 = 15.0;

impl Water {
    const RISE: f64 = 240.0 / 17.0;
    const PEAK: f64 = 15.0 * 2.833213344056216; // 15 ln(17)
    const KG_PER_L: f64 = 0.98;
    fn response(t: f64) -> f64 {
        (-t / 240.0).exp() * -(-t / DUCT_RESPONSE_MIN).exp_m1()
    }
    fn integrated_response(&self, minute: f64) -> f64 {
        let t = (minute - self.start).max(0.0);
        -240.0 * (-t / 240.0).exp_m1() + Self::RISE * (-t / Self::RISE).exp_m1()
    }
    fn mass(&self, minute: f64) -> f64 {
        self.basal_water * minute - self.water_change * self.integrated_response(minute)
    }
    fn at(&self, minute: f64) -> f64 {
        self.basal_water - self.water_change * Self::response((minute - self.start).max(0.0))
    }
    fn snapshot(&self, end: f64) -> Value {
        let water = self.mass(end);
        let osmoles = self.osmoles_min * end;
        let peak = (self.start + Self::PEAK).min(end);
        let response = Self::response((end - self.start).max(0.0));
        let available = water > 0.0 && end > 0.0;
        let osm_cl = self.osmoles_min / self.posm;
        json!({
            "water_kg":water,"osmoles_mosm":osmoles,
            "water_kg_per_l_urine":Self::KG_PER_L,
            "plasma_osmolality_mosm_kg":self.posm,
            "urine_osmolality_mosm_kg":available.then(|| osmoles/water),
            "water_kg_min":available.then(|| water/end),
            "osmolar_clearance_kg_min":available.then_some(osm_cl),
            "free_water_clearance_kg_min":available.then(|| water/end-osm_cl),
            "osmolar_clearance_ml_min":available.then_some(1000.0*osm_cl),
            "free_water_clearance_ml_min":available.then(|| 1000.0*(water/end-osm_cl)),
            "v2_drive":self.basal+self.amplitude*response,
            "baseline_uosm":available.then(||self.osmoles_min/self.basal_water),
            "end_uosm":available.then(||self.osmoles_min/self.at(end)),
            "peak_uosm":available.then(||self.osmoles_min/self.at(peak)),
            "delta_peak_uosm":available.then(||self.osmoles_min/self.at(peak)-self.osmoles_min/self.basal_water),
        })
    }
}
/// Particle flux in mOsm/min. Callers supply their own transported species
/// in mmol/min and the remaining non-overlapping particle flux. Count each
/// dissociated ion once, independent of valence.
pub(crate) fn urinary_particles(solutes: &[f64], other: f64) -> f64 {
    solutes.iter().sum::<f64>() + other
}

fn water(r: &RenalInput, osmoles_min: f64, gradient: f64) -> Water {
    let basal =
        r.avpr2_constitutive + (1.0 - r.avpr2_constitutive) * r.avpr2_activity * r.endogenous_avp;
    let (start, drive) = r
        .desmopressin
        .map_or((0.0, 0.0), |d| (d.start_min, d.drive));
    let amplitude =
        (1.0 - r.avpr2_constitutive) * r.avpr2_activity * (1.0 - r.endogenous_avp) * drive;
    let span = (1.0 / 90.0 - 1.0 / 1100.0) * gradient * r.aqp2_activity;
    Water {
        osmoles_min,
        basal,
        amplitude,
        start,
        basal_water: osmoles_min * (1.0 / 90.0 - span * basal),
        water_change: osmoles_min * span * amplitude,
        posm: r.plasma_osmolality_mosm_kg,
    }
}

// All solutes have a constant input flux during a protocol. One mixed tracer
// measured in minutes of inflow therefore tracks ALL generated solutes through
// every void, even when water flow varies. Initial contents are unlabelled.
pub(crate) struct Collection {
    water: Water,
    interval: f64,
    solutes: [f64; 8],
    bladder_min: f64,
    voided_min: f64,
    result: Value,
}

impl Collection {
    pub(crate) fn new(r: &RenalInput, male: bool, host_gfr: f64, end: f64) -> Self {
        let gfr = r
            .indexed_gfr
            .map_or(host_gfr, |g| g.ml_min_per_1_73m2 * g.bsa_m2 / 1.73);
        let f = gfr / 1000.0;
        let m = mineral(r);
        let a = acid(r, m.phosphate);
        let mut s = salt(r, &m, &a);
        let diet = r.dietary_sodium.map(|p| dietary::run(p, male, gfr, &mut s));
        let cr = reference_creatinine_mmol_l(male);
        let solutes = [s.na, s.k, s.cl, s.ca, s.mg, m.phosphate, cr, a.nh4].map(|x| x * f);
        // Urea and monovalent counterions are included in particle balance.
        let particles =
            urinary_particles(&solutes, f * (a.bicarbonate + s.fixed_anions.abs() + 2.0));
        let w = water(r, particles, 0.55 + 0.45 * s.nkcc / 31.0);
        let litres = w.mass(end) / Water::KG_PER_L;
        let available = litres > 0.0;
        let urine = |rate: f64| available.then(|| rate * f * end / litres);
        let filtered = m.serum;
        let trp = (1.0 - m.phosphate / filtered) * 100.0;
        let phosphate_residual =
            f * end * (filtered - m.iia - m.iic - m.residual - m.phosphate).abs();
        // Non-TAL/DCT chloride recovery includes the proximal and collecting
        // segments. The terminal Cl amount is constrained by charge balance.
        let other_cl = a.plasma_cl - 2.0 * s.nkcc - s.ncc - s.cl;
        let chloride_residual =
            f * end * (a.plasma_cl - (other_cl + 2.0 * s.nkcc + s.ncc + s.cl)).abs();
        // Dietary rates are projected to the nephron's reference capacities.
        // Audit the physical transport amounts before this change of basis.
        let sodium_residual = if diet.is_some() {
            s.diet_flux_error * (end / 1440.)
        } else {
            f * end * (s.delivery - s.nkcc - s.ncc - s.adaptive - s.enac - s.na).abs()
        };
        let k_residual = f * end * (1.0 + s.recycle - s.nkcc + s.k_secreted - s.k).abs();
        let ratio = available.then_some(s.ca / cr);
        let gradient = s.na - 1.0;
        let water_l = w.mass(end);
        let filtered_water_l = f * end;
        let water_reabsorbed_l = filtered_water_l - water_l;
        let mut result = json!({
            "role":"experimental_renal_transport_v1",
            "scope":"Synthetic matched filtration challenge. Serum responses are illustrative steady-state proxies. Timed collection and bladder transfer use the excretion clock.",
            "age_context":match r.postnatal_days {
                Some(d) if d <28.0=>"neonatal",Some(d) if d<6574.5=>"paediatric",_=>"adult_reference"
            },
            "absolute_gfr_ml_min":gfr,
            "filtered_water_kg":filtered_water_l,
            "reabsorbed_water_kg":water_reabsorbed_l,
            "estimated_water_debit_kg":water_l,
            "plasma_creatinine_mmol_l":cr,
            "proximal":{
                "filtered_po4_mmol_min":filtered*f,
                "napi_iia_mmol_min":m.iia*f,"napi_iic_mmol_min":m.iic*f,
                "other_po4_mmol_min":m.residual*f,"urine_po4_mmol_min":m.phosphate*f,
                "serum_po4_mmol_l":m.serum,
                "tmp_gfr_mmol_l":available.then_some(m.iia+m.iic+m.residual),
                "trp_pct":available.then_some(trp),
                "d25_ng_ml":r.d25_ng_ml,"d24_25_ng_ml":m.d24,
                "d25_to_d24_25":(m.d24>0.0).then(||r.d25_ng_ml/m.d24),
                "d24_25_to_d25":(r.d25_ng_ml>0.0).then(||m.d24/r.d25_ng_ml),
                "calcitriol_pg_ml":m.calcitriol,"total_ca_mmol_l":m.ca,"pth_pg_ml":m.pth,
                "filtered_ca_mmol_min":m.ca*0.55*f,
            },
            "salt":{
                "nkcc2_cycles_mmol_min":s.nkcc*f,"romk_recycle_mmol_min":s.recycle*f,
                "tal_cl_exit_mmol_min":2.0*s.nkcc*f,
                "non_tal_dct_cl_reabsorption_mmol_min":other_cl*f,"ncc_mmol_min":s.ncc*f,
                "adaptive_na_mmol_min":s.adaptive*f,"loop_na_in_mmol_min":s.delivery*f,
                "distal_na_delivered_mmol_min":(s.na+s.enac)*f,
                "romk_maturity":s.maturity,"romk_secretion_mmol_min":s.romk_secreted*f,
                "total_k_secretion_mmol_min":s.k_secreted*f,
                "serum_k_mmol_l":s.serum_k,"serum_mg_mmol_l":s.serum_mg,
                "enac_fold":s.conductance,"enac_na_mmol_min":s.enac*f,
                "extra_na_retained_mmol":-gradient*f*end,
                "renin_ng_l":s.renin,"aldosterone_ng_l":s.aldo,"map_mmhg":s.map,
                "counterion_anion_minus_cation_meq_min":s.fixed_anions*f,
            },
            "acid":{
                "distal_capacity":a.capacity,"pump_h_meq_min":(a.nh4+a.titratable)*f,
                "ae1_return_meq_min":(a.nh4+a.titratable)*f,"nh4_meq_min":a.nh4*f,
                "titratable_acid_meq_min":a.titratable*f,"bicarbonate_meq_min":a.bicarbonate*f,
                "net_acid_meq_min":a.net*f,"urine_ph":available.then_some(a.ph),
                "serum_hco3_mmol_l":a.plasma_hco3,"serum_cl_mmol_l":a.plasma_cl,
                "serum_na_mmol_l":140.0,"anion_gap_meq_l":140.0-a.plasma_cl-a.plasma_hco3,
            },
            "water":w.snapshot(end),
            "collection":{
                "start_min":0.0,"end_min":end,"volume_l":litres,
                "urine_ca_mmol_l":urine(s.ca),"urine_creatinine_mmol_l":urine(cr),
                "urine_cl_mmol_l":urine(s.cl),
                "fecl_pct":available.then_some(100.0*s.cl/a.plasma_cl),
                "ca_cr_mmol_mmol":ratio,"ca_cr_mg_mg":ratio.map(|x| x*40.078/113.12),
                "ca_cr_24h_mmol_mmol":if end==1440.0 {ratio} else {None},
            },
            "balance":{
                "phosphate_error_mmol":phosphate_residual,
                "sodium_error_mmol":sodium_residual,
                "chloride_error_mmol":chloride_residual,
                "potassium_error_mmol":k_residual,
                "urinary_charge_error_meq":s.charge_error*f*end,
            }
        });
        if let Some(d) = diet {
            result["salt"]["rate_basis"] = json!("Host-equivalent nephron capacities. Integrated segment fluxes are in dietary_sodium.days.");
            result["dietary_sodium"] = d;
        }
        Self {
            water: w,
            interval: end,
            solutes,
            bladder_min: 0.0,
            voided_min: 0.0,
            result,
        }
    }

    pub(crate) fn produced_ml(&self, minute: f64) -> f64 {
        1000.0 * self.water.mass(minute) / Water::KG_PER_L
    }

    pub(crate) fn mean_ml_min(&self) -> f64 {
        if self.interval > 0.0 {
            self.produced_ml(self.interval) / self.interval
        } else {
            1000.0 * self.water.basal_water / Water::KG_PER_L
        }
    }

    pub(crate) fn advance(&mut self, start_s: f64, end_s: f64, v: f64, out: f64) -> f64 {
        let removed = if v > 0.0 {
            self.bladder_min * (out / v)
        } else {
            0.0
        };
        self.voided_min += removed;
        self.bladder_min += (end_s - start_s) / 60.0 - removed;
        self.produced_ml(end_s / 60.0) - self.produced_ml(start_s / 60.0)
    }

    pub(crate) fn finish(mut self, produced: f64) -> Value {
        let mut residual = 0.0_f64;
        for (name, rate) in ["na", "k", "cl", "ca", "mg", "po4", "creatinine", "nh4"]
            .iter()
            .zip(self.solutes)
        {
            let generated = rate * self.interval;
            let voided = rate * self.voided_min;
            let retained = rate * self.bladder_min;
            residual = residual.max((generated - voided - retained).abs() / generated.max(1.0));
            self.result["collection"]["solute_mmol"][*name] = json!({
                "generated":generated,"voided":voided,"retained":retained
            });
        }
        self.result["balance"]["max_relative_solute_error"] = json!(residual);
        self.result["balance"]["water_error_ml"] =
            json!((self.produced_ml(self.interval) - produced).abs());
        self.result
    }
}

/// Adult constant-diet step, intake excludes non-renal losses. Free access
/// to water, no postural change. The bladder samples the final day's mean
/// rates, it does not simulate weeks of individual voids.
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DietarySodium {
    pub baseline_mmol_day: f64,
    pub intake_mmol_day: f64,
    pub days: u8,
    #[serde(default = "intact")]
    pub anp_gain: f64,
    #[serde(default = "intact")]
    pub ncc_escape_gain: f64,
    #[serde(default = "intact")]
    pub tissue_binding_gain: f64,
    /// Scale only the pressure-dependent change in loop delivery.
    #[serde(default = "intact")]
    pub pressure_gain: f64,
    /// Scale dynamic AngII and endothelial shear tone, retaining basal resistance.
    #[serde(default = "intact")]
    pub arteriolar_gain: f64,
}

fn intact() -> f64 {
    1.
}

impl DietarySodium {
    fn validate(&self) -> Result<(), String> {
        if !(1..=30).contains(&self.days)
            || ![self.baseline_mmol_day, self.intake_mmol_day]
                .iter()
                .all(|x| (10.0..=350.).contains(x))
            || ![
                self.anp_gain,
                self.ncc_escape_gain,
                self.tissue_binding_gain,
                self.pressure_gain,
                self.arteriolar_gain,
            ]
            .iter()
            .all(|x| (0.0..=1.).contains(x))
        {
            return Err(
                "dietary_sodium requires 1..30 days, 10..350 mmol/day and gains in [0,1]".into(),
            );
        }
        Ok(())
    }
}

// A reduction of the closed Hallow loop. Reference Na balance fixes CD
// permeability once, before either diet is applied. The complete, stiff
// SNGFR, AVP and RAAS equations remain in sim/kidney/hallow2017.py.
// Dynamics use hours, L and mmol. No observation enters these equations.
pub(crate) mod dietary {
    use super::*;
    pub(crate) const BV_SHARE: f64 = (0.112 * 5.) / (0.214 * 15.);
    /// Adult reference blood volume (L) of the reduced loop.
    pub(crate) const fn blood_volume_l(male: bool) -> f64 {
        if male { 5.25 } else { 4.41 }
    }
    /// First-order relaxation time (h) of the venous accommodation and of
    /// the adapted angiotensin tone.
    pub(crate) const VASCULAR_ADAPTATION_H: f64 = 36.;
    const DT: f64 = 0.25;
    const STEPS: usize = 96;
    const KD: f64 = 0.47 / (85. / 360.44);
    const NOMINAL: f64 = 100.;
    // Illustrative reference-site capacity and marginal slope. Neither
    // can be identified from an intake-minus-urine series alone.
    const SITES: f64 = 600.;
    const BUFFER: f64 = 4.;

    // First-order log RVR elasticity at the Hallow operating point.
    // AT1 sigmoids have slope scale * 16.63 / (4 * 7) per unit of
    // normalized AT1. The outer resistance sigmoids contribute 3/4.
    // Weight preafferent + afferent and efferent responses by their
    // reference pressure drops (hallow2017.nominal_params, mmHg).
    const VENOUS: f64 = 4.;
    const RVR_AT1: f64 = 0.75 * 16.63 / (4. * 7.)
        * ((93. - 59.18518518518519) * 0.5 + (59.18518518518519 - 7.959176032804876) * 0.3)
        / (93. - VENOUS);

    #[derive(Clone, Copy)]
    struct OperatingPoint {
        map: f64,
        log_r: f64,
        at: f64,
    }

    #[derive(Clone, Copy)]
    struct Host {
        bv: f64,
        gfr: f64,
        diet: DietarySodium,
        operating_point: Option<OperatingPoint>,
    }
    #[derive(Clone, Copy)]
    struct State {
        // Mobile volume-equivalent inventory relative to normal salt intake.
        mobile: f64,
        bound: f64,
        matrix_l: f64,
        accommodated_l: f64,
        at: f64,
        tone: f64,
        zona: f64,
        sensitivity: f64,
        capacity: f64,
        md_flow: f64,
        ncc_loss: f64,
        reserve: f64,
    }
    #[derive(Clone, Copy)]
    struct Flux {
        urine: f64,
        gfr: f64,
        map: f64,
        co: f64,
        svr: f64,
        anp: f64,
        stretch: f64,
        aldo: f64,
        pra: f64,
        occ: f64,
        ncc: f64,
        enac: f64,
        delivery: f64,
        log_r: f64,
        pressure_ratio: f64,
    }
    fn relax(x: f64, desired: f64, h: f64) -> f64 {
        x + (desired - x) * -(-DT / h).exp_m1()
    }
    fn adrenal(at: f64) -> f64 {
        // Hollenberg 1974 response contrast used by kidney_l1 (PMID 4365595).
        let power = ((0.32_f64 / 0.13 - 0.406) / 0.594).ln() / 1.62_f64.ln();
        0.406 + 0.594 * at.powf(power)
    }
    fn occupancy(aldo: f64) -> f64 {
        (KD + 1.) * aldo / (KD + aldo)
    }
    pub(crate) fn angiotensin(volume: f64, anp: f64) -> f64 {
        // Compress the fast renin/AT1 negative feedback by the local
        // log elasticity. Increased volume suppresses renin secretion.
        ((-1.15 * volume).exp() / (1. + 0.10 * anp)).powf(2. / 3.)
    }
    /// Venous recruitment, ANP, angiotensin and shear tone of the systemic
    /// vascular bed for one salt-volume state. The only owner of this law:
    /// the reduced daily loop below and the integrated bus both call it.
    #[derive(Clone, Copy)]
    pub(crate) struct Vascular {
        pub stretch: f64,
        pub anp: f64,
        pub fill: f64,
        pub venous: f64,
        pub log_r: f64,
        pub sar: f64,
    }
    pub(crate) fn vascular(
        bv: f64,
        volume: f64,
        accommodated_l: f64,
        at: f64,
        tone: f64,
        anp_gain: f64,
        tone_gain: f64,
        tonic: f64,
    ) -> Vascular {
        let stretch = (BV_SHARE * (volume - accommodated_l) / bv).max(0.);
        let recruitment = stretch / (0.30 + stretch);
        let anp = anp_gain * 2. * (12. * stretch).tanh();
        // Below the accommodated venous volume the stressed pool
        // unloads, limiting return despite increased arteriolar tone.
        // Above it parallel recruitment already supplies this effect.
        let unloading = (BV_SHARE * (volume - accommodated_l) / bv).min(0.);
        let fill = (1. + BV_SHARE * volume / (12. * (212. / 31.))) * (unloading / 0.30).exp();
        let ang = tone_gain * 0.05 * (at - tone) + (1. - tone_gain) * tonic;
        let venous = 3.4 / (1. + recruitment);
        let reference_sar = 15.2 / (1. + recruitment);
        let gain = tone_gain * 1.2 / (1. + at);
        let mut log_r = ang;
        for _ in 0..5 {
            let r = reference_sar * log_r.exp();
            let resistance = 8. * venous + r;
            let flow = fill * 42.4 / resistance;
            let shear = 2. * (flow - 1.) / (flow + 1.);
            let slope = 1. - gain * 4. * flow / (1. + flow).powi(2) * r / resistance;
            let correction = (log_r - ang + gain * shear) / slope.max(0.25);
            log_r -= correction;
            if correction.abs() < 1e-12 {
                break;
            }
        }
        let sar = reference_sar * log_r.exp();
        Vascular { stretch, anp, fill, venous, log_r, sar }
    }
    impl Host {
        fn flux(&self, s: State) -> Flux {
            let volume = s.mobile / 140.;
            let (tone_gain, tonic) = self.operating_point
                .map_or((1., 0.), |x| (self.diet.arteriolar_gain, x.log_r));
            let Vascular { stretch, anp, fill, venous, log_r, sar } = vascular(
                self.bv, volume, s.accommodated_l, s.at, s.tone, self.diet.anp_gain, tone_gain, tonic,
            );
            let co = self.bv * fill * 42.4 / (8. * venous + sar);
            let svr = (sar + venous) * 5. / self.bv;
            // Net filtration after autoregulation. Loss of efferent tone
            // competes with ANP-mediated afferent dilation (PMID 9458830).
            let gfr = self.gfr * (1. + 0.03 * (s.at - 1.) + 0.05 * anp);
            let aldo = s.sensitivity * (0.9 + 0.10 * s.at) / (1. + 0.15 * anp);
            let occ = occupancy(aldo);
            // Loop outflow (11 mmol/L of filtrate at rest) feeds NCC then
            // ENaC in series. The MR response changes permeability rather
            // than adding a separate urinary sodium source.
            // Postglomerular pressure above venous pressure scales with
            // (MAP - Pv) / RVR. In the intact 0.20 AT1 reduction the
            // vascular term is already included. Remove just that share
            // when clamping the pressure signal. Keep the direct tubular
            // response, endocrine feedback and GFR operative throughout.
            let gain = self.diet.pressure_gain;
            let (gradient, vascular) = self.operating_point.map_or((1., 0.), |x| {
                (
                    1. + gain * (co * svr - x.map) / (x.map - VENOUS),
                    RVR_AT1 * (x.at - s.at),
                )
            });
            let pressure_ratio = gradient * (gain * vascular).exp();
            let delivery = 11. * (0.20 * (1. - s.at) - (1. - gain) * vascular).exp() * gradient;
            let ncc = delivery * (1. - (4_f64 / 11.).powf(0.5 + 0.5 * occ)) * (1. - s.ncc_loss);
            // Count the larger of acute suprabasal MR recruitment and the
            // still resident induced ENaC pool. No duplicate transport.
            let perm = occ + (s.reserve - (occ - 1.).max(0.)).max(0.);
            let escape = NOMINAL / (4. * self.gfr * 1.44);
            // Depletion blunts ANP natriuresis but not the endocrine
            // response (PMID 2943757). Reserve decays with channel turnover.
            let enac =
                (delivery - ncc) * (1. - escape.powf(perm)) / (1. + 0.04 * anp / (1. + s.reserve));
            let urine = (delivery - ncc - enac) * gfr * 1.44;
            Flux {
                urine,
                gfr,
                map: co * svr,
                co,
                svr,
                anp,
                stretch,
                aldo,
                pra: 1.296 * s.at.powf(1.5),
                occ,
                ncc,
                enac,
                delivery,
                log_r,
                pressure_ratio,
            }
        }
        fn start(&self) -> State {
            // Solve U_Na(V)=intake at equilibrium, rather than assuming
            // everyone started on a nominal diet or carrying a warm-up drift.
            let equilibrium = |volume: f64| {
                let at = angiotensin(volume, 0.);
                let zona = adrenal(at);
                let occ = occupancy(zona * (0.9 + 0.10 * at));
                State {
                    mobile: 140. * volume,
                    bound: 0.,
                    matrix_l: volume,
                    accommodated_l: volume,
                    at,
                    tone: at,
                    zona,
                    sensitivity: zona,
                    capacity: zona,
                    md_flow: self.gfr / 1000.
                        * (1. + 0.03 * (at - 1.))
                        * 11.
                        * (0.20 * (1. - at)).exp(),
                    ncc_loss: 0.,
                    reserve: (occ - 1.).max(0.),
                }
            };
            let (mut lo, mut hi) = (-2., 6.);
            for _ in 0..60 {
                let v = 0.5 * (lo + hi);
                if self.flux(equilibrium(v)).urine < self.diet.baseline_mmol_day {
                    lo = v;
                } else {
                    hi = v;
                }
            }
            equilibrium(0.5 * (lo + hi))
        }
        // Relative to the reference mobile interstitial inventory, half
        // occupancy at rest and a marginal binding ratio of four imply a
        // symmetric finite-site isotherm. Only incremental sites can load.
        fn sites(&self, s: &State) -> (f64, f64) {
            let cap = SITES * self.diet.tissue_binding_gain;
            if cap == 0. {
                return (0., 0.);
            }
            let occupied = |v: f64| 0.5 * cap * (1. + (2. * BUFFER * (1. - BV_SHARE) * v / SITES).tanh());
            let prior = occupied(140. * s.matrix_l);
            (prior, (occupied(s.mobile) - prior).max(0.))
        }
        fn advance(&self, s: &mut State, f: Flux) {
            let volume = s.mobile / 140.;
            let cap = SITES * self.diet.tissue_binding_gain;
            let (_, target) = self.sites(s);
            // Only recruitment of new sites slows the matrix reference.
            // Do not impose the full buffer delay on an adapted diet.
            let retardation = if cap > 0. { BUFFER * target / cap } else { 0. };
            // The matrix is driven by the free pool that binding depletes.
            // Convert the closed-compartment relaxation time to a flux
            // coefficient via d(free + bound)/d(free).
            let local = (2. * BUFFER * (1. - BV_SHARE) * s.mobile / SITES).tanh();
            let slope = BUFFER * self.diet.tissue_binding_gain * (1. - BV_SHARE) * (1. - local * local);
            let bind_hours = if target > s.bound { 6. * (1. + slope) } else { 168. };
            let bound = relax(s.bound, target, bind_hours);
            // Binding is a pure transfer. Only the mobile increment
            // recruits water under the isotonic free-drinking assumption.
            s.bound = bound;
            s.matrix_l = relax(s.matrix_l, volume, 168. * (1. + retardation));
            s.accommodated_l = relax(s.accommodated_l, volume, VASCULAR_ADAPTATION_H);
            s.tone = relax(s.tone, s.at, VASCULAR_ADAPTATION_H);
            let target = adrenal(s.at);
            let drive = target.min(s.zona);
            s.zona = relax(s.zona, target, 12.);
            // Recently activated steroidogenesis responds quickly to
            // withdrawal. Established enzyme capacity involutes more slowly.
            // Both components belong to the same pool. The 36 h prior
            // is an assumption, not a measured human decay constant.
            // Only acquired, suprabasal capacity involutes slowly. Basal
            // secretion responds to withdrawal on the fast adrenal clock.
            let established = (s.capacity.min(s.sensitivity) - drive.max(1.)).max(0.);
            s.capacity = relax(s.capacity, s.sensitivity, 72.);
            if drive > s.sensitivity {
                s.sensitivity = relax(s.sensitivity, drive, 72.);
            } else {
                s.sensitivity = relax(s.sensitivity - established, drive, 6.)
                    + relax(established, 0., 36.);
            }
            s.ncc_loss = relax(
                s.ncc_loss,
                0.25 * self.diet.ncc_escape_gain * (12. * f.stretch).tanh(),
                24.,
            );
            s.reserve = relax(s.reserve, (f.occ - 1.).max(0.), 120.);
            // Local delivery signal relative to adapted AT1 tone. The
            // basal pressure/volume curve already includes tonic feedback.
            // Use only the transient deviation in loop flow (mmol/min).
            let reference =
                self.gfr / 1000. * (1. + 0.03 * (s.tone - 1.)) * 11. * (0.20 * (1. - s.tone)).exp();
            // Raw Na delivery is not the sensor. Use the fractional
            // change in saturating chloride occupancy, scaled to the
            // adapted flow. Same 35 mmol/L affinity as nephron_segments,
            // with a nominal ~60 mmol/L lumen for the adult reduction.
            let luminal_cl = 60. * s.md_flow / reference;
            let sensed_delta = (s.md_flow - reference) * 35. / (35. + luminal_cl);
            let md_gain = (-3. * sensed_delta).tanh();
            s.md_flow = relax(s.md_flow, f.gfr * f.delivery / 1000., 1.);
            let target_at = angiotensin(volume, f.anp) * (md_gain * 2. / 3.).exp();
            s.at = relax(s.at, target_at, 0.5);
        }
    }

    // Compensated accumulation for independent input and output ledgers.
    #[derive(Default)]
    struct Sum {
        value: f64,
        error: f64,
    }
    impl Sum {
        fn add(&mut self, v: f64) {
            let y = v - self.error;
            let t = self.value + y;
            self.error = (t - self.value) - y;
            self.value = t;
        }
    }

    pub(super) fn run(diet: DietarySodium, male: bool, gfr: f64, salt: &mut Salt) -> Value {
        let mut host = Host {
            bv: blood_volume_l(male),
            diet,
            gfr,
            operating_point: None,
        };
        let mut state = host.start();
        let base = host.flux(state);
        let initial = state.mobile;
        let initial_sites = host.sites(&state).0;
        host.operating_point = Some(OperatingPoint {
            map: base.map,
            log_r: base.log_r,
            at: state.at,
        });
        let mut urine = Sum::default();
        let mut mobile_change = Sum::default();
        let mut days = Vec::with_capacity(diet.days as usize);
        let mut worst = 0_f64;
        for day in 1..=diet.days {
            let mut mean = Sum::default();
            let mut rates = [Sum::default(), Sum::default(), Sum::default()];
            let mut mid = base;
            for tick in 0..STEPS {
                let f = host.flux(state);
                if tick == STEPS / 2 {
                    mid = f;
                }
                let excreted = f.urine / STEPS as f64;
                mean.add(excreted);
                urine.add(excreted);
                for (r, x) in rates.iter_mut().zip([f.delivery, f.ncc, f.enac]) {
                    r.add(x * f.gfr * 1.44 / STEPS as f64);
                }
                let net = (diet.intake_mmol_day - f.urine) / STEPS as f64;
                let bound = state.bound;
                host.advance(&mut state, f);
                mobile_change.add(net - (state.bound - bound));
                state.mobile = initial + mobile_change.value;
            }
            let rates = rates.map(|v| v.value);
            let end = host.flux(state);
            let mobile = state.mobile - initial;
            let intake = f64::from(day) * diet.intake_mmol_day;
            let residual = intake - urine.value - mobile - state.bound;
            worst = worst.max(residual.abs());
            let pct = |a: f64, b: f64| 100. * (a / b - 1.);
            days.push(json!({
                "ncc_mmol_day":rates[1], "enac_mmol_day":rates[2],
                "loop_outflow_mmol_day":rates[0],
                "day":day,"intake_cumulative_mmol":intake,"urine_cumulative_mmol":urine.value,
                "pressure_delivery_ratio":mid.pressure_ratio,"arteriolar_log_tone":mid.log_r,
                "binding_target_mmol":host.sites(&state).1,"enac_reserve":state.reserve,
                "urine_na_mmol_day":mean.value,"balance_error_mmol":residual,
                "retained_mmol":mobile+state.bound,"mobile_delta_mmol":mobile,
                "tissue_delta_mmol":state.bound,"water_delta_l":mobile/140.,
                "blood_delta_l":BV_SHARE*mobile/140.,"isf_delta_l":(1.-BV_SHARE)*mobile/140.,
                "anp_fold":1.+end.anp,"ncc_escape_fraction":state.ncc_loss,
                "gfr_ml_min":end.gfr,"pra_ng_ml_h":end.pra,"aldo_pg_ml":85.*end.aldo,
                "map_mmhg":mid.map,"co_l_min":mid.co,"svr_mmhg_min_l":mid.svr,
                "map_change_pct":pct(mid.map,base.map),"co_change_pct":pct(mid.co,base.co),
                "svr_change_pct":pct(mid.svr,base.svr)
            }));
            if day == diet.days {
                // Convert final-day integrated segment rates to the existing
                // collection's host-GFR basis. Replace the distal Na/Cl
                // budget once. No extra bladder water or second Na debit.
                salt.diet_flux_error = (rates[0] - rates[1] - rates[2] - mean.value).abs();
                let na = mean.value / (1.44 * gfr);
                let cl = salt.cl + na - salt.na;
                salt.cl = cl.max(0.1);
                salt.fixed_anions += cl - salt.cl;
                salt.na = na;
                // The downstream sex-specific nephron scales a nominal
                // 11 -> 4 lumen to 15 -> 5 for the female reference. Supply
                // equivalent capacities on its reference basis. Applying
                // the sex multiplier to absolute rates instead would create
                // or destroy sodium. Preserve modelled fractional extraction
                // at NCC and the integrated molar outflow at the CD.
                let (distal, cd) = if male { (11_f64, 4_f64) } else { (15., 5.) };
                // Respect the same post-loop chloride ceiling as
                // nephron_segments. The upstream Cl load is plasma Cl
                // minus proximal NaCl and loop transport, with 20.4 +
                // 2.4 mmol/L of bicarbonate and non-Cl anions spared.
                let other_anions = 0.15 * (98. - 20.4);
                let distal_cl = 104. - (140. - distal - 20.4 - other_anions) - 0.6 + 2.4;
                let extraction = (rates[1] / rates[0])
                    .min((distal_cl - salt.cl).max(0.) / distal)
                    .min(1. - na / distal);
                let lumen = distal * (1. - extraction);
                let flow_gain = (1. + 0.65 * ((lumen - cd) / 7.).clamp(0., 1.)).min(lumen / cd);
                salt.ncc = extraction * distal * 7. / (distal - cd);
                salt.enac = (lumen - na).max(0.) * 3. / ((cd - 1.) * flow_gain);
                salt.adaptive = 0.;
                salt.delivery = salt.nkcc + salt.ncc + salt.enac + na;
                salt.renin = 18. * end.pra / 1.296;
                salt.aldo = 85. * end.aldo;
                salt.map = mid.map;
            }
        }
        json!({"model":"adult_reduced_salt_balance_v1",
            "scope":"Illustrative constant diet, free water, unchanged posture. Local pressures at noon. Final-day mean transport feeds collection. No whole-body pressure override.",
            "baseline_mmol_day":base.urine,"baseline_gfr_ml_min":base.gfr,
            "baseline_matrix_occupied_mmol":initial_sites,"baseline_arteriolar_log_tone":base.log_r,
            "baseline_pra_ng_ml_h":base.pra,"baseline_aldo_pg_ml":base.aldo*85.,
            "max_abs_balance_error_mmol":worst,"days":days})
    }
}

#[cfg(test)]
mod dietary_tests {
    use super::*;
    fn run(male: bool, baseline: f64, load: f64, gains: [f64; 3]) -> Value {
        challenge(male, baseline, load, [gains[0], gains[1], gains[2], 1., 1.])
    }
    fn challenge(male: bool, baseline: f64, load: f64, gains: [f64; 5]) -> Value {
        let diet = DietarySodium {
            baseline_mmol_day: baseline,
            intake_mmol_day: load,
            days: 7,
            anp_gain: gains[0],
            ncc_escape_gain: gains[1],
            tissue_binding_gain: gains[2],
            pressure_gain: gains[3],
            arteriolar_gain: gains[4],
        };
        let r = RenalInput {
            active: true,
            dietary_sodium: Some(diet),
            ..RenalInput::default()
        };
        r.validate().unwrap();
        let mut x = Collection::new(&r, male, if male { 105. } else { 90. }, 1440.);
        let w = x.advance(0., 86400., 0., 0.);
        let v = x.finish(w);
        let y = &v["dietary_sodium"];
        assert!(y["max_abs_balance_error_mmol"].as_f64().unwrap() < 1e-12);
        assert!(
            (y["days"][6]["urine_na_mmol_day"].as_f64().unwrap()
                - v["collection"]["solute_mmol"]["na"]["generated"]
                    .as_f64()
                    .unwrap())
            .abs()
                < 1e-12
        );
        y.clone()
    }
    #[test]
    fn conditioning_and_matched_feedback_clamps() {
        for male in [true, false] {
            let sites = |diet| {
                challenge(male, diet, diet, [1.; 5])["baseline_matrix_occupied_mmol"]
                    .as_f64().unwrap()
            };
            assert!(sites(30.) < sites(100.) && sites(100.) < sites(200.));
            for before in [30., 100.] {
                let full = challenge(male, before, 250., [1.; 5]);
                for i in 0..5 {
                    let mut gains = [1.; 5];
                    gains[i] = 0.;
                    let null = challenge(male, before, before, gains);
                    let off = challenge(male, before, 250., gains);
                    assert_eq!(off["baseline_pra_ng_ml_h"], full["baseline_pra_ng_ml_h"]);
                    assert_eq!(off["baseline_aldo_pg_ml"], full["baseline_aldo_pg_ml"]);
                    for day in null["days"].as_array().unwrap() {
                        assert!(day["retained_mmol"].as_f64().unwrap().abs() < 1e-9);
                    }
                    assert_ne!(full["days"][2]["urine_na_mmol_day"], off["days"][2]["urine_na_mmol_day"]);
                    if i == 3 {
                        assert_eq!(off["days"][2]["pressure_delivery_ratio"], 1.);
                    }
                    if i == 4 {
                        assert_eq!(off["days"][2]["arteriolar_log_tone"], off["baseline_arteriolar_log_tone"]);
                    }
                }
            }
        }
    }

    #[test]
    fn low_salt_adrenal_kinetics() {
        for male in [true, false] {
            let a = run(male, 200., 10., [1.; 3]);
            let b = run(male, 203., 65., [1.; 3]);
            let base = a["baseline_aldo_pg_ml"].as_f64().unwrap();
            let ratio = |day: usize| a["days"][day - 1]["aldo_pg_ml"].as_f64().unwrap() / base;
            let slope = (b["days"][6]["pra_ng_ml_h"].as_f64().unwrap()
                - b["baseline_pra_ng_ml_h"].as_f64().unwrap())
                / 1.38;
            assert!(
                b["days"][4]["aldo_pg_ml"].as_f64().unwrap()
                    < b["days"][3]["aldo_pg_ml"].as_f64().unwrap()
            );
            assert!(ratio(1) < 1.30 && (1.44..=3.24).contains(&ratio(2)));
            assert!((0.47..=2.18).contains(&slope));
        }
    }
    #[test]
    fn reference_and_transfers() {
        for male in [true, false] {
            for gains in [[1.; 3], [0., 1., 1.], [1., 0., 1.], [1., 1., 0.]] {
                let r = run(male, 100., 100., gains);
                assert!(r["days"][6]["retained_mmol"].as_f64().unwrap().abs() < 1e-9);
                for (a, b) in [(30., 250.), (100., 275.), (203., 65.), (200., 10.)] {
                    let y = run(male, a, b, gains);
                    let d = &y["days"][6];
                    let retained = d["retained_mmol"].as_f64().unwrap();
                    assert!(retained * (b - a) > 0.);
                    if gains[2] == 0. {
                        assert_eq!(d["tissue_delta_mmol"], 0.);
                    }
                    if gains[1] == 0. {
                        assert_eq!(d["ncc_escape_fraction"], 0.);
                    }
                    if gains[0] == 0. {
                        assert_eq!(d["anp_fold"], 1.);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_activity_bounds_and_serial_owners() {
        for tal in [0.0, 0.5, 1.0] {
            for distal in [0.0, 0.5, 1.0] {
                for loss in [0.0, 0.5, 1.0] {
                    for gain in [0.0, 1.0] {
                        let r = RenalInput {
                            active: true,
                            slc34a1_activity: loss,
                            slc34a3_activity: loss,
                            cyp24a1_activity: loss,
                            slc12a1_activity: tal,
                            kcnj1_activity: distal,
                            slc12a3_activity: distal,
                            clcnkb_activity: loss,
                            scnn1g_gain: gain,
                            atp6v1b1_activity: loss,
                            slc4a1_renal_activity: distal,
                            gi_bicarbonate_loss_meq_l: 8.0,
                            ..Default::default()
                        };
                        r.validate().unwrap();
                        let m = mineral(&r);
                        let a = acid(&r, m.phosphate);
                        let s = salt(&r, &m, &a);
                        assert!((m.serum - m.iia - m.iic - m.residual - m.phosphate).abs() < 1e-12);
                        assert!(a.plasma_hco3 > 0.0 && a.capacity == loss.min(distal));
                        assert!((s.na + s.nkcc + s.ncc + s.enac + s.adaptive - 42.0).abs() < 1e-12);
                        assert!(s.cl >= 0.0 && s.k >= 0.0 && s.na >= 0.0 && s.charge_error < 1e-12);
                        assert!(s.recycle <= s.nkcc && s.nkcc <= 31.0 * tal);
                    }
                }
            }
        }
    }

    #[test]
    fn absent_alpha_has_exactly_zero_enac_flux() {
        let r = RenalInput {
            scnn1a_activity: 0.0,
            scnn1b_gain: 1.0,
            scnn1g_gain: 1.0,
            ..Default::default()
        };
        let m = mineral(&r);
        assert_eq!(salt(&r, &m, &acid(&r, m.phosphate)).enac, 0.0);
    }

    #[test]
    fn integrated_challenge_matches_midpoint_quadrature() {
        let r = RenalInput {
            endogenous_avp: 0.0,
            desmopressin: Some(Challenge {
                start_min: 45.0,
                drive: 1.0,
            }),
            ..Default::default()
        };
        let w = water(&r, 0.6, 1.0);
        let quadrature = (0..144000)
            .map(|i| w.at((i as f64 + 0.5) * 0.01) * 0.01)
            .sum::<f64>();
        assert!((w.mass(1440.0) - quadrature).abs() < 3e-9);
        assert_eq!(w.mass(45.0), w.basal_water * 45.0);
        assert!(w.at(90.0) < w.at(45.0));
        assert!(w.at(90.0) < w.at(1440.0));
    }
}

/// A typed nephron intervention owns its proximal chemistry. Reuse its
/// mass balance in bone rather than retaining a second phosphate estimate.
pub(crate) fn couple_challenge(r: &mut RenalInput, b: &mut crate::bone_mineral::BoneMineralOutput,
    host_gfr: f64, bone: &crate::bone_mineral::BoneMineralInput) -> Result<(),String> {
    if r.dietary_sodium.is_some() && !(60.0..=180.).contains(&host_gfr) {
        return Err(
            "dietary_sodium requires preserved adult host filtration (60..180 mL/min)".into(),
        );
    }
    // Distal-only perturbations cannot change proximal chemistry.
    if r.slc34a1_activity == 1. && r.slc34a3_activity == 1.
        && r.kl_activity * r.excess_intact_fgf23 == 0.
        && r.cyp24a1_activity == 1. && r.cyp27b1_activity == 1.
        && !r.clamp_calcitriol && r.d25_ng_ml == 36. && r.indexed_gfr.is_none() {
        r.host_minerals = RenalInput::resting(b).host_minerals;
        return Ok(());
    }
    let host = RenalInput::resting(b).host_minerals.ok_or("missing host minerals")?;
    let fg = &mut b.json["fgf23_v2"];
    let signal = fg["endocrine_signal"].as_f64().unwrap_or(0.);
    if signal > 0. && r.excess_intact_fgf23 != 0. {
        return Err("duplicate FGF23 input".into());
    }
    let gfr = r.indexed_gfr.map_or(host_gfr, |g| g.ml_min_per_1_73m2*g.bsa_m2/1.73);
    // This buffer is expressed per reference adult. Compare concentration
    // responses per reference area, then integrate actual amounts with the
    // absolute filtration above. Area scaling remains a model assumption.
    let relative = r.indexed_gfr.map_or(host_gfr, |g| g.ml_min_per_1_73m2);
    let mut m = relative_mineral(r, host, relative);
    let ckd = ((65. - relative.clamp(5.,160.)).max(0.) / 55.).clamp(0.,1.);
    // Reconstruct the host's other calcium drivers from its own resting
    // observation. The CYP27B1 null therefore has one consequence however
    // it enters the model. Avoid adding the chronic deficit twice.
    let feedback = |po4, calcitriol, offset, rise| crate::bone_mineral::calcium_feedback(
        bone, true, ckd, po4, calcitriol, offset, rise);
    let background = host.ca - feedback(host.serum, host.calcitriol, 0., 0.).0;
    let surplus = |d: f64| 0.42 * ((d - 42.).max(0.) / 62.).tanh();
    (m.ca,m.pth) = feedback(m.serum, m.calcitriol, background, surplus(m.calcitriol)-surplus(host.calcitriol));
    r.host_minerals = Some(m);
    if r.excess_intact_fgf23 > 0. {
        fg["exogenous_excess_01"] = json!(r.excess_intact_fgf23);
        fg["input_scope"] = json!("External signal challenge. The endogenous intact pool excludes this input.");
    }
    fg["endocrine_signal"] = json!(signal.max(r.kl_activity * r.excess_intact_fgf23));
    fg["renal_membrane_klotho_competence"] = json!(bone.renal_challenge.renal_membrane_klotho_competence);
    fg["filtered_po4_mmol_day"] = json!(m.serum*gfr*1.44);
    fg["reabsorbed_po4_mmol_day"] = json!((m.serum-m.phosphate)*gfr*1.44);
    fg["urinary_po4_mmol_day"] = json!(m.phosphate*gfr*1.44);
    fg["trp_pct"] = json!((gfr > 0.).then(||100.*(1.-m.phosphate/m.serum)));
    b.serum_ca_mmol_l = m.ca;
    b.serum_po4_mmol_l = m.serum;
    b.calcitriol_pg_ml = m.calcitriol;
    b.vit_d_25oh_ng_ml = r.d25_ng_ml;
    b.pth_pg_ml = m.pth;
    b.json["serum_ca_mmol_l"] = json!(m.ca);
    b.json["serum_po4_mmol_l"] = json!(m.serum);
    b.json["calcitriol_pg_ml"] = json!(m.calcitriol);
    b.json["vit_d_25oh_ng_ml"] = json!(r.d25_ng_ml);
    b.json["pth_pg_ml"] = json!(m.pth);
    b.refresh_renal_pth_response();
    Ok(())
}
