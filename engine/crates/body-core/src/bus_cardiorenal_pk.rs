//! Owner 2 of the adult conservation bus. Constitutive rates, with no
//! private patient state. The integrator supplies drug-site inhibition,
//! splits exposure changes, installs the renal observation at each
//! algebraic solve, then projects PK from the *committed* observation.
//! Stage 0's four-iteration exchange solve needs subcycling under load.
//! The tests use at most 3.6 s per accepted step. Split on exposure or
//! insult boundaries and retry a rejected step on a smaller interval.
//!
//! Reduced, illustrative hypotheses. Hallow & Gebremichael (2017,
//! doi:10.1002/psp4.12178), Hu et al. (PMIDs 34169242, 35153824) and
//! Hallow et al. (PMID 29024278) motivate structure and directions.
//! Model priors below are neither individual measurements nor dose advice.

use crate::conservation_bus::*;
use crate::bus_mineral_electrolytes as mineral;
use crate::systemic_homeostasis_t2::drink::Law as OralLaw;
use serde::{Deserialize, Serialize};

/// Fractional effects at target sites, not doses or plasma concentrations.
/// The caller supplies constant effects over a step and an absolute insult
/// onset on the existing bus clock. Injury is a continuing insult.
#[derive(Debug, Default, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CardiorenalDrive {
    // Derived only from the signed oral source. Never an input override.
    #[serde(skip)]
    pub(crate) oral_law: OralLaw,
    #[serde(skip_serializing_if = "mineral::Supply::empty")]
    pub mineral_supply: mineral::Supply,
    #[serde(skip_deserializing, skip_serializing_if = "mineral::Signals::empty")]
    pub(crate) mineral_signals: mineral::Signals,
    pub furosemide: f64,
    pub empagliflozin: f64,
    pub diclofenac: f64,
    pub lisinopril: f64,
    pub spironolactone: f64,
    /// Direct fractional blockade of electrogenic distal sodium uptake.
    #[serde(skip_serializing_if = "no_block")]
    pub amiloride: f64,
    pub injury_severity: f64,
    pub injury_onset_h: f64,
}

fn no_block(x: &f64) -> bool {
    *x == 0.
}

impl CardiorenalDrive {
    pub fn validate(&self) -> Result<(), String> {
        self.mineral_supply.validate()?;
        for v in [
            self.furosemide,
            self.empagliflozin,
            self.diclofenac,
            self.lisinopril,
            self.spironolactone,
            self.amiloride,
            self.injury_severity,
        ] {
            if !(0.0..=1.).contains(&v) {
                return Err("cardiorenal effect outside [0,1]".into());
            }
        }
        if !self.injury_onset_h.is_finite() || self.injury_onset_h < 0. {
            return Err("invalid renal injury onset".into());
        }
        Ok(())
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub struct Module {
    pub drive: CardiorenalDrive,
}

// Same reference efferent protein concentration convention for both
// bodies. Basal whole-kidney filtration is 105 mL/min on this bus.
const GFR0: f64 = 105.;
const P_GC0: f64 = 55.;
const BOWMAN0: f64 = 15.;
const NA0: f64 = 140.;

const LYMPH_RESERVE_L_H: f64 = 0.12;

/// Increment from resting lymph return (L/h). Only the fluid owner books water.
pub(crate) fn lymph_delta_l_h(x: &CompartmentState, base: &CompartmentState) -> f64 {
    let osmotic_demand = x.sodium_ecf_mmol / NA0 - x.ecf_l();
    let filling = x.interstitial_volume_l - base.interstitial_volume_l;
    // Water-selective clearance preserves lymph return from a
    // depleted interstitium. It cannot create extra tissue water.
    let recruit = if filling < 0. {
        1. + osmotic_demand.max(0.) / 0.10
    } else {
        1.
    };
    LYMPH_RESERVE_L_H * (filling / (0.65 * recruit)).tanh()
}

pub(crate) fn relative_flow(subject: Subject, co_l_min: f64) -> f64 {
    (co_l_min / Rest::of(subject).co).clamp(0., 1.)
}

// Conservative exposure bound, not a new fluid compartment. Salt supplied
// with an oral load cannot count again as a plain water challenge.
pub(crate) fn oral_water_limit_ml(ml: f64, na_mmol: f64, k_mmol: f64) -> f64 {
    (ml - (na_mmol + k_mmol) * 1000. / NA0).max(0.)
}
const K0: f64 = 4.2;

/// Net effective transcapillary conductance. The bus integrates the paired
/// pressure-driven transfer. No explicit counterpart belongs in propose().
pub const STARLING_L_H_MMHG: f64 = 0.06;

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct RenalLawOutput {
    pub renal_blood_flow_l_min: f64,
    pub gfr_ml_min: f64,
    pub urine_flow_ml_min: f64,
    pub glomerular_pressure_mmhg: f64,
    pub bowman_pressure_mmhg: f64,
    pub oncotic_pressure_mmhg: f64,
    pub net_filtration_mmhg: f64,
    pub filtration_fraction: f64,
    pub kf_glom_ml_min_mmhg: f64,
    pub functional_nephron_fraction: f64,
    pub tubular_integrity: f64,
    pub pt_na_fraction: f64,
    pub nhe3_mmol_min: f64,
    pub sglt2_mmol_min: f64,
    pub sglt1_mmol_min: f64,
    pub nkcc2_mmol_min: f64,
    pub ncc_mmol_min: f64,
    pub enac_mmol_min: f64,
    pub macula_densa_cl_mmol_l: f64,
    pub tgf_aff_log: f64,
    pub aldosterone_effect: f64,
    pub urine_na_mmol_min: f64,
    pub urine_k_mmol_min: f64,
    /// Extra faecal K loss above the matched basal diet, mmol/min. This
    /// is a separate external sink, never urine or an ICF withdrawal.
    pub colonic_k_mmol_min: f64,
    pub urine_cl_mmol_min: f64,
    pub urine_glucose_mmol_min: f64,
    pub urine_ketone_mmol_min: f64,
    pub urine_nh4_mmol_min: f64,
    // Same opening amino/urea donor for osmotic and molecular clearance.
    #[serde(skip)]
    nitrogen_load: f64,
    // Read-only projection of renal phosphate, Mg and Ca, never a new debit.
    #[serde(skip)]
    pub(crate) mineral_particles_mosm_min: f64,
    // Dimensionless feedback on voluntary maintenance only. Derived per
    // opening snapshot, never an additional withdrawal or stored receipt.
    #[serde(skip)]
    ad_lib_suppression: f64,
    #[serde(skip)]
    pub(crate) replacement_limit_ml_min: f64,
    // Extra water spent on urea, for the adaptive maintenance ledger.
    #[serde(skip)]
    urea_water_ml_min: f64,
    // Isotonic loop clearance already in urine. Not oral free water.
    #[serde(skip)]
    loop_water_ml_min: f64,
    #[serde(skip)]
    distal_dilution_ml_min: f64,
}

#[derive(Clone, Copy)]
struct Rest {
    map: f64,
    cvp: f64,
    co: f64,
    hct: f64,
    urine: f64,
    pt: f64,
}

impl Rest {
    fn of(subject: Subject) -> Self {
        match subject {
            Subject::MaleRef => Self {
                map: 93.38134,
                cvp: 3.75637,
                co: 5.016,
                hct: 0.44,
                urine: 0.9675064961932629,
                pt: 0.70,
            },
            Subject::FemaleRef => Self {
                map: 90.6663,
                cvp: 4.83225,
                co: 4.608,
                hct: 0.40,
                urine: 0.9651660593739659,
                pt: 0.60,
            },
        }
    }
}

// Smooth autoregulatory limits in pressure-drop units at reference flow.
// At normal pressure the afferent bed absorbs most of a MAP change.
// Its finite vasodilator reserve is exhausted during hypotension.
fn smooth_max(a: f64, b: f64) -> f64 {
    let d = (a - b).abs();
    a.max(b) + 1.5 * (-d / 1.5).exp().ln_1p()
}

const MIN_AFFERENT_DROP: f64 = 18.;
fn afferent_drop(map: f64) -> f64 {
    -smooth_max(-smooth_max(map - P_GC0, MIN_AFFERENT_DROP), -80.)
}

// Landis-Pappenheimer polynomial applied at the midpoint of the filtered
// plasma stream. Protein is retained, so rising FF opposes filtration.
fn oncotic(albumin: f64, ff: f64) -> f64 {
    let c = (7. / 4.3) * albumin / (1. - 0.5 * ff);
    c * (2.1 + c * (0.16 + 0.009 * c))
}

struct Filter {
    rbf: f64,
    gfr: f64,
    pgc: f64,
    pb: f64,
    pi: f64,
    ff: f64,
    kf: f64,
}
// Oxygen-supported filtered load, in mL plasma/min. This is a reversible
// workload hypothesis, not an ischaemic injury state. Use the compartment
// PaO2 and cell fraction at this solve, never the rounded end-of-run host
// observation. The latter may also include a separate chronic Hb offset.
//
// Use filtered Na as a proxy for active transport demand. Na/K-ATPase
// moves 3 Na per ATP, with about 5 ATP per O2 (PMC5210192, active transport).
// Passive flux and maintenance are not separately resolved. Do not infer
// the transport cost from perfusion per tissue mass. As a reserve assumption
// keep the outgoing content at least at the mixed venous fraction used by
// bus_lung_circulation::oxygen_target. This is not a measured renal maximum
// extraction fraction. No additional O2 or sodium flux is booked here.
fn supported_gfr(_subject: Subject, v: &Intensives, x: &CompartmentState, rbf: f64) -> f64 {
    use crate::gen::oxygen::blood_o2_content;
    if v.serum_na_mmol_l <= 0. {
        return f64::INFINITY;
    }
    const ML_O2_PER_MMOL_NA: f64 = 22.414 / (3. * 5.); // STPD
    let vo2_ref = GFR0 * NA0 / 1000. * ML_O2_PER_MMOL_NA;
    let delivery = 1000. * rbf * blood_o2_content(x.pao2_mmhg, v.hematocrit_frac);
    let usable = (1. - 0.75) * delivery;
    GFR0 * (usable / vo2_ref) * (NA0 / v.serum_na_mmol_l)
}

// The midpoint Starling approximation must not pass the point where
// retained protein would already arrest filtration at the exit. The
// efferent concentration uses 1-FF, rather than midpoint 1-FF/2.
fn equilibrium_bound(albumin: f64, head: f64, ff: f64) -> f64 {
    if albumin <= 0. || ff <= 0. || oncotic(albumin, 2. * ff) <= head {
        return ff;
    }
    let (mut lo, mut hi) = (0., ff);
    for _ in 0..53 {
        let mid = 0.5 * (lo + hi);
        if oncotic(albumin, 2. * mid) <= head {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

// Reduced functional reserve, not a chronic effect size inferred from
// diet labels. Giordano et al. (PMID 7977774), basal to group III:
// +1.92 mmol/L plasma amino acids, GFR 95 -> 110. The bus tracks amino
// nitrogen, so use the increment above its own reference. Require net
// substrate accumulation (not dehydration alone) and a concomitant urea
// load. Ramp the latter over the fractional headroom of this reserve.
const AA_RESERVE: f64 = 0.15;

fn nitrogen_load(subject: Subject, x: &CompartmentState, urea: f64) -> f64 {
    if x.amino_acid_ecf_delta_mmol <= 0. || x.urea_tbw_delta_mmol <= 0. || urea <= 5. {
        return 0.;
    }
    let aa = x.stores(subject).aa / x.ecf_l();
    let ramp = |v: f64| {
        let z = v.clamp(0., 1.);
        z * z * (3. - 2. * z)
    };
    ramp((aa - 3.2) / (3.79 - 1.87)) * ramp((urea - 5.) / (5. * AA_RESERVE))
}

// Shared by the full law and the checkpoint supply test. Neither
// filtrate composition nor tubular kinetics can affect this decision.
#[inline]
pub(crate) fn blood_supply(
    v: &Intensives, x: &CompartmentState, subject: Subject, patent: f64, capacity: f64,
) -> (f64, f64, bool) {
    let r = Rest::of(subject);
    let aff0 = r.map - P_GC0;
    let modulation = afferent_drop(v.map_mmhg) - afferent_drop(r.map);
    // Arterial underfilling can coexist with venous overload. Reflex
    // renal vasoconstriction competes with the myogenic pressure response.
    let low_output = (1. - v.co_l_min / r.co).max(0.);
    let aff = (aff0 + 0.975 * modulation) * (1. + 0.45 * low_output) * x.r_aff_log.exp();
    let eff = (P_GC0 - r.cvp) * x.r_eff_log.exp();
    let pressure = (v.map_mmhg - v.cvp_mmhg).max(0.);
    let pgc = v.cvp_mmhg + pressure * eff / (aff + eff);
    // Flow changes even for a small output decrement. Preserve available
    // systemic flow for the other beds and never spend hepatic flow twice.
    let reserve = v.co_l_min / r.co;
    // Parallel vasodilation increases flow without imposing a new
    // glomerular pressure. Existing CO, O2 and Starling limits still apply.
    let recruit = nitrogen_load(subject, x, v.serum_urea_mmol_l)
        * (patent * capacity).clamp(0., 1.);
    let mut rbf = (0.2 * r.co * reserve * pressure / (aff + eff)
        * (1. + AA_RESERVE * recruit))
        .min((v.co_l_min - v.hepatic_blood_flow_l_min).max(0.));
    // Check the physical sum in the same multiplication order used by
    // with_nephrons and scale_capacity. Leave every feasible trial alone.
    let hepatic = v.hepatic_blood_flow_l_min;
    let exceeds = |q: f64| q * patent * capacity + hepatic > v.co_l_min;
    let limited = exceeds(rbf);
    if limited {
        // Positive demand is required to bind. Solve from the reduced
        // plasma supply, before oncotic pressure, Kf and transport.
        rbf = rbf.min((v.co_l_min - hepatic).max(0.) / capacity / patent);
        while rbf > 0. && exceeds(rbf) {
            rbf = rbf.next_down();
        }
    }
    (rbf, pgc, limited)
}

fn filter(
    v: &Intensives, x: &CompartmentState, subject: Subject, mass: f64, patent: f64, capacity: f64,
) -> (Filter, bool) {
    let r = Rest::of(subject);
    let (rbf, pgc, limited) = blood_supply(v, x, subject, patent, capacity);
    // Sustained renal venous hypertension is transmitted to the capsule
    // and tubules. Loss of tubular patency adds back-pressure (mmHg).
    let pb = BOWMAN0 + 0.85 * (v.cvp_mmhg - r.cvp) + 3. * (1. - mass);
    let rpf = 1000. * rbf * (1. - v.hematocrit_frac);
    let ff0 = GFR0 / (200. * r.co * (1. - r.hct));
    // Perfused capillary area is distinct from structural nephron mass.
    // A flow-starved bed loses recruited surface even with dilute plasma.
    // Recruit only perfused filtration surface, with headroom scaled
    // by remaining nephrons. This is a ceiling, not another GFR multiplier.
    let available = (mass * patent * capacity).clamp(0., 1.);
    let limit = 1. + AA_RESERVE * available * nitrogen_load(subject, x, v.serum_urea_mmol_l);
    let patent = (rbf / (0.2 * r.co)).min(limit);
    let kf = mass * patent * GFR0 / (P_GC0 - BOWMAN0 - oncotic(4.3, ff0));
    // GFR = Kf * max(0,Pgc-Pb-pi(GFR/RPF)). The residual is monotone.
    // Safeguarded Newton in FF, with the plasma supply as upper bound.
    let albumin = v.plasma_albumin_g_dl;
    let mut ff = 0.;
    if rpf > 0. && kf > 0. && pgc > pb + oncotic(albumin, 0.) {
        ff = ff0;
        for _ in 0..10 {
            let c = albumin * (7. / 4.3) / (1. - 0.5 * ff);
            let dpi = (2.1 + 0.32 * c + 0.027 * c * c) * c / (2. - ff);
            let error = ff * rpf - kf * (pgc - pb - oncotic(albumin, ff));
            if error.abs() < 1e-12 {
                break;
            }
            ff = (ff - error / (rpf + kf * dpi)).clamp(0., 1.);
        }
    }
    // Independent ceilings, never multiply two low-flow penalties. Patent
    // and capacity subsequently scale blood supply and workload together.
    // Report effective Kf for the admitted flux at the same midpoint.
    let mut effective_kf = kf;
    if ff > 0. {
        let admitted = equilibrium_bound(albumin, pgc - pb, ff)
            .min(supported_gfr(subject, v, x, rbf) / rpf);
        if admitted < ff {
            ff = admitted;
            effective_kf = rpf * ff / (pgc - pb - oncotic(albumin, ff));
        }
    }
    (Filter {
        rbf,
        gfr: rpf * ff,
        pgc,
        pb,
        pi: oncotic(albumin, ff),
        ff,
        kf: effective_kf,
    }, limited)
}

// Integrated Michaelis-Menten transport along a proximal segment.
// Solve y + Km log(y) = x + Km log(x) - Vmax in log depletion.
fn residual(x: f64, km: f64, vmax: f64) -> f64 {
    if x == 0. {
        return 0.;
    }
    let mut log_ratio = (vmax - x).max(0.) / km;
    for _ in 0..7 {
        let y = x * (-log_ratio).exp();
        let next = log_ratio + (vmax - x + y - km * log_ratio) / (km + y);
        // A bitwise fixed point repeats the same exponential on every
        // remaining iteration, including the final observation.
        if next.to_bits() == log_ratio.to_bits() {
            return y;
        }
        log_ratio = next;
    }
    x * (-log_ratio).exp()
}

fn glucose_transport(gl: f64, flow: f64, r: Rest, tubules: f64, block: f64) -> (f64, f64, f64) {
    if flow == 0. {
        return (0., 0., 0.);
    }
    // Km from human cotransporters (PMID 20980548), aggregate Tmax
    // 317 mg/min, 82/18 split and luminal volume factors from Round 1.
    // Intact nephron bound: an isolated fall in functional filtration
    // cannot remove a greater fraction of transport than filtered load.
    // Apply it before both SGLT capacities and onset, never to UGE itself.
    let tubules = tubules.max((flow * 1000. / GFR0).min(1.));
    let tm = 317. / 180.16 * tubules / flow;
    let s3 = residual(gl, 5. * 0.68, 0.82 * tm * (1. - block));
    let leak = residual(s3, 2. * (1. - r.pt), 0.18 * tm);
    // Use the same whole-kidney onset as sim/kidney/kidney_l1.py.
    // Express splay in *filtered load* so lower GFR cannot cause more
    // spill at equal glucose. Residual S3 capacity also sets the lower
    // limit when SGLT2 is blocked. The transition width is a prior.
    let capacity = tubules * (1. - 0.82 * block) * GFR0 / 1000.;
    let onset = 9.5 * capacity;
    let t = ((gl * flow - onset) / (1.5 * capacity).max(f64::MIN_POSITIVE)).clamp(0., 1.);
    let glucose = leak * t * t * (3. - 2. * t);
    (gl - s3, s3 - glucose, glucose)
}

/// Single renal observation law. Pass validated effects and a snapshot
/// with contemporaneous pressure, flow and concentrations. This never
/// reads the bus's placeholder renal observations or the previous PK.
pub fn evaluate_renal_hemodynamics(
    s: &CompartmentSnapshot,
    d: &CardiorenalDrive,
) -> RenalLawOutput {
    evaluate_renal_from_parts(s.subject, s.time_h, &s.stocks, &s.derived, d)
}

/// Entry point for the integrator inside the intensive solve, before a
/// snapshot or PK projection exists. Supply the current trial's upstream
/// intensives and absolute time. No incoming renal observations are used.
pub fn evaluate_renal_from_parts(
    subject: Subject,
    time_h: f64,
    x: &CompartmentState,
    v: &Intensives,
    d: &CardiorenalDrive,
) -> RenalLawOutput {
    evaluate_at_capacity(subject, time_h, x, v, d, 1.).0
}

pub(crate) fn evaluate_at_capacity(
    subject: Subject,
    time_h: f64,
    x: &CompartmentState,
    v: &Intensives,
    d: &CardiorenalDrive,
    capacity: f64,
) -> (RenalLawOutput, bool) {
    let age = (time_h - d.injury_onset_h).max(0.);
    let lost = d.injury_severity * -(-age / 24.).exp_m1();
    with_nephrons(subject, x, v, d, 1. - lost, 1. - 0.60 * lost, 1., capacity)
}

fn underfilling(subject: Subject, x: &CompartmentState, v: &Intensives) -> f64 {
    let base = CompartmentState::reference(subject);
    let pv_loss = 1. - x.plasma_volume_l / base.plasma_volume_l;
    let ecf_loss = 1. - x.ecf_l() / base.ecf_l();
    let hypoperfusion = (1. - v.co_l_min / Rest::of(subject).co).max(0.);
    3. * pv_loss.max(0.) + 6. * ecf_loss + 5. * hypoperfusion
}

// Use the very same filtration surface for the time-resolved recovery
// kernel. A nephron loss changes Kf and tubular capacity once, upstream.
pub(crate) fn with_nephrons(
    subject: Subject,
    x: &CompartmentState,
    v: &Intensives,
    d: &CardiorenalDrive,
    mass: f64,
    tubular: f64,
    patent: f64,
    capacity: f64,
) -> (RenalLawOutput, bool) {
    let r = Rest::of(subject);
    let (mut f, limited) = filter(v, x, subject, mass, patent, capacity);
    f.gfr *= patent;
    f.rbf *= patent;
    f.kf *= patent;
    let flow = f.gfr / 1000.;
    let gl = v.glucose_mg_dl / 18.016;
    let (t2, t1, glycosuria) = glucose_transport(gl, flow, r, mass * tubular, d.empagliflozin);
    let na = v.serum_na_mmol_l;
    let ecf = x.ecf_l();
    // Low effective circulating volume recruits upstream salt transport
    // and distal reserve. Excretion is referenced to matched basal intake.
    // High CVP does not suppress the volume reflex when forward
    // perfusion is low. Distinguish this from isolated volume loading.
    let underfill = underfilling(subject, x, v);
    let brake = (-underfill).clamp(-5., 0.45).exp();
    let signalling = 1. - 0.85 * d.spironolactone;
    let mr = (1. - 0.75 * d.lisinopril) * signalling;
    // Direct zona glomerulosa stimulation bypasses ACE, but still
    // requires available mineralocorticoid receptors downstream.
    let k = v.serum_k_mmol_l;
    let stimulus = (k - K0).max(0.);
    let aldo = mr * underfill.clamp(-0.5, 1.).exp() + signalling * 2. * stimulus / (1. + stimulus);
    // Adaptive large-bowel secretion (direction from human renal
    // insufficiency, PMID 3757437). The recruitment curve and capacity
    // are illustrative. Keep basal loss in the matched reference diet.
    let high = (k - 5.).max(0.).powi(3);
    let colon = 0.03 * high / (1.5_f64.powi(3) + high);

    // Fractional transport per litre filtrate. Lower female PT delivery
    // to blood is matched by greater TAL, NCC and ENaC capacity.
    let male = subject == Subject::MaleRef;
    let nhe0 = if male { 50. } else { 42. };
    let nhe = nhe0 * tubular * (1. - 0.06 * d.empagliflozin);
    let pt_ref = r.pt * na;
    let loop_ref = na - pt_ref;
    let (dct_ref, cd_ref) = if male { (11., 4.) } else { (15., 5.) };
    // Both signed zeros give the same 1 - block and 1 - 0.82 * block.
    // Keep the original subtraction order even for the identical pair.
    let (free2, free1, _) = if d.empagliflozin == 0. {
        (t2, t1, glycosuria)
    } else {
        glucose_transport(gl, flow, r, mass * tubular, 0.)
    };
    // SGLT1 has 2:1 Na stoichiometry. Co-inhibition of NHE3 is a
    // hypothesis (PMID 36794422), not assumed irreversible injury.
    let coupled_loss = (free2 + 2. * free1 - t2 - 2. * t1).max(0.);
    let proximal_loss = nhe0 - nhe + coupled_loss + 2. * glycosuria;
    let pt = (pt_ref - proximal_loss).max(0.);
    let delivery = na - pt;
    let extra = (delivery - loop_ref).max(0.);
    let tal0 = (loop_ref - dct_ref).max(0.);
    let tal_reserve = if male { 0.55 } else { 0.82 };
    let tal = (tal0 + tal_reserve * extra / (1. + extra / 12.)) * tubular;
    let nkcc = (tal * (1. - d.furosemide)).min(delivery);
    let distal = delivery - nkcc;
    // Same downstream transport at actual and counterfactual TAL delivery.
    // Only the additional load surviving NCC/ENaC belongs to the loop drug.
    let downstream = |distal: f64| {
        let surplus = (distal - dct_ref).max(0.);
        let ncc = ((dct_ref - cd_ref) * (1. + 0.35 * surplus / (10. + surplus)) * tubular).min(distal);
        let cnt = distal - ncc;
        let enac = ((cd_ref - 1.)
            * (1. + 0.65 * (cnt - cd_ref).max(0.) / (cnt.max(cd_ref) + 3.))
            * mr
            * (1. - d.amiloride)
            * tubular)
            .min(cnt);
        (ncc, enac, (cnt - enac - 1.).max(0.))
    };
    let (ncc, enac, escape) = downstream(distal);
    // Macula densa chloride after axial water removal, before NCC.
    // NKCC2 inhibition suppresses the salt signal at the macula densa.
    // During volume contraction it also releases afferent tone. Use
    // the same TGF gain on either side, limited by existing afferent
    // reserve. No independent increment to filtered volume.
    let cl = x.chloride_ecf_mmol / ecf;
    let water_fraction = (1. - r.pt) * 0.5;
    let md0 = 0.85 * dct_ref / water_fraction;
    // Apply fractional extraction to the actual chloride load. Adding
    // the entire plasma concentration change here would route even the
    // chloride reabsorbed upstream through the macula densa.
    let md = (0.85 * distal / 104.).min(1.) * cl / water_fraction;
    let occupancy = |c: f64| c / (35. + c);
    let signal = (1. - d.furosemide) * occupancy(md) / occupancy(md0) - 1.;
    let mut tgf = 0.65 * signal.max(0.);
    if d.furosemide > 0. && signal < 0. {
        let withdrawal = d.furosemide * (1. - brake).max(0.) * (1. - d.diclofenac);
        let available = (afferent_drop(v.map_mmhg) / MIN_AFFERENT_DROP).ln().max(0.);
        tgf = (0.65 * signal * withdrawal).max(-available);
    }
    // Distributed reserve beyond the transporter-specific currents.
    // Pressure natriuresis and downstream recovery restrict the amount
    // of delivered salt that escapes. A larger distal load saturates rescue.
    let background = if d.furosemide > 0. {
        downstream(delivery - tal.min(delivery)).2.min(escape)
    } else {
        escape
    };
    let residual_na = background * (0.08 + 0.16 * background / (12. + background));
    // Saturable post-TAL compensation. Preserve the distributed
    // small-load recovery slope (1 - 0.08). Approximate the additional
    // transport maximum by one reference distal complement per patent
    // tubule, less recruitment already paid to NCC and ENaC. Compare
    // fluxes (common mL/L factor cancels), not concentrations: a fall
    // in filtration alone does not destroy distal transport capacity.
    let load = escape - background;
    let distal_rest = (dct_ref - 1.) * tubular;
    let recruited = (ncc + enac - distal_rest).max(0.);
    let reserve = (distal_rest * GFR0 * patent - recruited * f.gfr).max(0.);
    let recoverable = (1. - 0.08) * load;
    let rescue = recoverable * (reserve / (reserve + recoverable * f.gfr).max(f64::MIN_POSITIVE));
    // Underfilling restricts excretion, expansion cannot create more
    // salt than was delivered. This last retention is isotonic.
    let loop_na = (load - rescue) * brake.min(1.);
    // Sense exchangeable salt relative to total water. Match the live
    // cellular K inventory used by osmotic partition, so losing both K
    // and cell water does not masquerade as a gain of extracellular Na.
    let balanced_na =
        (x.sodium_ecf_mmol + x.potassium_icf_mmol) / (ecf + x.intracellular_volume_l);
    let osmoregulation = (0.12 * (balanced_na - NA0)).clamp(-2., 2.).exp();
    // Use the R1 osmotic-stream lower bound (30 mmol sodium per
    // litre at 350 mmol/L glucose). It shares the distal escape flux.
    let escape_na = (residual_na * brake).max(glycosuria * 30. / 350.);
    // Filtration is a ceiling, not a fixed fractional urine demand.
    // Surviving tubules can excrete the dietary load at modestly lower
    // flow. Recruitment saturates in renal failure (15 mL/min scale).
    // Chronic capacity is applied downstream. Evaluate the intact-nephron
    // curve at whole-kidney filtration, then express just the maintenance
    // loads per surviving unit. Filtered load and escape still scale once.
    let eff_cap = capacity.min(1.).max(f64::MIN_POSITIVE);
    let whole_gfr = f.gfr * eff_cap;
    let clearance = (1. + 15. / GFR0) * whole_gfr / (whole_gfr + 15.);
    let maintenance_na = 0.105 * clearance * brake / eff_cap;
    let base_na = (maintenance_na * osmoregulation + flow * escape_na).min(flow * na);
    let sodium = (base_na + flow * loop_na).min(flow * na);
    // Depolarisation, distal delivery and mineralocorticoid signalling.
    // Glycosuric water itself is not an ENaC substrate.
    // Luminal negativity from electrogenic Na uptake, primarily
    // increased with loop blockade. Osmotic delivery can bypass it.
    // Salt escaping a damaged epithelium is not additional electrogenic
    // transport capacity. Limit *extra* kaliuresis to upstream Na delivery
    // released by selective transporter inhibition in functioning tubules.
    let released = tal * d.furosemide + coupled_loss + nhe0 * tubular * 0.06 * d.empagliflozin;
    let extra_k = (enac - (cd_ref - 1.)).max(0.).min(released);
    let flow_k = 1. + extra_k / (cd_ref - 1.) + 0.5 * d.furosemide * mr;
    // Distal K secretion requires viable basolateral uptake and an apical
    // channel. Scale both by residual tubular integrity per filtering unit.
    // The filtration surface is already accounted for in flow. Cap reserve
    // per surviving unit at normal rather than counting nephron loss twice.
    let intact = if mass > 0. { (tubular / mass).min(1.) } else { 0. };
    // Two serial transport resistances add. Independent multiplicative
    // survival would remove the same injured cell twice in advanced ATN.
    let secretion = aldo * (1. - d.amiloride) / (1. + 2. * (1. - intact));
    let potassium = flow * 0.70 * (k / K0).powi(3) * flow_k * (0.30 + 0.70 * secretion)
        * mineral::romk_unblock(v.minerals.magnesium_mmol_l);
    let chloride = (sodium + potassium).min(flow * cl);
    let glucose = flow * glycosuria;
    let basal = r.urine * clearance / eff_cap;
    let avp = vasopressin(v, underfill);
    // Osmoles in excess of the reference urine. The glucose stream
    // appears once. Medullary washout lowers concentrating ability.
    let wash = 0.40 * d.furosemide + 0.12 * glycosuria / (1. + glycosuria);
    // TAL blockade prevents salt removal from tubular fluid. Its net
    // natriuresis carries plasma-equivalent water (mmol/min / mmol/L).
    // Charge this salt once, outside the background osmotic stream.
    let loop_water_ml_min = if na > 0. { 1000. * (sodium - base_na) / na } else { 0. };
    let extra_osm = 2. * (base_na - maintenance_na).max(0.) + glucose;
    let water = (basal * (-avp).exp() + 1000. * extra_osm / (450. * (1. - wash))
        + loop_water_ml_min).min(f.gfr);
    (RenalLawOutput {
        renal_blood_flow_l_min: f.rbf,
        gfr_ml_min: f.gfr,
        urine_flow_ml_min: water,
        glomerular_pressure_mmhg: f.pgc,
        bowman_pressure_mmhg: f.pb,
        oncotic_pressure_mmhg: f.pi,
        net_filtration_mmhg: f.pgc - f.pb - f.pi,
        filtration_fraction: f.ff,
        kf_glom_ml_min_mmhg: f.kf,
        functional_nephron_fraction: mass * patent,
        tubular_integrity: tubular,
        pt_na_fraction: if na > 0. { pt / na } else { 0. },
        nhe3_mmol_min: nhe * flow,
        sglt2_mmol_min: t2 * flow,
        sglt1_mmol_min: t1 * flow,
        nkcc2_mmol_min: nkcc * flow,
        ncc_mmol_min: ncc * flow,
        enac_mmol_min: enac * flow,
        macula_densa_cl_mmol_l: md,
        tgf_aff_log: tgf,
        aldosterone_effect: aldo,
        urine_na_mmol_min: sodium,
        urine_k_mmol_min: potassium,
        colonic_k_mmol_min: colon,
        urine_cl_mmol_min: chloride,
        urine_glucose_mmol_min: glucose,
        urine_ketone_mmol_min: 0.,
        urine_nh4_mmol_min: 0.,
        nitrogen_load: nitrogen_load(subject, x, v.serum_urea_mmol_l),
        mineral_particles_mosm_min: 0.,
        ad_lib_suppression: 0.,
        replacement_limit_ml_min: 0.,
        urea_water_ml_min: 0.,
        loop_water_ml_min,
        // Additional solute removed in diluting segments, expressed as
        // plasma-equivalent solvent. This is headroom, never a receipt.
        distal_dilution_ml_min: if d.furosemide > 0. && na > 0. {
            f.gfr * (((tal.min(delivery) - nkcc) - load).max(0.) + rescue) / na
        } else { 0. },
    }, limited)
}

/// Bilateral, instantaneous quantities at the accepted endpoint. Cell and
/// plasma flows use the filtration haematocrit. Oxygen uses the arterial
/// content sampled by the host, including any chronic blood offset once.
#[derive(Debug, Serialize)]
pub(crate) struct RenalOxygen {
    red_cell_flow_ml_min: f64,
    plasma_flow_ml_min: f64,
    arterial_o2_content_ml_dl: f64,
    delivery_ml_min: f64,
    filtered_na_mmol_min: f64,
    net_reabsorbed_na_mmol_min: f64,
    na_mmol_per_ml_o2_delivered: Option<f64>,
}

struct OralSignal {
    expansion: f64,
    dilution: f64,
    pressure: f64,
    span: f64,
    withdrawal: f64,
    available_rate: f64,
}

impl RenalLawOutput {
    pub(crate) fn oxygen_delivery(&self, v: &Intensives, cao2_ml_dl: f64) -> RenalOxygen {
        let blood = self.renal_blood_flow_l_min * 1000.;
        let delivery = self.renal_blood_flow_l_min * 10. * cao2_ml_dl;
        let filtered = self.gfr_ml_min / 1000. * v.serum_na_mmol_l;
        // Net transfer includes passive reabsorption and counterion losses.
        // Do not add transporter currents, clamp the sign or infer uptake
        // from delivery. Transport cost varies with injury (PMID 20512036).
        let net = filtered - self.urine_na_mmol_min;
        RenalOxygen {
            red_cell_flow_ml_min: blood * v.hematocrit_frac,
            plasma_flow_ml_min: blood * (1. - v.hematocrit_frac),
            arterial_o2_content_ml_dl: cao2_ml_dl,
            delivery_ml_min: delivery,
            filtered_na_mmol_min: filtered,
            net_reabsorbed_na_mmol_min: net,
            na_mmol_per_ml_o2_delivered: (delivery > 0.).then(|| net / delivery),
        }
    }

    // One input and donor calculation for all signed oral laws.
    fn oral_signal(
        subject: Subject, x: &CompartmentState, v: &Intensives, law: OralLaw, loop_block: f64,
    ) -> OralSignal {
        let base = CompartmentState::reference(subject);
        // Volume limits the effector near euvolaemia. It must not also
        // desensitise the osmoreceptor to a measured change of tonicity.
        let expansion = ((x.ecf_l() / base.ecf_l() - 1.) / 0.005).clamp(0., 1.);
        // Require electrolyte dilution too. A glucose fall alone cannot
        // recruit this clearance.
        let dilution = (290. - tonicity(v)).min(2. * (NA0 - v.serum_na_mmol_l));
        let pv_loss = 1. - x.plasma_volume_l / base.plasma_volume_l;
        let hypoperfusion = (1. - v.co_l_min / Rest::of(subject).co).max(0.);
        let pressure = 0.4 * (3. * pv_loss.max(0.) + 5. * hypoperfusion);
        let span = 0.07 * 5.7;
        // A seated subject can have a lower CO with preserved MAP and
        // circulating volume. Keep the existing low-flow safety ceiling
        // below, but the receptors sense arterial stretch and blood filling,
        // not an additional pressure loss inferred from posture-dependent CO.
        let baro = if matches!(law, OralLaw::OralV4 | OralLaw::OralV5 | OralLaw::OralV6) {
            let volume_loss = 1. - (x.plasma_volume_l + x.rbc_volume_l)
                / (base.plasma_volume_l + base.rbc_volume_l);
            let arterial_loss = 1. - v.map_mmhg / Rest::of(subject).map;
            0.4 * (3. * volume_loss.max(0.) + 5. * arterial_loss.max(0.))
        } else {
            pressure
        };
        // Gradient washout limits the antidiuretic effect of nonosmotic
        // AVP. Preserve the osmotic signal and the finite solvent budget.
        let baro = if law == OralLaw::OralV6 { baro * (1. - loop_block) } else { baro };
        let stimulus = ((0.07 * dilution - baro) / span).clamp(0., 1.);
        let withdrawal = if matches!(law, OralLaw::OralV5 | OralLaw::OralV6) { stimulus } else { expansion * stimulus };
        if law == OralLaw::OralV6 {
            // The hypothalamic input can switch off before existing duct
            // recruitment has decayed. Allow recovery over the same 1%
            // osmotic span as onset. This is a safety bound, not a target.
            // Estimate the whole-body solvent margin to that upper edge,
            // with both sodium and tonicity guards. No ICF is debited here.
            // Stage 1 still caps excess by absorbed, salt-corrected credit
            // and the renal proposal still pays from actual plasma.
            let tbw = x.ecf_l() + x.intracellular_volume_l;
            let margin = (1. - tonicity(v) / (290. * (1. + Self::OSM_SPAN)))
                .min(1. - v.serum_na_mmol_l / (NA0 * (1. + Self::OSM_SPAN)));
            let available_rate = tbw * margin.max(0.) * 1000. * 6e7 / active::TICK as f64;
            return OralSignal {
                // Remaining dilution relative to the recovery boundary.
                // The sensor above always uses the true resting set point.
                expansion: 1., dilution: margin * 290., span, withdrawal,
                pressure: baro + 0.07 * (-dilution).max(0.),
                available_rate,
            };
        }
        let pressure = pressure.max(baro);
        // Older oral credit bounds the dose but need not still be free
        // water. At fixed solute, removing dV from V restores C0 when
        // C*V = C0*(V-dV). Respect both concentration signals and the
        // expansion left at this edge, even with a fully recruited duct.
        // Use the same canonical cell as the accepted oral-credit bound,
        // so splitting a preview cannot change the available rate.
        let free_fraction = ((290. - tonicity(v)) / 290.)
            .min((NA0 - v.serum_na_mmol_l) / NA0);
        let available_l = (x.ecf_l() * free_fraction).min(x.ecf_l() - base.ecf_l());
        let available_rate = available_l.max(0.) * 1000. * 6e7 / active::TICK as f64;
        OralSignal { expansion, dilution, pressure, span, withdrawal, available_rate }
    }

    /// Opening particle flux at proposed flow q, in mOsm/min. Share the
    /// urea FE with urinary_urea. This estimate never debits a second pool.
    fn oral_particles(&self, subject: Subject, urea: f64, q: f64) -> f64 {
        let filtered = self.gfr_ml_min * urea / 1000.;
        let fe = urea_fe(subject, q, self.nitrogen_load, self.gfr_ml_min);
        crate::renal_tubular::urinary_particles(&[
            self.urine_na_mmol_min, self.urine_k_mmol_min, self.urine_cl_mmol_min,
            self.urine_nh4_mmol_min, self.urine_ketone_mmol_min, self.urine_glucose_mmol_min,
        ], filtered * fe + self.mineral_particles_mosm_min)
    }

    /// At Umin = 50 mOsm/L solve q <= 1000 * J_osm(q) / Umin.
    /// FE grows sublinearly, so J_osm(q)/q decreases for positive q.
    fn dilution_limit(&self, subject: Subject, urea: f64, supply: f64) -> f64 {
        self.flow_at_osmolality(subject, urea, supply, 50.)
    }

    fn flow_at_osmolality(
        &self, subject: Subject, urea: f64, supply: f64, concentration: f64,
    ) -> f64 {
        let possible = |q| q * concentration <= 1000. * self.oral_particles(subject, urea, q);
        if possible(supply) { return supply; }
        let (mut lo, mut hi) = (0., supply);
        for _ in 0..60 {
            let mid = (lo + hi) / 2.;
            if possible(mid) { lo = mid; } else { hi = mid; }
        }
        lo
    }

    /// Held-cell solution of A' = k(target - A),
    /// D' = b(partial + (1 - partial) A - D).
    /// A is sustained AVP withdrawal, D is the diluting response of the
    /// duct. Transfer the time mean of D and carry only the two endpoints.
    fn duct_response(
        [avp, duct]: [f64; 2], stimulus: f64, crossover: f64, dt: f64,
    ) -> ([f64; 2], f64) {
        if dt == 0. { return ([avp, duct], duct); }
        // Retain the existing 1% to full withdrawal range, AVP half-life
        // and recovery. The low-drive limb now also traverses the duct.
        let fractional = (stimulus / Self::ONSET).min(1.);
        let partial = crossover * fractional;
        let release = ((stimulus - Self::ONSET) / (1. - Self::ONSET)).max(0.)
            * std::f64::consts::LN_2 / 12.;
        let k = release + (1. - stimulus.min(Self::ONSET) / Self::ONSET) / 30.;
        let target = if k > 0. { release / k } else { avp };
        // k <= ln(2)/12 < b. At k=0 AVP is held and link is zero.
        let b = 1. / crate::renal_tubular::DUCT_RESPONSE_MIN;
        let da = -(-k * dt).exp_m1();
        let db = -(-b * dt).exp_m1();
        let phi_a = if k > 0. { da / (k * dt) } else { 1. };
        let phi_b = db / (b * dt);
        let link = (1. - partial) * (avp - target) * b / (b - k);
        let setpoint = partial + (1. - partial) * target;
        let end = duct + (setpoint - duct) * db + link * (db - da);
        let mean = setpoint + (duct - setpoint) * phi_b + link * (phi_a - phi_b);
        ([avp + (target - avp) * da, end.clamp(0., 1.)], mean.clamp(0., 1.))
    }

    const OSM_SPAN: f64 = 0.01;
    const ONSET: f64 = Self::OSM_SPAN * 290. / 5.7;

    // Reduced-model assumptions for the V5 duct: the low end of the
    // urinary concentration range and the curvature of recruitment.
    // The exponent is a sensitivity hypothesis, not a measured AVP slope.
    const DILUTE_MOSM_L: f64 = 55.;
    const RECRUITMENT_POWER: f64 = 0.65;

    fn recruited_flow(
        &self, subject: Subject, urea: f64, supply: f64, effective: f64,
    ) -> f64 {
        let q = self.urine_flow_ml_min;
        if q <= 0. || effective <= 0. || supply <= q { return q; }
        let basal = 1000. * self.oral_particles(subject, urea, q) / q;
        if basal <= Self::DILUTE_MOSM_L { return q; }
        // Interpolate concentration in log space. Re-evaluate the osmole
        // flux at each trial flow because fractional urea excretion varies.
        let target = basal * (Self::DILUTE_MOSM_L / basal)
            .powf(effective.powf(Self::RECRUITMENT_POWER));
        self.flow_at_osmolality(subject, urea, supply, target).max(q)
    }

    // Fold the missing reference particle species into a local projection.
    // The live chloride ledger already pairs Na and K. Estimate background
    // NH4 with a monovalent counterion (upper particle count if sulfate
    // shares the charge). Live ketone-associated NH4 is incremental and
    // already paired. Do not add the assay's whole fixed-anion pool again.
    fn reference_particles(&self, subject: Subject) -> f64 {
        use crate::renal_tubular::{reference_creatinine_mmol_l, REFERENCE_NH4_MMOL_L};
        let cr = reference_creatinine_mmol_l(subject == Subject::MaleRef);
        let paired = 2. * REFERENCE_NH4_MMOL_L * self.tubular_integrity;
        self.gfr_ml_min * (cr + paired) / 1000.
    }

    // Use the V5 concentration law to locate the isosmotic point on the
    // recruitment axis. Above it, model low-permeability duct recruitment
    // through a symmetric cooperative response (Hill order two on odds).
    // The two populations contribute additive flows at the same filtration.
    // This reduced constitutive hypothesis does not change either time law.
    fn recruited_fraction(mean: f64, crossover: f64) -> f64 {
        if mean <= crossover { return mean; }
        let z = (mean - crossover) / (1. - crossover);
        let active = z * z;
        let inactive = (1. - z) * (1. - z);
        crossover + (1. - crossover) * active / (active + inactive)
    }

    // NKCC2 limits free-water generation, not the isotonic flow already
    // excreted with loop salt. Consumers subtract actual urine once.
    fn diluting_supply(&self, d: &CardiorenalDrive) -> f64 {
        let normal = 0.15 * self.gfr_ml_min;
        let dilute = normal * (1. - d.furosemide) + self.distal_dilution_ml_min;
        (self.loop_water_ml_min + dilute.min(normal)).min(self.gfr_ml_min)
    }

    fn oral_capacity(&self, subject: Subject, v: &Intensives, supply: f64) -> (f64, f64) {
        // Existing delivery limit, also bounded by surviving tubular
        // capacity. Do not multiply an already reduced GFR by nephron loss.
        let capacity = self.functional_nephron_fraction.min(self.tubular_integrity);
        let supply = supply.min(self.loop_water_ml_min + 0.15 * GFR0 * capacity);
        let mut projection = *self;
        projection.mineral_particles_mosm_min += self.reference_particles(subject);
        let q = self.urine_flow_ml_min;
        let urea = v.serum_urea_mmol_l;
        let limit = projection.dilution_limit(subject, urea, supply);
        let crossover = if q > 0. && limit > q {
            let basal = 1000. * projection.oral_particles(subject, urea, q) / q;
            if basal > v.plasma_osmolality_mosm_kg && v.plasma_osmolality_mosm_kg > 50. {
                ((basal / v.plasma_osmolality_mosm_kg).ln() / (basal / 50.).ln())
                    .clamp(0., 1.).powf(1. / Self::RECRUITMENT_POWER)
            } else { 0. }
        } else { 0. };
        (if q > 0. { (limit - q).max(0.) } else { 0. }, crossover)
    }

    pub(crate) fn oral_kinetics(
        &mut self,
        subject: Subject,
        x: &CompartmentState,
        v: &Intensives,
        d: &CardiorenalDrive,
        previous: [f64; 2],
        minutes: f64,
    ) -> [f64; 2] {
        let signal = Self::oral_signal(subject, x, v, d.oral_law, d.furosemide);
        let supply = self.diluting_supply(d);
        let OralSignal { expansion, dilution, pressure, span, withdrawal, available_rate } = signal;
        let recruited = d.oral_law == OralLaw::OralV6;
        let logarithmic = d.oral_law == OralLaw::OralV5;
        let urea = v.serum_urea_mmol_l;
        let (headroom, crossover) = if recruited {
            // Suppress only optional background drinking as the low-drive
            // limb saturates. No prescribed water or salt is removed.
            self.ad_lib_suppression = (withdrawal / Self::ONSET).min(1.);
            self.oral_capacity(subject, v, supply)
        } else {
            let limit = if logarithmic {
                self.flow_at_osmolality(subject, urea, supply, Self::DILUTE_MOSM_L)
            } else {
                self.dilution_limit(subject, urea, supply)
            };
            let room = (limit - self.urine_flow_ml_min).max(0.);
            // Historical logs used V = 2*C_osm at the limiting solute flux.
            let osm = self.oral_particles(subject, urea, limit);
            let partial = if room > 0. {
                ((2. * osm * 1000. / v.plasma_osmolality_mosm_kg - self.urine_flow_ml_min)
                    / room).clamp(0., 1.)
            } else { 0. };
            (room, partial)
        };
        let (next, mean) = Self::duct_response(previous, withdrawal, crossover, minutes);
        if dilution <= 0. || expansion == 0. || pressure >= span { return next; }
        let effective = expansion * mean.min(1. - pressure / span);
        let extra = if recruited {
            headroom * Self::recruited_fraction(effective, crossover)
        } else if logarithmic {
            self.recruited_flow(subject, urea, supply, effective) - self.urine_flow_ml_min
        } else {
            headroom * effective
        };
        let paid = extra.min(available_rate);
        if recruited {
            // Displace optional drinking only while clearing extra water.
            self.replacement_limit_ml_min = paid;
        }
        self.urine_flow_ml_min += paid;
        next
    }

    /// Historical signed sources (v1-v3) and unscheduled intake retain their response.
    /// Use the shared ECF and osmolality, never a second local urine flux.
    /// The expansion span, withdrawal range and distal supply bounds are
    /// the existing exchange::Balance::renal assumptions. The 0.7 mOsm/min
    /// load is a capacity prior only, not an excreted osmole measurement.
    pub(crate) fn oral_dilution(
        &mut self,
        subject: Subject,
        x: &CompartmentState,
        v: &Intensives,
        d: &CardiorenalDrive,
        previous: f64,
        minutes: f64,
    ) -> f64 {
        let OralSignal { expansion, dilution, pressure, span, withdrawal, available_rate } =
            Self::oral_signal(subject, x, v, OralLaw::OralV1, 0.);

        // Partial dilution follows the existing local response. Recruiting
        // the rest of the distal capacity needs sustained AVP withdrawal.
        // The transition from a 1% osmotic fall to full suppression at
        // 284.3 (PMID 29344350) is a reduced model, not a measured switch.
        // During recruitment use the initial 12 min AVP decay half-life
        // (Fenske et al., doi:10.1210/jc.2017-01891). On recovery the
        // collecting duct responds over 1-2 h (PMID 2375429): assume
        // ~95% restoration at 90 min with full antidiuretic drive.
        const ONSET: f64 = RenalLawOutput::ONSET;
        let fast = withdrawal.min(ONSET);
        let release = ((withdrawal - ONSET) / (1. - ONSET)).max(0.)
            * std::f64::consts::LN_2 / 12.;
        let recovery = (1. - fast / ONSET) / 30.;
        // dw/dt = release*(1-w) - recovery*w. Distinguish the mean
        // (interval transfer) from the end value (next observation).
        let rate = release + recovery;
        let target = if rate > 0. { release / rate } else { previous };
        let z = minutes * rate;
        let (mean, next) = if rate == 0. || minutes == 0. {
            (previous, previous)
        } else {
            let moved = -(-z).exp_m1();
            let mean = target + (previous - target) * (moved / z);
            (mean, previous + (target - previous) * moved)
        };
        // Withdrawn tone can persist but never overrides underfilling,
        // exhausted ECF expansion, or a return to isotonicity.
        if dilution <= 0. || expansion == 0. || pressure >= span {
            return next;
        }
        // C_osm = osmole rate / plasma osmolality, C_H2O = V - C_osm.
        // At V = 2*C_osm free water starts to dominate the urine stream
        // (Uosm < Posm/2). Use this crossover as a reduced-model bound
        // on the immediate response, not a second source of urine. Only
        // sustained withdrawal recruits the remaining dilution capacity.
        // Both ceilings use the same solute-load prior (mOsm/min).
        const OSMOLES: f64 = 0.7;
        let supply = self.diluting_supply(d);
        let limit = supply.min(OSMOLES * 1000. / 50.);
        let headroom = limit - self.urine_flow_ml_min;
        if headroom <= 0. {
            return next;
        }
        let osmolar_clearance = OSMOLES * 1000. / v.plasma_osmolality_mosm_kg;
        let rapid_room = (2. * osmolar_clearance - self.urine_flow_ml_min).max(0.);
        let partial = fast.min(rapid_room / headroom);
        let effective = (partial + (expansion - partial) * mean)
            .min(expansion * (1. - pressure / span));
        let extra = headroom * effective;
        self.urine_flow_ml_min += extra.min(available_rate);
        next
    }

    // Scale the number of parallel functioning nephrons, not just the PK
    // denominator. Every extensive flow scales together. Fractions and
    // single-nephron pressures do not change.
    pub(crate) fn scale_capacity(&mut self, f: f64) {
        self.renal_blood_flow_l_min *= f;
        self.gfr_ml_min *= f;
        self.kf_glom_ml_min_mmhg *= f;
        self.urine_flow_ml_min *= f;
        self.urine_na_mmol_min *= f;
        self.urine_k_mmol_min *= f;
        self.urine_cl_mmol_min *= f;
        self.urine_glucose_mmol_min *= f;
        self.urine_ketone_mmol_min *= f;
        self.urine_nh4_mmol_min *= f;
        self.urea_water_ml_min *= f;
        self.loop_water_ml_min *= f;
        self.distal_dilution_ml_min *= f;
        self.nhe3_mmol_min *= f;
        self.sglt2_mmol_min *= f;
        self.sglt1_mmol_min *= f;
        self.nkcc2_mmol_min *= f;
        self.ncc_mmol_min *= f;
        self.enac_mmol_min *= f;
    }

    pub(crate) fn couple(
        &mut self,
        s: &CompartmentState,
        base: &CompartmentState,
        v: &Intensives,
        d: &CardiorenalDrive,
        fasting: bool,
    ) {
        // Filtered ketoanions lost with Na or NH4. Only the latter
        // regenerates HCO3. Approximate ammoniagenesis by the deficit
        // of recoverable base with a one-day response time.
        let (fraction, threshold) = if fasting { (0.06, 1.8) } else { (0.15, 1.) };
        let excess = (v.ketone_mmol_l - threshold).max(0.);
        let spill = fraction * self.gfr_ml_min / 1000. * excess;
        let deficit = (base.hco3_ecf_mmol + base.ketone_ecf_mmol + base.lactate_ecf_mmol
            - s.hco3_ecf_mmol
            - s.ketone_ecf_mmol
            - s.lactate_ecf_mmol)
            .max(0.);
        self.urine_ketone_mmol_min = spill;
        self.urine_nh4_mmol_min = (deficit / 1440.).min(spill);
        self.urine_na_mmol_min += spill - self.urine_nh4_mmol_min;
        // Washout impairs concentrating ability for obligatory urine too.
        let wash = 0.4 * d.furosemide;
        let obligatory = self.urine_flow_ml_min.min(1.);
        self.urine_flow_ml_min =
            (self.urine_flow_ml_min + obligatory * wash / (1. - wash) + 2000. * spill / 450.)
                .min(self.gfr_ml_min);
    }
}

/// Right-endpoint projection. Called after the integrator has assigned
/// the renal observations from evaluate_renal_hemodynamics at that same
/// endpoint. There is no drug-specific filtration or extra reserve factor.
pub fn project_pk_coupling(snapshot: &CompartmentSnapshot) -> PkPhysiologyCoupling {
    PkPhysiologyCoupling {
        gfr_ml_min: snapshot.derived.gfr_ml_min,
        cl_hepatic_scale: snapshot.stocks.hepatic_synthetic_reserve,
        albumin_g_dl: snapshot.derived.plasma_albumin_g_dl,
        q_hepatic_l_min: snapshot.derived.hepatic_blood_flow_l_min,
        plasma_volume_l: snapshot.stocks.plasma_volume_l,
    }
}

/// Isolated renal contribution to clearance. Apply only once, before
/// adding any separate change of the nonrenal branch.
pub fn renal_drug_clearance_scale(
    fe_renal: f64,
    gfr_live: f64,
    gfr_ref: f64,
) -> Result<f64, String> {
    if !(0.0..=1.).contains(&fe_renal)
        || !gfr_live.is_finite()
        || gfr_live < 0.
        || !gfr_ref.is_finite()
        || gfr_ref <= 0.
    {
        return Err("invalid renal clearance inputs".into());
    }
    let factor = 1. - fe_renal + fe_renal * gfr_live / gfr_ref;
    if !factor.is_finite() {
        return Err("renal clearance scale overflow".into());
    }
    Ok(factor)
}

impl Module {
    pub fn new(drive: CardiorenalDrive) -> Result<Self, String> {
        drive.validate()?;
        Ok(Self { drive })
    }
}

impl FluxModule for Module {
    fn owner(&self) -> OwnerDomain {
        OwnerDomain::CardiorenalPk
    }

    fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
        self.with_law(s, evaluate_renal_hemodynamics(s, &self.drive), None)
            .map(|parcel| parcel.proposals)
    }
}

fn vasopressin(v: &Intensives, underfill: f64) -> f64 {
    (0.07 * (v.effective_tonicity_mosm_kg - 290.) + 0.4 * underfill).clamp(-0.7, 2.)
}

pub(crate) fn avp_drive(s: &CompartmentSnapshot) -> f64 {
    vasopressin(&s.derived, underfilling(s.subject, &s.stocks, &s.derived))
}

// Vapour carries no salts. Sweat secretion has its own surface ledger.
pub(crate) fn insensible_water_ml_min(
    subject: Subject, area: f64, vent_scale: f64, core_c: f64, rh: f64,
) -> f64 {
    let (bsa, ve) = if subject == Subject::MaleRef { (1.90, 7.2) } else { (1.66, 6.2) };
    let gradient = ((1. - 0.50 * rh) / (1. - 0.50 * 0.45)).clamp(0.55, 1.35);
    let skin = 240. * bsa * area / 1440. * gradient * (1. + 0.13 * (core_c - 37.).max(0.));
    skin + ve * vent_scale * (44. - 23. * rh) / 1000.
}

fn zero_loss(v: &f64) -> bool { *v == 0. }

/// Gross urinary and companion transfers for an accepted solver interval.
/// The existing water integral retains its microsecond arithmetic. These
/// amounts never participate in stock updates or checkpoint identity.
#[derive(Clone, Copy, Debug, Default, Serialize)]
pub(crate) struct RenalAmounts {
    #[serde(skip_serializing_if = "zero_loss")]
    pub insensible_water_ml: f64,
    pub sodium_mmol: f64,
    pub potassium_mmol: f64,
    pub chloride_mmol: f64,
    pub glucose_mmol: f64,
    pub ketone_mmol: f64,
    pub ammonium_mmol: f64,
    pub maintenance_water_ml: f64,
    pub maintenance_sodium_mmol: f64,
    pub maintenance_potassium_mmol: f64,
    pub colonic_potassium_mmol: f64,
}
impl RenalAmounts {
    pub(crate) fn add_scaled(&mut self, other: Self, scale: f64) {
        self.insensible_water_ml += other.insensible_water_ml * scale;
        self.sodium_mmol += other.sodium_mmol * scale;
        self.potassium_mmol += other.potassium_mmol * scale;
        self.chloride_mmol += other.chloride_mmol * scale;
        self.glucose_mmol += other.glucose_mmol * scale;
        self.ketone_mmol += other.ketone_mmol * scale;
        self.ammonium_mmol += other.ammonium_mmol * scale;
        self.maintenance_water_ml += other.maintenance_water_ml * scale;
        self.maintenance_sodium_mmol += other.maintenance_sodium_mmol * scale;
        self.maintenance_potassium_mmol += other.maintenance_potassium_mmol * scale;
        self.colonic_potassium_mmol += other.colonic_potassium_mmol * scale;
    }
}

pub(crate) struct Parcel {
    pub proposals: Vec<FluxProposal>,
    pub amounts: RenalAmounts,
    // Gross flow participating in this transfer, distinct from the
    // instantaneous, unconstrained filtration-law readout.
    pub urine_ml_min: f64,
    pub displaced_water_ml: f64,
}

impl Module {
    pub(crate) fn with_law(
        &self,
        s: &CompartmentSnapshot,
        law: RenalLawOutput,
        age: Option<f64>,
    ) -> Result<Parcel, String> {
        self.with_intake(s, law, age, MaintenanceIntake::Adaptive)
    }

    pub(crate) fn with_intake(
        &self,
        s: &CompartmentSnapshot,
        law: RenalLawOutput,
        age: Option<f64>,
        maintenance: MaintenanceIntake,
    ) -> Result<Parcel, String> {
        self.with_evaporation(s, law, age, maintenance, 0., Vec::new(), None)
    }

    pub(crate) fn with_evaporation(
        &self, s: &CompartmentSnapshot, law: RenalLawOutput, age: Option<f64>,
        maintenance: MaintenanceIntake, vapour_ml: f64, mut proposals: Vec<FluxProposal>,
        meal_minerals: Option<[f64; 3]>,
    ) -> Result<Parcel, String> {
        let live = age.is_some();
        let d = &self.drive;
        d.validate()?;
        let dt = s.dt_h;
        if !dt.is_finite() || dt < 0. || !s.time_h.is_finite() || s.time_h < 0. {
            return Err("invalid cardiorenal interval".into());
        }
        if dt == 0. {
            return Ok(Parcel { proposals, urine_ml_min: 0., displaced_water_ml: 0., amounts: RenalAmounts::default() });
        }
        if d.injury_severity > 0. && s.time_h < d.injury_onset_h && d.injury_onset_h < s.time_h + dt
        {
            return Err("split cardiorenal step at injury onset".into());
        }
        let x = s.stocks;
        let v = s.derived;
        let base = CompartmentState::reference(s.subject);
        let r = Rest::of(s.subject);

        let minutes = dt * 60.;
        let perfusion = (1. - v.co_l_min / r.co).max(0.);
        // Prostaglandin withdrawal and loss of angiotensin tone have
        // opposing sites of action. Store log resistance, not a GFR override.
        let aff = (0.23 * d.diclofenac * (1. + perfusion)).ln_1p() + law.tgf_aff_log;
        let tone = age.map_or(1., |h| (-h / (24. * 28.)).exp());
        let eff = (-0.20 * d.lisinopril * (tone + perfusion)).ln_1p();
        let relaxation = -(-dt / 0.5).exp_m1();

        // Basal intake balances reference excretion exactly. The net
        // deviations below are external exchanges relative to that diet,
        // including retention when the kidney cannot excrete the intake.
        // A sustained challenge has ad-libitum maintenance, not an infinite
        // fixed salt infusion. Relax net intake towards deficits on a multi-day
        // clock. Intake cannot become negative and is explicitly on the ledger.
        let intake = |basal: f64, deficit: f64| {
            if live {
                (basal + deficit / (72. * 60.)).max(0.)
            } else {
                basal
            }
        };
        let water_deficit =
            base.ecf_l() + base.intracellular_volume_l - x.ecf_l() - x.intracellular_volume_l;
        let background = match maintenance {
            // Adaptive maintenance replaces reference urine. Include
            // the obligatory urea-water increment to the extent that
            // amino-acid loading recruits renal reserve. Do not replace
            // diuretic losses, or add maintenance to scheduled drinks.
            MaintenanceIntake::Adaptive => intake(
                r.urine + law.nitrogen_load * law.urea_water_ml_min, 1000. * water_deficit),
            MaintenanceIntake::NoWater | MaintenanceIntake::NoWaterOrSalts => 0.,
        };
        let displaced = (background * law.ad_lib_suppression).min(law.replacement_limit_ml_min);
        let background = background - displaced;
        let water = (law.urine_flow_ml_min - background) * minutes / 1000.;
        let keto = law.urine_ketone_mmol_min * minutes;
        let ammonium = law.urine_nh4_mmol_min;
        let salts = |basal, deficit| match maintenance {
            MaintenanceIntake::NoWaterOrSalts => 0.,
            _ => intake(basal, deficit),
        };
        let diet_na = salts(0.105, base.sodium_ecf_mmol - x.sodium_ecf_mmol);
        let diet_k = salts(
            0.0735,
            base.potassium_ecf_mmol + base.potassium_icf_mmol
                - x.potassium_ecf_mmol
                - x.potassium_icf_mmol,
        );
        let na = (law.urine_na_mmol_min - diet_na) * minutes;
        // Reduced electroneutral faecal KCl boundary, outside the urine
        // ledger. scale_capacity() applies to nephrons alone.
        let k = (law.urine_k_mmol_min + law.colonic_k_mmol_min - diet_k) * minutes;
        let cl = (law.urine_cl_mmol_min + law.colonic_k_mmol_min - (diet_na + diet_k)) * minutes;
        let glucose = law.urine_glucose_mmol_min * minutes;
        // Conservatively limit the entire parcel with the same multiplier.
        // Exact depletion of a positive volume is forbidden by the bus.
        let mut fraction = 1_f64;
        for (withdrawal, stock) in [
            (water, 0.9 * x.plasma_volume_l),
            (vapour_ml / 1000., 0.9 * x.interstitial_volume_l),
            (na, x.sodium_ecf_mmol),
            (k, x.potassium_ecf_mmol),
            (cl, x.chloride_ecf_mmol),
            (glucose, x.glucose_ecf_mmol),
            (keto, x.ketone_ecf_mmol),
        ] {
            if !withdrawal.is_finite() {
                return Err("nonfinite urinary loss".into());
            }
            if withdrawal > stock {
                fraction = fraction.min(stock / withdrawal);
            }
        }
        let minerals = mineral::renal_with_meal(s, &law, d, meal_minerals);
        let [po4, mg, ca] = minerals.urine.map(|x| -x * fraction);
        let mut renal = FluxProposal::new(
            FluxChannel::Renal,
            Transfers {
                d_po4_ecf_mmol: po4,
                d_mg_ecf_mmol: mg,
                d_ca_ecf_mmol: ca,
                d_water_plasma_l: -water * fraction,
                d_na_ecf_mmol: -na * fraction,
                d_k_ecf_mmol: -k * fraction,
                d_cl_ecf_mmol: -cl * fraction,
                d_glucose_mmol: -glucose * fraction,
                d_ketone_mmol: -keto * fraction,
                d_hco3_ecf_mmol: ammonium * minutes * fraction,
                r_aff_log_delta: (aff - x.r_aff_log) * relaxation,
                r_eff_log_delta: (eff - x.r_eff_log) * relaxation,
                ..Default::default()
            },
            Boundary {
                po4_mmol: po4,
                mg_mmol: mg,
                ca_mmol: ca,
                water_l: -water * fraction,
                sodium_mmol: -na * fraction,
                potassium_mmol: -k * fraction,
                chloride_mmol: -cl * fraction,
                glucose_equiv_mmol: -glucose * fraction,
                ketone_mmol: -keto * fraction,
                bicarbonate_mmol: ammonium * minutes * fraction,
                ..Default::default()
            },
        );

        // Donor limits apply to renal withdrawal, never discard a committed GI receipt.
        let [p_in, mg_in, ca_in] = meal_minerals.unwrap_or_else(|| minerals.diet.map(|x| x * fraction));
        let bone_ca = minerals.bone_ca;
        let [pth, calc, fgf] = minerals.hormones;
        renal.mineral_step = [pth, calc, fgf, -po4, -mg, -ca, p_in, mg_in, ca_in, bone_ca];
        // ECF/ICF osmotic redistribution is distinct from Starling.
        // Cell tonicity follows tracked cellular K plus fixed osmoles.
        let cell_osm = 290. * base.intracellular_volume_l
            + 2. * (x.potassium_icf_mmol - base.potassium_icf_mmol);
        let ecf_osm = v.effective_tonicity_mosm_kg * x.ecf_l();
        if cell_osm <= 0. || ecf_osm <= 0. {
            return Err("invalid fluid osmotic content".into());
        }
        let icf_target = (x.ecf_l() + x.intracellular_volume_l) * cell_osm / (cell_osm + ecf_osm);
        let refill = (x.intracellular_volume_l - icf_target) * -(-dt / 0.25).exp_m1();
        // Normally Starling exchange and lymph alone govern refill.
        // For rapid isotonic salt depletion approximate accessible ECF
        // mixing by the normalized slope of the existing lymph filling
        // curve (d tanh / dz = 1 - tanh^2), falling as tissue empties.
        // Only share the donor-limited NET isotonic parcel, excluding
        // free water, pulmonary water and salt already replaced by diet.
        let lymph = lymph_delta_l_h(&x, &base);
        let mut to_plasma = lymph * dt;
        if law.loop_water_ml_min > 0. {
            let isotonic = (law.loop_water_ml_min * minutes / 1000.)
                .min(water.max(0.))
                .min(((na + k) / NA0).max(0.)) * fraction;
            let share = x.interstitial_volume_l / (x.interstitial_volume_l + x.plasma_volume_l);
            let mobile = 1. - (lymph.min(0.) / LYMPH_RESERVE_L_H).powi(2);
            to_plasma += share * mobile * isotonic;
        }
        if refill >= x.intracellular_volume_l
            || to_plasma - refill + vapour_ml * fraction / 1000. > x.interstitial_volume_l
            || water * fraction - to_plasma >= x.plasma_volume_l
        {
            return Err("insufficient volume for exchange; subdivide".into());
        }
        let mut fluid = FluxProposal::new(
            FluxChannel::Fluid,
            Transfers {
                d_po4_ecf_mmol: p_in + 0.60 * bone_ca,
                d_mg_ecf_mmol: mg_in,
                d_ca_ecf_mmol: ca_in + bone_ca,
                d_water_icf_l: -refill,
                d_water_isf_l: refill - to_plasma,
                d_water_plasma_l: to_plasma,
                ..Default::default()
            },
            Boundary {
                po4_mmol: p_in + 0.60 * bone_ca,
                mg_mmol: mg_in,
                ca_mmol: ca_in + bone_ca,
                ..Default::default()
            },
        );
        // Lower available exchange area as the interstitial reservoir
        // empties. The bus still owns both legs of the pressure flux.
        let area = (x.interstitial_volume_l / base.interstitial_volume_l)
            .min(1.)
            .powi(6);
        fluid.starling_l_h_mmhg = STARLING_L_H_MMHG * area;
        let evaporated = vapour_ml * fraction;
        if evaporated > 0. {
            let loss = evaporated / 1000.;
            // Skin and airway epithelium lose free water from the tissue side.
            fluid.delta.d_water_isf_l -= loss;
            fluid.boundary.water_l -= loss;
        }
        // The limiter applies to the whole exchange, including maintenance
        // intake. Integrating the unscaled output would report water that
        // never participated in this step.
        proposals.push(fluid);
        proposals.push(renal);
        Ok(Parcel {
            proposals,
            urine_ml_min: law.urine_flow_ml_min * fraction,
            displaced_water_ml: displaced * minutes * fraction,
            amounts: RenalAmounts {
                insensible_water_ml: evaporated,
                sodium_mmol: law.urine_na_mmol_min * minutes * fraction,
                potassium_mmol: law.urine_k_mmol_min * minutes * fraction,
                chloride_mmol: law.urine_cl_mmol_min * minutes * fraction,
                glucose_mmol: glucose * fraction,
                ketone_mmol: keto * fraction,
                ammonium_mmol: ammonium * minutes * fraction,
                maintenance_water_ml: background * minutes * fraction,
                maintenance_sodium_mmol: diet_na * minutes * fraction,
                maintenance_potassium_mmol: diet_k * minutes * fraction,
                colonic_potassium_mmol: law.colonic_k_mmol_min * minutes * fraction,
            },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const HOUR: u64 = 3_600_000_000;
    const SEX: [Subject; 2] = [Subject::FemaleRef, Subject::MaleRef];

    fn near(x: f64, y: f64, tol: f64) {
        assert!((x - y).abs() < tol, "{x} != {y} (absolute tolerance {tol})");
    }

    // The test harness plays the integrator role only on a *copy* of
    // the right boundary. Stage 0 still has its synthetic intensive
    // writer. No forged observation is ever committed or fed into a step.
    fn observe(
        state: &ConservationBusState,
        d: &CardiorenalDrive,
    ) -> (CompartmentSnapshot, RenalLawOutput, PkPhysiologyCoupling) {
        let mut right = state.snapshot(0).unwrap();
        assert_eq!(project_pk_coupling(&right), right.pk);
        let law = evaluate_renal_hemodynamics(&right, d);
        right.derived.renal_blood_flow_l_min = law.renal_blood_flow_l_min;
        right.derived.gfr_ml_min = law.gfr_ml_min;
        right.derived.urine_flow_ml_min = law.urine_flow_ml_min;
        let pk = project_pk_coupling(&right);
        assert_eq!(pk.gfr_ml_min, law.gfr_ml_min);
        assert_eq!(pk.plasma_volume_l, right.stocks.plasma_volume_l);
        assert_eq!(pk.q_hepatic_l_min, right.derived.hepatic_blood_flow_l_min);
        assert_eq!(pk.cl_hepatic_scale, right.stocks.hepatic_synthetic_reserve);
        assert_eq!(pk.albumin_g_dl, right.derived.plasma_albumin_g_dl);
        (right, law, pk)
    }

    #[test]
    fn r3_urea_replacement_requires_adaptive_access_and_substrate_load() {
        let module = Module::default();
        for sex in SEX {
            let s = ConservationBusState::reference(sex).snapshot(HOUR).unwrap();
            let mut law = evaluate_renal_hemodynamics(&s, &module.drive);
            let water = |q, mode| module.with_intake(&s, q, Some(0.), mode)
                .unwrap().amounts.maintenance_water_ml;
            let basal = water(law, MaintenanceIntake::Adaptive);
            // Isolate the carrier volume. High urea alone is not a diet signal.
            let mut isolated = law;
            isolated.urea_diuresis(sex, 8., 0.);
            assert!(isolated.urea_water_ml_min > 0.);
            assert_eq!(water(isolated, MaintenanceIntake::Adaptive), basal);
            let before = law.urine_flow_ml_min;
            law.nitrogen_load = 1.;
            law.urea_diuresis(sex, 8., 0.);
            let extra = water(law, MaintenanceIntake::Adaptive) - basal;
            assert!(extra > 0.);
            near(extra, 60. * (law.urine_flow_ml_min - before), 1e-12);
            for mode in [MaintenanceIntake::NoWater, MaintenanceIntake::NoWaterOrSalts] {
                assert_eq!(water(law, mode), 0.);
            }
        }
    }

    #[test]
    fn r3_ammonium_is_not_free_chloride_capacity() {
        for sex in SEX {
            let state = ConservationBusState::reference(sex);
            let mut s = state.snapshot(0).unwrap();
            let drive = CardiorenalDrive::default();
            let mut law = evaluate_renal_hemodynamics(&s, &drive);
            let cl = law.urine_cl_mmol_min;
            // Ketonuria plus a real deficit of base equivalents. The
            // existing NH4 term pays back part of the ketoanion loss.
            let ecf = s.stocks.ecf_l();
            s.stocks.hco3_ecf_mmol -= 8. * ecf;
            s.stocks.ketone_ecf_mmol += 4. * ecf;
            s.derived.ketone_mmol_l = s.stocks.ketone_ecf_mmol / ecf;
            law.couple(&s.stocks, &CompartmentState::reference(sex), &s.derived, &drive, false);
            let nh4 = law.urine_nh4_mmol_min;
            let spill = law.urine_ketone_mmol_min;
            let gap = law.urine_na_mmol_min + law.urine_k_mmol_min + nh4 - cl - spill;
            assert!(spill > nh4 && nh4 > 0.);
            assert!(gap.abs() < 1e-12);
            assert_eq!(law.urine_cl_mmol_min, cl);
            println!("NH4_R3 {sex:?} keto={spill} NH4={nh4} gap={gap} gap_if_reused={}", gap-nh4);
        }
    }

    #[test]
    fn matched125_renal_reserve() {
        for sex in SEX {
            let s = ConservationBusState::reference(sex).snapshot(0).unwrap();
            let drive = CardiorenalDrive::default();
            let reference = evaluate_renal_hemodynamics(&s, &drive);
            near(reference.gfr_ml_min, GFR0, 1e-12);
            let mut loaded = s;
            loaded.stocks.amino_acid_ecf_delta_mmol = 2. * s.stocks.ecf_l();
            assert_eq!(evaluate_renal_hemodynamics(&loaded, &drive), reference);
            loaded.stocks.urea_tbw_delta_mmol = s.stocks.stores(sex).tbw;
            loaded.derived.serum_urea_mmol_l = 6.;
            let mut retained = loaded;
            retained.stocks.amino_acid_ecf_delta_mmol = 0.;
            assert_eq!(nitrogen_load(sex, &retained.stocks, 6.), 0.);
            assert_eq!(nitrogen_load(sex, &loaded.stocks, 5.), 0.);
            let law = evaluate_renal_hemodynamics(&loaded, &drive);
            let urine = Rest::of(sex).urine;
            assert_eq!(urea_fe(sex, urine, 0., GFR0), 0.5);
            assert_eq!(urea_fe(sex, urine, law.nitrogen_load, law.gfr_ml_min), 0.63);
            near(law.gfr_ml_min / reference.gfr_ml_min, 1. + AA_RESERVE, 1e-12);
            let reduced = evaluate_at_capacity(sex, 0., &loaded.stocks, &loaded.derived, &drive, 0.25).0;
            assert!(reduced.gfr_ml_min > reference.gfr_ml_min && reduced.gfr_ml_min < law.gfr_ml_min);
        }
    }

    #[test]
    fn renal_oxygen_separates_plasma_supply_transport_and_arterial_content() {
        for sex in SEX {
            let state = ConservationBusState::reference(sex);
            let (s, mut law, _) = observe(&state, &Module::default().drive);
            let v = &s.derived;
            let a = law.oxygen_delivery(v, 20.);
            near(a.red_cell_flow_ml_min + a.plasma_flow_ml_min,
                1000. * v.renal_blood_flow_l_min, 1e-10);
            near(a.plasma_flow_ml_min * law.filtration_fraction, v.gfr_ml_min, 1e-10);
            near(a.delivery_ml_min, v.renal_blood_flow_l_min * 200., 1e-10);
            near(a.filtered_na_mmol_min, 14.7, 1e-10);
            near(a.net_reabsorbed_na_mmol_min, 14.595, 1e-10);
            let b = law.oxygen_delivery(v, 10.);
            assert_eq!(b.delivery_ml_min * 2., a.delivery_ml_min);
            assert_eq!(b.net_reabsorbed_na_mmol_min, a.net_reabsorbed_na_mmol_min);
            assert_eq!(b.na_mmol_per_ml_o2_delivered.unwrap(),
                2. * a.na_mmol_per_ml_o2_delivered.unwrap());
            // A zero clearance need not mean an unperfused bed.
            law.gfr_ml_min = 0.;
            law.urine_na_mmol_min = 0.;
            assert_eq!(law.oxygen_delivery(v, 20.).na_mmol_per_ml_o2_delivered, Some(0.));
            law.renal_blood_flow_l_min = 0.;
            let zero = law.oxygen_delivery(v, 20.);
            assert_eq!(zero.delivery_ml_min, 0.);
            assert_eq!(zero.na_mmol_per_ml_o2_delivered, None);
        }
    }

    #[test]
    fn limited_renal_parcel_reconciles_gross_flow_with_net_water() {
        let module = Module::default();
        for sex in SEX {
            let state = ConservationBusState::reference(sex);
            let s = state.snapshot(HOUR).unwrap();
            let mut law = evaluate_renal_hemodynamics(&s, &module.drive);
            let nominal = module.with_law(&s, law, Some(0.)).unwrap();
            assert_eq!(nominal.urine_ml_min, law.urine_flow_ml_min);
            // Isolate the donor limit by requesting twice the available
            // glucose with an independent, modest flow of water.
            law.urine_glucose_mmol_min = 2. * s.stocks.glucose_ecf_mmol / 60.;
            law.urine_flow_ml_min = 3.;
            let parcel = module.with_law(&s, law, Some(0.)).unwrap();
            let renal = parcel.proposals.iter().find(|p| p.channel == FluxChannel::Renal).unwrap();
            near(-renal.boundary.glucose_equiv_mmol, s.stocks.glucose_ecf_mmol, 1e-10);
            near(parcel.urine_ml_min, 1.5, 1e-12);
            near(parcel.urine_ml_min * 60. + renal.boundary.water_l * 1000.,
                Rest::of(sex).urine * 30., 1e-10);
            // Every gross amount must have the same half-sized parcel as
            // water, including inflows that cancel on the net boundary.
            let a = parcel.amounts;
            near(a.glucose_mmol, s.stocks.glucose_ecf_mmol, 1e-10);
            near(a.sodium_mmol, law.urine_na_mmol_min * 30., 1e-10);
            near(a.potassium_mmol, law.urine_k_mmol_min * 30., 1e-10);
            near(a.chloride_mmol, law.urine_cl_mmol_min * 30., 1e-10);
            near(a.maintenance_water_ml, Rest::of(sex).urine * 30., 1e-10);
            near(a.maintenance_sodium_mmol, 0.105 * 30., 1e-10);
            near(a.maintenance_potassium_mmol, 0.0735 * 30., 1e-10);
        }
    }

    #[test]
    fn scheduled_dilution_requires_expansion_and_low_osmolality() {
        // Check the original limits even with maximal prior withdrawal.
        for subject in SEX {
            let s = ConservationBusState::reference(subject).snapshot(0).unwrap();
            let mut dilute = s.derived;
            dilute.plasma_osmolality_mosm_kg = 280.;
            dilute.serum_na_mmol_l = 135.;
            let mut full = s.stocks;
            full.interstitial_volume_l += 0.5;
            let d = CardiorenalDrive::default();
            let initial = evaluate_renal_hemodynamics(&s, &d);
            let mut law = initial;
            law.oral_dilution(subject, &s.stocks, &dilute, &d, 1., 0.);
            assert_eq!(law, initial);
            let mut isotonic = s.derived;
            isotonic.plasma_osmolality_mosm_kg = 289.;
            law.oral_dilution(subject, &full, &isotonic, &d, 1., 0.);
            assert_eq!(law, initial);
            let mut low_output = dilute;
            low_output.co_l_min *= 0.5;
            law.oral_dilution(subject, &full, &low_output, &d, 1., 0.);
            assert_eq!(law, initial);
            let blocked = CardiorenalDrive { furosemide: 1., ..d };
            law.oral_dilution(subject, &full, &dilute, &blocked, 1., 0.);
            assert_eq!(law, initial);
            law.oral_dilution(subject, &full, &dilute, &d, 1., 0.);
            near(law.urine_flow_ml_min, 14., 1e-12);
            law.urine_flow_ml_min = initial.urine_flow_ml_min;
            assert_eq!(law, initial);
            law.gfr_ml_min = 30.;
            law.oral_dilution(subject, &full, &dilute, &d, 1., 0.);
            near(law.urine_flow_ml_min, 4.5, 1e-12);
        }
    }

    #[test]
    fn serial_oral_response_is_causal_and_composes() {
        for (prior, drive) in [
            ([0., 0.], 1.), ([0.8, 0.15], 0.), ([0.45, 0.91], 0.32),
            ([0.33, 0.14], RenalLawOutput::ONSET),
        ] {
            let response = |x, t| RenalLawOutput::duct_response(x, drive, 0.25, t);
            let (same, instant) = response(prior, 0.);
            assert_eq!(same, prior);
            assert_eq!(instant, prior[1]);
            let (end, m) = response(prior, 12.);
            let (cut, a) = response(prior, 4.375);
            let (tail, b) = response(cut, 7.625);
            near(tail[0], end[0], 1e-12);
            near(tail[1], end[1], 1e-12);
            near(a * 4.375 + b * 7.625, m * 12., 1e-12);
            if drive == 1. {
                near(end[0], 0.5, 1e-12);
                assert!(0. < a && a < m && m < b && b < end[1] && end[1] < end[0]);
            } else if drive == 0. {
                near(response(prior, 30.).0[0], prior[0] / std::f64::consts::E, 1e-12);
            } else if drive == RenalLawOutput::ONSET {
                assert_eq!(end[0], prior[0]);
            }
        }
    }

    #[test]
    fn serial_oral_bound_uses_live_clearance_and_does_not_move_solutes() {
        for subject in SEX {
            let s = ConservationBusState::reference(subject).snapshot(0).unwrap();
            let d = CardiorenalDrive { oral_law: crate::systemic_homeostasis_t2::drink::Law::OralV4, ..Default::default() };
            let mut law = evaluate_renal_hemodynamics(&s, &d);
            let supply = 0.15 * law.gfr_ml_min;
            let low = law.dilution_limit(subject, 1., supply);
            let high = law.dilution_limit(subject, 5., supply);
            assert!(low > 0. && low < high && high <= supply);
            assert_eq!(law.dilution_limit(subject, 5., 0.), 0.);
            let initial = law;
            law.urine_glucose_mmol_min += 0.01;
            assert!(law.dilution_limit(subject, 1., supply) > low);
            let mut x = s.stocks;
            x.interstitial_volume_l += 0.5;
            let mut v = s.derived;
            v.plasma_osmolality_mosm_kg = 280.;
            v.serum_na_mmol_l = 135.;
            for (dilute, dt) in [(&s.derived, 12.), (&v, 0.), (&v, 12.)] {
                let mut probe = initial;
                probe.oral_kinetics(subject, &x, dilute, &d, [0.; 2], dt);
                if dt > 0. && dilute.serum_na_mmol_l < 140. {
                    assert!(initial.urine_flow_ml_min < probe.urine_flow_ml_min);
                    assert!(probe.urine_flow_ml_min <= high);
                } else {
                    assert_eq!(probe.urine_flow_ml_min, initial.urine_flow_ml_min);
                }
                probe.urine_flow_ml_min = initial.urine_flow_ml_min;
                assert_eq!(probe, initial);
            }
        }
    }

    #[test]
    fn oral_reserve_half_life_and_safety_limits() {
        for subject in SEX {
            let s = ConservationBusState::reference(subject).snapshot(0).unwrap();
            let mut dilute = s.derived;
            dilute.plasma_osmolality_mosm_kg = 280.;
            dilute.serum_na_mmol_l = 135.;
            let mut full = s.stocks;
            full.interstitial_volume_l += 0.5;
            let d = CardiorenalDrive::default();
            let initial = evaluate_renal_hemodynamics(&s, &d);
            let run = |prev, dt| {
                let mut law = initial;
                let end = law.oral_dilution(subject, &full, &dilute, &d, prev, dt);
                (end, law.urine_flow_ml_min)
            };
            let (end, flow) = run(0., 12.);
            near(end, 0.5, 1e-12);
            let (mid, a) = run(0., 4.5);
            let (tail, b) = run(mid, 7.5);
            near(tail, end, 1e-12);
            near(a * 4.5 + b * 7.5, flow * 12., 1e-12);
            assert!(a < b && b < 14.);
            assert_eq!(run(end, 0.).0, end);

            // Residual withdrawal cannot force water out after a loss
            // of filtration, electrolyte dilution or effective filling.
            let mut low = dilute;
            low.co_l_min *= 0.5;
            for (x, v) in [(&s.stocks, &dilute), (&full, &s.derived), (&full, &low)] {
                let mut law = initial;
                near(law.oral_dilution(subject, x, v, &d, end, 30.), end / std::f64::consts::E, 1e-12);
                assert_eq!(law, initial);
            }
            let mut law = initial;
            law.gfr_ml_min = 0.;
            law.oral_dilution(subject, &full, &dilute, &d, end, 5.);
            assert_eq!(law.urine_flow_ml_min, initial.urine_flow_ml_min);
        }
    }

    #[test]
    fn free_water_dominance_needs_sustained_withdrawal() {
        for subject in SEX {
            let s = ConservationBusState::reference(subject).snapshot(0).unwrap();
            let mut x = s.stocks;
            x.interstitial_volume_l += 0.5;
            let d = CardiorenalDrive::default();
            let initial = evaluate_renal_hemodynamics(&s, &d);
            for osm in [280., 283.] {
                let mut v = s.derived;
                v.plasma_osmolality_mosm_kg = osm;
                v.serum_na_mmol_l = 135.;
                let mut instant = initial;
                assert_eq!(instant.oral_dilution(subject, &x, &v, &d, 0., 0.), 0.);
                let solute = 700. / osm;
                near(instant.urine_flow_ml_min - solute, solute, 1e-12);
                let mut recruited = initial;
                recruited.oral_dilution(subject, &x, &v, &d, 0., 12.);
                assert!(recruited.urine_flow_ml_min > instant.urine_flow_ml_min);
                assert!(recruited.urine_flow_ml_min < 14.);

                // The cap applies only to additional oral clearance. It
                // cannot suppress an existing obligatory or osmotic flow.
                for rate in [8., 16.] {
                    let mut high = initial;
                    high.urine_flow_ml_min = rate;
                    high.oral_dilution(subject, &x, &v, &d, 0., 0.);
                    assert_eq!(high.urine_flow_ml_min, rate);
                    high.oral_dilution(subject, &x, &v, &d, 0., 12.);
                    assert!(high.urine_flow_ml_min >= rate);
                }
            }
        }
    }

    #[test]
    fn live_particles_and_finite_ecf_bound_survive_residual_withdrawal() {
        use crate::systemic_homeostasis_t2::drink::Law;
        for subject in SEX {
            let s = ConservationBusState::reference(subject).snapshot(60_000_000).unwrap();
            let d = CardiorenalDrive { oral_law: Law::OralV5, ..Default::default() };
            let mut law = evaluate_renal_hemodynamics(&s, &d);
            let before = law.oral_particles(subject, 5., 2.);
            let mineral = mineral::renal_with_meal(&s, &law, &d, Some([0.; 3]))
                .urine.iter().sum::<f64>();
            assert!(mineral > 0.);
            law.mineral_particles_mosm_min = mineral;
            near(law.oral_particles(subject, 5., 2.) - before, mineral, 1e-12);

            let mut dilute = s.derived;
            dilute.plasma_osmolality_mosm_kg = 284.;
            dilute.serum_na_mmol_l = 137.;
            let mut zero = law;
            zero.oral_kinetics(subject, &s.stocks, &dilute, &d, [1.; 2], 5.);
            assert_eq!(zero, law);

            let mut deficit = s.stocks;
            deficit.interstitial_volume_l -= 0.01;
            zero.oral_kinetics(subject, &deficit, &dilute, &d, [1.; 2], 5.);
            assert_eq!(zero, law);

            let mut small = s.stocks;
            small.interstitial_volume_l += 0.001;
            let mut out = law;
            out.oral_kinetics(subject, &small, &dilute, &d, [1.; 2], 5.);
            let paid_l = (out.urine_flow_ml_min - law.urine_flow_ml_min) * 5. / 1000.;
            assert!(paid_l > 0. && paid_l <= small.ecf_l() - s.stocks.ecf_l() + 1e-15);
            let mut isotonic = law;
            isotonic.oral_kinetics(subject, &small, &s.derived, &d, [1.; 2], 5.);
            assert_eq!(isotonic, law);
        }
    }

    #[test]
    fn oral_v6_dilute_recovery_crosses_euvolemia_but_respects_pressure_and_tonicity() {
        for subject in SEX {
            let s = ConservationBusState::reference(subject).snapshot(60_000_000).unwrap();
            let d = CardiorenalDrive { oral_law: OralLaw::OralV6, ..Default::default() };
            let basal = evaluate_renal_hemodynamics(&s, &d);
            let q = basal.urine_flow_ml_min;
            let mut x = s.stocks;
            x.intracellular_volume_l += 0.15;
            let mut v = s.derived;
            v.serum_na_mmol_l = 139.;
            v.plasma_osmolality_mosm_kg = 288.;
            let run = |x: &CompartmentState, v: &Intensives, prior| {
                let mut out = basal;
                let next = out.oral_kinetics(subject, x, v, &d, prior, 5.);
                (out, next)
            };
            for offset in [-0.001, 0., 0.001] {
                let mut test = x;
                test.interstitial_volume_l += offset;
                let (active, _) = run(&test, &v, [1.; 2]);
                assert!(active.urine_flow_ml_min > q);
                assert!(active.urine_flow_ml_min <= 0.15 * active.gfr_ml_min);
                assert_eq!(active.urine_na_mmol_min, basal.urine_na_mmol_min);
                assert_eq!(active.urine_nh4_mmol_min, basal.urine_nh4_mmol_min);
            }
            let (quiet, _) = run(&s.stocks, &s.derived, [0.; 2]);
            assert_eq!(quiet, basal);
            let (recovering, next) = run(&x, &s.derived, [1.; 2]);
            assert!(recovering.urine_flow_ml_min > q && next[1] < 1.);
            let mut high = s.derived;
            high.plasma_osmolality_mosm_kg = 295.;
            assert_eq!(run(&x, &high, [1.; 2]).0, basal);
            v.map_mmhg *= 0.7;
            assert_eq!(run(&x, &v, [1.; 2]).0, basal);
        }
    }

    #[test]
    fn oral_v6_capacity_is_not_a_second_nitrogen_debit_or_hidden_intake() {
        for subject in SEX {
            let s = ConservationBusState::reference(subject).snapshot(60_000_000).unwrap();
            let d = CardiorenalDrive { oral_law: OralLaw::OralV6, ..Default::default() };
            let basal = evaluate_renal_hemodynamics(&s, &d);
            let cr = if subject == Subject::MaleRef { 0.090 } else { 0.075 };
            near(basal.reference_particles(subject), (cr + 2. * 0.28) * basal.gfr_ml_min / 1000., 1e-14);
            let mut v = s.derived;
            v.serum_na_mmol_l = 136.;
            v.plasma_osmolality_mosm_kg = 282.;
            let mut out = basal;
            out.oral_kinetics(subject, &s.stocks, &v, &d, [1.; 2], 5.);
            let module = Module::default();
            let intake = |q, mode| module.with_intake(&s, q, Some(0.), mode).unwrap().amounts;
            let full = intake(out, MaintenanceIntake::Adaptive);
            let control = intake(basal, MaintenanceIntake::Adaptive);
            assert!(control.maintenance_water_ml > 0.);
            assert_eq!(full.maintenance_water_ml, 0.);
            let mut tiny = out;
            tiny.replacement_limit_ml_min = 0.001;
            let parcel = module.with_intake(&s, tiny, Some(0.), MaintenanceIntake::Adaptive).unwrap();
            near(parcel.displaced_water_ml, 0.001, 1e-15);
            near(control.maintenance_water_ml - parcel.amounts.maintenance_water_ml, 0.001, 1e-15);
            let restricted = module.with_intake(&s, tiny, Some(0.), MaintenanceIntake::NoWater).unwrap();
            assert_eq!(restricted.displaced_water_ml, 0.);
            assert_eq!(full.maintenance_sodium_mmol, control.maintenance_sodium_mmol);
            assert_eq!(full.ammonium_mmol, control.ammonium_mmol);
            assert_eq!(intake(out, MaintenanceIntake::NoWater).maintenance_water_ml, 0.);
            out.gfr_ml_min = 0.;
            out.urine_flow_ml_min = 0.;
            out.oral_kinetics(subject, &s.stocks, &v, &d, [1.; 2], 5.);
            assert_eq!(out.urine_flow_ml_min, 0.);
            assert_eq!(out.reference_particles(subject), 0.);
            for c in [0., 0.5, 1.] {
                let f = |z| RenalLawOutput::recruited_fraction(z, c);
                assert_eq!(f(0.), 0.);
                assert_eq!(f(c), c);
                assert_eq!(f(1.), 1.);
                for i in 0..100 {
                    assert!(f(i as f64 / 100.) <= f((i + 1) as f64 / 100.));
                }
            }
        }
    }

    #[test]
    fn oral_v5_volume_does_not_gate_the_sensor_twice() {
        for subject in SEX {
            let s = ConservationBusState::reference(subject).snapshot(0).unwrap();
            let mut v = s.derived;
            v.plasma_osmolality_mosm_kg = 287.;
            v.serum_na_mmol_l = 138.5;
            let mut x = s.stocks;
            x.interstitial_volume_l += 0.0025 * x.ecf_l();
            let half = RenalLawOutput::oral_signal(subject, &x, &v, OralLaw::OralV5, 0.);
            x.interstitial_volume_l += 0.1;
            let full = RenalLawOutput::oral_signal(subject, &x, &v, OralLaw::OralV5, 0.);
            near(half.expansion, 0.5, 1e-12);
            assert_eq!(full.expansion, 1.);
            assert_eq!(half.withdrawal, full.withdrawal);
            let law = evaluate_renal_hemodynamics(&s, &CardiorenalDrive::default());
            let supply = 0.15 * law.gfr_ml_min;
            let flow = |w| law.recruited_flow(subject, 5., supply, w);
            assert_eq!(flow(0.), law.urine_flow_ml_min);
            assert!(flow(0.) < flow(0.5) && flow(0.5) < flow(1.) && flow(1.) <= supply);
            near(flow(1.), law.flow_at_osmolality(subject, 5., supply, 55.), 1e-12);
            let basal = 1000. * law.oral_particles(subject, 5., flow(0.)) / flow(0.);
            let expected = basal * (55. / basal).powf(0.5_f64.powf(0.65));
            near(1000. * law.oral_particles(subject, 5., flow(0.5)) / flow(0.5), expected, 1e-12);
        }
    }

    #[test]
    fn prior_withdrawal_cannot_overdraw_a_nearly_isotonic_ecf() {
        for subject in SEX {
            let s = ConservationBusState::reference(subject).snapshot(0).unwrap();
            let mut full = s.stocks;
            full.interstitial_volume_l += 0.5;
            let d = CardiorenalDrive::default();
            let initial = evaluate_renal_hemodynamics(&s, &d);
            // A preceding water load left a strong signal, but subsequent
            // near-isotonic expansion leaves little water to remove safely.
            for (na_drop, osm_drop) in [(1e-5, 0.1), (0.1, 1e-5)] {
                let mut v = s.derived;
                v.serum_na_mmol_l = 140. - na_drop;
                v.plasma_osmolality_mosm_kg = 290. - osm_drop;
                let mut law = initial;
                let next = law.oral_dilution(subject, &full, &v, &d, 1., 5.);
                let clearance = (law.urine_flow_ml_min - initial.urine_flow_ml_min) * 5.;
                let available = 1000. * full.ecf_l() * (na_drop / 140.).min(osm_drop / 290.);
                assert!(next > 0. && next < 1.);
                assert!(clearance > 0. && clearance <= available + 1e-11,
                    "{subject:?} increment {clearance} mL exceeds {available} mL");
            }
        }
    }

    #[test]
    fn resting_reference_and_pressure_surface() {
        let m = Module::default();
        let e = ConservationStepEngine::new(&[&m]).unwrap();
        for sex in SEX {
            let mut state = ConservationBusState::reference(sex);
            let (s, base, _) = observe(&state, &m.drive);
            near(base.gfr_ml_min, 105., 1e-10);
            near(
                base.pt_na_fraction,
                if sex == Subject::FemaleRef {
                    0.60
                } else {
                    0.70
                },
                1e-12,
            );
            assert_eq!(base.urine_glucose_mmol_min, 0.);
            for _ in 1..=72 {
                let result = e.step(&mut state, HOUR).unwrap();
                let r = result.snapshot;
                near(r.stocks.plasma_volume_l, s.stocks.plasma_volume_l, 1e-9);
                near(
                    r.stocks.interstitial_volume_l,
                    s.stocks.interstitial_volume_l,
                    1e-9,
                );
                near(
                    r.stocks.intracellular_volume_l,
                    s.stocks.intracellular_volume_l,
                    1e-9,
                );
                near(r.derived.serum_na_mmol_l, 140., 1e-9);
                near(r.derived.serum_k_mmol_l, 4.2, 1e-9);
                near(r.derived.gfr_ml_min, 105., 1e-9);
                audit(result.audit);
            }
            for map in [80., 82.45, 89., 92.75, 104.3, 118.9, 129.8, 130.] {
                for noise in [-0.4, 0., 0.4] {
                    let mut p = s;
                    p.derived.map_mmhg = map;
                    p.derived.cvp_mmhg += noise;
                    let out = evaluate_renal_hemodynamics(&p, &m.drive);
                    assert!(
                        (out.gfr_ml_min / 105. - 1.).abs() < 0.06,
                        "{sex:?} {map} {noise} {out:?}"
                    );
                    near(
                        out.gfr_ml_min,
                        out.kf_glom_ml_min_mmhg * out.net_filtration_mmhg,
                        1e-9,
                    );
                }
            }
            let mut prev = base.gfr_ml_min;
            for cvp in [7., 10., 16., 22., 27.] {
                let mut p = s;
                p.derived.cvp_mmhg = cvp;
                let out = evaluate_renal_hemodynamics(&p, &m.drive);
                assert!(out.gfr_ml_min < prev && out.urine_flow_ml_min < base.urine_flow_ml_min);
                prev = out.gfr_ml_min;
            }
            let mut prev = base.gfr_ml_min;
            for fold in [0.995, 0.92, 0.81, 0.80, 0.79, 0.64, 0.49] {
                let mut p = s;
                p.derived.co_l_min *= fold;
                p.derived.hepatic_blood_flow_l_min *= fold;
                let out = evaluate_renal_hemodynamics(&p, &m.drive);
                assert!(out.gfr_ml_min < prev && out.gfr_ml_min > 0.);
                prev = out.gfr_ml_min;
            }
            let mut p = s;
            p.derived.map_mmhg = 60.;
            assert!(evaluate_renal_hemodynamics(&p, &m.drive).gfr_ml_min < 0.65 * base.gfr_ml_min);
            p = s;
            p.derived.plasma_albumin_g_dl += 0.5;
            assert!(evaluate_renal_hemodynamics(&p, &m.drive).gfr_ml_min < base.gfr_ml_min);
        }
    }

    // The other three owners furnish independent, declared boundary
    // perturbations. No production state constructor or bus adapter is
    // bypassed. Each seed is a single finite transfer at the initial edge.
    struct Seed(OwnerDomain, FluxProposal);
    impl FluxModule for Seed {
        fn owner(&self) -> OwnerDomain {
            self.0
        }
        fn propose(&self, _: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
            Ok(vec![self.1])
        }
    }
    fn seed(sex: Subject, hf: bool, glucose: Option<f64>) -> ConservationBusState {
        let mut state = ConservationBusState::reference(sex);
        if !hf && glucose.is_none() {
            return state;
        }
        let x = CompartmentState::reference(sex);
        let w = if hf { 0.30 * x.plasma_volume_l } else { 0. };
        let load = Seed(
            OwnerDomain::LiverCoagBrain,
            FluxProposal::new(
                FluxChannel::Haemostasis,
                Transfers {
                    d_water_plasma_l: w,
                    d_na_ecf_mmol: 140. * w,
                    d_k_ecf_mmol: 4.2 * w,
                    d_cl_ecf_mmol: 104. * w,
                    d_albumin_g: 43. * w,
                    ..Default::default()
                },
                Boundary {
                    water_l: w,
                    sodium_mmol: 140. * w,
                    potassium_mmol: 4.2 * w,
                    chloride_mmol: 104. * w,
                    albumin_g: 43. * w,
                    ..Default::default()
                },
            ),
        );
        let heart = Seed(
            OwnerDomain::LungCirculation,
            FluxProposal::new(
                FluxChannel::Circulation,
                Transfers {
                    contractility_log_delta: if hf { 0.66_f64.ln() } else { 0. },
                    ..Default::default()
                },
                Boundary::default(),
            ),
        );
        let sugar = glucose.map_or(0., |g| g * (x.ecf_l() + w) / 18.016 - x.glucose_ecf_mmol);
        let feed = Seed(
            OwnerDomain::MetabolismAcidbase,
            FluxProposal::new(
                FluxChannel::Metabolism,
                Transfers {
                    d_glucose_mmol: sugar,
                    ..Default::default()
                },
                Boundary {
                    glucose_equiv_mmol: sugar,
                    ..Default::default()
                },
            ),
        );
        let e = ConservationStepEngine::new(&[&heart, &load, &feed]).unwrap();
        audit(e.step(&mut state, 1).unwrap().audit);
        state
    }
    fn audit(a: BalanceAudit) {
        assert!(
            a.max_volume_balance_residual < 1e-12
                && a.max_mass_balance_residual < 1e-12
                && a.max_ion_balance_residual < 1e-12
        );
        assert!(a.iterations <= 4);
    }
    #[test]
    fn seed_reaches_bus() {
        for sex in SEX {
            let a = seed(sex, true, None).snapshot(0).unwrap();
            let r = Rest::of(sex);
            assert!(a.derived.co_l_min < r.co && a.derived.cvp_mmhg > r.cvp);
            near(
                seed(sex, false, Some(350.))
                    .snapshot(0)
                    .unwrap()
                    .derived
                    .glucose_mg_dl,
                350.,
                1e-10,
            );
        }
    }

    // Keep the original fine reference grid. Production-sized Newton
    // steps are tested independently against this same transport law.
    const PARTS: u64 = 1000;
    #[derive(Default, Clone, Copy)]
    struct Sum {
        value: f64,
        carry: f64,
    }
    impl Sum {
        fn add(&mut self, d: f64) {
            let y = d - self.carry;
            let t = self.value + y;
            self.carry = (t - self.value) - y;
            self.value = t;
        }
    }
    fn amounts(x: CompartmentState) -> [f64; 6] {
        [
            x.ecf_l() + x.intracellular_volume_l,
            x.sodium_ecf_mmol,
            x.potassium_ecf_mmol,
            x.chloride_ecf_mmol,
            x.glucose_ecf_mmol,
            x.hco3_ecf_mmol,
        ]
    }

    fn integrate(
        state: &mut ConservationBusState,
        engine: &ConservationStepEngine<'_>,
        us: u64,
        outer: u64,
        order: FluxExecutionOrder,
    ) {
        let start = state.snapshot(0).unwrap();
        let mut ledger = [Sum::default(); 6];
        let mut left = us;
        while left != 0 {
            let window = left.min(outer);
            let mut remaining = window;
            while remaining != 0 {
                let step = (outer / PARTS).min(remaining);
                let result = engine.step_in_order(state, step, order).unwrap();
                audit(result.audit);
                let b = result.audit.boundary;
                for (sum, y) in ledger.iter_mut().zip([
                    b.water_l,
                    b.sodium_mmol,
                    b.potassium_mmol,
                    b.chloride_mmol,
                    b.glucose_equiv_mmol,
                    b.bicarbonate_mmol,
                ]) {
                    sum.add(y);
                }
                remaining -= step;
            }
            left -= window;
        }
        let end = state.snapshot(0).unwrap();
        assert_eq!(
            end.stocks.potassium_icf_mmol,
            start.stocks.potassium_icf_mmol
        );
        for ((a, b), total) in amounts(start.stocks)
            .into_iter()
            .zip(amounts(end.stocks))
            .zip(ledger)
        {
            near(b - a, total.value, 1e-12);
        }
    }

    fn course(
        sex: Subject,
        d: CardiorenalDrive,
        hf: bool,
        glucose: Option<f64>,
    ) -> Vec<(CompartmentSnapshot, RenalLawOutput, PkPhysiologyCoupling)> {
        let mut state = seed(sex, hf, glucose);
        let m = Module::new(d).unwrap();
        let e = ConservationStepEngine::new(&[&m]).unwrap();
        let mut out = vec![observe(&state, &d)];
        for duration in [6, 18, 48] {
            integrate(
                &mut state,
                &e,
                duration * HOUR,
                HOUR,
                FluxExecutionOrder::Canonical,
            );
            out.push(observe(&state, &d));
        }
        out
    }

    #[test]
    fn loop_salt_and_water_share_one_filtered_budget() {
        for sex in SEX {
            let s = ConservationBusState::reference(sex).snapshot(HOUR).unwrap();
            let base = evaluate_renal_hemodynamics(&s, &CardiorenalDrive::default());
            let mut prior = base.urine_na_mmol_min;
            for furosemide in [0.01, 0.25, 0.5, 0.75, 0.9, 1.] {
                let d = CardiorenalDrive { furosemide, ..Default::default() };
                let a = evaluate_renal_hemodynamics(&s, &d);
                assert!(a.urine_na_mmol_min > prior);
                prior = a.urine_na_mmol_min;
                near(a.loop_water_ml_min * s.derived.serum_na_mmol_l / 1000.,
                    a.urine_na_mmol_min - base.urine_na_mmol_min, 1e-12);
                assert!(a.diluting_supply(&d) >= a.loop_water_ml_min);
                assert!(a.diluting_supply(&d) <= a.gfr_ml_min);
                assert!(a.urine_flow_ml_min <= a.gfr_ml_min);
            }
        }
    }

    #[test]
    fn loop_acute_congestion_and_normal_volume() {
        for sex in SEX {
            for hf in [false, true] {
                let run = |furosemide| {
                    let d = CardiorenalDrive { furosemide, ..Default::default() };
                    let mut state = seed(sex, hf, None);
                    let m = Module::new(d).unwrap();
                    let e = ConservationStepEngine::new(&[&m]).unwrap();
                    integrate(&mut state, &e, 2 * HOUR, HOUR, FluxExecutionOrder::Canonical);
                    observe(&state, &d).0
                };
                let a = run(0.);
                let b = run(0.9);
                let loss = amounts(a.stocks)[0] - amounts(b.stocks)[0];
                let na = a.stocks.sodium_ecf_mmol - b.stocks.sodium_ecf_mmol;
                println!("LOOP2H {sex:?} hf={hf} net_loss_l={loss} net_salt_mmol={na} gfr={}->{} Na={}->{}",
                    a.derived.gfr_ml_min, b.derived.gfr_ml_min,
                    a.derived.serum_na_mmol_l, b.derived.serum_na_mmol_l);
                assert!(loss > 0. && na > 0.);
                assert!(b.derived.gfr_ml_min > 0.);
                assert!((135.0..=145.0).contains(&b.derived.serum_na_mmol_l));
                if hf {
                    assert!(b.derived.la_pcwp_mmhg < a.derived.la_pcwp_mmhg);
                }
            }
        }
    }

    #[test]
    fn hydrated_loop_diuresis_and_fractional_replay() {
        use crate::{living_body::step_json, research::ResearchEngine};
        use serde_json::{json, Value};
        let e = ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        let drinks: Vec<_> = (0..8).map(|i| json!({
            "start_min":30*i, "duration_min":1, "drink_ml":150
        })).collect();
        for subject in ["female_ref", "male_ref"] {
            let run = |drug: bool, seconds: f64, prev: &Value| {
                let plan = if drug { json!([{"id":"furosemide","start_day":2./24.}]) } else { json!([]) };
                let q = json!({"subject":subject, "elapsed_seconds":seconds, "drugs":plan,
                    "emit_checkpoint":true, "checkpoint":prev["life_checkpoint"],
                    "conservation_bus":{"maintenance_intake":"adaptive"},
                    "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                        "posture":"lying","history":drinks}}});
                let y = step_json(&e, &q.to_string()).unwrap();
                for key in ["max_volume_balance_residual","max_mass_balance_residual","max_ion_balance_residual"] {
                    assert!(y["conservation_bus"]["audit"][key].as_f64().unwrap() < 1e-12);
                }
                y
            };
            let at = |drug| run(drug, 14_400., &Value::Null);
            let control = at(false);
            let treated = at(true);
            let urine = |x: &Value| x["conservation_bus"]["urine_ml"].as_f64().unwrap();
            assert!(urine(&treated) > urine(&control));
            let sodium = |x: &Value| {
                x["conservation_bus"]["snapshot"]["derived"]["serum_na_mmol_l"].as_f64().unwrap()
            };
            let flow = |x: &Value| {
                x["conservation_bus"]["renal"]["urine_na_mmol_min"].as_f64().unwrap()
            };
            assert!(flow(&treated) > flow(&control));
            assert!((135.0..=145.0).contains(&sodium(&treated)));
            let cut = 7_199.125;
            let first = run(true, cut, &Value::Null);
            let null = run(false, cut, &Value::Null);
            assert_eq!(urine(&first), urine(&null));
            assert_eq!(first["conservation_bus"]["snapshot"]["stocks"],
                       null["conservation_bus"]["snapshot"]["stocks"]);
            let read = run(true, 0., &first);
            let end = run(true, 14_400. - cut, &read);
            assert_eq!(treated["conservation_bus"]["snapshot"]["stocks"],
                       end["conservation_bus"]["snapshot"]["stocks"]);
            near(urine(&first) + urine(&end), urine(&treated), 1e-12);
        }
    }

    #[test]
    fn congestion_loop_and_renal_clearance() {
        for sex in SEX {
            let healthy = Module::default().drive;
            let loop_drug = CardiorenalDrive {
                furosemide: 0.85,
                ..healthy
            };
            let before = course(sex, healthy, true, None);
            let after = course(sex, loop_drug, true, None);
            for i in 1..4 {
                let (old, baseline, _) = before[i];
                let (new, law, pk) = after[i];
                println!(
                    "HF {sex:?} t={} GFR {} -> {} LA {} -> {} urine {} -> {}",
                    new.time_h,
                    baseline.gfr_ml_min,
                    law.gfr_ml_min,
                    old.derived.la_pcwp_mmhg,
                    new.derived.la_pcwp_mmhg,
                    baseline.urine_flow_ml_min,
                    law.urine_flow_ml_min
                );
                assert!(pk.gfr_ml_min < GFR0 && baseline.gfr_ml_min < GFR0);
                assert!(new.stocks.plasma_volume_l < old.stocks.plasma_volume_l);
                assert!(new.derived.la_pcwp_mmhg < old.derived.la_pcwp_mmhg);
                assert!(new.derived.cvp_mmhg < old.derived.cvp_mmhg);
                assert!(baseline.urine_flow_ml_min < Rest::of(sex).urine);
            }
            let d = CardiorenalDrive {
                injury_severity: 0.75,
                ..healthy
            };
            let points = course(sex, d, false, None);
            for pair in points.windows(2) {
                let (_, prev, _) = pair[0];
                let (new, law, pk) = pair[1];
                assert!(law.kf_glom_ml_min_mmhg < prev.kf_glom_ml_min_mmhg);
                assert!(law.tubular_integrity < prev.tubular_integrity);
                assert!(pk.gfr_ml_min < prev.gfr_ml_min);
                let cl = renal_drug_clearance_scale(0.85, pk.gfr_ml_min, GFR0).unwrap();
                assert_eq!(
                    renal_drug_clearance_scale(0., pk.gfr_ml_min, GFR0).unwrap(),
                    1.
                );
                near(cl, 0.15 + 0.85 * law.gfr_ml_min / GFR0, 1e-14);
                println!(
                    "AKI {sex:?} t={} GFR {} clearance {}",
                    new.time_h, pk.gfr_ml_min, cl
                );
            }
        }
    }

    #[test]
    fn osmotic_loss_uses_live_glucose_and_counts_it_once() {
        for sex in SEX {
            let m = Module::default();
            let mut low = seed(sex, false, Some(155.)).snapshot(HOUR).unwrap();
            let basal = evaluate_renal_hemodynamics(&low, &m.drive);
            assert_eq!(basal.urine_glucose_mmol_min, 0.);
            low.derived.glucose_mg_dl = 260.;
            assert!(evaluate_renal_hemodynamics(&low, &m.drive).urine_glucose_mmol_min > 0.);
            let p = seed(sex, false, Some(365.)).snapshot(HOUR).unwrap();
            let q = m.propose(&p).unwrap();
            let r = q.iter().find(|a| a.channel == FluxChannel::Renal).unwrap();
            let f = q.iter().find(|a| a.channel == FluxChannel::Fluid).unwrap();
            assert!(
                r.boundary.water_l < 0.
                    && r.boundary.sodium_mmol < 0.
                    && r.boundary.glucose_equiv_mmol < 0.
            );
            assert_eq!(f.delta.d_glucose_mmol, 0.);
            assert_eq!(f.boundary.water_l, 0.);
            assert!(f.starling_l_h_mmhg > 0. && r.starling_l_h_mmhg == 0.);
            let law = evaluate_renal_hemodynamics(&p, &m.drive);
            near(
                law.gfr_ml_min / 1000. * 365. / 18.016,
                law.sglt2_mmol_min + law.sglt1_mmol_min + law.urine_glucose_mmol_min,
                1e-12,
            );
            near(
                -r.boundary.glucose_equiv_mmol,
                law.urine_glucose_mmol_min * 60.,
                1e-10,
            );
            let series = course(sex, m.drive, false, Some(365.));
            let (a, _, _) = series[0];
            let (b, _, _) = series[1];
            assert!(b.stocks.glucose_ecf_mmol < a.stocks.glucose_ecf_mmol);
            assert!(b.stocks.sodium_ecf_mmol < a.stocks.sodium_ecf_mmol);
            assert!(
                b.stocks.ecf_l() + b.stocks.intracellular_volume_l
                    < a.stocks.ecf_l() + a.stocks.intracellular_volume_l
            );
        }
    }

    #[test]
    fn loop_block_has_higher_plasma_share_and_sglt_spares_potassium() {
        for sex in SEX {
            let loop_drug = CardiorenalDrive {
                furosemide: 0.85,
                ..Default::default()
            };
            let sglt = CardiorenalDrive {
                empagliflozin: 0.90,
                ..Default::default()
            };
            let a = course(sex, loop_drug, false, None);
            let b = course(sex, sglt, false, None);
            let (ref_state, base, _) =
                observe(&ConservationBusState::reference(sex), &Default::default());
            let x = ref_state.stocks;
            assert!(a[0].1.nkcc2_mmol_min < base.nkcc2_mmol_min);
            assert!(a[0].1.urine_na_mmol_min > base.urine_na_mmol_min);
            assert!(a[0].1.urine_k_mmol_min > base.urine_k_mmol_min);
            assert!(b[0].1.nhe3_mmol_min < base.nhe3_mmol_min);
            assert!(b[0].1.sglt2_mmol_min < base.sglt2_mmol_min);
            assert!(b[0].1.sglt1_mmol_min > base.sglt1_mmol_min);
            for i in 1..4 {
                let ratio = |s: CompartmentSnapshot| {
                    let pv = x.plasma_volume_l - s.stocks.plasma_volume_l;
                    let tissue = x.interstitial_volume_l - s.stocks.interstitial_volume_l;
                    assert!(pv > 0. && tissue > 0., "{sex:?} {pv} {tissue}");
                    tissue / pv
                };
                let (na, nb) = (a[i].0, b[i].0);
                let (ra, rb) = (ratio(na), ratio(nb));
                println!(
                    "{sex:?} t={} IF/BV loop {ra} SGLT {rb} K {} vs {} GFR {}",
                    na.time_h,
                    na.derived.serum_k_mmol_l,
                    nb.derived.serum_k_mmol_l,
                    b[i].1.gfr_ml_min
                );
                assert!(ra < rb);
                assert!(na.derived.serum_k_mmol_l < nb.derived.serum_k_mmol_l);
                assert!((nb.derived.serum_k_mmol_l - 4.2).abs() < 0.2);
                assert_eq!(b[i].1.functional_nephron_fraction, 1.);
                assert_eq!(b[i].1.tubular_integrity, 1.);
                assert!(a[i].1.urine_na_mmol_min < a[0].1.urine_na_mmol_min);
            }
            let dip = 1. - b[1].1.gfr_ml_min / base.gfr_ml_min;
            assert!((0.05..=0.12).contains(&dip), "dip {dip}");
            let mut patient = ConservationBusState::reference(sex);
            for drive in [sglt, Default::default()] {
                let m = Module::new(drive).unwrap();
                let e = ConservationStepEngine::new(&[&m]).unwrap();
                integrate(
                    &mut patient,
                    &e,
                    6 * HOUR,
                    HOUR,
                    FluxExecutionOrder::Canonical,
                );
            }
            let (_, wash, _) = observe(&patient, &Default::default());
            assert!(wash.gfr_ml_min > b[1].1.gfr_ml_min);
            assert!(wash.tgf_aff_log < 0.01);
        }
    }

    #[test]
    fn filtration_limits_sglt_escape_across_aki() {
        for sex in SEX {
            for glucose in [90., 150., 180.] {
                let mut snap = seed(sex, false, Some(glucose)).snapshot(0).unwrap();
                snap.time_h = 24.;
                let mut prev = (f64::INFINITY, f64::INFINITY);
                for i in 0..=100 {
                    let d = CardiorenalDrive {
                        empagliflozin: 0.85,
                        injury_severity: i as f64 / 100.,
                        ..Default::default()
                    };
                    let a = evaluate_renal_hemodynamics(&snap, &d);
                    assert!(
                        a.gfr_ml_min < prev.0 && a.urine_glucose_mmol_min < prev.1,
                        "{sex:?} {glucose} {i}"
                    );
                    near(
                        a.sglt1_mmol_min + a.sglt2_mmol_min + a.urine_glucose_mmol_min,
                        glucose / 18.016 * a.gfr_ml_min / 1000.,
                        1e-12,
                    );
                    prev = (a.gfr_ml_min, a.urine_glucose_mmol_min);
                }
            }
        }
    }

    #[test]
    fn direct_k_feedback_and_distinct_colonic_sink() {
        for sex in SEX {
            let mut s = ConservationBusState::reference(sex)
                .snapshot(HOUR / 12)
                .unwrap();
            let ace = CardiorenalDrive {
                lisinopril: 0.70,
                ..Default::default()
            };
            let combined = CardiorenalDrive {
                spironolactone: 0.75,
                ..ace
            };
            let mut prior = 0.;
            for k in [4.2, 5., 5. + 1e-9, 6.] {
                s.derived.serum_k_mmol_l = k;
                s.stocks.potassium_ecf_mmol = k * s.stocks.ecf_l();
                let a = evaluate_renal_hemodynamics(&s, &combined);
                assert!(a.aldosterone_effect > prior);
                assert!(
                    a.aldosterone_effect < evaluate_renal_hemodynamics(&s, &ace).aldosterone_effect
                );
                assert_eq!(a.colonic_k_mmol_min > 0., k > 5.);
                let p = Module::new(combined).unwrap().propose(&s).unwrap();
                let b = p.iter().find(|x| x.channel == FluxChannel::Renal).unwrap();
                near(
                    b.boundary.potassium_mmol,
                    (0.0735 - a.urine_k_mmol_min - a.colonic_k_mmol_min) * 5.,
                    1e-12,
                );
                assert_eq!(b.delta.d_k_icf_mmol, 0.);
                prior = a.aldosterone_effect;
            }
        }
    }

    #[test]
    fn renal_newton_coarse_grids_and_seventy_two_hour_potassium() {
        let dual = CardiorenalDrive {
            lisinopril: 0.70,
            spironolactone: 0.75,
            ..Default::default()
        };
        let triple = CardiorenalDrive {
            diclofenac: 0.70,
            furosemide: 0.85,
            ..dual
        };
        let aki = CardiorenalDrive {
            injury_severity: 0.75,
            spironolactone: 0.75,
            ..Default::default()
        };
        for sex in SEX {
            for (drive, band) in [(dual, 4.7..=5.3), (triple, 5.6..=6.4), (aki, 6.0..=7.5)] {
                let renal = Module::new(drive).unwrap();
                let e = ConservationStepEngine::new(&[&renal]).unwrap();
                let mut first = None;
                for steps in [4, 6, 12] {
                    let mut state = ConservationBusState::reference(sex);
                    let mut sum = Sum::default();
                    let initial = state.snapshot(0).unwrap().stocks;
                    for _ in 0..(72 * steps) {
                        let out = e.step(&mut state, HOUR / steps).unwrap();
                        audit(out.audit);
                        sum.add(out.audit.boundary.potassium_mmol);
                    }
                    let s = state.snapshot(0).unwrap();
                    assert!(band.contains(&s.derived.serum_k_mmol_l));
                    near(
                        s.stocks.potassium_ecf_mmol - initial.potassium_ecf_mmol,
                        sum.value,
                        1e-12,
                    );
                    assert_eq!(s.stocks.potassium_icf_mmol, initial.potassium_icf_mmol);
                    near(
                        *first.get_or_insert(s.derived.serum_k_mmol_l),
                        s.derived.serum_k_mmol_l,
                        0.01,
                    );
                }
            }
        }
    }

    #[test]
    fn triple_whammy_and_collecting_duct_retention() {
        for sex in SEX {
            let d = CardiorenalDrive {
                diclofenac: 0.7,
                lisinopril: 0.7,
                furosemide: 0.85,
                ..Default::default()
            };
            let mra = CardiorenalDrive {
                spironolactone: 0.75,
                ..d
            };
            let a = course(sex, d, false, None);
            let b = course(sex, mra, false, None);
            assert!(b[0].1.aldosterone_effect < a[0].1.aldosterone_effect);
            assert!(b[0].1.urine_k_mmol_min < a[0].1.urine_k_mmol_min);
            for i in 1..4 {
                let (s, r, _) = b[i];
                assert!(s.stocks.r_aff_log > 0. && s.stocks.r_eff_log < 0.);
                assert!(r.gfr_ml_min < GFR0 && a[i].1.gfr_ml_min < GFR0);
                assert!(s.derived.serum_k_mmol_l > a[i].0.derived.serum_k_mmol_l);
                assert!(s.derived.serum_k_mmol_l > 3.5);
                println!(
                    "Combined {sex:?} t={} GFR {} K +/- MRA {} / {}",
                    s.time_h, r.gfr_ml_min, s.derived.serum_k_mmol_l, a[i].0.derived.serum_k_mmol_l
                );
            }
        }
    }
    #[test]
    fn order_refinement_and_replay() {
        for sex in SEX {
            // Concurrent hepatic, metabolic, respiratory and renal
            // transfers. Keep the same dosing and glucose boundaries.
            let m = Module::new(CardiorenalDrive {
                empagliflozin: 0.6,
                furosemide: 0.21,
                injury_severity: 0.35,
                ..Default::default()
            })
            .unwrap();
            let hepatic = Seed(
                OwnerDomain::LiverCoagBrain,
                FluxProposal::new(
                    FluxChannel::Hepatic,
                    Transfers {
                        d_albumin_g: 0.00001,
                        ..Default::default()
                    },
                    Boundary {
                        albumin_g: 0.00001,
                        ..Default::default()
                    },
                ),
            );
            let resp = Seed(
                OwnerDomain::LungCirculation,
                FluxProposal::new(
                    FluxChannel::Pulmonary,
                    Transfers {
                        d_paco2_mmhg: 0.00001,
                        ..Default::default()
                    },
                    Boundary::default(),
                ),
            );
            let metabolic = Seed(
                OwnerDomain::MetabolismAcidbase,
                FluxProposal::new(
                    FluxChannel::Metabolism,
                    Transfers {
                        d_glucose_mmol: 0.0001,
                        ..Default::default()
                    },
                    Boundary {
                        glucose_equiv_mmol: 0.0001,
                        ..Default::default()
                    },
                ),
            );
            let joint = ConservationStepEngine::new(&[&hepatic, &resp, &m, &metabolic]).unwrap();
            let mut expected = None;
            let initial = seed(sex, false, Some(310.));
            use FluxExecutionOrder::*;
            for order in [Canonical, Reversed, Shuffled(1), Shuffled(19), Shuffled(77)] {
                let mut a = initial;
                integrate(&mut a, &joint, 6 * HOUR, HOUR, order);
                if let Some(previous) = expected {
                    assert_eq!(a, previous);
                }
                expected = Some(a);
            }
            let mut split = initial;
            for duration in [HOUR / 8, 2 * HOUR + HOUR / 4, 3 * HOUR + 5 * HOUR / 8] {
                integrate(&mut split, &joint, duration, HOUR, Canonical);
                let wire = serde_json::to_vec(&split).unwrap();
                split = serde_json::from_slice(&wire).unwrap();
            }
            assert_eq!(split, expected.unwrap());
            let engine = ConservationStepEngine::new(&[&m]).unwrap();
            let mut values = Vec::new();
            for step in [HOUR, HOUR / 2, HOUR / 4] {
                let mut a = initial;
                integrate(&mut a, &engine, 6 * HOUR, step, Canonical);
                let (p, l, pk) = observe(&a, &m.drive);
                values.push([
                    p.stocks.plasma_volume_l,
                    p.stocks.interstitial_volume_l,
                    p.stocks.intracellular_volume_l,
                    p.derived.serum_k_mmol_l,
                    p.derived.serum_na_mmol_l,
                    p.derived.glucose_mg_dl,
                    l.urine_flow_ml_min,
                    pk.gfr_ml_min,
                    p.derived.la_pcwp_mmhg,
                ]);
            }
            let mut worst = 0_f64;
            for row in &values[..2] {
                for (a, b) in row.iter().zip(values[2]) {
                    worst = worst.max((a / b - 1.).abs());
                }
            }
            println!("{sex:?} refinement maximum relative error {worst}");
            assert!(worst < 0.01);
        }
    }
    #[test]
    fn causal_onset_and_invalid_inputs() {
        for value in [-0.01, 1.01, f64::NAN] {
            assert!(Module::new(CardiorenalDrive {
                empagliflozin: value,
                ..Default::default()
            })
            .is_err());
            assert!(renal_drug_clearance_scale(value, 90., 105.).is_err());
        }
        assert!(renal_drug_clearance_scale(0.9, 90., 0.).is_err());
        for sex in SEX {
            let mut a = ConservationBusState::reference(sex);
            let m = Module::new(CardiorenalDrive {
                injury_severity: 0.8,
                injury_onset_h: 1.5,
                ..Default::default()
            })
            .unwrap();
            let e = ConservationStepEngine::new(&[&m]).unwrap();
            e.step(&mut a, HOUR).unwrap();
            let before = a;
            assert!(e.step(&mut a, HOUR).is_err());
            assert_eq!(a, before);
            near(observe(&a, &m.drive).1.gfr_ml_min, 105., 1e-9);
        }
    }

    // A sustained glucose source is a separate owner's boundary. Compare
    // a single bolus (which can transiently expand ECF) to sustained
    // hyperglycaemia. There is no compensating glucose source in Renal.
    struct Production;
    impl FluxModule for Production {
        fn owner(&self) -> OwnerDomain {
            OwnerDomain::MetabolismAcidbase
        }
        fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
            let amount = 60. * s.dt_h;
            Ok(vec![FluxProposal::new(
                FluxChannel::Metabolism,
                Transfers {
                    d_glucose_mmol: amount,
                    ..Default::default()
                },
                Boundary {
                    glucose_equiv_mmol: amount,
                    ..Default::default()
                },
            )])
        }
    }
    #[test]
    fn sustained_glycosuria_and_single_site_drug_controls() {
        for sex in SEX {
            let plain = Module::default();
            for g in [251., 265., 320., 410., 575.] {
                let s = seed(sex, false, Some(g)).snapshot(HOUR).unwrap();
                let q = plain.propose(&s).unwrap();
                let sink = &q[1].boundary;
                assert!(
                    sink.water_l < 0. && sink.sodium_mmol < 0. && sink.glucose_equiv_mmol < 0.,
                    "glucose {sex:?} {g} {sink:?}"
                );
            }
            let mut patient = seed(sex, false, Some(365.));
            let start = patient.snapshot(0).unwrap();
            let live = ConservationStepEngine::new(&[&plain, &Production]).unwrap();
            integrate(
                &mut patient,
                &live,
                24 * HOUR,
                HOUR,
                FluxExecutionOrder::Canonical,
            );
            let (end, r, pk) = observe(&patient, &plain.drive);
            println!(
                "Sustained {sex:?} glucose {} plasma {} -> {} GFR {} Na loss {} K {}",
                end.derived.glucose_mg_dl,
                start.stocks.plasma_volume_l,
                end.stocks.plasma_volume_l,
                pk.gfr_ml_min,
                start.stocks.sodium_ecf_mmol - end.stocks.sodium_ecf_mmol,
                end.derived.serum_k_mmol_l
            );
            assert!(r.urine_glucose_mmol_min > 0.);
            assert!(
                end.stocks.plasma_volume_l < start.stocks.plasma_volume_l && pk.gfr_ml_min < GFR0
            );
            assert!(end.stocks.sodium_ecf_mmol < start.stocks.sodium_ecf_mmol);
            for i in 0..3 {
                let d = CardiorenalDrive {
                    diclofenac: if i == 0 { 0.5 } else { 0. },
                    lisinopril: if i == 1 { 0.5 } else { 0. },
                    spironolactone: if i == 2 { 0.5 } else { 0. },
                    ..Default::default()
                };
                let s = ConservationBusState::reference(sex).snapshot(HOUR).unwrap();
                let q = Module::new(d).unwrap().propose(&s).unwrap();
                let a = &q[1].delta;
                match i {
                    0 => assert!(a.r_aff_log_delta > 0. && a.r_eff_log_delta == 0.),
                    1 => assert!(a.r_eff_log_delta < 0. && a.d_k_ecf_mmol > 0.),
                    _ => assert!(a.r_eff_log_delta == 0. && a.d_k_ecf_mmol > 0.),
                }
            }
        }
    }
    #[test]
    fn heart_failure_furosemide_pressure_and_output_sweep() {
        for sex in SEX {
            let reference = ConservationBusState::reference(sex).snapshot(0).unwrap();
            let mut max_gfr = 0_f64;
            for map in [52., 63., 74., 80., 92.] {
                for cvp in [10., 15., 19., 23.] {
                    for co in [0.4, 0.55, 0.70] {
                        for loop_block in [0., 0.25, 0.7, 1.] {
                            let mut p = reference;
                            p.derived.map_mmhg = map;
                            p.derived.cvp_mmhg = cvp;
                            p.derived.co_l_min *= co;
                            p.derived.hepatic_blood_flow_l_min *= co;
                            let d = CardiorenalDrive {
                                furosemide: loop_block,
                                ..Default::default()
                            };
                            let q = evaluate_renal_hemodynamics(&p, &d);
                            assert!(q.gfr_ml_min >= 0. && q.gfr_ml_min < GFR0);
                            assert!(
                                q.urine_flow_ml_min >= 0. && q.urine_flow_ml_min <= q.gfr_ml_min
                            );
                            assert!(
                                q.renal_blood_flow_l_min + p.derived.hepatic_blood_flow_l_min
                                    <= p.derived.co_l_min
                            );
                            max_gfr = max_gfr.max(q.gfr_ml_min);
                        }
                    }
                }
            }
            println!("Pressure sweep {sex:?} 240 scenarios, max GFR {max_gfr}");
        }
    }

    /// Separate external withdrawal, renal retention and internal redistribution.
    /// A no-loss twin removes background intake and drift. The delayed bag is a
    /// volume sensitivity control only (the boundary does not supply bag solutes).
    /// Do not turn today's refill shortfall into an expected clinical result.
    #[test]
    fn refill_inventory_after_one_withdrawal() {
        use crate::{living_body::step_json, research::ResearchEngine};
        use serde_json::{json, Value};

        let engine = ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        let n = |v: &Value, key: &str| v[key].as_f64().unwrap();
        let stocks = |v: &Value| v["conservation_bus"]["snapshot"]["stocks"].clone();
        let urine = |v: &Value| n(&v["renal_interval"], "water_ml");
        for subject in ["female_ref", "male_ref"] {
            let run = |loss: u32, duration: u32, bag: u32, seconds: f64, saved: &Value| {
                let mut q = json!({
                    "subject":subject, "elapsed_seconds":seconds, "checkpoint":saved,
                    "emit_checkpoint":true, "report_renal_interval":true,
                    "conservation_bus":{"maintenance_intake":"adaptive"}
                });
                if loss + bag > 0 {
                    q["trauma"] = json!({"haemorrhage":{
                        "whole_blood_loss_ml":loss, "bleed_duration_min":duration,
                        "crystalloid_ml":bag, "resuscitation_start_min":120,
                        "infusion_duration_min":60
                    }});
                }
                step_json(&engine, &q.to_string()).unwrap()
            };
            let start = stocks(&run(0, 10, 0, 0., &Value::Null));
            let day = 86_400.;
            let twin = run(0, 10, 0, day, &Value::Null);
            let control = stocks(&twin);
            let background = n(&twin["renal_interval"], "maintenance_water_ml") - urine(&twin);
            for (loss, duration) in [(0, 10), (500, 10), (795, 75)] {
                let mut pair = Vec::new();
                for bag in [0, 500] {
                    let go = |seconds, cp: &Value| run(loss, duration, bag, seconds, cp);
                    let whole = go(day, &Value::Null);
                    let cut = 427.5; // within either withdrawal, off the bus grid
                    let first = go(cut, &Value::Null);
                    let read = go(0., &first["life_checkpoint"]);
                    let last = go(day - cut, &read["life_checkpoint"]);
                    assert_eq!(stocks(&read), stocks(&first));
                    assert_eq!(urine(&read), 0.);
                    let x = stocks(&whole);
                    assert_eq!(stocks(&last), x);
                    near(urine(&first) + urine(&last), urine(&whole), 1e-9);

                    let delta_ml = |k| (n(&x, k) - n(&start, k)) * 1000.;
                    let pv = delta_ml("plasma_volume_l");
                    let rbc = delta_ml("rbc_volume_l");
                    let tissue = delta_ml("interstitial_volume_l")
                        + delta_ml("intracellular_volume_l")
                        + delta_ml("extravascular_lung_water_l");
                    let net = n(&whole["renal_interval"], "maintenance_water_ml") - urine(&whole);
                    // Use the actual component debit, not baseline Hct times volume.
                    let plasma_out = loss as f64 + rbc;
                    if loss > 0 {
                        let h = &whole["trauma_biomechanics"]["haemorrhage"];
                        near(plasma_out, n(h, "plasma_lost_ml"), 1e-9);
                        near(-rbc, n(h, "rbc_lost_ml"), 1e-9);
                    } else {
                        near(rbc, 0., 1e-9);
                    }
                    let recovered = pv + plasma_out;
                    near(recovered + tissue, net + bag as f64, 1e-9);
                    let audit = &whole["conservation_bus"]["audit"];
                    near(pv + tissue, n(&audit["boundary"], "water_l") * 1000., 1e-9);
                    let isf_change = x["albumin_isf_delta_g"].as_f64().unwrap_or(0.);
                    near(n(&x, "albumin_plasma_g") - n(&start, "albumin_plasma_g") + isf_change,
                         n(&audit["boundary"], "albumin_g"), 1e-9);
                    // Rest also has a small time-dependent net renal receipt.
                    // Subtract the measured twin rather than assuming zero drift.
                    let paired = |k| (n(&x, k) - n(&control, k)) * 1000.;
                    let refill = paired("plasma_volume_l") + plasma_out;
                    let storage = paired("interstitial_volume_l")
                        + paired("intracellular_volume_l")
                        + paired("extravascular_lung_water_l");
                    near(refill + storage, net - background + bag as f64, 1e-9);
                    if loss + bag == 0 {
                        near(refill, 0., 1e-9);
                        near(net - background, 0., 1e-9);
                    }
                    pair.push((pv, tissue, net, rbc));
                    println!("{subject} loss={loss} bag={bag} ml: recovered={recovered:.3} \
                              plasma_delta={pv:.3} tissue_delta={tissue:.3} net_renal={net:.3}");
                }
                let [(p, t, w, r), (p1, t1, w1, r1)] = pair[..] else { unreachable!() };
                near(r, r1, 1e-9);
                near((p1 - p) + (t1 - t), 500. + w1 - w, 1e-9);
                println!("{subject} loss={loss} incremental retention={:.3} plasma={:.3} ml",
                         500. + w1 - w, p1 - p);
            }
        }
    }
}

#[cfg(test)]
#[path = "renal_pressure_tests.rs"]
mod renal_pressure_tests;

fn tonicity(v: &Intensives) -> f64 {
    v.plasma_osmolality_mosm_kg - (v.serum_urea_mmol_l - 5.)
}

/// Molecular mmol, with two mmol nitrogen per mmol urea. Exact integration
/// for constant formation and left-edge clearance over the accepted step.
pub(crate) fn urinary_urea(
    s: &CompartmentSnapshot, gfr: f64, urine: f64, formed: f64,
) -> f64 {
    let a = s.stocks.stores(s.subject);
    let load = nitrogen_load(s.subject, &s.stocks, s.derived.serum_urea_mmol_l);
    let fe = urea_fe(s.subject, urine, load, gfr);
    let kh = gfr * 0.06 * fe * s.dt_h / a.tbw;
    if kh == 0. { return 0.; }
    let phi = -(-kh).exp_m1() / kh;
    formed * (1. - phi) + a.urea * -(-kh).exp_m1()
}

fn urea_fe(subject: Subject, urine: f64, load: f64, gfr: f64) -> f64 {
    let basal = (0.50 * (urine / Rest::of(subject).urine).powf(0.22)).clamp(0.25, 0.70);
    // Reduced tubular washout hypothesis. At reference flow allow FE
    // to approach 0.63 with nitrogen loading. This is an illustrative
    // ceiling, not an RCT estimate. Preserve any greater flow-driven FE.
    basal + (0.63 - basal).max(0.) * load * (gfr / GFR0).clamp(0., 1.)
}

impl RenalLawOutput {
    /// Apply after capacity scaling. The reference urine already includes
    /// maintenance urea. Count excess molecular clearance once, using the
    /// same flow-dependent FE as the solute transfer. The basal water, AVP
    /// and intracellular exchange equations remain independent of BUN.
    pub(crate) fn urea_diuresis(&mut self, subject: Subject, urea: f64, loop_block: f64) {
        let base = self.urine_flow_ml_min;
        self.urea_water_ml_min = 0.;
        let filtered = self.gfr_ml_min * urea / 1000.;
        let extra = |q| (filtered * urea_fe(subject, q, self.nitrogen_load, self.gfr_ml_min) - FED_N_H / 120.).max(0.)
            * 1000. / (450. * (1. - 0.4 * loop_block));
        if extra(base) == 0. { return; }
        // Monotone concave fractional excretion above the basal point.
        // The root is bracketed by basal urine and filtered water.
        let (mut lo, mut hi) = (base, self.gfr_ml_min);
        for _ in 0..60 {
            let mid = (lo + hi) / 2.;
            if mid == lo || mid == hi { break; }
            if base + extra(mid) > mid { lo = mid; } else { hi = mid; }
        }
        self.urea_water_ml_min = hi - base;
        self.urine_flow_ml_min = hi;
    }
}
