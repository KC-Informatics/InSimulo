//! Adult metabolic and organic-acid reaction network for the Stage 0 bus.
//!
//! The host supplies *rates already active on this half-open interval*.
//! Split at each change of intake, exertion, deficiency or infusion. Do not
//! also apply the old static DKA endpoint, a second GI glucose appearance,
//! renal loss or hepatic glycogen debit. Glucose appearance is post-gut.
//! The separate renal signal below carries no authority to remove water.
//!
//! Reference conventions match conservation_bus and gi_transit/exchange.
//! Response directions: adult withdrawal PMID 30506451, glucagon PMID
//! 804137, starvation PMCID PMC6819088, adult DKA PMID 38907161. Capacities,
//! sensitivity curves and turnover rates are reduced-model assumptions.
//! Neither the ketone-equivalent pool nor the infusion inputs implement a
//! clinical assay, prescribing protocol or individual patient calibration.

use crate::conservation_bus::{
    Boundary, CompartmentSnapshot, CompartmentState, FluxChannel, FluxModule, FluxProposal,
    OwnerDomain, Subject, Transfers,
};
use serde::{Deserialize, Serialize};

// Native probe only. Sum midpoint flows, including the signed tissue
// exchange, independently of the stock and external-boundary updates.
#[cfg(test)]
thread_local! {
    pub(crate) static RENAL_TRACE: std::cell::Cell<f64> = const { std::cell::Cell::new(0.) };
    pub(crate) static FUEL_TRACE: std::cell::Cell<Option<[f64; 12]>> = const { std::cell::Cell::new(None) };
}

#[path = "meal_action.rs"]
pub(crate) mod fed;

const MG_DL_PER_MM: f64 = 18.016;
const MG_PER_MMOL: f64 = 180.16;
const G0: f64 = 91.76 / MG_DL_PER_MM;
const I0: f64 = 25.49;
const A0: f64 = 93. / 3.485;
const N0: f64 = 0.51;
const B0: f64 = 0.1;
pub(crate) const LIVER0: f64 = 207. * 1.44;
const RENAL_GNG_SHARE: f64 = 0.225;
const HEPATIC_SHARE: f64 = 1. - RENAL_GNG_SHARE;
const K0: f64 = 4.2;
// One C16 fatty-acid equivalent yields at most four C4 ketone equivalents.
const C4_PER_C16: f64 = 4.;
const TICK_H: f64 = 90. / 3600.;
// Effective disappearance from this ECF pool (mmol/L/h), not a
// whole-body tracer turnover rate. Match basal production to disposal.
const VMAX: f64 = 0.70;
const KM: f64 = 1.;
const BASAL_KETO: f64 = VMAX * B0 / (KM + B0);

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GlucoseModel {
    Reduced,
    TwoPool,
    /// Experimental coupled host. Existing two_pool saves keep their original law.
    TwoPoolLinear,
}

impl GlucoseModel {
    pub(crate) fn two_pool(self) -> bool {
        matches!(self, Self::TwoPool | Self::TwoPoolLinear)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct MetabolicDrive {
    /// Select before an experiment, including its matched no-dose arm.
    /// Once selected, the tissue compartment persists with the saved host.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub glucose_model: Option<GlucoseModel>,
    /// Fraction of endogenous beta-cell secretory capacity lost (0..=1).
    pub insulin_deficiency: f64,
    /// Net glucose arriving from meal or IV, mmol/h. No cumulative doses.
    pub glucose_intake_mmol_h: f64,
    /// Effective systemic appearance into the represented plasma pool, pmol/h.
    pub insulin_infusion_pmol_h: f64,
    /// Net extracellular alkali supply, mmol/h. Carrier Na/water belong to Fluid.
    pub bicarbonate_mmol_h: f64,
    /// Prolonged food deprivation beyond reference postabsorptive turnover.
    pub fasting: bool,
    /// Fractional metabolic workload above rest (0..=1).
    pub exercise: f64,
}
impl MetabolicDrive {
    pub fn validate(&self) -> Result<(), String> {
        if self.fasting && self.glucose_intake_mmol_h > 0. {
            return Err("fasting excludes exogenous glucose intake".into());
        }
        self.validate_rates()
    }

    fn validate_rates(&self) -> Result<(), String> {
        for (name, x, hi) in [
            ("insulin_deficiency", self.insulin_deficiency, 1.),
            ("glucose_intake_mmol_h", self.glucose_intake_mmol_h, 1500.),
            (
                "insulin_infusion_pmol_h",
                self.insulin_infusion_pmol_h,
                20000.,
            ),
            ("bicarbonate_mmol_h", self.bicarbonate_mmol_h, 200.),
            ("exercise", self.exercise, 1.),
        ] {
            if !(0.0..=hi).contains(&x) {
                return Err(format!("invalid metabolic drive {name}, expected 0..={hi}"));
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Module {
    pub drive: MetabolicDrive,
}
impl Module {
    pub fn new(drive: MetabolicDrive) -> Self {
        Self { drive }
    }
}

/// Available to Renal. All numbers are *rates*, never extra transfers.
#[derive(Clone, Copy, Debug, Serialize, PartialEq)]
pub struct GlycosuriaSignal {
    pub filtered_mmol_h: f64,
    pub glucose_mmol_h: f64,
    pub osmotic_load_mosm_h: f64,
}

/// A smooth splay above 180 mg/dL (PMCID PMC4669360). At high load the
/// reabsorbed concentration tends to 16 mmol/L. This is a reduced signal
/// for an intact proximal tubule; the renal transporter owner may replace it.
pub fn renal_glycosuria_signal(s: &CompartmentSnapshot) -> GlycosuriaSignal {
    let flow = s.derived.gfr_ml_min * 0.06;
    let g = s.derived.glucose_mg_dl / MG_DL_PER_MM;
    let excess = (g - 180. / MG_DL_PER_MM).max(0.);
    let spill = flow * excess * (excess / (6. + excess));
    GlycosuriaSignal {
        filtered_mmol_h: g * flow,
        glucose_mmol_h: spill,
        osmotic_load_mosm_h: spill,
    }
}

/// Monovalent SID includes tracked ketoanions, with the same ECF denominator.
/// The integrator can delegate its closure here. Ketoanion accumulation
/// titrates HCO3 once; SID is a partial diagnostic, not an extra pH offset.
pub fn acid_base(s: &CompartmentState) -> (f64, f64) {
    let e = s.ecf_l();
    (
        (s.sodium_ecf_mmol + s.potassium_ecf_mmol
            - s.chloride_ecf_mmol
            - s.lactate_ecf_mmol
            - s.ketone_ecf_mmol)
            / e,
        hh(s.hco3_ecf_mmol, e, s.paco2_mmhg),
    )
}
fn hh(b: f64, e: f64, co2: f64) -> f64 {
    6.1 + (b / e / (0.03 * co2)).log10()
}

// Do not divide when the full parcel is already funded. In particular
// there is no contraction demand during most ordinary five-minute cells.
#[inline]
fn funded(available: f64, requested: f64) -> f64 {
    let needed = requested.max(f64::MIN_POSITIVE);
    if available >= needed { 1. } else { available / needed }
}

fn sat(x: f64, k: f64) -> f64 {
    x / (x + k)
}
// Dimensionless substrate competition at current ECF ketones in mmol/L.
// This attenuates demand. It neither removes ketones nor credits glucose.
fn ketone_competition_adapted(b: f64, mct1_brain: f64) -> f64 {
    1. + 0.10 * (b - B0).max(0.) * mct1_brain
}

/// Phase 3B live circadian & neuroendocrine modulation passed from `bus_stage1`.
/// Strictly neutral (`1.0` across all fields) at rested baseline.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct EndocrineMod {
    pub egp_mult: f64,
    pub lipolysis_mult: f64,
    pub beta_mult: f64,
    pub si_mult: f64,
    pub mct1_brain: f64,
    pub starv: f64,
}
impl EndocrineMod {
    pub(crate) const NEUTRAL: Self = Self {
        egp_mult: 1.0,
        lipolysis_mult: 1.0,
        beta_mult: 1.0,
        si_mult: 1.0,
        mct1_brain: 1.0,
        starv: 0.,
    };
}
fn diff(x: f64) -> f64 {
    (x - 1.) / (x + 1.)
}

// Incremental substrate budget, excluding maintenance. The heat solver
// supplies the left sample of its own VO2 reserve, including recovery.
// Its 0.90 Weir energy equivalent remains an independent approximation.
#[derive(Clone, Copy, Default, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct WorkGas {
    pub start_us: u64,
    pub end_us: u64,
    #[serde(with = "crate::conservation_bus::active::exact_observation")]
    pub c6_mmol: f64,
    #[serde(with = "crate::conservation_bus::active::exact_observation")]
    pub c16_mmol: f64,
    #[serde(with = "crate::conservation_bus::active::exact_observation")]
    pub plasma_c6_mmol: f64,
    #[serde(with = "crate::conservation_bus::active::exact_observation")]
    pub lactate_oxidized_mmol: f64,
    #[serde(with = "crate::conservation_bus::active::exact_observation")]
    pub glycogen_mmol: f64,
    #[serde(with = "crate::conservation_bus::active::exact_observation")]
    pub produced_mmol: f64,
    #[serde(with = "crate::conservation_bus::active::exact_observation")]
    pub cleared_mmol: f64,
    // A label on the circulating lactate pool, never an additional stock.
    #[serde(with = "crate::conservation_bus::active::exact_observation")]
    pub tagged_mmol: f64,
}

impl WorkGas {
    pub fn oxygen(self) -> f64 {
        6. * self.c6_mmol + 23. * self.c16_mmol + 3. * self.lactate_oxidized_mmol
    }
    pub fn oxidative_co2(self) -> f64 {
        6. * self.c6_mmol + 16. * self.c16_mmol + 3. * self.lactate_oxidized_mmol
    }
    pub fn buffer_co2(self) -> f64 { self.produced_mmol - self.cleared_mmol }
}

#[derive(Default, Clone, Copy)]
struct WorkRates {
    c6: f64,
    c16: f64,
    plasma: f64,
    glycogen: f64,
    appearance: f64,
}

#[derive(Clone, Copy)]
struct Host {
    work_reserve: Option<f64>,
    thermal_kg: f64,
    ecf: f64,
    plasma: f64,
    mass: f64,
    lactate_clearance_scale: f64,
    reserve: f64,
    co2: f64,
    reference_ph: f64,
    k_icf0: f64,
}

// Elements are signed rates (per hour) or integrated extents. A separate
// boundary ledger counts only entries/exits, never the glycogen exchanges.
#[derive(Default, Clone, Copy)]
struct Flux {
    cycling: WorkRates,
    tissue: f64,
    gng: f64,
    #[cfg(test)]
    renal_gng: f64,
    indirect_storage: f64,
    uptake: f64,
    liver_release: f64,
    muscle_storage: f64,
    muscle_use: f64,
    lipolysis: f64,
    fat_oxidation: f64,
    ketogenesis: f64,
    ketolysis: f64,
    lactate_net: f64,
    insulin_net: f64,
    glucagon_net: f64,
    pump_out: f64,
}

impl Flux {
    #[inline(always)]
    fn change(self, h: f64, d: MetabolicDrive) -> Transfers {
        let ket = h * (self.ketogenesis - self.ketolysis);
        let lac = h * self.lactate_net;
        let k = h * self.pump_out;
        Transfers {
            d_glucose_mmol: h
                * (self.gng + d.glucose_intake_mmol_h + self.liver_release
                    - self.uptake
                    - self.muscle_storage - self.tissue),
            d_glucose_tissue_mmol: h * self.tissue,
            d_liver_glycogen_mmol: h * (self.indirect_storage - self.liver_release),
            d_muscle_glycogen_mmol: h * (self.muscle_storage - self.muscle_use),
            d_lactate_mmol: lac,
            d_nefa_mmol: h * (self.lipolysis - self.fat_oxidation - self.ketogenesis / C4_PER_C16),
            d_ketone_mmol: ket,
            d_insulin_pmol: h * self.insulin_net,
            d_glucagon_pmol: h * self.glucagon_net,
            d_hco3_ecf_mmol: h * d.bicarbonate_mmol_h - ket - lac,
            d_k_ecf_mmol: k,
            d_k_icf_mmol: -k,
            ..Default::default()
        }
    }
    #[inline(always)]
    fn external(self, h: f64, d: MetabolicDrive) -> Boundary {
        // Untracked amino-acid/glycerol precursors supply net GNG, adipose
        // supplies fatty acids, and tissue oxidation leaves these stocks.
        // The exercise lactate leg uses 2 C3 molecules per glycolysed C6.
        Boundary {
            glucose_equiv_mmol: h
                * (d.glucose_intake_mmol_h + self.gng + self.indirect_storage
                    - self.uptake
                    - self.muscle_use),
            ketone_mmol: h * (self.ketogenesis - self.ketolysis),
            nefa_mmol: h * (self.lipolysis - self.fat_oxidation - self.ketogenesis / C4_PER_C16),
            insulin_pmol: h * self.insulin_net,
            glucagon_pmol: h * self.glucagon_net,
            lactate_mmol: h * self.lactate_net,
            bicarbonate_mmol: h
                * (d.bicarbonate_mmol_h - self.ketogenesis + self.ketolysis - self.lactate_net),
            ..Default::default()
        }
    }
}

impl Host {
    // mmol/h. Incremental oxygen is allocated once. Linear interpolation
    // of the oxygen fraction between the resting mix and carbohydrate
    // at full reserve is an illustrative crossover closure (PMID 7928844,
    // 11579177 support the direction, not an individual substrate law).
    #[inline(always)]
    fn cycling(self, s: &CompartmentState, reserve: f64, effort: f64, h: f64, plasma: f64) -> WorkRates {
        if effort == 0. {
            // Recovery still spends oxygen, including oxidation of tagged
            // lactate downstream. It cannot divert contraction glucose.
            let o2 = reserve * (50. - 3.5) * self.thermal_kg * 60. / 22.414;
            return WorkRates { c16: o2.max(0.) / 23., ..Default::default() };
        }
        let o2 = reserve * (50. - 3.5) * self.thermal_kg * 60. / 22.414;
        let fat_rq = 16. / 23.;
        let carbohydrate = |r: f64| 1. - (1. - crate::autonomic::GAS_RATIO)
            / (1. - fat_rq) * (1. - r.min(1.));
        // No contraction during recovery. The residual oxygen demand is
        // funded from the open fat boundary and cleared lactate below.
        let desired = if effort > 0. { o2 * carbohydrate(reserve) / 6. } else { 0. };
        // Existing fractional glycolytic diversion. Solve gross C6 before
        // splitting into oxidation and two C3 per non-oxidised C6.
        // One available base equivalent per C3. Use fractional remaining
        // buffer from the outset rather than waiting for near exhaustion.
        // Acidosis inhibits glycolytic appearance (PMID 7261554). The
        // linear availability factor is a reduced closure, not measured
        // muscle pH or a fitted inhibition constant.
        let available_base = (s.hco3_ecf_mmol / (24. * self.ecf)).min(1.);
        let f = 0.38 * effort.powi(2) * available_base;
        // The immediate contraction drives anaerobic use even before VO2
        // rises. The slower oxygen trace controls oxidation only. Thus a
        // sub-tick bout still takes fuel and its stop ends that debit.
        let task = effort * (50. - 3.5) * self.thermal_kg * 60. / 22.414;
        let glycolytic = task * carbohydrate(effort) / 6. * f / (1. - f);
        let total = desired + glycolytic;
        // Spend the original contraction uptake only once. Before the
        // oxygen response only its glycolytic share leaves plasma.
        let plasma = plasma.min(desired + f * plasma).min(total);
        let glycogen = (total - plasma).min(s.muscle_glycogen_mmol / h);
        let available = plasma + glycogen;
        let diverted = glycolytic.min((available - desired).max(0.));
        let c6 = desired.min(available);
        // Remaining oxygen draws on the same open adipose boundary as
        // basal lipolysis. No second debit to circulating NEFA.
        let c16 = (o2 - 6. * c6).max(0.) / 23.;
        WorkRates { c6, c16, plasma, glycogen, appearance: 2. * diverted }
    }

    #[cfg(test)]
    fn rates(self, s: &CompartmentState, d: MetabolicDrive, h: f64) -> Flux {
        self.turnover(s, d, h, None, None, EndocrineMod::NEUTRAL)
    }
    #[inline(always)]
    fn turnover(
        self, s: &CompartmentState, d: MetabolicDrive, h: f64, gains: Option<fed::Gains>,
        hepatic_state: Option<(fed::Signals, &crate::gi_transit::GlucoseParams)>,
        em: EndocrineMod,
    ) -> Flux {
        let e = self.ecf;
        let g = s.glucose_ecf_mmol / (e * G0);
        let i = s.insulin_plasma_pmol / (self.plasma * I0);
        let a = s.glucagon_plasma_pmol / (self.plasma * A0);
        let n = s.nefa_ecf_mmol / e;
        let b = s.ketone_ecf_mmol / e;
        let work = d.exercise;
        let fast = if d.fasting { 1. } else { 0. };
        let insulin_gap = (1. - i).max(0.);
        let glucopenia = (1. - g).max(0.);
        // First-order plasma turnover. Normalised secretion is unity at
        // the reference glucose. Deficiency does not scale exogenous insulin.
        let beta = 2.5 * sat(g.powi(3), 1.5) * (1. - 0.35 * fast) * (1. - 0.30 * work) * em.beta_mult;
        let alpha = (1. + 0.85 * insulin_gap + 2. * glucopenia + 0.6 * work)
            / (1. + 0.25 * (g - 1.).max(0.) * i / (1. + i));
        let insulin_net = std::f64::consts::LN_2
            * 12.
            * (I0 * self.plasma * beta * (1. - d.insulin_deficiency) - s.insulin_plasma_pmol)
            + d.insulin_infusion_pmol_h;
        let glucagon_net =
            std::f64::consts::LN_2 * 10. * (A0 * self.plasma * alpha - s.glucagon_plasma_pmol);

        // Reference EGP 1.92 mg/kg/min. Gross basal glycogen turnover
        // cancels. Model only the surplus mobilisation or storage.
        let egp = 1.92 * self.mass * 60. / MG_PER_MMOL;
        let l = s.liver_glycogen_mmol / LIVER0;
        let stores = sat(l, 89.674 / 207.) / sat(1., 89.674 / 207.);
        let hepatic = gains.filter(|_| i > 1.).map_or(1., |p| p.hepatic);
        let base_drive = (1. + 0.50 * diff(a) - 0.48 * diff(i) * hepatic + 0.65 * work).max(0.)
            * 1.5 / (1. + 0.5 * g);
        // Keep systemic feedback on both legs. Only hepatic production
        // sees portal/liver excess. Its gain must not switch at I = Ib.
        let cut = hepatic_state
            .filter(|_| d.glucose_model == Some(GlucoseModel::TwoPoolLinear))
            .map_or(0., |(signals, p)| signals.egp_suppression(p, gains.unwrap_or_default().hepatic));
        let hep_drive = (base_drive * em.egp_mult - cut / HEPATIC_SHARE).max(0.);
        // Prolonged protein sparing is distinct from acute glycogen depletion.
        let fast_scale = (1. - fast * (0.12 + 0.36 * (1. - stores.min(1.))))
            * (1. - 0.46 * em.starv);
        // Split before mobilization. Combining these rates and splitting
        // again would assign part of the surviving renal flux to glycogen.
        let renal_gng = egp * base_drive * fast_scale * RENAL_GNG_SHARE;
        let hepatic_basis = egp * hep_drive * fast_scale;
        let release_capacity = hepatic_basis * 0.53 * stores;
        let mobilise = (release_capacity * self.reserve).min(s.liver_glycogen_mmol / h);
        let gng = renal_gng + (hepatic_basis * HEPATIC_SHARE - release_capacity) * self.reserve;
        // At maintenance the reference stock is replenished via the
        // indirect pathway from untracked precursors. Book that external
        // glucose-equivalent source, distinct from direct glucose storage.
        let draw = (fast + insulin_gap + diff(a).max(0.) + work + glucopenia).min(1.);
        let indirect_storage = mobilise * (1. - draw);
        let uptake_base = egp * 0.52 * 1.2 * sat(g, 0.2) / ketone_competition_adapted(b, em.mct1_brain);
        let muscle = egp * 0.48 * 1.7 * sat(g, 0.7) * 1.5 * sat(i, 0.5) * em.si_mult;
        let contraction = egp * work * 1.2 * 1.5 * sat(g, 0.5);
        let excess = (g - 1.).max(0.);
        let store = egp * sat(excess, 1.) * sat((i - 1.).max(0.), 1.);
        let into_liver = store * (1. - 0.5 * l).max(0.) * self.reserve;
        let muscle_ref = 83.3 * 0.4 * self.mass;
        let into_muscle = store * (1. - 0.5 * s.muscle_glycogen_mmol / muscle_ref).max(0.);
        // A fed cell supplies both basal uptake and tissue storage below via
        // the two-pool operator. Keep only the explicit contraction sink here.
        let (uptake_base,muscle,into_liver,into_muscle) = if gains.is_some() {
            (0.,0.,0.,0.)
        } else { (uptake_base,muscle,into_liver,into_muscle) };
        let available = s.glucose_ecf_mmol / h + gng + mobilise + d.glucose_intake_mmol_h;
        let uptake = uptake_base + muscle + contraction;
        let fraction = funded(available, uptake + into_liver + into_muscle);
        let muscle_use = (egp * 3. * work * sat(s.muscle_glycogen_mmol, 0.1 * muscle_ref))
            .min(s.muscle_glycogen_mmol / h);
        let (cycling, muscle_use, uptake, production) = match self.work_reserve {
            Some(reserve) => {
                let rates = self.cycling(s, reserve, work, h, fraction * contraction);
                (rates, rates.glycogen, fraction * (uptake_base + muscle) + rates.plasma, rates.appearance)
            }
            None => (WorkRates::default(), muscle_use, fraction * uptake,
                2. * (muscle_use + fraction * contraction) * work.powi(2) * 0.38),
        };
        let lactate_net = production + 2. * self.lactate_clearance_scale * (e - s.lactate_ecf_mmol);

        // Adipose substrate supply and hepatic beta oxidation are distinct.
        // Falling insulin removes the lipolytic brake. The insulin/glucagon
        // ratio gates the fraction entering the ketogenic branch.
        // Illustrative HCAR2 feedback attenuates the additional fasting drive.
        let starv_lip = 1. + 1.25 * em.starv / (1. + (b - 1.5).max(0.) / 5.);
        let lipolysis = e * 1.5 * ((1. + 0.25 * diff(a)) * 2. / (1. + i)) * em.lipolysis_mult * starv_lip;
        // Oxidation plus the C16 debit for basal ketogenesis must
        // equal the reference lipolytic flux.
        let fat_oxidation = e * (1.5 - BASAL_KETO / C4_PER_C16) * n / N0;
        let gate = 1. / (1. + (i / (0.38 * a.max(1e-12))).powi(2));
        // Loss of basal portal insulin disinhibits hepatic ketogenesis
        // beyond fasting. The excess shuts off with insulin replacement.
        // Ketone feedback direction in fasting humans: PMID 1152676.
        // Gain, 12 mmol/L feedback scale and buffer-limited production
        // below 10 mmol/L HCO3 are model assumptions, not tracer estimates.
        let withdrawal = d.insulin_deficiency * insulin_gap;
        let ketogenesis = e * BASAL_KETO * self.reserve * sat(n, 0.6) / sat(N0, 0.6)
            * gate
            * (1. + 1. / (0.38 * 0.38))
            * (1. + 2. * withdrawal) * (1. + 1.30 * em.starv)
            / (1. + (b - B0).max(0.) / 12.)
            * (s.hco3_ecf_mmol / (10. * e)).min(1.);
        let supply = s.nefa_ecf_mmol / h + lipolysis;
        let share = funded(supply, fat_oxidation + ketogenesis / C4_PER_C16);
        // Substrate disposal also depends on insulin. The ~42% low-end
        // clearance reduction is a transfer from adult diabetes (PMID
        // 955305), not an individual fit. Residual uptake persists in
        // complete withdrawal. Even exogenous insulin cannot increase
        // net utilisation beyond the specified capacity.
        let utilisation = (1. - 0.42 * insulin_gap)
            * if d.fasting && d.insulin_deficiency == 0. {
                1. + 0.18 * (em.mct1_brain - 1.).max(0.)
            } else { 1. };
        let ketolysis = e * utilisation * VMAX * sat(b, KM);
        // Na/K ATPase recruitment by insulin. This is distinct from passive
        // proton-linked redistribution, applied separately below.
        let k = s.potassium_ecf_mmol / e;
        // Cell shrinkage can mask depletion in concentration units.
        let k_eq = K0 * (s.potassium_icf_mmol / self.k_icf0);
        let target = (k_eq - 0.85 * diff(i) + 0.18 * sat(excess, 1.) * insulin_gap).max(0.);
        let pump_out =
            (0.40 * e * (target - k)).clamp(-s.potassium_ecf_mmol / h, s.potassium_icf_mmol / h);
        Flux {
            cycling,
            tissue: 0.,
            gng,
            #[cfg(test)]
            renal_gng,
            indirect_storage,
            uptake,
            liver_release: mobilise - fraction * into_liver,
            muscle_storage: fraction * into_muscle,
            muscle_use,
            lipolysis: lipolysis + cycling.c16,
            fat_oxidation: share * fat_oxidation + cycling.c16,
            ketogenesis: share * ketogenesis,
            ketolysis,
            lactate_net,
            insulin_net,
            glucagon_net,
            pump_out,
        }
    }
}
// Concentration kinetics use local trial stocks only. Neither the shared
// snapshot nor an intensive is writable. Use donor-aware substeps, never
// post-step clipping.
#[inline(always)]
fn trial(mut x: CompartmentState, d: Transfers) -> Result<CompartmentState, String> {
    apply_trial(&mut x, &d)?;
    Ok(x)
}

// The private RK state carries all bus stocks. Mutate only the changing
// coordinates rather than copying the entire host through each step.
#[inline(always)]
fn apply_trial(x: &mut CompartmentState, d: &Transfers) -> Result<(), String> {
    x.glucose_tissue_delta_mmol += d.d_glucose_tissue_mmol;
    macro_rules! add {($($v:ident => $d:ident),*)=>{$(
        x.$v+=d.$d;
        if !x.$v.is_finite()||x.$v<0. {return Err(concat!("depleted or invalid ",stringify!($v)).into())}
    )*}}
    add!(glucose_ecf_mmol=>d_glucose_mmol,liver_glycogen_mmol=>d_liver_glycogen_mmol,
         muscle_glycogen_mmol=>d_muscle_glycogen_mmol, lactate_ecf_mmol=>d_lactate_mmol,
         insulin_plasma_pmol=>d_insulin_pmol,glucagon_plasma_pmol=>d_glucagon_pmol,
         ketone_ecf_mmol=>d_ketone_mmol,nefa_ecf_mmol=>d_nefa_mmol,
         hco3_ecf_mmol=>d_hco3_ecf_mmol,potassium_ecf_mmol=>d_k_ecf_mmol,
         potassium_icf_mmol=>d_k_icf_mmol);
    if x.hco3_ecf_mmol == 0. {
        return Err("exhausted bicarbonate buffer".into());
    }
    Ok(())
}

impl Host {
    #[inline(always)]
    fn conductance(self, s: &CompartmentState) -> f64 {
        let acid = (self.reference_ph - hh(s.hco3_ecf_mmol, self.ecf, self.co2)).max(0.);
        let i = s.insulin_plasma_pmol / (I0 * self.plasma);
        // Organic acidosis: little direct exchange near reference, with
        // smooth recruitment under acid stress and lost insulin action.
        self.ecf * (0.025 + 0.35 * sat(acid.powi(2), 0.1_f64.powi(2)) * (0.5 + 0.5 / (1. + i)))
    }
}

impl FluxModule for Module {
    fn owner(&self) -> OwnerDomain {
        OwnerDomain::MetabolismAcidbase
    }
    fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
        self.with_lactate_clearance(s, 1.)
    }
}

impl Module {
    pub(crate) fn with_lactate_clearance(
        &self, s: &CompartmentSnapshot, lactate_clearance_scale: f64,
    ) -> Result<Vec<FluxProposal>, String> {
        if self.drive.glucose_model.is_some_and(GlucoseModel::two_pool) {
            return Err("two_pool requires a stateful shared host".into());
        }
        self.with_meal(s,lactate_clearance_scale,&mut None,None,0.)
    }

    pub(crate) fn with_meal(
        &self, s: &CompartmentSnapshot, lactate_clearance_scale: f64,
        signals: &mut Option<fed::Signals>, gains: Option<fed::Gains>, oral_mmol_h: f64,
    ) -> Result<Vec<FluxProposal>, String> {
        self.with_work(s, lactate_clearance_scale, signals, gains, oral_mmol_h, None, None, false).map(Vec::from)
    }

    // The synchronized oxygen receipt is a demand, not a gain. Scale
    // the aerobic ceiling only, never mint extra oxygen at a fixed load.
    pub(crate) fn aerobic_reserve(demand: f64, eff_mito: f64) -> f64 {
        // Match the existing work sampler's 1.25 reserve ceiling.
        demand.min(1.25 * eff_mito.clamp(0.4, 1.6))
    }

    pub(crate) fn with_work(
        &self, s: &CompartmentSnapshot, lactate_clearance_scale: f64,
        signals: &mut Option<fed::Signals>, gains: Option<fed::Gains>, oral_mmol_h: f64,
        work_reserve: Option<f64>, gas: Option<&mut WorkGas>, daily: bool,
    ) -> Result<[FluxProposal; 2], String> {
        self.with_fuel(s, lactate_clearance_scale, signals, gains, oral_mmol_h,
            work_reserve, gas, daily, &mut Fuel::default(), EndocrineMod::NEUTRAL)
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn with_fuel(
        &self, s: &CompartmentSnapshot, lactate_clearance_scale: f64,
        signals: &mut Option<fed::Signals>, gains: Option<fed::Gains>, oral_mmol_h: f64,
        work_reserve: Option<f64>, gas: Option<&mut WorkGas>, daily: bool, fuel: &mut Fuel, em: EndocrineMod,
    ) -> Result<[FluxProposal; 2], String> {
        let mut d = self.drive;
        // Validate the prescription first: an explicit fast still forbids
        // exogenous intake. Residual absorption from earlier daily meals is
        // internal transfer, even after the overnight transition. Retain
        // every rate bound on the combined flow before integrating it.
        d.validate()?;
        if daily {
            if oral_mmol_h < 0. || d.glucose_intake_mmol_h != 0. {
                return Err("daily carbohydrate requires one nonnegative gut receipt".into());
            }
            d.glucose_intake_mmol_h = oral_mmol_h;
            d.validate_rates()?;
        }
        if !s.dt_h.is_finite() || !(0.0..=72.).contains(&s.dt_h) {
            return Err("metabolic interval must be 0..=72 h; split longer intervals".into());
        }
        let mut m = FluxProposal::new(
            FluxChannel::Metabolism,
            Transfers::default(),
            Boundary::default(),
        );
        let mut acid = FluxProposal::new(
            FluxChannel::AcidBase,
            Transfers::default(),
            Boundary::default(),
        );
        if s.dt_h == 0. {
            return Ok([m, acid]);
        }
        let mut x = s.stocks;
        let host = Host {
            work_reserve,
            thermal_kg: if s.subject == Subject::MaleRef { 75. } else { 63. },
            lactate_clearance_scale,
            ecf: x.ecf_l(),
            plasma: x.plasma_volume_l,
            co2: x.paco2_mmhg,
            mass: match s.subject {
                Subject::FemaleRef => 60.,
                Subject::MaleRef => 73.,
            },
            reserve: x.hepatic_synthetic_reserve,
            reference_ph: hh(24., 1., 40.),
            k_icf0: CompartmentState::reference(s.subject).potassium_icf_mmol,
        };
        // Dispatch once per accepted cell. Both specializations use the
        // same ledger and midpoint equations, with no change of time grid.
        if signals.is_some() {
            Self::integrate::<true>(&mut x, host, d, s.dt_h, signals, gains, oral_mmol_h,
                gas, daily, fuel, em, &mut m, &mut acid)?;
        } else {
            Self::integrate::<false>(&mut x, host, d, s.dt_h, signals, gains, oral_mmol_h,
                gas, daily, fuel, em, &mut m, &mut acid)?;
        }
        acid.delta.d_k_icf_mmol = -acid.delta.d_k_ecf_mmol;
        let [p, mg] = crate::bus_mineral_electrolytes::shift(s);
        acid.delta.d_po4_ecf_mmol = p;
        acid.delta.d_po4_icf_mmol = -p;
        acid.delta.d_mg_ecf_mmol = mg;
        acid.delta.d_mg_icf_mmol = -mg;
        Ok([m, acid])
    }

    fn integrate<const TWO_POOL: bool>(
        x: &mut CompartmentState, host: Host, d: MetabolicDrive, dt_h: f64,
        signals: &mut Option<fed::Signals>, gains: Option<fed::Gains>, oral_mmol_h: f64,
        mut gas: Option<&mut WorkGas>, daily: bool, fuel: &mut Fuel, em: EndocrineMod, m: &mut FluxProposal, acid: &mut FluxProposal,
    ) -> Result<(), String> {
        // Midpoint quadrature of rate proposals. The two independent
        // integrals must agree even when a large internal flux cancels.
        const REFERENCE: crate::gi_transit::GlucoseParams = crate::gi_transit::GlucoseParams::adult(false);
        let mut signal = *signals;
        let max_tick = if TWO_POOL { 15. / 3600. } else { TICK_H };
        let ticks = (dt_h / max_tick).ceil() as usize;
        let h = dt_h / ticks as f64;
        let mut cd = Transfers::default();
        let mut cb = Boundary::default();
        fn add(sum: &mut f64, err: &mut f64, q: f64) {
            let y = q - *err;
            let z = *sum + y;
            *err = (z - *sum) - y;
            *sum = z;
        }
        let eff_gains_or_default = {
            let mut g = gains.unwrap_or_default();
            g.peripheral *= em.si_mult;
            g.beta *= em.beta_mult;
            g
        };
        for j in 0..ticks {
            let (mid, mut flow, left) = if TWO_POOL {
                let state = signal.as_mut().expect("two-pool initial condition");
                let p = &REFERENCE;
                state.midpoint(&host,x,d,h,p,eff_gains_or_default,oral_mmol_h,em)?
            } else {
                let start = host.turnover(x, d, h, None, None, em);
                let mid = trial(*x, start.change(0.5 * h, d))?;
                (mid, host.turnover(&mid, d, h, None, None, em), start.cycling.appearance)
            };
            if daily {
                // Remove the reference replenishment source before either
                // the committed transfer or its external ledger is formed.
                flow.indirect_storage=0.;
            }
            if daily && TWO_POOL {
                // Partition, never duplicate, the existing two-pool
                // synthesis. Give depleted hepatic stores first claim.
                // The midpoint can contain provisional muscle synthesis which
                // will instead go to liver. Work can spend only the opening
                // muscle donor. Recompute oxygen and lactate on the same fuel
                // mix if the RK stage has borrowed that provisional credit.
                if flow.muscle_use * h > x.muscle_glycogen_mmol {
                    let mut funded = mid;
                    funded.muscle_glycogen_mmol = x.muscle_glycogen_mmol * (1. - 8. * f64::EPSILON);
                    let corrected = host.turnover(&funded, d, h, Some(eff_gains_or_default), None, em);
                    flow.muscle_use = corrected.muscle_use;
                    flow.lactate_net = corrected.lactate_net;
                    flow.cycling = corrected.cycling;
                    flow.lipolysis = corrected.lipolysis;
                    flow.fat_oxidation = corrected.fat_oxidation;
                }
                // Liver has first claim only while its fractional reserve
                // is lower. Depleted muscle retains a share of new synthesis.
                let muscle = x.muscle_glycogen_mmol / (83.3 * 0.4 * host.mass);
                let liver = mid.liver_glycogen_mmol / LIVER0;
                let priority = if muscle < liver { muscle / liver } else { 1. };
                let restore=(flow.muscle_storage * priority).min((LIVER0-mid.liver_glycogen_mmol).max(0.)/h);
                flow.muscle_storage-=restore;
                flow.liver_release-=restore;
            }
            if let Some(cell) = gas.as_deref_mut() {
                // Decompose the *same* linear clearance as turnover at
                // both RK stages. No ketones, sepsis or metformin carbon.
                let w = flow.cycling;
                let k = 2. * host.lactate_clearance_scale;
                let tag_mid = cell.tagged_mmol + 0.5 * h * (left - k * cell.tagged_mmol);
                let cleared = k * tag_mid;
                cell.tagged_mmol += h * (w.appearance - cleared);
                cell.produced_mmol += h * w.appearance;
                cell.cleared_mmol += h * cleared;
                // During oxygen debt repayment, use cleared exercise
                // lactate up to the available oxygen (C3 + 3 O2). This
                // is a partition of the existing disappearance, never
                // a second removal. The unused portion exits the model.
                let recycled = if d.exercise == 0. {
                    cleared.min(w.c16 * 23. / 3.)
                } else { 0. };
                let spared = 3. * recycled / 23.;
                flow.fat_oxidation -= spared;
                flow.lipolysis -= spared;
                cell.lactate_oxidized_mmol += h * recycled;
                cell.c6_mmol += h * w.c6;
                cell.c16_mmol += h * (w.c16 - spared).max(0.);
                cell.plasma_c6_mmol += h * w.plasma;
                cell.glycogen_mmol += h * w.glycogen;
            }
            #[cfg(test)]
            FUEL_TRACE.with(|slot| {
                if let Some(old) = slot.get() {
                    RENAL_TRACE.with(|r| r.set(r.get() + h * flow.renal_gng));
                    let rates = [1., flow.gng, flow.liver_release, flow.indirect_storage,
                        d.glucose_intake_mmol_h, flow.uptake, flow.tissue, flow.muscle_storage,
                        flow.muscle_use, flow.ketogenesis, flow.ketolysis, flow.insulin_net];
                    slot.set(Some(std::array::from_fn(|i| old[i] + h * rates[i])));
                }
            });
            fuel.nefa += h * flow.lipolysis;
            if daily && !d.fasting {
                // Simultaneous appearance and oxidation can be displaced
                // together without drawing from circulating NEFA or ketones.
                fuel.oxidizable_nefa += h * flow.lipolysis.min(flow.fat_oxidation).max(0.);
                fuel.oral_disposal += h * oral_mmol_h.min(flow.uptake.max(0.));
            }
            fuel.precursor += h * (flow.gng + flow.indirect_storage);
            fuel.uptake += h * flow.uptake;
            let mut dx = flow.change(h, d);
            let b = flow.external(h, d);
            apply_trial(x, &dx)?;
            // Implicit intracellular redistribution. During completed
            // private substeps both volumes are frozen at the bus left
            // boundary. The Stage 0 K equation then has a closed-form
            // backward Euler solve. The final substep is EXCLUSIVELY
            // reserved for the joint bus solve at actual endpoint volume,
            // PaCO2 and renal K. Never charge either time slice twice.
            let a = h * host.conductance(&mid);
            if j + 1 == ticks {
                acid.k_shift_mmol_h_ph = a / dt_h;
            } else {
                // Moving k to ECF lowers the intracellular reserve by k.
                // Both changes oppose transfer in the implicit gradient.
                let k_eq = K0 * (x.potassium_icf_mmol / host.k_icf0);
                let gradient = host.reference_ph
                    - hh(x.hco3_ecf_mmol, host.ecf, host.co2)
                    - (x.potassium_ecf_mmol / host.ecf - k_eq) / K0;
                let k = a * gradient / (1. + a / (host.ecf * K0) + a / host.k_icf0);
                if !(-x.potassium_ecf_mmol..=x.potassium_icf_mmol).contains(&k) {
                    return Err("unavailable potassium donor".into());
                }
                x.potassium_ecf_mmol += k;
                x.potassium_icf_mmol -= k;
                dx.d_k_ecf_mmol += k;
            }
            macro_rules! accumulate {($dest:ident,$($name:ident),*)=>{$(
                add(&mut $dest.delta.$name,&mut cd.$name,dx.$name);
            )*}}
            accumulate!(
                m,
                d_glucose_mmol,
                d_glucose_tissue_mmol,
                d_liver_glycogen_mmol,
                d_muscle_glycogen_mmol,
                d_nefa_mmol,
                d_ketone_mmol,
                d_lactate_mmol,
                d_insulin_pmol,
                d_glucagon_pmol
            );
            accumulate!(acid, d_hco3_ecf_mmol, d_k_ecf_mmol);
            macro_rules! external {($dest:ident,$($name:ident),*)=>{$(
                add(&mut $dest.boundary.$name,&mut cb.$name,b.$name);
            )*}}
            external!(
                m,
                glucose_equiv_mmol,
                nefa_mmol,
                ketone_mmol,
                lactate_mmol,
                insulin_pmol,
                glucagon_pmol
            );
            external!(acid, bicarbonate_mmol);
        }
        *signals = signal;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conservation_bus::{
        ConservationBusState, ConservationStepEngine, FluxExecutionOrder as Order,
    };
    const H: u64 = 3_600_000_000;
    const SEXES: [Subject; 2] = [Subject::FemaleRef, Subject::MaleRef];
    const ORDERS: [Order; 5] = [
        Order::Canonical,
        Order::Reversed,
        Order::Shuffled(7),
        Order::Shuffled(2026),
        Order::Shuffled(93),
    ];

    #[test]
    fn committed_cycling_ledger_closes_at_every_intensity() {
        for sex in SEXES {
            let start = ConservationBusState::reference(sex).snapshot(30_000_000).unwrap();
            let kg = if sex == Subject::MaleRef { 75. } else { 63. };
            let mut last = 0.;
            for i in 0..=125 {
                let reserve = i as f64 / 100.;
                let m = Module::new(MetabolicDrive { exercise: reserve.min(1.), ..Default::default() });
                let mut w = WorkGas::default();
                let p = m.with_work(&start, 1., &mut None, None, 0., Some(reserve), Some(&mut w), false).unwrap();
                let a = p[0].delta;
                let b = p[1].delta;
                assert!((w.oxygen() * 22.414 - reserve * 46.5 * kg * 0.5).abs() < 1e-12);
                assert!((w.glycogen_mmol + w.plasma_c6_mmol - w.c6_mmol - w.produced_mmol / 2.).abs() < 1e-12);
                assert!((a.d_muscle_glycogen_mmol + w.glycogen_mmol).abs() < 1e-12);
                assert!((b.d_hco3_ecf_mmol + a.d_lactate_mmol + a.d_ketone_mmol).abs() < 1e-12);
                assert!((a.d_lactate_mmol - w.buffer_co2()).abs() < 1e-12);
                assert!((a.d_glucose_mmol + a.d_liver_glycogen_mmol + a.d_muscle_glycogen_mmol
                    - p[0].boundary.glucose_equiv_mmol).abs() < 1e-12);
                if i > 0 {
                    let rq = w.oxidative_co2() / w.oxygen();
                    assert!(rq >= last - 1e-12 && rq <= 1. + 1e-12);
                    last = rq;
                } else {
                    assert_eq!(w.buffer_co2(), 0.);
                    assert_eq!(w.oxygen(), 0.);
                }
            }
            let mut depleted = start;
            depleted.stocks.muscle_glycogen_mmol = 0.;
            depleted.stocks.hco3_ecf_mmol = 1.;
            let mut w = WorkGas::default();
            let m = Module::new(MetabolicDrive { exercise: 1., ..Default::default() });
            let p = m.with_work(&depleted, 1., &mut None, None, 0., Some(1.), Some(&mut w), false).unwrap();
            assert_eq!(w.glycogen_mmol, 0.);
            assert!(p[1].delta.d_hco3_ecf_mmol > -1.);
        }
    }

    fn dka(x: f64) -> MetabolicDrive {
        MetabolicDrive {
            insulin_deficiency: x,
            ..Default::default()
        }
    }
    fn fasting() -> MetabolicDrive {
        MetabolicDrive {
            fasting: true,
            ..Default::default()
        }
    }
    fn step(
        state: &mut ConservationBusState,
        d: MetabolicDrive,
        dt: u64,
    ) -> crate::conservation_bus::Commit {
        let m = Module::new(d);
        ConservationStepEngine::new(&[&m])
            .unwrap()
            .step(state, dt)
            .unwrap()
    }
    fn resumed(s: ConservationBusState) -> ConservationBusState {
        serde_json::from_slice(&serde_json::to_vec(&s).unwrap()).unwrap()
    }
    fn audit(x: crate::conservation_bus::Commit) -> f64 {
        let a = x.audit;
        assert!(a.iterations <= 4);
        let r = a
            .max_mass_balance_residual
            .max(a.max_ion_balance_residual)
            .max(a.max_volume_balance_residual);
        assert!(r < 1e-12);
        r
    }
    fn near(x: f64, y: f64) {
        assert!((x - y).abs() < 1e-12, "{x} vs {y}")
    }
    fn metrics(s: CompartmentSnapshot) -> [f64; 11] {
        let p = s.stocks;
        [
            s.derived.glucose_mg_dl,
            s.derived.ketone_mmol_l,
            s.derived.arterial_ph,
            s.derived.serum_k_mmol_l,
            p.insulin_plasma_pmol / p.plasma_volume_l,
            p.glucagon_plasma_pmol / p.plasma_volume_l,
            p.nefa_ecf_mmol / p.ecf_l(),
            p.hco3_ecf_mmol / p.ecf_l(),
            p.liver_glycogen_mmol,
            p.muscle_glycogen_mmol,
            p.lactate_ecf_mmol / p.ecf_l(),
        ]
    }

    // Sum external entries over the full window. Compare to measured
    // endpoint differences including both internal glycogen and K legs.
    #[derive(Default)]
    struct Budget {
        totals: Boundary,
        correction: Boundary,
        worst: f64,
        iterations: u8,
    }
    impl Budget {
        fn book(&mut self, c: crate::conservation_bus::Commit) {
            self.worst = self.worst.max(audit(c));
            self.iterations = self.iterations.max(c.audit.iterations);
            let b = c.audit.boundary;
            macro_rules! total {($($f:ident),*)=>{$(
                let y=b.$f-self.correction.$f;
                let sum=self.totals.$f+y;
                self.correction.$f=(sum-self.totals.$f)-y;
                self.totals.$f=sum;
            )*}}
            total!(
                glucose_equiv_mmol,
                nefa_mmol,
                lactate_mmol,
                insulin_pmol,
                glucagon_pmol,
                ketone_mmol,
                potassium_mmol,
                bicarbonate_mmol,
                sodium_mmol,
                chloride_mmol,
                water_l
            );
        }
        fn check(&self, a: CompartmentState, z: CompartmentState) -> f64 {
            let b = self.totals;
            let mut max = self.worst;
            for (delta, entry) in [
                (
                    (z.glucose_ecf_mmol - a.glucose_ecf_mmol)
                        + (z.liver_glycogen_mmol - a.liver_glycogen_mmol)
                        + (z.muscle_glycogen_mmol - a.muscle_glycogen_mmol),
                    b.glucose_equiv_mmol,
                ),
                (z.nefa_ecf_mmol - a.nefa_ecf_mmol, b.nefa_mmol),
                (z.ketone_ecf_mmol - a.ketone_ecf_mmol, b.ketone_mmol),
                (z.lactate_ecf_mmol - a.lactate_ecf_mmol, b.lactate_mmol),
                (
                    z.insulin_plasma_pmol - a.insulin_plasma_pmol,
                    b.insulin_pmol,
                ),
                (
                    z.glucagon_plasma_pmol - a.glucagon_plasma_pmol,
                    b.glucagon_pmol,
                ),
                (z.hco3_ecf_mmol - a.hco3_ecf_mmol, b.bicarbonate_mmol),
                (
                    (z.potassium_ecf_mmol - a.potassium_ecf_mmol)
                        + (z.potassium_icf_mmol - a.potassium_icf_mmol),
                    b.potassium_mmol,
                ),
                (z.sodium_ecf_mmol - a.sodium_ecf_mmol, b.sodium_mmol),
                (z.chloride_ecf_mmol - a.chloride_ecf_mmol, b.chloride_mmol),
                (
                    (z.ecf_l() - a.ecf_l()) + (z.intracellular_volume_l - a.intracellular_volume_l),
                    b.water_l,
                ),
            ] {
                near(delta, entry);
                max = max.max((delta - entry).abs());
            }
            max
        }
    }
    #[test]
    fn basal_and_no_advance() {
        for sex in SEXES {
            let mut state = ConservationBusState::reference(sex);
            let before = state;
            step(&mut state, dka(1.), 0);
            assert_eq!(state, before);
            let mut b = Budget::default();
            let mut drift = 0f64;
            for _ in 0..48 {
                let c = step(&mut state, dka(0.), H);
                b.book(c);
                for (x, y) in metrics(c.snapshot)
                    .into_iter()
                    .zip(metrics(before.snapshot(0).unwrap()))
                {
                    drift = drift.max((x - y).abs());
                    assert!((x - y).abs() < 1e-6);
                }
                let (sid, ph) = acid_base(&c.snapshot.stocks);
                near(sid, c.snapshot.derived.strong_ion_diff_meq_l);
                near(ph, c.snapshot.derived.arterial_ph);
            }
            println!(
                "BASAL {sex:?} {drift:e} {:e}",
                b.check(
                    before.snapshot(0).unwrap().stocks,
                    state.snapshot(0).unwrap().stocks
                )
            );
        }
    }
    #[test]
    fn fixed_grid_replay_and_refinement() {
        for sex in SEXES {
            for d in [
                dka(0.),
                dka(0.3),
                dka(0.6),
                dka(0.85),
                dka(0.95),
                dka(1.),
                fasting(),
            ] {
                let mut grid = Vec::new();
                let mut worst = 0f64;
                for n in [1u64, 2, 4] {
                    let mut v = ConservationBusState::reference(sex);
                    let mut fork = v;
                    let mut b = Budget::default();
                    let mut trajectory = Vec::new();
                    for t in 1..=48 * n {
                        let c = step(&mut v, d, H / n);
                        b.book(c);
                        step(&mut fork, d, H / n);
                        if t == 6 * n || t == 12 * n {
                            fork = resumed(fork);
                        }
                        if t % n == 0 {
                            assert_eq!(v, fork);
                            trajectory.push(metrics(c.snapshot));
                            worst = worst
                                .max(b.check(CompartmentState::reference(sex), c.snapshot.stocks));
                        }
                    }
                    grid.push(trajectory);
                }
                let mut err = 0f64;
                for coarser in &grid[..2] {
                    for (a, b) in coarser.iter().zip(&grid[2]) {
                        for (&l, &r) in a.iter().zip(b) {
                            err = err.max((l - r).abs() / r.abs().max(1e-9));
                        }
                    }
                }
                println!(
                    "REFINE {sex:?} {} {} {err:.6e} {worst:.6e}",
                    d.insulin_deficiency, d.fasting
                );
                assert!(err < 0.01);
            }
        }
    }
    #[test]
    fn treatment_and_absorption() {
        for sex in SEXES {
            let mut s = ConservationBusState::reference(sex);
            let early = step(&mut s, dka(0.95), 6 * H);
            let mut alkali = s;
            let mut untreated = s;
            let mut d = dka(0.95);
            d.insulin_infusion_pmol_h = 900.;
            let mut bc = dka(0.95);
            bc.bicarbonate_mmol_h = 6.;
            let ins = step(&mut s, d, 6 * H);
            let buffer = step(&mut alkali, bc, 6 * H);
            let control = step(&mut untreated, dka(0.95), 6 * H);
            assert!(ins.snapshot.derived.serum_k_mmol_l < control.snapshot.derived.serum_k_mmol_l);
            assert!(ins.snapshot.derived.glucose_mg_dl < early.snapshot.derived.glucose_mg_dl);
            assert!(ins.snapshot.derived.ketone_mmol_l < early.snapshot.derived.ketone_mmol_l);
            assert!(ins.snapshot.derived.arterial_ph > control.snapshot.derived.arterial_ph);
            assert!(buffer.snapshot.derived.arterial_ph > control.snapshot.derived.arterial_ph);
            near(
                buffer.snapshot.derived.ketone_mmol_l,
                control.snapshot.derived.ketone_mmol_l,
            );
            near(
                buffer.snapshot.stocks.hco3_ecf_mmol - control.snapshot.stocks.hco3_ecf_mmol,
                36.,
            );
            for c in [early, control, ins, buffer] {
                audit(c);
            }
            let mut meal = ConservationBusState::reference(sex);
            let mut exercise = meal;
            let m = step(
                &mut meal,
                MetabolicDrive {
                    glucose_intake_mmol_h: 150.,
                    ..Default::default()
                },
                H,
            );
            let w = step(
                &mut exercise,
                MetabolicDrive {
                    exercise: 0.65,
                    ..Default::default()
                },
                H,
            );
            assert!(m.snapshot.derived.glucose_mg_dl > 91.76);
            assert!(m.snapshot.stocks.insulin_plasma_pmol > I0 * m.snapshot.stocks.plasma_volume_l);
            assert!(
                w.snapshot.stocks.muscle_glycogen_mmol
                    < CompartmentState::reference(sex).muscle_glycogen_mmol
            );
            assert!(w.snapshot.derived.lactate_mmol_l > 1.);
            for c in [m, w] {
                let e = c.audit.boundary;
                near(e.bicarbonate_mmol, -e.ketone_mmol - e.lactate_mmol);
                near(e.sodium_mmol, 0.);
                near(e.potassium_mmol, 0.);
                near(e.water_l, 0.);
                audit(c);
            }
        }
    }
    #[test]
    fn deficiency_and_fasting_time_courses() {
        for sex in SEXES {
            let mut controls = [[0.; 11]; 5];
            for deficit in [0., 0.3, 0.6, 0.85, 0.95] {
                let mut state = ConservationBusState::reference(sex);
                let mut ledger = Budget::default();
                let mut trajectory = Vec::new();
                for t in 1..=48 {
                    let c = step(&mut state, dka(deficit), H);
                    ledger.book(c);
                    if [1, 6, 12, 24, 48].contains(&t) {
                        let y = metrics(c.snapshot);
                        let k = trajectory.len();
                        if deficit > 0. {
                            assert!(
                                y[0] > controls[k][0]
                                    && y[1] > controls[k][1]
                                    && y[2] < controls[k][2]
                            );
                            assert!(y[6] > controls[k][6] && y[4] < controls[k][4]);
                        }
                        controls[k] = y;
                        trajectory.push(y);
                        let residual =
                            ledger.check(CompartmentState::reference(sex), c.snapshot.stocks);
                        println!(
                            "DKA {sex:?} {deficit} {t} {} {} {} {} {} {} {} {} {} {residual:e}",
                            y[0], y[1], y[2], y[3], y[4], y[5], y[6], y[7], y[8]
                        );
                        near(y[7] + y[1] + y[10], 24. + B0 + 1.);
                    }
                }
                if deficit > 0. {
                    assert!(
                        trajectory[0][0] < trajectory[1][0] && trajectory[1][0] < trajectory[3][0]
                    );
                }
                if deficit == 0.95 {
                    for v in trajectory.windows(2) {
                        assert!(v[0][0] < v[1][0] && v[0][1] < v[1][1] && v[0][2] > v[1][2]);
                    }
                    assert!(
                        trajectory[3][0] > 200. && trajectory[3][1] > 3. && trajectory[3][2] < 7.30
                    );
                    assert!(trajectory[3][3] > K0 && trajectory[3][5] > A0);
                }
            }
            let mut cells = ConservationBusState::reference(sex);
            let mut b = Budget::default();
            for t in 1..=72 {
                let c = step(&mut cells, fasting(), H);
                b.book(c);
                if t >= 24 {
                    let y = metrics(c.snapshot);
                    assert!(
                        (65.0..91.76).contains(&y[0]) && (1.0..3.).contains(&y[1]) && y[2] > 7.35
                    );
                    assert!(y[4] < I0 && y[5] > A0 && y[8] < LIVER0);
                    let e = b.check(CompartmentState::reference(sex), c.snapshot.stocks);
                    if [24, 48, 52, 72].contains(&t) {
                        println!(
                            "FAST {sex:?} {t} {} {} {} {} {} {} {} {e:e}",
                            y[0], y[1], y[2], y[3], y[4], y[5], y[6]
                        );
                    }
                }
            }
        }
    }

    // Independent, balanced test-only peers. They neither depend on this
    // module nor exchange drafts with it. Exercise every domain in order.
    struct Peer(OwnerDomain);
    impl FluxModule for Peer {
        fn owner(&self) -> OwnerDomain {
            self.0
        }
        fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
            let h = s.dt_h;
            let mut dx = Transfers::default();
            let mut b = Boundary::default();
            let ch = match self.0 {
                OwnerDomain::CardiorenalPk => {
                    let renal = renal_glycosuria_signal(s);
                    let spill = renal.glucose_mmol_h.min(s.stocks.glucose_ecf_mmol * 0.1);
                    dx.d_glucose_mmol = -spill * h;
                    b.glucose_equiv_mmol = -spill * h;
                    dx.d_water_plasma_l = -0.0005 * h;
                    b.water_l = -0.0005 * h;
                    dx.d_k_ecf_mmol = -0.003 * h;
                    b.potassium_mmol = -0.003 * h;
                    FluxChannel::Renal
                }
                OwnerDomain::LungCirculation => {
                    dx.d_paco2_mmhg = -0.05 * h;
                    FluxChannel::Pulmonary
                }
                OwnerDomain::LiverCoagBrain => {
                    dx.d_glucose_mmol = 0.06 * h;
                    dx.d_liver_glycogen_mmol = -0.06 * h;
                    FluxChannel::Hepatic
                }
                _ => unreachable!(),
            };
            Ok(vec![FluxProposal::new(ch, dx, b)])
        }
    }
    #[test]
    fn actual_permutations() {
        use OwnerDomain::*;
        let metabolism = Module::new(dka(0.95));
        let engine = ConservationStepEngine::new(&[
            &Peer(CardiorenalPk),
            &metabolism,
            &Peer(LiverCoagBrain),
            &Peer(LungCirculation),
        ])
        .unwrap();
        for sex in SEXES {
            let mut canonical = Vec::new();
            for order in ORDERS {
                let mut state = ConservationBusState::reference(sex);
                let mut b = Budget::default();
                for n in 0..48 {
                    let c = engine.step_in_order(&mut state, H / 2, order).unwrap();
                    b.book(c);
                    if order == Order::Canonical {
                        canonical.push((state, c.audit));
                    } else {
                        assert_eq!((state, c.audit), canonical[n]);
                    }
                }
                let end = state.snapshot(0).unwrap();
                assert!(
                    end.stocks.paco2_mmhg < 40.
                        && end.stocks.plasma_volume_l
                            < CompartmentState::reference(sex).plasma_volume_l
                );
                println!(
                    "ORDER {sex:?} {order:?} {} {:e}",
                    b.iterations,
                    b.check(CompartmentState::reference(sex), end.stocks)
                );
            }
        }
    }
    #[test]
    fn meal_energy_funds_only_net_storage_and_respects_reserves() {
        use crate::conservation_bus::{KG_PER_NEFA, PROTEIN_N};
        for sex in [Subject::FemaleRef, Subject::MaleRef] {
            let s = ConservationBusState::reference(sex).snapshot(3_600_000_000).unwrap();
            for carbs in [0., 160.] {
                let meal = crate::gi_transit::nutrients::Export {
                    portal_aa_n_mmol: 20., splanchnic_urea_n_mmol: 5.,
                    lpl_adipose_tg_cleared_kg: 0.0015,
                };
                let mut f = substrates(&s, Fuel::default(), Default::default(), false, 0., 1., Some(meal));
                let dx = Transfers { d_liver_glycogen_mmol: 2., ..Default::default() };
                let packet = MealEnergy {
                    reference_kcal: 80., carbohydrate_kcal: carbs, medium_chain_kg: 0.0005, urinary_glucose_kcal: 0.,
                };
                let (q, dnl) = f.partition(&s, &dx, packet, 5.).unwrap();
                let input = carbs + 25. * 4000. / PROTEIN_N + 0.0025 * 9000.;
                let fat_kg = f.dietary_fat + dnl - f.mobilized * KG_PER_NEFA;
                let stored = 9000. * fat_kg + 2. * 0.18016 * 4.
                    + (20. - f.deaminated_n) * 4000. / PROTEIN_N;
                assert!((input - stored - 80. - q.adjustment_kcal).abs() < 1e-12);
                assert_eq!(dnl > 0., carbs > 0.);
                assert_eq!(f.mobilized > 0., carbs == 0.);
                assert_eq!(Calorimetry::decode(q.encode()).unwrap(),q);
                let mut invalid = q.encode();
                invalid[0] = "NaN".into();
                assert!(Calorimetry::decode(invalid).is_err());
            }
            let mut depleted = s;
            depleted.stocks.adipose_tg_delta_kg = 0.5 - s.stocks.stores(sex).fat;
            let mut f = substrates(&depleted,Fuel::default(),Default::default(),false,0.,1.,
                Some(Default::default()));
            assert!(f.partition(&depleted,&Transfers::default(),MealEnergy {
                reference_kcal:80., carbohydrate_kcal:0., medium_chain_kg:0., urinary_glucose_kcal:0.,
            },0.).is_err());
        }
    }

    #[test]
    fn mixed_turnover_uses_only_available_substitutes() {
        use crate::conservation_bus::{KG_PER_NEFA, PROTEIN_N};
        for sex in [Subject::FemaleRef, Subject::MaleRef] {
            let mut s = ConservationBusState::reference(sex).snapshot(3_600_000_000).unwrap();
            s.stocks.adipose_tg_delta_kg = -0.2;
            let mut meal = crate::gi_transit::nutrients::Export::default();
            meal.lpl_adipose_tg_cleared_kg = 3. * KG_PER_NEFA;
            meal.portal_aa_n_mmol = 50.;
            let run = |snap: &CompartmentSnapshot, fasting, oxidation, oral| {
                let fuel = Fuel {
                    nefa: 10., oxidizable_nefa: oxidation, oral_disposal: oral,
                    ..Default::default()
                };
                substrates(snap, fuel, Default::default(), fasting, 0., 1., Some(meal))
            };
            let none = run(&s, false, 0., 0.);
            let lipid = run(&s, false, 10., 0.);
            let both = run(&s, false, 10., 30.);
            assert_eq!(both.dietary_fat, meal.lpl_adipose_tg_cleared_kg);
            assert!(none.mobilized > lipid.mobilized && lipid.mobilized > both.mobilized);
            assert!(none.mobilized - lipid.mobilized <= 1.);
            assert!(none.mobilized - both.mobilized <= 4.);
            assert!(none.mobilized - run(&s, false, 0.5, 30.).mobilized <= 0.5);
            assert_eq!(run(&s,true,10.,30.).mobilized, run(&s,true,0.,0.).mobilized);
            let mut full = s;
            full.stocks.muscle_protein_delta_kg = 0.1;
            let saturated = run(&full, false, 10., 30.);
            assert!(saturated.protein_kg < both.protein_kg);
            assert!(saturated.deaminated_n > both.deaminated_n);
            full.stocks.amino_acid_ecf_delta_mmol = 50.;
            let high = run(&full, false, 10., 30.);
            assert!(high.deaminated_n > saturated.deaminated_n);
            let remaining = full.stocks.stores(sex).aa + high.diet_n
                - high.protein_kg * PROTEIN_N - high.deaminated_n;
            assert!(remaining > 0.);
        }
    }

    #[test]
    fn renal_signal_and_two_channels() {
        for sex in SEXES {
            let mut input = ConservationBusState::reference(sex).snapshot(H).unwrap();
            let mut previous = 0.;
            for g in [60., 91.76, 179., 180., 190., 350., 600.] {
                input.derived.glucose_mg_dl = g;
                let spill = renal_glycosuria_signal(&input);
                if g <= 180. {
                    near(spill.glucose_mmol_h, 0.);
                } else {
                    assert!(spill.glucose_mmol_h > previous);
                }
                near(spill.glucose_mmol_h, spill.osmotic_load_mosm_h);
                assert!(spill.filtered_mmol_h > spill.glucose_mmol_h);
                previous = spill.glucose_mmol_h;
            }
            input.derived.gfr_ml_min = 0.;
            near(renal_glycosuria_signal(&input).glucose_mmol_h, 0.);
            let module = Module::new(dka(0.95));
            assert_eq!(module.owner(), OwnerDomain::MetabolismAcidbase);
            let clean = ConservationBusState::reference(sex).snapshot(H).unwrap();
            let proposals = module.propose(&clean).unwrap();
            assert_eq!(proposals.len(), 2);
            assert_eq!(proposals[0].channel, FluxChannel::Metabolism);
            assert_eq!(proposals[1].channel, FluxChannel::AcidBase);
            assert!(proposals[1].k_shift_mmol_h_ph > 0.);
            let m = proposals[0].delta;
            let a = proposals[1].delta;
            near(a.d_hco3_ecf_mmol, -m.d_ketone_mmol - m.d_lactate_mmol);
            near(a.d_k_icf_mmol, -a.d_k_ecf_mmol);
        }
    }
    #[test]
    fn hormone_and_c16_controls() {
        for sex in SEXES {
            let x = CompartmentState::reference(sex);
            let host = Host {
                work_reserve: None,
                thermal_kg: 0.,
                lactate_clearance_scale: 1.,
                ecf: x.ecf_l(),
                plasma: x.plasma_volume_l,
                co2: x.paco2_mmhg,
                mass: match sex {
                    Subject::FemaleRef => 60.,
                    Subject::MaleRef => 73.,
                },
                reserve: 1.,
                reference_ph: acid_base(&x).1,
                k_icf0: x.potassium_icf_mmol,
            };
            let base = host.rates(&x, dka(0.), TICK_H);
            near(base.gng / (base.gng + base.liver_release), 0.47);
            near(base.liver_release, base.indirect_storage);
            let mut low = x;
            low.insulin_plasma_pmol *= 0.5;
            let mut high = x;
            high.glucagon_plasma_pmol *= 1.65;
            for state in [low, high] {
                let f = host.rates(&state, dka(0.), TICK_H);
                assert!(f.gng > base.gng && f.liver_release > base.liver_release);
                assert!(f.ketogenesis > base.ketogenesis && f.lipolysis > base.lipolysis);
                let d = f.change(TICK_H, dka(0.));
                // Palmitate disappearing outside oxidation is the sole
                // substrate for this ketone production reaction.
                near(
                    4. * (TICK_H * (f.lipolysis - f.fat_oxidation) - d.d_nefa_mmol),
                    d.d_ketone_mmol + TICK_H * f.ketolysis,
                );
            }
            let mut none = low;
            none.nefa_ecf_mmol = 0.;
            near(host.rates(&none, dka(1.), TICK_H).ketogenesis, 0.);
            none.liver_glycogen_mmol = 0.;
            near(host.rates(&none, dka(1.), TICK_H).liver_release, 0.);
        }
    }
    #[test]
    fn implicit_only_at_joint_boundary() {
        for sex in SEXES {
            let sut = Module::default();
            let mut left = ConservationBusState::reference(sex)
                .snapshot(10_000_000)
                .unwrap();
            let mut last = 0.;
            for ph in [7.42, 7.40, 7.38, 7.20, 7.05] {
                left.stocks.hco3_ecf_mmol = left.stocks.ecf_l() * 1.2 * 10_f64.powf(ph - 6.1);
                let a = sut.propose(&left).unwrap()[1];
                // With no insulin perturbation and a single tick the
                // passive term may only be charged by the bus.
                near(a.delta.d_k_ecf_mmol, 0.);
                near(a.delta.d_k_icf_mmol, 0.);
                assert!(a.k_shift_mmol_h_ph >= last && a.k_shift_mmol_h_ph > 0.);
                last = a.k_shift_mmol_h_ph;
            }
            left.stocks.insulin_plasma_pmol *= 0.25;
            let low = sut.propose(&left).unwrap()[1];
            assert!(low.k_shift_mmol_h_ph > last && low.delta.d_k_ecf_mmol > 0.);
        }
    }
    #[test]
    fn resolve_inner_grid_and_therapy_edge() {
        // Hourly and quarter-hour grids share 90 s internal quadrature.
        // Also refine that clock itself. Use a genuine bus step for
        // each observation and preserve the intervention edge at 12 h.
        for subject in SEXES {
            let mut courses = Vec::new();
            for dt in [H, 5_000_000, 2_500_000] {
                let mut records = Vec::new();
                let mut state = ConservationBusState::reference(subject);
                let mut drive = dka(0.95);
                let mut budget = Budget::default();
                while state.elapsed_us() < 36 * H {
                    let t = state.elapsed_us();
                    if t == 12 * H {
                        state = resumed(state);
                        drive.insulin_infusion_pmol_h = 900.;
                        drive.bicarbonate_mmol_h = 6.;
                    }
                    if t == 13 * H {
                        drive.bicarbonate_mmol_h = 0.;
                    }
                    let c = step(&mut state, drive, dt);
                    budget.book(c);
                    if state.elapsed_us().is_multiple_of(H) {
                        let hr = state.elapsed_us() / H;
                        let m = metrics(c.snapshot);
                        records.push(m);
                        if [13, 18, 24, 36].contains(&hr) && dt == H {
                            println!(
                                "RESCUE {subject:?} {} {} {} {} {}",
                                hr - 12,
                                m[0],
                                m[1],
                                m[2],
                                m[3]
                            );
                        }
                    }
                }
                let err = budget.check(
                    CompartmentState::reference(subject),
                    state.snapshot(0).unwrap().stocks,
                );
                println!("LONG {subject:?} {dt} {err:e}");
                for i in [12, 17, 23, 35] {
                    assert!(records[i][0] < records[11][0] && records[i][1] < records[11][1]);
                    assert!(records[i][2] > records[11][2] && records[i][3] < records[11][3]);
                }
                courses.push(records);
            }
            let error = |idx: usize| {
                courses[idx]
                    .iter()
                    .flatten()
                    .zip(courses[2].iter().flatten())
                    .map(|(a, b)| (a - b).abs() / b.abs().max(1e-9))
                    .fold(0., f64::max)
            };
            println!("INNER {subject:?} {} {}", error(0), error(1));
            assert!(error(1) < error(0) && error(0) < 0.001);
        }
    }
    #[test]
    fn basal_flux_disposal_ceiling_and_rescue() {
        for sex in SEXES {
            let mut state = ConservationBusState::reference(sex);
            let mut fasting_state = state;
            let fast = step(&mut fasting_state, fasting(), 52 * H);
            assert!((1.6..=2.1).contains(&fast.snapshot.derived.ketone_mmol_l));
            let mut initial = state.snapshot(0).unwrap().stocks;
            let before = acid_base(&initial).0;
            initial.ketone_ecf_mmol += initial.ecf_l() * 10.;
            near(before - acid_base(&initial).0, 10.);
            let drive = dka(0.90);
            let prior = step(&mut state, drive, 12 * H);
            let mut control = state;
            let untreated = step(&mut control, drive, 12 * H);
            let y = metrics(untreated.snapshot);
            assert!(
                (10.0..=14.).contains(&y[7]) && (7.12..=7.24).contains(&y[2]),
                "{y:?}"
            );
            let insulin = MetabolicDrive {
                insulin_infusion_pmol_h: 900.,
                ..drive
            };
            let mut ketone = prior.snapshot.derived.ketone_mmol_l;
            let quarters = (1..=80)
                .find(|_| {
                    let next = step(&mut state, insulin, H / 4)
                        .snapshot
                        .derived
                        .ketone_mmol_l;
                    assert!(ketone - next <= VMAX / 4.);
                    ketone = next;
                    next < 1.
                })
                .unwrap();
            println!(
                "KINETICS {sex:?} fasting {} hco3 {} pH {} rescue hours {}",
                fast.snapshot.derived.ketone_mmol_l,
                y[7],
                y[2],
                quarters as f64 / 4.
            );
            assert!((36..=56).contains(&quarters));
        }
    }
    #[test]
    fn bad_drives_are_atomic() {
        for d in [
            dka(f64::NAN),
            dka(f64::INFINITY),
            dka(-0.01),
            MetabolicDrive {
                glucose_intake_mmol_h: 1e-9,
                ..fasting()
            },
            dka(1.01),
            MetabolicDrive {
                exercise: 1.5,
                ..Default::default()
            },
            MetabolicDrive {
                insulin_infusion_pmol_h: -1.,
                ..Default::default()
            },
            MetabolicDrive {
                bicarbonate_mmol_h: -1.,
                ..Default::default()
            },
            MetabolicDrive {
                glucose_intake_mmol_h: -1.,
                ..Default::default()
            },
        ] {
            let m = Module::new(d);
            let engine = ConservationStepEngine::new(&[&m]).unwrap();
            let mut state = ConservationBusState::reference(Subject::MaleRef);
            let saved = state;
            assert!(engine.step(&mut state, H).is_err());
            assert_eq!(saved, state);
        }
        assert!(serde_json::from_str::<MetabolicDrive>(r#"{"arterial_ph":7.0}"#).is_err());
    }
}

/// Gross reactions from the same metabolic quadrature, before boundary
/// cancellation. These are amounts, not independent rates or stores.
#[derive(Default)]
pub(crate) struct Fuel {
    nefa: f64,
    oxidizable_nefa: f64,
    oral_disposal: f64,
    precursor: f64,
    uptake: f64,
}

/// Daily calorimetry, carried on the existing nutrient ledger. The
/// thermogenic response is a rate, the other values are interval integrals.
#[derive(Debug, Clone, Copy, PartialEq, Default, serde::Serialize)]
pub(crate) struct Calorimetry {
    pub adaptation_kcal_day: f64,
    pub adjustment_kcal: f64,
    pub urinary_glucose_kcal: f64,
    pub dnl_kg: f64,
    pub returned_tg_kg: f64,
}

impl Calorimetry {
    pub(crate) fn encode(self) -> [String; 5] {
        [self.adaptation_kcal_day, self.adjustment_kcal, self.dnl_kg, self.returned_tg_kg, self.urinary_glucose_kcal]
            .map(|v| v.to_string())
    }

    pub(crate) fn decode(raw: [String; 5]) -> Result<Self, String> {
        let [a, b, c, d, urine] = raw.map(|v| v.parse::<f64>().unwrap_or(f64::NAN));
        if ![a,b,c,d,urine].iter().all(|x| x.is_finite()) || c < 0. || d < 0. || urine < 0. {
            return Err("invalid calorimetry history".into());
        }
        Ok(Self { adaptation_kcal_day:a, adjustment_kcal:b, dnl_kg:c, returned_tg_kg:d, urinary_glucose_kcal:urine })
    }

    // Leibel et al. (PMID 7632212): maintained 10% loss/gain changed
    // TOTAL expenditure by -6/+9 kcal/kg FFM/day in never-obese adults.
    // Illustrative interpolation on slow tissue only (exclude fluid and
    // glycogen oscillations). Avoid adding a second resting/thyroid cost.
    // Above the studied range extrapolate only the mechanical and tissue
    // costs. Hall et al. (Lancet 2011 supplement): 14 d adaptation and
    // 10% thermic effect on intake relative to the new maintenance level.
    fn expenditure(&mut self, s: &CompartmentSnapshot, reference: f64, absorbed: f64) -> f64 {
        let base = crate::conservation_bus::CompartmentState::reference(s.subject).stores(s.subject);
        let days = s.dt_h / 24.;
        let fat = s.stocks.adipose_tg_delta_kg;
        let protein = s.stocks.muscle_protein_delta_kg;
        let delta = fat + protein;
        let fraction = delta / (0.1 * base.mass);
        let slope = if delta < 0. { 6. } else { 9. };
        let maintained = slope * (base.mass - base.fat) * fraction.clamp(-1., 1.);
        let beyond = 1. - 1. / fraction.abs().max(1.);
        let tissue = 4.5 * fat + 22. * protein + (30.16 - 24.) * delta;
        let target = maintained + beyond * tissue;
        let step = (target - self.adaptation_kcal_day) * -(-days / 14.).exp_m1();
        let adapted = target * days - step * 14.;
        self.adaptation_kcal_day += step;
        // Extra activity relative to the reference schedule costs more
        // (less) with a larger (smaller) moving mass.
        let work = (reference / base.mass - 30.16 * days) * delta;
        let correction = work + adapted + 0.10 * (absorbed - days * 30.16 * base.mass - adapted);
        self.adjustment_kcal += correction;
        reference + correction
    }
}

pub(crate) struct MealEnergy {
    pub reference_kcal: f64,
    pub carbohydrate_kcal: f64,
    pub medium_chain_kg: f64,
    pub urinary_glucose_kcal: f64,
}

pub(crate) struct Substrates {
    pub diet_n: f64,
    pub protein_kg: f64,
    pub deaminated_n: f64,
    pub mobilized: f64,
    pub dietary_fat: f64,
    pub unsupported_nefa: f64,
    pub unavailable_c6: f64,
    fasting_c6_demand: f64,
}

impl Substrates {
    /// Replace open-boundary fat demand after the initial fed window. Apply only
    /// after first-pass storage is available. Renal glucose exits separately
    /// and is never credited as fuel. Plasma CM is not available until LPL.
    pub(crate) fn partition(&mut self, s: &CompartmentSnapshot, dx: &Transfers,
        input: MealEnergy, first_pass: f64) -> Result<(Calorimetry, f64), String> {
        use crate::conservation_bus::{KG_PER_NEFA, PROTEIN_N};
        let mut history = s.calorimetry.unwrap_or_default();
        let lipid = self.dietary_fat / 0.75 + input.medium_chain_kg;
        let absorbed = input.carbohydrate_kcal + lipid * 9000.
            + (self.diet_n + first_pass) * (4000. / PROTEIN_N);
        history.urinary_glucose_kcal += input.urinary_glucose_kcal;
        let spent = history.expenditure(s, input.reference_kcal, absorbed);
        let stored = (dx.d_glucose_mmol + dx.d_glucose_tissue_mmol + dx.d_liver_glycogen_mmol
            + dx.d_muscle_glycogen_mmol) * MG_PER_MMOL * 0.004;
        // 4 kcal/g for protein oxidised, including first pass. Protein/AA
        // retained in tissue has already been excluded by the nitrogen solve.
        let aa = (self.deaminated_n + first_pass) * (4000. / PROTEIN_N);
        let gross = (spent - (input.carbohydrate_kcal - stored) - aa) / 9000.;
        // During overnight fasting, glycerol from actual lipolysis funds
        // part of GNG. Solve both legs together: an unavailable C6 reduces
        // storage demand, which in turn reduces lipolysis and glycerol.
        let c6_kg = MG_PER_MMOL * 0.004 / 9000.;
        let draw = (gross - (lipid - self.dietary_fat)).max(0.);
        let missing = self.fasting_c6_demand - draw / (6. * KG_PER_NEFA);
        self.unavailable_c6 = (missing.max(0.) / (1. - c6_kg / (6. * KG_PER_NEFA)))
            .min(self.fasting_c6_demand);
        let need = gross - c6_kg * self.unavailable_c6;
        let net = lipid - need;
        let opening = s.stocks.stores(s.subject).fat;
        if !net.is_finite() || spent < 0. || opening + net < 0.5 {
            return Err("mixed diet exceeds represented endogenous energy reserve".into());
        }
        // Spare adipose oxidation first. Unoxidised peripheral/remnant TG
        // returns to storage, then excess non-lipid energy enters net DNL.
        // Synthesis costs are pooled in TEF, not billed again. Track the
        // conversion separately, never as extra dietary TG.
        let returned = (net - self.dietary_fat).max(0.).min(lipid - self.dietary_fat);
        let dnl = (-need).max(0.);
        history.returned_tg_kg += returned;
        history.dnl_kg += dnl;
        self.dietary_fat += returned;
        self.mobilized = ((self.dietary_fat - net) / KG_PER_NEFA).max(0.);
        self.unsupported_nefa = 0.;
        Ok((history, dnl))
    }
}

pub(crate) fn substrates(
    s: &CompartmentSnapshot, fuel: Fuel, diet: crate::conservation_bus::FiniteEnergyOptions,
    fasting: bool, sepsis: f64, deam_rate: f64,
    meal: Option<crate::gi_transit::nutrients::Export>,
) -> Substrates {
    use crate::conservation_bus::{FED_N_H, KG_PER_NEFA, PROTEIN_N};
    let x = &s.stocks;
    let r = CompartmentState::reference(s.subject);
    let a = x.stores(s.subject);
    let base = r.stores(s.subject);
    let h = s.dt_h;
    let i = x.insulin_plasma_pmol / (I0 * x.plasma_volume_l);
    let ket = |b: f64| 0.32 + 0.68 / (1. + (b / 2.2).powf(1.6));
    let ref_n = if s.subject == Subject::MaleRef { 38.1 } else { 30.9 };
    let available_n = (a.protein - 1.5) * PROTEIN_N;
    let hazard = ref_n * ket(B0) / ((base.protein - 1.5) * PROTEIN_N);
    let enzyme = ket(s.derived.ketone_mmol_l) / ket(B0)
        * (1. + 0.5 * sepsis) / (1. + 0.8 * (i - 1.).max(0.));
    let release = available_n * -(-h * hazard * enzyme).exp_m1();
    let ref_release = (base.protein - 1.5) * PROTEIN_N * -(-h * hazard).exp_m1();
    let diet_n = if let Some(x) = meal { x.portal_aa_n_mmol } else if fasting { 0. } else {
        h * diet.diet_protein_g_day.map_or(FED_N_H, |g| g * PROTEIN_N / 24_000.)
    };
    // Freeze the Michaelis denominator, integrate BOTH first-order sinks
    // together with continuous appearance. In particular the two sinks
    // cannot each spend the full AA donor on a long step.
    let mut syn = ref_release / (3.2 * r.ecf_l())
        * ((3.2 + 2.5) * r.ecf_l() / (a.aa + 2.5 * x.ecf_l()))
        * ((0.45 + 0.55 * i / (1. + i)) / 0.725)
        / if fasting { 1.6 } else { 1. };
    let mut deam = h * deam_rate;
    if !fasting && meal.is_some() && diet_n > 0. {
        // Redirect a progressively larger share of fed AA from synthesis
        // toward oxidation as the labile protein reserve fills. One day's
        // reference turnover is the assumed size of that reserve. No
        // projection of tissue mass, and both sinks draw on the same AA.
        let load = diet_n / (diet_n + h * ref_n);
        // Express the fullness signal in units of synthesis demand, so
        // saturation can affect the entire recruited response, not just
        // a fixed percentage of it. Vanishes with portal delivery.
        // During sustained restriction the fed anabolic set point follows
        // the Forbes lean/fat slope (Hall et al. 2011, web appendix, eq.3).
        // Only the dry protein fraction (~1/5, assumed) is represented here.
        // Never create wet lean tissue or subtract a prescribed protein loss.
        let lean_shift = if s.calorimetry.is_some() {
            0.2 * 10.4 * (a.fat / base.fat).min(1.).ln()
        } else { 0. };
        let filled = (x.muscle_protein_delta_kg - lean_shift) * PROTEIN_N / (24. * ref_n)
            * (diet_n / (h * ref_n));
        syn *= 1. - filled / (1. + filled.abs());
        let excess = (a.aa / (3.2 * x.ecf_l()) - 1.).max(0.);
        deam *= 1. + load * excess / (1. + excess);
    }
    let kh = syn + deam;
    let input = diet_n + release;
    let da = if kh > 0. { (input - kh * a.aa) * (-(-kh).exp_m1() / kh) } else { input };
    let deaminated_n = if kh > 0. { (input - da) * (deam / kh) } else { 0. };
    let protein_kg = (diet_n - da - deaminated_n) / PROTEIN_N;

    // Balanced feeding replaces basal lipid turnover. Net surplus is
    // specified as energy delivered to storage, not gross food calories.
    let dietary_fat = if let Some(x) = meal { x.lpl_adipose_tg_cleared_kg } else if fasting { 0. } else {
        h * (1.5 * r.ecf_l() * KG_PER_NEFA + diet.surplus_kcal_day / (24. * 9000.))
    };
    let donor = (a.fat - 0.5) / KG_PER_NEFA;
    let replacement = dietary_fat / KG_PER_NEFA;
    // Local substrate-only fallback through the first fed window. The
    // meal energy partition supersedes this estimate on the activation
    // cell and every subsequent interval (including overnight fasting).
    // The GI owner sends 3/4 of LPL clearance to adipose, the other
    // quarter directly to peripheral tissue. Only the former is stored.
    // During feeding, peripheral lipid and concurrently disposed oral
    // glucose can substitute for adipose oxidation. Model an increasing
    // preference for sparing as the labile fat reserve is drawn down,
    // on a scale of one day of basal turnover. This is substrate selection,
    // not an additional TG import or a second glucose disposal.
    let mut demand = fuel.nefa;
    if s.calorimetry.is_none() && !fasting && meal.is_some() {
        let peripheral = replacement / 3.;
        let carbohydrate = fuel.oral_disposal * MG_PER_MMOL * 4e-6 / (9. * KG_PER_NEFA);
        let deficit = (-x.adipose_tg_delta_kg / KG_PER_NEFA).max(0.);
        let preference = deficit / (deficit + 24. * 1.5 * r.ecf_l());
        // Bound the carbohydrate contribution by contemporaneous LPL
        // deposition. A glucose-only bolus carries no such lipid flux.
        let spare = (peripheral + carbohydrate.min(replacement)) * preference;
        demand -= spare.min(fuel.oxidizable_nefa).min(demand);
    }
    let draw = (demand - replacement).max(0.);
    let net = if donor > 0. { donor * -(-draw / donor).exp_m1() } else { 0. };
    let mobilized = demand.min(replacement) + net;
    // The untracked part of gross appearance can recycle contemporaneous
    // uptake, but in starvation it cannot supply new systemic carbon.
    let remaining = (fuel.precursor - mobilized / 6.).max(0.);
    let aa_gng = (0.27 * deaminated_n).min(remaining);
    let unavailable_c6 = if fasting { (remaining - aa_gng - fuel.uptake).max(0.) } else { 0. };
    Substrates {
        diet_n, protein_kg, deaminated_n, mobilized, dietary_fat,
        unsupported_nefa: (draw - net).max(0.), unavailable_c6,
        fasting_c6_demand: if fasting {
            (fuel.precursor - 0.27 * deaminated_n - fuel.uptake).max(0.)
        } else { 0. },
    }
}
