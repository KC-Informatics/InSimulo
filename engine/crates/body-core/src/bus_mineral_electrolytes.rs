//! Reduced adult mineral kinetics. No stock, boundary or clock is committed here.
//! PO4/Mg are exchangeable inventories, not free intracellular ion activities.
//! Directional context: PMID 33597187 (phosphate during DKA treatment),
//! 32115791 (refeeding), 17804670 (intracellular Mg and ROMK). Gains and
//! time constants are illustrative, not individual dosing predictions.
use crate::conservation_bus::{CompartmentSnapshot, CompartmentState, Subject};
use serde::{Deserialize, Serialize};

pub const PO4_0: f64 = 1.10;
pub const MG0: f64 = 0.85;
pub const CA0: f64 = 2.35;
pub const ICA0: f64 = 1.22;
pub const PTH0: f64 = 36.;
pub const CALCITRIOL0: f64 = 42.;
pub const FGF0: f64 = 45.;
// Actual reference is 24 mM bicarbonate at PaCO2 40 and 43 g/L albumin.
const PH0: f64 = 7.401029995663981;
const ALB0: f64 = 4.3;
fn gain(dt_h: f64, tau: f64) -> f64 {
    -(-dt_h / tau).exp_m1()
}

pub fn romk_unblock(mg: f64) -> f64 {
    1. + 1.8 * ((MG0 - mg).max(0.) / 0.45).powf(1.3)
}
pub fn pi_avail(po4: f64, icf: f64) -> f64 {
    (0.55 * po4 / PO4_0 + 0.45 * icf / 20.).clamp(0.20, 1.)
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct MineralSample {
    pub serum_po4_mmol_l: f64,
    pub intracellular_po4_mmol_l: f64,
    pub magnesium_mmol_l: f64,
    pub intracellular_mg_mmol_l: f64,
    pub serum_ca_mmol_l: f64,
    pub albumin_corrected_ca_mmol_l: f64,
    pub ionized_ca_mmol_l: f64,
    pub pth_pg_ml: f64,
    pub calcitriol_pg_ml: f64,
    /// Relative drive in model RU/mL. Never convert iron's intact/fragment pmol assay.
    pub fgf23_ru_ml: f64,
    pub pi_avail: f64,
    #[serde(skip)]
    pub(crate) legacy_probe: bool,
}
impl MineralSample {
    pub(crate) fn omit(&self) -> bool {
        self.legacy_probe
    }
    pub(crate) fn derive(
        r: &CompartmentState,
        s: &CompartmentState,
        albumin: f64,
        ph: f64,
    ) -> Result<Self, String> {
        let e = s.ecf_l();
        let i = s.intracellular_volume_l;
        let po4 = (PO4_0 * r.ecf_l() + s.po4_ecf_delta_mmol) / e;
        let pic = (20. * r.intracellular_volume_l + s.po4_icf_delta_mmol) / i;
        let mg = (MG0 * r.ecf_l() + s.mg_ecf_delta_mmol) / e;
        let mic = (10. * r.intracellular_volume_l + s.mg_icf_delta_mmol) / i;
        let ca = (CA0 * r.ecf_l() + s.ca_ecf_delta_mmol) / e;
        if [po4, pic, mg, mic, ca]
            .iter()
            .any(|&v| !v.is_finite() || v <= 0.)
        {
            return Err("depleted or invalid mineral inventory".into());
        }
        let corr = ca + 0.2 * (ALB0 - albumin);
        // Binding is a diagnostic partition. It never creates or deletes Ca.
        let ica = (ICA0 * (corr / CA0) * (1. + 0.45 * (PH0 - ph))
            / (1. + 0.06 * (po4 - PO4_0).max(0.)))
        .clamp(0., ca);
        Ok(Self {
            serum_po4_mmol_l: po4,
            intracellular_po4_mmol_l: pic,
            magnesium_mmol_l: mg,
            intracellular_mg_mmol_l: mic,
            serum_ca_mmol_l: ca,
            albumin_corrected_ca_mmol_l: corr,
            ionized_ca_mmol_l: ica,
            pth_pg_ml: PTH0,
            calcitriol_pg_ml: CALCITRIOL0,
            fgf23_ru_ml: FGF0,
            pi_avail: pi_avail(po4, pic),
            legacy_probe: false,
        })
    }
}

// Increment coordinates 0..3 hormones, 3..6 urinary amounts, 6..9 absorbed
// amounts, 9 net bone Ca. Gross amounts are observations, never new stocks.
pub(crate) type Increment = [f64; 10];
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct Memory {
    pub x: Increment,
    pub carry: Increment,
}
impl Memory {
    pub fn apply(mut self, inc: Increment) -> Self {
        for (j, v) in inc.into_iter().enumerate() {
            (self.x[j], self.carry[j]) =
                crate::conservation_bus::credited(self.x[j], v, self.carry[j]);
        }
        self
    }
    pub fn difference(self, prev: Self) -> Increment {
        std::array::from_fn(|j| (self.x[j] - prev.x[j]) + (self.carry[j] - prev.carry[j]))
    }
    pub fn project(self, m: &mut MineralSample) {
        m.pth_pg_ml = PTH0 + self.x[0];
        m.calcitriol_pg_ml = CALCITRIOL0 + self.x[1];
        m.fgf23_ru_ml = FGF0 + self.x[2];
    }
    pub fn valid(&self) -> bool {
        self.x.iter().chain(&self.carry).all(|v| v.is_finite())
            && (0.0..=951.).contains(&(PTH0 + self.x[0]))
            && (0.0..=200.).contains(&(CALCITRIOL0 + self.x[1]))
            && FGF0 + self.x[2] > 0.
            && self.x[3..9].iter().all(|&v| v >= 0.)
    }
}
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct MineralSaved {
    schema_version: u8,
    // Exact IEEE-754 payload encoded as hex strings (lossless via JS).
    values: [String; 10],
    carry: [String; 10],
    sha256: String,
}
impl MineralSaved {
    pub fn encode(
        mem: Memory,
        subject: Subject,
        time: u64,
        s: &CompartmentState,
        c: &CompartmentState,
    ) -> Option<Self> {
        let fields = |a: &CompartmentState| {
            [
                a.po4_ecf_delta_mmol,
                a.po4_icf_delta_mmol,
                a.mg_ecf_delta_mmol,
                a.mg_icf_delta_mmol,
                a.ca_ecf_delta_mmol,
            ]
        };
        let stock = fields(s);
        let carry = fields(c);
        if mem == Memory::default() && stock == [0.; 5] && carry == [0.; 5] {
            return None;
        }
        let mut hash = crate::sha256::Sha256::new();
        hash.update(b"kc.mineral.v1");
        hash.update(&[u8::from(subject == Subject::MaleRef)]);
        hash.update(&time.to_le_bytes());
        for v in stock.into_iter().chain(carry).chain(mem.x).chain(mem.carry) {
            hash.update(&v.to_le_bytes());
        }
        let enc = |v: f64| format!("{:016x}", v.to_bits());
        Some(Self {
            schema_version: 1,
            values: mem.x.map(enc),
            carry: mem.carry.map(enc),
            sha256: hash.finish().iter().map(|v| format!("{v:02x}")).collect(),
        })
    }
    pub fn decode(
        saved: Option<Self>,
        subject: Subject,
        time: u64,
        s: &CompartmentState,
        c: &CompartmentState,
    ) -> Result<Memory, String> {
        let mut mem = Memory::default();
        if let Some(raw) = &saved {
            let dec = |v: &str| {
                u64::from_str_radix(v, 16)
                    .map(f64::from_bits)
                    .map_err(|_| "invalid mineral number")
            };
            for j in 0..10 {
                mem.x[j] = dec(&raw.values[j])?;
                mem.carry[j] = dec(&raw.carry[j])?;
            }
            if raw.schema_version != 1 || !mem.valid() {
                return Err("invalid mineral history".into());
            }
        }
        let exact = Self::encode(mem, subject, time, s, c);
        if exact.as_ref().map(|v| &v.sha256) != saved.as_ref().map(|v| &v.sha256) {
            return Err("mineral checkpoint mismatch".into());
        }
        Ok(mem)
    }
}

/// Defaults model neutral absorption. Explicit supplies are absorbed mmol/day,
/// not ingested doses. Zero supply, fasting and absent controls are distinct.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Supply {
    pub po4_mmol_day: Option<f64>,
    pub mg_mmol_day: Option<f64>,
    pub ca_mmol_day: Option<f64>,
}
impl Supply {
    pub(crate) fn empty(&self) -> bool {
        *self == Self::default()
    }
    pub(crate) fn validate(self) -> Result<(), String> {
        if [self.po4_mmol_day, self.mg_mmol_day, self.ca_mmol_day]
            .into_iter()
            .flatten()
            .any(|x| !(0.0..=200.).contains(&x))
        {
            return Err("invalid absorbed mineral supply".into());
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Default, Debug, PartialEq, Serialize)]
pub(crate) struct Signals {
    pub fasting: bool,
    pub phpt: f64,
    pub d_deficit: f64,
    pub kl_loss: f64,
    pub tubular_loss: f64,
    pub fgf_excess: f64,
    pub casr: f64,
    pub null_1alpha: bool,
}
impl Signals {
    pub fn empty(&self) -> bool {
        *self == Self::default()
    }
}

fn renal_deficit(gfr: f64) -> f64 {
    ((65. - gfr) / 55.).clamp(0., 1.)
}

fn secondary_drive(ckd: f64) -> f64 {
    2.2 * ckd.powf(1.25)
}

fn mineral_demand(m: MineralSample) -> f64 {
    let p = (m.serum_po4_mmol_l - PO4_0).max(0.);
    let deficiency = (1. - m.calcitriol_pg_ml / CALCITRIOL0).max(0.);
    1.8 * p + 1.4 * deficiency
}

// Estimate tonic exposure at the CaSR set point. Use only that secondary
// drive for the refractory/available site ratio. Using instantaneous PTH
// itself here cancelled the acute calcemic response at low filtration.
// The reduced sensitivity is a hypothesis, not a measured affinity
// (see PMID 20382692 for direction and turnover dependence).
fn skeletal_pth(relative: f64, gfr: f64, demand: f64) -> f64 {
    let resistance = secondary_drive(renal_deficit(gfr));
    let tonic = (1. + resistance) * (1. + demand);
    relative / (1. + resistance * tonic)
}

fn fgf_signal(m: MineralSample, d: Signals) -> f64 {
    let excess = (m.fgf23_ru_ml / FGF0 - 1.).max(0.);
    (1. - d.kl_loss) * if d.fgf_excess > 0. {
        d.fgf_excess
    } else {
        excess / (1. + excess)
    }
}

fn axis(m: MineralSample, gfr: f64, d: Signals, h: f64) -> [f64; 3] {
    let ckd = renal_deficit(gfr);
    let p = (m.serum_po4_mmol_l - PO4_0).max(0.);
    let mg_block = 1. - 0.55 * ((0.55 - m.magnesium_mmol_l) / 0.35).clamp(0., 1.);
    let ca = m.ionized_ca_mmol_l / (ICA0 * (1. + 0.30 * d.casr / CA0));
    let rate = |x: f64| 0.16 + 7.4 / (1. + (18. * (x - 0.90)).exp());
    let casr = rate(ca) / rate(1.);
    // High ionized Ca suppresses the regulated component, including
    // phosphate and vitamin D drive. Primary secretion remains autonomous.
    let pth = (PTH0
        * mg_block
        * (casr + casr.min(1.) * mineral_demand(m) + 4.5 * d.phpt)
        * (1. + secondary_drive(ckd)))
    .clamp(4., 950.);
    let fgf = FGF0
        * (1.
            + 2.8 * p
            + 6. * ckd.powf(1.5)
            + 0.35 * (m.calcitriol_pg_ml / CALCITRIOL0 - 1.).max(0.));
    let signal = fgf_signal(m, d);
    let alpha = if d.null_1alpha {
        0.
    } else {
        ((1. - 0.72 * ckd.powf(1.15)) * (1. - 0.50 * signal)).clamp(0.18, 1.)
    };
    // Basal conversion remains alpha-limited. Recruitment above baseline
    // additionally requires remaining inducible renal reserve.
    let response = (1. + 0.25 * (m.pth_pg_ml / PTH0 - 1.)).clamp(0.4, 1.8);
    let calc = CALCITRIOL0
        * alpha
        * (1. - 0.8 * d.d_deficit).powf(0.85)
        * (response - ckd * (response - 1.).max(0.));
    [
        (pth - m.pth_pg_ml) * gain(h, 0.25),
        (calc - m.calcitriol_pg_ml) * gain(h, 18.),
        (fgf - m.fgf23_ru_ml) * gain(h, 24.),
    ]
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct RenalFlux {
    pub urine: [f64; 3],
    pub diet: [f64; 3],
    pub bone_ca: f64,
    pub hormones: [f64; 3],
    pub tmp_gfr: f64,
}
pub(crate) fn renal(
    s: &CompartmentSnapshot,
    law: &crate::bus_cardiorenal_pk::RenalLawOutput,
    d: &crate::bus_cardiorenal_pk::CardiorenalDrive,
) -> RenalFlux {
    renal_with_meal(s, law, d, None)
}

pub(crate) fn renal_with_meal(
    s: &CompartmentSnapshot,
    law: &crate::bus_cardiorenal_pk::RenalLawOutput,
    d: &crate::bus_cardiorenal_pk::CardiorenalDrive,
    meal_minerals: Option<[f64; 3]>,
) -> RenalFlux {
    let m = s.derived.minerals;
    let [p, g, c] = [m.serum_po4_mmol_l, m.magnesium_mmol_l, m.serum_ca_mmol_l];
    let a = m.ionized_ca_mmol_l / ICA0;
    let pth = m.pth_pg_ml / PTH0 - 1.;
    let vitamin = m.calcitriol_pg_ml / CALCITRIOL0;
    let factors = d.mineral_signals;
    // The proximal tubule and 1-alpha hydroxylase see the same occupied
    // FGF23/Klotho signal, including saturation and loss of competence.
    let signal = fgf_signal(m, factors);
    // Both excess hormone signals drive internalization of the same finite
    // proximal phosphate transporters. Use fractional activation for PTH
    // too, preserving its reference slope. Distal Ca handling is separate.
    let excess_pth = pth.max(0.);
    let proximal_pth = excess_pth / (1. + excess_pth);
    let intact = law.tubular_integrity * (1. - factors.tubular_loss);
    let regulated = 0.985 * intact / (1. + 0.35 * proximal_pth + 0.30 * signal);
    // Phosphate restriction recruits proximal NaPi transport (PMID 9016853).
    // Estimate the unmet fraction from exchangeable amounts, so dilution or
    // an insulin-driven shift between ICF and ECF alone cannot recruit it.
    // Interpolate across the remaining intact capacity, bounded by the
    // reference filtered load less obligatory loss. No new phosphate source.
    let r = CompartmentState::reference(s.subject);
    let pool = PO4_0 * r.ecf_l() + 20. * r.intracellular_volume_l;
    let deficit = (-(s.stocks.po4_ecf_delta_mmol + s.stocks.po4_icf_delta_mmol) / pool)
        .clamp(0., 1.);
    let tmp_gfr = regulated + deficit * (PO4_0 * (1. - 0.015) * intact - regulated);
    // Normalize the glycosuric load in mmol/day (100 mmol/d scale).
    let osm = (law.urine_glucose_mmol_min * 1440. / 100.).clamp(0., 1.5);
    let acid = (PH0 - s.derived.arterial_ph).max(0.);
    let fe_mg = (0.045
        * (g / MG0).powf(2.2)
        * (1. + 2.5 * d.furosemide + 0.8 * osm + 0.6 * (a - 1.).max(0.)))
    .clamp(0.005, 0.45);
    let fe_ca = (0.018 * a.powf(2.5) * (1. + 1.8 * d.furosemide + 1.5 * acid)
        / (1. + 0.55 * pth.max(0.)))
    .clamp(0.002, 0.25);
    let ex = [
        ((p - tmp_gfr).max(0.015 * p) * (1. + 0.8 * osm)).min(p),
        0.70 * g * fe_mg,
        0.58 * c * fe_ca,
    ];
    let supply = d.mineral_supply;
    let diet = [
        (PO4_0 - 0.985) * vitamin,
        0.70 * MG0 * 0.045,
        0.58 * CA0 * 0.018 * vitamin,
    ];
    let minutes = s.dt_h * 60.;
    let mut urine = [0.; 3];
    let mut absorbed = [0.; 3];
    for (j, conc) in [p, g, c].into_iter().enumerate() {
        let stock = conc * s.stocks.ecf_l();
        let rate = ex[j] * law.gfr_ml_min / 1000.;
        let input = if let Some(receipt) = meal_minerals {
            if minutes > 0. { receipt[j] / minutes } else { 0. }
        } else { [supply.po4_mmol_day, supply.mg_mmol_day, supply.ca_mmol_day][j]
            .map_or(if factors.fasting { 0. } else { diet[j] * 0.105 }, |v| {
                v / 1440.
            })
        };
        // Freeze local clearance for this interval; integrate the affine
        // import exactly so equal basal input and output cancel at any dt.
        let z = minutes * rate / stock;
        let net = (input - rate) * minutes * if z == 0. { 1. } else { -(-z).exp_m1() / z };
        absorbed[j] = input * minutes;
        urine[j] = (absorbed[j] - net).max(0.);
    }
    let skeletal = skeletal_pth(m.pth_pg_ml / PTH0, law.gfr_ml_min, mineral_demand(m)) - 1.;
    let bone_ca = (0.008 * (skeletal + 0.5 * (vitamin - 1.) - 1.2 * (a - 1.)) * minutes)
        .max(-0.5 * (c * s.stocks.ecf_l() + absorbed[2] - urine[2]))
        .max(-0.5 * (p * s.stocks.ecf_l() + absorbed[0] - urine[0]) / 0.6);
    RenalFlux {
        urine,
        diet: absorbed,
        bone_ca,
        tmp_gfr,
        hormones: axis(m, law.gfr_ml_min, factors, s.dt_h),
    }
}

/// Positive amounts return to extracellular fluid. A depleted donor cannot
/// supply more ions than it has. Never bill a second external sink.
pub(crate) fn shift(s: &CompartmentSnapshot) -> [f64; 2] {
    let m = s.derived.minerals;
    let e = s.stocks.ecf_l();
    let v = s.stocks.intracellular_volume_l;
    let i = s.stocks.insulin_plasma_pmol / (25.49 * s.stocks.plasma_volume_l);
    let high = (i - 1.).max(0.);
    let gap = (1. - i).max(0.);
    let acid = (PH0 - s.derived.arterial_ph).max(0.);
    let alk = (s.derived.arterial_ph - PH0).max(0.);
    let dp = (1. - m.intracellular_po4_mmol_l / 20.).max(0.);
    let sink = 0.22 * high / (1.2 + high) * (1. + 3.2 * dp) + 0.14 * alk;
    let release = 0.55 * acid + 0.08 * gap * (1. - 2. * dp).max(0.);
    // The concentration gradient alone misses release from the catabolic
    // organic pool, and the extra demand to replenish that pool. Estimate
    // proteolysis from insulin disinhibition (0.25 kg/d turnover proxy)
    // until explicit muscle breakdown is available. Severe ketosis also
    // mobilizes intracellular Pi. No creation of P or Mg at either edge.
    let r = CompartmentState::reference(s.subject);
    let p_reserve = 1. + s.stocks.po4_icf_delta_mmol / (20. * r.intracellular_volume_l);
    let m_reserve = 1. + s.stocks.mg_icf_delta_mmol / (10. * r.intracellular_volume_l);
    // Rebuild missing intracellular mass. K loss and osmotic water loss
    // can concentrate residual Mg without restoring any of the reserve.
    let dm = (1. - m_reserve).max(0.);
    let proteolysis = 0.25 / 24. * gap;
    let ket = (s.derived.ketone_mmol_l - 1.).max(0.);
    let mobilized = gap * ket / (3. + ket) * 20. * v / 120.;
    // Refill scales with the missing amount, saturates at transporter
    // capacity and ceases at basal insulin. tau * flux / volume converts
    // each parallel transport leg to its contribution to the target.
    let demand = high / (0.2 + high);
    let refill = |d: f64| demand * d / (0.10 + d);
    let p_target =
        (PO4_0 * p_reserve - sink + release + 2. * (65. * proteolysis + mobilized) * p_reserve / e
            - 1.10 * refill(dp))
        .clamp(0.25, 2.8);
    let mg_target = (MG0 * m_reserve - 0.08 * high / (1.5 + high) * (1. + 2.5 * dm)
        + 0.12 * acid
        + 3. * 16. * proteolysis * m_reserve / e
        - 0.40 * refill(dm))
    .max(0.10);
    let transfer = |target: f64, current: f64, ic: f64, tau: f64| {
        (e * (target - current) * gain(s.dt_h, tau)).clamp(-0.85 * current * e, 0.50 * v * ic)
    };
    [
        transfer(p_target, m.serum_po4_mmol_l, m.intracellular_po4_mmol_l, 2.),
        transfer(mg_target, m.magnesium_mmol_l, m.intracellular_mg_mmol_l, 3.),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{json, Value};
    fn n(v: &Value) -> f64 {
        v.as_f64().expect("required number")
    }
    fn m(y: &Value, key: &str) -> f64 {
        n(&y["conservation_bus"]["snapshot"]["derived"]["minerals"][key])
    }
    fn p(y: &Value) -> f64 {
        m(y, "serum_po4_mmol_l")
    }
    fn k(y: &Value) -> f64 {
        n(&y["conservation_bus"]["snapshot"]["derived"]["serum_k_mmol_l"])
    }
    fn delta(y: &Value) -> f64 {
        n(&y["conservation_bus"]["snapshot"]["stocks"]["po4_icf_delta_mmol"])
    }
    fn save(y: &Value) -> &Value {
        &y["life_checkpoint"]
    }
    fn ledger(y: &Value) -> f64 {
        let bus = &y["conservation_bus"];
        let s = &bus["snapshot"]["stocks"];
        let course = &bus["mineral_course"];
        let mut err = n(&bus["audit"]["max_ion_balance_residual"]);
        for ion in ["po4", "mg", "ca"] {
            let net = s[format!("{ion}_ecf_delta_mmol")].as_f64().unwrap_or(0.)
                + s[format!("{ion}_icf_delta_mmol")].as_f64().unwrap_or(0.);
            let billed = n(&course["absorbed_mmol"][ion]) - n(&course["urine_mmol"][ion])
                + course["bone_net_mmol"][ion].as_f64().unwrap_or(0.);
            err = err.max((net - billed).abs());
        }
        err
    }
    #[test]
    fn p2_phosphate_reserve_needs_net_loss_and_intact_tubules() {
        use crate::{bus_cardiorenal_pk as kidney, conservation_bus::ConservationBusState};
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let state = ConservationBusState::reference(subject);
            let mut s = state.snapshot(60_000_000).unwrap();
            let d = kidney::CardiorenalDrive::default();
            let mut law = kidney::evaluate_renal_hemodynamics(&s, &d);
            let base = renal(&s, &law, &d);
            s.stocks.po4_icf_delta_mmol = -4.;
            s.stocks.po4_ecf_delta_mmol = 4.;
            assert_eq!(renal(&s, &law, &d).tmp_gfr, base.tmp_gfr);
            s.stocks.po4_ecf_delta_mmol = 0.;
            let low = renal(&s, &law, &d);
            assert!(low.tmp_gfr > base.tmp_gfr && low.urine[0] < base.urine[0]);
            assert_eq!(low.diet, base.diet);
            assert_eq!(low.bone_ca, base.bone_ca);
            law.tubular_integrity = 0.;
            assert_eq!(renal(&s, &law, &d).tmp_gfr, 0.);
        }
    }

    #[test]
    fn p2_reserve_gradient() {
        use crate::conservation_bus::{active::advance_observed, FluxExecutionOrder::Canonical};
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            for fraction in [1., 0.5, 0.32, 0.25, 0.15, 0.1] {
                let mut d = crate::molecular::bioenergetics::live_tests::drive(subject);
                d.capacity = fraction;
                let (out, _) = advance_observed(subject, 0, 90 * 86_400_000_000, Canonical,
                    d, None, None, false, None).unwrap();
                let m = out.snapshot.derived.minerals;
                println!("P2 {subject:?} reserve={fraction} gfr={} Ca={} iCa={} PO4={} PTH={} D={}",
                    out.snapshot.derived.gfr_ml_min, m.serum_ca_mmol_l, m.ionized_ca_mmol_l,
                    m.serum_po4_mmol_l, m.pth_pg_ml, m.calcitriol_pg_ml);
                assert!(m.serum_ca_mmol_l.is_finite() && m.serum_ca_mmol_l > 0.);
                assert!(out.audit.max_ion_balance_residual < 1e-12);
            }
        }
    }

    #[test]
    fn p2_resistance_preserves_healthy_response_and_monotonicity() {
        for relative in [0.25, 1., 2., 5., 10.] {
            assert_eq!(skeletal_pth(relative, 105., 0.), relative);
            assert_eq!(skeletal_pth(relative, 65., 0.), relative);
            let impaired = skeletal_pth(relative, 35., 0.);
            assert!(impaired < relative && impaired > skeletal_pth(relative, 15., 0.));
            assert!(impaired < skeletal_pth(relative * 2., 35., 0.));
        }
    }

    #[test]
    fn p2_low_gfr_retains_calcemic_response() {
        use crate::conservation_bus::ConservationBusState;
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let mut m = ConservationBusState::reference(subject).snapshot(0).unwrap().derived.minerals;
            m.calcitriol_pg_ml = 0.20 * CALCITRIOL0;
            let d = Signals::default();
            for gfr in [35., 20., 10.] {
                m.ionized_ca_mmol_l = ICA0;
                let basal = axis(m, gfr, d, 1.)[0];
                m.ionized_ca_mmol_l = ICA0 * 1.2;
                assert!(axis(m, gfr, d, 1.)[0] < basal);
                m.ionized_ca_mmol_l = ICA0 * 0.7;
                let stimulated = axis(m, gfr, d, 1.)[0];
                assert!(stimulated > basal);
                assert!(skeletal_pth(1. + stimulated / PTH0, gfr, mineral_demand(m)) > 1.);
            }
        }
    }

    #[test]
    fn p2_renal_reserve_and_protein_controls() {
        let eng = crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        let run = |q: Value| crate::living_body::step_json(&eng, &q.to_string()).unwrap();
        for (subject, kg) in [("female_ref", 60.), ("male_ref", 73.)] {
            let bun = [0.85_f64, 1.06, 1.63].map(|g| {
                let protein = (g * kg * 100.).round() / 100.;
                let y = run(json!({"subject":subject, "horizon_days":119,
                    "conservation_bus":{"maintenance_intake":"adaptive",
                        "finite_energy":{"diet_protein_g_day":protein}}}));
                n(&y["conservation_bus"]["nitrogen_balance"]["bun_mg_dl"])
            });
            println!("P2 {subject} protein BUN={bun:?}");
            assert!(bun[0] < bun[1] && bun[1] < bun[2]);
            for days in [365, 1825] {
                let mut q = json!({"subject":subject,"horizon_days":days,
                    "bone_mineral":{"active":true},"iron_heme":{"active":true}});
                if days == 1825 {
                    q["exposures"] = json!({"chronic_hypertension_mmhg":180,"chronic_hyperglycemia_mmol_l":14});
                }
                let y = run(q);
                let ca = m(&y, "serum_ca_mmol_l");
                println!("P2 {subject} day={days} Ca={ca} PTH={} PO4={} D={} Hb={}",
                    m(&y,"pth_pg_ml"),p(&y),m(&y,"calcitriol_pg_ml"),y["iron_heme"]["hb_g_dl"]);
                assert!((2.2..2.6).contains(&ca));
                assert!(n(&y["conservation_bus"]["audit"]["max_ion_balance_residual"]) < 1e-12);
            }
        }
    }

    fn check_course(subject: &str, ckd: bool) {
        let eng = crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        let mut q = json!({"subject":subject,"horizon_days":3650,
            "bone_mineral":{"active":true},"iron_heme":{"active":true}});
        if ckd {
            q["exposures"] = json!({"chronic_hypertension_mmhg":185,"chronic_hyperglycemia_mmol_l":16});
        }
        let y = crate::living_body::step_json(&eng, &q.to_string()).unwrap();
        let b = &y["conservation_bus"];
        let c = &b["mineral_course"];
        let net = n(&b["snapshot"]["stocks"]["ca_ecf_delta_mmol"]);
        let ca = m(&y, "serum_ca_mmol_l");
        let pth = m(&y, "pth_pg_ml");
        let error = ledger(&y);
        let tick = n(&b["audit"]["max_ion_balance_residual"]);
        println!("P2 {subject} ckd={ckd} gfr={} Ca={ca} iCa={} PO4={} PTH={pth} D={} Hb={} absorbed={} urine={} bone={} delta={net} err={error:e} tick={tick:e}",
            b["snapshot"]["derived"]["gfr_ml_min"],m(&y,"ionized_ca_mmol_l"),p(&y),
            m(&y,"calcitriol_pg_ml"),y["iron_heme"]["hb_g_dl"],c["absorbed_mmol"]["ca"],
            c["urine_mmol"]["ca"],c["bone_net_mmol"]["ca"]);
        assert!(tick < 1e-12);
        // Gross cumulative amounts are rounded separately after ten years.
        let scale = n(&c["absorbed_mmol"]["po4"]) + n(&c["urine_mmol"]["po4"]);
        assert!(error <= 4. * f64::EPSILON * scale);
        if ckd {
            assert!(ca < CA0 && pth > PTH0 && m(&y,"calcitriol_pg_ml") < CALCITRIOL0);
        } else {
            assert!((2.2..2.6).contains(&ca));
        }
    }

    #[test]
    fn p2_ckd_female() { check_course("female_ref", true); }
    #[test]
    fn p2_ckd_male() { check_course("male_ref", true); }
    #[test]
    fn p2_healthy_female() { check_course("female_ref", false); }
    #[test]
    fn p2_healthy_male() { check_course("male_ref", false); }

    #[test]
    fn stage124_refeeding() {
        let eng = crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            let call = |q: Value| crate::living_body::step_json(&eng, &q.to_string()).unwrap();
            let fast = call(json!({"subject":subject, "elapsed_seconds":604800,
                "conservation_bus":{"metabolism":{"fasting":true}}, "emit_checkpoint":true}));
            let meal = |cp: &Value| call(json!({"subject":subject, "elapsed_seconds":14400,
                "conservation_bus":{"metabolism":{"fasting":false}}, "checkpoint":cp,
                "gi_transit":{"meal_kcal":400,"digestible_carb_g":100,"meal_solid_fraction":0}}));
            let fed = meal(save(&fast));
            let control = meal(&Value::Null);
            let mg_drop = m(&fast, "magnesium_mmol_l") - m(&fed, "magnesium_mmol_l");
            let cell = m(&fast, "intracellular_po4_mmol_l");
            println!("MG124 {subject} fasting={} refeed={} drop={mg_drop} pi_icf={cell} residual={:e}",
                m(&fast, "magnesium_mmol_l"), m(&fed, "magnesium_mmol_l"), ledger(&fed));
            assert!((0.10..0.20).contains(&mg_drop));
            let atp = |v: &Value| n(&v["cellular_bioenergetics"]["atp_mm"]);
            println!("REFEED124 {subject} PO4={} pi={} ATP={} control={} err={:e}",
                p(&fed), m(&fed, "pi_avail"), atp(&fed), atp(&control), ledger(&fed));
            assert!(m(&fed, "pi_avail") < m(&control, "pi_avail"));
            assert!(atp(&fed) < atp(&control) && ledger(&fed) < 1e-12);
        }
    }

    #[test]
    fn phase3a_courses() {
        let eng = crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        )
        .unwrap();
        for subject in ["female_ref", "male_ref"] {
            let run = |label: &str, h: f64, cp: &Value, mut input: Value| {
                input["subject"] = json!(subject);
                input["checkpoint"] = cp.clone();
                input["elapsed_seconds"] = json!(h * 3600.);
                input["emit_checkpoint"] = json!(true);
                let y = crate::living_body::step_json(&eng, &input.to_string()).unwrap();
                let bus = &y["conservation_bus"];
                let x = &bus["snapshot"];
                let s = &x["stocks"];
                let v = &x["derived"]["minerals"];
                assert!(v.is_object(), "{label}");
                let err = ledger(&y);
                println!("P3A {subject} {label} h={h} PO4={:.9} Mg={:.9} Ca={:.9} iCa={:.9} PTH={:.8} D={:.8} FGF={:.8} Pi={:.7} dP={:.4} dM={:.4} K={:.5} pH={:.5} err={:e}",
                    p(&y),n(&v["magnesium_mmol_l"]),n(&v["serum_ca_mmol_l"]),n(&v["ionized_ca_mmol_l"]),
                    n(&v["pth_pg_ml"]),n(&v["calcitriol_pg_ml"]),n(&v["fgf23_ru_ml"]),n(&v["pi_avail"]),
                    delta(&y),n(&s["mg_icf_delta_mmol"]),k(&y),n(&x["derived"]["arterial_ph"]),err);
                assert_eq!(y["bone_mineral"]["mineral_owner"], "conservation_bus");
                assert!(err < 1e-12, "mineral inventory: {err}");
                y
            };
            let depleted = run(
                "loop",
                24. * 60.,
                &Value::Null,
                json!({"conservation_bus":{"cardiorenal":{"furosemide":0.9,"mineral_supply":{"mg_mmol_day":0}}}}),
            );
            let depleted_mg = m(&depleted, "magnesium_mmol_l");
            assert!(depleted_mg < 0.50 && romk_unblock(depleted_mg) > 2.1);
            for mg in [0., 16.] {
                let restored = run(
                    "restore",
                    168.,
                    save(&depleted),
                    json!({"conservation_bus":{"cardiorenal":{"mineral_supply":{"mg_mmol_day":mg}}}}),
                );
                let value = m(&restored, "magnesium_mmol_l");
                if mg == 0. {
                    assert!(value < 0.50);
                } else {
                    assert!((0.8..1.0).contains(&value) && romk_unblock(value) == 1.);
                }
            }
            let rest = json!({"conservation_bus":{"maintenance_intake":"adaptive"}});
            let healthy = run("rest", 336., &Value::Null, rest);
            for (name, baseline) in [
                ("serum_po4_mmol_l", PO4_0),
                ("magnesium_mmol_l", MG0),
                ("serum_ca_mmol_l", CA0),
                ("ionized_ca_mmol_l", ICA0),
                ("pth_pg_ml", PTH0),
                ("calcitriol_pg_ml", CALCITRIOL0),
                ("fgf23_ru_ml", FGF0),
                ("pi_avail", 1.),
            ] {
                assert!((m(&healthy, name) / baseline - 1.).abs() < 1e-6, "{name}");
            }
            let dka = json!({"systemic_clinical":{"t1d_insulin_deficiency":0.95}});
            let sick = run("dka", 24., &Value::Null, dka.clone());
            let cell0 = if subject == "female_ref" { 416. } else { 560. };
            assert!(
                (1.15..1.55).contains(&p(&sick)) && (0.1..0.2).contains(&(-delta(&sick) / cell0))
            );
            let mut rescue = dka.clone();
            rescue["conservation_bus"] = json!({"metabolism":{"insulin_infusion_pmol_h":4800}});
            for h in [6., 12.] {
                let y = run("insulin", h, save(&sick), rescue.clone());
                assert!((0.50..0.70).contains(&p(&y)) && p(&sick) - p(&y) > 0.45);
                assert!(k(&y) < k(&sick) && m(&y, "pi_avail") < 0.90 && delta(&y) > delta(&sick));
            }
            let untreated = run("untreated", 6., save(&sick), dka.clone());
            assert!(p(&untreated) > 1.10);
            let fast = run(
                "fast",
                168.,
                &Value::Null,
                json!({"conservation_bus":{"metabolism":{"fasting":true}}}),
            );
            let cell_conc = m(&fast, "intracellular_po4_mmol_l");
            assert!((0.12..0.22).contains(&(1. - cell_conc / 20.)));
            let meal = json!({"conservation_bus":{"metabolism":{"fasting":false}},"gi_transit":{"meal_kcal":400,"digestible_carb_g":100,"meal_solid_fraction":0}});
            let fed = run("refeed", 4., save(&fast), meal.clone());
            let neutral = run("meal", 4., &Value::Null, meal);
            assert!((0.45..0.70).contains(&p(&fed)) && m(&fed, "pi_avail") < 0.90);
            assert!((0.10..0.20)
                .contains(&(m(&fast, "magnesium_mmol_l") - m(&fed, "magnesium_mmol_l"))));
            assert!(p(&neutral) > 0.80 && delta(&fed) > delta(&fast));
            for (start, drive) in [(&Value::Null, dka), (save(&sick), rescue)] {
                let end = 6. * 3600. + 17.25;
                let t = 421.125;
                let a = run("direct", end / 3600., start, drive.clone());
                let x = run("split", t / 3600., start, drive.clone());
                let z = run("read", 0., save(&x), drive.clone());
                let mut alt = drive;
                alt["conservation_bus"]["order"] = json!("reversed");
                let b = run("resume", (end - t) / 3600., save(&z), alt);
                for (i, j) in [(&x, &z), (&a, &b)] {
                    let current = |y: &Value| save(y)["stage1"]["current"].clone();
                    assert!(current(i).is_object());
                    assert_eq!(current(i), current(j));
                    assert_eq!(
                        i["conservation_bus"]["snapshot"]["derived"]["minerals"],
                        j["conservation_bus"]["snapshot"]["derived"]["minerals"]
                    );
                }
            }
        }
    }

    #[test]
    fn phase3a_orders_migration_and_long_course() {
        use crate::conservation_bus::{
            active::{advance_observed, Drive, Pump, Saved},
            ConservationBusState,
            FluxExecutionOrder::*,
        };
        const DAY: u64 = 86_400_000_000;
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let base = ConservationBusState::reference(subject);
            let v = base.snapshot(0).unwrap().derived;
            let base_drive = Drive {
                innate: None,
                daily_fast: false, finite_energy: None,
                pump: Pump {
                    dependent_fraction: None,
                    map: v.map_mmhg,
                    cvp: v.cvp_mmhg,
                    la: v.la_pcwp_mmhg,
                    co: v.co_l_min,
                    pa: v.pa_mean_mmhg,
                    hr: v.hr_bpm,
                    conductance: 1.,
                },
                haemorrhage: None,
                track_sepsis: false,
                suppress_dilution: false,
                maintenance_intake: None,
                metformin: None,
                acid_only: false,
                duct_only: false,
                pulmonary: None,
                hepatic: None,
                renal: Default::default(),
                metabolism: Default::default(),
                ventilation: false,
                work_respiration: false,
                cycling_reserve: None,
                treatment_start_us: 0,
                tgf_start_us: None,
                capacity: 1.,
                age_origin: None,
                injury: None,
            };
            let run = |d, order, start, end, cp: Option<&Saved>| {
                let (out, save) =
                    advance_observed(subject, start, end - start, order, d, cp, None, false, None)
                        .unwrap();
                assert!(out.audit.max_ion_balance_residual < 1e-12);
                (out, save)
            };
            let current = |y: &Saved| serde_json::to_value(y).unwrap()["current"].clone();
            for fast in [false, true] {
                let mut d = base_drive;
                d.metabolism.fasting = fast;
                d.renal.mineral_signals.fasting = fast;
                d.metabolism.insulin_deficiency = if fast { 0. } else { 0.95 };
                let end = if fast { 21 * DAY } else { DAY };
                let (direct, whole) = run(d, Canonical, 0, end, None);
                for order in [
                    Canonical,
                    Reversed,
                    Shuffled(7),
                    Shuffled(19),
                    Shuffled(101),
                ] {
                    let mut save = None;
                    let mut at = 0;
                    for cut in [
                        427_500_000,
                        13_721_250_000,
                        29_127_500_000,
                        373 * DAY / 100,
                        end,
                    ] {
                        if cut > end {
                            continue;
                        }
                        let (v, checkpoint) = run(d, order, at, cut, save.as_ref());
                        let wire = serde_json::to_string(&checkpoint).unwrap();
                        let decoded = serde_json::from_str(&wire).unwrap();
                        let (z, observed) = run(d, order, cut, cut, Some(&decoded));
                        assert_eq!(v.snapshot.derived.minerals, z.snapshot.derived.minerals);
                        assert_eq!(current(&checkpoint), current(&observed));
                        save = Some(observed);
                        at = cut;
                    }
                    assert_eq!(current(&whole), current(save.as_ref().unwrap()));
                }
                println!(
                    "REPLAY {subject:?} fast={fast} orders=5 current=exact audit={:e}",
                    direct.audit.max_ion_balance_residual
                );
            }
            // A pre-mineral partial save must start the new ledger at that
            // observation. It cannot acquire retroactive urinary amounts.
            let cut = 427_500_000;
            let (_, part) = run(base_drive, Canonical, 0, cut, None);
            let mut old = serde_json::to_value(part).unwrap();
            for key in ["current", "anchor"] {
                old[key].as_object_mut().unwrap().remove("mineral");
                for leg in ["stocks", "carry"] {
                    old[key][leg].as_object_mut().unwrap().retain(|s, _| {
                        !s.starts_with("po4_") && !s.starts_with("mg_") && !s.starts_with("ca_ecf_")
                    });
                }
            }
            let legacy: Saved = serde_json::from_value(old).unwrap();
            let (_, observed) = run(base_drive, Canonical, cut, cut, Some(&legacy));
            assert_eq!(current(&legacy), current(&observed));
            let (one, cp) = run(base_drive, Canonical, cut, cut + 1_000_000, Some(&observed));
            let u = n(&cp.mineral_totals()["urine_mmol"]["po4"]);
            assert!(u > 0. && u < 0.001);
            assert_eq!(
                one.snapshot,
                run(base_drive, Canonical, cut, cut + 1_000_000, Some(&legacy))
                    .0
                    .snapshot
            );
            let mut ckd = base_drive;
            ckd.capacity = 0.5;
            ckd.renal.lisinopril = 0.7;
            let (out, _) = run(ckd, Canonical, 0, 1825 * DAY, None);
            let m = out.snapshot.derived.minerals;
            println!(
                "LONG {subject:?} gfr={} p={} mg={} ca={} pth={} calc={} fgf={} audit={:e}",
                out.snapshot.derived.gfr_ml_min,
                m.serum_po4_mmol_l,
                m.magnesium_mmol_l,
                m.serum_ca_mmol_l,
                m.pth_pg_ml,
                m.calcitriol_pg_ml,
                m.fgf23_ru_ml,
                out.audit.max_ion_balance_residual
            );
            assert!(m.fgf23_ru_ml > FGF0 && m.calcitriol_pg_ml < CALCITRIOL0);
        }
    }
}
