//! Owner 3 of the adult shadow bus. No registration or host writes here.
//!
//! Split the host grid at changes in inspired gas, injury or pressure support.
//! Pass the same drive to the proposal and the algebraic circulation closure.
//! Replace legacy ARDS gas targets, septic pump/resistance corrections and
//! oedema debits when enabling these exchanges. Owner 2 retains ordinary
//! systemic filtration/refill. Owner 1 supplies acid loads and the only pH.
//!
//! Reduced mechanisms for direction and conservation experiments. Severity
//! curves, gains, filtration coefficients and time constants are explicit
//! modelling assumptions, not fitted patient parameters. No infection
//! dynamics, ventilator mechanics, regional recruitment or organ-failure
//! score is inferred from the severity input.

use crate::conservation_bus::*;

/// Owner 3 contributions at the last change of forcing, excluding peer
/// offsets. Persist with the drive. At an event set the next drive's
/// tone_anchor to old_drive.tone_at(event_h) before resuming.
#[derive(Clone, Copy, Debug, Default, PartialEq, serde::Serialize)]
pub struct ToneAnchor {
    pub time_h: f64,
    pub svr_log: f64,
    pub contractility_log: f64,
}

/// Constant forcing over a single proposal. Severities are dimensionless.
#[derive(Clone, Copy, Debug, PartialEq, serde::Deserialize, serde::Serialize)]
#[serde(default, deny_unknown_fields)]
pub struct LungCirculationDrive {
    /// Current inflammatory drive after any treatment, in [0, 1].
    pub sepsis: f64,
    /// Additional primary alveolar injury, in [0, 1].
    pub ards: f64,
    pub fio2: f64,
    /// Optional imposed LA pressure (mmHg) for a pressure-controlled experiment.
    /// Leave absent for the live wedge pressure from the snapshot.
    pub pcwp_mmhg: Option<f64>,
    #[serde(skip_deserializing)]
    pub tone_anchor: ToneAnchor,
    /// Sustained setpoints exclusive to this owner. Do not copy peer
    /// contributions (e.g. hepatic vasodilation) into either field.
    #[serde(skip_deserializing)]
    pub basal_svr_log: f64,
    #[serde(skip_deserializing)]
    pub basal_contractility_log: f64,
}

impl Default for LungCirculationDrive {
    fn default() -> Self {
        Self {
            sepsis: 0.,
            ards: 0.,
            fio2: 0.21,
            pcwp_mmhg: None,
            tone_anchor: ToneAnchor::default(),
            basal_svr_log: 0.,
            basal_contractility_log: 0.,
        }
    }
}

impl LungCirculationDrive {
    fn stimulus(self) -> f64 {
        let z = self.sepsis.powi(2);
        1.25 * z / (0.25 + z)
    }

    /// Exact response to constant forcing. Never relax shared log stocks.
    /// NO-mediated loss of tone precedes myocardial depression
    /// (mechanistic background doi:10.1177/0300060517743836).
    pub fn tone_at(self, time_h: f64) -> ToneAnchor {
        let a = self.tone_anchor;
        let age = time_h - a.time_h;
        let stimulus = self.stimulus();
        let resistance = self.basal_svr_log + (-0.52 * stimulus).ln_1p();
        let pump = self.basal_contractility_log + (-0.24 * stimulus).ln_1p();
        ToneAnchor {
            time_h,
            svr_log: a.svr_log + approach(a.svr_log, resistance, age, 2.),
            contractility_log: a.contractility_log + approach(a.contractility_log, pump, age, 8.),
        }
    }

    pub(crate) fn validate(self) -> Result<(), String> {
        if !(0.0..=1.).contains(&self.sepsis)
            || !(0.0..=1.).contains(&self.ards)
            || !(0.21..=1.).contains(&self.fio2)
            || self.pcwp_mmhg.is_some_and(|p| !p.is_finite() || p < 0.)
            || !self.tone_anchor.time_h.is_finite()
            || self.tone_anchor.time_h < 0.
            || !self.tone_anchor.svr_log.is_finite()
            || !self.tone_anchor.contractility_log.is_finite()
            || !self.basal_svr_log.is_finite()
            || !self.basal_contractility_log.is_finite()
        {
            return Err("invalid lung/circulation drive".into());
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Module {
    pub drive: LungCirculationDrive,
}

/// Outputs for the single assignment in Intensives::derive. The renal owner
/// uses CO and the conductance split before the integrator checks the budget.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circulation {
    pub co_l_min: f64,
    pub map_mmhg: f64,
    pub cvp_mmhg: f64,
    pub la_pcwp_mmhg: f64,
    pub pa_mean_mmhg: f64,
    pub svr_mmhg_min_l: f64,
    pub pvr_mmhg_min_l: f64,
    pub hr_bpm: f64,
    pub hepatic_blood_flow_l_min: f64,
    pub systemic_conductance_ratio: f64,
}

impl Module {
    /// Pure algebraic closure on candidate stocks. Never call snapshot() here
    /// (it would recurse after registration). Resting values are Stage 0 v1.
    pub fn circulation(
        &self,
        subject: Subject,
        s: &CompartmentState,
    ) -> Result<Circulation, String> {
        self.drive.validate()?;
        let la0 = resting_la(subject);
        let (hr0, co0, map0, cvp0, pa0) = match subject {
            Subject::FemaleRef => (72., 4.608, 90.6663, 4.83225, 22.267299601361504),
            Subject::MaleRef => (66., 5.016, 93.38134, 3.75637, 18.841544336573374),
        };
        self.at_operating_point(subject, s, [hr0, co0, map0, cvp0, la0, pa0])
    }

    /// Use the measured pressure/volume operating point instead of the
    /// reference constants. Only incremental tone and loading enter here.
    pub(crate) fn at_operating_point(
        &self,
        subject: Subject,
        s: &CompartmentState,
        [hr0, co0, map0, cvp0, la0, pa0]: [f64; 6],
    ) -> Result<Circulation, String> {
        let r = CompartmentState::reference(subject);
        let fill = (s.plasma_volume_l + s.rbc_volume_l) / (r.plasma_volume_l + r.rbc_volume_l);
        let renal_r = 0.5 * (s.r_aff_log.exp() + s.r_eff_log.exp());
        let g = 0.8 + 0.2 / renal_r;
        let systemic = s.svr_log.exp() / g;
        let pulmonary = s.pvr_log.exp();
        let svr = (map0 - cvp0) / co0 * systemic;
        let pvr = (pa0 - la0) / co0 * pulmonary;
        let cvp = cvp0 * fill;
        let la = self
            .drive
            .pcwp_mmhg
            .unwrap_or_else(|| (la0 + back_pressure(s.contractility_log)) * fill);

        // Normalised stroke volume against two afterloads and intrinsic
        // pump impedance. Finite unloading reserve avoids the constant-head
        // artefact CO proportional to 1/SVR. Faster HR shortens filling,
        // giving CO proportional to sqrt(HR). Solve the baroreflex exactly:
        // x^2 = HR/HR0 = 1 + 0.8 * max(0, 1 - MAP/MAP0), CO = q * x.
        let q =
            co0 * fill * s.contractility_log.exp() / (0.55 + 0.27 * systemic + 0.18 * pulmonary);
        let x = if cvp + q * svr < map0 {
            let b = 0.4 * q * svr / map0;
            (b * b + 1. + 0.8 * (1. - cvp / map0)).sqrt() - b
        } else {
            1.
        };
        let co = q * x;
        let map = cvp + co * svr;
        let pa = la + co * pvr;
        let hepatic = 1.45 * co / co0 / g;
        if [co, map, cvp, pa, svr, pvr, hepatic, g, renal_r, x]
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.)
            || hepatic > co
        {
            return Err("invalid cardiopulmonary flow or pressure".into());
        }
        Ok(Circulation {
            co_l_min: co,
            map_mmhg: map,
            cvp_mmhg: cvp,
            la_pcwp_mmhg: la,
            pa_mean_mmhg: pa,
            svr_mmhg_min_l: svr,
            pvr_mmhg_min_l: pvr,
            hr_bpm: hr0 * x * x,
            hepatic_blood_flow_l_min: hepatic,
            systemic_conductance_ratio: g,
        })
    }
}

fn resting_la(subject: Subject) -> f64 {
    match subject {
        Subject::FemaleRef => 10.16671,
        Subject::MaleRef => 8.41709,
    }
}

// Reduced LV filling curve. Lost forward ejection raises end-diastolic
// pressure on a stiffening ventricle. The assumed quadratic coefficient
// is in mmHg at reference filling. No pressure penalty at normal drive.
fn back_pressure(pump_log: f64) -> f64 {
    50. * (1. - pump_log.exp()).max(0.).powi(2)
}

// Exact constant-target relaxation, with a stable tiny-interval increment.
fn approach(value: f64, target: f64, hours: f64, tau_h: f64) -> f64 {
    (value - target) * (-hours / tau_h).exp_m1()
}

/// Winter compensation at large deficits, continuous with 1.2 mmHg per
/// mmol/L near rest (Merck Manual, Acid-Base Regulation). No independent
/// pH calculation. Central inflammatory stimulation also increases alveolar
/// ventilation. Track the current deficit in both directions during recovery.
pub(crate) fn metabolic_co2(hco3: f64) -> f64 {
    if hco3 > 24. {
        // Simple metabolic alkalosis: partial hypoventilatory compensation.
        // Merck Manual, Primary Changes and Compensations, 0.6–0.75 mmHg
        // per mmol/L excess bicarbonate, PaCO2 generally no higher than 55.
        (40. + 0.7 * (hco3 - 24.)).min(55.)
    } else {
        (40. - 1.2 * (24. - hco3).max(0.)).min(1.5 * hco3 + 8.)
    }
}

fn co2_target(s: &CompartmentSnapshot, inflammation: f64) -> f64 {
    let hco3 = s.stocks.hco3_ecf_mmol / s.stocks.ecf_l();
    let metabolic = metabolic_co2(hco3);
    // Extra inflammatory drive shares ventilatory reserve with
    // compensation for metabolic acid. Avoid stacking two full responses.
    // Illustrative 10% maximum extra drive, half available once the
    // bicarbonate deficit is 3 mmol/L. No discontinuity at exhaustion.
    let spare = 1. / (1. + ((24. - hco3).max(0.) / 3.).powi(2));
    metabolic / (1. + 0.10 * inflammation * spare)
}

// Uninjured room-air response. Exercise alone retains the original left
// sample. For an alkali transfer use this cell's post-transfer excess, as
// in the metabolic controller, so a dose is not delayed by one grid cell.
// The same finite respiratory time constant applies to both and to washout.
pub(crate) fn exercise_gases(
    s: &CompartmentSnapshot,
    stimulated: bool,
    dosed_hco3: Option<f64>,
) -> (f64, f64) {
    let a = s.stocks;
    let goal = if let Some(h) = dosed_hco3.filter(|h| *h > 24.) {
        metabolic_co2(h)
    } else if stimulated {
        co2_target(s, 0.)
    } else {
        40.
    };
    let dc = approach(a.paco2_mmhg, goal, s.dt_h, 0.25);
    let mid = a.paco2_mmhg + approach(a.paco2_mmhg, goal, 0.5 * s.dt_h, 0.25);
    let oxygen = oxygen_target(LungCirculationDrive::default(), mid, 0., s.derived.hematocrit_frac);
    (dc, approach(a.pao2_mmhg, oxygen, s.dt_h, 4. / 3600.))
}

/// Log PVR above reference. Arterial O2 proxies widespread alveolar
/// hypoxia in this lumped bed (HPV physiology, PMID 27645688). Local HPV
/// and regional perfusion redistribution are unresolved.
pub fn hypoxic_pvr_log(pao2_mmhg: f64) -> f64 {
    let deficit = (60. - pao2_mmhg).max(0.);
    let d2 = deficit * deficit;
    (2.5 * d2 / (16. * 16. + d2)).ln_1p()
}

// Severinghaus standard dissociation approximation. Content in mL O2/dL.
// Does not model a varying P50 or dyshemoglobins.
fn oxygen_content(p: f64, hb_g_dl: f64) -> f64 {
    let y = p * (p * p + 150.);
    1.34 * hb_g_dl * (y / (23400. + y)) + 0.0031 * p
}

fn oxygen_target(drive: LungCirculationDrive, co2: f64, flood: f64, hct: f64) -> f64 {
    // Sea-level alveolar equation (RQ 0.8) with the resting A-a difference
    // absorbed in 95. Hyperoxia raises capillary dissolved oxygen even
    // when haemoglobin is saturated. Only low V/Q units can recruit.
    let cap = (95. + 713. * (drive.fio2 - 0.21) + (40. - co2) / 0.8).max(0.);
    let low_vq = 0.48 * flood / (0.75 + flood) * (0.65 + 0.35 * 0.21 / drive.fio2);
    // The primary injury contains true shunt and very low V/Q. The
    // latter can oxygenate at high inspired tension; true shunt cannot.
    // Illustrative split: 45% fixed, 55% recruitable, smooth in FiO2.
    let reserve = (drive.fio2 - 0.21) / 0.79;
    let injury = 0.45 * drive.ards * (1. - 0.55 * reserve * reserve);
    let shunt = 1. - (1. - injury) * (1. - low_vq);
    if shunt == 0. {
        return cap;
    }

    // Mix contents, never partial pressures. Close venous return with
    // resting fractional extraction E=0.25, Cv=(1-E)Ca. Solve
    // Ca = (1-shunt)Cc + shunt*Cv. MCHC assumed 34 g/dL packed cells.
    let hb = 34. * hct;
    let ca = oxygen_content(cap, hb) * (1. - shunt) / (1. - 0.75 * shunt);
    let (mut lo, mut hi) = (0., cap);
    for _ in 0..36 {
        let mid = 0.5 * (lo + hi);
        if oxygen_content(mid, hb) < ca {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) * 0.5
}

impl Module {
    // Local integration of this owner's exchanges only. Every trial starts
    // from the same bus snapshot. No provisional state escapes to another
    // owner. The host retains the sole event and checkpoint clock.
    fn pulmonary(&self, s: &CompartmentSnapshot, inflammation: f64, max_h: f64) -> Transfers {
        let a = s.stocks;
        let r = CompartmentState::reference(s.subject);
        let normal = r.extravascular_lung_water_l;
        let drive = self.drive;
        let injury = 1. - (1. - drive.ards) * (1. - 0.85 * inflammation);
        let co2_goal = co2_target(s, inflammation);
        let mut co2 = a.paco2_mmhg;
        let mut o2 = a.pao2_mmhg;
        let mut tone = a.pvr_log;
        let mut lung = a.extravascular_lung_water_l;
        let mut plasma = a.plasma_volume_l;
        let mut isf_gain = 0.;
        let steps = (s.dt_h / max_h).ceil().max(1.) as usize;
        let h = s.dt_h / steps as f64;

        // Stage 0 supplies only volume-dependent LA. Once the live
        // closure is registered it already includes LV back-pressure.
        // Retain any higher measured wedge without adding the term twice.
        let blood0 = r.plasma_volume_l + r.rbc_volume_l;
        let fill = (plasma + a.rbc_volume_l) / blood0;
        let la0 = resting_la(s.subject);
        let base_la = la0.max(s.derived.la_pcwp_mmhg / fill - back_pressure(a.contractility_log));
        let other_pump = a.contractility_log - drive.tone_at(s.time_h).contractility_log;
        for i in 0..steps {
            // Incremental Starling flux above the lymphatic safety margin
            // (NCBI Bookshelf NBK525948). Fold basal interstitial terms
            // into an effective 18 mmHg opposing head. Barrier damage
            // reduces reflection and raises Kf. Account for concentration
            // of retained albumin during water escape. Scale Kf by lung size.
            let pcwp = drive.pcwp_mmhg.unwrap_or_else(|| {
                let mid = drive.tone_at(s.time_h + (i as f64 + 0.5) * h);
                (base_la + back_pressure(other_pump + mid.contractility_log))
                    * ((plasma + a.rbc_volume_l) / blood0)
            });
            let opposing = 18. * (1. - injury) * a.albumin_plasma_g / (43. * plasma);
            let kf = 0.005 * normal / 0.51 * (1. + injury);
            let filtration = kf * (pcwp - opposing).max(0.);
            // Extra non-pulmonary glycocalyx leak only. Owner 2 keeps
            // systemic background Starling exchange and lymph return.
            let systemic = 0.018 * inflammation * plasma;
            let debit = filtration + systemic;
            // Both outlets draw from one finite donor. Solve proportional
            // outflow over h so neither receives an unpaired water credit.
            let scale = if debit > 0. {
                plasma * -(-h * debit / plasma).exp_m1() / debit
            } else {
                0.
            };
            let to_isf = systemic * scale;
            let excess = (lung - normal).max(0.);
            // Exponential clearance only of excess, with the interval's
            // new filtrate entering continuously (0.15/h).
            let cleared = -(-0.15 * h).exp_m1();
            let to_lung = filtration * scale * (cleared / (0.15 * h)) - excess * cleared;
            let mid_plasma = plasma - 0.5 * (to_isf + to_lung);
            let flood = ((lung + 0.5 * to_lung) / normal - 1.).max(0.);
            let hct = a.rbc_volume_l / (mid_plasma + a.rbc_volume_l);
            let mid_co2 = co2 + approach(co2, co2_goal, 0.5 * h, 0.25);
            // When acute shunt is removed, ventilation returns on a
            // breath clock. Interstitial water drains on its own slower
            // clock, with flooded units recruited below the wedge threshold.
            let reopened = (1. - injury).powi(4) * ((18. - pcwp) / 6.).clamp(0., 1.);
            let tau = 0.1 * (1. - reopened) + (4. / 3600.) * reopened;
            let alveolar = flood * (1. - 0.6 * reopened);
            let goal = oxygen_target(drive, mid_co2, alveolar, hct);
            let mid_o2 = o2 + approach(o2, goal, 0.5 * h, tau);
            // Include both edges so a brief hypoxic exposure is sensed
            // even if reoxygenation precedes the interval midpoint.
            let next_o2 = o2 + approach(o2, goal, h, tau);
            let hypoxia =
                (hypoxic_pvr_log(o2) + 4. * hypoxic_pvr_log(mid_o2) + hypoxic_pvr_log(next_o2))
                    / 6.;
            tone += approach(tone, hypoxia, h, 0.25);
            o2 = next_o2;
            co2 += approach(co2, co2_goal, h, 0.25);
            isf_gain += to_isf;
            lung += to_lung;
            plasma -= to_isf + to_lung;
        }
        let evlw_gain = lung - a.extravascular_lung_water_l;
        Transfers {
            d_water_plasma_l: -(evlw_gain + isf_gain),
            d_water_isf_l: isf_gain,
            d_evlw_l: evlw_gain,
            d_paco2_mmhg: co2 - a.paco2_mmhg,
            d_pao2_mmhg: o2 - a.pao2_mmhg,
            pvr_log_delta: tone - a.pvr_log,
            ..Default::default()
        }
    }
}

impl FluxModule for Module {
    fn owner(&self) -> OwnerDomain {
        OwnerDomain::LungCirculation
    }

    fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
        self.drive.validate()?;
        if !s.dt_h.is_finite() || s.dt_h < 0. {
            return Err("invalid lung/circulation interval".into());
        }
        if s.dt_h == 0. {
            return Ok(Vec::new());
        }
        if s.time_h < self.drive.tone_anchor.time_h {
            return Err("lung tone anchor is ahead of the bus".into());
        }
        let stimulus = self.drive.stimulus();
        let left = self.drive.tone_at(s.time_h);
        let right = self.drive.tone_at(s.time_h + s.dt_h);
        let circulation = Transfers {
            svr_log_delta: right.svr_log - left.svr_log,
            contractility_log_delta: right.contractility_log - left.contractility_log,
            ..Default::default()
        };
        Ok(vec![
            FluxProposal::new(
                FluxChannel::Pulmonary,
                self.pulmonary(s, stimulus, 0.125),
                Boundary::default(),
            ),
            FluxProposal::new(FluxChannel::Circulation, circulation, Boundary::default()),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;
    use FluxExecutionOrder::{Canonical, Reversed, Shuffled};

    const HOUR: u64 = 3_600_000_000;
    const SUBJECTS: [Subject; 2] = [Subject::FemaleRef, Subject::MaleRef];

    fn sepsis(level: f64) -> Module {
        Module {
            drive: LungCirculationDrive {
                sepsis: level,
                ..Default::default()
            },
        }
    }
    fn wedge(p: f64) -> Module {
        Module {
            drive: LungCirculationDrive {
                pcwp_mmhg: Some(p),
                ..Default::default()
            },
        }
    }
    fn ards(fio2: f64) -> Module {
        Module {
            drive: LungCirculationDrive {
                ards: 1.,
                fio2,
                ..Default::default()
            },
        }
    }
    fn water(a: CompartmentState) -> f64 {
        a.ecf_l() + a.intracellular_volume_l
    }
    fn residual(c: Commit) -> f64 {
        let a = c.audit;
        a.max_volume_balance_residual
            .max(a.max_mass_balance_residual)
            .max(a.max_ion_balance_residual)
    }
    fn advance(m: &Module, b: &mut ConservationBusState, n: u64) -> CompartmentSnapshot {
        let eng = ConservationStepEngine::new(&[m]).unwrap();
        let start = b.snapshot(0).unwrap();
        let mut end = start;
        for _ in 0..n {
            let c = eng.step(b, HOUR).unwrap();
            assert!(residual(c) < 1e-12);
            assert_eq!(c.audit.boundary.water_l, 0.);
            end = c.snapshot;
            assert!((water(start.stocks) - water(end.stocks)).abs() < 1e-12);
        }
        end
    }
    fn near(x: f64, y: f64) {
        assert!((x - y).abs() < 1e-12, "{x} vs {y}");
    }

    #[test]
    fn frozen_reference_and_plateaus() {
        let fixture: Value = serde_json::from_str(include_str!(
            "../../../../tools/fixtures/r2_conservation_bus_fixtures.json"
        ))
        .unwrap();
        for (i, subject) in SUBJECTS.into_iter().enumerate() {
            let b = ConservationBusState::reference(subject);
            let base = b.snapshot(HOUR).unwrap();
            let initial = &fixture["cases"][i]["initial"];
            let live = serde_json::to_value(probe_v1(base)).unwrap();
            // The immutable v1 wire excludes ketoanions. Independently
            // verify the live SID debits them, at the original tolerance.
            near(
                base.derived.strong_ion_diff_meq_l,
                initial["derived"]["strong_ion_diff_meq_l"]
                    .as_f64()
                    .unwrap()
                    - base.stocks.ketone_ecf_mmol / base.stocks.ecf_l(),
            );
            assert_eq!(live["subject"], initial["subject"]);
            for group in ["stocks", "derived", "pk"] {
                for (key, v) in live[group].as_object().unwrap() {
                    near(v.as_f64().unwrap(), initial[group][key].as_f64().unwrap());
                }
            }
            let m = Module::default();
            let a = m.circulation(subject, &base.stocks).unwrap();
            let d = base.derived;
            for (x, y) in [
                (a.map_mmhg, d.map_mmhg),
                (a.cvp_mmhg, d.cvp_mmhg),
                (a.la_pcwp_mmhg, d.la_pcwp_mmhg),
                (a.co_l_min, d.co_l_min),
                (a.hr_bpm, d.hr_bpm),
                (a.pa_mean_mmhg, d.pa_mean_mmhg),
                (a.svr_mmhg_min_l, d.svr_mmhg_min_l),
                (a.pvr_mmhg_min_l, d.pvr_mmhg_min_l),
                (a.hepatic_blood_flow_l_min, d.hepatic_blood_flow_l_min),
            ] {
                near(x, y);
            }
            for module in [m, wedge(8.), wedge(12.), wedge(15.), wedge(18.)] {
                let mut state = b;
                for _ in 1..=24 {
                    let s = advance(&module, &mut state, 1);
                    assert_eq!(s.stocks, base.stocks);
                    assert_eq!(s.derived, d);
                }
            }
            for p in [60., 75., 78., 95.] {
                assert_eq!(hypoxic_pvr_log(p), 0.);
            }
            let mut mild = base;
            mild.stocks.pao2_mmhg = 40.;
            assert!(m.propose(&mild).unwrap()[0].delta.pvr_log_delta > 0.);
            mild.stocks.pao2_mmhg = 78.;
            assert_eq!(m.propose(&mild).unwrap()[0].delta.pvr_log_delta, 0.);
            let mut state = b;
            let s = advance(&sepsis(0.1), &mut state, 24);
            let a = m.circulation(subject, &s.stocks).unwrap();
            assert!(a.map_mmhg > 0.93 * d.map_mmhg && a.map_mmhg < d.map_mmhg);
            assert!(s.stocks.plasma_volume_l > 0.95 * base.stocks.plasma_volume_l);
            assert!(s.stocks.pao2_mmhg >= 90.);
            println!(
                "{subject:?} mild sepsis MAP {:.3} plasma {:.4}",
                a.map_mmhg, s.stocks.plasma_volume_l
            );
        }
    }

    // Mock other owners to exercise real permutations, paired fluid movement
    // and acid delivery. These prescribed strong acid loads are test inputs,
    // never a second writer for acid-base physiology in the production module.
    struct Peer(FluxChannel, f64);
    impl FluxModule for Peer {
        fn owner(&self) -> OwnerDomain {
            self.0.owner()
        }
        fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
            let amount = self.1 * s.dt_h;
            let mut d = Transfers::default();
            let mut b = Boundary::default();
            match self.0 {
                FluxChannel::AcidBase => {
                    d.d_hco3_ecf_mmol = -amount;
                    b.bicarbonate_mmol = -amount;
                }
                FluxChannel::Fluid => {
                    d.d_water_plasma_l = amount;
                    d.d_water_isf_l = -amount;
                }
                FluxChannel::Hepatic => {
                    d.d_lactate_mmol = amount;
                    b.lactate_mmol = amount;
                }
                _ => unreachable!(),
            }
            Ok(vec![FluxProposal::new(self.0, d, b)])
        }
    }
    fn acidotic(subject: Subject, deficit: f64) -> ConservationBusState {
        let mut b = ConservationBusState::reference(subject);
        let acid = deficit * b.snapshot(0).unwrap().stocks.ecf_l();
        let h = Peer(FluxChannel::AcidBase, acid);
        let l = Peer(FluxChannel::Hepatic, acid);
        let c = ConservationStepEngine::new(&[&h, &l])
            .unwrap()
            .step(&mut b, HOUR)
            .unwrap();
        assert!(c.snapshot.derived.arterial_ph < 7.2 && residual(c) < 1e-12);
        b
    }

    #[test]
    fn severe_sepsis_with_and_without_acid_load_and_recovery() {
        for subject in SUBJECTS {
            let mut m = sepsis(1.);
            let base = ConservationBusState::reference(subject);
            let r = base.snapshot(0).unwrap();
            let mut b = acidotic(subject, 12.);
            let mut prev = b.snapshot(0).unwrap();
            m.drive.tone_anchor.time_h = prev.time_h;
            for hour in 1..=24 {
                let s = advance(&m, &mut b, 1);
                let a = s.stocks;
                let flow = m.circulation(subject, &a).unwrap();
                assert!(
                    a.svr_log < prev.stocks.svr_log
                        && a.contractility_log < prev.stocks.contractility_log
                );
                assert!(
                    flow.svr_mmhg_min_l < r.derived.svr_mmhg_min_l
                        && flow.hr_bpm > r.derived.hr_bpm
                );
                assert!(
                    s.derived.map_mmhg < r.derived.map_mmhg && flow.map_mmhg < r.derived.map_mmhg
                );
                assert!(a.plasma_volume_l < prev.stocks.plasma_volume_l);
                assert!(a.interstitial_volume_l > r.stocks.interstitial_volume_l);
                assert!(a.extravascular_lung_water_l > r.stocks.extravascular_lung_water_l);
                assert!(a.paco2_mmhg <= prev.stocks.paco2_mmhg && a.paco2_mmhg < 26.);
                near(a.ecf_l(), r.stocks.ecf_l());
                near(a.hco3_ecf_mmol, prev.stocks.hco3_ecf_mmol);
                near(
                    flow.map_mmhg,
                    flow.cvp_mmhg + flow.co_l_min * flow.svr_mmhg_min_l,
                );
                if [1, 6, 12, 24].contains(&hour) {
                    println!("{subject:?} septic {hour}h SVR {:.3} MAP new {:.3} frozen {:.3} HR {:.2} CO {:.3} PaCO2 {:.3} dPl {:.5} dISF {:.5} dEVLW {:.5}",
                        flow.svr_mmhg_min_l,flow.map_mmhg,s.derived.map_mmhg,flow.hr_bpm,flow.co_l_min,a.paco2_mmhg,
                        a.plasma_volume_l-r.stocks.plasma_volume_l,a.interstitial_volume_l-r.stocks.interstitial_volume_l,
                        a.extravascular_lung_water_l-r.stocks.extravascular_lung_water_l);
                }
                prev = s;
            }
            let mut resolving = Module::default();
            resolving.drive.tone_anchor = m.drive.tone_at(prev.time_h);
            let recovery = advance(&resolving, &mut b, 24).stocks;
            assert!(
                recovery.contractility_log > prev.stocks.contractility_log
                    && recovery.svr_log > prev.stocks.svr_log
            );
            let mut plain = base;
            let no_acid = advance(&sepsis(1.), &mut plain, 6);
            assert!(
                no_acid.stocks.paco2_mmhg < 40.
                    && no_acid.stocks.paco2_mmhg > prev.stocks.paco2_mmhg
            );
            let mut acid_only = acidotic(subject, 12.);
            let winter = advance(&Module::default(), &mut acid_only, 12);
            near(winter.stocks.paco2_mmhg, 40. - 1.2 * 12.);
            assert!((winter.stocks.paco2_mmhg - 26.).abs() <= 2.);
            let mut deeper = acidotic(subject, 16.);
            let severe = advance(&Module::default(), &mut deeper, 12);
            near(severe.stocks.paco2_mmhg, 1.5 * 8. + 8.);
            // Resolving inflammation leaves only metabolic compensation.
            near(recovery.paco2_mmhg, winter.stocks.paco2_mmhg);
            assert!(recovery.paco2_mmhg > prev.stocks.paco2_mmhg);
        }
    }

    #[test]
    fn pressure_and_permeability_are_distinct_and_reversible() {
        for subject in SUBJECTS {
            let mut b = ConservationBusState::reference(subject);
            let start = b.snapshot(HOUR).unwrap();
            let a = start.stocks;
            let mut live = start;
            live.derived.la_pcwp_mmhg = 30.;
            let p = Module::default().propose(&live).unwrap()[0].delta;
            assert!(p.d_evlw_l > 0. && p.d_pao2_mmhg < 0.);
            near(p.d_water_plasma_l, -p.d_evlw_l);
            let s = advance(&wedge(30.), &mut b, 6).stocks;
            let gain = s.extravascular_lung_water_l - a.extravascular_lung_water_l;
            assert!(gain > 0. && s.pao2_mmhg < a.pao2_mmhg);
            near(a.plasma_volume_l - s.plasma_volume_l, gain);
            near(a.interstitial_volume_l, s.interstitial_volume_l);
            let clear = advance(&wedge(12.), &mut b, 24).stocks;
            assert!(clear.pao2_mmhg > s.pao2_mmhg && clear.plasma_volume_l > s.plasma_volume_l);
            assert!(clear.extravascular_lung_water_l - a.extravascular_lung_water_l < gain * 0.05);
            let injury = ards(0.21);
            let mut b = ConservationBusState::reference(subject);
            let hyp = advance(&injury, &mut b, 6);
            let low = hyp.stocks;
            let flow = injury.circulation(subject, &low).unwrap();
            assert!(low.extravascular_lung_water_l > a.extravascular_lung_water_l);
            assert!(low.pao2_mmhg < 45. && low.pvr_log > 0.);
            assert!(
                flow.pa_mean_mmhg > start.derived.pa_mean_mmhg
                    && hyp.derived.pa_mean_mmhg > start.derived.pa_mean_mmhg
            );
            near(
                flow.pa_mean_mmhg,
                flow.la_pcwp_mmhg + flow.co_l_min * flow.pvr_mmhg_min_l,
            );
            let mut control = b;
            let continued = advance(&injury, &mut control, 2).stocks;
            let high = advance(&ards(0.8), &mut b, 2).stocks;
            let relief = injury.circulation(subject, &high).unwrap();
            assert!(high.pao2_mmhg > low.pao2_mmhg && high.pvr_log < low.pvr_log);
            assert!(high.pao2_mmhg > continued.pao2_mmhg && high.pvr_log < continued.pvr_log);
            assert!(relief.pa_mean_mmhg < flow.pa_mean_mmhg);
            near(
                high.extravascular_lung_water_l,
                continued.extravascular_lung_water_l,
            );
            println!("{subject:?} wedge dEVLW {gain:.5} PaO2 {:.3} clear {:.3} ARDS PaO2 {:.3}->{:.3} PVR {:.3}->{:.3} mean PA {:.3}->{:.3} frozen PA {:.3}",
                s.pao2_mmhg,clear.pao2_mmhg,low.pao2_mmhg,high.pao2_mmhg,flow.pvr_mmhg_min_l,relief.pvr_mmhg_min_l,
                flow.pa_mean_mmhg,relief.pa_mean_mmhg,hyp.derived.pa_mean_mmhg);
        }
    }

    fn saved(b: ConservationBusState) -> ConservationBusState {
        serde_json::from_slice(&serde_json::to_vec(&b).unwrap()).unwrap()
    }

    #[test]
    fn multi_owner_permutations_and_fractional_anchor_replay() {
        let h = Peer(FluxChannel::AcidBase, 0.75);
        let l = Peer(FluxChannel::Hepatic, 0.75);
        let f = Peer(FluxChannel::Fluid, 0.002);
        let mut m = sepsis(0.85);
        m.drive.ards = 0.75;
        let engine = ConservationStepEngine::new(&[&m, &f, &h, &l]).unwrap();
        for subject in SUBJECTS {
            let initial = acidotic(subject, 12.);
            let mut expected = initial;
            let mut worst: f64 = 0.;
            for _ in 0..24 {
                let c = engine.step(&mut expected, HOUR).unwrap();
                worst = worst.max(residual(c));
            }
            for order in [
                Canonical,
                Reversed,
                Shuffled(21),
                Shuffled(77),
                Shuffled(123456),
            ] {
                let mut b = initial;
                for end in [6, 12, 24] {
                    while b.elapsed_us() < initial.elapsed_us() + end * HOUR {
                        let c = engine.step_in_order(&mut b, HOUR, order).unwrap();
                        assert_eq!(c.audit.boundary.water_l, 0.);
                        worst = worst.max(residual(c));
                    }
                    b = saved(b);
                }
                assert_eq!(expected, b);
                // Fractional observations are previews from the serialized
                // full-grid anchor, as required by Stage 0. Do not start
                // a different integration grid at the preview endpoint.
                let mut anchor = initial;
                for at in [
                    17,
                    HOUR + 453_126,
                    6 * HOUR + HOUR / 3,
                    12 * HOUR + 1,
                    24 * HOUR,
                ] {
                    let target = initial.elapsed_us() + at;
                    while anchor.elapsed_us() + HOUR <= target {
                        let c = engine.step_in_order(&mut anchor, HOUR, order).unwrap();
                        worst = worst.max(residual(c));
                    }
                    let mut preview = anchor;
                    let c = engine
                        .step_in_order(&mut preview, target - anchor.elapsed_us(), order)
                        .unwrap();
                    assert_eq!(preview.elapsed_us(), target);
                    assert_eq!(saved(preview), preview);
                    worst = worst.max(residual(c));
                    anchor = saved(anchor);
                }
                assert_eq!(anchor, expected);
            }
            let before = initial.snapshot(0).unwrap().stocks;
            let after = expected.snapshot(0).unwrap().stocks;
            for v in [
                water(before) - water(after),
                before.hco3_ecf_mmol - after.hco3_ecf_mmol - 18.,
                after.lactate_ecf_mmol - before.lactate_ecf_mmol - 18.,
            ] {
                worst = worst.max(v.abs());
            }
            println!("{subject:?} replay/order exact, max ledger {worst:e}");
            assert!(worst < 1e-12);
        }
    }

    fn relative(x: f64, y: f64) -> f64 {
        if x == y {
            0.
        } else {
            (x - y).abs() / x.abs().max(y.abs())
        }
    }
    #[test]
    fn host_grid_and_local_solver_refinement() {
        for subject in SUBJECTS {
            let mut grid: f64 = 0.;
            let mut local: f64 = 0.;
            let mut hf = Module::default();
            hf.drive.basal_contractility_log = 0.45_f64.ln();
            for mut m in [sepsis(1.), wedge(30.), ards(0.21), hf] {
                let initial = if m.drive.sepsis > 0. {
                    acidotic(subject, 12.)
                } else {
                    ConservationBusState::reference(subject)
                };
                m.drive.tone_anchor.time_h = initial.snapshot(0).unwrap().time_h;
                let e = ConservationStepEngine::new(&[&m]).unwrap();
                let mut states = [initial; 3];
                for hour in 1..=24 {
                    for (k, b) in states.iter_mut().enumerate() {
                        for _ in 0..(1 << k) {
                            let c = e.step(b, HOUR >> k).unwrap();
                            assert!(residual(c) < 1e-12);
                        }
                    }
                    let snapshots = states.map(|b| b.snapshot(0).unwrap());
                    for pair in snapshots.windows(2) {
                        let x = pair[0];
                        let y = pair[1];
                        let a = x.stocks;
                        let b = y.stocks;
                        let p = m.circulation(subject, &a).unwrap();
                        let q = m.circulation(subject, &b).unwrap();
                        for (u, v) in [
                            (a.plasma_volume_l, b.plasma_volume_l),
                            (a.interstitial_volume_l, b.interstitial_volume_l),
                            (a.extravascular_lung_water_l, b.extravascular_lung_water_l),
                            (a.pao2_mmhg, b.pao2_mmhg),
                            (a.paco2_mmhg, b.paco2_mmhg),
                            (a.contractility_log.exp(), b.contractility_log.exp()),
                            (x.derived.map_mmhg, y.derived.map_mmhg),
                            (x.derived.pa_mean_mmhg, y.derived.pa_mean_mmhg),
                            (p.svr_mmhg_min_l, q.svr_mmhg_min_l),
                            (p.pvr_mmhg_min_l, q.pvr_mmhg_min_l),
                            (p.hr_bpm, q.hr_bpm),
                            (p.co_l_min, q.co_l_min),
                            (p.map_mmhg, q.map_mmhg),
                            (p.la_pcwp_mmhg, q.la_pcwp_mmhg),
                            (p.pa_mean_mmhg, q.pa_mean_mmhg),
                            (p.hepatic_blood_flow_l_min, q.hepatic_blood_flow_l_min),
                        ] {
                            grid = grid.max(relative(u, v));
                        }
                    }
                    // Independent refinement of the local water/gas/HPV
                    // solver, since host grids can share internal steps.
                    if [1, 6, 12, 24].contains(&hour) {
                        let s = initial.snapshot(hour * HOUR).unwrap();
                        let a = s.stocks;
                        let series = [0.125, 0.0625, 0.03125].map(|h| {
                            let d = m.pulmonary(&s, m.drive.sepsis, h);
                            [
                                a.plasma_volume_l + d.d_water_plasma_l,
                                a.interstitial_volume_l + d.d_water_isf_l,
                                a.extravascular_lung_water_l + d.d_evlw_l,
                                a.pao2_mmhg + d.d_pao2_mmhg,
                                a.paco2_mmhg + d.d_paco2_mmhg,
                                (a.pvr_log + d.pvr_log_delta).exp(),
                            ]
                        });
                        for pair in series.windows(2) {
                            for (x, y) in pair[0].iter().zip(pair[1]) {
                                local = local.max(relative(*x, y));
                            }
                        }
                    }
                }
            }
            println!("{subject:?} host max rel {grid:e} local max rel {local:e}");
            assert!(grid < 0.01 && local < 0.01);
        }
    }

    #[test]
    fn invalid_forcing_is_atomic() {
        for subject in SUBJECTS {
            let mut b = ConservationBusState::reference(subject);
            let base = b;
            for m in [
                ards(f64::NAN),
                ards(0.2),
                ards(1.01),
                sepsis(-0.1),
                sepsis(1.1),
                wedge(-1.),
                wedge(f64::INFINITY),
                Module {
                    drive: LungCirculationDrive {
                        ards: 1.1,
                        ..Default::default()
                    },
                },
            ] {
                let e = ConservationStepEngine::new(&[&m]).unwrap();
                assert!(e.step(&mut b, HOUR).is_err());
                assert_eq!(b, base);
            }
        }
    }

    #[test]
    fn peer_tone_survives_idle_active_and_recovering_pump() {
        struct PeerTone(FluxChannel);
        impl FluxModule for PeerTone {
            fn owner(&self) -> OwnerDomain {
                self.0.owner()
            }
            fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
                let mut d = Transfers::default();
                match self.0 {
                    FluxChannel::Hepatic => d.svr_log_delta = -0.05 * s.dt_h,
                    FluxChannel::Metabolism => d.contractility_log_delta = -0.01 * s.dt_h,
                    _ => unreachable!(),
                }
                Ok(vec![FluxProposal::new(self.0, d, Boundary::default())])
            }
        }
        let liver = PeerTone(FluxChannel::Hepatic);
        let metabolism = PeerTone(FluxChannel::Metabolism);
        for subject in SUBJECTS {
            let start = ConservationBusState::reference(subject);
            let mut control = start;
            let peers = ConservationStepEngine::new(&[&liver, &metabolism]).unwrap();
            for _ in 0..12 {
                peers.step(&mut control, HOUR).unwrap();
            }
            let expected = control.snapshot(0).unwrap().stocks;
            near(expected.svr_log, -0.600);
            for m in [Module::default(), sepsis(0.85)] {
                let mut b = start;
                let e = ConservationStepEngine::new(&[&liver, &metabolism, &m]).unwrap();
                for _ in 0..12 {
                    e.step(&mut b, HOUR).unwrap();
                }
                let a = b.snapshot(0).unwrap().stocks;
                if m.drive.sepsis == 0. {
                    assert_eq!(a.svr_log, expected.svr_log);
                    assert_eq!(a.contractility_log, expected.contractility_log);
                }
                let mut recovery = Module::default();
                let anchor = m.drive.tone_at(12.);
                near(a.svr_log, expected.svr_log + anchor.svr_log);
                near(
                    a.contractility_log,
                    expected.contractility_log + anchor.contractility_log,
                );
                recovery.drive.tone_anchor = anchor;
                let y = advance(&recovery, &mut b, 24).stocks;
                near(
                    y.svr_log,
                    expected.svr_log + anchor.svr_log * (-12_f64).exp(),
                );
                near(
                    y.contractility_log,
                    expected.contractility_log + anchor.contractility_log * (-3_f64).exp(),
                );
            }
        }
    }

    #[test]
    fn systolic_failure_causes_conserved_oedema_without_imposed_wedge() {
        let mut m = Module::default();
        m.drive.basal_contractility_log = 0.45_f64.ln();
        for subject in SUBJECTS {
            let mut b = ConservationBusState::reference(subject);
            let r = b.snapshot(0).unwrap();
            let x = advance(&m, &mut b, 24);
            let a = x.stocks;
            let flow = m.circulation(subject, &a).unwrap();
            assert!(flow.co_l_min < r.derived.co_l_min && flow.la_pcwp_mmhg > 18.);
            let gain = a.extravascular_lung_water_l - r.stocks.extravascular_lung_water_l;
            assert!(gain > 0. && a.pao2_mmhg < r.stocks.pao2_mmhg);
            near(gain, r.stocks.plasma_volume_l - a.plasma_volume_l);
            // Switching from the frozen LA to the new closure must not
            // book the same backward pressure a second time.
            let frozen = b.snapshot(HOUR).unwrap();
            let mut live = frozen;
            live.derived.la_pcwp_mmhg = flow.la_pcwp_mmhg;
            near(
                m.propose(&live).unwrap()[0].delta.d_evlw_l,
                m.propose(&frozen).unwrap()[0].delta.d_evlw_l,
            );
        }
    }

    #[test]
    fn co2_follows_partial_bicarbonate_recovery_despite_high_lactate() {
        for subject in SUBJECTS {
            let mut b = acidotic(subject, 12.);
            let m = Module::default();
            let low = advance(&m, &mut b, 12);
            near(low.stocks.paco2_mmhg, 25.6);
            let restore = Peer(FluxChannel::AcidBase, -10. * low.stocks.ecf_l());
            let x = ConservationStepEngine::new(&[&restore])
                .unwrap()
                .step(&mut b, HOUR)
                .unwrap()
                .snapshot;
            near(x.stocks.hco3_ecf_mmol / x.stocks.ecf_l(), 22.);
            assert!(x.derived.lactate_mmol_l > 2.);
            let e = ConservationStepEngine::new(&[&m]).unwrap();
            let mut last = low.stocks.paco2_mmhg;
            for step in 1..=4 {
                let c = e.step(&mut b, HOUR / 4).unwrap();
                let now = c.snapshot.stocks.paco2_mmhg;
                assert!(now > last && now < 37.6);
                near(now, 37.6 - 12. * (-(step as f64)).exp());
                last = now;
            }
            assert!((advance(&m, &mut b, 5).stocks.paco2_mmhg - 37.6).abs() < 1e-8);
        }
    }
}
