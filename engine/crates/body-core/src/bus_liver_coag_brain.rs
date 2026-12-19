//! Owner 4, adult shadow bus. No writes to the host, PK, or neural state.
//!
//! Use committed plasma concentrations for readouts. Both coagulation and
//! DILI should consume the same hepatic INR. Avoid applying the old peak
//! necrosis INR, albumin decrement, bilirubin accumulation, or bleed again.
//! Keep all fuel transfers with Owner 1. This model does not grade clinical
//! encephalopathy or infer bleeding risk from an INR.
//!
//! Reduced model. Rates of synthetic inhibition, shunt response and neural
//! effects are hypotheses for validation, not patient-specific estimates.
use crate::conservation_bus::*;
use std::f64::consts::LN_2;

/// Constant forcing between host events. Times are hours on the bus clock,
/// except NAC delay, which is measured from the single APAP exposure.
#[derive(Debug, Default, Clone, Copy, PartialEq, serde::Deserialize, serde::Serialize)]
#[serde(default, deny_unknown_fields)]
pub struct LiverCoagBrainDrive {
    /// Host-only exposure conditions at ingestion (alcohol drinks/day, flow mL/min).
    #[serde(skip_deserializing)]
    pub apap_host: Option<(f64, f64)>,
    pub apap_dose_g: f64,
    pub apap_at_h: f64,
    pub nac_delay_h: Option<f64>,
    /// Alternative input for an already computed active necrotic injury
    /// signal (including any rescue). Do not re-simulate the same dose.
    pub necrosis_frac: f64,
    /// Fractional chronic loss of synthetic capacity, not a fibrosis stage.
    pub fibrosis_frac: f64,
    pub portosystemic_shunt_frac: f64,
    pub cirrhosis_at_h: f64,
    pub cbd_obstruction_frac: f64,
    /// Leave false on Stage 0. Enable only when Haemostasis is permitted
    /// to debit bicarbonate, without a duplicate transfer by AcidBase.
    #[serde(skip)]
    pub debit_bicarbonate_on_bleed: bool,
    /// Whole blood lost per hour. Split at bleed onset and cessation.
    pub gi_bleed_l_h: f64,
}

/// Reuse this instance across consecutive proposals. One bounded
/// cursor per subject avoids replaying the dose for each observation.
#[derive(Debug, Default, Clone)]
pub struct Module {
    pub drive: LiverCoagBrainDrive,
    cursors: std::cell::RefCell<[Option<ZonalStepper>; 2]>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EncephalopathyEffect {
    pub cmro2_scale: f64,
    pub cbf_scale: f64,
    pub eeg_alpha_shift_hz: f64,
}

/// Reduced PT model. A fixed initiation interval plus a factor-limited
/// propagation time, normalized at unit activity (assumed ISI 1).
/// This is an activity proxy. A reagent-specific INR needs calibration.
/// Zero activity has no finite clot time and must not become a normal INR.
pub fn hepatic_inr_from_factors(activity: f64) -> Option<f64> {
    if !(0.0..=1.).contains(&activity) || activity == 0. {
        return None;
    }
    let inr = 0.35 + 0.65 / activity;
    inr.is_finite().then_some(inr)
}

/// Buffered ammonia exposure and saturable metabolic depression. The
/// concentration alone cannot determine coma grade (PMID 23293201).
/// The host applies these changes once, after the bus commit.
pub fn encephalopathy_effect(ammonia_umol_l: f64) -> EncephalopathyEffect {
    let excess = (ammonia_umol_l - 65.).max(0.);
    let burden = excess.powi(2) / (70_f64.powi(2) + excess.powi(2));
    EncephalopathyEffect {
        cmro2_scale: 1. - 0.35 * burden,
        cbf_scale: 1. - 0.45 * burden,
        eeg_alpha_shift_hz: -3. * burden,
    }
}

impl LiverCoagBrainDrive {
    pub(crate) fn validate(self) -> Result<(), String> {
        if ![
            self.fibrosis_frac,
            self.portosystemic_shunt_frac,
            self.necrosis_frac,
            self.cbd_obstruction_frac,
        ]
        .iter()
        .all(|v| (0.0..=1.).contains(v))
            || ![self.apap_at_h, self.cirrhosis_at_h, self.gi_bleed_l_h]
                .iter()
                .all(|v| v.is_finite() && *v >= 0.)
            || !(0.0..=60.).contains(&self.apap_dose_g)
            || self
                .nac_delay_h
                .is_some_and(|d| !d.is_finite() || d < 0. || self.apap_dose_g == 0.)
            || (self.apap_dose_g > 0. && self.necrosis_frac > 0.)
        {
            return Err("invalid or duplicate hepatic injury/bleed drive".into());
        }
        Ok(())
    }

    /// NO-mediated addition of splanchnic conductance in parallel with
    /// other beds (PMID 18177931). Only add the difference over this step.
    /// Owner 3 tracks its own tone separately. Book this contribution once.
    pub fn splanchnic_svr_log(self, time_h: f64) -> f64 {
        let age = (time_h - self.cirrhosis_at_h).max(0.);
        let conductance = self.fibrosis_frac.powi(2) * (0.5 + self.portosystemic_shunt_frac);
        -(conductance * -(-age / 12.).exp_m1()).ln_1p()
    }
}

use crate::apap_zonal::ZonalStepper;

impl Module {
    pub fn new(drive: LiverCoagBrainDrive) -> Self {
        Self {
            drive,
            ..Self::default()
        }
    }

    // Memoize only deterministic, complete grid points. Rewinds (including
    // rejected proposals) and changes of exposure can always replay cold.
    // No cache data enters a checkpoint or affects the answer.
    fn injury(&self, subject: Subject, time_h: f64) -> f64 {
        let d = self.drive;
        let age = time_h - d.apap_at_h;
        if d.apap_dose_g == 0. || age <= 0. {
            return d.necrosis_frac;
        }
        let at = age.min(720.);
        let mut cursors = self.cursors.borrow_mut();
        let slot = &mut cursors[usize::from(subject == Subject::MaleRef)];
        let host = d.apap_host.unwrap_or((0., 1450.));
        if slot.as_ref().is_none_or(|c| !c.can_resume(d.apap_dose_g, d.nac_delay_h, host, at)) {
            *slot = Some(ZonalStepper::new(d.apap_dose_g, d.nac_delay_h, subject == Subject::MaleRef, host));
        }
        let loss = slot.as_mut().unwrap().at(at).z[2].loss;
        loss * (-(age - at) / 240.).exp()
    }
}

// Integrate the same first-order kinetics repeatedly on a local grid.
fn exposure(rate: f64, h: f64) -> f64 {
    -(-rate * h).exp_m1() / rate
}

// Express removal relative to basal production. This preserves exact
// equilibrium even when (input / reference) * reference rounds differently.
fn solute_turnover(mass: f64, reference: f64, input: f64, clearance_ratio: f64, h: f64) -> f64 {
    let rate = input / reference * clearance_ratio;
    let net = input * (1. - (mass / reference) * clearance_ratio);
    if rate == 0. {
        net * h
    } else {
        net * (-(-rate * h).exp_m1() / rate)
    }
}

struct HepaticPools {
    reserve: f64,
    factors: f64,
    albumin: f64,
    ammonia: f64,
    bilirubin: f64,
    plasma: f64,
    albumin_loss: f64,
}

impl HepaticPools {
    fn lose_plasma(&mut self, litres: f64) {
        let fraction = litres / self.plasma;
        let albumin = self.albumin * fraction;
        self.albumin_loss += albumin;
        self.albumin -= albumin;
        self.ammonia *= 1. - fraction;
        self.bilirubin *= 1. - fraction;
        self.plasma -= litres;
    }

    // Midpoint reserve drives finite-rate production and removal. Integrate
    // fast solutes locally without a second global clock or mutable history.
    fn advance(&mut self, s: &CompartmentSnapshot, module: &Module, loss_l: f64, shared: bool, synthesis: f64) {
        let d = module.drive;
        let r = CompartmentState::reference(s.subject);
        let tissue_reference = if shared { albumin::resting_tissue(&r) } else { 0. };
        let tissue_delta = if shared { s.stocks.albumin_isf_delta_g } else { 0. };
        let mut t = s.time_h;
        let end = t + s.dt_h;
        while t < end {
            let mut next = (t + 1.).min(end);
            for edge in [
                d.apap_at_h,
                d.apap_at_h + d.nac_delay_h.unwrap_or(f64::INFINITY),
                d.cirrhosis_at_h,
            ] {
                if edge > t {
                    next = next.min(edge);
                }
            }
            let duration = next - t;
            let injury = module.injury(s.subject, t + 0.5 * duration);
            let (fibrosis, shunt) = if t >= d.cirrhosis_at_h {
                (d.fibrosis_frac, d.portosystemic_shunt_frac)
            } else {
                (0., 0.)
            };

            // Chronic functional ceiling. The host supplies established
            // fibrosis, not de novo scar growth. Pericentral necrosis is an
            // injury signal driving reversible synthetic shutdown, not a
            // direct estimate of the fraction of the whole liver destroyed.
            // Injury and repair times use the 12/240 h zonal timescales.
            let ceiling = 1. - fibrosis;
            let adjustment = if self.reserve > ceiling {
                1. / 12.
            } else {
                1. / 240.
            };
            // A focal pericentral loss is not a whole-liver synthesis deficit.
            // Model propagation to functional shutdown as injured fraction times
            // fractional exhaustion of local spare capacity (a reduced heuristic).
            // Do not alter zonal chemistry or reapply NAC in this transduction.
            let shutdown = if d.apap_dose_g > 0. && t >= d.apap_at_h {
                injury * injury
            } else {
                // necrosis_frac is already a functional injury signal.
                injury
            };
            let reserve_rate = adjustment + shutdown / 12.;
            let n = (duration * 4.).ceil() as usize;
            let h = duration / n as f64;
            let half_loss = 0.5 * loss_l * (h / s.dt_h);
            let half = exposure(reserve_rate, h * 0.5);
            let full = exposure(reserve_rate, h);
            // PT-sensitive composite VII/II/IX/X and albumin (PMID 3168209).
            let kf = LN_2 / 12.;
            let ka = ALBUMIN_TURNOVER;
            let factor = exposure(kf, h);
            let albumin = exposure(ka, h);
            for _ in 0..n {
                // Symmetric split of circulating loss and local chemistry.
                if half_loss > 0. {
                    self.lose_plasma(half_loss);
                }
                let net = adjustment * ceiling - reserve_rate * self.reserve;
                let mid = self.reserve + net * half;
                self.reserve += net * full;
                self.factors += (kf * mid - kf * self.factors) * factor;
                // The existing half-time applies to the exchangeable mass.
                // Net synthesis enters the plasma. The separate reversible
                // redistribution cannot create or remove whole-body albumin.
                // Multiply production only, never destruction, exchange,
                // clotting-factor turnover or the hepatic reserve itself.
                let mid = mid * synthesis;
                let tissue = tissue_reference * (mid - 1.) - tissue_delta;
                self.albumin += (ka * r.albumin_plasma_g * mid - ka * self.albumin + ka * tissue) * albumin;

                // Basal inputs from biliary_and_hepatic_detox (umol/min).
                // Reference clearance = production / reference concentration.
                // Assumed 5% non-hepatic disposal by muscle. No separate
                // renal ammonia debit, glucose or urea mass on this bus.
                let gut = 12. * 60.;
                let urea_capacity = mid * (1. - shunt);
                let dilution = r.plasma_volume_l / self.plasma;
                self.ammonia += solute_turnover(
                    self.ammonia,
                    r.ammonia_plasma_umol,
                    gut,
                    dilution * (0.05 + 0.95 * urea_capacity),
                    h,
                );
                self.bilirubin += solute_turnover(
                    self.bilirubin,
                    r.bilirubin_plasma_umol,
                    0.35 * 60.,
                    dilution * mid * (1. - d.cbd_obstruction_frac),
                    h,
                );
                if half_loss > 0. {
                    self.lose_plasma(half_loss);
                }
            }
            t = next;
        }
    }
}

const ALBUMIN_TURNOVER: f64 = LN_2 / (19. * 24.);

// A blood withdrawal can be the only intervention. Keep the same slow
// endogenous turnover without starting a second hepatic injury protocol.
pub(crate) fn background_albumin(s: &CompartmentSnapshot, synthesis: f64) -> Option<FluxProposal> {
    let a = &s.stocks;
    let r = CompartmentState::reference(s.subject);
    let deficit = (r.albumin_plasma_g - a.albumin_plasma_g) - a.albumin_isf_delta_g;
    if deficit == 0. && a.hepatic_synthetic_reserve == 1. && synthesis == 1. {
        return None;
    }
    let target = (r.albumin_plasma_g + albumin::resting_tissue(&r))
        * (a.hepatic_synthetic_reserve * synthesis - 1.) + deficit;
    let net = target * -(-ALBUMIN_TURNOVER * s.dt_h).exp_m1();
    Some(FluxProposal::new(FluxChannel::Hepatic,
        Transfers { d_albumin_g: net, ..Default::default() },
        Boundary { albumin_g: net, ..Default::default() }))
}

impl FluxModule for Module {
    fn owner(&self) -> OwnerDomain {
        OwnerDomain::LiverCoagBrain
    }
    fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
        self.with_albumin(s, false, 1.)
    }
}

impl Module {
    pub(crate) fn with_albumin(&self, s: &CompartmentSnapshot, shared: bool, synthesis: f64) -> Result<Vec<FluxProposal>, String> {
        let d = self.drive;
        d.validate()?;
        if !s.dt_h.is_finite() || s.dt_h < 0. {
            return Err("invalid hepatic interval".into());
        }
        if s.dt_h == 0. {
            return Ok(Vec::new());
        }
        let a = s.stocks;
        let blood = a.plasma_volume_l + a.rbc_volume_l;
        let loss = d.gi_bleed_l_h * s.dt_h;
        if loss >= blood {
            return Err("GI bleed exhausts circulating volume; split at intervention".into());
        }
        let rbc = loss * s.derived.hematocrit_frac;
        let plasma = loss - rbc;
        let mut p = HepaticPools {
            reserve: a.hepatic_synthetic_reserve,
            factors: a.clotting_factors_2_7_9_10_frac,
            ammonia: a.ammonia_plasma_umol,
            bilirubin: a.bilirubin_plasma_umol,
            albumin: a.albumin_plasma_g,
            plasma: a.plasma_volume_l,
            albumin_loss: 0.,
        };
        p.advance(s, self, plasma, shared, synthesis);

        // Hepatic is the sole available channel for bilirubin and the
        // domain's ammonia, including their advective departure in plasma.
        // Recover albumin chemistry separately from haemorrhage below.
        let hepatic = Transfers {
            d_hepatic_reserve: p.reserve - a.hepatic_synthetic_reserve,
            d_ammonia_umol: p.ammonia - a.ammonia_plasma_umol,
            d_bilirubin_umol: p.bilirubin - a.bilirubin_plasma_umol,
            d_albumin_g: p.albumin - a.albumin_plasma_g + p.albumin_loss,
            svr_log_delta: d.splanchnic_svr_log(s.time_h + s.dt_h) - d.splanchnic_svr_log(s.time_h),
            ..Default::default()
        };
        let chemistry = Boundary {
            albumin_g: hepatic.d_albumin_g,
            ammonia_umol: hepatic.d_ammonia_umol,
            bilirubin_umol: hepatic.d_bilirubin_umol,
            ..Default::default()
        };
        // Proportional ECF loss leaves salt concentrations unchanged.
        // Packed erythrocytes have a distinct ledger, never a second water debit.
        let fraction = plasma / a.ecf_l();
        let bleed = Boundary {
            water_l: -plasma,
            rbc_l: -rbc,
            albumin_g: -p.albumin_loss,
            sodium_mmol: -fraction * a.sodium_ecf_mmol,
            potassium_mmol: -fraction * a.potassium_ecf_mmol,
            chloride_mmol: -fraction * a.chloride_ecf_mmol,
            bicarbonate_mmol: if d.debit_bicarbonate_on_bleed {
                -fraction * a.hco3_ecf_mmol
            } else {
                0.
            },
            ..Default::default()
        };
        let haemostasis = Transfers {
            d_clotting_factor_frac: p.factors - a.clotting_factors_2_7_9_10_frac,
            d_water_plasma_l: bleed.water_l,
            d_rbc_l: bleed.rbc_l,
            d_na_ecf_mmol: bleed.sodium_mmol,
            d_k_ecf_mmol: bleed.potassium_mmol,
            d_cl_ecf_mmol: bleed.chloride_mmol,
            d_hco3_ecf_mmol: bleed.bicarbonate_mmol,
            d_albumin_g: bleed.albumin_g,
            ..Default::default()
        };
        Ok(vec![
            FluxProposal::new(FluxChannel::Hepatic, hepatic, chemistry),
            FluxProposal::new(FluxChannel::Haemostasis, haemostasis, bleed),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const H: u64 = 3_600_000_000;
    const SUBJECTS: [Subject; 2] = [Subject::FemaleRef, Subject::MaleRef];

    fn apap(nac_delay_h: Option<f64>) -> Module {
        Module::new(LiverCoagBrainDrive {
            apap_dose_g: 25.,
            nac_delay_h,
            ..Default::default()
        })
    }
    fn chronic(fibrosis_frac: f64, portosystemic_shunt_frac: f64) -> Module {
        Module::new(LiverCoagBrainDrive {
            fibrosis_frac,
            portosystemic_shunt_frac,
            ..Default::default()
        })
    }
    fn obstruction(cbd_obstruction_frac: f64) -> Module {
        Module::new(LiverCoagBrainDrive {
            cbd_obstruction_frac,
            ..Default::default()
        })
    }
    fn residual(c: Commit) -> f64 {
        let a = c.audit;
        a.max_volume_balance_residual
            .max(a.max_mass_balance_residual)
            .max(a.max_ion_balance_residual)
    }
    fn near(x: f64, y: f64) {
        assert!((x - y).abs() < 1e-12, "{x} vs {y}");
    }
    fn nh(a: CompartmentState) -> f64 {
        a.ammonia_plasma_umol / a.plasma_volume_l
    }
    fn bili(a: CompartmentState) -> f64 {
        a.bilirubin_plasma_umol / a.plasma_volume_l
    }
    fn inr(a: CompartmentState) -> f64 {
        hepatic_inr_from_factors(a.clotting_factors_2_7_9_10_frac).unwrap()
    }
    fn advance(m: &Module, b: &mut ConservationBusState, n: u64) -> CompartmentSnapshot {
        let e = ConservationStepEngine::new(&[m]).unwrap();
        for _ in 0..n {
            assert!(residual(e.step(b, H).unwrap()) < 1e-12);
        }
        b.snapshot(0).unwrap()
    }

    #[test]
    fn resting_fixture_and_compensation() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../../../tools/fixtures/r2_conservation_bus_fixtures.json"
        ))
        .unwrap();
        for (i, subject) in SUBJECTS.into_iter().enumerate() {
            let mut b = ConservationBusState::reference(subject);
            let r = b.snapshot(H).unwrap();
            let initial = &fixture["cases"][i]["initial"];
            let snap = serde_json::to_value(probe_v1(r)).unwrap();
            // The immutable v1 wire excludes ketoanions. Independently
            // verify the live SID debits them, at the original tolerance.
            near(
                r.derived.strong_ion_diff_meq_l,
                initial["derived"]["strong_ion_diff_meq_l"]
                    .as_f64()
                    .unwrap()
                    - r.stocks.ketone_ecf_mmol / r.stocks.ecf_l(),
            );
            assert_eq!(snap["subject"], initial["subject"]);
            for group in ["stocks", "derived", "pk"] {
                for (key, v) in snap[group].as_object().unwrap() {
                    near(v.as_f64().unwrap(), initial[group][key].as_f64().unwrap());
                }
            }
            for _ in 1..=72 {
                let x = advance(&Module::default(), &mut b, 1);
                assert_eq!(x.stocks, r.stocks);
                assert_eq!(x.derived, r.derived);
            }
            let x = advance(&chronic(0.2, 0.1), &mut b, 72);
            assert!(nh(x.stocks) > 30. && nh(x.stocks) < 65.);
            let effect = encephalopathy_effect(nh(x.stocks));
            assert_eq!(effect, encephalopathy_effect(30.));
            assert_eq!(effect.cmro2_scale, 1.);
            assert_eq!(effect.cbf_scale, 1.);
            assert_eq!(effect.eeg_alpha_shift_hz, 0.);
            println!(
                "{subject:?} 72h rest exact, compensated NH3 {:.3}",
                nh(x.stocks)
            );
        }
    }

    #[test]
    fn progressive_apap_lag_and_causal_rescue() {
        for subject in SUBJECTS {
            let mut b = ConservationBusState::reference(subject);
            let mut early = b;
            let mut late = b;
            let r = b.snapshot(0).unwrap().stocks;
            let mut prev = r;
            for t in 1..=72 {
                let x = advance(&apap(None), &mut b, 1);
                let a = x.stocks;
                let n = advance(&apap(Some(4.)), &mut early, 1).stocks;
                let l = advance(&apap(Some(12.)), &mut late, 1).stocks;
                if t <= 4 {
                    assert_eq!(a, n);
                }
                if t <= 12 {
                    assert_eq!(a, l);
                }
                near(x.pk.cl_hepatic_scale, a.hepatic_synthetic_reserve);
                if [12, 24, 48, 72].contains(&t) {
                    assert!(a.hepatic_synthetic_reserve < prev.hepatic_synthetic_reserve);
                    assert!(a.clotting_factors_2_7_9_10_frac > a.hepatic_synthetic_reserve);
                    assert!(inr(a) > inr(prev) && inr(n) < inr(a));
                    assert!(nh(a) > nh(prev) && nh(n) < nh(a));
                    assert!(bili(a) > bili(prev));
                    assert!(
                        a.albumin_plasma_g / r.albumin_plasma_g > a.clotting_factors_2_7_9_10_frac
                    );
                    println!("{subject:?} APAP {t}h reserve {:.6} factor {:.6} INR {:.5} NH3 {:.4} bili {:.4} early INR {:.5} NH3 {:.4} late INR {:.5}",
                        a.hepatic_synthetic_reserve,a.clotting_factors_2_7_9_10_frac,inr(a),nh(a),bili(a),inr(n),nh(n),inr(l));
                    prev = a;
                }
                if t == 72 {
                    assert!((100.0..=240.).contains(&nh(a)) && inr(a) > 1.5);
                    assert!(inr(n) < inr(l) && inr(l) < inr(a) && nh(n) < 65.);
                }
            }
        }
    }

    #[test]
    fn obstruction_kinetics_and_reopening() {
        for subject in SUBJECTS {
            let mut b = ConservationBusState::reference(subject);
            let mut blocked = b;
            let r = b.snapshot(0).unwrap().stocks;
            let x = advance(&obstruction(0.7), &mut b, 24).stocks;
            assert!(bili(x) > bili(r) && bili(x) < bili(r) / 0.3);
            near(x.ammonia_plasma_umol, r.ammonia_plasma_umol);
            near(inr(x), 1.);
            let full = advance(&obstruction(1.), &mut blocked, 24).stocks;
            near(
                full.bilirubin_plasma_umol - r.bilirubin_plasma_umol,
                0.35 * 60. * 24.,
            );
            let y = advance(&Module::default(), &mut b, 24).stocks;
            assert!((bili(y) - bili(r)).abs() < 1e-6);
            println!(
                "{subject:?} 70% CBD bilirubin {:.4} -> {:.4} -> {:.4}",
                bili(r),
                bili(x),
                bili(y)
            );
        }
    }

    #[test]
    fn shunt_brain_and_slow_albumin() {
        for subject in SUBJECTS {
            let m = chronic(0.65, 0.6);
            let mut b = ConservationBusState::reference(subject);
            let mut control = b;
            let r = b.snapshot(0).unwrap();
            let mut last = r;
            for t in [1, 6, 24, 72] {
                let x = advance(&m, &mut b, t - last.time_h as u64);
                assert!(x.derived.svr_mmhg_min_l < last.derived.svr_mmhg_min_l);
                assert!(
                    x.derived.map_mmhg < last.derived.map_mmhg
                        && x.derived.co_l_min > last.derived.co_l_min
                );
                assert!(x.stocks.albumin_plasma_g < last.stocks.albumin_plasma_g);
                near(x.stocks.svr_log, m.drive.splanchnic_svr_log(x.time_h));
                last = x;
            }
            let no_shunt = advance(&chronic(0.65, 0.), &mut control, 72);
            assert!(
                nh(last.stocks) > nh(no_shunt.stocks) && (100.0..=240.).contains(&nh(last.stocks))
            );
            let brain = encephalopathy_effect(nh(last.stocks));
            assert!(
                brain.cmro2_scale < 1.
                    && brain.cbf_scale < 1.
                    && (-3.0..=-0.5).contains(&brain.eeg_alpha_shift_hz)
            );
            let chronic = advance(&m, &mut b, 19 * 24 - 72);
            assert!(chronic.derived.plasma_albumin_g_dl < last.derived.plasma_albumin_g_dl);
            let albumin_ratio = chronic.stocks.albumin_plasma_g / r.stocks.albumin_plasma_g;
            assert!((0.675..0.70).contains(&albumin_ratio));
            println!("{subject:?} 72h SVR {:.3}->{:.3} MAP {:.3}->{:.3} NH3 {:.3} CMRO2 {:.4} CBF {:.4} EEG {:.4} albumin g/dL {:.3}->{:.3} (19d {:.3})",
                r.derived.svr_mmhg_min_l,last.derived.svr_mmhg_min_l,r.derived.map_mmhg,last.derived.map_mmhg,nh(last.stocks),
                brain.cmro2_scale,brain.cbf_scale,brain.eeg_alpha_shift_hz,r.derived.plasma_albumin_g_dl,last.derived.plasma_albumin_g_dl,chronic.derived.plasma_albumin_g_dl);
        }
    }

    #[test]
    fn whole_blood_debit_and_channel_permissions() {
        for subject in SUBJECTS {
            let mut b = ConservationBusState::reference(subject);
            let s = b.snapshot(H).unwrap();
            let a = s.stocks;
            let mut m = Module::default();
            m.drive.gi_bleed_l_h = 0.75;
            let proposed = m.propose(&s).unwrap();
            assert_eq!(proposed.len(), 2);
            assert_eq!(proposed[0].channel, FluxChannel::Hepatic);
            assert_eq!(proposed[1].channel, FluxChannel::Haemostasis);
            let c = ConservationStepEngine::new(&[&m])
                .unwrap()
                .step(&mut b, H)
                .unwrap();
            assert!(residual(c) < 1e-12);
            let y = c.snapshot.stocks;
            let plasma = 0.75 * (1. - s.derived.hematocrit_frac);
            let red = 0.75 - plasma;
            let ledger = c.audit.boundary;
            near(a.rbc_volume_l - y.rbc_volume_l, red);
            near(a.plasma_volume_l - y.plasma_volume_l, plasma);
            near(ledger.rbc_l, -red);
            near(ledger.water_l, -plasma);
            near(ledger.sodium_mmol, -140. * plasma);
            near(ledger.potassium_mmol, -4.2 * plasma);
            near(ledger.chloride_mmol, -104. * plasma);
            near(ledger.albumin_g, y.albumin_plasma_g - a.albumin_plasma_g);
            near(
                proposed[1].delta.d_albumin_g,
                -proposed[1].boundary.albumin_g.abs(),
            );
            near(a.sodium_ecf_mmol - y.sodium_ecf_mmol, 140. * plasma);
            near(a.potassium_ecf_mmol - y.potassium_ecf_mmol, 4.2 * plasma);
            near(a.chloride_ecf_mmol - y.chloride_ecf_mmol, 104. * plasma);
            near(
                c.snapshot.derived.hematocrit_frac,
                s.derived.hematocrit_frac,
            );
            assert!((ledger.albumin_g + 43. * plasma).abs() < 0.02);
            let mut stress = chronic(0.65, 0.6);
            stress.drive.gi_bleed_l_h = 0.1;
            stress.drive.necrosis_frac = 0.75;
            let z = advance(&stress, &mut b, 2).stocks;
            for (x, y) in [
                (z.glucose_ecf_mmol, a.glucose_ecf_mmol),
                (z.liver_glycogen_mmol, a.liver_glycogen_mmol),
                (z.muscle_glycogen_mmol, a.muscle_glycogen_mmol),
                (z.ketone_ecf_mmol, a.ketone_ecf_mmol),
                (z.lactate_ecf_mmol, a.lactate_ecf_mmol),
                (z.nefa_ecf_mmol, a.nefa_ecf_mmol),
            ] {
                assert_eq!(x, y);
            }
            println!(
                "{subject:?} bleed plasma {plasma:.4} RBC {red:.4} net albumin {:.6} residual {:e}",
                ledger.albumin_g,
                residual(c)
            );
        }
    }

    // Nonzero concurrent proposals on shared plasma, plus an independent
    // acid load. No peer is allowed to see this owner's provisional state.
    struct Peer(FluxChannel);
    impl FluxModule for Peer {
        fn owner(&self) -> OwnerDomain {
            self.0.owner()
        }
        fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
            let mut d = Transfers::default();
            let mut b = Boundary::default();
            match self.0 {
                FluxChannel::AcidBase => {
                    b.bicarbonate_mmol = -0.001 * s.stocks.hco3_ecf_mmol * s.dt_h;
                    d.d_hco3_ecf_mmol = b.bicarbonate_mmol;
                }
                FluxChannel::Fluid => {
                    d.d_water_plasma_l = 0.0001 * s.stocks.interstitial_volume_l * s.dt_h;
                    d.d_water_isf_l = -d.d_water_plasma_l;
                }
                FluxChannel::Pulmonary => {
                    d.d_evlw_l = 0.0001 * s.stocks.plasma_volume_l * s.dt_h;
                    d.d_water_plasma_l = -d.d_evlw_l;
                }
                _ => unreachable!(),
            }
            Ok(vec![FluxProposal::new(self.0, d, b)])
        }
    }
    fn save(b: ConservationBusState) -> ConservationBusState {
        serde_json::from_slice(&serde_json::to_vec(&b).unwrap()).unwrap()
    }
    #[test]
    fn four_domain_orders_and_fractional_replay() {
        use FluxExecutionOrder::{Canonical, Reversed, Shuffled};
        let mut m = chronic(0.65, 0.6);
        m.drive.necrosis_frac = 0.12;
        m.drive.cbd_obstruction_frac = 0.7;
        m.drive.gi_bleed_l_h = 0.01;
        let fluid = Peer(FluxChannel::Fluid);
        let gas = Peer(FluxChannel::Pulmonary);
        let acid = Peer(FluxChannel::AcidBase);
        let e = ConservationStepEngine::new(&[&m, &fluid, &gas, &acid]).unwrap();
        for subject in SUBJECTS {
            let start = ConservationBusState::reference(subject);
            let a = start.snapshot(0).unwrap().stocks;
            let mut b = start;
            let mut ledger = [0.; 9];
            let mut worst: f64 = 0.;
            let mut checkpoints = Vec::new();
            for _ in 0..72 {
                let c = e.step(&mut b, H).unwrap();
                worst = worst.max(residual(c));
                let u = c.audit.boundary;
                for (sum, x) in ledger.iter_mut().zip([
                    u.water_l,
                    u.rbc_l,
                    u.albumin_g,
                    u.ammonia_umol,
                    u.bilirubin_umol,
                    u.sodium_mmol,
                    u.potassium_mmol,
                    u.chloride_mmol,
                    u.bicarbonate_mmol,
                ]) {
                    *sum += x;
                }
                checkpoints.push(b);
            }
            let y = b.snapshot(0).unwrap().stocks;
            let actual = [
                y.ecf_l() - a.ecf_l(),
                y.rbc_volume_l - a.rbc_volume_l,
                y.albumin_plasma_g - a.albumin_plasma_g,
                y.ammonia_plasma_umol - a.ammonia_plasma_umol,
                y.bilirubin_plasma_umol - a.bilirubin_plasma_umol,
                y.sodium_ecf_mmol - a.sodium_ecf_mmol,
                y.potassium_ecf_mmol - a.potassium_ecf_mmol,
                y.chloride_ecf_mmol - a.chloride_ecf_mmol,
                y.hco3_ecf_mmol - a.hco3_ecf_mmol,
            ];
            for (x, y) in actual.into_iter().zip(ledger) {
                worst = worst.max((x - y).abs());
            }
            near(ledger[0] + ledger[1], -0.72);
            for order in [
                Canonical,
                Reversed,
                Shuffled(21),
                Shuffled(77),
                Shuffled(123456),
            ] {
                let mut anchor = start;
                // Stage 0 preview convention. Persist the last full hour,
                // never change the physics grid to resume from a preview.
                for at in [
                    1_234_567,
                    H + 123,
                    6 * H,
                    12 * H,
                    24 * H,
                    30 * H + H / 3,
                    48 * H,
                    72 * H,
                ] {
                    while anchor.elapsed_us() + H <= at {
                        let c = e.step_in_order(&mut anchor, H, order).unwrap();
                        worst = worst.max(residual(c));
                        assert_eq!(anchor, checkpoints[(anchor.elapsed_us() / H - 1) as usize]);
                    }
                    let mut preview = anchor;
                    let delta = at - anchor.elapsed_us();
                    let c = e.step_in_order(&mut preview, delta, order).unwrap();
                    worst = worst.max(residual(c));
                    assert_eq!(preview.elapsed_us(), at);
                    anchor = save(anchor);
                    let mut repeat = anchor;
                    e.step(&mut repeat, delta).unwrap();
                    assert_eq!(repeat, save(preview));
                }
                assert_eq!(anchor, b);
            }
            println!("{subject:?} 5 orders exact, 72h max residual {worst:e}");
            assert!(worst < 1e-12);
        }
    }

    fn outputs(x: CompartmentSnapshot) -> [f64; 16] {
        let a = x.stocks;
        let effect = encephalopathy_effect(nh(a));
        [
            a.hepatic_synthetic_reserve,
            a.clotting_factors_2_7_9_10_frac,
            inr(a),
            a.albumin_plasma_g,
            nh(a),
            bili(a),
            a.plasma_volume_l,
            a.rbc_volume_l,
            a.sodium_ecf_mmol,
            a.potassium_ecf_mmol,
            a.chloride_ecf_mmol,
            x.derived.svr_mmhg_min_l,
            x.derived.map_mmhg,
            effect.cmro2_scale,
            effect.cbf_scale,
            10. + effect.eeg_alpha_shift_hz,
        ]
    }
    #[test]
    fn refine_injury_rescue_obstruction_and_bleed() {
        for subject in SUBJECTS {
            let mut worst = [0_f64; 2];
            let mut bleed = chronic(0.65, 0.6);
            bleed.drive.gi_bleed_l_h = 0.375;
            for m in [
                apap(None),
                apap(Some(4.)),
                apap(Some(12.)),
                chronic(0.65, 0.6),
                chronic(0.2, 0.1),
                obstruction(0.7),
                bleed,
            ] {
                let mut states = [ConservationBusState::reference(subject); 3];
                let e = ConservationStepEngine::new(&[&m]).unwrap();
                let hours = if m.drive.gi_bleed_l_h > 0. { 2 } else { 72 };
                for _ in 0..hours {
                    for (k, b) in states.iter_mut().enumerate() {
                        for _ in 0..(1 << k) {
                            assert!(residual(e.step(b, H >> k).unwrap()) < 1e-12);
                        }
                    }
                    let values = states.map(|b| outputs(b.snapshot(0).unwrap()));
                    for (i, pair) in values.windows(2).enumerate() {
                        for (x, y) in pair[0].iter().zip(pair[1]) {
                            assert!(x.is_finite() && y > 0.);
                            worst[i] = worst[i].max((x - y).abs() / y);
                        }
                    }
                }
            }
            println!("{subject:?} 1h vs 0.5h vs 0.25h max relative {worst:?}");
            assert!(worst[1] < worst[0] && worst[0] < 0.01);
        }
    }

    #[test]
    fn event_prefix_and_invalid_forcing() {
        assert_eq!(hepatic_inr_from_factors(0.), None);
        assert_eq!(hepatic_inr_from_factors(f64::NAN), None);
        assert!(encephalopathy_effect(100.).eeg_alpha_shift_hz < -0.5);
        assert!(encephalopathy_effect(200.).eeg_alpha_shift_hz < -2.);
        for subject in SUBJECTS {
            let base = ConservationBusState::reference(subject);
            let mut b = base;
            let mut future = apap(Some(4.));
            future.drive.apap_at_h = 6.25;
            future.drive.cirrhosis_at_h = 7.;
            future.drive.fibrosis_frac = 0.6;
            future.drive.portosystemic_shunt_frac = 0.4;
            let e = ConservationStepEngine::new(&[&future]).unwrap();
            let c = e.step(&mut b, 6 * H + H / 4).unwrap();
            assert_eq!(c.snapshot.stocks, base.snapshot(0).unwrap().stocks);
            let mut split = b;
            e.step(&mut b, 6 * H).unwrap();
            e.step(&mut split, 3 * H / 4).unwrap();
            e.step(&mut split, 3 * H + H / 4).unwrap();
            e.step(&mut split, 2 * H).unwrap();
            for (x, y) in outputs(b.snapshot(0).unwrap())
                .into_iter()
                .zip(outputs(split.snapshot(0).unwrap()))
            {
                near(x, y);
            }
            let mut excessive = Module::default();
            excessive.drive.gi_bleed_l_h = 10.;
            let mut duplicate = apap(None);
            duplicate.drive.necrosis_frac = 0.3;
            for m in [
                excessive,
                duplicate,
                obstruction(1.1),
                apap(Some(-1.)),
                chronic(-0.1, 0.),
                chronic(0., f64::NAN),
            ] {
                let before = b;
                assert!(ConservationStepEngine::new(&[&m])
                    .unwrap()
                    .step(&mut b, H)
                    .is_err());
                assert_eq!(before, b);
            }
        }
    }

    #[test]
    fn zonal_cursor_matches_full_replay_for_both_subjects_and_rewinds() {
        let mut m = apap(None);
        for (dose, nac) in [
            (25., None),
            (25., Some(4.)),
            (25., Some(9.37)),
            (32., Some(9.37)),
            (8., Some(72.41)),
        ] {
            m.drive.apap_dose_g = dose;
            m.drive.nac_delay_h = nac;
            for age in [
                0.03_f64, 0.125, 4., 9.37, 12., 24., 48., 71.99, 72., 72.41, 72.5, 456., 720.,
                805., 12.33, 48., 456.,
            ] {
                for subject in SUBJECTS {
                    let expected = crate::apap_zonal::simulate(
                        dose,
                        age.min(720.),
                        nac,
                        subject == Subject::MaleRef,
                        0.,
                        1450.,
                    );
                    let tail = (-(age - expected.hours) / 240.).exp();
                    assert_eq!(
                        m.injury(subject, age),
                        expected.z[2].loss * tail,
                        "{subject:?} {dose}g {nac:?} {age}h"
                    );
                }
            }
        }
    }

    #[test]
    fn apap_cold_checkpoint_and_fractional_preview_match_one_pass() {
        for subject in SUBJECTS {
            for delay in [None, Some(4.), Some(11.37)] {
                let initial = ConservationBusState::reference(subject);
                let mut one = initial;
                let m = apap(delay);
                let e = ConservationStepEngine::new(&[&m]).unwrap();
                // Hold the bus commit grid fixed. One 456 h transfer has
                // different final rounding than 456 compensated hourly commits.
                let mut anchor = initial;
                let mut resumed = apap(delay);
                for hour in 1..=456 {
                    e.step(&mut one, H).unwrap();
                    let c = ConservationStepEngine::new(&[&resumed])
                        .unwrap()
                        .step(&mut anchor, H)
                        .unwrap();
                    assert_eq!(one, anchor);
                    assert!(residual(c) < 1e-12);
                    if [6, 12, 24, 48, 72, 120].contains(&hour) {
                        let mut preview = anchor;
                        ConservationStepEngine::new(&[&resumed])
                            .unwrap()
                            .step(&mut preview, H / 3)
                            .unwrap();
                        let mut cold = save(anchor);
                        let fresh = apap(delay);
                        ConservationStepEngine::new(&[&fresh])
                            .unwrap()
                            .step(&mut cold, H / 3)
                            .unwrap();
                        assert_eq!(cold, preview);
                        anchor = save(anchor);
                        resumed = apap(delay);
                    }
                }
                assert_eq!(one, anchor);
            }
        }
    }

    #[test]
    fn opt_in_bleed_books_proportional_bicarbonate() {
        for subject in SUBJECTS {
            let state = ConservationBusState::reference(subject);
            let s = state.snapshot(H).unwrap();
            let mut m = Module::default();
            m.drive.gi_bleed_l_h = 0.75;
            assert!(!m.drive.debit_bicarbonate_on_bleed);
            assert_eq!(m.propose(&s).unwrap()[1].delta.d_hco3_ecf_mmol, 0.);
            m.drive.debit_bicarbonate_on_bleed = true;
            // Check the integrated permission and both signed legs as well as
            // the proposal. Other renal/respiratory transfers are held at zero.
            let mut actual = state;
            let committed = ConservationStepEngine::new(&[&m])
                .unwrap()
                .step(&mut actual, H)
                .unwrap();
            let blood = committed.snapshot.stocks;
            near(blood.hco3_ecf_mmol / blood.ecf_l(), 24.);
            near(
                committed.snapshot.derived.arterial_ph,
                s.derived.arterial_ph,
            );
            near(
                s.stocks.plasma_volume_l + s.stocks.rbc_volume_l
                    - blood.rbc_volume_l
                    - blood.plasma_volume_l,
                0.75,
            );
            let p = m.propose(&s).unwrap()[1];
            assert_eq!(p.channel, FluxChannel::Haemostasis);
            let b = p.boundary.bicarbonate_mmol;
            let after = s.stocks.hco3_ecf_mmol + p.delta.d_hco3_ecf_mmol;
            assert!((b + 24. * 0.75 * (1. - s.derived.hematocrit_frac)).abs() < 1e-13);
            assert!((after - s.stocks.hco3_ecf_mmol - b).abs() < 1e-13);
            let hco3 = after / (s.stocks.ecf_l() + p.delta.d_water_plasma_l);
            near(hco3, 24.);
            near(
                6.1 + (hco3 / (0.03 * s.stocks.paco2_mmhg)).log10(),
                s.derived.arterial_ph,
            );
        }
    }
}

/// Background N processing sees the same left-edge reserve and portosystemic
/// diversion as liver injury. The pre-existing gut-ammonia exchange remains
/// an independently reported external N boundary.
pub(crate) fn nitrogen_rates(s: &CompartmentSnapshot, shunt: f64) -> (f64, f64) {
    let r = CompartmentState::reference(s.subject);
    let x = &s.stocks;
    let alpha = x.glucagon_plasma_pmol / ((93. / 3.485) * x.plasma_volume_l);
    let capacity = (x.hepatic_synthetic_reserve * (1. - shunt)).clamp(0., 1.);
    (FED_N_H / (3.2 * r.ecf_l()) * capacity * (0.75 + 0.25 * alpha),
        (1. - capacity) * 0.015)
}
