//! Shared four-domain adapter. No independent physiological clock or endpoint prescription.
use super::*;
use crate::molecular::bioenergetics::{BioInput, MitoState};
use crate::circadian_endocrine::{
    CircadianEndocrineSaved, CircadianEndocrineState, ClockSample, EndocrineInputs,
};
use crate::living_body::hematopoiesis;
use crate::{bus_cardiorenal_pk as renal, bus_metabolism_acidbase as metab};
use crate::{bus_liver_coag_brain as liver, bus_lung_circulation as lung};
use crate::living_body::liver_lobule::{Exposure, ExposurePosition};

// Preserve the numeric daily-pool key. A manual tilt occupies capacitance
// during haemorrhage but does not change ordinary daily fluid handling.
#[derive(Clone, Copy, Debug, Serialize, PartialEq)]
#[serde(untagged)]
pub(crate) enum VenousPool {
    Daily(f64),
    Manual { pooled_ml: f64 },
    Tilt { displaced_ml: f64 },
}

#[derive(Clone, Copy, Debug, Serialize, PartialEq)]
pub(crate) struct Pump {
    /// Pressure boundary only, never a separate blood compartment.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dependent_fraction: Option<VenousPool>,
    pub map: f64,
    pub cvp: f64,
    pub la: f64,
    pub co: f64,
    pub pa: f64,
    pub hr: f64,
    pub conductance: f64,
}

// Reflex controls are part of the trial identity, not of the immutable
// transfusion schedule persisted across changes in autonomic treatment.
#[derive(Clone, Copy, Debug, Serialize, PartialEq)]
pub(crate) struct Withdrawal {
    pub course: crate::trauma_biomech::exchange::Course,
    pub frozen: bool,
    pub beta_block: f64,
}

impl Pump {
    // The scheduled clock already measures depletion against the
    // remaining central pool. Use the same coordinate at both ends of
    // the reserve calculation, including the factor we divide out.
    fn pressure_fill(self, ratio: f64) -> f64 {
        match self.dependent_fraction {
            Some(VenousPool::Daily(p)) if ratio < 1. => ratio.powf(1. / (1. - p)),
            _ => ratio,
        }
    }

    // For linear filling only. The manual quarter-pool adjustment in
    // evaluate_pump is a chamber displacement. Peripheral occupancy
    // follows systemic venous compliance times the pooling pressure drop.
    fn occupied_ml(self, male: bool) -> f64 {
        let drop = match self.dependent_fraction {
            None => return 0.,
            Some(VenousPool::Manual { pooled_ml }) => pooled_ml / 120.,
            Some(VenousPool::Tilt { displaced_ml }) => return displaced_ml,
            // The pulmonary operating point uses linear blood/normal
            // even on a scheduled clock. Use scaled venous compliance.
            Some(VenousPool::Daily(f)) => {
                let mean = (crate::autonomic::venous_reservoir_ml(true)
                    + crate::autonomic::venous_reservoir_ml(false)) / 2.;
                f * mean / 120.
            }
        };
        let systemic = 72. * if male { 1. } else { 0.794 };
        drop.min(6.) * systemic
    }
}

impl Withdrawal {
    // Pressure equivalent of a blood deficit, never a stock or a transfer.
    // The low-pressure bed recruits unstressed blood first (Magder 2016,
    // doi:10.1186/s13054-016-1438-7). Use the existing cardiovascular
    // reserve scales: 8% mobilisable with work plus 2% residual recruitment.
    // Model heterogeneous closing volumes with a logistic transition of
    // width equal to that residual pool. Integrating the exhausted fraction
    // from the current posture to posture + loss gives unbuffered loss.
    fn unbuffered(deficit: f64, occupied: f64) -> f64 {
        const RESIDUAL: f64 = 0.02;
        const RESERVE: f64 = 0.08 + RESIDUAL;
        // Normalize logistic odds so the integral of all remaining
        // recruitment, width * log(1 + odds), starts at exactly RESERVE.
        let odds = (RESERVE / RESIDUAL).exp_m1() * (-occupied / RESIDUAL).exp();
        let exhausted = 1. / (1. + odds);
        RESIDUAL * (exhausted * (deficit / RESIDUAL).exp_m1()).ln_1p()
    }

    fn perfusion(self, snap: &mut CompartmentSnapshot, pump: Pump, pulmonary: bool) {
        let (removed, infused) = self.course.transferred_l(snap.time_h);
        if removed + infused == 0. { return; }
        let base = CompartmentState::reference(snap.subject);
        let normal = base.plasma_volume_l + base.rbc_volume_l;
        let v = &mut snap.derived;
        // Only attribute as much unloading to the withdrawal as has
        // actually occurred. Keep the pump's existing posture and refill.
        let displaced = removed / normal;
        // fill() already accounts for dependent venous pooling. Do not
        // count that redistribution again as removed stressed volume.
        let blood = snap.stocks.plasma_volume_l + snap.stocks.rbc_volume_l;
        let deficit = (1. - blood / normal).max(0.).min(displaced);
        // The lung owner uses linear filling. Otherwise a scheduled tilt
        // already includes posture in fill; never spend that reserve twice.
        let scheduled = matches!(pump.dependent_fraction, Some(VenousPool::Daily(_)));
        let unloading = if deficit == 0. {
            1.
        } else if self.frozen {
            // Open-loop pump with no venous or arterial recruitment.
            (1. - deficit).powf(1. / 0.70)
        } else {
            let (remaining, loss) = if scheduled && !pulmonary {
                let fill = pump.pressure_fill(1. - deficit);
                (fill, Self::unbuffered(1. - fill, 0.))
            } else {
                let occupied = pump.occupied_ml(snap.subject.male()) / (1000. * normal);
                (1. - deficit, Self::unbuffered(deficit, occupied))
            };
            // Two compliance regimes from the pump's 28% stressed share.
            // Buffered loss transmits only the passive stressed component
            // (cardiovascular::periodic_map). After reserve exhaustion each
            // additional mL loads the smaller stressed compartment directly.
            // Integrate both log-elasticities; no hard pressure plateau.
            const STRESSED: f64 = 0.28;
            remaining.powf(STRESSED) * (1. - loss).powf(1. / STRESSED - STRESSED)
                / remaining
        };
        // The positive limb of the same Starling curve saturates. Replace
        // the existing linear expansion multiplier rather than stacking
        // both gains. Redistributed saline is no longer circulating.
        let surplus = (blood / normal - 1.).max(0.).min(infused / normal);
        let stressed = unloading
            * (1. + 0.25 * surplus / (0.25 + surplus)) / (1. + surplus);
        // Same high-shear viscosity law as the host blood panel. A small
        // withdrawal must not recruit an unrelated background Hct change.
        let h0 = base.rbc_volume_l / normal;
        let dilution = (removed + infused) / normal;
        let h = v.hematocrit_frac.clamp(h0 * (1. - dilution), h0);
        let viscosity = |h: f64| (1.2 * (1. + 2.15 * h / (1. - 0.85 * h))).clamp(2., 10.5);
        let eta = viscosity(h) / viscosity(h0);
        if deficit == 0. && surplus == 0. && eta == 1. { return; }

        // Retain pre-existing pulmonary compensation as a floor, never
        // multiply two baroreflex gains for the same pressure shortfall.
        let prior = (v.hr_bpm / pump.hr).sqrt();
        let q = v.co_l_min / prior * stressed;
        let svr = v.svr_mmhg_min_l * eta;
        let pvr = v.pvr_mmhg_min_l * eta;
        let head = v.cvp_mmhg;
        // Scheduled filling changes the sensed pressure, not the set
        // point of the already posture-adjusted, unbled pump.
        let target = if scheduled {
            pump.map
        } else {
            v.map_mmhg / (1. + surplus - deficit)
        };
        let drive = |pressure: f64| {
            // Carotid response width, sympathetic gain and vascular
            // effector from autonomic::integrate_reflex. Recruitment uses
            // remaining sinus reserve, not an HR target per ATLS class.
            let error = ((target - pressure) / 22.).max(0.);
            let symp = if self.frozen { 0. } else {
                (1. / (1. + 1.5 * (-1.6 * error).exp()) - 0.4).max(0.)
            };
            let hr = (pump.hr + (210. - pump.hr).max(0.) * (1. - self.beta_block) * symp)
                .max(v.hr_bpm);
            let tone = (0.65 * symp).exp();
            // Reuse the lung pump's square-root filling-time relation.
            // The dimensionless filling time is diastolic time / venous
            // RC, with R proportional to viscosity at fixed geometry.
            // Systemic and pulmonary afterloads act on ejection separately.
            let co = q * (hr / pump.hr / eta).sqrt() / (0.55 + 0.27 * eta * tone + 0.18 * eta);
            (head + co * svr * tone, hr, co, svr * tone)
        };
        // MAP(P) is nonincreasing in sensed P. Its unloaded value at
        // P=0 is an upper bound. Stop at floating-point resolution.
        let (mut lo, mut hi) = (0., drive(0.).0);
        for _ in 0..64 {
            let mid = (lo + hi) * 0.5;
            if mid == lo || mid == hi { break; }
            if drive(mid).0 > mid { lo = mid; } else { hi = mid; }
        }
        let (map, hr, co, resistance) = drive(hi);
        v.hepatic_blood_flow_l_min *= co / v.co_l_min;
        v.hr_bpm = hr;
        v.co_l_min = co;
        v.map_mmhg = map;
        v.svr_mmhg_min_l = resistance;
        v.pvr_mmhg_min_l = pvr;
        v.pa_mean_mmhg = v.la_pcwp_mmhg + co * pvr;
    }
}

#[derive(Clone, Copy, Debug, Serialize, PartialEq)]
pub(crate) struct Drive {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub innate: Option<crate::basal_immune_axis::Course>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub haemorrhage: Option<Withdrawal>,
    pub pump: Pump,
    // Keep the episode active even if treatment at t=0 removes all stimulus.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub track_sepsis: bool,
    // Inhibition belongs to the scheduled challenge. A zero oral limit
    // always retains the non-drinking renal law.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub suppress_dilution: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub maintenance_intake: Option<MaintenanceIntake>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub finite_energy: Option<FiniteEnergyOptions>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub metformin: Option<Metformin>,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub acid_only: bool,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub duct_only: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pulmonary: Option<lung::LungCirculationDrive>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hepatic: Option<liver::LiverCoagBrainDrive>,
    pub renal: renal::CardiorenalDrive,
    pub metabolism: metab::MetabolicDrive,
    pub ventilation: bool,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub work_respiration: bool,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub daily_fast: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cycling_reserve: Option<f64>,
    // Efferent ACE inhibition and macula-densa feedback can have
    // different ages. Keep the single-origin protocol key when they agree.
    pub treatment_start_us: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tgf_start_us: Option<u64>,
    pub capacity: f64,
    pub age_origin: Option<f64>,
    pub injury: Option<(crate::nephron_segments::Insult, u64)>,
}
/// Free concentration from the catalog's affine renal clearance law.
/// Hold the non-renal PK background fixed within a protocol, and resolve
/// filtration at each left boundary rather than borrowing the final GFR.
#[derive(Clone, Copy, Debug, Serialize, PartialEq)]
pub(crate) struct Metformin {
    pub start_day: f64,
    pub input: f64,
    pub nonrenal_ml_min: f64,
    pub renal_ml_min: f64,
}
impl Metformin {
    fn free_um(self, time_h: f64, dt_h: f64, gfr: f64) -> f64 {
        let onset = if self.start_day == 0. {
            1.
        } else {
            crate::pk_barrier::metformin_loading(time_h - 24. * self.start_day, dt_h)
        };
        onset * self.input / (self.nonrenal_ml_min + self.renal_ml_min * (gfr / 105.)).max(1e-4)
    }
}
impl Drive {
    // Share the finite-time gas response between exercise and alkali input.
    // Pulmonary, fasting and insulin-deficiency protocols retain ownership.
    pub(super) fn room_air_stimulus(&self) -> bool {
        self.metabolism.exercise > 0. || self.metabolism.bicarbonate_mmol_h > 0.
    }

    // Normalized pressure-volume response around the live host operating point.
    fn fill(&self, subject: Subject, s: &CompartmentState) -> f64 {
        let reference = CompartmentState::reference(subject);
        let ratio = (s.plasma_volume_l + s.rbc_volume_l)
            / (reference.plasma_volume_l + reference.rbc_volume_l);
        // Reference preload already includes posture. Only a *deficit*
        // draws on the smaller remaining central reserve. With p held at
        // the pump knot, dF/F = dV/((1-p)V) integrates to the expression
        // below, positive at any positive blood volume. No second V debit.
        self.pump.pressure_fill(ratio)
    }
    pub(crate) fn project(
        &self,
        snap: CompartmentSnapshot,
    ) -> Result<(CompartmentSnapshot, renal::RenalLawOutput), String> {
        self.project_budget(snap).map(|(s, law, ..)| (s, law))
    }

    #[inline]
    fn perfusion(&self, snap: &mut CompartmentSnapshot) -> Result<(Intensives, f64), String> {
        let fill = self.fill(snap.subject, &snap.stocks);
        let p = self.pump;
        let v = &mut snap.derived;
        if let Some(drive) = self.pulmonary {
            let a = lung::Module { drive }.at_operating_point(
                snap.subject,
                &snap.stocks,
                [p.hr, p.co, p.map, p.cvp, p.la, p.pa],
            )?;
            v.hr_bpm = a.hr_bpm;
            v.co_l_min = a.co_l_min;
            v.map_mmhg = a.map_mmhg;
            v.cvp_mmhg = a.cvp_mmhg;
            v.la_pcwp_mmhg = a.la_pcwp_mmhg;
            v.pa_mean_mmhg = a.pa_mean_mmhg;
            v.svr_mmhg_min_l = a.svr_mmhg_min_l;
            v.pvr_mmhg_min_l = a.pvr_mmhg_min_l;
            v.hepatic_blood_flow_l_min = a.hepatic_blood_flow_l_min;
        } else {
            // A systemic resistance stock (salt-volume vasodilation) closes on
            // the same finite pump impedance as the cardiopulmonary adapter.
            // With the stock at zero the previous expressions are kept exactly.
            let svr0 = (p.map - p.cvp) / p.co;
            let systemic = snap.stocks.svr_log;
            if systemic == 0. {
                v.hr_bpm = p.hr;
                v.co_l_min = p.co * fill;
                v.map_mmhg = p.map * fill;
                v.svr_mmhg_min_l = svr0;
            } else {
                let (hr, co, map) = vascular::pump_closure([p.hr, p.co, p.map, p.cvp], fill, systemic);
                v.hr_bpm = hr;
                v.co_l_min = co;
                v.map_mmhg = map;
                v.svr_mmhg_min_l = svr0 * systemic.exp();
            }
            v.cvp_mmhg = p.cvp * fill;
            v.la_pcwp_mmhg = p.la * fill;
            v.pa_mean_mmhg = p.pa * fill;
            v.pvr_mmhg_min_l = (p.pa - p.la) / p.co;
            v.hepatic_blood_flow_l_min = (1.45 * fill).min(0.4 * v.co_l_min);
        }
        if let Some(withdrawal) = self.haemorrhage {
            withdrawal.perfusion(snap, p, self.pulmonary.is_some());
        }
        let v = &snap.derived;
        // Apply inlet stenosis to renal driving pressure alone. Systemic
        // MAP stays unchanged. Never apply the same flow deficit downstream.
        let mut perfusion = *v;
        perfusion.map_mmhg = v.cvp_mmhg + (v.map_mmhg - v.cvp_mmhg) * p.conductance;
        let capacity = self.structural_capacity(snap.time_h, snap.subject);
        Ok((perfusion, capacity))
    }

    // Left-held kidney capacity before pressure, acute injury and drug effects.
    #[inline]
    fn structural_capacity(&self, time_h: f64, subject: Subject) -> f64 {
        let age_ratio = self.age_origin.map_or(1., |age| {
            crate::ageing_senescence::gfr_rel_ratio(
                (age + time_h / (365.25 * 24.)).min(100.),
                subject.male(),
            )
        });
        self.capacity * age_ratio
    }

    #[inline]
    fn deficits(&self, time_h: f64) -> Option<(crate::nephron_segments::Insult, f64, f64)> {
        let (insult, origin) = self.injury?;
        let elapsed_us = ((time_h * 3.6e9).round() as u64).saturating_sub(origin);
        let (g, t) = crate::nephron_segments::Recovery { insult, elapsed_us }.deficits();
        Some((insult, g, t))
    }

    fn supply_limited(&self, mut snap: CompartmentSnapshot) -> Result<bool, String> {
        let (perfusion, capacity) = self.perfusion(&mut snap)?;
        let patent = self.deficits(snap.time_h).map_or(1., |(_, g, _)| 1. - g);
        Ok(renal::blood_supply(&perfusion, &snap.stocks, snap.subject, patent, capacity).2)
    }

    fn project_budget(
        &self,
        mut snap: CompartmentSnapshot,
    ) -> Result<(CompartmentSnapshot, renal::RenalLawOutput, bool, f64, [f64; 2]), String> {
        let (perfusion, capacity) = self.perfusion(&mut snap)?;
        let v = &mut snap.derived;
        let (mut law, limited) = if let Some((insult, g, t)) = self.deficits(snap.time_h) {
            // Recovery::deficits specifies a measured clearance deficit.
            // Count parallel perfused glomeruli once; applying the acute
            // obstruction law as well would count that deficit twice.
            // Short reperfusion affects glomeruli more than distal
            // tubules. Preserve the R1 partial loop defect instead of
            // assuming the proximal loss in every downstream segment.
            let distal_loss = if insult.kind == crate::nephron_segments::Injury::ShortIschaemia {
                0.65 * t
            } else {
                t
            };
            let (mut recovery, limited) = renal::with_nephrons(
                snap.subject,
                &snap.stocks,
                &perfusion,
                &self.renal,
                1.,
                1. - distal_loss,
                1. - g,
                capacity,
            );
            // The observed clearance trajectory already includes TGF from
            // the tubular lesion. Retain TGF to glucose and drugs only.
            recovery.tgf_aff_log = renal::with_nephrons(
                snap.subject,
                &snap.stocks,
                &perfusion,
                &self.renal,
                1.,
                1.,
                1.,
                1., // Unit-capacity TGF reference, not another perfused bed.
            ).0.tgf_aff_log;
            (recovery, limited)
        } else {
            renal::evaluate_at_capacity(
                snap.subject,
                snap.time_h,
                &snap.stocks,
                &perfusion,
                &self.renal,
                capacity,
            )
        };
        // Slowly reset the pressure-sensitive TGF/RAAS set point after
        // sustained therapy. Structural CKD progression and its protection
        // already belong to the chronic host. Keep perfusion and NSAID
        // pressure losses, and the full initial drug response.
        // A new injury has not had the prior healthy interval to adapt.
        // The drug wash-in clock in the efferent proposal remains separate.
        let mut origin = self.tgf_start_us.unwrap_or(self.treatment_start_us) as f64 / 3.6e9;
        if self.renal.injury_severity > 0. {
            origin = origin.max(self.renal.injury_onset_h);
        }
        if let Some((_, onset)) = self.injury {
            origin = origin.max(onset as f64 / 3.6e9);
        }
        let age = (snap.time_h - origin).max(0.);
        let rem = (-age / (24. * 28.)).exp();
        law.tgf_aff_log *= rem;
        // Hepatorenal afferent constriction tracks the splanchnic unloading
        // signal. It shares the renal relaxation clock, not a second GFR cut.
        if let Some(h) = self.hepatic {
            law.tgf_aff_log -= h.splanchnic_svr_log(snap.time_h);
        }
        let conserve_fasting = |law: &mut renal::RenalLawOutput, eligible_na: f64| {
            // With dietary replacement withheld, apply the existing
            // nephron_segments::regulate R*(1-D/C) reserve to the
            // basal loss still escaping the instantaneous reflexes.
            // Read actual deficits (not [Na] or [K] after dilution).
            // Leave drug escape and ketoanion obligate losses alone.
            let base = CompartmentState::reference(snap.subject);
            let x = snap.stocks;
            let conserve = |deficit: f64, cap: f64| (deficit / (cap * base.ecf_l())).clamp(0., 1.);
            let na = eligible_na.min(0.105)
                * conserve(base.sodium_ecf_mmol - x.sodium_ecf_mmol,16.);
            let k = law.urine_k_mmol_min.min(0.0735)
                * conserve(base.potassium_ecf_mmol + base.potassium_icf_mmol
                    - x.potassium_ecf_mmol - x.potassium_icf_mmol,5.);
            law.urine_na_mmol_min -= na;
            law.urine_k_mmol_min -= k;
            law.urine_cl_mmol_min = (law.urine_cl_mmol_min - na - k).max(0.);
        };
        // Preserve the original order at full capacity and above. Ketoanion
        // spill added by couple() is never eligible for fasting conservation.
        let eligible_na = law.urine_na_mmol_min;
        if self.daily_fast && capacity >= 1. {
            conserve_fasting(&mut law, eligible_na);
        }
        law.couple(
            &snap.stocks,
            &CompartmentState::reference(snap.subject),
            v,
            &self.renal,
            self.metabolism.fasting && self.metabolism.insulin_deficiency == 0.,
        );
        law.scale_capacity(capacity);
        if self.daily_fast && capacity < 1. {
            // In CKD the dietary reserve limits are whole-kidney rates.
            conserve_fasting(&mut law, eligible_na * capacity);
        }
        law.urea_diuresis(snap.subject, v.serum_urea_mmol_l, self.renal.furosemide);
        let baseline = law.urine_flow_ml_min;
        let mut next_withdrawal = [0.; 2];
        if snap.oral_limit_ml > 0. && !self.suppress_dilution && !self.duct_only && !self.acid_only {
            use crate::systemic_homeostasis_t2::drink::Law;
            if matches!(self.renal.oral_law, Law::OralV5 | Law::OralV6) {
                // Match the one-minute mineral projection at this edge.
                // No assumed meal, future receipt or additional solute flux.
                let sample = CompartmentSnapshot { dt_h: 1. / 60., ..snap };
                law.mineral_particles_mosm_min = mineral::renal_with_meal(
                    &sample, &law, &self.renal, Some([0.; 3]),
                ).urine.iter().sum();
            }
            let v = &snap.derived;
            next_withdrawal = if matches!(self.renal.oral_law, Law::OralV4 | Law::OralV5 | Law::OralV6) {
                law.oral_kinetics(
                    snap.subject, &snap.stocks, v, &self.renal,
                    [snap.oral_withdrawal, snap.oral_duct], snap.dt_h * 60.,
                )
            } else {
                [law.oral_dilution(
                    snap.subject, &snap.stocks, v, &self.renal, snap.oral_withdrawal, snap.dt_h * 60.,
                ), 0.]
            };
            // Use the canonical cell, never the caller's observation window.
            let rate_limit = snap.oral_limit_ml * 6e7 / TICK as f64;
            law.urine_flow_ml_min = law.urine_flow_ml_min.min(baseline + rate_limit);
            // Extra urine has first claim on the finite oral exposure.
            // A residual trace cannot inhibit ad-lib intake indefinitely.
            let remaining = (rate_limit - (law.urine_flow_ml_min - baseline)).max(0.);
            law.replacement_limit_ml_min = law.replacement_limit_ml_min.min(remaining);
        }
        if self.acid_only {
            law.gfr_ml_min = capacity * 105.;
        }
        let v = &mut snap.derived;
        v.renal_blood_flow_l_min = law.renal_blood_flow_l_min;
        v.gfr_ml_min = law.gfr_ml_min;
        v.urine_flow_ml_min = law.urine_flow_ml_min;
        snap.pk = renal::project_pk_coupling(&snap);
        Ok((snap, law, limited, law.urine_flow_ml_min - baseline, next_withdrawal))
    }
}

// These observations are reductions over the accepted trajectory. They never
// drive a transfer. The projected entry GFR already includes patient-specific
// renal capacity, age, stenosis and any pre-existing injury.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct SepsisExtrema {
    start_us: u64,
    #[serde(with = "exact_observation")]
    reference_gfr: f64,
    #[serde(with = "exact_observation")]
    peak_lactate: f64,
    peak_us: u64,
    #[serde(with = "exact_observation")]
    min_map: f64,
    map_us: u64,
    #[serde(with = "exact_observation")]
    min_gfr: f64,
    gfr_us: u64,
}

// As with the stock ledger, keep exact values across JSON/JS round trips.
pub(crate) mod exact_observation {
    use serde::{Deserialize, Deserializer, Serializer};

    pub fn serialize<S: Serializer>(x: &f64, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&x.to_string())
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        let value = String::deserialize(d)?.parse::<f64>().map_err(serde::de::Error::custom)?;
        if !value.is_finite() || value < 0. {
            return Err(serde::de::Error::custom("invalid exact observation"));
        }
        Ok(value)
    }
}

impl SepsisExtrema {
    fn sample(at: u64, s: &CompartmentSnapshot) -> Self {
        Self {
            start_us: at,
            reference_gfr: s.derived.gfr_ml_min,
            peak_lactate: s.derived.lactate_mmol_l,
            peak_us: at,
            min_map: s.derived.map_mmhg,
            map_us: at,
            min_gfr: s.derived.gfr_ml_min,
            gfr_us: at,
        }
    }

    // Chronological merge preserves the original baseline and first tie.
    fn through(mut self, next: Self) -> Self {
        if next.peak_lactate > self.peak_lactate {
            self.peak_lactate = next.peak_lactate;
            self.peak_us = next.peak_us;
        }
        if next.min_map < self.min_map {
            self.min_map = next.min_map;
            self.map_us = next.map_us;
        }
        if next.min_gfr < self.min_gfr {
            self.min_gfr = next.min_gfr;
            self.gfr_us = next.gfr_us;
        }
        self
    }

    fn check(&self, end: u64) -> Result<(), String> {
        if self.min_gfr > self.reference_gfr
            || [self.peak_us, self.map_us, self.gfr_us].iter()
                .any(|&t| t < self.start_us || t > end)
        {
            return Err("invalid sepsis extrema or observation clock".into());
        }
        Ok(())
    }

    pub(crate) fn observe(&mut self, at: u64, s: &CompartmentSnapshot) {
        *self = self.through(Self::sample(at, s));
    }

    pub(crate) fn publish(&self, immune: &mut serde_json::Value, end: u64) {
        use serde_json::json;
        immune["sepsis_peak_lactate_mmol_l"] = json!(self.peak_lactate);
        immune["sepsis_min_map_mmhg"] = json!(self.min_map);
        immune["sepsis_aki_egfr_drop_ml_min"] = json!(self.reference_gfr - self.min_gfr);
        immune["sepsis_extrema"] = json!({
            "source": "conservation_bus.projected_trajectory",
            "start_us": self.start_us, "through_us": end,
            "peak_lactate_us": self.peak_us, "min_map_us": self.map_us,
            "reference_gfr_ml_min": self.reference_gfr,
            "min_gfr_ml_min": self.min_gfr, "min_gfr_us": self.gfr_us,
        });
        immune["sepsis_projection_scope"] = json!(
            "The 72-hour projection applies to infection and score proxies only. Lactate, MAP and GFR extrema use the observed coupled interval."
        );
        if immune["sepsis_active"] == false {
            immune["sepsis_active"] = json!(true);
            immune["sepsis_status"] = json!("coupled_sepsis");
        }
    }
}

/// Origins of ongoing protocols on the host clock. A missing challenge
/// ends that episode. A later challenge starts at the new admission.
#[derive(Default, Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct EpisodeOrigins {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub active_since: Option<u64>,
    // Effective target mask and ACE onset (or TGF origin without ACE).
    // Old checkpoints supply one common origin for both feedback paths.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub renal_treatment: Option<([bool; 6], u64)>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub renal_tgf_since: Option<u64>,
    pub infection: Option<u64>,
    pub withdrawal: Option<u64>,
    pub obstruction: Option<u64>,
    pub injury: Option<u64>,
}

impl EpisodeOrigins {
    // Existing checkpoint mask order is ACE, SGLT2, NKCC2,
    // COX, MR, ENaC. Pass the combined inhibition after resolving aliases.
    pub fn renal_edge(
        &mut self,
        now: u64,
        renal: &renal::CardiorenalDrive,
        starts: [u64; 6],
    ) -> Result<(), String> {
        let (past, primary) = self.renal_treatment.unwrap_or(([false; 6], now));
        if primary > now
            || (self.renal_treatment.is_some() && !past.contains(&true))
            || self.renal_tgf_since.is_some_and(|t| !past[0] || t > now || t == primary)
        {
            return Err("invalid saved renal treatment clock".into());
        }
        let on = [
            renal.lisinopril, renal.empagliflozin, renal.furosemide,
            renal.diclofenac, renal.spironolactone, renal.amiloride,
        ].map(|v| v > 0.);
        let old_tgf = self.renal_tgf_since.unwrap_or(primary);
        // SGLT2 inhibition raises proximal delivery. Loop blockade and the
        // other targets still change the joint instantaneous law, but do
        // not re-administer a proximal challenge or restart ACE withdrawal.
        let tgf = if on[1] {
            if past[1] { old_tgf } else { starts[1] }
        } else if past[1] && past[0] && on[0] {
            // Removing SGLT2 unmasks the ongoing ACE-only regimen.
            primary
        } else if on.iter().zip(past).any(|(&active, was)| active && was) {
            old_tgf
        } else {
            // First renal challenge after an untreated interval.
            starts.into_iter().zip(on).filter_map(|(t, active)| active.then_some(t))
                .min().unwrap_or(now)
        };
        let eff = if !on[0] {
            tgf
        } else if past[0] {
            primary
        } else {
            starts[0]
        };
        self.renal_treatment = on.contains(&true).then_some((on, eff));
        self.renal_tgf_since = (tgf != eff).then_some(tgf);
        Ok(())
    }

    pub fn empty(&self) -> bool {
        self.active_since.is_none() && self.renal_treatment.is_none()
            && self.renal_tgf_since.is_none() && self.infection.is_none()
            && self.withdrawal.is_none()
            && self.obstruction.is_none() && self.injury.is_none()
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Saved {
    #[serde(default, skip_serializing_if = "Filtration::is_empty")]
    filtration: Filtration,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    fluid_closure: Option<Box<FluidClosureSaved>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) circadian_endocrine: Option<Box<CircadianEndocrineSaved>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) basal_immune: Option<crate::basal_immune_axis::Saved>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) epithelium: Option<Box<[[String; 4]; 2]>>,
    // Transient handoff only. Persistent anchors live with the host iron ledger.
    #[serde(skip)]
    pub(crate) marrow: Option<Box<hematopoiesis::Handoff>>,
    // A new controller is never inferred from meal presence or the amount
    // consumed. Legacy saves carry no marker and keep their existing law.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub(crate) linear_meal_controller: bool,
    #[serde(default, skip_serializing_if = "EpisodeOrigins::empty")]
    pub(crate) episodes: EpisodeOrigins,
    // Only the current call needs these observations. The iron checkpoint
    // already retains the partially used cell for a later continuation.
    #[serde(skip)]
    pub(crate) iron_samples: Vec<IronRun>,
    // Only canonical ticks survive a same-protocol continuation. A clipped
    // tail becomes history when a change of forcing commits that edge.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    sepsis_anchor: Option<SepsisExtrema>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    sepsis_edge: Option<SepsisExtrema>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) haemorrhage: Option<crate::trauma_biomech::exchange::Course>,
    // Physical left edge of a changing renal capacity window. A partial
    // checkpoint must not seed a new multistep approximation inside it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    renal_entry: Option<ConservationBusState>,
    // Old fractional pulmonary previews used a per-call donor limit.
    // Only an incomplete step needs a migration marker.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    timed_debt_preview: bool,
    // Continue the gas response without recruiting pulmonary vascular
    // tone or changing the cardiac pressure/volume solver.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    work_respiration: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    work_cell: Option<metab::WorkGas>,
    #[serde(default, with = "exact_observation", skip_serializing_if = "untagged")]
    anchor_tag: f64,
    current: ConservationBusState,
    anchor: ConservationBusState,
    protocol: String,
    origin_us: u64,
    anchor_urine: String,
    // First observed ledger time, volume before this solver segment, and
    // volume through the observation. Separate clipped previews from the
    // committed prefix so that a save never adds a partial segment twice.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    urine_course: Option<(u64, String, String)>,
    // Lossless event anchor. Never infer pulmonary tone from the combined
    // systemic resistance, which also contains the liver contribution.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    tone: Option<[String; 4]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    factor_floor: Option<String>,
    #[serde(default)]
    pub duct_only: bool,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub acid_only: bool,
}
fn untagged(x: &f64) -> bool { *x == 0. }
impl Saved {
    pub(crate) fn mineral_totals(&self) -> serde_json::Value {
        let x = self.current.mineral.x;
        serde_json::json!({
            "urine_mmol":{"po4":x[3],"mg":x[4],"ca":x[5]},
            "absorbed_mmol":{"po4":x[6],"mg":x[7],"ca":x[8]},
            "bone_net_mmol":{"po4":0.6*x[9],"ca":x[9]},
        })
    }
    // Protocol keys can be nested inside drink, capacity and pressure
    // wrappers. The colon after the integer delimits the absolute onset.
    pub(crate) fn prior_gastric_law(&self, onset: u64) -> bool {
        self.current.elapsed_us > onset
            && self.protocol.contains(&format!("meal-v1:{onset}:"))
    }

    // A meal already credited by an earlier linear controller keeps its
    // cumulative pyloric trajectory, including a clipped first cell.
    pub(crate) fn prior_linear_meal(&self, onset: u64, prefix: &str) -> bool {
        self.current.elapsed_us > onset && ["meal-v1", "meal-v2"].iter()
            .any(|v| self.protocol.contains(&format!("linear:{prefix}{v}:{onset}:")))
    }

    pub(crate) fn daily_intake(&self) -> bool {
        self.protocol.contains("daily-v1")
    }

    pub(crate) fn two_pool(&self) -> bool {
        self.current.fed.is_some()
    }
    pub(crate) fn circulation_start_us(&self) -> Option<u64> {
        self.urine_course.as_ref().map(|x| x.0)
    }

    pub(crate) fn observation_span_us(&self, window: Option<SepsisExtrema>) -> Option<u64> {
        // New treatments can change the protocol without resetting sepsis.
        self.current.elapsed_us.checked_sub(window.map_or(self.origin_us, |w| w.start_us))
    }
}
#[derive(Clone, Copy, Debug, Serialize)]
pub(crate) struct Outcome {
    #[serde(skip)]
    pub bio: (MitoState, BioInput),
    #[serde(skip)]
    pub circadian_endocrine: CircadianEndocrineState,
    #[serde(skip)]
    pub work_cell: Option<metab::WorkGas>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub glucose_model: Option<metab::GlucoseModel>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tissue_glucose_mmol: Option<f64>,
    #[serde(skip)]
    pub sepsis: Option<SepsisExtrema>,
    #[serde(skip)]
    pub meal_start_us: Option<u64>,
    #[serde(skip)]
    pub nitrogen: NitrogenLedger,
    pub snapshot: CompartmentSnapshot,
    pub lung_active: bool,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub work_gas_active: bool,
    #[serde(skip)]
    pub(crate) metformin_mmol: f64,
    #[serde(skip)]
    pub(crate) metformin_export_mmol: Option<f64>,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub acid_only: bool,
    #[serde(skip)]
    pub duct_only: bool,
    #[serde(skip)]
    pub factor_floor: f64,
    pub liver_active: bool,
    pub audit: BalanceAudit,
    pub renal: renal::RenalLawOutput,
    pub block: renal::CardiorenalDrive,
    pub subdivisions: u32,
    pub urine_ml: f64,
    /// Time covered by actual renal transfers, excluding passive preludes.
    #[serde(skip)]
    pub renal_interval_us: u64,
    /// None when a multistep trajectory has no matching solute integral.
    #[serde(skip)]
    pub renal_amounts: Option<renal::RenalAmounts>,
    pub mean_urine_ml_min: f64,
}
impl Outcome {
    pub(crate) fn mineral_rates(&self, unified: bool) -> mineral::RenalFlux {
        let mut sample = self.snapshot;
        sample.dt_h = 1. / 60.;
        // An instantaneous clearance projection cannot assume a further
        // minute of basal intake on top of a committed GI trajectory.
        if unified {
            mineral::renal_with_meal(&sample, &self.renal, &self.block, Some([0.; 3]))
        } else {
            mineral::renal(&sample, &self.renal, &self.block)
        }
    }
    // Gas exchange can be live without enrolling a second vascular
    // pressure solver or introducing pulmonary oedema.
    pub fn supplies_oxygen(&self) -> bool {
        self.lung_active || self.work_gas_active
    }

    pub fn pv_change_ml(&self) -> f64 {
        (self.snapshot.stocks.plasma_volume_l
            - CompartmentState::reference(self.snapshot.subject).plasma_volume_l)
            * 1000.
    }
}

// Excess anaerobic production competes with the existing 2/h lactate
// clearance. Use one saturating combined oxygen deficit (not independent
// sepsis and hypoxia acid loads). Rates are illustrative, not fitted.
// The lactate and proton equivalents must travel together on the ledger.
fn oxygen_debt(start: &CompartmentSnapshot, sepsis: f64) -> (f64, f64) {
    let under = ((70. - start.derived.map_mmhg) / 35.).clamp(0., 1.);
    let hypoxia = ((65. - start.stocks.pao2_mmhg) / 35.).clamp(0., 1.);
    let debt = under + hypoxia * (1. - under);
    let amount = 8. * start.stocks.ecf_l() * debt * -(-2. * start.dt_h).exp_m1();
    // In septic hypoperfusion both production and disposal matter
    // (PMID 9563714). Assume half of normal disposal is flow-sensitive.
    // Reduce the existing sink, never add a second acid source.
    let clearance = 1. - under.min(sepsis).min(0.5);
    (amount.min(acid_limit(start)), clearance)
}

fn acid_limit(start: &CompartmentSnapshot) -> f64 {
    // The existing donor safeguard permits 10% in five physical minutes.
    // Compose the surviving fraction across retries and clipped previews:
    // S(a+b) = S(a)*S(b), S(5 min) = 0.9. Keep that physical reference
    // independent of the solver grid and preserve its original arithmetic.
    const REFERENCE_H: f64 = 5. / 60.;
    const LIMIT: f64 = 0.1;
    let fraction = if start.dt_h == REFERENCE_H {
        LIMIT
    } else {
        -((-LIMIT).ln_1p() * (start.dt_h / REFERENCE_H)).exp_m1()
    };
    fraction * start.stocks.hco3_ecf_mmol
}

// Resting systemic demand only. Contraction already has its own glycolysis.
// Use the same blood content as renal delivery, including red-cell dilution.
// The indexed supply-dependence knee (Weg, PMID 2026027) is an illustrative
// reference-adult model, not a universal shock threshold or a bleed grade.
fn haemorrhagic_oxygen_debt(start: &CompartmentSnapshot) -> (f64, f64) {
    let v = &start.derived;
    let ca = crate::gen::oxygen::blood_o2_content(start.stocks.pao2_mmhg, v.hematocrit_frac);
    let delivery = 1000. * v.co_l_min * ca; // mL O2/min
    let area = if start.subject.male() { 1.90 } else { 1.66 }; // renal reference m2
    let shortfall = (1. - delivery / (330. * area)).max(0.);
    if shortfall == 0. { return (0., 1.); }

    // Below the knee VO2 falls in proportion to delivery. Convert lost
    // oxidative ATP (~30 per 6 O2) to lactate equivalents (3 ATP and 2 C3
    // per glycogen glucosyl). Saturate at the existing oxygen-debt pathway's
    // maximal appearance rate: 8 mmol/L times the 2/h turnover constant.
    let demand = shortfall * 3.5 * v.body_mass_kg * 60. / 22.414 * (5. / 1.5);
    let capacity = 8. * start.stocks.ecf_l() * 2.;
    let gross = capacity * (demand / (capacity + demand)) * start.dt_h;
    // Only the flow-sensitive part of the existing disposal sink can be
    // impaired, bounded by both hepatic underperfusion and delivery deficit.
    let under = (1. - v.hepatic_blood_flow_l_min / 1.45).clamp(0., 0.5);
    (gross.min(acid_limit(start)), 1. - shortfall.min(under))
}

// Fraction of a constant source still present at the end of this trial.
// Match the actual first-order sink acting on opening lactate. Apply this
// once to the new source only, never to the already integrated stock.
fn lactate_retained(dt_h: f64, clearance: f64) -> f64 {
    let kt = 2. * clearance * dt_h;
    if kt == 0. { 1. } else { -(-kt).exp_m1() / kt }
}

// Convert only residual glycogen after contraction and diet accounting.
// C6 -> 2 C3 is a transfer between tracked species, not another oxidative
// calorie debit. Each lactate equivalent consumes one extracellular buffer.
fn shock_glycolysis(start: &CompartmentSnapshot, carry: f64, gross: f64,
    retained: f64, proposals: &mut [FluxProposal]) -> Result<(), String> {
    let p = proposals.iter_mut().find(|p| p.channel == FluxChannel::Metabolism)
        .ok_or("missing shock substrate owner")?;
    let c6 = limit_debit(start.stocks.muscle_glycogen_mmol, carry,
        &mut p.delta.d_muscle_glycogen_mmol, 0.5 * gross);
    // Fund gross production. Within-cell clearance exits via the existing
    // disposal boundary and restores its corresponding buffer equivalent.
    let lactate = 2. * c6 * retained;
    p.boundary.glucose_equiv_mmol -= c6;
    p.delta.d_lactate_mmol += lactate;
    p.boundary.lactate_mmol += lactate;
    p.validate(p.owner)?;
    let a = proposals.iter_mut().find(|p| p.channel == FluxChannel::AcidBase)
        .ok_or("missing shock buffer owner")?;
    a.delta.d_hco3_ecf_mmol -= lactate;
    a.boundary.bicarbonate_mmol -= lactate;
    a.validate(a.owner)
}

#[cfg(test)]
#[path = "shock_lactate_tests.rs"]
mod shock_lactate_tests;

#[test]
fn oxygen_debt_donor_limit_composes_over_physical_time() {
    const FIVE_MIN_US: u64 = 300_000_000;
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let state = ConservationBusState::reference(subject);
        let mut start = state.snapshot(FIVE_MIN_US).unwrap();
        let ecf = start.stocks.ecf_l();
        start.derived.map_mmhg = 70.;
        assert_eq!(oxygen_debt(&start, 1.), (0., 1.));

        // Maximal deficit, normal reserve. Keep the unconstrained source
        // and the separate septic clearance multiplier unchanged.
        start.derived.map_mmhg = 35.;
        let demand = 8. * ecf * -(-2. * start.dt_h).exp_m1();
        assert_eq!(oxygen_debt(&start, 1.), (demand, 0.5));

        // Isolate the limited donor from all other fluxes. The former
        // per-call allowance spent 19% over two equal halves here.
        let initial = 5. * ecf;
        start.stocks.hco3_ecf_mmol = initial;
        let (full, _) = oxygen_debt(&start, 1.);
        assert_eq!(full, 0.1 * initial);
        for cut in [1, 97_000_000, FIVE_MIN_US / 2] {
            let mut s = start;
            s.dt_h = cut as f64 / HOUR_US as f64;
            let (first, _) = oxygen_debt(&s, 1.);
            s.stocks.hco3_ecf_mmol -= first;
            s.dt_h = (FIVE_MIN_US - cut) as f64 / HOUR_US as f64;
            let (second, _) = oxygen_debt(&s, 1.);
            assert!(first > 0. && second > 0.);
            assert!((first + second - full).abs() < 1e-12);
        }
    }
}

// Immutable interval inputs. Retrying a shorter step reads a smaller
// receipt from the same absorption trajectory and commits only once.
#[derive(Clone)]
pub(crate) struct PressureFeedback<'a> {
    pub key: &'a str,
    pub resolve: &'a dyn Fn(u64, Drive, CompartmentSnapshot) -> Result<Pump, String>,
}

#[derive(Clone, Copy)]
pub(crate) struct CircadianInput<'a> {
    pub sample_at: &'a dyn Fn(u64) -> ClockSample,
    pub key_tag: &'a str,
    pub has_daily_schedule: bool,
}

// A day's autonomous drinks and skin fluxes belong to the same accepted
// time cells as the body. Neither observation nor Newton trials own intake.
#[derive(Clone, Copy)]
pub(crate) struct FluidInput<'a> {
    pub cfg: FluidClosureOptions,
    pub area: f64,
    pub skin: Option<&'a crate::systemic_homeostasis_t2::drink::SkinTrace>,
    pub routine_origin: Option<u64>,
    pub asleep: &'a dyn Fn(u64) -> bool,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Total {
    #[serde(with = "exact_observation")]
    sum: f64,
    #[serde(with = "signed_carry")]
    carry: f64,
}

mod signed_carry {
    use serde::{Deserialize, Deserializer, Serializer};
    pub fn serialize<S: Serializer>(v: &f64, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&v.to_string())
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        String::deserialize(d)?.parse::<f64>().ok().filter(|v| v.is_finite())
            .ok_or_else(|| serde::de::Error::custom("invalid fluid carry"))
    }
}

impl Total {
    fn add(&mut self, n: f64) {
        let y = n - self.carry;
        let next = self.sum + y;
        self.carry = (next - self.sum) - y;
        self.sum = next;
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct FluidState {
    #[serde(with = "exact_observation")]
    stomach_water_ml: f64,
    refractory_us: u64,
    last_decision_us: u64,
    thirst_bout_count: u64,
    ingested: Total,
    absorbed: Total,
    vapour: Total,
    sweat: Total,
    sweat_na: Total,
    sweat_k: Total,
    diet_na: Total,
    diet_k: Total,
    // Sodium-inventory vascular tone. Absent from the record until used.
    #[serde(default, skip_serializing_if = "vascular::Vessel::is_rest")]
    vessel: vascular::Vessel,
}

const SATIATION: u64 = 20 * 60_000_000;

fn thirst(s: &CompartmentSnapshot) -> f64 {
    let reference = CompartmentState::reference(s.subject);
    let posm = s.derived.effective_tonicity_mosm_kg;
    let osm = ((posm - 292.) / 12.).clamp(0., 1.);
    // Volume recruitment starts after a tenth of reference PV is lost.
    // Plasma depletion is the volume signal. A distal salt-retaining
    // response alone is not a second independent drive to drink.
    let fill = s.stocks.plasma_volume_l / reference.plasma_volume_l;
    let vol = ((0.90 - fill) / 0.14).clamp(0., 1.);
    let x = ((posm - 278.) / (286. - 278.)).clamp(0., 1.);
    let permissive = x * x * (3. - 2. * x);
    1. - (1. - osm) * (1. - permissive * vol)
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct FluidClosureSaved {
    schema_version: u8,
    anchor: FluidState,
    current: FluidState,
    digest: String,
}

impl FluidClosureSaved {
    fn seal(anchor: FluidState, current: FluidState, left: u64, end: u64, subject: Subject) -> Self {
        let bytes = serde_json::to_vec(&(subject, left, end, anchor, current)).expect("finite fluid state");
        Self { schema_version: 1, anchor, current, digest: crate::sha256::sha256_hex(&bytes) }
    }

    fn validate(&self, left: u64, end: u64, subject: Subject, internal: bool) -> Result<(), String> {
        let valid = |x: FluidState, now: u64| {
            x.last_decision_us <= now && x.last_decision_us % TICK == 0
                && x.refractory_us <= SATIATION
                && x.thirst_bout_count <= now / SATIATION + 1
                && x.vessel.is_finite()
                && (x.ingested.sum - x.absorbed.sum - x.stomach_water_ml).abs()
                    <= 1e-9 + x.ingested.sum * f64::EPSILON * 8.
        };
        if self.schema_version != 1 || !valid(self.anchor, left) || !valid(self.current, end)
            || (left == end && self.current != self.anchor)
            || (!internal && self.digest != Self::seal(self.anchor, self.current, left, end, subject).digest) {
            return Err("invalid fluid_closure checkpoint".into());
        }
        Ok(())
    }
}

#[derive(Default)]
struct FluidParcel {
    next: FluidState,
    absorbed: f64,
    vapour: f64,
    sweat_ml: f64,
    na: f64,
    k: f64,
    // Change of the ln systemic resistance stock owed to the sodium inventory.
    svr_log: f64,
}

impl FluidInput<'_> {
    // Only the explicit diet with intact kidneys is covered by the reduced
    // salt law. Pulmonary and hepatic drives post their own resistance.
    fn salt_tone(&self, drive: &Drive) -> bool {
        self.cfg.diet_na_mmol_day > 0. && drive.capacity >= 1. && drive.injury.is_none()
            && drive.renal.injury_severity == 0.
            && drive.pulmonary.is_none() && drive.hepatic.is_none()
    }

    fn trial(&self, mut state: FluidState, at: u64, us: u64, s: &CompartmentSnapshot,
             drive: &Drive) -> Result<FluidParcel, String> {
        let cfg = self.cfg;
        if at % TICK == 0 && at > state.last_decision_us {
            state.last_decision_us = at;
            let t = thirst(s);
            if cfg.water_access == WaterAccess::FreeAccess && state.refractory_us == 0
                && t >= 0.15 && !(cfg.suppress_thirst_during_sleep && (self.asleep)(at)) {
                let volume = (200. + 300. * t).clamp(200., 500.);
                state.ingested.add(volume);
                state.stomach_water_ml += volume;
                state.thirst_bout_count += 1;
                state.refractory_us = SATIATION;
            }
        }
        // A wide trial is legal only with intake disabled throughout.
        // Record every elapsed decision boundary, including clipped reads.
        if us > 0 {
            state.last_decision_us = (at + us - 1) / TICK * TICK;
        }
        state.refractory_us = state.refractory_us.saturating_sub(us);
        let minutes = us as f64 / 60e6;
        let absorbed = state.stomach_water_ml * -(-0.08 * minutes).exp_m1();
        state.stomach_water_ml -= absorbed;
        state.absorbed.add(absorbed);
        let (mut sweat, core) = match self.skin {
            Some(trace) => trace.sweat_slice(at, at + us)?,
            None => (Default::default(), 37.),
        };
        if !cfg.sweat_coupling { sweat = Default::default(); }
        state.sweat.add(sweat.water_ml);
        state.sweat_na.add(sweat.sodium_mmol);
        state.sweat_k.add(sweat.potassium_mmol);
        let diet_na = cfg.diet_na_mmol_day / 1440. * minutes;
        let diet_k = cfg.diet_k_mmol_day / 1440. * minutes;
        state.diet_na.add(diet_na);
        state.diet_k.add(diet_k);
        // The same sodium inventory that the renal law reads sets vascular
        // tone. Withdrawal removes plasma sodium via the haemostasis flux.
        // Its reflex acts on perfusion, so keep adapting dilation to the
        // remaining stock even while the withdrawal course is on record.
        // Only the pulmonary and hepatic drives write competing tone.
        let before = state.vessel;
        // One step per absolute tick from the committed stocks, never from an
        // arbitrary trial edge: any split or resume then reproduces the bits.
        if at % TICK == 0 && us > 0 {
            state.vessel = if self.salt_tone(drive) {
                before.advance(s.subject, &s.stocks, TICK)
            } else {
                // Release exactly once through the same Fluid delta as a
                // normal tick. Never negate the combined resistance stock.
                before.release()
            };
        }
        let svr_log = state.vessel.applied_log - before.applied_log;
        // Use the held VO2 reserve (3.5 to 50 mL/kg/min), and the
        // concurrent gas compensation relative to resting PaCO2.
        let reserve = drive.cycling_reserve.unwrap_or(drive.metabolism.exercise);
        let ventilation = (1. + reserve * 46.5 / 3.5) * (40. / s.stocks.paco2_mmhg);
        let vapour = if cfg.insensible_loss {
            renal::insensible_water_ml_min(s.subject, self.area, ventilation, core, cfg.ambient_rh_01) * minutes
        } else { 0. };
        Ok(FluidParcel { next: state, absorbed, vapour,
            sweat_ml: sweat.water_ml,
            na: diet_na - sweat.sodium_mmol, k: diet_k - sweat.potassium_mmol, svr_log })
    }
}

impl Saved {
    pub(crate) fn fluid_report(&self, out: &Outcome, old: Option<&Saved>) -> Option<serde_json::Value> {
        let x = self.fluid_closure.as_ref()?.current;
        let before = old.and_then(|c| c.fluid_closure.as_ref()).map_or(FluidState::default(), |f| f.current);
        let start = old.map_or_else(|| CompartmentState::reference(out.snapshot.subject), |c| c.current.stocks);
        let finish = &out.snapshot.stocks;
        let water = |s: &CompartmentState| s.ecf_l() + s.intracellular_volume_l;
        let delta_gut = x.stomach_water_ml - before.stomach_water_ml;
        let input = x.ingested.sum - before.ingested.sum;
        let gut_output = x.absorbed.sum - before.absorbed.sum;
        let residual = water(finish) - water(&start) - out.audit.boundary.water_l
            + (delta_gut - input + gut_output) / 1000.;
        let mut report = serde_json::json!({
            "thirst_intensity":thirst(&out.snapshot),
            "avp_drive":renal::avp_drive(&out.snapshot),
            "thirst_bout_count":x.thirst_bout_count,
            "last_decision_us":x.last_decision_us, "refractory_us":x.refractory_us,
            "stomach_water_ml":x.stomach_water_ml,
            "cum_insensible_ml":x.vapour.sum, "cum_sweat_water_ml":x.sweat.sum,
            "cum_sweat_na_mmol":x.sweat_na.sum, "cum_sweat_k_mmol":x.sweat_k.sum,
            "cum_sweat_cl_mmol":x.sweat_na.sum + x.sweat_k.sum,
            "cum_diet_na_mmol":x.diet_na.sum, "cum_diet_k_mmol":x.diet_k.sum,
            "cum_diet_cl_mmol":x.diet_na.sum + x.diet_k.sum,
            "cum_thirst_ingested_ml":x.ingested.sum, "cum_thirst_absorbed_ml":x.absorbed.sum,
            "water_closure_residual_l":residual,
            "scope":"Autonomous stomach plus body water. Scheduled oral intake is counted on absorption."
        });
        if x.vessel.applied_log != 0. {
            report["vascular_tone"] = serde_json::json!({
                "svr_log_from_sodium":x.vessel.applied_log,
                "accommodated_volume_l":x.vessel.accommodated_l,
                "adapted_at1_offset":x.vessel.tone_offset,
                "scope":"Sodium expansion relative to the adapted inventory dilates systemic resistance through the vascular law shared with the reduced salt loop. Dilation only."
            });
        }
        Some(report)
    }
}
type DailyIntake = crate::living_body::daily::nutrition::Intake;
// End-exclusive pressure holds on the left of a scheduled segment.
// Do not turn the 15-second postural transient into new host protocols.
fn held_drive(mut d: Drive, tilt: &[(u64, Pump)], at: u64) -> Drive {
    if let Some((_, pump)) = tilt.get(tilt.partition_point(|h| h.0 <= at)) {
        d.pump = *pump;
    }
    d
}

#[derive(Clone)]
struct Sources<'a> {
    // Renal owner accepts an owned Vec. Reuse its capacity across the
    // solve, returning it empty even on the last successful interior tick.
    scratch: &'a std::cell::Cell<Vec<FluxProposal>>,
    // Hand the validated commit directly to the next contiguous trial.
    // Neither the projected pump nor an owner's trial flux is reusable.
    next: std::cell::Cell<Option<(u64, CompartmentSnapshot)>>,
    tilt: &'a [(u64, Pump)],
    filtration: Option<&'a std::cell::RefCell<Filtration>>,
    intake: Option<&'a DailyIntake>,
    fluid: Option<FluidInput<'a>>,
    inventory: std::cell::Cell<FluidState>,
    circadian: Option<CircadianInput<'a>>,
    endocrine: std::cell::Cell<CircadianEndocrineState>,
    epithelium: std::cell::Cell<Option<crate::basal_immune_axis::Epithelium>>,
    blood_cells: Option<&'a hematopoiesis::Session<'a>>,
    // Scoped to the current physical tick. Preview, iron sampling and
    // rejected Newton attempts cannot publish a carbon receipt.
    work: std::cell::Cell<Option<metab::WorkGas>>,
    liver: Option<&'a liver::Module>,
    meal: Option<&'a crate::gi_transit::MealTrace>,
    drink: Option<&'a crate::systemic_homeostasis_t2::drink::Trace>,
    pressure: Option<PressureFeedback<'a>>,
}

// A debit that exactly exhausts the visible stock can still overdraw
// its compensated value. Use the same addition as the commit. A valid
// carry is bounded by opening * EPSILON (at most two adjacent steps).
fn limit_debit(opening: f64, carry: f64, delta: &mut f64, demand: f64) -> f64 {
    let available = opening + *delta;
    let actual = demand.min(available.max(0.));
    *delta = if available > 0. && actual == available { -opening } else { *delta - actual };
    let debit = *delta;
    for _ in 0..2 {
        if credited(opening, *delta, carry).0 >= 0. { break; }
        *delta = delta.next_up();
    }
    actual - (*delta - debit)
}

/// Resolve the common substrate budget once from the left edge. The
/// resulting channel transfers are independently balanced and retain
/// their original owners regardless of proposal evaluation order.
fn finite_transfers(
    meal: Option<crate::gi_transit::nutrients::Export>,
    start: &CompartmentSnapshot, nefa_carry: f64, d: &Drive, fuel: metab::Fuel, urine: f64,
    proposals: &mut Vec<FluxProposal>, energy: Option<metab::MealEnergy>,
) -> Result<(f64, Option<metab::Calorimetry>), String> {
    let shunt = d.hepatic.filter(|v| start.time_h >= v.cirrhosis_at_h)
        .map_or(0., |v| v.portosystemic_shunt_frac);
    let (rate, bypass) = liver::nitrogen_rates(start, shunt);
    let mut f = metab::substrates(start, fuel, d.finite_energy.unwrap_or_default(),
        d.metabolism.fasting, d.pulmonary.map_or(0., |v| v.sepsis), rate, meal);
    let spill = f.deaminated_n * bypass;
    // The gut exports post-first-pass amino N. Count the other atoms
    // once on dietary entry, never as negative urinary excretion.
    let first_pass = meal.map_or(0., |x| x.splanchnic_urea_n_mmol);
    let (history, dnl) = if let Some(input) = energy {
        let p = proposals.iter().find(|p| p.channel == FluxChannel::Metabolism)
            .ok_or("missing meal energy owner")?;
        let (q, dnl) = f.partition(start, &p.delta, input, first_pass)?;
        (Some(q), dnl)
    } else { (start.calorimetry, 0.) };
    let formed = (f.deaminated_n - spill + first_pass) * 0.5;
    let excreted = renal::urinary_urea(start, start.derived.gfr_ml_min, urine, formed);
    if !proposals.iter().any(|p| p.channel == FluxChannel::Hepatic) {
        proposals.push(FluxProposal::new(FluxChannel::Hepatic, Transfers::default(), Boundary::default()));
    }
    for p in proposals {
        let x = &mut p.delta;
        let b = &mut p.boundary;
        match p.channel {
            FluxChannel::Metabolism => {
                x.d_muscle_protein_kg = f.protein_kg;
                x.d_amino_acid_ecf_mmol = f.diet_n - f.protein_kg * PROTEIN_N;
                b.amino_acid_n_mmol = f.diet_n;
                x.d_adipose_tg_kg = f.dietary_fat + dnl - f.mobilized * KG_PER_NEFA;
                b.adipose_tg_kg = f.dietary_fat;
                // The old glucose rate already includes GNG. Relabel the
                // glycerol leg as internal; never add it a second time.
                x.d_glucose_mmol -= f.unavailable_c6;
                b.glucose_equiv_mmol -= f.unavailable_c6;
                // Net esterification reverses hydrolysis on BOTH subledgers.
                // The precursor has already left the carbohydrate/AA pools.
                // Do not add another glucose credit or a dietary TG import.
                let hydrolysis = f.mobilized - dnl / KG_PER_NEFA;
                b.internal_glycerol_c6_mmol = hydrolysis / 6.;
                let actual = limit_debit(start.stocks.nefa_ecf_mmol, nefa_carry,
                    &mut x.d_nefa_mmol, f.unsupported_nefa);
                b.nefa_mmol -= hydrolysis + actual;
            }
            FluxChannel::AcidBase => {
                x.d_k_ecf_mmol -= 480. * f.protein_kg;
                x.d_k_icf_mmol += 480. * f.protein_kg;
            }
            FluxChannel::Hepatic => {
                x.d_amino_acid_ecf_mmol = -f.deaminated_n;
                x.d_ammonia_umol += 1000. * spill;
                x.d_urea_mmol = formed;
                b.amino_acid_n_mmol = first_pass;
            }
            FluxChannel::Renal => {
                x.d_urea_mmol = -excreted;
                b.urea_mmol = -excreted;
            }
            _ => continue,
        }
        p.validate(p.owner)?;
    }
    Ok((spill, history))
}

// The bus mixes electrolytes over one ECF. Couple the electrolyte-free
// component of scheduled oral water and net clearance to that same pool.
// Plasma receives the gut receipt and pays the kidney. Cells draw from ISF.
// After a paired PV -> ISF transfer q, the plasma increment should be
// f * (incoming - outgoing - cell_gain). Lung water has a separate owner.
// Limit the exchange to actual water in transit: never repartition old
// oedema, isotonic loads or an independent cell shift.
fn oral_exchange_l(
    x: &CompartmentState, incoming: f64, outgoing: f64, cell_gain: f64,
) -> f64 {
    let f = x.plasma_volume_l / (x.plasma_volume_l + x.interstitial_volume_l);
    ((1. - f) * (incoming - outgoing) + f * cell_gain).clamp(-outgoing, incoming)
}

#[test]
fn oral_exchange_tracks_only_free_water() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let x = CompartmentState::reference(subject);
        for (incoming, outgoing, cell) in [(0.02, 0.001, 0.01), (0., 0.015, -0.008)] {
            let q = oral_exchange_l(&x, incoming, outgoing, cell);
            let pv = incoming - outgoing - q;
            let isf = q - cell;
            assert!((pv / x.plasma_volume_l - isf / x.interstitial_volume_l).abs() < 1e-15);
            assert!((pv + isf + cell - (incoming - outgoing)).abs() < 1e-15);
        }
        assert_eq!(oral_exchange_l(&x, 0., 0., -0.01), 0.);
        assert_eq!(oral_exchange_l(&x, 1e-9, 0., 0.01), 1e-9);
        assert_eq!(oral_exchange_l(&x, 0., 1e-9, -0.01), -1e-9);
    }
}

fn one(
    state: &mut ConservationBusState,
    d: &Drive,
    sources: Option<&Sources<'_>>,
    order: FluxExecutionOrder,
    us: u64,
) -> Result<(BalanceAudit, f64, renal::RenalAmounts), String> {
    // Use the same stocks for binding, filtration, and the physical
    // transfer. Recompute on retries and from the saved left anchor.
    // Never feed the observation-time pressure over an earlier cell.
    let bare = match sources.and_then(|src| src.next.take()) {
        Some((at, mut snap)) if at == state.elapsed_us
            && at.checked_add(us).is_some_and(|end| end <= MAX_US) => {
            snap.calorimetry = state.nitrogen.calorimetry;
            snap.dt_h = us as f64 / HOUR_US as f64;
            snap.oral_limit_ml = state.oral_limit_ml;
            snap.oral_withdrawal = state.oral_withdrawal;
            snap.oral_duct = state.oral_duct;
            snap
        }
        _ => state.snapshot(us)?,
    };
    let mut corrected;
    let d = if let Some(link) = sources.and_then(|s| s.pressure.as_ref()) {
        corrected = *d;
        corrected.pump = (link.resolve)(state.elapsed_us, corrected, CompartmentSnapshot { dt_h: 0., ..bare })?;
        &corrected
    } else { d };
    let liver = sources.and_then(|s| s.liver);
    let mut drink = sources.and_then(|s| s.drink)
        .map(|d| d.receipt(state.elapsed_us, state.elapsed_us + us));
    let mut receipt = sources.and_then(|s| s.meal)
        .map(|meal| meal.receipt(state.elapsed_us, state.elapsed_us + us))
        .unwrap_or_default();
    let intake=sources.and_then(|s|s.intake);
    let nutrients = intake.and_then(|day| {
        let (food, water, nutrients) = day.receipt(state.elapsed_us, state.elapsed_us + us);
        receipt = food;
        drink = Some(water);
        nutrients.map(|r| {
            (r, crate::lipoprotein_tg::daily_capacity(day.ledger.lipid(), state.elapsed_us))
        })
    });
    let mut metabolism = d.metabolism;
    if us != 0 {
        // These are net rates, not independently identified lines. Reject
        // overlapping owners only on actual delivery of the same substrate.
        if metabolism.glucose_intake_mmol_h > 0.
            && (receipt.systemic_mg > 0. || receipt.iv_glucose_mg > 0.)
        {
            return Err("duplicate glucose input: choose GI delivery or net glucose_intake_mmol_h".into());
        }
        if metabolism.insulin_infusion_pmol_h > 0. && receipt.iv_insulin_pmol > 0. {
            return Err("duplicate insulin input: GI infusion overlaps a host insulin drive".into());
        }
        let per_h = HOUR_US as f64 / us as f64;
        // Daily GI receipts travel separately from the caller prescription.
        // The metabolism owner books oral_rate once, including late tails.
        if intake.is_none() {
            metabolism.glucose_intake_mmol_h += (receipt.systemic_mg + receipt.iv_glucose_mg) / 180.16 * per_h;
        } else if receipt.iv_glucose_mg != 0. {
            return Err("daily GI cannot supply IV glucose".into());
        }
        metabolism.insulin_infusion_pmol_h += receipt.iv_insulin_pmol * per_h;
    }
    let m = metab::Module::new(metabolism);
    let k = renal::Module::new(d.renal)?;
    let lung = d.pulmonary.map(|drive| lung::Module { drive });
    let engine = match (&lung, liver) {
        _ if d.acid_only => ConservationStepEngine::new(&[&m]),
        (Some(l), Some(h)) => ConservationStepEngine::new(&[&m, &k, l, h]),
        (Some(l), None) => ConservationStepEngine::new(&[&m, &k, l]),
        // An isolated duct transport challenge owns bilirubin only.
        // Do not start a second meal, fast or acid challenge as a side effect.
        (None, Some(h)) if d.duct_only => ConservationStepEngine::new(&[h]),
        (None, Some(h)) => ConservationStepEngine::new(&[&m, &k, h]),
        _ => ConservationStepEngine::new(&[&m, &k]),
    }?;
    let (start, law, _, extra, next_withdrawal) = d.project_budget(bare)?;
    // Some(zero) is an empty meal interval, not a request for basal feeding.
    let unified = intake.is_some_and(|day| day.unified);
    // One handoff for ALL meal compositions. A trace of fat or protein
    // cannot select a different fuel model or latch it across a restart.
    let chronic = us > 0 && intake.is_some_and(|day| day.chronic_at(state.elapsed_us));
    let posting = nutrients.map(|(r, lpl)| r.post(&start, us, lpl));
    let meal = unified.then(|| posting.as_ref().map(|x| x.export).unwrap_or_default());
    let minerals = unified.then(|| {
        let [ca, po4, mg] = crate::bone_mineral::dietary_fractions(start.derived.minerals.calcitriol_pg_ml);
        nutrients.map_or([0.; 3], |(r, _)| [
            po4 * r.phosphate_mmol, mg * r.magnesium_mmol, ca * r.calcium_mmol,
        ])
    });
    let mut parcel = sources.and_then(|src| src.fluid.map(|input|
        input.trial(src.inventory.get(), state.elapsed_us, us, &start, d)
    )).transpose()?;
    let circ_clock = sources
        .and_then(|s| s.circadian)
        .map_or_else(ClockSample::default, |c| (c.sample_at)(state.elapsed_us));
    let mut endo = sources.map_or(CircadianEndocrineState::REST, |s| s.endocrine.get());
    let circ_mod = endo.modulation(start.subject, circ_clock);
    let em = metab::EndocrineMod {
        egp_mult: circ_mod.egp_mult,
        lipolysis_mult: circ_mod.lipolysis_mult,
        beta_mult: circ_mod.beta_mult,
        si_mult: circ_mod.si_circ_sleep,
        mct1_brain: circ_mod.mct1_brain,
        // Left-edge endocrine history, including checkpointed time without intake.
        starv: if metabolism.fasting && metabolism.insulin_deficiency == 0. {
            let t = (endo.since_meal_h - 40.).max(0.);
            ((0.58 - circ_mod.leptin_rel) / 0.16).clamp(0., 1.) * (t / (t + 40.))
        } else { 0. },
    };
    // The same equations advance matched no-dose and stimulated arms. Only
    // intestinal appearance drives the incretin filter. Systemic input does not.
    let mut fed = state.fed;
    // Sample the left edge even on a rejected trial. Both producers read
    // the same clock. Neither one owns a second cytokine integrator.
    let at_us = state.elapsed_us;
    let epithelial = sources.and_then(|s| s.epithelium.get());
    let immune = epithelial.map_or_else(||
        d.innate.map_or(crate::basal_immune_axis::State::REST, |c| c.at(at_us)), |e| e.state);
    let mut gains = sources.and_then(|s| s.meal).and_then(|trace| trace.response);
    if immune.sensitivity() != 1. && d.metabolism.glucose_model.is_some_and(metab::GlucoseModel::two_pool) {
        gains.get_or_insert_with(Default::default).peripheral *= immune.sensitivity();
    }
    if let Some((r,_))=nutrients {
        // Portal enrichment = absorbed N flux / reference portal flow
        // (1050 mL/min, pk_barrier). No invented systemic amino acid pool.
        if us>0 && r.portal_aa_n_mmol>0. {
            let g=gains.get_or_insert_with(Default::default);
            g.beta *= r.beta_gain(us);
        }
    }
    let oral_rate = if us == 0 { 0. } else {
        receipt.systemic_mg / 180.16 * (HOUR_US as f64 / us as f64)
    };
    let (debt, clearance) = d
        .pulmonary
        .map_or((0., 1.), |l| oxygen_debt(&start, l.sepsis));
    let withdrawn = d.haemorrhage.is_some_and(|w| w.course.transferred_l(start.time_h).0 > 0.);
    let (shock, disposal) = if withdrawn && !d.acid_only && !d.duct_only {
        haemorrhagic_oxygen_debt(&start)
    } else { (0., 1.) };
    // Pulmonary hypoxia and low flow can describe the same oxygen debt.
    // Take the larger source and the more impaired sink, never their sum.
    let clearance = clearance.min(disposal);
    // Advance a trial cell only. On a rejected Newton solve neither the
    // cell nor its matched lactate/bicarbonate transfer is committed.
    let mut cell = state.mito.unwrap_or(MitoState::REST_LIVE);
    let eff = cell.eff();
    // SI modulates recruited insulin action. Scaling a negative deviation
    // would reverse the sign of adaptation under basal insulin deficiency.
    let gains = if fed.is_some_and(|s| s.recruited()) && metabolism.glucose_model == Some(metab::GlucoseModel::TwoPoolLinear) {
        Some(gains.unwrap_or_default().with_capacity(eff))
    } else { gains };
    let mut ambient = start;
    let mut acid = debt;
    let free = d.metformin.map_or(0., |m| m.free_um(start.time_h, start.dt_h, law.gfr_ml_min));
    let input = BioInput::from_bus(&start.stocks,
        fed.map_or(oral_rate / (oral_rate + 0.5), |s| s.incretin), metabolism.exercise, free).with_pi_avail(start.pi_avail());
    // Only the untagged stock is available for background removal.
    ambient.stocks.lactate_ecf_mmol -= cell.tagged_mmol;
    let input = if oral_rate == 0. && metabolism == d.metabolism {
        resting_input(input, d)
    } else { input };
    acid += cell.advance_live(input, start.stocks.ecf_l(), start.dt_h, clearance)?;
    // The usual renal and metabolic channels also carry albumin.
    let mut proposals = sources.map_or_else(Vec::new, |s| s.scratch.take());
    proposals.reserve(8);
    let age = state.elapsed_us.saturating_sub(d.treatment_start_us) as f64 / 3.6e9;
    let mut urine_ml_min = 0.;
    let mut displaced_water_ml = 0.;
    let mut amounts = renal::RenalAmounts::default();
    let mut fuel = metab::Fuel::default();
    let mut work = sources.and_then(|s| s.work.get());
    for module in engine.ordered(order) {
        // Append into one owned batch. Only touch the new channels:
        // feedback, donor bounds and canonical commit order are unchanged.
        let first = proposals.len();
        if d.acid_only {
            proposals.extend([FluxChannel::Metabolism, FluxChannel::AcidBase]
                .map(|ch| FluxProposal::new(ch, Transfers::default(), Boundary::default())));
        } else if module.owner() == k.owner() {
            let parcel = k.with_evaporation(&start, law, Some(age),
                d.maintenance_intake.unwrap_or_default(), parcel.as_ref().map_or(0., |p| p.vapour), proposals, minerals)?;
            urine_ml_min = parcel.urine_ml_min;
            displaced_water_ml = parcel.displaced_water_ml;
            amounts = parcel.amounts;
            proposals = parcel.proposals;
        } else if module.owner() == m.owner() {
            let packet = m.with_fuel(&ambient, clearance, &mut fed, gains, oral_rate,
                d.cycling_reserve.map(|r| metab::Module::aerobic_reserve(r, eff)), work.as_mut(), intake.is_some(), &mut fuel, em);
            proposals.extend(packet?);
        } else if module.owner() == OwnerDomain::LiverCoagBrain && !d.duct_only {
            proposals.extend(liver.ok_or("missing hepatic owner")?.with_albumin(&start, true, immune.synthesis())?);
        } else {
            proposals.extend(module.propose(&start)?);
        }
        let mix = d.renal.oral_law == crate::systemic_homeostasis_t2::drink::Law::OralV6;
        // Read the renal owner's donor-limited, maintenance-net debit.
        // Bound access by *prior* oral credit. Only committed urine below
        // consumes that credit, and only Fluid may move interstitial water.
        let free_out = if mix && start.oral_limit_ml > 0. {
            proposals[first..].iter().find(|p| p.channel == FluxChannel::Renal).map_or(0., |p| {
                let w = &p.delta;
                let salt = (-(w.d_na_ecf_mmol + w.d_k_ecf_mmol)).max(0.);
                renal::oral_water_limit_ml(-1000. * w.d_water_plasma_l, salt, 0.)
                    .min(start.oral_limit_ml) / 1000.
            })
        } else { 0. };
        for p in &mut proposals[first..] {
            if p.channel == FluxChannel::Fluid {
                if mix {
                    let free_in = drink.map_or(0., |a| {
                        renal::oral_water_limit_ml(a.water_ml, a.sodium_mmol, a.potassium_mmol)
                    }) / 1000.;
                    let q = oral_exchange_l(&start.stocks, free_in, free_out, p.delta.d_water_icf_l);
                    p.delta.d_water_plasma_l -= q;
                    p.delta.d_water_isf_l += q;
                }
                if let Some(a) = &parcel {
                    let cl = a.na + a.k;
                    // Both gut routes enter plasma. The local dermal
                    // donor for sweat is interstitial water.
                    let net_l = (a.absorbed - a.sweat_ml) / 1000.;
                    // Sweating skin can draw replacement water from the
                    // perfusing plasma if the latter is relatively overfilled.
                    // Limit to ongoing secretion and the left-edge surplus:
                    // no instantaneous redistribution of this cell's drinks.
                    let refill = if a.sweat_ml > 0. {
                        let x = &start.stocks;
                        let r = CompartmentState::reference(start.subject);
                        let fraction = r.plasma_volume_l / (r.plasma_volume_l + r.interstitial_volume_l);
                        let surplus = x.plasma_volume_l - (x.plasma_volume_l + x.interstitial_volume_l) * fraction;
                        surplus.max(0.).min(a.sweat_ml / 1000.)
                    } else { 0. };
                    p.delta.d_water_plasma_l += a.absorbed / 1000. - refill;
                    p.delta.d_water_isf_l += refill - a.sweat_ml / 1000.;
                    p.delta.d_na_ecf_mmol += a.na;
                    p.delta.d_k_ecf_mmol += a.k;
                    p.delta.d_cl_ecf_mmol += cl;
                    p.delta.svr_log_delta += a.svr_log;
                    p.boundary.water_l += net_l;
                    p.boundary.sodium_mmol += a.na;
                    p.boundary.potassium_mmol += a.k;
                    p.boundary.chloride_mmol += cl;
                }
                if let Some(a) = drink {
                    // The gut contributes only what crossed its boundary.
                    // The source uses the existing thermal Na/Cl convention.
                    // Fluid owns extrarenal exchange. An existing boundary
                    // debit takes precedence over the reduced daily budget.
                    // Renal urine belongs to a separate channel.
                    let loss = intake.map_or(0., |day| {
                        let fluid_closure_active = day.fluid_closure_active || p.boundary.water_l < 0.;
                        crate::living_body::daily::nutrition::net_loss_ml(us, fluid_closure_active)
                    });
                    let liters = (a.water_ml-loss) / 1000.;
                    let chloride = nutrients.map_or_else(||a.sodium_mmol + if intake.is_some() {a.potassium_mmol} else {0.},|(r,_)|r.chloride_mmol);
                    p.delta.d_water_plasma_l += liters;
                    p.delta.d_na_ecf_mmol += a.sodium_mmol;
                    p.delta.d_k_ecf_mmol += a.potassium_mmol;
                    p.delta.d_cl_ecf_mmol += chloride;
                    p.boundary.water_l += liters;
                    p.boundary.sodium_mmol += a.sodium_mmol;
                    p.boundary.potassium_mmol += a.potassium_mmol;
                    p.boundary.chloride_mmol += chloride;
                }
            }
            if p.channel == FluxChannel::Metabolism {
                if let Some(x) = &posting {
                    p.delta.d_cm_tg_mmol += x.cm_tg_mmol;
                    p.boundary.cm_tg_mmol += x.cm_tg_mmol;
                    p.delta.d_scfa_mmol += x.scfa_mmol;
                    p.boundary.scfa_mmol += x.scfa_mmol;
                    p.delta.d_glucose_mmol += x.glucose_mmol;
                    p.boundary.glucose_equiv_mmol += x.glucose_mmol;
                }
            }
            if p.channel == FluxChannel::Metabolism && receipt.first_pass_storage_mg != 0. {
                // The direct first-pass store bypasses ECF. Disposal stays
                // outside the bus. Live insulin secretion is already in m.
                let mut stored = receipt.first_pass_storage_mg / 180.16;
                if chronic {
                    // Same saturation as Host::turnover (1 - 0.5 * L/L0).
                    // At capacity the rest of portal extraction remains
                    // disposal, available for oxidation or lipogenesis.
                    let room = 2. * metab::LIVER0 - start.stocks.liver_glycogen_mmol
                        - p.delta.d_liver_glycogen_mmol;
                    stored = stored.min(room.max(0.));
                }
                p.delta.d_liver_glycogen_mmol += stored;
                p.boundary.glucose_equiv_mmol += stored;
            }
            if acid != 0. {
                match p.channel {
                    FluxChannel::Metabolism => {
                        p.delta.d_lactate_mmol += acid;
                        p.boundary.lactate_mmol += acid;
                    }
                    FluxChannel::AcidBase => {
                        p.delta.d_hco3_ecf_mmol -= acid;
                        p.boundary.bicarbonate_mmol -= acid;
                    }
                    _ => {}
                }
            }
            p.validate(module.owner())?;
        }
    }
    if liver.is_none() && !d.acid_only && !d.duct_only {
        if let Some(p) = liver::background_albumin(&start, immune.synthesis()) {
            p.validate(OwnerDomain::LiverCoagBrain)?;
            proposals.push(p);
        }
    }
    // Attach the interval packet before Newton. A rejected trial never changes
    // the next attempt's absolute time. Never instantiate a second heme channel.
    if let Some(Withdrawal { course, .. }) = d.haemorrhage {
        if let Some(packet) = course.proposal(start.subject, &start.stocks, state.elapsed_us, us)? {
            packet.validate(packet.owner)?;
            // Rebase only the trial memory. It is published with the rest
            // of the fluid parcel on acceptance, never on a rejected trial.
            if let Some(a) = &mut parcel {
                if sources.and_then(|s| s.fluid).is_some_and(|f| f.salt_tone(d)) {
                    a.next.vessel.withdraw(start.subject, &start.stocks, -packet.boundary.sodium_mmol);
                }
            }
            if let Some(p) = proposals.iter_mut().find(|p| p.channel == packet.channel) {
                if p.delta.d_rbc_l != 0. || p.delta.d_water_plasma_l != 0. {
                    return Err("conflicting haemostasis volume owners".into());
                }
                p.delta.add(&packet.delta);
                p.boundary.add(packet.boundary);
                p.validate(p.owner)?;
            } else {
                proposals.push(packet);
            }
        }
    }
    let energy = intake.filter(|_| chronic)
        .map(|day| metab::MealEnergy {
            reference_kcal: day.work_kcal(state.elapsed_us, state.elapsed_us + us),
            // The ledger includes C6 made from cleared portal propionate
            // in glucose storage. Fund it once, outside oral signalling.
            carbohydrate_kcal: receipt.portal_mg * 0.004
                + posting.as_ref().map_or(0., |x| x.glucose_mmol * 0.18016 * 4.),
            urinary_glucose_kcal: amounts.glucose_mmol * 0.18016 * 4.,
            medium_chain_kg: nutrients.map_or(0., |(r,_)| r.emulsified_g * 0.0001),
        });
    let (spill, history) = if !d.acid_only && !d.duct_only {
        finite_transfers(meal, &start, state.carry.nefa_ecf_mmol, d, fuel, urine_ml_min,
            &mut proposals, energy)?
    } else { (0., start.calorimetry) };
    if shock > 0. {
        let retained = lactate_retained(start.dt_h, clearance);
        // Pulmonary debt is already a net increment. Compare like units.
        let extra = shock - debt / retained;
        if extra > 0. {
            shock_glycolysis(&start, state.carry.muscle_glycogen_mmol, extra, retained, &mut proposals)?;
        }
    }
    // When no respiratory controller is running, recruit the same finite
    // room-air CO2 response as exercise. Continue washout after reperfusion.
    if withdrawn && d.pulmonary.is_none() && !d.ventilation && !d.work_respiration
        && (shock > 0. || start.stocks.paco2_mmhg < 40.) {
        let dc = lung::exercise_gases(&start, true, None).0;
        let p = FluxProposal::new(FluxChannel::Pulmonary,
            Transfers { d_paco2_mmhg: dc, ..Default::default() }, Boundary::default());
        p.validate(p.owner)?;
        proposals.push(p);
    }
    // Reconcile only the internally matured minus retired cells. The
    // existing trauma/GI packet owns external cells and the plasma boundary.
    let next_cells = if let Some(m) = sources.and_then(|s| s.blood_cells) {
        let row = proposals.iter_mut().find(|p| p.channel == FluxChannel::Haemostasis);
        let external = row.as_ref().map_or(0., |p| p.delta.d_rbc_l);
        let shunt = d.hepatic.filter(|h| start.time_h >= h.cirrhosis_at_h)
            .map_or(0., |h| h.portosystemic_shunt_frac);
        let (tick, net) = m.trial(&start, d.structural_capacity(start.time_h, start.subject) * 105.,
            state.elapsed_us, us, external, shunt,
            circ_clock.has_daily_schedule.then_some(circ_mod.cort_rel), immune.iron(),
            intake.filter(|day| day.unified).map(|day|
                (nutrients.map_or(0., |(r,_)| r.duodenal_fe_mg), day.standard_fe_mg_day)))?;
        if net != 0. {
            let p = match row {
                Some(p) => p,
                None => {
                    proposals.push(FluxProposal::new(FluxChannel::Haemostasis,
                        Transfers::default(), Boundary::default()));
                    proposals.last_mut().unwrap()
                }
            };
            p.delta.d_rbc_l += net;
            p.boundary.rbc_l += net;
            p.validate(OwnerDomain::LiverCoagBrain)?;
        }
        Some((m,tick))
    } else { None };
    let committed = engine.commit(state, us, start, &mut proposals, Some(d));
    if let Some(src) = sources {
        proposals.clear();
        src.scratch.set(proposals);
    }
    let Commit { audit, mut snapshot } = committed?;
    state.nitrogen.calorimetry = history;
    snapshot.calorimetry = history;
    if let Some(src) = sources {
        src.next.set(Some((state.elapsed_us, snapshot)));
    }
    if let Some((m,tick)) = next_cells { m.tick.set(tick); }
    if let Some(window) = sources.and_then(|s| s.filtration) {
        let mut cells = window.borrow_mut();
        let end = state.elapsed_us;
        let from = end.saturating_sub(24 * HOUR_US);
        while cells.front().is_some_and(|c| c.1 <= from) { cells.pop_front(); }
        while cells.back().is_some_and(|c| c.1 > end - us) { cells.pop_back(); }
        // Preserve the five-minute filtration history contract. A single
        // held filtration rate applies across the entire accepted trial.
        let binding = Binding(binding_ratio(&start));
        let mut at = end - us;
        while at < end {
            let next = at.saturating_add(TICK).min(end);
            cells.push_back(FilterCell(at, next, law.gfr_ml_min, Some(binding)));
            at = next;
        }
    }
    if !d.duct_only && !d.acid_only {
        state.nitrogen.add(us, d.metabolism.fasting,
            [audit.boundary.amino_acid_n_mmol, -audit.boundary.urea_mmol, spill, audit.boundary.adipose_tg_kg]);
    }
    if let (Some(src), Some(mut cell)) = (sources, work) {
        cell.end_us = state.elapsed_us;
        src.work.set(Some(cell));
    }
    state.fed = fed;
    state.mito = Some(cell);
    let urine = urine_ml_min * us as f64 / 6e7;
    // Only accepted increments consume this bound. Use the same donor
    // fraction as urine. Today's receipt first drives the next left edge.
    if extra > 0. || displaced_water_ml > 0. {
        let used = if extra > 0. { urine * (extra / law.urine_flow_ml_min) } else { 0. };
        // Only retire exposure here. The renal proposal already carries
        // the net water boundary, including the reduced maintenance intake.
        state.oral_limit_ml = (state.oral_limit_ml - used - displaced_water_ml).max(0.);
    }
    if let Some(a) = drink.filter(|_| !d.suppress_dilution) {
        state.oral_limit_ml += renal::oral_water_limit_ml(a.water_ml, a.sodium_mmol, a.potassium_mmol);
    }
    if let (Some(src), Some(mut a)) = (sources, parcel) {
        a.next.vapour.add(amounts.insensible_water_ml);
        src.inventory.set(a.next);
        if !d.suppress_dilution { state.oral_limit_ml += a.absorbed; }
    }
    // Keep the controller only while an absorbed-water budget exists.
    // This also covers the oral_limit_ml guards on both fast paths.
    [state.oral_withdrawal, state.oral_duct] =
        if state.oral_limit_ml > 0. { next_withdrawal } else { [0.; 2] };
    if let Some(src) = sources {
        let ins_rel = start.stocks.insulin_plasma_pmol / (start.stocks.plasma_volume_l * 25.49);
        let ket_mm = start.stocks.ketone_ecf_mmol / start.stocks.ecf_l();
        let fed_sig = fed.map_or(0.0, |f| f.incretin_signal());
        endo.advance(
            us,
            circ_clock,
            EndocrineInputs {
                insulin_rel: ins_rel,
                ketone_mm: ket_mm,
                oral_rate_mmol_h: oral_rate,
                fed_signal: fed_sig,
                fasting: metabolism.fasting,
                adipose_ratio_override: Some(adipose_ratio(&start.stocks, start.subject)),
                exo_gc_potency: 0.0,
            },
        );
        src.endocrine.set(endo);
        if let Some(r) = intake.filter(|d| d.unified).map(|d| d.colon_reference) {
            let left = epithelial.unwrap_or_else(|| crate::basal_immune_axis::Epithelium::start(r, immune));
            src.epithelium.set(Some(left.advance(r, d.innate, at_us, us,
                nutrients.map_or(0., |(r, _)| r.scfa_mmol))));
        }
    }
    Ok((audit, urine, amounts))
}

fn adaptive(
    state: &mut ConservationBusState,
    d: &Drive,
    sources: Option<&Sources<'_>>,
    order: FluxExecutionOrder,
    us: u64,
    sub: &mut u32,
    mut sepsis: Option<&mut SepsisExtrema>,
) -> Result<(BalanceAudit, f64, renal::RenalAmounts), String> {
    // Treatment edges can be off the five-minute grid. Split at a real
    // decision, not at a caller observation or adaptive retry.
    let mut until_tick = if sources.is_some_and(|src| src.fluid.is_some()) {
        TICK - state.elapsed_us % TICK
    } else { us };
    let tilt = sources.map_or(&[][..], |s| s.tilt);
    // Split the ordered transition in halves to bound stack depth. All
    // stateful owners advance on the same accepted subintervals. A replay
    // still starts on the ordinary five-minute left anchor.
    if !tilt.is_empty() {
        let first = tilt.partition_point(|h| h.0 <= state.elapsed_us);
        let last = tilt.partition_point(|h| h.0 < state.elapsed_us + us);
        if first < last {
            until_tick = until_tick.min(tilt[(first + last) / 2].0 - state.elapsed_us);
        }
    }
    if us > until_tick {
        let (mut a, ua, mut ma) = adaptive(state, d, sources, order, until_tick, sub, sepsis.as_deref_mut())?;
        let (b, ub, mb) = adaptive(state, d, sources, order, us - until_tick, sub, sepsis)?;
        a.include_maxima(&b);
        a.boundary.add(b.boundary);
        ma.add_scaled(mb, 1.);
        return Ok((a, ua + ub, ma));
    }
    let active;
    let d = if tilt.is_empty() { d } else {
        active = held_drive(*d, tilt, state.elapsed_us);
        &active
    };
    match one(state, d, sources, order, us) {
        Ok(a) => {
            // The bare stock snapshot lacks operating-point pressure and
            // patient-specific filtration. Sample only accepted substeps.
            if let Some(window) = sepsis {
                window.observe(state.elapsed_us, &d.project(state.snapshot(0)?)?.0);
            }
            Ok(a)
        }
        Err(e) if us > 1 && e.contains("subdivide") => {
            *sub += 1;
            let mut trial = *state;
            let half = us / 2;
            let (mut a, ua, mut ma) = adaptive(&mut trial, d, sources, order,
                half, sub, sepsis.as_deref_mut())?;
            let (b, ub, mb) = adaptive(&mut trial, d, sources, order,
                us - half, sub, sepsis)?;
            a.include_maxima(&b);
            a.boundary.add(b.boundary);
            ma.add_scaled(mb, 1.);
            *state = trial;
            Ok((a, ua + ub, ma))
        }
        Err(e) => Err(e),
    }
}
// The preview at a fractional save must never change the fixed physical
// grid. An actual change of treatment commits the preview as a new anchor.
pub(crate) const TICK: u64 = 300_000_000;
// Decode bound only, referenced by the shared marrow validator. A 124b
// observation can be part-way through an old 900 s cell. Never step it.
pub(crate) const QUIET_TICK: u64 = 3 * TICK;
const WEEK: u64 = 7 * 24 * HOUR_US;
pub(crate) const CAPACITY_STEP: u64 = 4 * 24 * HOUR_US;
const IRON: u64 = crate::iron_heme::flux::TICK;

// Absolute first sample, next grid boundary after the run, mL/min.
// A long accepted step may cover many iron ticks. Hold the last committed
// left observation across those ticks, without creating a future sample.
pub(crate) type IronRun = (u64, u64, f64);

// Pair filtration and binding on the existing committed left holds.
// These observations are transient, never new transfers or saved state.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RenalSample {
    pub gfr_ml_min: f64,
    pub albumin_ratio: f64,
}
pub(crate) type SampleRun = (u64, u64, RenalSample);
pub(crate) type IronObserver<'a> =
    dyn Fn(u64, Drive, CompartmentSnapshot) -> Result<f64, String> + 'a;

fn binding_ratio(snap: &CompartmentSnapshot) -> f64 {
    let r = CompartmentState::reference(snap.subject);
    if snap.stocks.rbc_volume_l != r.rbc_volume_l
        || snap.stocks.plasma_volume_l != r.plasma_volume_l
        || snap.stocks.albumin_plasma_g != r.albumin_plasma_g {
        snap.pk.albumin_g_dl / (r.albumin_plasma_g / (10. * r.plasma_volume_l))
    } else { 1. }
}

fn iron_at(
    at: u64, state: &ConservationBusState, d: Drive, observe: Option<&IronObserver<'_>>,
) -> Result<RenalSample, String> {
    let snap = state.snapshot(0)?;
    let gfr_ml_min = match observe {
        Some(project) => project(at, d, snap)?,
        None => d.project(snap)?.0.derived.gfr_ml_min,
    };
    let albumin_ratio = binding_ratio(&snap);
    Ok(RenalSample { gfr_ml_min, albumin_ratio })
}
const MAX_BLOCK: u64 = 16 * 24 * HOUR_US;

impl Drive {
    fn stationary_protocol(&self) -> bool {
        !self.acid_only && self.finite_energy.is_none()
            && self.innate.is_none()
            && self.haemorrhage.is_none()
            && self.metformin.is_none()
            && self.cycling_reserve.is_none()
            && self.metabolism == metab::MetabolicDrive::default()
            && self.pulmonary.is_none()
            && self.hepatic.is_none()
            && !self.duct_only
            && !self.ventilation
            && self.injury.is_none()
            && self.renal.injury_severity == 0. && self.renal.injury_onset_h == 0.
            && self.age_origin.is_none()
    }
}

// Maximum fractional stock increment. Log resistances represent relative
// changes already. Even a subnormal stock stays on the resolved grid
// until it settles. Any departure from a zero stock forces a fine tick.
fn relative_change(a: &CompartmentState, b: &CompartmentState) -> f64 {
    let mut m = 0_f64;
    macro_rules! compare {
        ($($field:ident),+) => {$(
            if a.$field != b.$field {
                m = m.max((a.$field - b.$field).abs() / a.$field.abs());
            }
        )+};
    }
    compare!(
        plasma_volume_l,
        interstitial_volume_l,
        intracellular_volume_l,
        rbc_volume_l,
        extravascular_lung_water_l,
        sodium_ecf_mmol,
        potassium_ecf_mmol,
        potassium_icf_mmol,
        chloride_ecf_mmol,
        albumin_plasma_g,
        glucose_ecf_mmol,
        liver_glycogen_mmol,
        muscle_glycogen_mmol,
        ketone_ecf_mmol,
        lactate_ecf_mmol,
        nefa_ecf_mmol,
        insulin_plasma_pmol,
        glucagon_plasma_pmol,
        hco3_ecf_mmol,
        ammonia_plasma_umol,
        bilirubin_plasma_umol,
        clotting_factors_2_7_9_10_frac,
        hepatic_synthetic_reserve,
        paco2_mmhg,
        pao2_mmhg
    );
    m = m.max((a.urea_tbw_delta_mmol - b.urea_tbw_delta_mmol).abs() / 160.)
        .max((a.amino_acid_ecf_delta_mmol - b.amino_acid_ecf_delta_mmol).abs() / 35.84)
        .max((a.adipose_tg_delta_kg - b.adipose_tg_delta_kg).abs() / 13.5)
        .max((a.muscle_protein_delta_kg - b.muscle_protein_delta_kg).abs() / 6.2);
    for (delta, scale) in [
        (a.po4_ecf_delta_mmol - b.po4_ecf_delta_mmol, 12.32),
        (a.po4_icf_delta_mmol - b.po4_icf_delta_mmol, 416.),
        (a.mg_ecf_delta_mmol - b.mg_ecf_delta_mmol, 9.52),
        (a.mg_icf_delta_mmol - b.mg_icf_delta_mmol, 208.),
        (a.ca_ecf_delta_mmol - b.ca_ecf_delta_mmol, 26.32),
    ] {
        m = m.max(delta.abs()/scale);
    }
    let isf = crate::lymphatics::ISF_PLASMA_PROTEIN_RATIO;
    m = m.max((a.albumin_isf_delta_g - b.albumin_isf_delta_g).abs()
        / (43. * a.interstitial_volume_l * isf).max(1.));
    m.max((a.r_aff_log - b.r_aff_log).abs())
        .max((a.r_eff_log - b.r_eff_log).abs())
        .max((a.svr_log - b.svr_log).abs())
        .max((a.pvr_log - b.pvr_log).abs())
        .max((a.contractility_log - b.contractility_log).abs())
}

// Existing relative resolution of the stationary Chebyshev map.
// At a joint fixed point, small water/solute errors otherwise accumulate
// as apparent training. Never round the physical stocks or cell history.
// Do not suppress even tiny oral, respiratory, drug or metabolic signals.
const STATIONARY_REL: f64 = 1e-6;
fn adipose_ratio(stocks: &CompartmentState, subject: Subject) -> f64 {
    stocks.stores(subject).fat / CompartmentState::reference(subject).stores(subject).fat
}

fn resting_input(mut a: BioInput, d: &Drive) -> BioInput {
    if d.stationary_protocol() && d.renal == Default::default()
        && a.fed_signal == 0. && a.pao2_mmhg == 95.
        && [a.glucose_rel, a.insulin_rel, a.nefa_rel, a.ketone_rel, a.pi_avail]
            .iter().all(|r| (r - 1.).abs() < STATIONARY_REL)
    {
        a.glucose_rel = 1.;
        a.insulin_rel = 1.;
        a.nefa_rel = 1.;
        a.ketone_rel = 1.;
        a.pi_avail = 1.;
    }
    a
}

fn advance_mito_block(left: &ConservationBusState, next: &mut ConservationBusState, d: &Drive) -> Option<()> {
    let h = (next.elapsed_us - left.elapsed_us) as f64 / HOUR_US as f64;
    let mut m = left.mito.unwrap_or(MitoState::REST_LIVE);
    let a = BioInput::from_bus(&left.stocks, 0., 0., 0.);
    let b = BioInput::from_bus(&next.stocks, 0., 0., 0.);
    let input = BioInput {
        pao2_mmhg: (a.pao2_mmhg + b.pao2_mmhg) / 2.,
        pi_avail: (left.snapshot(0).ok()?.pi_avail() + next.snapshot(0).ok()?.pi_avail()) / 2.,
        glucose_rel: (a.glucose_rel + b.glucose_rel) / 2.,
        nefa_rel: (a.nefa_rel + b.nefa_rel) / 2.,
        ketone_rel: (a.ketone_rel + b.ketone_rel) / 2.,
        insulin_rel: (a.insulin_rel + b.insulin_rel) / 2.,
        ..a
    };
    let input = resting_input(input, d);
    if h < 1. {
        m.advance_live(input, left.stocks.ecf_l(), h, 1.).ok()?;
    } else {
        m.block(input, h)?;
    }
    next.mito = Some(m);
    Some(())
}

fn course_change(a: &ConservationBusState, b: &ConservationBusState) -> f64 {
    let h = b.mineral.difference(a.mineral);
    relative_change(&a.stocks, &b.stocks)
        .max(h[0].abs() / mineral::PTH0)
        .max(h[1].abs() / mineral::CALCITRIOL0)
        .max(h[2].abs() / mineral::FGF0)
}

// First-order Chebyshev super-time-stepping on the resolved five-minute
// map. Y_j = 2 Y_{j-1} - Y_{j-2} + 2 q F(Y_{j-1}) where F is a full
// compensated tick, q = ticks/m², and stage times are q j² ticks.
// This keeps stiff modes stable on the negative real axis. Projecting a
// single slope over days instead amplifies roundoff in the fast hormones.
// Apply the *same* recurrence to external boundaries and urine, independently
// of the stock computation. Every trial is private until all checks pass.
fn project_block(
    left: ConservationBusState,
    first: ConservationBusState,
    mut audit: BalanceAudit,
    ml: f64,
    mut parcel: renal::RenalAmounts,
    ticks: u64,
    d: &Drive,
    order: FluxExecutionOrder,
) -> Option<(ConservationBusState, BalanceAudit, f64, renal::RenalAmounts)> {
    let m = (ticks as f64).sqrt().ceil() as u64;
    let q = ticks as f64 / (m * m) as f64;
    let mut state = left;
    let mut dy = Transfers::default();
    let mut mineral_diff = [0.; 10];
    let mut db = Boundary::default();
    let (mut du, mut urine) = (0., 0.);
    let mut da = renal::RenalAmounts::default();
    let mut amounts = renal::RenalAmounts::default();
    let mut fine = first;
    let mut a = audit;
    let mut u = ml;
    audit.boundary = Boundary::default();
    for j in 1..=m {
        let factor = if j == 1 {
            q
        } else {
            fine = state;
            (a, u, parcel) = one(&mut fine, d, None, order, TICK).ok()?;
            if course_change(&state, &fine) >= STATIONARY_REL {
                return None;
            }
            audit.include_maxima(&a);
            2. * q
        };
        let mut flow = fine.stocks.actual(&state.stocks, &fine.carry, &state.carry);
        flow.scale(factor);
        dy.add(&flow);
        let step = fine.mineral.difference(state.mineral);
        for (v, inc) in mineral_diff.iter_mut().zip(step) { *v += inc * factor; }
        state.mineral = state.mineral.apply(mineral_diff);
        if !state.mineral.valid() { return None; }
        let mut b = a.boundary;
        b.scale(factor);
        db.add(b);
        audit.boundary.add(db);
        du += u * factor;
        urine += du;
        da.add_scaled(parcel, factor);
        amounts.add_scaled(da, 1.);
        (state.stocks, state.carry) = state.stocks.apply(&dy, state.carry);
        state.elapsed_us = left.elapsed_us + ticks * TICK * j * j / (m * m);
        if course_change(&left, &state) >= STATIONARY_REL {
            return None;
        }
    }
    state.nitrogen.add(ticks * TICK, false,
        [audit.boundary.amino_acid_n_mmol, -audit.boundary.urea_mmol, 0., audit.boundary.adipose_tg_kg]);
    state.snapshot(0).ok()?;
    let mut result = BalanceAudit::check(
        &state.stocks.actual(&left.stocks, &state.carry, &left.carry),
        audit.boundary,
        audit.iterations,
    )
    .ok()?;
    result.include_maxima(&audit);
    advance_mito_block(&left, &mut state, d)?;
    Some((state, result, urine, amounts))
}

fn segment(
    state: &mut ConservationBusState,
    d: &Drive,
    sources: Option<&Sources<'_>>,
    order: FluxExecutionOrder,
    remaining: u64,
    subs: &mut u32,
    sepsis: Option<&mut SepsisExtrema>,
) -> Result<(BalanceAudit, f64, bool, renal::RenalAmounts), String> {
    // With only a catalog dose the host supplies the background GFR.
    // No renal transport, meals or autogenous water fluxes are requested.
    // The cell still resolves its own 12-second grid inside this block.
    if d.acid_only && d.age_origin.is_none() && d.metformin.is_none_or(|m| m.start_day == 0.) {
        // Drug exposure is constant here, but capacity and removal
        // still respond to the fast cell. Keep the shared five-minute grid.
        let width = remaining.min(TICK);
        let (audit, ml, amounts) = one(state, d, sources, order, width)?;
        return Ok((audit, ml, width == TICK, amounts));
    }
    let left = *state;
    let left_endo = sources.map(|s| s.endocrine.get());
    let width = TICK.min(remaining);
    let previous_subs = *subs;
    let (a, ml, amounts) = adaptive(state, d, sources, order, width, subs, sepsis)?;
    if sources.is_some_and(|s| s.blood_cells.is_some() || s.work.get().is_some())
        || width < TICK
        || left.oral_limit_ml > 0.
        || d.metabolism.fasting
        || sources.is_some_and(|s| {
            let e = s.endocrine.get();
            s.circadian.is_some_and(|c| c.has_daily_schedule)
                || e != CircadianEndocrineState::REST
                || left_endo != Some(e)
                || s.fluid.is_some() || s.intake.is_some()
                || s.meal.is_some()
                || s.drink.is_some()
                || s.pressure.is_some()
        })
        || state.mito.is_some_and(|m| !m.untagged())
        || state.fed.is_some()
        || !d.stationary_protocol()
        || *subs != previous_subs
    {
        return Ok((a, ml, width == TICK, amounts));
    }
    let delta = course_change(&left, state);
    // Choose the canonical span from the left tick, never from the
    // requested horizon. A clipped observation cannot become an anchor.
    let mut span = 1;
    for n in [3, 12, 72, 288, 576, 1152, 2304, MAX_BLOCK / TICK] {
        if delta * n as f64 >= STATIONARY_REL {
            break;
        }
        span = n;
    }
    let full = span * TICK <= remaining;
    span = span.min(remaining / TICK);
    while span > 1 {
        if let Some((next, audit, urine, integral)) = project_block(left, *state, a, ml, amounts, span, d, order) {
            *state = next;
            return Ok((audit, urine, full, integral));
        }
        *subs += 1;
        span /= 2;
    }
    Ok((a, ml, full, amounts))
}

// Discrete BDF on the actual five-minute map. The coordinates are
// integrated external amounts plus independent transfers. Reconstruct
// plasma, extracellular K and glucose by the complementary transfer.
mod transient {
    use super::*;
    // 0..3 water/ISF/ICF, 3..7 Na, K, ICF K and Cl, 7..10 glucose
    // excluding liver, log liver glycogen, muscle glycogen, 10..16
    // ketones, lactate, NEFA, insulin, glucagon and HCO3, 16..18 tone.
    // Respiratory and hepatic owners are excluded by stationary_protocol.
    // 18..22 TG, dry protein, AA-N and TBW urea deltas.
    // 22..27 total phosphate, cell P, total Mg, cell Mg and Ca.
    // 27..30 endocrine coordinates, 30..34 passive gross integrals.
    // The same BDF coefficients advance independent boundary/transfer legs.
    const N: usize = 34;
    const L: usize = 8;
    const MAX: u64 = MAX_BLOCK / TICK;
    type V = [f64; N];
    type Mat = [V; N];
    #[derive(Clone, Copy)]
    struct Flow {
        v: V,
        ml: f64,
    }
    impl Default for Flow {
        fn default() -> Self { Self { v: [0.; N], ml: 0. } }
    }
    impl Flow {
        fn plus(&mut self, f: f64, y: &Self) {
            self.ml += f * y.ml;
            for j in 0..N {
                self.v[j] += f * y.v[j];
            }
        }
    }
    fn scales(x: &CompartmentState) -> V {
        [
            x.plasma_volume_l,
            x.interstitial_volume_l,
            x.intracellular_volume_l,
            x.sodium_ecf_mmol,
            x.potassium_ecf_mmol,
            x.potassium_icf_mmol,
            x.chloride_ecf_mmol,
            x.glucose_ecf_mmol,
            1.,
            x.muscle_glycogen_mmol,
            x.ketone_ecf_mmol,
            x.lactate_ecf_mmol,
            x.nefa_ecf_mmol,
            x.insulin_plasma_pmol,
            x.glucagon_plasma_pmol,
            x.hco3_ecf_mmol,
            1.,
            1.,
            13.5, 6.2, 35.84, 160.,
            12.32, 416., 9.52, 208., 26.32,
            36., 42., 45.,
            17., 4., 4., 4.,
        ]
    }
    fn norm(y: &V, s: &V) -> f64 {
        let mut m = 0_f64;
        for i in 0..N {
            let e = (y[i] / s[i]).abs();
            if !e.is_finite() {
                return f64::INFINITY;
            }
            m = m.max(e);
        }
        m
    }
    fn apply(s: &ConservationBusState, z: &V, t: u64) -> Option<(ConservationBusState, Boundary)> {
        let old = s.stocks.liver_glycogen_mmol;
        let liver = old * z[L].exp();
        let delta = Transfers {
            d_water_plasma_l: z[0] - z[1] - z[2],
            d_water_isf_l: z[1],
            d_water_icf_l: z[2],
            d_na_ecf_mmol: z[3],
            d_k_ecf_mmol: z[4] - z[5],
            d_k_icf_mmol: z[5],
            d_cl_ecf_mmol: z[6],
            d_glucose_mmol: z[7] - z[9],
            d_muscle_glycogen_mmol: z[9],
            d_ketone_mmol: z[10],
            d_lactate_mmol: z[11],
            d_nefa_mmol: z[12],
            d_insulin_pmol: z[13],
            d_glucagon_pmol: z[14],
            d_hco3_ecf_mmol: z[15],
            r_aff_log_delta: z[16],
            r_eff_log_delta: z[17],
            d_adipose_tg_kg: z[18],
            d_muscle_protein_kg: z[19],
            d_amino_acid_ecf_mmol: z[20],
            d_urea_mmol: z[21],
            d_po4_ecf_mmol: z[22] - z[23],
            d_po4_icf_mmol: z[23],
            d_mg_ecf_mmol: z[24] - z[25],
            d_mg_icf_mmol: z[25],
            d_ca_ecf_mmol: z[26],
            ..Default::default()
        };
        // Constant fed protocol. Integrate fixed inputs in physical time;
        // recover the output integral from the conservative coordinates.
        let h = t as f64 * TICK as f64 / HOUR_US as f64;
        let fat = 1.5 * CompartmentState::reference(s.subject).ecf_l() * h * KG_PER_NEFA;
        let released = (fat - z[18]) / KG_PER_NEFA;
        let b = Boundary {
            adipose_tg_kg: fat,
            amino_acid_n_mmol: FED_N_H * h,
            urea_mmol: z[21] + 0.5 * (z[19] * PROTEIN_N + z[20] - FED_N_H * h),
            water_l: z[0],
            sodium_mmol: z[3],
            potassium_mmol: z[4],
            po4_mmol: z[22],
            mg_mmol: z[24],
            ca_mmol: z[26],
            chloride_mmol: z[6],
            glucose_equiv_mmol: z[7] + (liver - old) - s.carry.liver_glycogen_mmol,
            internal_glycerol_c6_mmol: released / 6.,
            ketone_mmol: z[10],
            lactate_mmol: z[11],
            nefa_mmol: z[12] - released,
            insulin_pmol: z[13],
            glucagon_pmol: z[14],
            bicarbonate_mmol: z[15],
            ..Default::default()
        };
        let (mut stocks, mut carry) = s.stocks.apply(&delta, s.carry);
        stocks.liver_glycogen_mmol = liver;
        carry.liver_glycogen_mmol = 0.;
        stocks.validate().ok()?;
        Some((
            ConservationBusState {
                stocks,
                carry,
                // Integrate one net boundary per ion. Reconstruct the
                // dependent urine legs from this step's own quadrature,
                // never by subtracting large lifetime counters.
                mineral: s.mineral.apply([
                    z[27], z[28], z[29],
                    z[30] + 0.6*z[33] - z[22], z[31] - z[24], z[32] + z[33] - z[26],
                    z[30], z[31], z[32], z[33],
                ]),
                elapsed_us: s.elapsed_us + t * TICK,
                ..*s
            },
            b,
        ))
    }
    fn flux(a: &ConservationBusState, b: &ConservationBusState, bc: Boundary, ml: f64) -> Flow {
        let x = b.stocks.actual(&a.stocks, &b.carry, &a.carry);
        let l = a.stocks.liver_glycogen_mmol;
        coordinates(&x, bc, ml, l, b.mineral.difference(a.mineral))
    }
    fn coordinates(x: &Transfers, bc: Boundary, ml: f64, l: f64, m: mineral::Increment) -> Flow {
        Flow {
            v: [
                bc.water_l,
                x.d_water_isf_l,
                x.d_water_icf_l,
                bc.sodium_mmol,
                bc.potassium_mmol,
                x.d_k_icf_mmol,
                bc.chloride_mmol,
                bc.glucose_equiv_mmol - x.d_liver_glycogen_mmol,
                if l > 0. {
                    (x.d_liver_glycogen_mmol / l).ln_1p()
                } else {
                    0.
                },
                x.d_muscle_glycogen_mmol,
                bc.ketone_mmol,
                bc.lactate_mmol,
                x.d_nefa_mmol,
                bc.insulin_pmol,
                bc.glucagon_pmol,
                bc.bicarbonate_mmol,
                x.r_aff_log_delta,
                x.r_eff_log_delta,
                x.d_adipose_tg_kg, x.d_muscle_protein_kg,
                x.d_amino_acid_ecf_mmol, x.d_urea_mmol,
                bc.po4_mmol, x.d_po4_icf_mmol, bc.mg_mmol, x.d_mg_icf_mmol, bc.ca_mmol,
                m[0], m[1], m[2], m[6], m[7], m[8], m[9],
            ],
            ml,
        }
    }
    // When exponential depletion reaches the subnormal lattice, locate
    // the last donor quantum for which the actual five-minute transfer still
    // rounds to zero. This threshold depends on current hormonal drive.
    fn terminal(a: ConservationBusState, d: &Drive, order: FluxExecutionOrder) -> Option<f64> {
        let mut lo = 0u64;
        let mut hi = 1u64;
        let depleted = |bits| {
            let mut t = a;
            t.stocks.liver_glycogen_mmol = f64::from_bits(bits);
            t.carry.liver_glycogen_mmol = 0.;
            one(&mut t, d, None, order, TICK).ok()?;
            Some(t.stocks.liver_glycogen_mmol < f64::from_bits(bits))
        };
        while !depleted(hi)? {
            lo = hi;
            if hi >= 1 << 52 {
                return None;
            }
            hi *= 2;
        }
        while hi - lo > 1 {
            let mid = (hi + lo) / 2;
            if depleted(mid)? {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        Some(f64::from_bits(lo))
    }
    // Evaluate only a trial slope. The two eligible modules return their
    // channels in canonical order. The caller controls evaluation order.
    // No trial can mutate the incoming stocks or bill a boundary transfer.
    fn step(a: &ConservationBusState, d: &Drive, order: FluxExecutionOrder) -> Option<Flow> {
        let (start, law) = d.project(a.snapshot(TICK).ok()?).ok()?;
        let age = a.elapsed_us.saturating_sub(d.treatment_start_us) as f64 / 3.6e9;
        let mut fuel = metab::Fuel::default();
        let mut m = || metab::Module::new(d.metabolism)
            .with_fuel(&start, 1., &mut None, None, 0., None, None, false, &mut fuel, metab::EndocrineMod::NEUTRAL).ok();
        let k = || {
            renal::Module::new(d.renal)
                .ok()?
                .with_intake(&start, law, Some(age), d.maintenance_intake.unwrap_or_default())
                .ok()
        };
        let reverse = match order {
            FluxExecutionOrder::Canonical => false,
            FluxExecutionOrder::Reversed => true,
            FluxExecutionOrder::Shuffled(seed) => {
                ((seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407)
                    >> 32)
                    & 1)
                    == 0
            }
        };
        let (mb, kb) = if reverse {
            let kr = k()?;
            (m()?, kr)
        } else {
            (m()?, k()?)
        };
        let mut net = Transfers::default();
        let mut bc = Boundary::default();
        let mut feedback = LocalFeedback::default();
        let mut proposals = Vec::from(mb);
        proposals.extend(kb.proposals);
        finite_transfers(None, &start, a.carry.nefa_ecf_mmol, d, fuel, kb.urine_ml_min, &mut proposals, None).ok()?;
        for p in &proposals {
            net.add(&p.delta);
            bc.add(p.boundary);
            feedback.collect(p);
        }
        feedback.newton(&start, a.carry, &mut net, Some(d)).ok()?;
        bc.chloride_mmol -= net.d_k_icf_mmol;
        Some(coordinates(
            &net,
            bc,
            kb.urine_ml_min * 5.,
            a.stocks.liver_glycogen_mmol,
            proposals.iter().find(|p| p.channel == FluxChannel::Renal)?.mineral_step,
        ))
    }
    fn jac(
        a: &ConservationBusState,
        d: &Drive,
        order: FluxExecutionOrder,
        f: &Flow,
        urine: &mut V,
    ) -> Option<Mat> {
        let mut j = [[0.; N]; N];
        let mut z = [0.; N];
        for (k, u) in scales(&a.stocks).iter().take(30).enumerate() {
            z[k] = 1e-7 * u;
            let next = apply(a, &z, 0)?.0;
            let perturbed = step(&next, d, order)?;
            urine[k] = (perturbed.ml - f.ml) / z[k];
            for (i, row) in j.iter_mut().enumerate() {
                row[k] = (perturbed.v[i] - f.v[i]) / z[k];
            }
            z[k] = 0.;
        }
        Some(j)
    }
    fn factor(mut j: Mat, beta: f64) -> Option<Mat> {
        for i in 0..N {
            for v in &mut j[i] {
                *v *= beta - 1.;
            }
            j[i][i] += beta;
        }
        for k in 0..N {
            if j[k][k].abs() < 1e-15 || !j[k][k].is_finite() {
                return None;
            }
            j[k][k] = j[k][k].recip();
            for i in k + 1..N {
                j[i][k] *= j[k][k];
                if j[i][k] != 0. {
                    for l in k + 1..N {
                        j[i][l] -= j[i][k] * j[k][l];
                    }
                }
            }
        }
        Some(j)
    }
    fn solve(lu: &Mat, x: &mut V) {
        for i in 0..N {
            for k in 0..i {
                x[i] -= lu[i][k] * x[k];
            }
        }
        for i in (0..N).rev() {
            for k in i + 1..N {
                x[i] -= lu[i][k] * x[k];
            }
            x[i] *= lu[i][i];
        }
    }

    // Resolve the asymptotic tail by local exponential forcing. Re-evaluate
    // every far-field step if the linearized neighbourhood is left.
    #[derive(Clone)]
    struct Local {
        x: ConservationBusState,
        f: Flow,
        slope: Flow,
        j: Mat,
        urine: V,
    }
    fn difference(a: &ConservationBusState, b: &ConservationBusState) -> Flow {
        let dx = b.stocks.actual(&a.stocks, &b.carry, &a.carry);
        let mut v = coordinates(
            &dx,
            Boundary::measured(&dx),
            0.,
            a.stocks.liver_glycogen_mmol,
            b.mineral.difference(a.mineral),
        );
        v.v[L] = (b.stocks.liver_glycogen_mmol / a.stocks.liver_glycogen_mmol).ln();
        v
    }
    impl Local {
        fn new(x: ConservationBusState, d: &Drive, order: FluxExecutionOrder) -> Option<Self> {
            let mut prev = x;
            prev.elapsed_us -= MAX_BLOCK;
            let f = step(&x, d, order)?;
            let mut slope = step(&prev, d, order)?;
            slope.plus(-1., &f);
            let u = slope;
            slope = Flow::default();
            slope.plus((16_f64 / 28.).exp_m1().recip(), &u);
            let mut urine = [0.; N];
            let j = jac(&x, d, order, &f, &mut urine)?;
            Some(Self {
                x,
                f,
                slope,
                j,
                urine,
            })
        }
        fn eval(&self, x: &ConservationBusState) -> Option<Flow> {
            let mut dx = difference(&self.x, x);
            // Cumulative absorption and mineral exchange cannot influence
            // any derivative and must not move the linearization point.
            dx.v[30..].fill(0.);
            let dist = norm(&dx.v, &scales(&self.x.stocks));
            if dist > 0.0001 || !dist.is_finite() {
                return None;
            }
            let mut f = self.f;
            let h = (x.elapsed_us - self.x.elapsed_us) as f64 / (28. * 24. * HOUR_US as f64);
            f.plus((-h).exp_m1(), &self.slope);
            for k in 0..N {
                for i in 0..N {
                    f.v[i] += self.j[i][k] * dx.v[k];
                }
                f.ml += self.urine[k] * dx.v[k];
            }
            Some(f)
        }
    }
    const K: usize = 5;
    #[derive(Clone, Default)]
    struct History {
        widths: [u64; K],
        changes: [Flow; K],
        jac: Option<Mat>,
        factored: Option<(f64, Mat)>,
        plateau: bool,
        local: Option<Local>,
    }
    impl History {
        fn push(&mut self, n: u64, f: Flow) {
            self.widths.rotate_right(1);
            self.changes.rotate_right(1);
            self.widths[0] = n;
            self.changes[0] = f;
        }
        // Extrapolate the five preceding increments. Interpolate at n-1
        // through the proposed right end and the last K stock samples.
        // In left-relative coordinates P(n-1)=(1-beta)*z+c. Solve
        // beta*z-c = Phi(P(n-1))-P(n-1), retaining the discrete tick lag.
        fn weights(&self, n: u64) -> (Flow, Flow, f64) {
            let mut times = [0.; K + 1];
            for j in 0..K {
                times[j + 1] = times[j] - self.widths[j] as f64;
            }
            let t = n as f64;
            let mut predict = Flow::default();
            let mut c = Flow::default();
            let mut beta = 0.;
            let mut previous = Flow::default();
            for i in 0..=K {
                if i > 0 {
                    previous.plus(-1., &self.changes[i - 1]);
                }
                let mut p = 1.;
                let mut w = 1. / (t - times[i]);
                for k in 0..=K {
                    if i == k {
                        continue;
                    }
                    p *= (t - times[k]) / (times[i] - times[k]);
                    if k < K {
                        w *= (t - 1. - times[k]) / (times[i] - times[k]);
                    }
                }
                predict.plus(p, &previous);
                if i < K {
                    beta += w;
                    c.plus(w, &previous);
                }
            }
            (predict, c, beta)
        }
        fn attempt(
            &mut self,
            s: &ConservationBusState,
            n: u64,
            d: &Drive,
            order: FluxExecutionOrder,
        ) -> Option<(Flow, f64)> {
            let (pred, c, beta) = self.weights(n);
            let mut z = pred;
            let scale = scales(&s.stocks);
            if self.jac.is_none() {
                self.factored = None;
            }
            for _ in 0..8 {
                let mut at = c;
                at.plus(1. - beta, &z);
                let mut a = apply(s, &at.v, n - 1)?.0;
                // Evaluate a logarithmic rate in the linear low-substrate
                // limit before exp underflows. Never write this probe to a stock.
                if !self.plateau && a.stocks.liver_glycogen_mmol < 1e-280 {
                    a.stocks.liver_glycogen_mmol = 1e-100;
                }
                let f = if let Some(linear) = self.local.as_ref().and_then(|l| l.eval(&a)) {
                    linear
                } else {
                    step(&a, d, order)?
                };
                let mut diff = f;
                diff.plus(1., &c);
                diff.plus(-beta, &z);
                if self.jac.is_none() {
                    self.jac = Some(jac(&a, d, order, &f, &mut [0.; N])?);
                }
                if self.factored.as_ref().is_none_or(|p| p.0 != beta) {
                    self.factored = Some((beta, factor(self.jac?, beta)?));
                }
                solve(&self.factored.as_ref()?.1, &mut diff.v);
                z.plus(1., &diff);
                z.ml = (c.ml + f.ml) / beta;
                let err = norm(&diff.v, &scale);
                // The longer the span, the more tightly we must converge
                // the corrector before testing its defect against the predictor.
                let newton_tol = if n <= 6 {
                    2e-5
                } else if n <= 96 {
                    5e-7
                } else {
                    6e-8
                };
                if err < newton_tol {
                    let mut defect = z;
                    defect.plus(-1., &pred);
                    let mut e = norm(&defect.v, &scale);
                    // The dependent stock increments are differences of coordinates.
                    for (i, a, b) in [(0, 1, 2), (4, 5, N), (7, 9, N), (22, 23, N), (24, 25, N)] {
                        let diff = defect.v[i] - defect.v[a] - if b < N { defect.v[b] } else { 0. };
                        e = e.max((diff / scale[i]).abs());
                    }
                    if !e.is_finite() || !z.ml.is_finite() || z.ml < 0. {
                        return None;
                    }
                    return Some((z, e));
                }
                if err > 0.1 {
                    return None;
                }
            }
            None
        }
    }
    // Only completed, horizon-independent grid points. Full initial stocks,
    // clock, subject and compensated carries avoid any hash collision.
    struct Knot {
        iron: Vec<SampleRun>,
        key: (ConservationBusState, Drive, FluxExecutionOrder),
        state: ConservationBusState,
        history: Box<History>,
        next: u64,
        urine: f64,
        audit: BalanceAudit,
        carry: Boundary,
        subs: u32,
        required_end: u64,
    }
    // Bounded FIFO ring sized for dual-sex multi-knot trajectories
    // without evicting a 24-span MI + lisinopril recovery prefix.
    const KNOTS_CAP: usize = 64;
    thread_local! {
        static KNOTS: std::cell::RefCell<std::collections::VecDeque<Knot>> =
            const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
    }

    // Only full structural RK intervals are reusable. Keep an exact
    // transfer operator evaluation, never a clinical response. A partial
    // observation or a new prescription must solve its own interval.
    struct StructuralStep {
        key: (ConservationBusState, Drive, FluxExecutionOrder),
        state: ConservationBusState,
        flux: (f64, BalanceAudit, u32, Vec<SampleRun>),
    }
    thread_local! {
        static STEPS: std::cell::RefCell<Vec<Option<Box<StructuralStep>>>> =
            const { std::cell::RefCell::new(Vec::new()) };
    }
    pub(super) fn structural(
        s: &mut ConservationBusState, d: &Drive, end: u64, order: FluxExecutionOrder,
    ) -> Option<(f64, BalanceAudit, u32, Vec<SampleRun>)> {
        if s.elapsed_us % CAPACITY_STEP != 0 || end - s.elapsed_us != CAPACITY_STEP {
            return run(s, d, end, order);
        }
        // Direct mapping bounds storage and avoids a full history scan.
        // A collision simply replaces an older step after a fresh solve.
        let slot = 2 * ((s.elapsed_us / CAPACITY_STEP) % 1024) as usize
            + usize::from(s.subject == Subject::MaleRef);
        let key = (*s, *d, order);
        let hit = STEPS.with_borrow(|v| {
            let step = v.get(slot)?.as_ref()?;
            (step.key == key).then(|| (step.state, step.flux.clone()))
        });
        if let Some((next, flux)) = hit {
            *s = next;
            return Some(flux);
        }
        let flux = run(s, d, end, order)?;
        if s.elapsed_us == end {
            STEPS.with_borrow_mut(|v| {
                if v.len() <= slot { v.resize_with(slot + 1, || None); }
                v[slot] = Some(Box::new(StructuralStep { key, state: *s, flux: flux.clone() }));
            });
        }
        Some(flux)
    }

    pub(super) fn run(
        s: &mut ConservationBusState,
        d: &Drive,
        end: u64,
        order: FluxExecutionOrder,
    ) -> Option<(f64, BalanceAudit, u32, Vec<SampleRun>)> {
        let mut iron = Vec::new();
        // The grid loops below start at ceil(origin / IRON). A structural
        // seed inside an iron cell owns its remaining fraction. Record its
        // actual left GFR before advancing; cached runs include this prefix.
        let origin = s.elapsed_us;
        if origin < end && origin % IRON != 0 {
            iron.push((origin, origin.div_ceil(IRON) * IRON, iron_at(origin, s, *d, None).ok()?));
        }
        let mut total = BalanceAudit::check(&Transfers::default(), Boundary::default(), 0).ok()?;
        let mut carry = Boundary::default();
        let mut subs = 0;
        let mut hist = History::default();
        let mut n = 1;
        let mut ml = 0.;
        let key = (*s, *d, order);
        let mut required_end = s.elapsed_us;
        KNOTS.with_borrow(|ring| {
            if let Some(k) = ring
                .iter()
                .filter(|k| k.state.elapsed_us <= end && k.required_end <= end && k.key == key)
                .max_by_key(|k| k.state.elapsed_us)
            {
                *s = k.state;
                hist.clone_from(&k.history);
                iron.clone_from(&k.iron);
                (n, ml, total, carry, subs) = (k.next, k.urine, k.audit, k.carry, k.subs);
                required_end = k.required_end;
            }
        });
        let resumed_at = s.elapsed_us;
        // A long request must have the same acute history as a save on
        // day one. Seed multistep integration at the existing week boundary
        // with the same resolved map used by short calls.
        while s.elapsed_us < WEEK.min(end) {
            let left = *s;
            let rem = WEEK.min(end) - s.elapsed_us;
            let (a, u, _, _) = segment(s, d, None, order, rem, &mut subs, None).ok()?;
            total.include_maxima(&a);
            total.boundary.accumulate(a.boundary, &mut carry);
            ml += u;
            let at = left.elapsed_us.div_ceil(IRON) * IRON;
            if at < s.elapsed_us {
                let gfr = iron_at(at, &left, *d, None).ok()?;
                iron.push((at, s.elapsed_us.div_ceil(IRON) * IRON, gfr));
            }
        }
        let mut canonical = true;
        // Large log changes of a depleting glycogen pool require
        // a tighter predictor bound during sustained glycosuria.
        let tol = if d.renal.empagliflozin > 0. {
            1.6e-5
        } else {
            6e-5
        };
        loop {
            let remaining = (end - s.elapsed_us) / TICK;
            if canonical && n > remaining {
                // Save BEFORE the first clamp. No retry, subdivision or later
                // step in the clipped tail can ever become a restart point.
                canonical = false;
                if s.elapsed_us > resumed_at {
                    KNOTS.with_borrow_mut(|ring| {
                        if ring.len() >= KNOTS_CAP {
                            ring.pop_front();
                        }
                        ring.push_back(Knot {
                            iron: iron.clone(),
                            key,
                            state: *s,
                            history: Box::new(hist.clone()),
                            next: n,
                            urine: ml,
                            audit: total,
                            carry,
                            subs,
                            required_end,
                        });
                    });
                }
                // A horizon-clipped tail is an observation, not a new
                // forcing knot. Hold the same left value as a longer run.
                let at = iron.last().map_or(0, |r| r.1).max(s.elapsed_us.div_ceil(IRON) * IRON);
                if at < end {
                    iron.push((at, end.div_ceil(IRON) * IRON, iron_at(at, s, *d, None).ok()?));
                }
            }
            if remaining == 0 {
                break;
            }
            // A rejected wider proposal affects the controller too. Shorter
            // runs that would have clipped it must start at an earlier knot.
            if canonical {
                required_end = required_end.max(s.elapsed_us + n * TICK);
            }
            n = n.min(remaining);
            let left = *s;
            if n > 1 {
                if hist.widths[0] < n && (n == 144 || n == 2304) {
                    hist.jac = None;
                    hist.local = None;
                }
                // After fourteen TGF time constants use a local tangent model.
                // Re-anchor its flux at least every two maximum steps. Fall back
                // to both nonlinear owners outside its relative trust radius.
                if hist.local.is_none()
                    && (d.renal.empagliflozin == 0. || hist.plateau)
                    && n == MAX
                    && s.elapsed_us >= 14 * 28 * 24 * HOUR_US
                {
                    let local = Local::new(*s, d, order)?;
                    hist.jac = Some(local.j);
                    hist.factored = None;
                    hist.local = Some(local);
                }
                if let Some(model) = &mut hist.local {
                    if s.elapsed_us - model.x.elapsed_us >= 2 * MAX_BLOCK {
                        model.f = step(s, d, order)?;
                        let u = model.slope;
                        model.slope = Flow::default();
                        model.slope.plus(
                            (-((s.elapsed_us - model.x.elapsed_us) as f64)
                                / (28. * 24. * HOUR_US as f64))
                                .exp(),
                            &u,
                        );
                        model.x = *s;
                    }
                }
                let mut trial = hist.attempt(s, n, d, order);
                if trial.is_none() {
                    hist.jac = None;
                    hist.local = None;
                    trial = hist.attempt(s, n, d, order);
                }
                let mut error = 1.;
                if let Some((mut inc, e)) = trial {
                    error = e;
                    if e < tol {
                        let (mut next, mut b) = apply(s, &inc.v, n)?;
                        let crossed = next.stocks.liver_glycogen_mmol == 0. && !hist.plateau;
                        if crossed {
                            let mut probe = next;
                            probe.elapsed_us -= TICK;
                            let terminal = terminal(probe, d, order)?;
                            b.glucose_equiv_mmol += terminal - next.stocks.liver_glycogen_mmol;
                            next.stocks.liver_glycogen_mmol = terminal;
                        }
                        let Ok(audit) = BalanceAudit::check(
                            &next.stocks.actual(&s.stocks, &next.carry, &s.carry),
                            b,
                            0,
                        ) else {
                            // A large external integral can lose low bits even
                            // with small physical increments. Retry a shorter
                            // step with the identical absolute balance test.
                            subs += 1;
                            n = (n / 2).max(1);
                            continue;
                        };
                        if !next.mineral.valid() { return None; }
                        if b.urea_mmol > 0. || next.snapshot(0).is_err() {
                            subs += 1;
                            n = (n / 2).max(1);
                            continue;
                        }
                        // Only alter divided differences on acceptance,
                        // including a crossing coincident with a retry.
                        if crossed {
                            hist.plateau = true;
                            for f in &mut hist.changes {
                                f.v[L] = 0.;
                            }
                            inc.v[L] = 0.;
                            hist.jac = None;
                        }
                        next.nitrogen.add(n * TICK, false,
                            [b.amino_acid_n_mmol, -b.urea_mmol, 0., b.adipose_tg_kg]);
                        total.include_maxima(&audit);
                        total.boundary.accumulate(b, &mut carry);
                        advance_mito_block(s, &mut next, d)?;
                        *s = next;
                        ml += inc.ml;
                        hist.push(n, inc);
                    }
                }

                if error >= tol {
                    subs += 1;
                    n = (n / 2).max(1);
                    continue;
                }
                if error < tol * 0.045 {
                    n = match n {
                        2 => 3,
                        96 => 144,
                        _ => (n * 2).min(MAX),
                    };
                }
            } else {
                let old = *s;
                let (a, u, _) = one(s, d, None, order, TICK).ok()?;
                total.include_maxima(&a);
                total.boundary.accumulate(a.boundary, &mut carry);
                ml += u;
                hist.push(1, flux(&old, s, a.boundary, u));
                if hist.widths[K - 1] > 0 {
                    n = 2;
                }
            }
            // Only accepted BDF steps reach here. A rejected trial must
            // neither debit iron nor extend the cached prefix.
            // A rejected wider proposal cannot supply an observation.
            // Until required_end a shorter request would have clipped
            // that proposal, so use the same last observable left state.
            let at = iron.last().map_or(0, |r| r.1).max(left.elapsed_us.div_ceil(IRON) * IRON);
            if canonical && at < required_end {
                let gfr = iron_at(at, &left, *d, None).ok()?;
                iron.push((at, required_end.div_ceil(IRON) * IRON, gfr));
            }
        }
        Some((ml, total, subs, iron))
    }
}

// Cache only completed physical grid boundaries from protocol starts,
// including compensators and every audit entry. No clinical report or
// partial tick is reused. A shortened horizon cannot read a later state.
#[derive(Clone)]
struct Prefix {
    // The oxygen reduction is reusable only with its own matching
    // opening state. Never replay the final oxygen over a skipped prefix.
    oxygen_start: Option<ExposurePosition>,
    oxygen_end: Option<ExposurePosition>,
    iron_samples: Vec<SampleRun>,
    // Local to [entry, state]. Different earlier histories can arrive at
    // identical entry stocks and must never borrow one another's extrema.
    sepsis: Option<SepsisExtrema>,
    entry: ConservationBusState,
    endocrine_entry: CircadianEndocrineState,
    endocrine: CircadianEndocrineState,
    factor_floor: f64,
    state: ConservationBusState,
    drive: Drive,
    order: FluxExecutionOrder,
    audit: BalanceAudit,
    remainder: Boundary,
    urine: f64,
    amounts: renal::RenalAmounts,
    subs: u32,
}
thread_local! {
    static PREFIX:std::cell::RefCell<std::collections::VecDeque<Prefix>>=const{std::cell::RefCell::new(std::collections::VecDeque::new())};
}
fn retain(prefix: Prefix) {
    PREFIX.with(|p| {
        let mut entries = p.borrow_mut();
        if entries.back().is_some_and(|last| {
            last.entry == prefix.entry
                && last.endocrine_entry == prefix.endocrine_entry
                && last.oxygen_start == prefix.oxygen_start
                && last.drive == prefix.drive
                && last.order == prefix.order
                && last.state.elapsed_us == prefix.state.elapsed_us
        }) {
            return;
        }
        if entries.len() >= 128 {
            entries.pop_front();
        }
        entries.push_back(prefix);
    });
}

#[cfg(test)]
fn advance(
    subject: Subject, start_us: u64, dt_us: u64, order: FluxExecutionOrder,
    d: Drive, saved: Option<&Saved>,
) -> Result<(Outcome, Saved), String> {
    advance_observed(subject, start_us, dt_us, order, d, saved, None, false, None)
}

#[cfg(test)]
pub(crate) fn advance_observed(
    subject: Subject,
    start_us: u64,
    dt_us: u64,
    order: FluxExecutionOrder,
    d: Drive,
    saved: Option<&Saved>,
    observe: Option<&IronObserver<'_>>,
    changing_capacity: bool,
    meal: Option<&crate::gi_transit::MealTrace>,
) -> Result<(Outcome, Saved), String> {
    advance_with_binding(subject, start_us, dt_us, order, d, saved, observe, changing_capacity, meal, None, None, None, None, None, None, None, &mut IntervalKey::default(), true, None, None, &[], true, &[], &|_, _| Ok(()), None, &mut OxygenSamples::default())
}

// Local to one solve. A daily interior handoff never crosses the public
// checkpoint boundary. External checkpoints always use the complete wire key
// and authenticated fluid inventory, even for a fractional or zero read.
// Last day of accepted left-held filtration. The trailing cell may be
// fractional and replaced at resume. No padding from an endpoint or from
// a previous clinical protocol when less than a day has been observed.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct FilterCell(u64, u64, #[serde(with = "exact_observation")] f64, #[serde(default)] Option<Binding>);
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
struct Binding(#[serde(with = "exact_observation")] f64);
type Filtration = std::collections::VecDeque<FilterCell>;

impl Saved {
    pub(crate) fn closed_work_cell(&self, at: u64) -> bool {
        self.anchor.elapsed_us == at && self.work_cell.is_none() && self.tone.is_none()
    }

    #[cfg(test)]
    fn daily_gfr(&self, end: u64) -> Option<f64> {
        self.daily_pk(end).map(|x| x.0)
    }

    // Use the same complete window for filtration and plasma binding.
    // Older saves have only GFR. Keep endpoint binding until a full day
    // of accepted albumin samples is available, without filling in history.
    pub(crate) fn daily_pk(&self, end: u64) -> Option<(f64, Option<f64>)> {
        let day = 24 * HOUR_US;
        let from = end.checked_sub(day)?;
        let mut next = from;
        let mut sum = 0.;
        let mut binding = Some(0.);
        for &FilterCell(a, b, gfr, sample) in &self.filtration {
            if a.max(from) != next || b <= next || b > end { return None; }
            let dt = (b - next) as f64;
            sum += gfr * dt;
            binding = binding.zip(sample).map(|(acc, x)| acc + x.0 * dt);
            next = b;
        }
        (next == end && sum.is_finite()).then_some((
            sum / day as f64, binding.filter(|x| x.is_finite()).map(|x| x / day as f64),
        ))
    }
}

pub(crate) struct WorkHold {
    pub at: u64,
    pub pump: Pump,
    pub exercise: f64,
    pub tilt: Vec<(u64, Pump)>,
}

#[derive(Default)]
pub(crate) struct IntervalKey {
    key_scratch: Vec<u8>,
    scratch: std::cell::Cell<Vec<FluxProposal>>,
    filtration: Option<std::cell::RefCell<Filtration>>,
    pub(crate) portal_lps: Vec<(u64, f64)>,
    plain: Option<(Drive, bool)>,
    daily: bool,
}

impl IntervalKey {
    // Only an exhausted interior edge can surrender its key buffer. Never
    // retain payload bytes or borrow from an external checkpoint.
    pub(crate) fn recycle(&mut self, old: Saved) {
        self.key_scratch = old.protocol.into_bytes();
        self.key_scratch.clear();
    }

    pub(crate) fn track_filtration(&mut self, prior: Option<&Saved>, start: u64) -> Result<(), String> {
        let cells = prior.map(|s| s.filtration.clone()).unwrap_or_default();
        let mut until = start;
        for &FilterCell(a, b, _, _) in cells.iter().rev() {
            if b != until || a >= b || b - a > TICK || start - b >= 24 * HOUR_US {
                return Err("invalid daily filtration history".into());
            }
            until = a;
        }
        self.filtration = Some(std::cell::RefCell::new(cells));
        Ok(())
    }

    pub(crate) fn finish(self, save: &mut Saved) {
        if let Some(window) = self.filtration {
            save.filtration = window.into_inner();
        }
    }
}

/// Sorted read-only observation clock. It never contributes solver edges,
/// checkpoint state or protocol keys. Each timestamp is consumed once.
#[derive(Default)]
pub(crate) struct OxygenSamples<'a> {
    pub times: &'a [u64],
    pub values: Vec<(u64, f64)>,
}

impl OxygenSamples<'_> {
    fn next(&self) -> Option<u64> {
        self.times.get(self.values.len()).copied()
    }

    fn record(&mut self, point: &ConservationBusState) {
        if self.next() == Some(point.elapsed_us) {
            self.values.push((point.elapsed_us, point.stocks.pao2_mmhg));
        }
    }
}

// Cache binding and filtration together at the same accepted left edge.
// Only the radial host consumes the pair. Keep the public iron triples and
// checkpoint layout unchanged, including cold and warm partial-cell starts.
pub(crate) fn advance_with_binding(
    subject: Subject,
    start_us: u64,
    dt_us: u64,
    order: FluxExecutionOrder,
    mut d: Drive,
    saved: Option<&Saved>,
    observe: Option<&IronObserver<'_>>,
    changing_capacity: bool,
    meal: Option<&crate::gi_transit::MealTrace>,
    binding: Option<&mut dyn FnMut(SampleRun)>,
    mut blood: Option<&mut dyn FnMut(u64, &CompartmentState)>,
    mut lobule: Option<&mut Exposure>,
    drink: Option<&crate::systemic_homeostasis_t2::drink::Trace>,
    pressure: Option<PressureFeedback<'_>>,
    intake: Option<&DailyIntake>,
    circadian: Option<CircadianInput<'_>>,
    interior: &mut IntervalKey,
    final_edge: bool,
    fluid: Option<FluidInput<'_>>,
    host: Option<&hematopoiesis::Prepared<'_>>,
    tilt: &[(u64, Pump)],
    entry_iron_needed: bool,
    holds: &[WorkHold],
    check_energy: &dyn Fn(u64, &CompartmentSnapshot) -> Result<(), String>,
    preceding: Option<&Outcome>,
    oxygen: &mut OxygenSamples<'_>,
) -> Result<(Outcome, Saved), String> {
    d.metabolism.validate()?;
    d.finite_energy.unwrap_or_default().validate(d.metabolism.fasting)?;
    d.renal.validate()?;
    let end = start_us
        .checked_add(dt_us)
        .filter(|&t| t <= MAX_US)
        .ok_or("bus interval overflow")?;
    let at = start_us as f64 / HOUR_US as f64;
    if let Some([sepsis, t, svr, pump]) = saved.and_then(|cp| cp.tone.as_ref()) {
        let exact = |v: &String| {
            v.parse::<u64>()
                .map(f64::from_bits)
                .map_err(|_| "bad tone anchor")
        };
        let old = lung::LungCirculationDrive {
            sepsis: exact(sepsis)?,
            tone_anchor: lung::ToneAnchor {
                time_h: exact(t)?,
                svr_log: exact(svr)?,
                contractility_log: exact(pump)?,
            },
            ..Default::default()
        };
        old.validate()?;
        if old.tone_anchor.time_h > at {
            return Err("invalid tone clock".into());
        }
        let next = d.pulmonary.get_or_insert_with(Default::default);
        next.tone_anchor = if old.sepsis == next.sepsis {
            old.tone_anchor
        } else {
            old.tone_at(at)
        };
    } else if let Some(next) = d.pulmonary.as_mut() {
        next.tone_anchor.time_h = at;
    }
    let tone = d.pulmonary.map(|a| {
        [
            a.sepsis.to_bits().to_string(),
            a.tone_anchor.time_h.to_bits().to_string(),
            a.tone_anchor.svr_log.to_bits().to_string(),
            a.tone_anchor.contractility_log.to_bits().to_string(),
        ]
    });
    // The lung owns its own gases whenever present. Keep the existing
    // insulin-deficiency controller separate. A new stimulus starts only
    // after time advances and never changes a prior partial cell's key.
    d.work_respiration = d.pulmonary.is_none() && !d.ventilation && !d.acid_only && !d.duct_only
        && ((dt_us > 0 && d.room_air_stimulus()) || saved.is_some_and(|s| s.work_respiration));
    // One APAP cursor per continuous forcing interval, including any retries.
    let hepatic = d.hepatic.map(liver::Module::new);
    let meal = meal.filter(|_| !d.acid_only && !d.duct_only);
    if let Some(trace) = meal {
        let mut active = d.metabolism;
        active.insulin_infusion_pmol_h += trace.insulin_rate(start_us, end);
        active.validate()?;
    }
    let drink = drink.filter(|doses| !d.acid_only && !d.duct_only && end > doses.first_us);
    let marrow = if let Some(prepared) = host.filter(|_| !d.acid_only && !d.duct_only) {
        let disturbed = d.innate.is_some() || d.haemorrhage.is_some() || d.hepatic.is_some() || d.pulmonary.is_some()
            || d.injury.is_some() || d.renal.injury_severity > 0. || d.capacity * 105. < 65.;
        let anchor = saved.map_or(start_us, |p| p.anchor.elapsed_us);
        let renal = d.structural_capacity(anchor as f64 / HOUR_US as f64, subject) * 105.;
        hematopoiesis::Session::open(prepared, saved.and_then(|p| p.marrow.as_deref()),
            start_us, anchor, disturbed, d.innate, renal, dt_us == 0)?
    } else { None };
    let initial_clock = circadian.map(|c| (c.sample_at)(start_us));
    let mut opening_endo = CircadianEndocrineState::for_clock(initial_clock);
    let mut endo_anchor = opening_endo;
    let mut past_endo: Option<(CircadianEndocrineState, CircadianEndocrineState)> = None;
    let past = saved.and_then(|cp| cp.fluid_closure.as_deref());
    if let Some(cp) = saved {
        if cp.protocol.contains("fluid_closure_v1") != past.is_some() {
            return Err("missing or unexpected fluid_closure checkpoint".into());
        }
        if let Some(f) = past {
            f.validate(cp.anchor.elapsed_us, cp.current.elapsed_us, subject, interior.daily)?;
            if fluid.is_none() { return Err("cannot discard fluid_closure inventory".into()); }
        }
    }
    let opening = past.map_or(FluidState::default(), |f| f.current);
    let mut fluid_anchor = opening;
    use crate::basal_immune_axis::Epithelium;
    let prior_gut = saved.and_then(|cp| cp.epithelium.as_deref());
    let opening_gut = prior_gut.map(|v| Epithelium::decode(&v[1])).transpose()?;
    let mut gut_anchor = opening_gut;
    let mut sources = Sources { scratch: &interior.scratch, next: Default::default(), tilt, epithelium: std::cell::Cell::new(opening_gut), blood_cells: marrow.as_ref(), circadian, endocrine: std::cell::Cell::new(opening_endo), filtration: None, intake, fluid, inventory: std::cell::Cell::new(opening), work: std::cell::Cell::new(None), liver: hepatic.as_ref(), meal, drink, pressure };
    // A save from the former delayed metformin law must resume from
    // committed stocks, not replay its partial tick under a different law.
    let two_pool = d.metabolism.glucose_model.is_some_and(metab::GlucoseModel::two_pool);
    let linear_meal_controller = d.metabolism.glucose_model == Some(metab::GlucoseModel::TwoPoolLinear);
    if let Some(s) = saved {
        let enrolled = s.current.fed.is_some();
        // Validate the saved history even on a change of forcing, which
        // commits the preview directly instead of recomputing from the left.
        if s.linear_meal_controller != s.protocol.contains("two_pool_linear")
            || (enrolled && s.linear_meal_controller != linear_meal_controller)
            || enrolled != s.anchor.fed.is_some() || (!enrolled && s.protocol.contains("two_pool"))
            || (enrolled && s.anchor.elapsed_us == s.current.elapsed_us && s.anchor != s.current)
        {
            return Err("inconsistent saved glucose kinetics".into());
        }
    }
    if two_pool && meal.is_some_and(|trace| trace.response.is_none()) {
        return Err("two_pool requires the reference meal, without a tracer clamp or type2_diabetes".into());
    }
    // A prior partial withdrawal or hepatic step cannot be replayed
    // under the new exchange law. Resume at its committed observation.
    let after_loss = saved.is_some_and(|cp| {
        let s = cp.current.stocks;
        s.albumin_isf_delta_g != 0. || s.albumin_plasma_g != CompartmentState::reference(subject).albumin_plasma_g
    });
    let prior_drive = interior.plain.take();
    // Capacity is an unconditional f64 field on every drive. Distinct
    // finite numbers cannot produce equal round-trippable JSON, even
    // after wrapping. Never infer equality (not even for signed zero).
    let changed = marrow.as_ref().is_some_and(|m| !m.same) || prior_drive.is_some_and(|(old, _)| {
        old.capacity.is_finite() && d.capacity.is_finite() && old.capacity != d.capacity
    });
    let has_daily_circ = circadian.is_some_and(|c| c.has_daily_schedule);
    let defer = fluid.is_none() && !has_daily_circ && !d.metabolism.fasting && !final_edge && d.metabolism.glucose_model.is_none()
        && d.haemorrhage.is_none() && d.hepatic.is_none() && d.innate.is_none() && !after_loss
        && d.metformin.is_none() && d.pulmonary.is_none() && meal.is_none()
        && sources.pressure.is_none() && drink.is_none() && intake.is_none();
    // Version protocols where mitochondrial feedback can change transfers.
    // Preserve raw structural keys and the original reduced/two_pool grid:
    // these have no mitochondrial feedback into their stock equations.
    let live_key = |raw: String, drive: &Drive| {
        if drive.metabolism.glucose_model == Some(metab::GlucoseModel::TwoPoolLinear)
            || drive.metformin.is_some() || drive.cycling_reserve.is_some()
        {
            serde_json::to_string(&("mito_live_v1", raw)).map_err(|e| e.to_string())
        } else { Ok(raw) }
    };
    // Within a daily solve, the fluid configuration and meal plan are
    // immutable. Compare the changing fields as a single tuple rather than
    // repeatedly escaping the entire protocol at every clock edge. Keep
    // the dated motor key, intake edge and optional pressure/meal identity.
    // Mark the daily grid so a legacy wide preview resumes at its
    // committed observation instead of replaying on a different mesh.
    // A unified meal can change albumin synthesis via epithelial signalling
    // within the first cell. Bind the same law in compact and wire keys.
    let albumin_limited = d.haemorrhage.is_some() || d.hepatic.is_some() || d.innate.is_some()
        || intake.is_some_and(|day| day.unified) || after_loss;
    let daily_out = intake.is_some() && !final_edge;
    // Direct byte equality is collision-free. The local Sha256 implementation
    // allocates for block buffering and padding, so stream the compact tuple
    // straight into alternating scratch storage, with no nested JSON escapes.
    let pressure_key = sources.pressure.as_ref().map(|p| p.key);
    let mut compact_key = |d: &Drive, tilt: &[(u64, Pump)], start_us: u64| -> Result<String, String> {
        let day = intake.ok_or("missing daily schedule")?;
        let stroke = day.edges[..day.edges.partition_point(|&t| t <= start_us)].last();
        let mut buf = std::mem::take(&mut interior.key_scratch);
        serde_json::to_writer(&mut buf, &(
            "daily-v1", "mito_live_v1", &d, day.key_at(start_us), "uniform-300-v1", stroke, tilt,
            albumin_limited,
            meal.map(|m| (&m.key, m.response)), pressure_key,
            fluid.map(|_| "fluid_closure_v1"),
        )).map_err(|e| e.to_string())?;
        String::from_utf8(buf).map_err(|e| e.to_string())
    };
    let need_wire = (!interior.daily && saved.is_some()) || !daily_out;
    let wire_key = if !need_wire || (defer && (saved.is_none() || changed)) {
        String::new()
    } else {
        let key = if d.metformin.is_some_and(|m| m.start_day > 0.) {
            serde_json::to_string(&("metformin_oral_ka", &d))
        } else {
            serde_json::to_string(&d)
        }.map_err(|e| e.to_string())?;
        let key = live_key(key, &d)?;
        // An old constant-pressure partial cell must not replay under
        // time-varying tilt. Bind the exact dated pumps to the protocol.
        let key = if tilt.is_empty() { key } else {
            serde_json::to_string(&("tilt_v1", key, tilt)).map_err(|e| e.to_string())?
        };
        // An earlier experimental linear save may contain a clipped cell
        // charged under a different basal or peripheral law. Commit that prefix before the new law runs.
        let key = if linear_meal_controller {
            serde_json::to_string(&("linear_oral_substrate_v3", key)).map_err(|e| e.to_string())?
        } else { key };
        // Bind the albumin law before the first inflammatory transfer.
        // Otherwise after_loss would change the protocol on the first read.
        let key = if albumin_limited {
            serde_json::to_string(&("albumin_limited_v1", &key)).map_err(|e| e.to_string())?
        } else { key };
        let key = match meal {
            Some(trace) if two_pool => serde_json::to_string(&("meal_fed_v1", &key, &trace.key, trace.response))
                .map_err(|e| e.to_string())?,
            Some(trace) => serde_json::to_string(&("meal", &key, &trace.key)).map_err(|e| e.to_string())?,
            None => key,
        };
        let key = match intake {
            Some(day) => {
                // Never average a new bolus back over the preceding cell.
                let stroke = day.edges[..day.edges.partition_point(|&t|t<=start_us)].last();
                serde_json::to_string(&("daily-v1", &key, day.key_at(start_us), "uniform-300-v1", stroke)).map_err(|e| e.to_string())?
            }
            None => key,
        };
        let key = match &sources.pressure {
            Some(link) => serde_json::to_string(&("pump_feedback_v1", &key, link.key))
                .map_err(|e| e.to_string())?,
            None => key,
        };
        let key = if let Some(f) = fluid {
            serde_json::to_string(&("fluid_closure_v1", "epithelial_v2", key, f.cfg, f.area, f.routine_origin, f.skin.map(|s| &s.key)))
                .map_err(|e| e.to_string())?
        } else { key };
        match circadian.filter(|c| c.has_daily_schedule) {
            Some(c) => serde_json::to_string(&("circadian_v1", &key, c.key_tag))
                .map_err(|e| e.to_string())?,
            None => key,
        }
    };
    let compact = if interior.daily || daily_out { compact_key(&d, tilt, start_us)? } else { String::new() };
    // Once the source is exhausted at the LEFT edge of a cell, the cell
    // has no oral input to replay. Retiring the schedule cannot shift the
    // physical grid. Earlier cells still require their original signature.
    let oral_key = |left: u64, key: &str| {
        drink.filter(|t| !t.finished_at(left)).map(|trace|
            serde_json::to_string(&("oral_v3", key, &trace.key)).map_err(|e| e.to_string())
        ).transpose()
    };
    let fresh = ConservationBusState {
        elapsed_us: start_us,
        ..ConservationBusState::reference(subject)
    };
    // Version only affected continuations. Old unconstrained partial
    // ticks must start from the committed edge with its urine history.
    let tagged = |key: &str| serde_json::to_string(&("renal_supply_v1", key)).map_err(|e| e.to_string());
    let limited_at = |s: &ConservationBusState| -> Result<bool, String> {
        held_drive(d, tilt, s.elapsed_us).supply_limited(s.snapshot(0)?)
    };
    // A long stationary solve can restart from its structural seed
    // rather than the latest tick. Check that replay source as well.
    let limited_seed = |origin: u64, seed: Option<ConservationBusState>| -> Result<bool, String> {
        if !d.stationary_protocol() || d.capacity <= 1. {
            return Ok(false);
        }
        match seed {
            Some(left) => limited_at(&left),
            None if origin == 0 => limited_at(&ConservationBusState::reference(subject)),
            None => Ok(false),
        }
    };
    let mut cell = saved.and_then(|cp| cp.work_cell);
    let mut anchor_tag = 0.;
    let mut history = None;
    let mut initial = fresh;
    let mut anchor = fresh;
    let mut origin_us = start_us;
    let mut consumed = 0.;
    let mut course_start = start_us;
    let mut previous_ml = 0.;
    if let Some(cp) = saved {
        // A structural solve starting before WEEK finishes the acute prefix
        // at WEEK, then advances in whole TICKs from there. The course
        // origin still identifies its initial stocks and urine history.
        let week_grid = cp.origin_us > 0 && cp.origin_us < WEEK && start_us > WEEK
            && cp.anchor.elapsed_us >= WEEK && (cp.anchor.elapsed_us - WEEK) % TICK == 0
            && start_us.checked_sub(cp.anchor.elapsed_us).is_some_and(|tail| tail < TICK)
            && cp.renal_entry.is_some_and(|seed| {
                seed.subject == subject && seed.elapsed_us == cp.origin_us && seed.mito.is_none_or(MitoState::untagged)
            });
        if cp.current.subject != subject
            || cp.anchor.subject != subject
            || cp.current.elapsed_us != start_us
            || cp.anchor.elapsed_us > start_us
            || start_us - cp.anchor.elapsed_us >= MAX_BLOCK
            || cp.origin_us > cp.anchor.elapsed_us
            || (!week_grid && (cp.anchor.elapsed_us - cp.origin_us) % TICK != 0)
        {
            return Err("invalid coupled clock or subject".into());
        }
        if cp.protocol.contains("mito_live_v1") && cp.origin_us < start_us
            && !cp.current.mito.is_some_and(|m| m.live_mode)
        {
            return Err("missing committed mitochondrial state".into());
        }
        if let Some(ce) = cp.circadian_endocrine.as_deref() {
            let decoded = ce.validate(cp.anchor.elapsed_us, cp.current.elapsed_us, subject)?;
            past_endo = Some(decoded);
            opening_endo = decoded.1;
            endo_anchor = opening_endo;
            sources.endocrine.set(opening_endo);
        }
        initial = cp.current;
        if cp.anchor_tag > cp.anchor.stocks.lactate_ecf_mmol
            || cell.is_some_and(|w| w.end_us != start_us || w.start_us >= start_us
                || w.end_us - w.start_us > TICK || w.lactate_oxidized_mmol > w.cleared_mmol
                || !w.oxygen().is_finite() || w.tagged_mmol > initial.stocks.lactate_ecf_mmol
                || (cp.anchor.elapsed_us == start_us && w.tagged_mmol != cp.anchor_tag))
        {
            return Err("invalid exercise carbon checkpoint".into());
        }
        // Never reconstruct an old partial transfer under a different
        // limit. Continue from the observed stocks and carry its extrema.
        let legacy_debt = d.pulmonary.is_some() && cp.anchor.elapsed_us < start_us
            && !cp.timed_debt_preview;
        // Pre-mineral observations have no committed endocrine or mineral
        // history. Resume from the observed edge, not a retroactive preview.
        let legacy_mineral = !d.acid_only && !d.duct_only && start_us > cp.origin_us
            && cp.current.mineral == mineral::Memory::default();
        let (same, replay) = if changed || legacy_mineral {
            (false, false)
        } else {
            let prior;
            let protocol = if let Some((old, limited)) = prior_drive {
                let raw = live_key(serde_json::to_string(&old).map_err(|e| e.to_string())?, &old)?;
                prior = if limited { tagged(&raw)? } else { raw };
                &prior
            } else {
                &cp.protocol
            };
            let base = if interior.daily { &compact } else { &wire_key };
            let oral = oral_key(cp.anchor.elapsed_us, base)?;
            let incoming = oral.as_ref().unwrap_or(base);
            let same = incoming == protocol;
            let old_cell = cp.current.mito.is_some_and(|m| !m.live_mode);
            // Old previews predate the nutrient transfers. Promote the
            // committed edge once, without forging a historical intake.
            let legacy_n = !d.duct_only && !d.acid_only && start_us > 0
                && initial.nitrogen.elapsed_us == 0;
            let replay = !old_cell && !legacy_debt && !legacy_n && if same {
                !limited_at(&cp.current)?
                    && (cp.anchor.elapsed_us == start_us || !limited_at(&cp.anchor)?)
                    && !limited_seed(cp.origin_us, cp.renal_entry)?
            } else {
                protocol.starts_with("[\"renal_supply_v1\",") && *protocol == tagged(&incoming)?
            };
            (same, replay)
        };
        if let Some((begin, before, through)) = cp.urine_course.as_ref()
            .filter(|_| !cp.duct_only && !cp.acid_only && !d.duct_only && !d.acid_only) {
            let volume = |v: &str| v.parse::<f64>().ok()
                .filter(|x| x.is_finite() && *x >= 0.)
                .ok_or("invalid urine course volume");
            let (before, through) = (volume(before)?, volume(through)?);
            if *begin > cp.origin_us || before > through {
                return Err("inconsistent urine course".into());
            }
            course_start = *begin;
            previous_ml = if replay { before } else { through };
        } else if replay {
            // A legacy checkpoint only records the current segment.
            course_start = cp.origin_us;
        }
        if let Some(past) = cp.sepsis_anchor {
            past.check(cp.anchor.elapsed_us)?;
            if cp.sepsis_edge.is_some() != (cp.anchor.elapsed_us < start_us) {
                return Err("sepsis edge does not match the clipped interval".into());
            }
            if let Some(edge) = cp.sepsis_edge {
                edge.check(start_us)?;
                if edge.start_us != past.start_us || edge.reference_gfr != past.reference_gfr
                    || past.through(edge) != edge
                {
                    return Err("inconsistent sepsis edge".into());
                }
            }
            if d.track_sepsis {
                history = Some(if replay {
                    past
                } else {
                    cp.sepsis_edge.unwrap_or(past)
                });
            }
        } else if cp.sepsis_edge.is_some() || (d.track_sepsis && (same || replay)) {
            // Pre-extrema saves lack the episode marker in their protocol.
            // They start observation at the first recoverable patient state.
            return Err("missing sepsis anchor".into());
        }
        if !replay {
            if let Some(m) = &marrow { m.reset(); }
        }
        anchor_tag = if replay { cp.anchor_tag } else { cell.map_or(0., |w| w.tagged_mmol) };
        if replay {
            gut_anchor = prior_gut.map(|v| Epithelium::decode(&v[0])).transpose()?;
            sources.epithelium.set(gut_anchor);
            anchor = cp.anchor;
            if let Some(old) = past {
                fluid_anchor = old.anchor;
                sources.inventory.set(fluid_anchor);
            }
            if let Some((old_anchor, _)) = past_endo {
                endo_anchor = old_anchor;
                sources.endocrine.set(endo_anchor);
            }
            // Legacy fractional save inside the very first dose tick. Its
            // anchor has no cell yet. Replay with unknown export history
            // so the preview remains exact without fabricating a zero.
            if anchor.mito.is_none() && d.metformin.is_some()
                && initial.mito.is_some_and(|cell| cell.cumulative_excess_export_mmol.is_none())
            {
                let mut cell = crate::molecular::bioenergetics::MitoState::REST;
                cell.cumulative_excess_export_mmol = None;
                anchor.mito = Some(cell);
            }
            origin_us = cp.origin_us;
            consumed = cp
                .anchor_urine
                .parse::<f64>()
                .map_err(|_| "bad urine integral")?;
            if !consumed.is_finite() || consumed < 0. {
                return Err("bad urine integral".into());
            }
        } else {
            anchor = initial;
        }
    }
    // Track minimum factor activity at committed grid points. A partial
    // preview contributes to this report, never to a later prefix.
    let mut floor = saved
        .and_then(|x| x.factor_floor.as_ref())
        .map(|v| v.parse::<f64>().map_err(|_| "invalid factor minimum"))
        .transpose()?
        .unwrap_or(1.);
    if !(0. ..=1.).contains(&floor) {
        return Err("invalid factor minimum".into());
    }
    floor = floor.min(anchor.stocks.clotting_factors_2_7_9_10_frac);
    if two_pool && anchor.fed.is_none() {
        anchor.fed = Some(metab::fed::Signals::start(&anchor.snapshot(0)?));
    }
    if anchor.fed.is_some() != two_pool {
        return Err("cannot discard the saved two_pool glucose state".into());
    }
    let mut cells_anchor = marrow.as_ref().map(|m| m.tick.get());
    let mut state = anchor;
    let mut subs = 0;
    let mut urine_ml;
    let mut total = BalanceAudit::check(&Transfers::default(), Boundary::default(), 0)?;
    let mut remainder = Boundary::default();
    let mut start_ml = consumed;
    let mut amounts = renal::RenalAmounts::default();
    // An antibiotic, bleed or treatment transition starts another fixed
    // protocol. Reuse only when the entire incoming state (including the
    // compensated carries and the absolute time) matches.
    let entry = anchor;
    let mut local_floor = entry.stocks.clotting_factors_2_7_9_10_frac;
    let mut local = if d.track_sepsis {
        Some(SepsisExtrema::sample(entry.elapsed_us, &held_drive(d, tilt, entry.elapsed_us).project(entry.snapshot(0)?)?.0))
    } else {
        None
    };
    // A constant protocol longer than a week can be solved directly
    // from its physical origin or an identical canonical multistep prefix.
    // Never treat a fractional preview as a BDF history sample.
    // Restart the multistep history at a real structural change. Only
    // replay a partial window if the entire protocol still matches.
    // Once no distinguishable label remains, stationary protocols may
    // reuse their normal prefix and long-duration acceleration again.
    let track_work = d.cycling_reserve.is_some()
        || anchor_tag + anchor.stocks.lactate_ecf_mmol != anchor.stocks.lactate_ecf_mmol;
    // The stationary solver has no coordinate for a recovering protein pool.
    let entry_endo = endo_anchor;
    let eligible = marrow.is_none() && fluid.is_none() && intake.is_none() && !has_daily_circ && !d.metabolism.fasting
        && !track_work && state.stocks.albumin_isf_delta_g == 0.
        && state.stocks.albumin_plasma_g == CompartmentState::reference(subject).albumin_plasma_g
        && sources.pressure.is_none() && meal.is_none() && drink.is_none() && state.oral_limit_ml == 0.
        && state.mito.is_none_or(MitoState::untagged) && state.fed.is_none() && d.stationary_protocol();
    let renal_entry = if eligible && changing_capacity && observe.is_none() && origin_us > 0 {
        if start_us == origin_us {
            Some(initial)
        } else {
            saved.and_then(|cp| cp.renal_entry)
        }
    } else { None };
    if let Some(left) = renal_entry {
        if left.elapsed_us != origin_us || left.subject != subject || left.mito.is_some_and(|m| !m.untagged()) {
            return Err("invalid structural filtration origin".into());
        }
        left.snapshot(0)?;
    }
    let implicit = eligible && end > WEEK && dt_us > 0
        && (renal_entry.is_some() || (origin_us == 0 && (start_us > 0 || saved.is_none())));
    // Eligibility belongs to the filtration owner, never to a diagnosis
    // or a future event. Observation callbacks are not part of a Drive key.
    let trace = !d.acid_only && !d.duct_only;
    let mut iron_samples = Vec::new();
    let next_iron = (start_us / IRON + 1) * IRON;
    if trace && start_us < end && entry_iron_needed {
        iron_samples.push((start_us, next_iron, iron_at(start_us, &initial, held_drive(d, tilt, start_us), observe)?));
    }
    // The immune observer requires the full blood trajectory. The lobule
    // only needs its three reversible injury states and exposure clock.
    oxygen.record(&initial);
    // Neither gas owner is present in a stationary interval. It can
    // span many observations in one block or a cached prefix. A held
    // change of workload can activate respiration inside the interval.
    if d.pulmonary.is_none() && !d.work_respiration && holds.is_empty() {
        while let Some(at) = oxygen.next().filter(|&t| t >= start_us && t <= end) {
            oxygen.values.push((at, initial.stocks.pao2_mmhg));
        }
    }
    let oxygen_start = lobule.as_deref().map(|x| x.position);
    let cache = marrow.is_none() && fluid.is_none() && intake.is_none() && !has_daily_circ && !d.metabolism.fasting && !track_work && blood.is_none() && meal.is_none() && drink.is_none() && observe.is_none() && !implicit && origin_us == start_us && consumed == 0. && dt_us >= TICK;
    if cache {
        let hit = PREFIX.with(|p| {
            p.borrow()
                .iter()
                .filter(|a| {
                    a.entry == entry
                        && a.endocrine_entry == entry_endo
                        && a.oxygen_start == oxygen_start
                        && a.drive == d
                        && a.order == order
                        && a.state.elapsed_us <= end
                        && oxygen.next().is_none_or(|t| a.state.elapsed_us <= t)
                })
                .max_by_key(|a| a.state.elapsed_us)
                .cloned()
        });
        if let Some(a) = hit {
            if let (Some(x), Some(end)) = (lobule.as_deref_mut(), a.oxygen_end) {
                x.position = end;
            }
            iron_samples = a.iron_samples;
            local = a.sepsis;
            local_floor = a.factor_floor;
            floor = floor.min(a.factor_floor);
            state = a.state;
            anchor = state;
            sources.endocrine.set(a.endocrine);
            endo_anchor = a.endocrine;
            subs = a.subs;
            total = a.audit;
            remainder = a.remainder;
            consumed = a.urine;
            amounts = a.amounts;
        }
    }
    let mut anchored = local;
    urine_ml = consumed;
    if initial.elapsed_us > anchor.elapsed_us {
        let mut previous = anchor;
        let mut preview = BalanceAudit::check(&Transfers::default(), Boundary::default(), 0)?;
        let mut partial = false;
        let mut preview_tag = anchor_tag;
        while previous.elapsed_us < initial.elapsed_us {
            // During recovery tagged lactate spares adipose substrate.
            // Recreate the same input as the forward cell even for a read.
            sources.work.set(track_work.then_some(metab::WorkGas {
                start_us: previous.elapsed_us, tagged_mmol: preview_tag, ..Default::default()
            }));
            let remaining = initial.elapsed_us - previous.elapsed_us;
            let (a, ml, full, partial_amounts) = segment(
                &mut previous,
                &d,
                Some(&sources),
                order,
                remaining,
                &mut 0,
                if dt_us == 0 { local.as_mut() } else { None },
            )?;
            preview_tag = sources.work.take().map_or(0., |w| w.tagged_mmol);
            if !partial && full {
                return Err("invalid coupled anchor".into());
            }
            partial = true;
            preview.boundary.add(a.boundary);
            start_ml += ml;
            // Exclude only the already committed part of the open cell.
            // Previous complete cells are outside this reporting interval.
            if dt_us > 0 { amounts.add_scaled(partial_amounts, -1.); }
        }
        if prior_gut.is_some() && sources.epithelium.get() != opening_gut {
            return Err("inconsistent epithelium preview".into());
        }
        if dt_us == 0 {
            state = initial;
            urine_ml = start_ml;
            sources.epithelium.set(opening_gut);
            if past_endo.is_some() {
                sources.endocrine.set(opening_endo);
            }
        } else {
            total.boundary.subtract(preview.boundary);
            if past_endo.is_some() && sources.endocrine.get() != opening_endo {
                return Err("inconsistent circadian_endocrine preview".into());
            }
            sources.endocrine.set(endo_anchor);
            sources.epithelium.set(gut_anchor);
        }
        if fluid.is_some() {
            if sources.inventory.get() != opening { return Err("inconsistent fluid_closure preview".into()); }
            if dt_us > 0 { sources.inventory.set(fluid_anchor); }
        }
        if dt_us > 0 {
            if let (Some(m), Some(left)) = (&marrow,cells_anchor) { m.tick.set(left); }
        }
        // Older, non-feedback previews have no cellular state. Validate
        // every stock and carry on their original grid. A zero read must
        // leave the missing field absent until positive time is accepted.
        if initial.mito.is_none() && anchor.mito.is_none()
            && !linear_meal_controller && d.metformin.is_none() && d.cycling_reserve.is_none()
        {
            previous.mito = None;
        }
        sources.next.set(None);
        if previous != initial {
            return Err("invalid coupled preview".into());
        }
    }
    oxygen.record(&state);
    let mut recorded_tail = false;
    if implicit {
        let seed = renal_entry.unwrap_or_else(|| ConservationBusState::reference(subject));
        let mut trajectory = seed;
        let solve = if renal_entry.is_some() { transient::structural } else { transient::run };
        if let Some((volume, mut audit, rejected, runs)) = solve(&mut trajectory, &d, end, order)
        {
            // The multistep solver starts at physical origin. Only the
            // unconsumed portion belongs to this iron interval.
            recorded_tail = true;
            iron_samples.clear();
            let opening = start_us / IRON * IRON;
            for (at, next, gfr) in runs {
                if next > opening {
                    iron_samples.push((at.max(start_us), next, gfr));
                }
            }
            // The ledger is interval-local. Subtract transfers already
            // committed through the saved time, including compensation.
            if start_us != seed.elapsed_us {
                let prior = initial
                    .stocks
                    .actual(&seed.stocks, &initial.carry, &seed.carry);
                let mut prior_b = Boundary::measured(&prior);
                let h = (start_us - seed.elapsed_us) as f64 / HOUR_US as f64;
                prior_b.adipose_tg_kg = 1.5 * CompartmentState::reference(subject).ecf_l() * h * KG_PER_NEFA;
                let released = (prior_b.adipose_tg_kg - prior.d_adipose_tg_kg) / KG_PER_NEFA;
                prior_b.nefa_mmol -= released;
                prior_b.internal_glycerol_c6_mmol = released / 6.;
                prior_b.amino_acid_n_mmol = h * FED_N_H;
                prior_b.muscle_protein_kg = 0.;
                prior_b.urea_mmol = seed.nitrogen.sums[1] - initial.nitrogen.sums[1];
                audit.boundary.subtract(prior_b);
            }
            anchor = trajectory;
            state = trajectory;
            total = audit;
            subs = rejected;
            consumed = volume;
            urine_ml = volume;
            if end > start_us {
                let mut endo = sources.endocrine.get();
                let ins_rel = state.stocks.insulin_plasma_pmol / (state.stocks.plasma_volume_l * 25.49);
                let ket_mm = state.stocks.ketone_ecf_mmol / state.stocks.ecf_l();
                endo.advance_macro(
                    end - start_us,
                    ClockSample::default(),
                    EndocrineInputs {
                        insulin_rel: ins_rel,
                        ketone_mm: ket_mm,
                        fasting: d.metabolism.fasting,
                        adipose_ratio_override: Some(adipose_ratio(&state.stocks, subject)),
                        ..Default::default()
                    },
                );
                sources.endocrine.set(endo);
                endo_anchor = endo;
            }
        }
    }
    let mut tag = anchor_tag;
    let mut aligned = true;
    let (mut d, mut tilt) = (d, tilt);
    let mut shifts = holds.iter().peekable();
    // Preserve the original left-to-right sum even when grouping starts
    // midway through a call. Never insert this reporting sum into stocks.
    let prefix = preceding.filter(|_| !holds.is_empty());
    let mut collected = prefix.map_or(0., |p| p.urine_ml);
    let mut prior_amounts = prefix.and_then(|p| p.renal_amounts).unwrap_or_default();
    let mut boundaries = prefix.map(|p| p.audit.boundary).unwrap_or_default();
    while state.elapsed_us < end {
        if let Some(h) = shifts.next_if(|h| h.at == state.elapsed_us) {
            debug_assert!(daily_out && aligned && !track_work && !cache);
            // Close a full work segment in its own arithmetic order. No
            // re-serialization of marrow, gut, fluid or endocrine anchors.
            // Energy reads only the committed stocks and subject. Do not
            // evaluate terminal tubular rates for this internal check.
            let snap = state.snapshot(0)?;
            check_energy(h.at, &snap)?;
            consumed = 0.;
            previous_ml += urine_ml;
            collected += urine_ml - start_ml;
            urine_ml = 0.;
            start_ml = 0.;
            amounts.add_scaled(prior_amounts, 1.);
            prior_amounts = std::mem::take(&mut amounts);
            total.boundary.add(boundaries);
            boundaries = std::mem::take(&mut total.boundary);
            remainder = Boundary::default();
            origin_us = h.at;
            d.pump = h.pump;
            d.metabolism.exercise = h.exercise;
            d.work_respiration |= !d.ventilation && d.room_air_stimulus();
            tilt = &h.tilt;
            sources.tilt = tilt;
        }
        let remaining = shifts.peek().map_or(end, |h| h.at) - state.elapsed_us;
        let previous_subs = subs;
        let left = state;
        let left_endo = sources.endocrine.get();
        let left_gut = sources.epithelium.get();
        // Start at the replay anchor, never at the caller's clipped read.
        // Adaptive children append only on commit. The most recent actual
        // interval supplies rates, never the mean over the whole request.
        sources.work.set(track_work.then_some(metab::WorkGas {
            start_us: left.elapsed_us, tagged_mmol: tag, ..Default::default()
        }));
        // A tumour edge inside this cell is a clipped read, never an
        // integration boundary. Restore all auxiliary clocks before the
        // accepted segment, and keep the filtration observer detached.
        if let Some(at) = oxygen.next().filter(|&t| t > left.elapsed_us
            && t - left.elapsed_us < remaining.min(TICK))
        {
            let mut preview = left;
            let trial = sources.clone();
            // Owned Cells are copied above. Only the borrowed marrow
            // session has a mutable physiological clock.
            let tick = marrow.as_ref().map(|m| m.tick.get());
            let result = segment(&mut preview, &d, Some(&trial), order,
                at - left.elapsed_us, &mut 0, None);
            if let (Some(m), Some(tick)) = (&marrow, tick) { m.tick.set(tick); }
            result?;
            oxygen.record(&preview);
        }
        // Restrict sampling to accepted real cells, never the iron preview.
        sources.filtration = interior.filtration.as_ref();
        let (a, ml, full, cell_amounts) = segment(
            &mut state,
            &d,
            Some(&sources),
            order,
            remaining,
            &mut subs,
            local.as_mut(),
        )?;
        sources.filtration = None;
        // Only accepted cells. Use the opening mucosa, including the original
        // anchor when a fractional preview is replayed. No terminal lookahead.
        if let Some(day) = intake.filter(|day| day.unified) {
            use crate::basal_immune_axis::{Epithelium, State};
            let r = day.colon_reference;
            let gut = left_gut.unwrap_or_else(|| Epithelium::start(r, State::REST));
            let fold = gut.output(r, left.elapsed_us).1;
            let path = &mut interior.portal_lps;
            if fold != 1. || path.last().is_some_and(|&(_, prev)| prev != 1.) {
                path.push((left.elapsed_us, fold));
            }
        }
        oxygen.record(&state);
        cell = sources.work.take();
        tag = cell.map_or(0., |w| w.tagged_mmol);
        // A partial observation can now span many ticks. Preserve exactly
        // the old prefix policy: only the last completed anchor, with the
        // audit, integral and compensators as of *that* anchor.
        if cache && aligned && !full && anchor.elapsed_us > entry.elapsed_us {
            retain(Prefix {
                oxygen_start,
                oxygen_end: lobule.as_deref().map(|x| x.position),
                iron_samples: iron_samples.clone(),
                sepsis: anchored,
                entry,
                endocrine_entry: entry_endo,
                endocrine: endo_anchor,
                factor_floor: local_floor,
                state: anchor,
                drive: d,
                order,
                audit: total,
                remainder,
                urine: consumed,
                amounts,
                subs: previous_subs,
            });
        }
        if left.elapsed_us >= start_us {
            if let Some(emit) = blood.as_deref_mut() {
                emit(left.elapsed_us, &left.stocks);
            }
        }
        if let Some(x) = lobule.as_deref_mut() {
            // Keep the accepted left sample but charge only new time.
            x.observe(left.elapsed_us.max(start_us), state.elapsed_us, &left.stocks,
                d.pulmonary.is_some() || d.work_respiration);
        }
        let at = (left.elapsed_us.div_ceil(IRON) * IRON).max(next_iron);
        if trace && !recorded_tail && at < state.elapsed_us {
            let mut observed = left;
            // On an off-grid five-minute interval sample a copy exactly at
            // the iron boundary. Never commit the observation to the bus.
            if at > left.elapsed_us && state.elapsed_us - left.elapsed_us <= TICK {
                let right = marrow.as_ref().map(|m| m.tick.get());
                if let (Some(m), Some(before)) = (&marrow, cells_anchor) { m.tick.set(before); }
                let accepted_next = sources.next.take();
                let accepted_endo = sources.endocrine.get();
                sources.endocrine.set(left_endo);
                let right_gut = sources.epithelium.replace(left_gut);
                let accepted = sources.inventory.get();
                if fluid.is_some() { sources.inventory.set(fluid_anchor); }
                segment(&mut observed, &d, Some(&sources), order,
                    at-left.elapsed_us, &mut 0, None)?;
                if fluid.is_some() { sources.inventory.set(accepted); }
                sources.next.set(accepted_next);
                sources.endocrine.set(accepted_endo);
                sources.epithelium.set(right_gut);
                if let (Some(m), Some(after)) = (&marrow, right) { m.tick.set(after); }
            }
            let gfr = iron_at(at, &observed, held_drive(d, tilt, at), observe)?;
            iron_samples.push((at, state.elapsed_us.div_ceil(IRON) * IRON, gfr));
        }
        // A real change of workload commits an off-grid partial cell as
        // the new anchor. An external observation never has this effect.
        aligned &= full || shifts.peek().is_some_and(|h| h.at == state.elapsed_us);
        urine_ml += ml;
        amounts.add_scaled(cell_amounts, 1.);
        total.include_maxima(&a);
        total.boundary.accumulate(a.boundary, &mut remainder);
        if aligned {
            anchored = local;
            if fluid.is_some() { fluid_anchor = sources.inventory.get(); }
            endo_anchor = sources.endocrine.get();
            gut_anchor = sources.epithelium.get();
            cells_anchor = marrow.as_ref().map(|m| m.tick.get());
            anchor_tag = tag;
            local_floor = local_floor.min(state.stocks.clotting_factors_2_7_9_10_frac);
            floor = floor.min(local_floor);
            anchor = state;
            consumed = urine_ml;
        }
    }
    if cache && aligned && state.elapsed_us > entry.elapsed_us {
        retain(Prefix {
            oxygen_start,
            oxygen_end: lobule.as_deref().map(|x| x.position),
            iron_samples: iron_samples.clone(),
            sepsis: anchored,
            entry,
            endocrine_entry: entry_endo,
            endocrine: sources.endocrine.get(),
            factor_floor: local_floor,
            state,
            drive: d,
            order,
            audit: total,
            remainder,
            urine: consumed,
            amounts,
            subs,
        });
    }
    let compact = if let Some(last) = holds.last() {
        total.boundary.add(boundaries);
        amounts.add_scaled(prior_amounts, 1.);
        compact_key(&d, tilt, last.at)?
    } else { compact };
    let (snapshot, renal, limited, ..) = held_drive(d, tilt, end).project_budget(state.snapshot(0)?)?;
    let needs_tag = limited || (anchor.elapsed_us < end &&
        held_drive(d, tilt, anchor.elapsed_us).supply_limited(anchor.snapshot(0)?)?)
        || limited_seed(origin_us, renal_entry)?;
    let key = if defer {
        interior.plain = Some((d, needs_tag));
        String::new()
    } else {
        let base = if daily_out { compact } else { wire_key };
        let key = oral_key(anchor.elapsed_us, &base)?.unwrap_or(base);
        if needs_tag { tagged(&key)? } else { key }
    };
    interior.daily = daily_out;
    // Report the time-weighted course rate, including earlier capacity
    // and treatment windows. The volume below stays interval-local.
    let through_ml = previous_ml + urine_ml;
    if !through_ml.is_finite() || through_ml < previous_ml {
        return Err("invalid cumulative urine output".into());
    }
    let mean_urine_ml_min = if d.duct_only || d.acid_only {
        0.
    } else if end > course_start {
        through_ml * 6e7 / (end - course_start) as f64
    } else {
        renal.urine_flow_ml_min
    };
    let aggregate = |window: SepsisExtrema| history.map_or(window, |past| past.through(window));
    let sepsis_anchor = anchored.map(aggregate);
    let sepsis = local.map(aggregate);
    if let Some(emit) = binding {
        iron_samples.iter().copied().for_each(emit);
    }
    let iron_samples = iron_samples.into_iter()
        .map(|(at, until, sample)| (at, until, sample.gfr_ml_min)).collect();
    Ok((
        Outcome {
            bio: (state.mito.unwrap_or(MitoState::REST_LIVE),
                resting_input(BioInput::from_bus(&state.stocks, state.fed.map_or(0., |s| s.incretin),
                    d.metabolism.exercise, 0.).with_pi_avail(snapshot.pi_avail()), &d)),
            circadian_endocrine: sources.endocrine.get(),
            work_cell: cell,
            glucose_model: d.metabolism.glucose_model,
            tissue_glucose_mmol: state.fed.map(|_| metab::fed::basal_tissue(subject)
                + state.stocks.glucose_tissue_delta_mmol),
            meal_start_us: meal.map(|_| start_us),
            sepsis,
            nitrogen: state.nitrogen,
            snapshot,
            acid_only: d.acid_only,
            duct_only: d.duct_only,
            factor_floor: floor.min(state.stocks.clotting_factors_2_7_9_10_frac),
            lung_active: d.pulmonary.is_some(),
            work_gas_active: d.work_respiration,
            metformin_mmol: state.mito.map_or(0., |cell| cell.tagged_mmol),
            metformin_export_mmol: state.mito.and_then(|cell| cell.cumulative_excess_export_mmol),
            liver_active: d.hepatic.is_some(),
            renal,
            block: d.renal,
            audit: total,
            subdivisions: subs,
            urine_ml: if dt_us == 0 { 0. } else { (urine_ml - start_ml) + collected },
            renal_interval_us: if d.duct_only || d.acid_only { 0 } else { dt_us },
            renal_amounts: (!recorded_tail && prefix.is_none_or(|p| p.renal_amounts.is_some())).then_some(amounts),
            mean_urine_ml_min,
        },
        Saved {
            filtration: Filtration::default(),
            fluid_closure: fluid.map(|_| {
                let current = sources.inventory.get();
                Box::new(if daily_out {
                    FluidClosureSaved { schema_version: 1, anchor: fluid_anchor, current, digest: String::new() }
                } else {
                    FluidClosureSaved::seal(fluid_anchor, current, anchor.elapsed_us, end, subject)
                })
            }),
            circadian_endocrine: {
                let cur_endo = sources.endocrine.get();
                if endo_anchor == CircadianEndocrineState::REST
                    && cur_endo == CircadianEndocrineState::REST
                    && !has_daily_circ
                {
                    None
                } else {
                    Some(Box::new(CircadianEndocrineSaved::seal(
                        endo_anchor,
                        cur_endo,
                        anchor.elapsed_us,
                        end,
                        subject,
                    )))
                }
            },
            basal_immune: None,
            epithelium: sources.epithelium.get().zip(intake).map(|(cur, day)| {
                let left = gut_anchor.unwrap_or_else(|| Epithelium::start(day.colon_reference,
                    d.innate.map_or(crate::basal_immune_axis::State::REST, |c| c.at(anchor.elapsed_us))));
                Box::new([left.encode(), cur.encode()])
            }),
            marrow: marrow.zip(cells_anchor).map(|(m,left)|Box::new(m.finish(anchor.elapsed_us,left,end))),
            linear_meal_controller,
            work_cell: cell,
            anchor_tag,
            episodes: EpisodeOrigins::default(),
            iron_samples,
            sepsis_anchor,
            sepsis_edge: sepsis.filter(|_| anchor.elapsed_us < end),
            haemorrhage: d.haemorrhage.map(|q| q.course),
            renal_entry,
            timed_debt_preview: d.pulmonary.is_some() && anchor.elapsed_us < end,
            // Retire a settled response at a physical boundary. An
            // observation in a partial tick cannot change future forcing.
            // A recurrent day has more work after sleep. Retire only
            // outside the day or an arbitrary midnight save would split
            // the urine sum into different floating-point groupings.
            work_respiration: d.work_respiration && (intake.is_some() || anchor.elapsed_us < end || d.room_air_stimulus()
                || anchor.stocks.paco2_mmhg != 40. || anchor.stocks.pao2_mmhg != 95.),
            current: state,
            anchor,
            protocol: key,
            origin_us,
            tone,
            acid_only: d.acid_only,
            duct_only: d.duct_only,
            factor_floor: (floor < 1.).then(|| floor.to_string()),
            anchor_urine: consumed.to_string(),
            urine_course: (!d.duct_only && !d.acid_only)
                .then(|| (course_start, previous_ml.to_string(), through_ml.to_string())),
        },
    ))
}

#[test]
fn r1_terminal_nefa_includes_compensated_donor() {
    for opening in [0.1_f64, 1e-6, 5.355, 1.] {
        let ulp = opening.next_up() - opening;
        for carry in [-opening * f64::EPSILON, -0.75 * ulp, -0.5 * ulp, 0., 0.5 * ulp] {
            for initial in [0., -opening, -opening / 2.] {
                let mut delta = initial;
                let actual = limit_debit(opening, carry, &mut delta, 2. * opening);
                assert!(credited(opening, delta, carry).0 >= 0.);
                assert!(credited(opening, delta.next_down(), carry).0 < 0. || delta == -opening);
                assert!((initial - delta - actual).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn metformin_delay_distinguishes_source_from_remaining_stock() {
    use crate::molecular::bioenergetics::MitoState;
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let ecf = CompartmentState::reference(subject).ecf_l();
        let run = |start_day: f64| {
            // Match filtration and distribution across arms. In the live host
            // both are consequences of prior exposure and can diverge.
            let bp = crate::pk_barrier::lookup_drug_biophysics("metformin").unwrap();
            let cl = bp.cl_total_healthy_ml_min;
            let dose = Metformin {
                start_day, input: 5. * cl,
                nonrenal_ml_min: cl * (1. - bp.f_renal), renal_ml_min: cl * bp.f_renal,
            };
            let mut cell = MitoState::REST;
            for i in 0..864 {
                let h = f64::from(i) / 12.;
                if h < 24. * start_day { continue; }
                let free = dose.free_um(h, 1. / 12., 105.);
                cell.advance(free, ecf, 1. / 12., 1.).unwrap();
                if i == 431 {
                    let mut b = ConservationBusState::reference(subject);
                    b.mito = Some(cell);
                    let mut json = serde_json::to_value(b).unwrap();
                    let copy: ConservationBusState = serde_json::from_value(json.clone()).unwrap();
                    assert_eq!(copy.mito, b.mito);
                    assert!(json.as_object_mut().unwrap().remove("mito_excess_export_mmol").is_some());
                    let old: ConservationBusState = serde_json::from_value(json).unwrap();
                    assert_eq!(old.mito.unwrap().cumulative_excess_export_mmol, None);
                }
            }
            cell
        };
        let maintenance = run(0.);
        let late = run(1.);
        let total = late.cumulative_excess_export_mmol.unwrap();
        assert!(total > late.tagged_mmol && late.tagged_mmol > 0.);
        assert!(total < maintenance.cumulative_excess_export_mmol.unwrap());
    }
}

#[test]
fn sepsis_prefix_preserves_entry_and_clips_partial_history() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let state = ConservationBusState::reference(subject);
        let v = state.snapshot(0).unwrap().derived;
        let drive = Drive {
            pump: Pump {
                dependent_fraction: None,
                map: v.map_mmhg, cvp: v.cvp_mmhg, la: v.la_pcwp_mmhg,
                co: v.co_l_min, pa: v.pa_mean_mmhg, hr: v.hr_bpm, conductance: 1.,
            },
            innate: None,
            haemorrhage: None,
            track_sepsis: true,
            suppress_dilution: false,
            finite_energy: None,
            maintenance_intake: None,
            pulmonary: Some(lung::LungCirculationDrive { sepsis: 1., ..Default::default() }),
            hepatic: None, renal: Default::default(), metabolism: Default::default(),
            metformin: None, acid_only: false, duct_only: false, ventilation: false,
            daily_fast: false,
            cycling_reserve: None,
            work_respiration: false,
            treatment_start_us: 0, tgf_start_us: None, capacity: 0.61, age_origin: None, injury: None,
        };
        let solve = |t, dt, d, cp: Option<&Saved>| {
            advance(subject, t, dt, FluxExecutionOrder::Canonical, d, cp).unwrap()
        };
        let cut = 9 * HOUR_US + TICK / 3;
        let (before, partial) = solve(0, cut, drive, None);
        let saved: Saved = serde_json::from_str(&serde_json::to_string(&partial).unwrap()).unwrap();
        // The first observation on restart is a committed partial cell.
        // Read a second point inside that same cell without re-anchoring.
        let off_grid = cut + 12_345_678;
        let end = cut + 2 * TICK;
        let mut oxygen = OxygenSamples {
            times: &[cut, off_grid, cut + 2 * TICK / 3], values: Vec::new(),
        };
        let (_, observed) = advance_with_binding(subject, cut, end - cut,
            FluxExecutionOrder::Canonical, drive, Some(&saved), None, false, None,
            None, None, None, None, None, None, None, &mut IntervalKey::default(),
            true, None, None, &[], true, &[], &|_, _| Ok(()), None, &mut oxygen).unwrap();
        let (_, plain) = solve(cut, end - cut, drive, Some(&saved));
        assert_eq!(serde_json::to_string(&observed).unwrap(), serde_json::to_string(&plain).unwrap());
        assert_eq!(oxygen.values.len(), oxygen.times.len());
        for (at, sample) in oxygen.values {
            let exact = solve(cut, at - cut, drive, Some(&saved)).0;
            assert_eq!(sample.to_bits(), exact.snapshot.stocks.pao2_mmhg.to_bits());
        }
        let event = before.sepsis.unwrap();
        assert_eq!(event.map_us, cut);
        assert_eq!(saved.sepsis_edge, Some(event));
        assert!(saved.sepsis_anchor.unwrap().map_us < cut);
        assert_eq!(event.reference_gfr, drive.project(state.snapshot(0).unwrap()).unwrap().0.derived.gfr_ml_min);
        assert_eq!(solve(cut, 0, drive, Some(&saved)).0.sepsis, Some(event));
        assert!(saved.timed_debt_preview);
        let mut legacy = serde_json::to_value(&saved).unwrap();
        legacy.as_object_mut().unwrap().remove("timed_debt_preview");
        let legacy: Saved = serde_json::from_value(legacy).unwrap();
        let (read, upgraded) = solve(cut, 0, drive, Some(&legacy));
        assert_eq!(read.sepsis, Some(event));
        assert_eq!(upgraded.current, saved.current);
        assert_eq!(upgraded.anchor, saved.current);
        assert_eq!(read.urine_ml, 0.);

        // A real change commits the fractional state. The prior MAP trough
        // must survive later cache hits from the recovery protocol.
        let mut recovery = drive;
        recovery.pulmonary.as_mut().unwrap().sepsis = 0.1;
        let (later, _) = solve(cut, 6 * HOUR_US, recovery, Some(&saved));
        let (hit, _) = solve(cut, 6 * HOUR_US, recovery, Some(&saved));
        assert_eq!(hit.sepsis, later.sepsis);
        assert_eq!(hit.sepsis.unwrap().map_us, cut);
        assert!(hit.snapshot.derived.map_mmhg > event.min_map);
        assert!(hit.snapshot.derived.lactate_mmol_l < hit.sepsis.unwrap().peak_lactate);
        // Clipping a warm prefix must never leak a future observation.
        let (short, _) = solve(0, TICK / 7, drive, None);
        short.sepsis.unwrap().check(TICK / 7).unwrap();
        assert_eq!(short.sepsis.unwrap().min_map, short.snapshot.derived.map_mmhg);
        let mut bad = saved;
        bad.sepsis_edge.as_mut().unwrap().map_us = cut + 1;
        assert!(advance(subject, cut, TICK, FluxExecutionOrder::Canonical, drive, Some(&bad)).is_err());
    }
}

#[test]
fn salt_vessel_handoff_survives_withdrawal_and_fractional_resume() {
    // Exercise removal at the driver boundary. The public trauma API
    // intentionally retains an immutable course on omitted input.
    use crate::trauma_biomech::exchange::Course;
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let v = ConservationBusState::reference(subject).snapshot(0).unwrap().derived;
        let normal = Drive {
            pump: Pump {
                dependent_fraction: None, map: v.map_mmhg, cvp: v.cvp_mmhg,
                la: v.la_pcwp_mmhg, co: v.co_l_min, pa: v.pa_mean_mmhg,
                hr: v.hr_bpm, conductance: 1.,
            },
            innate: None, daily_fast: false, haemorrhage: None, duct_only: false,
            acid_only: false, track_sepsis: false, suppress_dilution: false,
            finite_energy: None, maintenance_intake: Some(MaintenanceIntake::NoWaterOrSalts),
            hepatic: None, pulmonary: None, renal: Default::default(), metformin: None,
            metabolism: Default::default(), ventilation: false, cycling_reserve: None,
            work_respiration: false, treatment_start_us: 0, tgf_start_us: None,
            capacity: 1., age_origin: None, injury: None,
        };
        let run = |cp: Option<&Saved>, us, salt, d| {
            let fluid = FluidInput {
                cfg: FluidClosureOptions { diet_na_mmol_day: salt, diet_k_mmol_day: 75.,
                    ..Default::default() },
                area: 1., skin: None, routine_origin: None, asleep: &|_| false,
            };
            let at = cp.map_or(0, |p| p.current.elapsed_us);
            advance_with_binding(subject, at, us, FluxExecutionOrder::Canonical, d, cp,
                None, false, None, None, None, None, None, None, None, None,
                &mut IntervalKey::default(), true, Some(fluid), None, &[], true, &[],
                &|_, _| Ok(()), None, &mut OxygenSamples::default()).unwrap().1
        };
        let vessel = |p: &Saved| p.fluid_closure.as_ref().unwrap().current.vessel;
        let log = |p: &Saved| p.current.stocks.svr_log;
        let low = run(None, 7 * 24 * HOUR_US, 30., normal);
        let load = run(Some(&low), 48 * HOUR_US, 250., normal);
        let sham = run(Some(&low), 48 * HOUR_US, 30., normal);
        assert!(log(&load) < -0.05);
        assert_eq!(log(&sham), 0.);
        let at = load.current.elapsed_us;
        let rx = serde_json::from_str(r#"{"whole_blood_loss_ml":1500,"bleed_duration_min":30}"#).unwrap();
        let course = Course::bind(Some(rx), None, at, at + HOUR_US).unwrap().unwrap();
        let bleed = Drive {
            haemorrhage: Some(Withdrawal { course, frozen: false, beta_block: 0. }),
            ..normal
        };
        for cp in [&load, &sham] {
            let read = run(Some(cp), 0, 30., bleed);
            assert_eq!(vessel(&read), vessel(cp));
            assert_eq!(log(&read), log(cp));
            let direct = run(Some(cp), HOUR_US, 30., bleed);
            let cut = 137_125_000;
            let first = run(Some(cp), cut, 30., bleed);
            // Same left edge as the non-bleeding arm. A prescription
            // alone may not erase the existing dilation.
            let control = run(Some(cp), cut, 30., normal);
            assert_eq!(vessel(&first).applied_log, vessel(&control).applied_log);
            assert_eq!(log(&first), log(&control));
            let wire: Saved = serde_json::from_slice(&serde_json::to_vec(&first).unwrap()).unwrap();
            let zero = run(Some(&wire), 0, 30., bleed);
            assert_eq!(zero.current, first.current);
            let split = run(Some(&zero), HOUR_US - cut, 30., bleed);
            assert_eq!(direct.current, split.current);
            assert_eq!(vessel(&direct), vessel(&split));
            for p in [&first, &direct] {
                assert!((log(p) - vessel(p).applied_log).abs() < 1e-15);
                assert!(log(p) <= 1e-15);
            }
            // Removing the driver must cause exactly zero extra change
            // relative to keeping the completed course on record.
            let retained = run(Some(&direct), TICK, 30., bleed);
            let post = run(Some(&direct), TICK, 30., normal);
            assert_eq!(vessel(&post), vessel(&retained));
            assert_eq!(log(&post), log(&retained));
            let resumed = run(Some(&split), TICK, 30., normal);
            assert_eq!(post.current, resumed.current);
            assert_eq!(vessel(&post), vessel(&direct).advance(subject, &direct.current.stocks, TICK));
            assert!((log(&post) - vessel(&post).applied_log).abs() < 1e-15);
            assert!(log(&post) <= 1e-15, "stale reversal {}", log(&post));
            println!("HANDOFF {subject:?} before={} first={} bleed={} post={}",
                log(cp), log(&first), log(&direct), log(&post));
        }
        let mut injury = normal;
        injury.renal.injury_severity = 0.5;
        for (salt, drive) in [(0., normal), (250., Drive { capacity: 0.4, ..normal }), (250., injury)] {
            let off = run(Some(&load), TICK, salt, drive);
            assert_eq!(vessel(&off), vessel(&load).release());
            assert!(log(&off).abs() < 1e-15);
        }
        // Pulmonary and hepatic increments must survive the release, even
        // when both start on the same tick. No repeated reversal on tick two.
        let t = at as f64 / HOUR_US as f64;
        let mut lung = lung::LungCirculationDrive { sepsis: 0.5, ..Default::default() };
        lung.tone_anchor.time_h = t;
        let liver = liver::LiverCoagBrainDrive {
            fibrosis_frac: 0.5, cirrhosis_at_h: t, ..Default::default()
        };
        let both = Drive { pulmonary: Some(lung), hepatic: Some(liver), ..normal };
        let one = run(Some(&load), TICK, 250., both);
        let two = run(Some(&one), TICK, 250., both);
        for cp in [&one, &two] {
            let h = cp.current.elapsed_us as f64 / HOUR_US as f64;
            let expected = lung.tone_at(h).svr_log + liver.splanchnic_svr_log(h);
            assert!(expected < 0.);
            assert_eq!(vessel(cp).applied_log, 0.);
            assert!((log(cp) - expected).abs() < 1e-12, "{} vs {expected}", log(cp));
        }
    }
}

#[test]
fn severe_plasma_loss_keeps_coupled_replay_on_grid() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let mut initial = ConservationBusState::reference(subject);
        let v = initial.snapshot(0).unwrap().derived;
        let drive = Drive {
            innate: None,
            haemorrhage: None,
            duct_only: false,
            pulmonary: None,
            hepatic: None,
            track_sepsis: false,
            suppress_dilution: false,
            finite_energy: None,
            maintenance_intake: None,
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
            renal: Default::default(),
            metabolism: metab::MetabolicDrive {
                insulin_deficiency: 0.9,
                ..Default::default()
            },
            metformin: None,
            acid_only: false,
            ventilation: true,
            daily_fast: false,
            cycling_reserve: None,
            work_respiration: false,
            treatment_start_us: 0, tgf_start_us: None,
            capacity: 1.,
            age_origin: None,
            injury: None,
        };
        // Move 35% of the reference plasma water into the interstitium.
        let loss = 0.35 * initial.stocks.plasma_volume_l;
        initial.stocks.plasma_volume_l -= loss;
        initial.stocks.interstitial_volume_l += loss;
        let cp = Saved {
            filtration: Filtration::default(),
            fluid_closure: None,
            circadian_endocrine: None,
            linear_meal_controller: false,
            episodes: EpisodeOrigins::default(),
            marrow: None,
            iron_samples: Vec::new(),
            sepsis_anchor: None,
            sepsis_edge: None,
            basal_immune: None,
            epithelium: None,
            haemorrhage: None,
            renal_entry: None,
            timed_debt_preview: false,
            work_respiration: false,
            work_cell: None,
            anchor_tag: 0.,
            current: initial,
            anchor: initial,
            protocol: serde_json::to_string(&drive).unwrap(),
            origin_us: 0,
            tone: None,
            acid_only: false,
            duct_only: false,
            factor_floor: None,
            anchor_urine: "0".into(),
            urine_course: None,
        };
        let (direct, full) = advance(
            subject,
            0,
            HOUR_US,
            FluxExecutionOrder::Canonical,
            drive,
            Some(&cp),
        )
        .unwrap();
        let cut = HOUR_US / 7;
        let (_, part) = advance(
            subject,
            0,
            cut,
            FluxExecutionOrder::Reversed,
            drive,
            Some(&cp),
        )
        .unwrap();
        let (_, split) = advance(
            subject,
            cut,
            HOUR_US - cut,
            FluxExecutionOrder::Shuffled(77),
            drive,
            Some(&part),
        )
        .unwrap();
        assert_eq!(full.current, split.current);
        assert!(direct.audit.iterations <= 4 && direct.audit.max_volume_balance_residual < TOL);
        assert!(direct.snapshot.stocks.plasma_volume_l > initial.stocks.plasma_volume_l);
        println!(
            "HYPO {subject:?} subdivisions {} residual {:e}",
            direct.subdivisions, direct.audit.max_volume_balance_residual
        );
    }
}

#[test]
fn chronic_sweep() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        for choice in 0..6 {
            let mut state = ConservationBusState::reference(subject);
            let mut old = state;
            let v = state.snapshot(0).unwrap().derived;
            let mut drive = Drive {
                innate: None,
                haemorrhage: None,
                duct_only: false,
                pulmonary: None,
                hepatic: None,
                track_sepsis: false,
                suppress_dilution: false,
                finite_energy: None,
                maintenance_intake: None,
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
                renal: Default::default(),
                metabolism: Default::default(),
                metformin: None,
                acid_only: false,
                ventilation: false,
                daily_fast: false,
                cycling_reserve: None,
                work_respiration: false,
                treatment_start_us: 0, tgf_start_us: None,
                capacity: 1.,
                age_origin: None,
                injury: None,
            };
            match choice {
                0 => drive.renal.lisinopril = 0.71,
                1 => {
                    drive.renal.lisinopril = 0.71;
                    drive.capacity = 0.6;
                }
                2 => drive.renal.empagliflozin = 0.9,
                3 => drive.renal.furosemide = 0.9,
                4 => drive.renal.spironolactone = 0.9,
                _ => drive.renal.diclofenac = 0.9,
            }
            let mut n = 0;
            let mut ml = 0.;
            let mut m0 = 0.;
            let mut sub = 0;
            let end = 365 * 288 * TICK;
            let mut max_span = 0;
            let mut leading = 0;
            let order = FluxExecutionOrder::Canonical;
            while state.elapsed_us < end {
                let left = end - state.elapsed_us;
                let start = state.elapsed_us;
                let (_, u, _, _) = segment(&mut state, &drive, None, order, left, &mut sub, None).unwrap();
                ml += u;
                if max_span <= TICK && state.elapsed_us - start == TICK {
                    leading += 1;
                }
                max_span = max_span.max(state.elapsed_us - start);
                n += 1;
            }
            while old.elapsed_us < end {
                m0 += adaptive(&mut old, &drive, None, order, TICK, &mut sub, None)
                    .unwrap()
                    .1;
            }
            assert!(max_span <= MAX_BLOCK);
            assert!(relative_change(&state.stocks, &old.stocks) < 1e-4);
            assert!((ml / m0 - 1.).abs() < 1e-4);
            eprintln!(
                "sweep {:?} {choice}: {n} {sub} leading={leading} max_span={max_span} relative={:e} urine={:e}",
                subject,
                relative_change(&state.stocks, &old.stocks),
                ml / m0 - 1.
            );
        }
    }
}

#[test]
fn transient_matches_resolved_chronic_ticks_and_excludes_acute_drives() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let initial = ConservationBusState::reference(subject);
        let v = initial.snapshot(0).unwrap().derived;
        let base = Drive {
            innate: None,
            haemorrhage: None,
            duct_only: false,
            pulmonary: None,
            hepatic: None,
            track_sepsis: false,
            suppress_dilution: false,
            finite_energy: None,
            maintenance_intake: None,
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
            renal: Default::default(),
            metabolism: Default::default(),
            metformin: None,
            acid_only: false,
            ventilation: false,
            daily_fast: false,
            cycling_reserve: None,
            work_respiration: false,
            treatment_start_us: 0, tgf_start_us: None,
            capacity: 1.,
            age_origin: None,
            injury: None,
        };
        for acute in [
            Drive {
                metabolism: metab::MetabolicDrive {
                    fasting: true,
                    ..Default::default()
                },
                ..base
            },
            Drive {
                metabolism: metab::MetabolicDrive {
                    insulin_infusion_pmol_h: 1.,
                    ..Default::default()
                },
                ..base
            },
            Drive {
                pulmonary: Some(Default::default()),
                ..base
            },
            Drive {
                hepatic: Some(Default::default()),
                ..base
            },
            Drive {
                renal: renal::CardiorenalDrive {
                    injury_severity: 0.5,
                    ..Default::default()
                },
                ..base
            },
        ] {
            assert!(!acute.stationary_protocol());
        }
        let order = FluxExecutionOrder::Canonical;
        for renal in [
            renal::CardiorenalDrive {
                lisinopril: 1. / 1.4,
                ..Default::default()
            },
            renal::CardiorenalDrive {
                empagliflozin: 0.9,
                ..Default::default()
            },
            renal::CardiorenalDrive {
                furosemide: 0.9,
                ..Default::default()
            },
            renal::CardiorenalDrive {
                spironolactone: 0.75,
                ..Default::default()
            },
            renal::CardiorenalDrive {
                diclofenac: 1. / 1.4,
                ..Default::default()
            },
        ] {
            let drive = Drive { renal, ..base };
            let mut reference = initial;
            let mut urine = 0.;
            for day in [8, 30, 90, 180, 365, 730] {
                let until = day * 24 * HOUR_US;
                while reference.elapsed_us < until {
                    urine += one(&mut reference, &drive, None, order, TICK).unwrap().1;
                }
                let mut trial = initial;
                let (ml, audit, _, _) = transient::run(&mut trial, &drive, until, order).unwrap();
                assert_eq!(trial.elapsed_us, until);
                assert!(
                    audit.max_volume_balance_residual < TOL
                        && audit.max_mass_balance_residual < TOL
                        && audit.max_ion_balance_residual < TOL
                );
                let err = relative_change(&reference.stocks, &trial.stocks);
                assert!(
                    err < 1e-4 && (ml / urine - 1.).abs() < 1e-4,
                    "{subject:?} {renal:?} {day} d: {err} urine {}",
                    ml / urine - 1.
                );
            }
        }
    }
}

#[cfg(test)]
mod renal_adaptation_tests {
    use super::{renal::CardiorenalDrive, EpisodeOrigins};

    fn sites(mask: u8) -> CardiorenalDrive {
        let dose = |i: u8| if mask & (1u8 << i) != 0 { 0.8 } else { 0. };
        CardiorenalDrive {
            lisinopril: dose(0),
            empagliflozin: dose(1),
            furosemide: dose(2),
            diclofenac: dose(3),
            spironolactone: dose(4),
            amiloride: dose(5),
            ..Default::default()
        }
    }

    #[test]
    fn independent_feedback_across_all_target_transitions() {
        let day = 86_400_000_000;
        let start = 3 * day;
        let edge = 93 * day;
        for before in 0..64 {
            for after in 0..64 {
                let mut e = EpisodeOrigins::default();
                e.renal_edge(start, &sites(before), [start; 6]).unwrap();
                e.renal_edge(edge, &sites(after), [edge; 6]).unwrap();
                if after == 0 {
                    assert!(e.empty());
                    continue;
                }
                let (mask, ace) = e.renal_treatment.unwrap();
                let tgf = e.renal_tgf_since.unwrap_or(ace);
                for (i, &on) in mask.iter().enumerate() {
                    assert_eq!(on, after & (1 << i) != 0);
                }
                if mask[0] {
                    assert_eq!(ace, if before & 1 != 0 { start } else { edge });
                }
                if mask[1] {
                    assert_eq!(tgf, if before & 2 != 0 { start } else { edge });
                }
                let mut adjusted = sites(after);
                adjusted.lisinopril *= 0.5;
                adjusted.empagliflozin *= 0.5;
                let later = edge + day;
                e.renal_edge(later, &adjusted, [later; 6]).unwrap();
                assert_eq!(e.renal_treatment, Some((mask, ace)));
                assert_eq!(e.renal_tgf_since.unwrap_or(ace), tgf);
            }
        }
    }

    #[test]
    fn independent_feedback_rejects_corrupt_and_handles_restart() {
        let mut e = EpisodeOrigins::default();
        e.renal_edge(1, &sites(2), [1; 6]).unwrap();
        e.renal_edge(3, &sites(3), [3; 6]).unwrap();
        assert_eq!(e.renal_tgf_since, Some(1));
        e.renal_edge(4, &sites(2), [4; 6]).unwrap();
        assert_eq!(e.renal_treatment.unwrap().1, 1);
        e.renal_edge(5, &sites(3), [5; 6]).unwrap();
        assert_eq!(e.renal_treatment.unwrap().1, 5);
        assert_eq!(e.renal_tgf_since, Some(1));
        e.renal_edge(6, &sites(1), [6; 6]).unwrap();
        assert_eq!(e.renal_treatment.unwrap().1, 5);
        e.renal_edge(7, &sites(3), [7; 6]).unwrap();
        assert_eq!(e.renal_tgf_since, Some(7));
        for invalid in [Some(9), Some(5)] {
            e.renal_tgf_since = invalid;
            assert!(e.renal_edge(8, &sites(3), [8; 6]).is_err());
        }
        e.renal_treatment = None;
        assert!(e.renal_edge(8, &sites(3), [8; 6]).is_err());
        e.renal_tgf_since = None;
        e.renal_treatment = Some(([false; 6], 0));
        assert!(e.renal_edge(8, &sites(3), [8; 6]).is_err());
        e.renal_treatment = Some(([true; 6], 9));
        assert!(e.renal_edge(8, &sites(3), [8; 6]).is_err());
    }
}

#[cfg(test)]
mod renal_seed_migration {
    use super::*;

    // Recreate the former ordering in memory: solve one unit, then
    // multiply all extensive flows without rechecking whole-body supply.
    fn legacy_tick(s: &mut ConservationBusState, d: Drive, us: u64) -> f64 {
        let unit = Drive { capacity: 1., ..d };
        let (mut start, mut law) = unit.project(s.snapshot(us).unwrap()).unwrap();
        law.scale_capacity(d.capacity);
        start.derived.renal_blood_flow_l_min = law.renal_blood_flow_l_min;
        start.derived.gfr_ml_min = law.gfr_ml_min;
        start.derived.urine_flow_ml_min = law.urine_flow_ml_min;
        start.pk = renal::project_pk_coupling(&start);
        if s.elapsed_us == 0 {
            let v = start.derived;
            assert!(v.renal_blood_flow_l_min + v.hepatic_blood_flow_l_min > v.co_l_min);
        }
        let m = metab::Module::new(d.metabolism);
        let k = renal::Module::new(d.renal).unwrap();
        let engine = ConservationStepEngine::new(&[&m, &k]).unwrap();
        let parcel = k.with_law(&start, law, Some(start.time_h)).unwrap();
        let mut proposals = m.propose(&start).unwrap();
        proposals.extend(parcel.proposals);
        match engine.commit(s, us, start, &mut proposals, Some(&d)) {
            Ok(_) => parcel.urine_ml_min * us as f64 / 6e7,
            Err(e) if us > 1 && e.contains("subdivide") => {
                legacy_tick(s, d, us / 2) + legacy_tick(s, d, us - us / 2)
            }
            Err(e) => panic!("{e}"),
        }
    }

    #[test]
    fn stationary_replay_migrates_only_the_unsafe_origin() {
        const SECOND: u64 = 1_000_000;
        let order = FluxExecutionOrder::Canonical;
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let seed = ConservationBusState::reference(subject);
            let v = seed.snapshot(0).unwrap().derived;
            // Deliberately discordant 0.75-size pump and 3 m² indexed GFR.
            // Diclofenac recruits afferent tone after the reference instant.
            let d = Drive {
                pump: Pump {
                    dependent_fraction: None,
                    map: v.map_mmhg,
                    cvp: v.cvp_mmhg,
                    la: v.la_pcwp_mmhg,
                    co: 0.75 * v.co_l_min,
                    pa: v.pa_mean_mmhg,
                    hr: v.hr_bpm,
                    conductance: 1.,
                },
                renal: renal::CardiorenalDrive { diclofenac: 1., ..Default::default() },
                capacity: 200. * 3. / 1.73 / 105.,
                innate: None,
                haemorrhage: None,
                pulmonary: None,
                hepatic: None,
                injury: None,
                metformin: None,
                metabolism: Default::default(),
                track_sepsis: false,
                suppress_dilution: false,
                finite_energy: None,
                maintenance_intake: None,
                acid_only: false,
                duct_only: false,
                ventilation: false,
                daily_fast: false,
                cycling_reserve: None,
                work_respiration: false,
                age_origin: None,
                treatment_start_us: 0,
                tgf_start_us: None,
            };
            let run = |drive, t, dt, cp: Option<&Saved>| advance(subject, t, dt, order, drive, cp).unwrap();
            assert!(d.stationary_protocol());
            assert!(d.project_budget(seed.snapshot(0).unwrap()).unwrap().2);
            let (_, mut old) = run(d, 0, 0, None);
            let mut ml = 0.;
            while old.current.elapsed_us < WEEK {
                ml += legacy_tick(&mut old.current, d, TICK);
            }
            old.anchor = old.current;
            old.anchor_urine = ml.to_string();
            old.urine_course = Some((0, "0".into(), ml.to_string()));
            old.protocol = serde_json::to_string(&d).unwrap();
            assert_eq!(old.origin_us, 0);
            assert!(!d.project_budget(old.anchor.snapshot(0).unwrap()).unwrap().2);

            // A real one-second transfer from the saved edge is the oracle.
            let mut edge = old.current;
            let (audit, urine, _) = one(&mut edge, &d, None, order, SECOND).unwrap();
            let (out, migrated) = run(d, WEEK, SECOND, Some(&old));
            assert_eq!(migrated.origin_us, WEEK);
            assert_eq!(migrated.current, edge);
            assert_eq!(out.audit.boundary, audit.boundary);
            assert_eq!(out.snapshot, d.project(edge.snapshot(0).unwrap()).unwrap().0);
            assert!(out.urine_ml > 0.);
            assert_eq!(out.urine_ml, urine);
            assert_eq!(migrated.urine_course.unwrap().2, (ml + urine).to_string());
            let (read, zero) = run(d, WEEK, 0, Some(&old));
            assert_eq!(read.urine_ml, 0.);
            assert_eq!(zero.current, old.current);
            assert_eq!(run(d, WEEK, SECOND, Some(&zero)).1.current, edge);

            // Current tagged histories and feasible untagged histories both
            // retain the original grid across the strict end > WEEK switch.
            for capacity in [d.capacity, 1., 200. / 105.] {
                let drive = Drive { capacity, ..d };
                let (_, cp) = run(drive, 0, WEEK, None);
                let (_, split) = run(drive, WEEK, SECOND, Some(&cp));
                let (_, direct) = run(drive, 0, WEEK + SECOND, None);
                assert_eq!(cp.protocol == serde_json::to_string(&drive).unwrap(), capacity != d.capacity);
                assert_eq!(split.origin_us, 0);
                assert_eq!(split.current, direct.current);
                assert_eq!(split.urine_course, direct.urine_course);
            }
        }
    }
}

#[test]
fn structural_iron_covers_the_opening_partial_cell() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let v = ConservationBusState::reference(subject).snapshot(0).unwrap().derived;
        for start in [WEEK - IRON, WEEK - IRON + 3 * TICK, WEEK + 3 * TICK,
            WEEK - 1_033_000_000, WEEK + 167_000_000] {
            let end = start.max(WEEK) + 1_000_000;
            let drive = Drive {
                pump: Pump {
                    dependent_fraction: None,
                    map: v.map_mmhg, cvp: v.cvp_mmhg, la: v.la_pcwp_mmhg,
                    co: v.co_l_min, pa: v.pa_mean_mmhg, hr: v.hr_bpm, conductance: 1.,
                },
                renal: renal::CardiorenalDrive { diclofenac: 1., ..Default::default() },
                innate: None,
                haemorrhage: None, pulmonary: None, hepatic: None, injury: None,
                metabolism: Default::default(), metformin: None, track_sepsis: false,
                suppress_dilution: false,
                finite_energy: None,
                maintenance_intake: None,
                ventilation: false, acid_only: false, duct_only: false,
                daily_fast: false,
                cycling_reserve: None,
                work_respiration: false,
                treatment_start_us: start, tgf_start_us: None, capacity: 1., age_origin: None,
            };
            // Exercise a cold run and the identical request after prefix caching.
            for _ in 0..2 {
                let (_, saved) = advance_observed(
                    subject, start, end - start, FluxExecutionOrder::Canonical,
                    drive, None, None, true, None,
                ).unwrap();
                let seed = saved.renal_entry.unwrap();
                let opening = drive.project(seed.snapshot(0).unwrap()).unwrap().0.derived.gfr_ml_min;
                assert_eq!(saved.iron_samples[0], (start, (start / IRON + 1) * IRON, opening));
                if start % TICK != 0 {
                    let resume = |cp: &Saved, dt| advance_observed(
                        subject, end, dt, FluxExecutionOrder::Canonical,
                        drive, Some(cp), None, true, None,
                    );
                    let (read, unchanged) = resume(&saved, 0).unwrap();
                    assert_eq!(read.urine_ml, 0.);
                    assert_eq!(unchanged.current, saved.current);
                    let (_, split) = resume(&unchanged, TICK).unwrap();
                    let (_, direct) = advance_observed(
                        subject, start, end + TICK - start, FluxExecutionOrder::Canonical,
                        drive, None, None, true, None,
                    ).unwrap();
                    assert_eq!(split.current, direct.current);
                    assert_eq!(split.urine_course, direct.urine_course);
                    let mut bad = saved.clone();
                    bad.anchor.elapsed_us -= 1;
                    assert!(matches!(resume(&bad, 0), Err(e) if e.contains("invalid coupled clock")));
                    if start < WEEK {
                        let mut missing = saved.clone();
                        missing.renal_entry = None;
                        assert!(matches!(resume(&missing, 0), Err(e) if e.contains("invalid coupled clock")));
                    }
                }
                let mut next = start;
                for (at, until, gfr) in saved.iron_samples {
                    assert_eq!(at, next);
                    assert!(until > at && until % IRON == 0 && gfr.is_finite() && gfr >= 0.);
                    next = until;
                }
                assert_eq!(next, end.div_ceil(IRON) * IRON);
            }
        }
    }
}

#[cfg(test)]
mod fluid123 {
    use crate::{living_body::step_json, research::ResearchEngine};
    use serde_json::{json, Value};

    const SUBJECTS: [&str; 2] = ["female_ref", "male_ref"];
    fn engine() -> ResearchEngine {
        ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap()
    }
    fn request(subject: &str, mode: &str, hot: bool) -> Value {
        let mut q = json!({"subject":subject,"emit_checkpoint":true,"report_renal_interval":true,
            "conservation_bus":{"fluid_closure":{"enabled":true,"water_access":mode}}});
        let f = &mut q["conservation_bus"]["fluid_closure"];
        if mode == "free_access" && !hot {
            f["diet_na_mmol_day"] = json!(120.);
            f["diet_k_mmol_day"] = json!(75.);
        }
        if hot {
            f["ambient_rh_01"] = json!(0.80);
            q["systemic_homeostasis_t2"] = json!({"heat_loss":{"enabled":true,
                "evaporative_capacity_ml_min":8.,
                "history":[{"start_min":0,"duration_min":90,"mechanical_power_w":150,"air_temp_c":38}]}});
        }
        q
    }
    fn run(e: &ResearchEngine, body: &Value, seconds: f64, prev: &Value) -> Result<Value, String> {
        let mut q = body.clone();
        q["elapsed_seconds"] = json!(seconds);
        q["checkpoint"] = prev["life_checkpoint"].clone();
        step_json(e, &q.to_string())
    }
    fn n(v: &Value, k: &str) -> f64 {
        v[k].as_f64().unwrap_or_else(|| panic!("missing {k}"))
    }
    fn log(label: &str, seconds: f64, x: &Value) {
        let b = &x["conservation_bus"];
        let s = &b["snapshot"]["stocks"];
        let v = &b["snapshot"]["derived"];
        let r = &b["renal"];
        let f = &b["fluid_closure"];
        let h = &x["systemic_homeostasis_t2"]["heat_loss"];
        let row = json!({"case":label,"s":seconds,"body":x["subject"],"fluid":f,"pv":s["plasma_volume_l"],
            "na":v["serum_na_mmol_l"],"osm":v["plasma_osmolality_mosm_kg"],"hct":v["hematocrit_frac"],
            "urine":b["urine_ml"],"flow":r["urine_flow_ml_min"],"receipt":x["renal_interval"],
            "secreted":h["secreted_sweat_ml"],"temp":h["core_temp_c"],"boundary":b["audit"]["boundary"]});
        println!("FLUID123 {row}");
        assert!(n(f,"water_closure_residual_l").abs() < 1e-12);
        for key in ["max_volume_balance_residual","max_mass_balance_residual","max_ion_balance_residual"] {
            assert!(n(&b["audit"], key) < 1e-12);
        }
        assert_eq!(n(&x["renal_interval"],"maintenance_water_ml"), 0.);
    }

    #[test]
    fn responses() {
        let e = engine();
        for subject in SUBJECTS {
            let mut hot_restricted=None;
            for access in ["restricted","free_access"] {
                let q = request(subject, access, false);
                let (mut na,mut hct)=(140.,0.);
                for t in [86400.,172800.,259200.] {
                    let x = run(&e, &q, t, &Value::Null).unwrap();
                    log(access,t,&x);
                    let b=&x["conservation_bus"];
                    let v=&b["snapshot"]["derived"];
                    let f=&b["fluid_closure"];
                    let current=n(v,"serum_na_mmol_l");
                    let fraction=n(v,"hematocrit_frac");
                    if access=="restricted" {
                        assert!(current>na && fraction>hct);
                        assert_eq!(f["thirst_bout_count"],0);
                        (na,hct)=(current,fraction);
                    } else {
                        assert!((139.5..=142.5).contains(&current));
                        assert!((289.0..=295.).contains(&n(v,"plasma_osmolality_mosm_kg")));
                        assert!(n(f,"thirst_bout_count")>=4.*t/86400.);
                    }
                }
                let q = request(subject,access,true);
                let x = run(&e,&q,5400.,&Value::Null).unwrap();
                log(&format!("hot_{access}"),5400.,&x);
                let b=&x["conservation_bus"];
                let f=&b["fluid_closure"];
                let water=n(f,"cum_sweat_water_ml");
                let pv=n(&b["snapshot"]["stocks"],"plasma_volume_l");
                let osm=n(&b["snapshot"]["derived"],"plasma_osmolality_mosm_kg");
                assert!((35.0..=50.).contains(&(1000.*n(f,"cum_sweat_na_mmol")/water)));
                if let Some((dry,base,loss))=hot_restricted {
                    assert!(pv>dry && osm<base && water==loss && n(f,"thirst_bout_count")>0.);
                } else {
                    hot_restricted=Some((pv,osm,water));
                }
            }
        }
    }

    #[test]
    fn environment() {
        let e = engine();
        for subject in SUBJECTS {
            let mut values=Vec::new();
            for (id,rh) in [("dry",0.1),("neutral",0.45),("humid",0.9),("fever",0.45)] {
                let mut q = request(subject,"restricted",false);
                q["conservation_bus"]["fluid_closure"]["ambient_rh_01"] = json!(rh);
                if id == "fever" {
                    q["systemic_homeostasis_t2"] = json!({"heat_loss":{"enabled":true,"fever_setpoint_offset_c":2.}});
                }
                let x=run(&e,&q,86400.,&Value::Null).unwrap();
                log(id,86400.,&x);
                let b=&x["conservation_bus"];
                values.push([n(&b["fluid_closure"],"cum_insensible_ml"),
                    n(&b["snapshot"]["derived"],"serum_na_mmol_l")]);
            }
            for i in 0..2 {
                assert!(values[0][i]>values[1][i] && values[1][i]>values[2][i] && values[3][i]>values[1][i]);
            }
            assert!(values[0][0]>1.15*values[2][0]);
            let mut q = request(subject,"free_access",false);
            q["daily_life"] = json!({"enabled":true,"start_hour":0,"schedule":[
                {"minute":0,"state":"sleep"},{"minute":480,"state":"sitting"}]});
            for t in [28800.,29100.] {
                log("sleep",t,&run(&e,&q,t,&Value::Null).unwrap());
            }
        }
    }

    #[test]
    fn replay() {
        let e=engine();
        for subject in SUBJECTS {
            for (access,hot) in [("restricted",false),("free_access",false),("free_access",true),("restricted",true)] {
                let q=request(subject,access,hot);
                let end = if hot {5400.} else {259200.};
                let whole=run(&e,&q,end,&Value::Null).unwrap();
                let mut prev=Value::Null;
                let mut last=0.;
                for t in [427.5,if hot {3171.25} else {13721.25},end] {
                    let part=run(&e,&q,t-last,&prev).unwrap();
                    log(&format!("split_{access}_{hot}"),t,&part);
                    if hot {
                        let h=&part["systemic_homeostasis_t2"]["heat_loss"];
                        let f=&part["conservation_bus"]["fluid_closure"];
                        assert!((n(h,"secreted_sweat_ml")-n(f,"cum_sweat_water_ml")).abs()<0.000051);
                        for (local,shared) in [("sweat_na_lost_mmol","cum_sweat_na_mmol"),
                            ("sweat_k_lost_mmol","cum_sweat_k_mmol"),("sweat_cl_lost_mmol","cum_sweat_cl_mmol")] {
                            assert!((n(h,local)-n(f,shared)).abs()<0.00000051);
                        }
                    }
                    let zero=run(&e,&q,0.,&part).unwrap();
                    assert_eq!(zero["life_checkpoint"]["stage1"]["fluid_closure"],
                        part["life_checkpoint"]["stage1"]["fluid_closure"]);
                    assert_eq!(zero["conservation_bus"]["urine_ml"],0.);
                    assert_eq!(zero["conservation_bus"]["fluid_closure"]["stomach_water_ml"],
                        part["conservation_bus"]["fluid_closure"]["stomach_water_ml"]);
                    prev=zero;
                    last=t;
                }
                for k in ["snapshot","renal"] {
                    assert!(whole["conservation_bus"][k]==prev["conservation_bus"][k],"{subject} {access} {hot} {k}");
                }
                assert!(whole["life_checkpoint"]["stage1"]["fluid_closure"]==prev["life_checkpoint"]["stage1"]["fluid_closure"],
                    "{subject} {access} {hot} fluid checkpoint");
            }
        }
    }

    #[test]
    fn authority_and_checkpoint() {
        let e=engine();
        for subject in SUBJECTS {
            let plain=request(subject,"restricted",false);
            let initial=run(&e,&plain,0.,&Value::Null).unwrap();
            let start=&initial["conservation_bus"]["fluid_closure"];
            for key in ["thirst_intensity","cum_insensible_ml","cum_sweat_water_ml","stomach_water_ml"] {
                assert_eq!(n(start,key),0.);
            }
            let mut drink=plain.clone();
            drink["systemic_homeostasis_t2"]=json!({"heat_loss":{"enabled":true,
                "history":[{"start_min":0,"duration_min":5,"drink_ml":200}]}});
            assert!(run(&e,&drink,3600.,&Value::Null).unwrap_err().contains("restricted"));
            drink["conservation_bus"]["fluid_closure"]["water_access"]=json!("scheduled_only");
            let agreed=run(&e,&drink,3600.,&Value::Null).unwrap();
            log("scheduled",3600.,&agreed);
            assert_eq!(agreed["conservation_bus"]["fluid_closure"]["thirst_bout_count"],0);
            for (key,val) in [("ambient_rh_01",1.5),("diet_na_mmol_day",-1.),("diet_k_mmol_day",301.)] {
                let mut q=plain.clone();
                q["conservation_bus"]["fluid_closure"][key]=json!(val);
                assert!(run(&e,&q,300.,&Value::Null).unwrap_err().contains("fluid_closure"));
            }
            for m in ["adaptive","no_water"] {
                let mut q=plain.clone();
                q["conservation_bus"]["maintenance_intake"]=json!(m);
                assert!(run(&e,&q,300.,&Value::Null).unwrap_err().contains("adaptive"));
            }
            let free=request(subject,"free_access",true);
            let mid=run(&e,&free,3171.25,&Value::Null).unwrap();
            let f=&mid["conservation_bus"]["fluid_closure"];
            let implicit=json!({"subject":subject,"emit_checkpoint":true,"report_renal_interval":true});
            let inherited=run(&e,&implicit,2228.75,&mid).unwrap();
            let whole=run(&e,&free,5400.,&Value::Null).unwrap();
            assert_eq!(inherited["conservation_bus"]["snapshot"],whole["conservation_bus"]["snapshot"]);
            let mut missing=mid.clone();
            missing["life_checkpoint"]["stage1"].as_object_mut().unwrap().remove("fluid_closure");
            assert!(run(&e,&free,0.,&missing).unwrap_err().contains("fluid_closure"));
            assert!(n(f,"stomach_water_ml")>0. && n(f,"refractory_us")>0.);
            for (key,v) in [("last_decision_us",json!(5)),("stomach_water_ml",json!("0"))] {
                let mut bad=mid.clone();
                bad["life_checkpoint"]["stage1"]["fluid_closure"]["current"][key]=v;
                let err=run(&e,&free,0.,&bad).unwrap_err();
                assert!(err.contains("fluid_closure"),"{err}");
            }
        }
    }

    #[test]
    fn sleep_and_fractional_absorption() {
        let e=engine();
        for subject in SUBJECTS {
            let mut q=request(subject,"free_access",false);
            q["daily_life"]=json!({"enabled":true,"start_hour":0,"schedule":[
                {"minute":0,"state":"sleep"},{"minute":480,"state":"sitting"}]});
            let asleep=run(&e,&q,28800.,&Value::Null).unwrap();
            assert_eq!(asleep["conservation_bus"]["fluid_closure"]["thirst_bout_count"],0);
            let part=run(&e,&q,327.5,&asleep).unwrap();
            let f=&part["conservation_bus"]["fluid_closure"];
            assert!(n(f,"stomach_water_ml")>0. && n(f,"refractory_us")>0.);
            assert_eq!(f["thirst_bout_count"],1);
            let zero=run(&e,&q,0.,&part).unwrap();
            let resumed=run(&e,&q,86400.-29127.5,&zero).unwrap();
            let whole=run(&e,&q,86400.,&Value::Null).unwrap();
            assert_eq!(whole["conservation_bus"]["snapshot"],resumed["conservation_bus"]["snapshot"]);
            assert_eq!(whole["life_checkpoint"]["stage1"]["fluid_closure"],
                resumed["life_checkpoint"]["stage1"]["fluid_closure"]);
        }
    }

    #[test]
    fn order_and_balance() {
        let e=engine();
        for subject in SUBJECTS {
            for (access,hot) in [("restricted",false),("free_access",false),("restricted",true),("free_access",true)] {
                let mut q=request(subject,access,hot);
                let end=if hot {5400.} else {259200.};
                let base=run(&e,&q,end,&Value::Null).unwrap();
                let b=&base["conservation_bus"];
                let f=&b["fluid_closure"];
                let r=&base["renal_interval"];
                let a=&b["audit"]["boundary"];
                let stocks=&b["snapshot"]["stocks"];
                let initial=run(&e,&q,0.,&Value::Null).unwrap();
                let diff=|key:&str| n(stocks,key)-n(&initial["conservation_bus"]["snapshot"]["stocks"],key);
                // Cl includes the signed intracellular redistribution leg.
                let na=diff("sodium_ecf_mmol")-n(a,"sodium_mmol");
                let k=diff("potassium_ecf_mmol")+diff("potassium_icf_mmol")-n(a,"potassium_mmol");
                let cl=diff("chloride_ecf_mmol")-n(a,"chloride_mmol");
                println!("ION123 {subject} {access} hot={hot} na={na:e} k={k:e} cl={cl:e}");
                assert!(na.abs()<1e-12 && k.abs()<1e-12 && cl.abs()<1e-12);
                let dw=n(f,"cum_thirst_ingested_ml")-n(f,"stomach_water_ml")-n(f,"cum_insensible_ml")
                    -n(f,"cum_sweat_water_ml")-n(r,"water_ml");
                assert!((dw/1000.-n(a,"water_l")).abs()<1e-12);
                let dna=n(f,"cum_diet_na_mmol")-n(f,"cum_sweat_na_mmol")-n(r,"sodium_mmol");
                let dk=n(f,"cum_diet_k_mmol")-n(f,"cum_sweat_k_mmol")-n(r,"potassium_mmol")-n(r,"colonic_potassium_mmol");
                println!("BAL123 {subject} {access} hot={hot} water={:e} na={:e} k={:e}",
                    dw/1000.-n(a,"water_l"),dna-n(a,"sodium_mmol"),dk-n(a,"potassium_mmol"));
                assert!((dna-n(a,"sodium_mmol")).abs()<1e-12);
                assert!((dk-n(a,"potassium_mmol")).abs()<1e-12);
                assert_eq!(n(f,"cum_sweat_cl_mmol"),n(f,"cum_sweat_na_mmol")+n(f,"cum_sweat_k_mmol"));
                if hot {
                    let h=&base["systemic_homeostasis_t2"]["heat_loss"];
                    assert_eq!(h["ecf_owner"],"conservation_bus");
                    assert_eq!(h["serum_na_mmol_l"],b["snapshot"]["derived"]["serum_na_mmol_l"]);
                    assert!((n(f,"cum_sweat_water_ml")-n(h,"secreted_sweat_ml")).abs()<0.000051);
                }
                for order in [json!("reversed"),json!({"shuffled":7}),json!({"shuffled":19}),json!({"shuffled":101})] {
                    q["conservation_bus"]["order"]=order;
                    let x=run(&e,&q,end,&Value::Null).unwrap();
                    for k in ["snapshot","renal","fluid_closure","audit"] {
                        assert!(x["conservation_bus"][k]==b[k],"{subject} {hot} {access} {k}");
                    }
                }
            }
        }
    }

    #[test]
    fn sweat_and_evaporation_are_independent() {
        let e=engine();
        for subject in SUBJECTS {
            let mut q=request(subject,"restricted",false);
            q["conservation_bus"]["fluid_closure"]["insensible_loss"]=json!(false);
            q["systemic_homeostasis_t2"]=json!({"heat_loss":{"enabled":true,
                "prescribed_sweat_rate_ml_min":3.,"sweat_na_mmol_l":40.,"sweat_k_mmol_l":4.}});
            let first=run(&e,&q,1.,&Value::Null).unwrap();
            let x=run(&e,&q,600.,&Value::Null).unwrap();
            let f=&x["conservation_bus"]["fluid_closure"];
            assert_eq!(n(f,"cum_insensible_ml"),0.);
            assert_eq!(n(f,"cum_sweat_water_ml"),30.);
            assert!((n(f,"cum_sweat_na_mmol")-1.2).abs()<1e-12);
            assert!((n(f,"cum_sweat_k_mmol")-0.12).abs()<1e-12);
            q["conservation_bus"]["fluid_closure"]["sweat_coupling"]=json!(false);
            // Compare the initial donor before appreciable vascular refill.
            // Use identical renal and thermal inputs with secretion uncoupled.
            let control=run(&e,&q,1.,&Value::Null).unwrap();
            let loss=|key:&str| n(&control["conservation_bus"]["snapshot"]["stocks"],key)
                - n(&first["conservation_bus"]["snapshot"]["stocks"],key);
            let plasma=loss("plasma_volume_l");
            let isf=loss("interstitial_volume_l");
            assert!(isf > plasma.abs());
            assert!((plasma+isf-0.05/1000.).abs()<1e-12);
            let isolated=run(&e,&q,600.,&Value::Null).unwrap();
            assert_eq!(n(&isolated["conservation_bus"]["fluid_closure"],"cum_sweat_water_ml"),0.);
        }
    }

    #[test]
    fn pk_window_isovolumetric_binding_and_fasting_sodium() {
        use super::*;
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let mut state = ConservationBusState::reference(subject);
            let reference = state.snapshot(TICK).unwrap();
            assert_eq!(binding_ratio(&reference), 1.);
            state.stocks.albumin_plasma_g *= 0.9;
            assert!((binding_ratio(&state.snapshot(TICK).unwrap()) - 0.9).abs() < 1e-12);

            state.stocks = reference.stocks;
            state.stocks.sodium_ecf_mmol -= 2. * reference.stocks.ecf_l();
            let depleted = state.snapshot(TICK).unwrap();
            for capacity in [1., 0.35] {
                let mut d = crate::molecular::bioenergetics::live_tests::drive(subject);
                d.capacity = capacity;
                d.daily_fast = false;
                let (_, fed, ..) = d.project_budget(depleted).unwrap();
                d.daily_fast = true;
                let (_, fast, ..) = d.project_budget(depleted).unwrap();
                println!("PK_FAST {subject:?} capacity={capacity} fed={} fast={}",
                    fed.urine_na_mmol_min, fast.urine_na_mmol_min);
                assert!((0.0..fed.urine_na_mmol_min).contains(&fast.urine_na_mmol_min));
            }
        }
    }

    #[test]
    fn bricker_binding_window_and_legacy_filtration() {
        let e = engine();
        for subject in SUBJECTS {
            let q = json!({"subject":subject, "emit_checkpoint":true,
                "drugs":[{"id":"atorvastatin"}]});
            let first = run(&e, &q, 36000.125, &Value::Null).unwrap();
            let split = run(&e, &q, 50399.875, &first).unwrap();
            let fresh = run(&e, &q, 86400., &Value::Null).unwrap();
            assert_eq!(split["drug_pk_pd"], fresh["drug_pk_pd"]);
            let mut saved = fresh["life_checkpoint"]["stage1"].clone();
            let read = |v: &Value| serde_json::from_value::<super::Saved>(v.clone()).unwrap()
                .daily_pk(86_400_000_000).unwrap();
            let (gfr, binding) = read(&saved);
            assert!(binding.unwrap() > 0.);
            for cell in saved["filtration"].as_array_mut().unwrap() {
                assert_eq!(cell.as_array_mut().unwrap().len(), 4);
                cell.as_array_mut().unwrap().pop();
            }
            assert_eq!(read(&saved), (gfr, None));
        }
    }

    #[test]
    fn filtration123b() {
        let e=engine();
        for subject in SUBJECTS {
            let q=json!({"subject":subject,"emit_checkpoint":true,"drugs":[{"id":"aspirin"}]});
            let fresh=run(&e,&q,90523.25,&Value::Null).unwrap();
            let first=run(&e,&q,88007.125,&Value::Null).unwrap();
            let read=run(&e,&q,0.,&first).unwrap();
            let split=run(&e,&q,2516.125,&read).unwrap();
            let cells=|x:&Value| x["life_checkpoint"]["stage1"]["filtration"].clone();
            assert_eq!(cells(&first),cells(&read));
            assert!(cells(&fresh).as_array().unwrap().len()>=288);
            assert_eq!(cells(&fresh),cells(&split));
            assert_eq!(fresh["drug_pk_pd"],split["drug_pk_pd"]);
            let saved:super::Saved=serde_json::from_value(fresh["life_checkpoint"]["stage1"].clone()).unwrap();
            let avg=saved.daily_gfr(90_523_250_000).unwrap();
            let instant=n(&fresh["conservation_bus"]["snapshot"]["derived"],"gfr_ml_min");
            println!("PK123B {subject} avg={avg} endpoint={instant}");
            assert_ne!(avg,instant);
        }
    }

    #[test]
    fn partition123b() {
        let e = engine();
        for subject in SUBJECTS {
            let sample = |name: &str, x: &Value| {
                let b = &x["conservation_bus"];
                let s = &b["snapshot"]["stocks"];
                let v = &b["snapshot"]["derived"];
                let f = &b["fluid_closure"];
                let pv = n(s,"plasma_volume_l");
                let isf = n(s,"interstitial_volume_l");
                let net = n(&b["audit"]["boundary"],"water_l");
                println!("PART123B {subject} {name} pv={pv} isf={isf} net={net} Na={} osm={} u={} bouts={} thirst={}",
                    v["serum_na_mmol_l"],v["plasma_osmolality_mosm_kg"],b["renal"]["urine_flow_ml_min"],
                    f["thirst_bout_count"],f["cum_thirst_ingested_ml"]);
                if !f.is_null() {assert!(n(f,"water_closure_residual_l").abs()<1e-12);}
                (pv,isf)
            };
            let q = json!({"subject":subject,"conservation_bus":{}});
            let start=sample("initial",&run(&e,&q,0.,&Value::Null).unwrap());
            let base=sample("vehicle",&run(&e,&q,86400.,&Value::Null).unwrap());
            let mut prior = (0., 0.);
            for name in ["furosemide","empagliflozin"] {
                let q=json!({"subject":subject,"drugs":[{"id":name}]});
                let x=run(&e,&q,86400.,&Value::Null).unwrap();
                let (p,i)=sample(name,&x);
                let bus=&x["conservation_bus"];
                assert!(n(&bus["audit"]["boundary"],"water_l") < 0.);
                assert!(p < start.0.min(base.0) && i < start.1.min(base.1));
                let raw=(start.1-i)/(start.0-p);
                let vehicle=(base.1-i)/(base.0-p);
                println!("LOSS123B {subject} {name} raw={raw} vehicle={vehicle}");
                assert!(raw > prior.0 && vehicle > prior.1);
                prior=(raw,vehicle);
            }
            for name in ["default","restricted","free_access"] {
                let mut q=request(subject,if name=="default" {"restricted"} else {name},true);
                if name=="default" {
                    q["systemic_homeostasis_t2"]["heat_loss"].as_object_mut().unwrap().remove("evaporative_capacity_ml_min");
                }
                let x=run(&e,&q,5400.,&Value::Null).unwrap();
                let (p,_)=sample(name,&x);
                assert!(p < start.0);
                assert!(n(&x["conservation_bus"]["renal"],"urine_flow_ml_min") > 0.);
            }
        }
    }

    #[test]
    fn contrasts() {
        let e=engine();
        for subject in SUBJECTS {
            let mut q=request(subject,"free_access",false);
            q["conservation_bus"]["fluid_closure"]["water_access"]=json!("restricted");
            for t in [86400.,259200.] {
                log("fixed_salts",t,&run(&e,&q,t,&Value::Null).unwrap());
            }
            let mut q=request(subject,"restricted",true);
            q["systemic_homeostasis_t2"]["heat_loss"].as_object_mut().unwrap().remove("evaporative_capacity_ml_min");
            log("default_evaporation",5400.,&run(&e,&q,5400.,&Value::Null).unwrap());
            let mut q=request(subject,"free_access",false);
            q["drugs"]=json!([{"id":"metformin"},{"id":"lisinopril"}]);
            q["systemic_clinical"]=json!({"t1d_insulin_deficiency":0.90});
            log("combined",86400.,&run(&e,&q,86400.,&Value::Null).unwrap());
        }
    }
}

#[test]
fn imposed_oxygen123() {
    // Controlled gas boundary. No pulmonary controller, so only the
    // initial oxygen differs and no other owner rewrites it.
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let d = crate::molecular::bioenergetics::live_tests::drive(subject);
        let mut state = ConservationBusState::reference(subject);
        state.stocks.pao2_mmhg = 45.;
        let mut worst = 0_f64;
        for h in [6, 168] {
            while state.elapsed_us < h * HOUR_US {
                let (audit, _, _) = one(&mut state, &d, None, FluxExecutionOrder::Canonical, TICK).unwrap();
                worst = worst.max(audit.max_mass_balance_residual);
            }
            assert_eq!(state.stocks.pao2_mmhg, 45.);
            assert!(worst < 1e-12);
            let cell = state.mito.unwrap();
            let bio = cell.telemetry(BioInput::from_bus(&state.stocks, 0., 0., 0.));
            assert!(bio["nad_nadh_ratio"].as_f64().unwrap() < 4.);
            assert!(bio["pgc1a"].as_f64().unwrap() < 1.);
            if h == 6 {
                assert!(bio["ros_um"].as_f64().unwrap() > 1.);
                assert!(bio["gsh_mm"].as_f64().unwrap() < 4.9);
            }
            println!("DAY123 {subject:?} imposed{h} {bio}");
        }
    }
}

#[cfg(test)]
mod phase2a {
    use serde_json::{json, Value};

    fn host_step(id: &str, days: f64, mut opts: Value, cp: &Value) -> Value {
        static ENGINE: std::sync::OnceLock<crate::research::ResearchEngine> = std::sync::OnceLock::new();
        let engine = ENGINE.get_or_init(|| crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap());
        let mut q = json!({"subject":id, "elapsed_seconds":days*86400.,
            "emit_checkpoint":true, "checkpoint":cp});
        if let Some(filter) = opts.as_object_mut().unwrap().remove("filter") {
            q["excretion"] = json!({"renal_v2":{"indexed_gfr":{"ml_min_per_1_73m2":filter,"bsa_m2":1.73}}});
        }
        opts["maintenance_intake"] = json!("adaptive");
        q["conservation_bus"] = opts.clone();
        let out = crate::living_body::step_json(engine, &q.to_string()).unwrap();
        let b = &out["conservation_bus"];
        let v = &b["snapshot"]["derived"];
        let a = &b["body_composition"];
        let n = &b["nitrogen_balance"];
        let x = &b["snapshot"]["stocks"];
        if days >= 1. && opts.get("order").is_none() { println!("P2A {id} {days} {opts} {a} {n} tonic={} osm={} icf={} gfr={} glu={} ket={} reserve={} nh={} urine={}",
            v["effective_tonicity_mosm_kg"],v["plasma_osmolality_mosm_kg"],x["intracellular_volume_l"],
            v["gfr_ml_min"],v["glucose_mg_dl"],v["ketone_mmol_l"],x["hepatic_synthetic_reserve"],
            x["ammonia_plasma_umol"],b["urine_ml"]); }
        assert_eq!(out["biliary_and_hepatic_detox"]["hepatic_detox"]["urea_mmol_l"], n["serum_urea_mmol_l"]);
        for key in ["max_n_residual_mmol","max_c6_residual_mmol"] {
            assert!(n[key].as_f64().unwrap() < 1e-12);
        }
        out
    }

    fn comp(out: &Value, key: &str) -> f64 {
        out["conservation_bus"]["body_composition"][key].as_f64().unwrap()
    }
    fn n(out: &Value, key: &str) -> f64 {
        out["conservation_bus"]["nitrogen_balance"][key].as_f64().unwrap()
    }
    fn x(out: &Value, key: &str) -> f64 {
        out["conservation_bus"]["snapshot"]["stocks"][key].as_f64().unwrap()
    }
    fn v(out: &Value, key: &str) -> f64 {
        out["conservation_bus"]["snapshot"]["derived"][key].as_f64().unwrap()
    }
    fn assert_mass(out: &Value) {
        let sum = ["fixed_solids_kg", "glycogen_kg", "packed_cells_kg", "water_kg",
            "adipose_tg_kg", "muscle_protein_kg"].map(|k| comp(out, k));
        assert!(sum.iter().all(|m| *m > 0.));
        assert!((sum.iter().sum::<f64>() - comp(out, "body_mass_kg")).abs() < 1e-12);
        let balance = n(out,"cum_diet_n_mmol") - n(out,"cum_bypass_n_mmol")
            - 2. * n(out,"cum_formed_urea_mmol");
        let stock = &out["conservation_bus"]["snapshot"]["stocks"];
        let retained = stock["muscle_protein_delta_kg"].as_f64().unwrap_or(0.) * super::PROTEIN_N
            + stock["amino_acid_ecf_delta_mmol"].as_f64().unwrap_or(0.);
        // The JSON projection does not include the decimal compensation.
        println!("DISPLAYED_N {balance} {retained} diff={:e}", balance-retained);
        assert!(n(out, "urea_tbw_mmol") >= 0. && n(out, "amino_acid_ecf_mmol") >= 0.);
        let diff = v(out, "plasma_osmolality_mosm_kg") - v(out, "effective_tonicity_mosm_kg");
        assert!((diff - (n(out, "serum_urea_mmol_l") - 5.)).abs() < 1e-12);
    }

    #[test]
    fn courses() {
        for (id, kg, fat, protein) in [("female_ref",60.,16.5,6.2),("male_ref",73.,13.5,10.5)] {
            let step = |day,opts| host_step(id,day,opts,&Value::Null);
            let initial = step(0.,json!({}));
            assert_eq!(comp(&initial,"body_mass_kg"),kg);
            let rest = step(14.,json!({}));
            for (name, expected) in [("body_mass_kg",kg),("muscle_protein_kg",protein),("adipose_tg_kg",fat)] {
                assert!((comp(&rest,name)-expected).abs() < 1e-5);
            }
            assert!((n(&rest,"serum_urea_mmol_l")-5.).abs() < 1e-5);
            let baseline = step(1., json!({}));
            let high = step(1.,json!({"finite_energy":{"diet_protein_g_day":150.}}));
            let richer = step(1.,json!({"finite_energy":{"diet_protein_g_day":200.}}));
            for key in ["bun_mg_dl","cum_urine_urea_mmol","amino_acid_mmol_l"] {
                assert!(n(&richer,key) > n(&high,key) && n(&high,key) > n(&baseline,key));
            }
            let urine = |a:&Value| a["conservation_bus"]["urine_ml"].as_f64().unwrap();
            assert!(urine(&high) > urine(&baseline));
            let ckd = step(14.,json!({"filter":15}));
            assert!(v(&ckd,"gfr_ml_min") < 25. && n(&ckd,"serum_urea_mmol_l") > 20.);
            let injury = step(1.,json!({"liver_coag_brain":{"necrosis_frac":0.75}}));
            assert!(n(&injury,"bun_mg_dl") < n(&baseline,"bun_mg_dl"));
            assert!(n(&injury,"amino_acid_mmol_l") > n(&baseline,"amino_acid_mmol_l"));
            assert!(x(&injury,"ammonia_plasma_umol") > x(&baseline,"ammonia_plasma_umol"));
            assert!(n(&injury,"cum_bypass_n_mmol") > 0.);
            let fast = |day| step(day,json!({"metabolism":{"fasting":true}}));
            let early = fast(3.);
            let mid = fast(14.);
            let late = fast(21.);
            for key in ["adipose_tg_kg","muscle_protein_kg","body_mass_kg","bmr_scale"] {
                let [a,b,c,d] = [&initial,&early,&mid,&late].map(|out| comp(out,key));
                assert!(a>b && b>c && c>d, "{id} {key} {a} {b} {c} {d}");
            }
            assert!((protein - comp(&early,"muscle_protein_kg")) / 3.
                > (comp(&mid,"muscle_protein_kg") - comp(&late,"muscle_protein_kg")) / 7.);
            assert_eq!(n(&late,"cum_diet_n_mmol"),0.);
            assert!(v(&late,"ketone_mmol_l") > v(&initial,"ketone_mmol_l"));
            let surplus = step(14.,json!({"finite_energy":{"surplus_kcal_day":800.}}));
            assert!(comp(&surplus,"adipose_tg_kg") > fat+1.);
            for out in [&initial,&rest,&baseline,&high,&richer,&ckd,&injury,&early,&mid,&late,&surplus] {
                assert_mass(out);
            }
        }
    }

    #[test]
    fn absorbed_protein_pulse_and_release() {
        // Specified entry into ECF, independent of the GI appearance model.
        for id in ["female_ref", "male_ref"] {
            let load = 4./24.;
            let supplied = json!({"finite_energy":{"diet_protein_g_day":600.}});
            let high = host_step(id, load, supplied, &Value::Null);
            let rest = host_step(id, load, json!({}), &Value::Null);
            let tail = host_step(id, 1.-load, json!({}), &high["life_checkpoint"]);
            assert!((n(&high,"cum_diet_n_mmol")-0.1*super::PROTEIN_N).abs()<1e-12);
            assert!(n(&high,"serum_urea_mmol_l")>n(&rest,"serum_urea_mmol_l"));
            assert!(n(&high,"amino_acid_mmol_l")>n(&tail,"amino_acid_mmol_l"));
            assert!(n(&tail,"cum_urine_urea_mmol")>n(&high,"cum_urine_urea_mmol"));
            println!("PULSE {id} at4={} at24={}", high["conservation_bus"]["nitrogen_balance"],
                tail["conservation_bus"]["nitrogen_balance"]);
        }
    }

    fn same(a: &Value, b: &Value) {
        assert_eq!(a["conservation_bus"]["snapshot"], b["conservation_bus"]["snapshot"]);
        assert_eq!(a["life_checkpoint"]["stage1"]["current"], b["life_checkpoint"]["stage1"]["current"]);
        for k in ["cum_diet_n_mmol","cum_urine_urea_mmol","cum_bypass_n_mmol"] {
            assert_eq!(n(a,k),n(b,k));
        }
    }

    #[test]
    fn split_read_and_order() {
        for id in ["female_ref","male_ref"] {
            for (end,opts) in [
                (14.,json!({"metabolism":{"fasting":true}})),
                (1.,json!({"finite_energy":{"diet_protein_g_day":150.}})),
            ] {
                let whole = host_step(id,end,opts.clone(),&Value::Null);
                let mut cp = Value::Null;
                let mut begin = 0.;
                let mut urine = 0.;
                for until in [427.5/86400., 2.37, 7.81, end].into_iter().filter(|&t| t<=end) {
                    let out = host_step(id,until-begin,opts.clone(),&cp);
                    let read = host_step(id,0.,opts.clone(),&out["life_checkpoint"]);
                    same(&out,&read);
                    assert_eq!(n(&read,"interval_urine_urea_mmol"),0.);
                    urine += n(&out,"interval_urine_urea_mmol");
                    cp = read["life_checkpoint"].clone();
                    if until == end { same(&out,&whole); }
                    begin = until;
                }
                assert!((urine - n(&whole,"cum_urine_urea_mmol")).abs()<1e-12);
                for order in [json!("reversed"),json!({"shuffled":21}),json!({"shuffled":77}),json!({"shuffled":221})] {
                    let mut alt = opts.clone();
                    alt["order"] = order;
                    same(&whole,&host_step(id,end,alt,&Value::Null));
                }
            }
        }
    }

    #[test]
    fn legacy_and_invalid_saves() {
        use super::*;
        for id in ["female_ref","male_ref"] {
            let subject = Subject::parse(id).unwrap();
            let mut old = ConservationBusState::reference(subject);
            old.elapsed_us = 427_500_000;
            let mut wire = serde_json::to_value(old).unwrap();
            for key in ["stocks","carry"] {
                for field in ["adipose_tg_delta_kg","muscle_protein_delta_kg",
                    "amino_acid_ecf_delta_mmol","urea_tbw_delta_mmol"] {
                    assert!(wire[key].get(field).is_none());
                }
            }
            assert!(wire.get("nitrogen").is_none());
            assert_eq!(serde_json::from_value::<ConservationBusState>(wire.clone()).unwrap(),old);
            let out = host_step(id,427.5/86400.,json!({}),&Value::Null);
            let mut cp = out["life_checkpoint"].clone();
            let saved = &mut cp["stage1"];
            for k in ["current","anchor"] {
                let a = saved[k].as_object_mut().unwrap();
                a.remove("nitrogen");
                for part in ["stocks","carry"] {
                    for field in ["adipose_tg_delta_kg","muscle_protein_delta_kg",
                        "amino_acid_ecf_delta_mmol","urea_tbw_delta_mmol"] {
                        a[part].as_object_mut().unwrap().remove(field);
                    }
                }
            }
            let read = host_step(id,0.,json!({}),&cp);
            assert_eq!(n(&read,"tracked_us"),0.);
            let next = host_step(id,1./24.,json!({}),&read["life_checkpoint"]);
            assert_eq!(n(&next,"tracked_us"),HOUR_US as f64);
            wire["stocks"]["urea_tbw_delta_mmol"] = json!("-999");
            assert!(serde_json::from_value::<ConservationBusState>(wire).is_err());
        }
    }

    #[test]
    fn independent_starvation_integrals() {
        use super::*;
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let mut state = ConservationBusState::reference(subject);
            let v = state.snapshot(0).unwrap().derived;
            let d = Drive {
                innate: None,
                daily_fast: false,
                pump: Pump {
                    dependent_fraction: None,
                    map: v.map_mmhg, cvp: v.cvp_mmhg, la: v.la_pcwp_mmhg, co: v.co_l_min,
                    pa: v.pa_mean_mmhg, hr: v.hr_bpm, conductance: 1.,
                },
                haemorrhage: None, duct_only: false, acid_only: false, track_sepsis: false,
                suppress_dilution: false, finite_energy: None, maintenance_intake: None,
                hepatic: None, pulmonary: None, renal: Default::default(), metformin: None,
                metabolism: metab::MetabolicDrive {
                    fasting: true, glucose_model: Some(metab::GlucoseModel::TwoPoolLinear),
                    ..Default::default()
                },
                ventilation: false, cycling_reserve: None, work_respiration: false,
                treatment_start_us: 0, tgf_start_us: None, capacity: 1., age_origin: None, injury: None,
            };
            state.fed = Some(metab::fed::Signals::start(&state.snapshot(0).unwrap()));
            let mut nitrogen = 0.;
            let mut carbon = 0.;
            let mut peak = [0_f64;2];
            for _ in 0..21*288 {
                let old = state;
                let (audit,_,_) = one(&mut state,&d,None,FluxExecutionOrder::Canonical,TICK).unwrap();
                let x = state.stocks.actual(&old.stocks,&state.carry,&old.carry);
                let b = audit.boundary;
                assert_eq!((b.amino_acid_n_mmol,b.adipose_tg_kg),(0.,0.));
                assert!(b.urea_mmol <= 0.);
                // Sum small differences, without subtracting rounded absolute
                // amounts (the baseline muscle inventory exceeds 70,000 mmol N).
                let dn = x.d_muscle_protein_kg.mul_add(PROTEIN_N,x.d_amino_acid_ecf_mmol)
                    + 2.*(x.d_urea_mmol-b.urea_mmol)
                    + (x.d_ammonia_umol-b.ammonia_umol)/1000.;
                let dg = ((x.d_glucose_mmol + x.d_glucose_tissue_mmol)
                    + x.d_liver_glycogen_mmol + x.d_muscle_glycogen_mmol) - b.glucose_equiv_mmol;
                let mobilized = -x.d_adipose_tg_kg / KG_PER_NEFA;
                let dc = dg + (b.internal_glycerol_c6_mmol - mobilized/6.)
                    + (x.d_nefa_mmol - b.nefa_mmol - mobilized)*(8./3.)
                    + (x.d_ketone_mmol - b.ketone_mmol)*(2./3.)
                    + (x.d_lactate_mmol - b.lactate_mmol)/2.;
                nitrogen += dn;
                carbon += dc;
                peak[0] = peak[0].max(nitrogen.abs());
                peak[1] = peak[1].max(carbon.abs());
            }
            println!("STARVE {subject:?} 6048 ticks N={nitrogen:e} C6={carbon:e} peak={peak:?}");
            assert!(peak.iter().all(|r| *r < 1e-12));
        }
    }

    #[test]
    fn long_step_and_intake_guards() {
        use super::*;
        let invalid = FiniteEnergyOptions { diet_protein_g_day: Some(-1.), ..Default::default() };
        assert!(invalid.validate(false).is_err());
        let over = FiniteEnergyOptions { surplus_kcal_day: 800., ..Default::default() };
        assert!(over.validate(true).is_err());
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let mut state = ConservationBusState::reference(subject);
            state.stocks.muscle_protein_delta_kg = 1.5001 - state.stocks.stores(subject).protein;
            let s = state.snapshot(72*HOUR_US).unwrap();
            let a = s.stocks.stores(subject);
            let (rate,_) = liver::nitrogen_rates(&s,0.);
            let f = metab::substrates(&s,Default::default(),Default::default(),true,1.,rate,None);
            assert!(a.protein+f.protein_kg >= 1.5);
            assert!(a.aa - f.protein_kg*PROTEIN_N - f.deaminated_n >= 0.);
            let ex = renal::urinary_urea(&s,105.,1.,f.deaminated_n/2.);
            assert!(ex > 0. && ex <= a.urea + f.deaminated_n/2.);
        }
    }

    #[test]
    fn stage124_ckd_thirst() {
        use super::*;
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let mut d = crate::molecular::bioenergetics::live_tests::drive(subject);
            d.capacity = 0.35;
            let mut state = ConservationBusState::reference(subject);
            let fluid = FluidInput {
                cfg: FluidClosureOptions { enabled: true, ..Default::default() },
                area: 1.8, skin: None, routine_origin: None, asleep: &|_| false,
            };
            let inspect = |s: CompartmentSnapshot| {
                let (s, law, ..) = d.project_budget(s).unwrap();
                let parcel = fluid.trial(FluidState::default(), TICK, TICK, &s, &d).unwrap();
                let renal = renal::Module::new(d.renal).unwrap()
                    .with_intake(&s, law, Some(0.), MaintenanceIntake::Adaptive).unwrap();
                let shift: f64 = renal.proposals.iter().map(|p| p.delta.d_water_icf_l).sum();
                println!("CKD124 {subject:?} gfr={} osm={} tonic={} thirst={} icf={shift}",
                    law.gfr_ml_min, s.derived.plasma_osmolality_mosm_kg,
                    s.derived.effective_tonicity_mosm_kg, thirst(&s));
                assert!(law.gfr_ml_min < 105.);
                (renal::avp_drive(&s), thirst(&s), parcel.next.thirst_bout_count, shift)
            };
            let baseline = inspect(state.snapshot(TICK).unwrap());
            state.stocks.urea_tbw_delta_mmol = 30. * state.stocks.stores(subject).tbw;
            let high = inspect(state.snapshot(TICK).unwrap());
            assert_eq!(high, baseline);
            assert_eq!((high.1, high.2, high.3), (0., 0, 0.));
        }
    }

    #[test]
    fn permeable_solute_has_no_tonic_drive() {
        use super::*;
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let mut x = ConservationBusState::reference(subject);
            let base = x.snapshot(TICK).unwrap();
            let a = x.stocks.stores(subject);
            x.stocks.urea_tbw_delta_mmol = 30.*a.tbw;
            let high = x.snapshot(TICK).unwrap();
            assert_eq!(high.derived.effective_tonicity_mosm_kg,base.derived.effective_tonicity_mosm_kg);
            assert_eq!(high.derived.plasma_osmolality_mosm_kg,320.);
            let d = renal::CardiorenalDrive::default();
            let k = renal::Module::new(d).unwrap();
            let law = renal::evaluate_renal_hemodynamics(&base,&d);
            let mut icf = Vec::new();
            for s in [base,high] {
                let p = k.with_intake(&s,law,Some(0.),MaintenanceIntake::Adaptive).unwrap();
                icf.push(p.proposals.iter().map(|p| p.delta.d_water_icf_l).sum::<f64>());
            }
            assert_eq!(icf[0],icf[1]);
            assert_eq!(renal::urinary_urea(&high,0.,0.,1.),0.);
        }
    }
}

#[test]
fn t1_isovolaemic_pressure_closure() {
    use crate::trauma_biomech::exchange::Course;
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let state = ConservationBusState::reference(subject);
        let mut snap = state.snapshot(0).unwrap();
        let v = snap.derived;
        let pump = Pump {
            dependent_fraction: None, map: v.map_mmhg, cvp: v.cvp_mmhg,
            la: v.la_pcwp_mmhg, co: v.co_l_min, pa: v.pa_mean_mmhg,
            hr: v.hr_bpm, conductance: 1.,
        };
        let order = serde_json::from_str(
            r#"{"whole_blood_loss_ml":2500,"bleed_duration_min":30,"crystalloid_ml":2500}"#
        ).unwrap();
        let course = Course::bind(Some(order), None, 0, 1_800_000_000).unwrap().unwrap();
        let law = Withdrawal { course, frozen: false, beta_block: 0. };
        snap.time_h = 0.5;
        let volume = snap.stocks.plasma_volume_l + snap.stocks.rbc_volume_l;
        // Clamp volume for this algebraic challenge only. A real saline
        // replacement is subject to redistribution on the live host.
        snap.stocks.rbc_volume_l *= 8. / 13.;
        snap.stocks.plasma_volume_l = volume - snap.stocks.rbc_volume_l;
        snap.derived.hematocrit_frac = snap.stocks.rbc_volume_l / volume;
        let mut held = snap;
        let mut blocked = snap;
        law.perfusion(&mut snap, pump, false);
        Withdrawal { frozen: true, ..law }.perfusion(&mut held, pump, false);
        Withdrawal { beta_block: 1., ..law }.perfusion(&mut blocked, pump, false);
        assert_eq!(held.derived.hr_bpm, pump.hr);
        assert_eq!(blocked.derived.hr_bpm, pump.hr);
        let d = snap.derived;
        assert!(d.svr_mmhg_min_l < v.svr_mmhg_min_l && d.hr_bpm > pump.hr);
        assert!(d.co_l_min > pump.co && d.co_l_min / d.hr_bpm > pump.co / pump.hr);
        assert!((d.map_mmhg - (d.cvp_mmhg + d.co_l_min * d.svr_mmhg_min_l)).abs() < 1e-12);
        println!("T1iso {subject:?} HR {} -> {} CO {} -> {} SVR {} -> {} MAP {} -> {}",
            pump.hr,d.hr_bpm,pump.co,d.co_l_min,v.svr_mmhg_min_l,d.svr_mmhg_min_l,pump.map,d.map_mmhg);
    }
}

#[test]
fn t2_bounded_reserve_no_deadband() {
    for occupied in [0., 0.05, 0.1, 0.2] {
        assert_eq!(Withdrawal::unbuffered(0., occupied), 0.);
        let mut last = 0.;
        let mut recruited = 0.;
        for n in 1..=700 {
            let deficit = n as f64 / 1000.;
            let loss = Withdrawal::unbuffered(deficit, occupied);
            assert!(loss > last && loss <= deficit);
            assert!(deficit - loss <= 0.10);
            assert!(deficit - loss >= recruited - 1e-15);
            assert!(loss >= Withdrawal::unbuffered(deficit, 0.));
            last = loss;
            recruited = deficit - loss;
        }
    }
}

#[test]
fn t2_manual_tilt_tiny_withdrawal_lowers_pressure() {
    use crate::{living_body::step_json, research::ResearchEngine};
    let engine = ResearchEngine::from_json(
        include_str!("../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
    ).unwrap();
    for id in ["female_ref", "male_ref"] {
        for angle in [0, 45, 90] {
            let mut last = f64::INFINITY;
            for ml in [0, 1, 50, 450] {
                let q = serde_json::json!({
                    "subject":id, "elapsed_seconds":1800,
                    "conservation_bus":{"maintenance_intake":"adaptive"},
                    "autonomic":{"enabled":true,"initial_posture_deg":0,
                        "tilt_angle_deg":angle,"tilt_start_min":1,"elapsed_min":10},
                    "trauma":{"haemorrhage":{"whole_blood_loss_ml":ml,"bleed_duration_min":10}}
                });
                let x = step_json(&engine, &q.to_string()).unwrap();
                let map = x["cardiovascular"]["map_mmhg"].as_f64().unwrap();
                assert!(map < last, "{id} {angle} deg {ml} mL MAP {map} vs {last}");
                last = map;
            }
        }
    }
}

#[test]
fn t2_scheduled_pressure_uses_one_central_fraction_and_unloaded_target() {
    use crate::trauma_biomech::exchange::Course;
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let mut snap = ConservationBusState::reference(subject).snapshot(0).unwrap();
        let v = snap.derived;
        let mut pump = Pump {
            dependent_fraction: Some(VenousPool::Daily(0.25)),
            map: v.map_mmhg, cvp: v.cvp_mmhg, la: v.la_pcwp_mmhg,
            co: v.co_l_min, pa: v.pa_mean_mmhg, hr: v.hr_bpm, conductance: 1.,
        };
        let order = serde_json::from_str(
            r#"{"whole_blood_loss_ml":1500,"bleed_duration_min":30}"#
        ).unwrap();
        let course = Course::bind(Some(order), None, 0, 1_800_000_000).unwrap().unwrap();
        let law = Withdrawal { course, frozen: false, beta_block: 0. };
        // A daily pump at 25% pooling and an unpooled pump at the same
        // central filling must produce the same reflex and forward flow.
        let fill = 0.85_f64.powf(1. / 0.75);
        snap.time_h = 0.5;
        snap.derived.co_l_min *= fill;
        snap.derived.map_mmhg *= fill;
        snap.derived.cvp_mmhg *= fill;
        let mut linear = snap;
        snap.stocks.plasma_volume_l *= 0.85;
        snap.stocks.rbc_volume_l *= 0.85;
        linear.stocks.plasma_volume_l *= fill;
        linear.stocks.rbc_volume_l *= fill;
        // Lung-owned filling is linear. A pressure already compensated
        // by the lung reflex cannot also move the scheduled pump target.
        let mut lung = snap;
        lung.derived.co_l_min = v.co_l_min * 0.85;
        lung.derived.cvp_mmhg = v.cvp_mmhg * 0.85;
        lung.derived.map_mmhg = pump.map * 0.85;
        let mut compensated = lung;
        compensated.derived.map_mmhg = pump.map;
        law.perfusion(&mut lung, pump, true);
        law.perfusion(&mut compensated, pump, true);
        assert!(lung.derived.hr_bpm > pump.hr);
        assert_eq!(lung.derived.hr_bpm, compensated.derived.hr_bpm);
        assert_eq!(lung.derived.map_mmhg, compensated.derived.map_mmhg);

        law.perfusion(&mut snap, pump, false);
        pump.dependent_fraction = None;
        law.perfusion(&mut linear, pump, false);
        let a = snap.derived;
        let b = linear.derived;
        assert!((a.hr_bpm - b.hr_bpm).abs() < 1e-12);
        assert!((a.map_mmhg - b.map_mmhg).abs() < 1e-12);
        assert!((a.co_l_min - b.co_l_min).abs() < 1e-12);
    }
}
