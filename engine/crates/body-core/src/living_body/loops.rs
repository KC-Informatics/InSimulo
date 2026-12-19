//! Host adapters for the four conservation domains. Advance once, before any PK evaluation.
//! Endpoint consumers have read-only access to the same commit.
use super::*;
use crate::conservation_bus::{
    active::{self, Drive, Outcome, Pump, Saved},
    Subject,
};
use crate::{bus_cardiorenal_pk::CardiorenalDrive, bus_metabolism_acidbase::MetabolicDrive};

const DAY: f64 = 86_400_000_000.;
fn onset(d: &LivingDrugInput) -> u64 {
    (d.start_day * DAY).round() as u64
}

// One reduced ACE target for aldosterone, efferent tone and the systemic
// angiotensin support term (lisinopril label, section 12.1). Reuse the
// existing site law. This is a fractional stimulus, not a plasma PK fit.
// Each interval ends on or before the next prescription edge. A dose at
// the observation itself has not acted on the preceding interval.
pub(super) fn ace_target(req: &LivingBodyRequest, until: u64) -> f64 {
    let direct = req.conservation_bus.map_or(0., |c| c.cardiorenal.lisinopril);
    req.drugs.iter()
        .filter(|d| d.id == "lisinopril" && d.dose_scale > 0. && onset(d) < until)
        .map(|d| d.dose_scale / (d.dose_scale + 0.4))
        .fold(direct, f64::max)
}

// Catalog IDs are unique. An equal or stronger standing input masks
// the scheduled onset, so there is then no new heart-rate target.
pub(super) fn ace_edge(req: &LivingBodyRequest, start: u64, end: u64, target: f64) -> Option<u64> {
    if target <= req.autonomic.ace_inhibition_fraction {
        return None;
    }
    let at = onset(req.drugs.iter().find(|d| d.id == "lisinopril")?);
    (start < at && at < end && ace_target(req, at) < target).then_some(at)
}
fn applies(id: &str, metabolic: bool) -> bool {
    matches!(
        id,
        "furosemide" | "empagliflozin" | "diclofenac" | "lisinopril" | "spironolactone"
    ) || (metabolic && id == "insulin")
}

// Return (background sample, cardiac rate sample, next forcing edge).
// A daily left hold aliases a daily drug train to one fixed phase. Keep
// the existing hourly resolution on the prescription clock for its rate,
// independently of the slow endocrine clock and of observation cuts.
fn pump_knot(time: u64, inhaler: Option<u64>, metoprolol: Option<u64>) -> (u64, u64, u64) {
    const HOUR: u64 = 3_600_000_000;
    let (origin, width) = if let Some(t) = inhaler.filter(|&t| time >= t) {
        (t, HOUR / 4)
    } else {
        (0, if time < 72 * HOUR { HOUR } else { 24 * HOUR })
    };
    let background = origin + (time - origin) / width * width;
    let mut next = background + width;
    if let Some(t) = inhaler.filter(|&t| t > time) {
        next = next.min(t);
    }
    let rate = match metoprolol {
        Some(t) if t <= time => {
            let phase = t + (time - t) / HOUR * HOUR;
            next = next.min(phase + HOUR);
            // Retain finer inhaler samples without skipping a dose edge.
            if width < HOUR { background.max(phase) } else { phase }
        }
        Some(t) => {
            next = next.min(t);
            background
        }
        None => background,
    };
    (background, rate, next)
}

pub(super) type Beat = (
    crate::cardiovascular::Report,
    Option<f64>,
    crate::cardiovascular::Wave,
);

pub(super) type TimedPump<'a> = dyn Fn(u64, Option<f64>) -> Result<
    (autonomic::AutonomicInput, crate::cardiovascular::Input, f64), String,
> + 'a;

// Scalar fixed point on one frozen stock snapshot. The caller retains the
// projection from the accepted evaluation, never a midpoint or a stale beat.
// A sign change alone is not a solution. Check the projected residual.
fn beta_gfr_root(
    mut gfr: f64,
    mut project: impl FnMut(f64) -> Result<f64, String>,
) -> Result<f64, String> {
    // F(0) >= 0 by construction. Discover the upper bracket from the
    // measured response instead of imposing a healthy filtration ceiling.
    let mut lo = 0.;
    let mut hi = f64::INFINITY;
    let mut residual = f64::INFINITY;
    for pass in 1..=72 {
        if !gfr.is_finite() || gfr < 0. {
            return Err("invalid beta/GFR iterate".into());
        }
        let next = project(gfr)?;
        if !next.is_finite() || next < 0. {
            return Err("invalid beta/GFR projection".into());
        }
        residual = next - gfr;
        // Preserve the original first four evaluations, including exact
        // early exits. Test the actual residual in absolute mL/min.
        if next == gfr || (pass >= 4 && residual.abs() < 1e-6) {
            return Ok(next);
        }
        if pass < 4 {
            gfr = next;
            continue;
        }
        if residual > 0. {
            lo = gfr;
        } else {
            hi = gfr;
        }
        // Keep fast contracting steps inside the bracket. On a cycle or
        // slow contraction use bisection, with bounded upward expansion
        // only if no upper endpoint has yet been observed.
        gfr = if pass < 28 && next > lo && next < hi {
            next
        } else if hi.is_finite() {
            let mid = lo + (hi - lo) * 0.5;
            if mid == lo || mid == hi {
                break;
            }
            mid
        } else if pass < 36 {
            next.max(2. * gfr)
        } else {
            break;
        };
    }
    Err(format!("beta/GFR feedback did not converge (residual {residual} mL/min)"))
}

pub(super) fn explicit_course(
    req: &LivingBodyRequest,
    start: u64,
    dt: u64,
) -> Result<Option<crate::trauma_biomech::exchange::Course>, String> {
    use crate::trauma_biomech::exchange::Course;
    let prior = req.checkpoint.as_ref().and_then(|c| c.stage1.as_ref()).and_then(|c| c.haemorrhage);
    let pending = req.checkpoint.as_ref().and_then(|c| c.pending_haemorrhage);
    if let Some(course) = pending {
        if prior.is_some() || course.onset_through(start).is_some() {
            return Err("duplicate or already delivered pending haemorrhage".into());
        }
    }
    let prior = prior.or(pending);
    let q = req.trauma.haemorrhage;
    if q.is_none() && prior.is_none() { return Ok(None); }
    let heat = &req.systemic_homeostasis_t2.heat_loss;
    let bus = req.conservation_bus.unwrap_or_default();
    let active = prior.is_some() || q.is_some_and(|p|
        p.whole_blood_loss_ml + p.packed_rbc_ml + p.crystalloid_ml > 0.);
    if active && (bus.probe || bus.liver_coag_brain.gi_bleed_l_h > 0.
        || req.cardiovascular.venous_recruitment_ml != 0. || req.iron_heme.donation_ml > 0.
        || heat.pump_challenge() || heat.fluid_replacement_ml > 0.
        || heat.hypertonic_na_load_mmol > 0. || heat.prescribed_sweat_rate_ml_min.is_some()
        || req.trauma.penetrating.is_some() || req.trauma.blunt_impact.is_some()) {
        return Err("explicit haemorrhage conflicts with another volume or probe boundary".into());
    }
    // Preserve the historical stand-alone, zero-day snapshot assay only.
    // A live cursor, checkpoint, active bus or sepsis always owns the clock.
    if dt == 0 && req.elapsed_seconds.is_none() && req.checkpoint.is_none()
        && !req.emit_checkpoint && req.conservation_bus.is_none()
        && req.acute_clinical.bacterial_sepsis_inoculum == 0.
        && q.is_some_and(|p| p.elapsed_minutes.is_some()) {
        return Ok(None);
    }
    Course::bind(q, prior, start, start.checked_add(dt).ok_or("invalid coupled clock")?)
}

// Absolute left edge of a fixed-work segment and its concurrent
// autonomic observation window. The exact endpoint remains a projection.
pub(super) struct WorkKnot {
    pub at: u64,
    pub reserve: f64,
    pub exercise_drive: f64,
    pub minutes: f64,
}

#[test]
fn work_knot_size() {
    // Daily schedules retain years of these, even without a thermal trace.
    assert!(std::mem::size_of::<WorkKnot>() <= 32);
}

// A bare controller preference is neither a request for a passive
// ledger nor an independent workload owner. Preserve explicit bus inputs.
pub(super) fn requests_ledger(req: &LivingBodyRequest) -> bool {
    req.conservation_bus.is_some_and(|opts| {
        let preference = MetabolicDrive {
            glucose_model: Some(crate::bus_metabolism_acidbase::GlucoseModel::TwoPoolLinear),
            ..Default::default()
        };
        opts.metabolism != preference || opts.maintenance_intake.is_some() || opts.finite_energy.is_some()
            || opts.probe || opts.order != Default::default() || opts.gi_bleed_duration_h.is_some()
            || opts.cardiorenal != Default::default() || opts.liver_coag_brain != Default::default()
            || opts.lung_circulation != Default::default()
    })
}

// Bind once for both the cumulative receipt and the circulating controller.
pub(super) fn glucose_model(req: &LivingBodyRequest, meal: Option<&gi_transit::MealTrace>, end: u64)
    -> Result<Option<crate::bus_metabolism_acidbase::GlucoseModel>, String>
{
    use crate::bus_metabolism_acidbase::GlucoseModel;
    let requested = req.conservation_bus.and_then(|b| b.metabolism.glucose_model);
    let saved = req.checkpoint.as_ref().and_then(|c| c.stage1.as_deref());
    if let Some(old) = saved.filter(|s| s.two_pool()) {
        let model = if old.linear_meal_controller {
            GlucoseModel::TwoPoolLinear
        } else {
            GlucoseModel::TwoPool
        };
        if requested.is_some_and(|m| m != model) {
            return Err("cannot discard the saved two_pool glucose state or switch its controller".into());
        }
        return Ok(Some(model));
    }
    // Omission must continue a saved reduced owner. New synchronized
    // reference challenges enroll once, including an overnight fast.
    // An isolated observation, assay clamp or unsupported tracer is not
    // a new reference meal. Do not turn on circulation for a preference.
    if requested.is_some() || saved.is_some() {
        return Ok(requested.filter(|m| m.two_pool()));
    }
    let m = req.conservation_bus.unwrap_or_default().metabolism;
    let challenge = m.fasting || m.glucose_intake_mmol_h > 0.
        || m.insulin_infusion_pmol_h > 0. || m.exercise > 0.
        || req.insulin_deficiency() > 0.
        || req.drugs.iter().any(|d| d.id == "insulin" && d.dose_scale > 0. && onset(d) < end);
    // A standalone GI assay has its own clock and basal state. Requesting
    // a shared oral course (or another active metabolic input) enrolls it.
    let enroll = meal.map_or(challenge, |trace| {
        trace.response.is_some() && (challenge || req.conservation_bus.is_some())
    });
    Ok(enroll.then_some(GlucoseModel::TwoPoolLinear))
}

// The pressure and QT readers sample the same scheduled sinus drive.
// Keep the raw (pre-valve, pre-rate-scale) HR alongside the existing
// call-local pump holds. No history is moved into the next host call.
type HoldKey = (usize, u64, u64, u64, u64, u64, u64, u64, u64);

#[derive(Default)]
pub(super) struct DailyPumps {
    basis: Option<(autonomic::AutonomicInput, autonomic::AutonomicContext)>,
    holds: std::collections::HashMap<HoldKey, (Pump, f64)>,
}

impl DailyPumps {
    pub(super) fn sinus(&self, input: &autonomic::AutonomicInput,
                        ctx: autonomic::AutonomicContext) -> Option<f64> {
        let (base, prior) = self.basis.as_ref()?;
        // Only the uncoupled normoxic path ignores host occupancies
        // and arterial O2. Never merge a chemoreflex or airway challenge.
        if input.couple_host_context || input.airway_aa_mmhg != 0.
            || input.airway_obstruction_fraction != 0. || prior.host_pao2_mmhg < 60.
            || ctx.host_pao2_mmhg < 60. {
            return None;
        }
        let comparable = autonomic::AutonomicContext {
            host_pao2_mmhg: prior.host_pao2_mmhg,
            host_beta_blocker_occ: prior.host_beta_blocker_occ,
            host_acei_occ: prior.host_acei_occ,
            ..ctx
        };
        if &comparable != prior { return None; }
        // Compare the entire effective controller, including the sleep dip
        // and every non-serialized override. LV state and rate scaling
        // downstream of this signal need not match between the readers.
        let mut held = base.clone();
        held.daily_posture((input.tilt_angle_deg, input.muscle_pump_fraction));
        held.exercise_drive = input.exercise_drive;
        held.elapsed_min = input.elapsed_min;
        held.ace_inhibition_fraction = input.ace_inhibition_fraction;
        if &held != input { return None; }
        self.holds.iter().find_map(|(&(_, angle, muscle, _, drive, minutes, _, _, ace), &(_, hr))| {
            (angle == input.tilt_angle_deg.to_bits()
                && muscle == input.muscle_pump_fraction.to_bits()
                && drive == input.exercise_drive.to_bits()
                && minutes == input.elapsed_min.to_bits()
                && base.ace_inhibition_fraction.max(f64::from_bits(ace)).to_bits()
                    == input.ace_inhibition_fraction.to_bits()).then_some(hr)
        })
    }
}

#[test]
fn speed124b_qt_shares_only_matching_sinus_drive() {
    for male in [false, true] {
        let a = autonomic::AutonomicInput {
            enabled: true, elapsed_min: 1., ..Default::default()
        };
        let c = autonomic::AutonomicContext {
            is_male: male, host_beta_blocker_occ: 0., host_acei_occ: 0.,
            host_pao2_mmhg: 95., age_brs_scale: 1., age_hr_max_bpm: None,
        };
        let mut holds = DailyPumps { basis: Some((a.clone(), c)), ..Default::default() };
        let mut q = a;
        q.daily_posture((60., 0.));
        let response = autonomic::for_pump(&q, c);
        let pump = Pump {
            dependent_fraction: None, map: 90., cvp: 4., la: 8., co: 5.,
            pa: 15., hr: response.hr_bpm, conductance: 1.,
        };
        holds.holds.insert((2, 60f64.to_bits(), 0, 0, 0, 1f64.to_bits(), 0, 0, 0),
            (pump, response.hr_bpm));
        assert_eq!(holds.sinus(&q, c), Some(autonomic::evaluate_autonomic(&q, c).hr_bpm));
        assert!(holds.sinus(&q, autonomic::AutonomicContext { host_pao2_mmhg: 55., ..c }).is_none());
        assert!(holds.sinus(&q, autonomic::AutonomicContext { age_brs_scale: 0.7, ..c }).is_none());
        let changed = [
            autonomic::AutonomicInput { circadian_hr_delta_bpm: -9., ..q.clone() },
            autonomic::AutonomicInput { beta1_blockade_occ: 0.2, ..q.clone() },
            autonomic::AutonomicInput { ace_inhibition_fraction: 0.4, ..q.clone() },
            autonomic::AutonomicInput { exercise_drive: 0.1, ..q.clone() },
            autonomic::AutonomicInput { elapsed_min: 2., ..q.clone() },
            autonomic::AutonomicInput { airway_obstruction_fraction: 0.3, ..q.clone() },
        ];
        for input in changed { assert!(holds.sinus(&input, c).is_none()); }
    }
}

pub(super) fn solve(
    req: &LivingBodyRequest,
    id: &str,
    start: u64,
    dt: u64,
    lv_history: &mi_history::History,
    renal_history: &renal_history::History<'_>,
    apap: &crate::apap_zonal::ApapTrace,
    episode: Option<(f64, f64, f64)>,
    clinical: &mut pk_barrier::ClosedLoopClinicalState,
    timed: Option<&TimedPump<'_>>,
    work: &[WorkKnot],
    work_heat: Option<&crate::systemic_homeostasis_t2::HeatTrace>,
    bouts: &[(u64, u64, f64)],
    daily: Option<&super::daily::Clock>,
    intake: Option<&super::daily::nutrition::Intake>,
    gut_fp: pk_barrier::GutFirstPassInput,
    meal: Option<&gi_transit::MealTrace>,
    metoprolol_rate: &dyn Fn(u64) -> f64,
    external_loss: &[(u64,u64,f64)],
    haemorrhage: Option<crate::trauma_biomech::exchange::Course>,
    mut growth: Option<&mut Vec<active::SampleRun>>,
    oxygen: &mut active::OxygenSamples<'_>,
    mut blood: Option<&mut dyn FnMut(u64, &crate::conservation_bus::CompartmentState)>,
    mut lobule: Option<&mut super::liver_lobule::Exposure>,
    drink: Option<&crate::systemic_homeostasis_t2::drink::Trace>,
    skin: Option<&crate::systemic_homeostasis_t2::drink::SkinTrace>,
    area: f64,
    circadian_age: (f64, f64),
    innate: Option<crate::basal_immune_axis::Course>,
    daily_pumps: &mut DailyPumps,
    portal_lps: &mut Vec<(u64, f64)>,
) -> Result<Option<(Outcome, Saved, Beat)>, String> {
    let opts = req.conservation_bus.unwrap_or_default();
    let asleep = |at| daily.is_some_and(|c| c.oxygen(at).activity == "sleep");
    let fluid = opts.fluid_closure.filter(|cfg| cfg.enabled).map(|cfg| {
        // Sleep can begin after an already observed partial interval.
        // Never preview a newly installed schedule before its own origin.
        let routine_origin = daily.map(|c| start - c.oxygen(start).elapsed_us);
        active::FluidInput { cfg, area, skin, routine_origin, asleep: &asleep }
    });
    let mut m = opts.metabolism;
    opts.finite_energy.unwrap_or_default().validate(m.fasting)?;
    let end = start.checked_add(dt).ok_or("invalid coupled clock")?;
    m.glucose_model = glucose_model(req, meal, end)?;
    if intake.is_some() {
        m.glucose_model=Some(crate::bus_metabolism_acidbase::GlucoseModel::TwoPoolLinear);
    }
    let mut r = opts.cardiorenal;
    m.insulin_deficiency = req.insulin_deficiency();
    let a = &req.acute_clinical;
    let b = &req.biliary_and_hepatic_detox;
    let mut lung = opts.lung_circulation;
    let mut hepatic = opts.liver_coag_brain;
    lung.validate()?;
    hepatic.validate()?;
    lung.ards = lung.ards.max(a.viral_pneumonia_severity);
    lung.fio2 = lung.fio2.max(a.fio2_fraction);
    lung.sepsis = lung.sepsis.max(a.bacterial_sepsis_inoculum);
    let drug_start = |name: &str| {
        req.drugs
            .iter()
            .filter(|v| v.id == name && v.dose_scale > 0.)
            .map(onset)
            .min()
    };
    let hours = |h: f64| (h * 3.6e9).round() as u64;
    if apap.dose > 0. {
        hepatic.apap_dose_g = apap.dose;
        let (time, alcohol, flow) = episode.ok_or("missing hepatic exposure clock")?;
        hepatic.apap_at_h = time;
        hepatic.apap_host = Some((alcohol, flow));
        hepatic.nac_delay_h = apap.nac;
    }
    // An explicitly timed detox/transport assay owns the hepatic, plasma and
    // exported conjugate pools. Do not solve its duct again on the bus clock.
    if !b.hepatic_detox_enabled && b.active_transport().is_none() {
        hepatic.cbd_obstruction_frac = hepatic.cbd_obstruction_frac.max(b.common_duct_obstruction);
    }
    hepatic.portosystemic_shunt_frac = hepatic
        .portosystemic_shunt_frac
        .max(b.portosystemic_shunt_fraction);
    // An irreversible structural floor is not an acute change in synthesis.
    // Treating a save as the start of cirrhosis toggled the entire renal /
    // pulmonary loop. The clotting boundary consumes the observed structural
    // state on every call. Only an explicit functional insult belongs here.
    hepatic.validate()?;
    let stop = opts.gi_bleed_duration_h;
    if stop.is_some_and(|h| !h.is_finite() || h < 0.) {
        return Err("invalid GI bleed duration".into());
    }
    // Duration and delay inputs are relative to their own episode.
    // Catalog start_day uses the prescription clock. Never subtract the
    // patient's entire prior life from a new treatment window.
    let previous = req.checkpoint.as_ref().and_then(|c| c.stage1.as_ref())
        .map(|s| s.episodes).unwrap_or_default();
    let origin = |on: bool, prior: Option<u64>| -> Result<Option<u64>,String> {
        if prior.is_some_and(|us| us > start) { return Err("episode clock in the future".into()); }
        Ok(on.then_some(prior.unwrap_or(start)))
    };
    // Starting the coupled model after a healthy interval must not
    // pre-adapt renal feedback. Older saves used an implicit zero origin.
    let mut active_since = req.checkpoint.as_ref().and_then(|c| c.stage1.as_ref())
        .map_or(start, |_| previous.active_since.unwrap_or(0));
    if active_since > start { return Err("active clock in the future".into()); }
    let mut episodes = active::EpisodeOrigins {
        active_since: (active_since > 0).then_some(active_since),
        renal_treatment: previous.renal_treatment,
        renal_tgf_since: previous.renal_tgf_since,
        infection: origin(lung.sepsis > 0., previous.infection)?,
        withdrawal: origin(hepatic.gi_bleed_l_h > 0., previous.withdrawal)?,
        obstruction: origin(hepatic.cbd_obstruction_frac > 0., previous.obstruction)?,
        injury: origin(r.injury_severity > 0., previous.injury
            .or_else(|| req.checkpoint.as_ref().and_then(|c| c.pending_renal_origin_us)))?,
    };
    let infection_start = episodes.infection.unwrap_or(start);
    let abx = a.sepsis_antibiotic_delay_hours
        .map(|h| infection_start.saturating_add(hours(h)))
        .or_else(|| drug_start("broad_spectrum_antibiotic"));
    let stop = episodes.withdrawal.zip(stop).map(|(t,h)| t.saturating_add(hours(h)));
    let release = episodes.obstruction.zip(b.obstruction_release_min)
        .map(|(t,v)| t.saturating_add(hours(v / 60.)));

    let loss_active = !external_loss.is_empty();
    // An explicit withdrawal of an acute hepatic insult still needs the
    // native recovery kinetics. Do not orphan the previously committed stock.
    let recovering = req.checkpoint.as_ref().and_then(|c| c.continuation.as_ref())
        .is_some_and(|m| m.hepatic_recovery);
    let scheduled = (hepatic.apap_dose_g > 0.).then(|| hours(hepatic.apap_at_h));
    // Unused onset dates without an active drive are not liver interventions.
    // Normalize after validation and before choosing the coupled owner.
    if hepatic.apap_dose_g == 0. {
        hepatic.apap_at_h = 0.;
    }
    if hepatic.fibrosis_frac == 0. && hepatic.portosystemic_shunt_frac == 0. {
        hepatic.cirrhosis_at_h = 0.;
    }
    let mut other = hepatic;
    other.apap_at_h = 0.;
    other.apap_dose_g = 0.;
    other.nac_delay_h = None;
    other.apap_host = None;
    let only_bolus = other == Default::default() && !recovering && !loss_active;
    if scheduled.is_some_and(|t| t > end) { hepatic = other; }
    let liver_on = hepatic != Default::default() || recovering || loss_active;
    hepatic.debit_bicarbonate_on_bleed = true;
    let pulmonary = loss_active ||
        lung != Default::default() || hepatic.fibrosis_frac > 0. || hepatic.gi_bleed_l_h > 0.;
    // Selecting a controller is not a challenge. A synchronized oral
    // receipt is one, even if there is no other metabolic drive. Existing
    // full stage-1 saves still own their stocks through prior below.
    let linear = m.glucose_model == Some(crate::bus_metabolism_acidbase::GlucoseModel::TwoPoolLinear);
    let metabolic = intake.is_some() || if linear {
        meal.is_some() || (MetabolicDrive { glucose_model: None, ..m }) != MetabolicDrive::default()
    } else {
        m != MetabolicDrive::default()
    };
    let c = req.cardiovascular;
    let n = req.nephron_segments;
    let old = req.checkpoint.as_ref();
    let prior = old.and_then(|p| p.stage1.as_deref());
    let injury = old
        .and_then(|p| p.nephron_recovery)
        .map(|p| (p.insult, start.saturating_sub(p.elapsed_us)))
        .or_else(|| n.injury.map(|i| (i, start)));
    let cardiac = c.mitral_eroa_cm2 > 0.
        || c.contractility_scale != 1.
        || c.venous_recruitment_ml != 0.
        || c.aortic_eroa_cm2 > 0.;
    let affects =
        |d: &&LivingDrugInput| d.dose_scale > 0. && applies(&d.id, metabolic || linear) && onset(d) < end;
    let male = id == "male_ref";
    let stenosis =
        req.arterial_stenosis
            .renal_fraction(male, clinical.blood_viscosity_mpa_s, 5., 90.)
            < 1.;
    let catalog_metformin = req.drugs.iter().find(|d| {
        d.id == "metformin" && d.dose_scale > 0. && onset(d) < end
    });
    r.validate()?;
    // An unused timestamp must not enable a renal protocol.
    if r.injury_severity == 0. {
        r.injury_onset_h = 0.;
    }
    // A prescription by itself does not own the host. Preserve the
    // untreated mode up to the left edge of the first actual transfer.
    // Older saves may already own a ledger. Never discard those stocks.
    let entry = if prior.is_some_and(|p| p.haemorrhage.is_some()) {
        Some(start)
    } else {
        haemorrhage.and_then(|course| course.onset_through(end))
    };
    // Find the first actual intervention on this request. Cardiac
    // pulse timing remains anchored to prescription time throughout.
    // Future injury is only a date until the first affected interval.
    // Keep an untreated passive host passive, even at the exact edge.
    let renal_at = episodes.injury.map(|us| us.saturating_add(hours(r.injury_onset_h)));
    let background = CardiorenalDrive { injury_severity: 0., injury_onset_h: 0., ..r };
    let first = req.drugs.iter().filter(affects).map(onset)
        .chain(entry).chain(scheduled.filter(|&at| at <= end))
        .chain(renal_at.filter(|&at| at < end || (at == start && r.injury_onset_h == 0.))).min();
    let isolated = opts.maintenance_intake.is_none() && opts.finite_energy.is_none()
        && !metabolic
        && !pulmonary
        && !cardiac
        && !stenosis
        && prior.is_none_or(|x| x.duct_only || x.acid_only)
        && injury.is_none()
        && background == CardiorenalDrive::default()
        && (dt == 0 || (n.furosemide == 0. && n.sglt2_inhibitor == 0.));
    let mut now = start;
    let dormant = isolated && only_bolus && prior.is_none();
    if dormant {
        // A delayed metabolic exposure starts its own observation clock
        // whether or not there was a save immediately before the first dose.
        let Some(at) = first.into_iter().chain(catalog_metformin.map(onset)).min()
            else { return Ok(None); };
        now = start.max(at);
        active_since = now;
        episodes.active_since = (now > 0).then_some(now);
    }
    let acid_only = isolated && only_bolus
        && (catalog_metformin.is_some() || prior.is_some_and(|p| p.acid_only));
    let duct_only = isolated && !acid_only && !recovering
        && hepatic.necrosis_frac == 0. && hepatic.portosystemic_shunt_frac == 0.
        && (hepatic.cbd_obstruction_frac > 0. || prior.is_some_and(|p|p.duct_only));
    // Do not enroll an isolated acid or duct assay into tissue kinetics.
    if linear && (acid_only || duct_only) {
        m.glucose_model = None;
    }
    opts.metabolism.validate()?;
    if opts.probe {
        return Err("cannot mix a synthetic checkpoint with active loops".into());
    }
    if let Some(passive) = old.and_then(|p| p.conservation_bus.as_deref()) {
        // A valid old passive reference may start treatment today. Never
        // promote fixture stocks or combine two distinct clocks.
        crate::conservation_bus::run(id, start, 0, Some(&Default::default()), Some(passive))?;
        if prior.is_some() {
            return Err("duplicate conservation checkpoint".into());
        }
    }
    if injury.is_some() && r.injury_severity != 0. {
        return Err("duplicate nephron injury".into());
    }
    r.amiloride = r.amiloride.max(n.amiloride);
    r.furosemide = r.furosemide.max(n.furosemide);
    r.empagliflozin = r.empagliflozin.max(n.sglt2_inhibitor);
    let prescription_entry = start;
    let start = now;
    let daily_work=daily.map(|clock|clock.knots(start,end,req.autonomic.elapsed_min));
    // work_samples starts at offset zero. Keep its original host epoch
    // across restarts, and never apply its heat to a daily schedule.
    let thermal = work_heat.filter(|_| daily.is_none()).zip(work.first());
    let heat_at = |knot: &WorkKnot| thermal.map_or_else(Default::default,
        |(trace, first)| trace.at(knot.at - first.at));
    let work=daily_work.as_deref().unwrap_or(work);
    let (phase_advance_min, mel_amp_rel) = circadian_age;
    let circ_key = daily.map_or_else(String::new, |c| c.schedule_key());
    let sample_clock = |at: u64| {
        daily.map_or_else(crate::circadian_endocrine::ClockSample::default, |c| {
            c.circadian_sample(at, phase_advance_min, mel_amp_rel)
        })
    };
    let circadian_input = Some(active::CircadianInput {
        sample_at: &sample_clock,
        key_tag: &circ_key,
        has_daily_schedule: daily.is_some_and(|clock| !clock.rested_meal()),
    });
    let subject = Subject::parse(id)?;
    let autonomic_ctx = autonomic::AutonomicContext {
        is_male: male,
        host_beta_blocker_occ: 0.,
        host_acei_occ: 0.,
        // Anchor the pressure-volume beat before the acute gas insult.
        // The lung owner applies HPV and baroreflex to this beat. Using
        // the pre-bus ARDS nadir here would recruit compensation twice.
        host_pao2_mmhg: if pulmonary { 95. } else { clinical.pao2_mmhg },
        age_brs_scale: 1.,
        age_hr_max_bpm: None,
    };
    let viscosity = clinical.blood_viscosity_mpa_s;
    let met_rate_at = |at: u64| {
        if beta::autonomic_owns_met(req) {
            1.
        } else {
            metoprolol_rate(at)
        }
    };
    let seeds = crate::cardiovascular::RateSeeds::default();
    let pump_from = |reflex: &autonomic::AutonomicOutput, c, at, lv: f64, rate: f64, freeze: bool| {
        // Resolve acute deviations around the reference afterload. Chronic
        // hypertension already reduces host capacity through nephron loss.
        let beat = crate::cardiovascular::evaluate_pump::<true>(
            Some(&seeds),
            autonomic::postural_preload(c, reflex, daily.is_some(), male),
            male,
            reflex,
            lv / 60.,
            at,
            1.,
            rate,
            if freeze { 0. } else { 1. },
        );
        let pv = &beat.0;
        let pump = Pump {
            // A manual tilt can occupy venous capacitance during withdrawal
            // too. Leave all other independent pump observations unchanged.
            dependent_fraction: if reflex.pooled_venous_ml <= 0. {
                None
            } else if daily.is_some() {
                Some(active::VenousPool::Daily(
                    reflex.pooled_venous_ml / autonomic::venous_reservoir_ml(male),
                ))
            } else {
                haemorrhage.map(|_| {
                    let skin = reflex.pooled_venous_ml - reflex.tilt_pool_ml;
                    if reflex.tilt_pool_ml > 0. {
                        let systemic = 72. * if male { 1. } else { 0.794 };
                        active::VenousPool::Tilt {
                            displaced_ml: autonomic::manual_displacement_ml(c, reflex, male)
                                + (skin / 120.).min(6.) * systemic,
                        }
                    } else {
                        active::VenousPool::Manual { pooled_ml: skin }
                    }
                })
            },
            map: pv.map_mmhg,
            cvp: pv.mean_ra_mmhg,
            la: pv.mean_la_pulmonary_venous_mmhg,
            co: pv.forward_co_l_min,
            pa: pv.pulmonary_arterial_mean_mmhg,
            hr: pv.hr_bpm,
            conductance: req.arterial_stenosis.renal_fraction(
                male,
                viscosity,
                pv.forward_co_l_min,
                pv.map_mmhg,
            ),
        };
        (beat, pump)
    };
    let pump_reflex = if daily.is_some() && timed.is_none() {
        autonomic::for_daily_pump
    } else {
        autonomic::for_pump
    };
    let reflex_at = |input: &autonomic::AutonomicInput, ace: f64| {
        if ace <= input.ace_inhibition_fraction {
            return pump_reflex(input, autonomic_ctx);
        }
        let mut coupled = input.clone();
        coupled.ace_inhibition_fraction = ace;
        pump_reflex(&coupled, autonomic_ctx)
    };
    let resolve = |input: &autonomic::AutonomicInput, mut c: crate::cardiovascular::Input, at, lv: f64, ace: f64| -> Result<_, String> {
        // A timed sample already combines the manual and catalog
        // occupancies at this knot. Use it for contractile recruitment
        // as well as rate, including each trial of the filtration solve.
        if input.exercise_drive > 0. || c.thermal.vo2_reserve_frac > 0. {
            c.thermal.beta_block = input.beta1_blockade_occ;
        }
        let reflex = reflex_at(input, ace);
        let (beat, pump) = pump_from(&reflex, c, at, lv, met_rate_at(at), input.freeze_baroreflex);
        Ok((beat, pump, reflex.hr_bpm))
    };
    // Hoist the loop-invariant resting autonomic evaluation and reuse Pump
    // across piecewise-constant lv_history edges within this single call.
    // clock_us affects only beat.0.phase, never any field of Pump.
    let end_ace = ace_target(req, end);
    let mut terminal = req.autonomic.clone();
    if let Some(clock)=daily {terminal.daily_posture(clock.posture(end));}
    let base_reflex = reflex_at(&terminal, end_ace);
    let end_lv = lv_history.at(end);
    let end_rate = met_rate_at(end);
    let (mut beat, pump) = pump_from(
        &base_reflex, c, end, end_lv, end_rate, req.autonomic.freeze_baroreflex,
    );
    let mut held_pump = ((end_lv.to_bits(), end_rate.to_bits(), end_ace.to_bits()), pump);
    let observe_beta = req.drugs.iter().any(|v| v.dose_scale > 0. && onset(v) < end
        && pk_barrier::BETA_IDS.contains(&v.id.as_str()));
    let manual_effort = daily.is_none() && !req.systemic_homeostasis_t2.heat_loss.pump_challenge()
        && req.autonomic.exercise_drive > 0.;
    let mut edges = vec![end];
    if let Some(at) = innate.and_then(|c| c.therapy_edge()).filter(|&at| start < at && at < end) {
        edges.push(at);
    }
    if let Some(day)=intake {
        // The intake producer still records the initial fast for saved
        // keys. Its acute edges remain mandatory on the uniform grid.
        debug_assert!(day.acute_onset >= day.quiet_until || day.acute_onset >= end
            || day.edges.binary_search(&day.acute_onset).is_ok());
        edges.extend(day.edges.iter().copied().filter(|&t| start<t && t<end));
    }
    if observe_beta && (manual_effort || !work.is_empty()) {
        // beta::at uses a strict positive age. At zero the prescription
        // is still absent. Preserve that first microsecond even if the
        // next observation would otherwise be an entire hour away.
        edges.extend(req.drugs.iter().filter(|v| v.dose_scale > 0.
            && pk_barrier::BETA_IDS.contains(&v.id.as_str()))
            .map(|v| onset(v).max(1)).filter(|&t| start < t && t < end));
    }
    if let Some(t) = drink.map(|d| d.first_us).filter(|t| start < *t && *t < end) {
        edges.push(t);
    }
    edges.extend(work.iter().map(|k| k.at).filter(|&t| start < t && t < end));
    // A change in pedalling need not coincide with a change in oxygen
    // uptake. In particular, preserve the exact stop of a short effort.
    edges.extend(bouts.iter().flat_map(|&(a, b, _)| [a, b]).filter(|&t| start < t && t < end));
    if let Some(at) = scheduled.filter(|&at| at > start && at < end) {
        edges.push(at);
    }
    for &(a,b,_) in external_loss {
        edges.extend([a,b].into_iter().filter(|&t| start < t && t < end));
    }
    // Commit up to each infarct/recovery edge under the preceding pump.
    edges.extend(lv_history.knots.iter().map(|k| k.0).filter(|&t| t > start && t < end));
    edges.extend(
        req.drugs
            .iter()
            .filter(affects)
            .map(onset)
            .filter(|&t| t > start),
    );
    // A zero-duration comparison on a pre-existing active state samples
    // the supplied law on that state's clock (the fixed-substrate assay).
    // A new advancing exposure instead starts at admission. Never backdate
    // a scheduled injury over the patient's healthy history.
    let counterfactual = dt == 0 && prior.is_some() && previous.injury.is_none();
    let injury_origin = if counterfactual { 0 } else { episodes.injury.unwrap_or(0) };
    let insult = injury_origin.saturating_add(hours(r.injury_onset_h));
    if r.injury_severity > 0. && insult > start && insult < end {
        edges.push(insult)
    }
    for edge in [abx.filter(|_| lung.sepsis > 0.), stop, release]
        .into_iter()
        .flatten()
    {
        if edge > start && edge < end {
            edges.push(edge)
        }
    }
    // Albuterol has a fast uptake limb and a slower washout. Sampling
    // is relative to dose onset, never relative to a save or the next UI
    // frame. Sample the slower thyroid and adrenal axes on the hour.
    let inhaler = drug_start("albuterol");
    // Match Sites::metoprolol's prescription timestamp. The existing
    // effect-site response owns actual administrations and PK history.
    let met_start = if beta::autonomic_owns_met(req) {
        None
    } else {
        req.drugs.iter().find(|d| d.id == "metoprolol" && d.dose_scale > 0.)
            .map(|d| (d.start_day * DAY).round_ties_even() as u64)
    };
    if timed.is_some() {
        let mut t = start;
        while t < end {
            let (_, _, next) = pump_knot(t, inhaler, met_start);
            if next < end {
                edges.push(next);
            }
            t = next;
        }
    }
    let metformin = catalog_metformin;
    if let Some(t) = metformin.map(onset).filter(|&t| t > start) {
        edges.push(t);
    }
    // An explicitly indexed collection overrides structural filtration.
    let indexed = req.excretion.renal().and_then(|v| v.indexed_gfr);
    let varying = indexed.is_none() && !renal_history.samples.is_empty();
    if varying {
        edges.extend(renal_history.samples.iter().map(|k| k.0).filter(|&t| t > start && t < end));
    }
    if let Some(at) = entry.filter(|&at| now < at && at < end) {
        edges.push(at);
    }
    if let Some(stop) = meal.map(|m| m.end_us()).filter(|&at| now < at && at < end) {
        edges.push(stop);
    }
    edges.retain(|&t| t > now || t == end);
    edges.sort_unstable();
    edges.dedup();
    // Recreate age at each absolute grid point. A moving end-of-request
    // age is not a change of treatment or a reason to re-anchor a preview.
    let age_origin = (indexed.is_none() && req.ageing_senescence.enabled).then(|| {
        old.map_or(req.ageing_senescence.baseline_age_years, |p| {
            p.ageing_v2.as_ref().map_or_else(
                || p.age_years - prescription_entry as f64 / DAY / 365.25,
                |a| a.age_origin_years,
            )
        })
    });
    let age_ratio = age_origin.map_or(1., |origin| {
        crate::ageing_senescence::gfr_rel_ratio(
            (origin + end as f64 / DAY / 365.25).min(100.),
            male,
        )
    });
    let capacity = indexed.map_or(clinical.gfr_ml_min / age_ratio, |g| {
        g.ml_min_per_1_73m2 * g.bsa_m2 / 1.73
    }) / 105.;
    let capacity = if (capacity - 1.).abs() <= 4. * f64::EPSILON {
        1.
    } else {
        capacity
    };
    let metformin_pk = |gfr: f64, drug: &LivingDrugInput| -> Result<active::Metformin, String> {
        let mut host = *clinical;
        host.gfr_ml_min = gfr;
        host.cl_renal_scale = 1.;
        let pk = pk_barrier::evaluate_catalog_drug_pk_pd_with_fg(
            "metformin", drug.dose_scale, "liver", &host, &req.pharmacogenomics, 0., 1., gut_fp,
        )?.ok_or("missing metformin PK")?;
        let bp = pk_barrier::lookup_drug_biophysics("metformin").ok_or("missing metformin")?;
        let renal = bp.f_renal * bp.cl_total_healthy_ml_min;
        Ok(active::Metformin {
            start_day: drug.start_day,
            input: pk.cu_plasma_um * pk.cl_patient_ml_min,
            nonrenal_ml_min: pk.cl_patient_ml_min - renal,
            renal_ml_min: renal,
        })
    };
    // The inhaler and mechanical load have independent sample clocks.
    // A zero-time read at a knot retains the preceding protocol.
    // Zero reads use the preceding drive at the observation itself.
    // Reconstructing an older partial tick still starts on its left edge.
    let work_at = |at: u64| work[..work.partition_point(|k|
        k.at < at || ((dt != 0 || at < end) && k.at == at)
    )].last();
    // Point observations use the instantaneous pump, just like the public
    // endpoint. Do not feed that pulse back over a completed flow interval.
    // A rate-only metoprolol pulse has no renal occupancy feedback. Keep
    // the instantaneous sample clock for all genuine coupled exposures.
    let coupled_beta = |at| beta::autonomic_owns_met(req) || req.drugs.iter().any(|v|
        v.dose_scale > 0. && onset(v) < at && (v.id == "albuterol"
            || (v.id != "metoprolol" && pk_barrier::BETA_IDS.contains(&v.id.as_str()))));
    let feedback_at = |at: u64, mut d: Drive, snap: crate::conservation_bus::CompartmentSnapshot, transfer: bool| {
        let sample = timed.ok_or("missing timed observation")?;
        let beta_here = observe_beta && req.drugs.iter().any(|v| v.dose_scale > 0.
            && onset(v) < at && pk_barrier::BETA_IDS.contains(&v.id.as_str()));
        let mut observe = |filtration| -> Result<f64, String> {
            let (mut a, mut cv, gfr) = sample(at, filtration)?;
            cv.thermal = c.thermal;
            if let Some(knot) = work_at(at) {
                cv.thermal.vo2_reserve_frac = knot.reserve;
                a.exercise_drive = knot.exercise_drive;
                a.exercise_heat = heat_at(knot);
                if let Some(clock)=daily {a.daily_posture(clock.held_pose(at));}
            } else {
                a.exercise_drive = a.exercise_drive.max(req.autonomic.exercise_drive);
            }
            let lv = if transfer { lv_history.held_at(at) } else { lv_history.at(at) };
            d.pump = resolve(&a, cv, at, lv, d.renal.lisinopril)?.1;
            if let Some(w) = &mut d.haemorrhage {
                w.beta_block = a.beta1_blockade_occ;
            }
            d.capacity = if transfer {
                d.capacity
            } else if indexed.is_some() {
                capacity
            } else if varying && clinical.gfr_ml_min > 0. {
                let structural = renal_history.at(at).ok_or("missing renal observation")?;
                gfr / (105. * age_ratio) * (structural / clinical.gfr_ml_min) * clinical.thyroid_turnover
            } else { gfr / (105. * age_ratio) };
            Ok(d.project(snap)?.0.derived.gfr_ml_min)
        };
        let seed = observe(None)?;
        let gfr = if beta_here && coupled_beta(at) {
            beta_gfr_root(seed, |gfr| observe(Some(gfr)))?
        } else { seed };
        Ok::<_, String>((gfr, d.pump))
    };
    let iron_at = |at, d, snap| feedback_at(at, d, snap, false).map(|x| x.0);
    let perfusion_at = |at, d, snap| feedback_at(at, d, snap, true).map(|x| x.1);
    let mut solved: Option<(Outcome, Saved)> = None;
    let mut interior = active::IntervalKey::default();
    // Keep the same filtration history across a later drug onset, whether
    // it was already scheduled or first prescribed after a checkpoint.
    if intake.is_some() && !acid_only && !duct_only {
        interior.track_filtration(prior, start)?;
    }
    let mut iron_samples = Vec::new();
    // An isolated healthy or acid-only prelude owns the left side of
    // its last unfinished iron interval, even across an intervention.
    let iron_tick = crate::iron_heme::flux::TICK;
    let active_entry = if acid_only || duct_only {
        first.map_or(start, |t| t.clamp(start, end))
    } else { start };
    if active_entry > prescription_entry {
        let until = active_entry.div_ceil(iron_tick) * iron_tick;
        iron_samples.push((prescription_entry, until, clinical.gfr_ml_min));
        if let Some(runs) = growth.as_deref_mut() {
            let baseline = active::RenalSample { gfr_ml_min: clinical.gfr_ml_min, albumin_ratio: 1. };
            runs.push((prescription_entry, until, baseline));
        }
    }
    // Clock phase (offset from elapsed time) is invariant across activity edges.
    let prepared = super::hematopoiesis::Prepared::new(
        req, super::hematopoiesis::phase(daily, now), prior.and_then(|p| p.marrow.as_deref()),
    );
    if daily.is_some() && timed.is_none() {
        daily_pumps.basis = Some((req.autonomic.clone(), autonomic_ctx));
    }
    let posture_pumps = &mut daily_pumps.holds;
    let mut edges = edges.into_iter().peekable();
    let mut holds: Vec<active::WorkHold> = Vec::new();
    while let Some(mut until) = edges.next() {
        let final_edge = edges.peek().is_none();
        let haemorrhage = haemorrhage.filter(|_| entry.is_some_and(|at| at <= now));
        let acid_only = acid_only && first.is_none_or(|at| now < at);
        let duct_only = duct_only && first.is_none_or(|at| now < at);
        let pending_bolus = scheduled.is_some_and(|t| now < t);
        let mut h = if pending_bolus { other } else { hepatic };
        h.debit_bicarbonate_on_bleed = true;
        // The liver loop owns the common whole-blood boundary (cells,
        // plasma, protein and ions). The two inflow protocols are exclusive.
        if loss_active {
            // On a zero read the external course ends at the observation
            // itself. Use the last represented rate for the protocol key,
            // so an unfinished cell keeps its left anchor. No flux is booked.
            let at = if dt == 0 { now.saturating_sub(1) } else { now };
            let i = external_loss.partition_point(|&(_,stop,_)| stop <= at);
            h.gi_bleed_l_h = external_loss.get(i)
                .filter(|&&(t,_,_)| t <= at).map_or(0., |x| x.2);
        }
        if stop.is_some_and(|t| now >= t) {
            h.gi_bleed_l_h = 0.;
        }
        if release.is_some_and(|t| now >= t) {
            h.cbd_obstruction_frac = 0.;
        }
        let mut l = lung;
        if let Some(at) = abx.filter(|t| now >= *t) {
            // The residual inflammatory drive depends on time untreated.
            // Resistance and contractility themselves relax from the event anchor.
            l.sepsis *= 1. - (-(at.saturating_sub(infection_start) as f64) / (12. * 3.6e9)).exp();
        }
        let load = work_at(now);
        // Use the prescription edge, even inside a slower cardiac hold.
        let ace = if until == end { end_ace } else { ace_target(req, until) };
        let mut tilt = Vec::new();
        let mut scheduled_pump = |knot: &WorkKnot, lv: f64, tilt: &mut Vec<(u64, Pump)>| {
            let solve_hold = |pose| -> Result<(Pump, f64), String> {
                let mut a = req.autonomic.clone();
                let mut cv = c;
                a.exercise_drive = knot.exercise_drive;
                a.exercise_heat = heat_at(knot);
                if let Some(p) = pose { a.daily_posture(p); }
                a.elapsed_min = knot.minutes;
                cv.thermal.vo2_reserve_frac = knot.reserve;
                let (_, pump, sinus) = resolve(&a, cv, knot.at, lv, ace)?;
                Ok((pump, sinus))
            };
            // Only the untimed branch has fixed autonomic inputs. Include
            // every variable drive, even on two visits to the same posture.
            if let Some(clock) = daily {
                let mut for_pose = |(angle, muscle): (f64, f64)| -> Result<Pump, String> {
                    let key = (clock.state_index(knot.at), angle.to_bits(), muscle.to_bits(),
                        knot.reserve.to_bits(), knot.exercise_drive.to_bits(), knot.minutes.to_bits(),
                        lv.to_bits(), met_rate_at(knot.at).to_bits(), ace.to_bits());
                    Ok(match posture_pumps.entry(key) {
                        std::collections::hash_map::Entry::Occupied(e) => e.get().0,
                        std::collections::hash_map::Entry::Vacant(e) =>
                            e.insert(solve_hold(Some((angle, muscle)))?).0,
                    })
                };
                for (until, pose) in clock.tilt_holds(knot.at) {
                    tilt.push((until, for_pose(pose)?));
                }
                for_pose(clock.target(knot.at))
            } else { Ok(solve_hold(None)?.0) }
        };
        let (forcing, scale) = if let Some(sample) = timed {
            let left = if dt == 0 && load.is_some() { now.saturating_sub(1) } else { now };
            let (t, rate_at, _) = pump_knot(left, inhaler, met_start);
            // A dose can start within an hourly hold. Sample at real
            // workload changes once the antagonist has started, never
            // at an arbitrary checkpoint or a terminal observation.
            let t = if let Some(k) = load.filter(|k| observe_beta && k.at > t
                && req.drugs.iter().any(|v| v.dose_scale > 0. && onset(v) < k.at
                    && pk_barrier::BETA_IDS.contains(&v.id.as_str()))) {
                k.at
            } else { t };
            let (mut a, mut cv, gfr) = sample(t, None)?;
            cv.thermal = c.thermal;
            if let Some(knot) = load {
                // Sample the treatment at its own knot, but never apply the
                // endpoint workload backwards over the inhaler interval.
                cv.thermal.vo2_reserve_frac = knot.reserve;
                a.exercise_drive = knot.exercise_drive;
                a.exercise_heat = heat_at(knot);
                a.elapsed_min = knot.minutes;
                if let Some(clock) = daily {
                    for (until, pose) in clock.tilt_holds(knot.at) {
                        a.daily_posture(pose);
                        tilt.push((until, resolve(&a, cv, rate_at, lv_history.held_at(now), ace)?.1));
                    }
                    a.daily_posture(clock.target(knot.at));
                }
            } else {
                a.exercise_drive = a.exercise_drive.max(req.autonomic.exercise_drive);
            }
            let factor = if indexed.is_some() { capacity } else { gfr / (105. * age_ratio) };
            (resolve(&a, cv, rate_at, lv_history.held_at(now), ace)?.1, factor)
        } else if let Some(knot) = load {
            // Hold the sampled drive across a fractional save so the bus can
            // replay its unfinished step under exactly the same protocol key.
            let lv = lv_history.held_at(now);
            let held = scheduled_pump(knot, lv, &mut tilt)?;
            (held, capacity)
        } else if !lv_history.knots.is_empty() || ace != end_ace {
            let lv = lv_history.held_at(now);
            let rate = met_rate_at(now);
            let key = (lv.to_bits(), rate.to_bits(), ace.to_bits());
            if held_pump.0 != key {
                let prior_reflex;
                let reflex = if ace == end_ace { &base_reflex } else {
                    prior_reflex = reflex_at(&req.autonomic, ace);
                    &prior_reflex
                };
                held_pump = (
                    key,
                    pump_from(reflex, c, now, lv, rate, req.autonomic.freeze_baroreflex).1,
                );
            }
            (held_pump.1, capacity)
        } else {
            (pump, capacity)
        };
        let scale = if varying {
            let gfr = renal_history.at(now).ok_or("missing structural renal sample")?;
            let factor = if timed.is_some() && clinical.gfr_ml_min > 0. {
                scale * (gfr / clinical.gfr_ml_min) * clinical.thyroid_turnover
            } else { gfr / age_ratio / 105. };
            if (factor - 1.).abs() <= 4. * f64::EPSILON { 1. } else { factor }
        } else { scale };
        let mut metabolism = m;
        if let Some(day) = intake {
            metabolism.fasting = day.fasting_at(if dt==0 { now.saturating_sub(1) } else {now});
        }
        if !acid_only && !duct_only {
            // Hold the prescribed contraction over this interval only.
            // The metabolic module owns both glycogen stores, lactate and
            // the buffer. GI supplies exogenous receipts, never a second
            // glucose disposal or a second debit of muscle glycogen.
            let at = if dt == 0 { now.saturating_sub(1) } else { now };
            if !bouts.is_empty() {
                let i = bouts.partition_point(|&(_, stop, _)| stop <= at);
                metabolism.exercise = bouts.get(i).filter(|&&(t, _, _)| t <= at)
                    .map_or(0., |&(_, _, effort)| effort);
            } else if req.gi_transit.elapsed_minutes.is_none() && req.gi_transit.exercise_pct_vo2max > 0. {
                metabolism.exercise = req.gi_transit.exercise_reserve();
            } else if let Some(clock) = daily.filter(|_| m.exercise == 0.) {
                metabolism.exercise = clock.contraction(at);
            }
        }
        // Use equation inputs only, never a future terminal mineral sample.
        let bone = &req.bone_mineral;
        let gate = bone.renal_challenge;
        r.mineral_signals = crate::bus_mineral_electrolytes::Signals {
            fasting: metabolism.fasting,
            phpt: bone.primary_hyperparathyroidism_severity,
            d_deficit: bone.vitamin_d_deficiency_severity,
            kl_loss: 1. - req.excretion.renal().map_or(1., |v|v.kl_activity)
                * gate.renal_membrane_klotho_competence,
            tubular_loss: gate.direct_tubular_loss_01,
            fgf_excess: gate.intact_fgf23_excess_01,
            casr: f64::from(bone.casr_shift.unwrap_or(0)),
            null_1alpha: bone.cyp27b1_null,
        };
        let mut d = Drive {
            innate,
            haemorrhage: haemorrhage.map(|course| active::Withdrawal {
                course,
                frozen: req.autonomic.freeze_baroreflex,
                beta_block: req.autonomic.beta1_blockade_occ,
            }),
            duct_only,
            acid_only,
            pulmonary: (pulmonary || (!acid_only && forcing.la > 18.)).then_some(l),
            hepatic: ((liver_on && !(only_bolus && pending_bolus)) || duct_only).then_some(h),
            pump: forcing,
            track_sepsis: lung.sepsis > 0.,
            finite_energy: opts.finite_energy,
            maintenance_intake: if intake.is_some() {
                Some(crate::conservation_bus::MaintenanceIntake::NoWaterOrSalts)
            } else { opts.maintenance_intake },
            suppress_dilution: !acid_only && !duct_only
                && !req.systemic_homeostasis_t2.heat_loss.adh_effector_enabled
                && drink.is_some_and(|trace| now >= trace.first_us),
            metformin: metformin.filter(|drug| onset(drug) <= now)
                .map(|drug| metformin_pk(scale * 105., drug)).transpose()?,
            renal: CardiorenalDrive {
                oral_law: drink.filter(|trace| now >= trace.first_us).map(|t| t.law).unwrap_or_default(),
                ..r
            },
            metabolism,
            ventilation: m.insulin_deficiency > 0. || metabolism.fasting,
            // A prescribed effort alone is not an oxygen measurement.
            // Only synchronized cycling supplies the matching thermal knot.
            cycling_reserve: load.filter(|k| !bouts.is_empty() && !acid_only && !duct_only
                && (metabolism.exercise > 0. || k.reserve > 0.)).map(|k| k.reserve),
            work_respiration: false,
            daily_fast: intake.is_some() && metabolism.fasting,
            injury,
            treatment_start_us: active_since,
            tgf_start_us: None,
            capacity: scale,
            age_origin,
        };
        let mut starts = [now; 6];
        for drug in req.drugs.iter().filter(affects).filter(|a| onset(a) <= now) {
            // Dose scales map to fractional transporter inhibition. Alternative
            // spellings of the same challenge never add a second exposure.
            let x = drug.dose_scale;
            let block = |k: f64| x / (x + k);
            let k = &mut d.renal;
            let (index, site, dose) = match drug.id.as_str() {
                "lisinopril" => (0, &mut k.lisinopril, ace),
                "empagliflozin" => (1, &mut k.empagliflozin, block(1. / 9.)),
                "furosemide" => (2, &mut k.furosemide, block(1. / 9.)),
                "diclofenac" => (3, &mut k.diclofenac, block(0.4)),
                "spironolactone" => (4, &mut k.spironolactone, block(1. / 3.)),
                "insulin" => {
                    let unit = if linear {
                        crate::bus_metabolism_acidbase::fed::catalog_insulin_pmol_h(
                            if male { Subject::MaleRef } else { Subject::FemaleRef }
                        )
                    } else {
                        900. // Preserve reduced and original two_pool protocol units.
                    };
                    d.metabolism.insulin_infusion_pmol_h += unit * x;
                    continue;
                }
                _ => continue,
            };
            *site = site.max(dose);
            starts[index] = starts[index].min(onset(drug));
        }
        episodes.renal_edge(now, &d.renal, starts)?;
        if let Some((_, at)) = episodes.renal_treatment {
            d.treatment_start_us = at;
            d.tgf_start_us = episodes.renal_tgf_since;
        }
        // A real forcing boundary must have a different continuation
        // key. Otherwise resuming a clipped step can cross the onset.
        if r.injury_severity > 0. {
            if now < insult {
                d.renal.injury_severity = 0.;
                d.renal.injury_onset_h = 0.;
            } else {
                d.renal.injury_onset_h = insult as f64 / 3.6e9;
            }
        }
        let entry = solved.as_ref().map(|a| &a.1).or(prior);
        let observer = timed.map(|_| &iron_at as &active::IronObserver<'_>);
        let changing = varying || (!lv_history.knots.is_empty() && lv_history.hold.is_none());
        let trace_meal = meal.filter(|m| now < m.end_us());
        // A changed antagonist schedule can share the old nominal pump
        // pressure, especially during loading. Include dose and origin in
        // the unfinished cell's protocol. Future prescriptions stay inert.
        let binding_key = if timed.is_some() && observe_beta && coupled_beta(now.saturating_add(1)) && !acid_only && !duct_only
            && (manual_effort || load.is_some_and(|k| k.exercise_drive > 0.)) {
            let mut doses: Vec<_> = req.drugs.iter().filter(|v| v.dose_scale > 0.
                && pk_barrier::BETA_IDS.contains(&v.id.as_str()) && onset(v).max(1) <= now)
                .map(|v| (v.id.as_str(), v.dose_scale.to_bits(), onset(v))).collect();
            doses.sort_unstable();
            if doses.is_empty() { None } else {
                Some(serde_json::to_string(&doses).map_err(|e| e.to_string())?)
            }
        } else { None };
        let pressure = binding_key.as_deref().map(|key|
            active::PressureFeedback { key, resolve: &perfusion_at });
        // A local low-flow challenge is sensitive to changing blood
        // composition even without the pulmonary gas owner.
        let local_flow = b.portosystemic_shunt_fraction > 0. || b.hepatic_arterial_flow_scale != 1.;
        let record_lobule = lobule.is_some() && !acid_only && !duct_only
            && (d.pulmonary.is_some() || local_flow);
        // Coalesce only complete internal workload changes.
        // Meal, therapy, external, and final (possibly clipped) boundaries
        // still go through the ordinary checkpoint path.
        holds.clear();
        if let (Some(clock), Some(day)) = (daily, intake) {
            if !final_edge && now % active::TICK == 0
                && entry.is_none_or(|cp| cp.closed_work_cell(now))
                && !changing && timed.is_none() && req.drugs.is_empty() && lv_history.knots.is_empty()
                && !acid_only && !duct_only && !pulmonary && !liver_on && !loss_active
                && d.pulmonary.is_none() && d.hepatic.is_none() && d.innate.is_none()
                && d.haemorrhage.is_none() && d.injury.is_none() && d.renal.injury_severity == 0.
                && trace_meal.is_none() && drink.is_none() && bouts.is_empty()
                && req.gi_transit.exercise_pct_vo2max == 0. && m.exercise == 0.
                && !record_lobule && d.cycling_reserve.is_none()
            {
                while let Some(&stop) = edges.peek() {
                    if stop == end
                        || day.edges.binary_search(&until).is_ok()
                        || day.fasting_at(until) != d.metabolism.fasting { break; }
                    let Some(knot) = work_at(until).filter(|k| k.at == until) else { break };
                    let mut transition = Vec::new();
                    let next = scheduled_pump(knot, lv_history.held_at(until), &mut transition)?;
                    // Two successive posture names may describe one
                    // identical pump (sleep to lying). Leave key equality
                    // and its cumulative urine integral to normal replay.
                    let previous = holds.last().map_or(d.pump, |h| h.pump);
                    if next.la > 18. || next == previous { break; }
                    holds.push(active::WorkHold { at: until, pump: next,
                        exercise: clock.contraction(until), tilt: transition });
                    until = stop;
                    edges.next();
                }
            }
        }
        let check_energy = |at, snap: &crate::conservation_bus::CompartmentSnapshot| {
            if let (Some(day), Some(clock)) = (intake, daily) {
                day.energy(clock, at, snap, false)?;
            }
            Ok(())
        };
        let entry_iron_needed = now == prescription_entry || now % iron_tick == 0;
        let hematopoiesis = Some(&prepared);
        let (mut out, mut save) = if growth.is_some() || blood.is_some() || record_lobule || drink.is_some() || pressure.is_some() || intake.is_some() {
            let record_growth = growth.is_some();
            let mut emit = |run: active::SampleRun| {
                if run.0 == prescription_entry || run.0 % iron_tick == 0 {
                    if let Some(runs) = growth.as_deref_mut() { runs.push(run); }
                }
            };
            let record_blood = blood.is_some() && d.track_sepsis;
            let mut observe_blood = |at: u64, stocks: &crate::conservation_bus::CompartmentState| {
                if let Some(f) = blood.as_deref_mut() { f(at, stocks); }
            };
            active::advance_with_binding(subject, now, until - now, opts.order, d, entry,
                observer, changing, trace_meal, if record_growth {Some(&mut emit)} else {None},
                if record_blood {Some(&mut observe_blood)} else {None},
                if record_lobule {lobule.as_deref_mut()} else {None}, drink, pressure, intake, circadian_input, &mut interior, final_edge, fluid, hematopoiesis, &tilt, entry_iron_needed, &holds, &check_energy, solved.as_ref().map(|v| &v.0), oxygen)
        } else {
            active::advance_with_binding(subject, now, until - now, opts.order, d, entry,
                observer, changing, trace_meal, None, None, None, None, None, None, circadian_input, &mut interior, final_edge, fluid, hematopoiesis, &tilt, entry_iron_needed, &holds, &check_energy, solved.as_ref().map(|v| &v.0), oxygen)
        }?;
        // Project the observation-time pulse without rewriting any stock
        // or making this fractional point a new integrator origin.
        if (varying || timed.is_some() || !work.is_empty() || !lv_history.knots.is_empty()) && until == end {
            d.pump = pump;
            // The observation-time withdrawal reflex needs the same
            // undisturbed circadian beat as its non-bleeding twin.
            if daily.is_some() && d.haemorrhage.is_some() {
                let (svr, hr) = out.circadian_endocrine.autonomic_dip();
                if svr != 0. || hr != 0. {
                    let mut a = terminal.clone();
                    a.circadian_svr_log_delta = svr;
                    a.circadian_hr_delta_bpm = hr;
                    (beat, d.pump, _) = resolve(&a, c, end, end_lv, end_ace)?;
                }
            }
            d.capacity = capacity;
            (out.snapshot, out.renal) = d.project(out.snapshot)?;
            // Close the endpoint GFR -> antagonist -> pump feedback without
            // charging a second dose, water flux or integration interval.
            if let Some(sample) = timed.filter(|_| observe_beta && !acid_only && !duct_only) {
                let fixed = out.snapshot;
                let mut sample_root = |gfr| -> Result<f64, String> {
                    let (mut a, mut cv, _) = sample(end, Some(gfr))?;
                    cv.thermal = c.thermal;
                    a.exercise_heat = req.autonomic.exercise_heat;
                    a.exercise_drive = a.exercise_drive.max(req.autonomic.exercise_drive);
                    if let Some(clock)=daily {a.daily_posture(clock.posture(end));}
                    if let Some(w) = &mut d.haemorrhage {
                        w.beta_block = a.beta1_blockade_occ;
                        if daily.is_some() {
                            (a.circadian_svr_log_delta, a.circadian_hr_delta_bpm) =
                                out.circadian_endocrine.autonomic_dip();
                        }
                    }
                    (beat, d.pump, _) = resolve(&a, cv, end, lv_history.at(end), end_ace)?;
                    (out.snapshot, out.renal) = d.project(fixed)?;
                    Ok(out.snapshot.pk.gfr_ml_min)
                };
                if coupled_beta(end) {
                    beta_gfr_root(fixed.pk.gfr_ml_min, sample_root)?;
                } else {
                    sample_root(fixed.pk.gfr_ml_min)?;
                }
            }
            if let Some(window) = &mut out.sepsis {
                window.observe(until, &out.snapshot);
            }
        }
        if let (Some(day),Some(clock))=(intake,daily) {
            // A later meal cannot fund an earlier exhausted reserve.
            day.energy(clock,until,&out.snapshot,false)?;
        }
        if let Some((a, old)) = solved {
            interior.recycle(old);
            out.meal_start_us = a.meal_start_us.or(out.meal_start_us);
            out.audit.include_maxima(&a.audit);
            // Coalesced segments already folded the opening totals in
            // sequence, before adding the second hold.
            out.renal_interval_us += a.renal_interval_us;
            if holds.is_empty() {
                out.audit.boundary.add(a.audit.boundary);
                out.urine_ml += a.urine_ml;
                out.renal_amounts = out.renal_amounts.zip(a.renal_amounts).map(|(mut x, prior)| {
                    x.add_scaled(prior, 1.);
                    x
                });
            }
            out.subdivisions += a.subdivisions;
        }
        iron_samples.extend(save.iron_samples.drain(..).filter(|&(at,_,_)|
            at == prescription_entry || at % iron_tick == 0));
        solved = Some((out, save));
        now = until;
    }
    let (out, mut save) = solved.ok_or("missing coupled solution")?;
    *portal_lps = std::mem::take(&mut interior.portal_lps);
    interior.finish(&mut save);
    save.iron_samples = iron_samples;
    save.episodes = episodes;
    // A daily zero read may observe a new posture or a settled gas
    // response. Do not re-anchor the previous cell or its urine course.
    if dt == 0 && intake.is_some() {
        if let Some(cp) = prior {
            save = cp.clone();
            // The bus skips this handoff on the wire. Its exact anchors
            // travel with the host, including the unfinished iron interval.
            if let Some(old) = req.checkpoint.as_ref() {
                if let (Some(iron), Some(memory)) = (&old.iron_v2, old.hematopoiesis.as_deref()) {
                    save.marrow = Some(Box::new(super::hematopoiesis::Handoff {
                        iron: iron.clone(), memory: memory.clone(),
                    }));
                }
            }
        }
    }
    if !out.duct_only && !out.acid_only {
        clinical.gfr_ml_min = out.snapshot.pk.gfr_ml_min;
        clinical.cl_renal_scale = clinical.gfr_ml_min / 105.;
    }
    Ok(Some((out, save, beat)))
}

pub(super) fn project(out: &Outcome, target: &mut Value) {
    let a = out.snapshot.derived;
    let s = out.snapshot.stocks;
    let h = s.hco3_ecf_mmol / s.ecf_l();
    for (field, value) in [
        ("glucose_mg_dl", a.glucose_mg_dl),
        ("glucose_mmol_l", a.glucose_mg_dl / 18.016),
        ("ketone_mmol_l", a.ketone_mmol_l),
        ("ketoanions_mmol_l", a.ketone_mmol_l),
        ("sid_meq_l", a.strong_ion_diff_meq_l),
        ("beta_hydroxybutyrate_mmol_l", a.ketone_mmol_l),
        ("hco3_meq_l", h),
        ("hco3_mmol_l", h),
        ("paco2_mmhg", s.paco2_mmhg),
        ("arterial_ph", a.arterial_ph),
        ("ph", a.arterial_ph),
        ("serum_k_mmol_l", a.serum_k_mmol_l),
        ("k_mmol_l", a.serum_k_mmol_l),
        ("na_mmol_l", a.serum_na_mmol_l),
        ("cl_mmol_l", s.chloride_ecf_mmol / s.ecf_l()),
        ("lactate_mmol_l", a.lactate_mmol_l),
        (
            "anion_gap_meq_l",
            a.serum_na_mmol_l - s.chloride_ecf_mmol / s.ecf_l() - h,
        ),
        ("plasma_volume_ml", 1000. * s.plasma_volume_l),
    ] {
        target[field] = json!(value);
    }
}

// Recompute readout identities only. The committed pH is never solved a
// second time here, including when the standalone T2 panel is enabled.
pub(super) fn project_acid(out: &Outcome, target: &mut Value) {
    project(out, target);
    let s = out.snapshot.stocks;
    let v = out.snapshot.derived;
    let h = s.hco3_ecf_mmol / s.ecf_l();
    let ct = h + 0.03 * s.paco2_mmhg;
    let gap = v.serum_na_mmol_l - s.chloride_ecf_mmol / s.ecf_l() - h;
    let albumin_ref = target["albumin_ref_g_dl"].as_f64().unwrap_or(4.);
    let expected = 1.5 * h + 8.;
    target["active"] = json!(true);
    target["source"] = json!("conservation_bus");
    target["ag_no_k_meq_l"] = json!(gap);
    target["ag_with_k_meq_l"] = json!(gap + v.serum_k_mmol_l);
    target["albumin_g_dl"] = json!(v.plasma_albumin_g_dl);
    target["ag_albumin_adjusted_meq_l"] = json!(gap + 2.5 * (albumin_ref - v.plasma_albumin_g_dl));
    target["total_co2_ct_mmol_l"] = json!(ct);
    target["inorganic_carbon_pool_mmol"] = json!(ct * s.ecf_l());
    // Winter's comparison belongs to the compensated acidosis branch.
    // Keep the signed diagnostic for explicit T2 experiments, including
    // mixed disorders. A renal drug alone does not imply acidosis.
    if s.paco2_mmhg < 40. || target.get("winter_expected_paco2_mmhg").is_some() {
        target["winter_expected_paco2_mmhg"] = json!(expected);
        target["paco2_minus_winter_mmhg"] = json!(s.paco2_mmhg - expected);
    }
    target["conservation"] = json!({
        "carbon_identity_residual_mmol_l":(ct-h-0.03*s.paco2_mmhg).abs(),
        "henderson_hasselbalch_residual_ph":(v.arterial_ph-6.1-(h/(0.03*s.paco2_mmhg)).log10()).abs()
    });
}

pub(super) fn project_hepatic(b: &Outcome, target: &mut Value) {
    let s = b.snapshot.stocks;
    let nh = s.ammonia_plasma_umol / s.plasma_volume_l;
    let bili = s.bilirubin_plasma_umol / s.plasma_volume_l;
    let effect = crate::bus_liver_coag_brain::encephalopathy_effect(nh);
    target["active"] = json!(true);
    target["hepatic_synthetic_reserve"] = json!(s.hepatic_synthetic_reserve);
    let n = &mut target["nitrogen_and_ammonia"];
    n["arterial_ammonia_umol_l"] = json!(nh);
    n["cmro2_scale"] = json!(effect.cmro2_scale);
    n["cbf_scale"] = json!(effect.cbf_scale);
    n["eeg_alpha_shift_hz"] = json!(effect.eeg_alpha_shift_hz);
    let j = &mut target["bilirubin_and_ugt1a1"];
    let unconj = j["unconjugated_bilirubin_umol_l"]
        .as_f64()
        .unwrap_or(0.)
        .min(bili);
    j["unconjugated_bilirubin_umol_l"] = json!(unconj);
    j["conjugated_bilirubin_umol_l"] = json!(bili - unconj);
    j["total_bilirubin_umol_l"] = json!(bili);
    j["total_bilirubin_mg_dl"] = json!(bili / 17.1);
}

#[test]
fn shared_ace_reaches_the_pump_once_at_the_prescription_edge() {
    use crate::{living_body::step_json, research::ResearchEngine};
    use serde_json::{json, Value};

    let eng = ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    ).unwrap();
    for subject in ["female_ref", "male_ref"] {
        let run = |seconds: f64, renal: f64, vascular: f64, gain: f64, drugs: Value, cp: &Value| {
            let q = json!({
                "subject":subject, "elapsed_seconds":seconds, "emit_checkpoint":true,
                "autonomic":{"enabled":true,"elapsed_min":1.,"ace_inhibition_fraction":vascular,
                             "angiotensin_support_gain":gain},
                "conservation_bus":{"maintenance_intake":"adaptive","cardiorenal":{"lisinopril":renal}},
                "drugs":drugs,"checkpoint":cp,
            });
            step_json(&eng, &q.to_string()).unwrap()
        };
        let site = |r: &Value| r["conservation_bus"]["snapshot"].clone();
        let e = Value::Null;
        let isolated = run(432000., 0.78, 0., 0., json!([]), &e);
        let once = run(432000., 0.78, 0., 0.15, json!([]), &e);
        let explicit = run(432000., 0.78, 0.78, 0.15, json!([]), &e);
        assert_eq!(site(&once), site(&explicit));
        assert!(site(&once)["derived"]["map_mmhg"].as_f64().unwrap()
            < site(&isolated)["derived"]["map_mmhg"].as_f64().unwrap());
        let rx = json!([{"id":"lisinopril","start_day":0.125}]);
        let pre = run(10800., 0., 0., 0.15, rx.clone(), &e);
        assert_eq!(site(&pre), site(&run(10800., 0., 0., 0.15, json!([]), &e)));
        let whole = run(21500.25, 0., 0., 0.15, rx.clone(), &e);
        let tail = run(10700.25, 0., 0., 0.15, rx.clone(), &pre["life_checkpoint"]);
        assert_eq!(site(&whole), site(&tail));
        let again = run(0., 0., 0., 0.15, rx, &whole["life_checkpoint"]);
        assert_eq!(site(&whole), site(&again));
    }
}

#[test]
fn renal_adaptation_survives_staggered_prescriptions() {
    use crate::{living_body::step_json, research::ResearchEngine};
    use serde_json::{json, Value};

    let eng = ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    )
    .unwrap();
    for subject in ["female_ref", "male_ref"] {
        let run = |seconds: u64, sites: &Value, cp: &Value, drugs: Value| {
            step_json(
                &eng,
                &json!({
                    "subject": subject, "elapsed_seconds": seconds, "emit_checkpoint": true,
                    "conservation_bus":{"cardiorenal":sites}, "checkpoint":cp, "drugs":drugs
                })
                .to_string(),
            )
            .unwrap()
        };
        let day = 86_400u64;
        let edge = 90 * day * 1_000_000;
        for first in ["lisinopril", "empagliflozin"] {
            let ace = first == "lisinopril";
            let second = if ace { "empagliflozin" } else { "lisinopril" };
            let dose = if ace { 0.8 } else { 1. };
            let initial = json!({(first):dose});
            let pre = run(90 * day, &initial, &Value::Null, json!([]));
            let cp = &pre["life_checkpoint"];
            let add = json!({(first):dose, "amiloride":0.8});
            // Same nonlinear law and same committed stocks. Only the old
            // target mask differs, so no GFR superposition is assumed.
            let mut marked = cp.clone();
            marked["stage1"]["episodes"]["renal_treatment"][0][5] = json!(true);
            let expected = run(day, &add, &marked, json!([]));
            let paired = run(day, &add, cp, json!([]));
            assert_eq!(
                paired["conservation_bus"]["snapshot"],
                expected["conservation_bus"]["snapshot"]
            );
            let placebo = run(
                day,
                &add,
                cp,
                json!([
                    {"id":second, "start_day":90., "dose_scale":0.}
                ]),
            );
            assert_eq!(
                paired["conservation_bus"]["snapshot"],
                placebo["conservation_bus"]["snapshot"]
            );

            let rx = json!([{"id":second, "start_day":90., "dose_scale":1.}]);
            let whole = run(day, &initial, cp, rx.clone());
            let cut = run(17_101, &initial, cp, rx.clone());
            let split = run(day - 17_101, &initial, &cut["life_checkpoint"], rx);
            assert_eq!(
                whole["conservation_bus"]["snapshot"],
                split["conservation_bus"]["snapshot"]
            );
            let history = &whole["life_checkpoint"]["stage1"]["episodes"];
            assert_eq!(
                history["renal_treatment"][1],
                json!(if ace { 0 } else { edge })
            );
            assert_eq!(
                history["renal_tgf_since"],
                json!(if ace { edge } else { 0 })
            );
            // Hold systemic support fixed when testing the old channel.
            // Starting ACE inhibition also changes pressure on the first
            // step, so the unpaired afferent TGF signal should move.
            let base = run(1, &add, cp, json!([]));
            let both = run(
                1,
                &json!({"lisinopril":0.8,"empagliflozin":1.}),
                cp,
                json!([]),
            );
            let y = &both["conservation_bus"]["snapshot"]["stocks"];
            let matched = if ace {
                base
            } else {
                assert_ne!(base["conservation_bus"]["snapshot"]["stocks"]["r_aff_log"],
                    y["r_aff_log"]);
                step_json(&eng, &json!({
                    "subject":subject, "elapsed_seconds":1, "checkpoint":cp,
                    "conservation_bus":{"cardiorenal":add},
                    "autonomic":{"enabled":true, "elapsed_min":1., "ace_inhibition_fraction":0.8}
                }).to_string()).unwrap()
            };
            let x = &matched["conservation_bus"]["snapshot"]["stocks"];
            let (held, fresh) = if ace {
                ("r_eff_log", "r_aff_log")
            } else {
                ("r_aff_log", "r_eff_log")
            };
            assert!(x[held].is_number() && y[fresh].is_number());
            assert_eq!(x[held], y[held]);
            assert_ne!(x[fresh], y[fresh]);
        }
    }
}

#[cfg(test)]
mod beta_gfr_tests {
    use super::*;

    #[test]
    fn pressure_limited_work_uses_the_same_filtration_during_the_interval() {
        let eng = ResearchEngine::from_json(
            include_str!("../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for (subject, dose) in [("female_ref", 0.5), ("male_ref", 0.8)] {
            let run = |t: f64, freeze: bool, dose: f64, cp: &Value| {
                let q = json!({"subject":subject, "emit_checkpoint":true,
                    "elapsed_seconds":t, "checkpoint":cp,
                    "conservation_bus":{"maintenance_intake":"adaptive"},
                    "drugs":[{"id":"bisoprolol","dose_scale":dose}],
                    "autonomic":{"exercise_drive":1.25,"freeze_baroreflex":freeze}});
                step_json(&eng,&q.to_string()).unwrap()
            };
            let (first, whole) = (run(1.,true,dose,&Value::Null),run(7200.,true,dose,&Value::Null));
            let mid = run(417.375,true,dose,&first["life_checkpoint"]);
            let read = run(0.,true,dose,&mid["life_checkpoint"]);
            let end = run(6781.625,true,dose,&read["life_checkpoint"]);
            let ml = |r:&Value| r["conservation_bus"]["urine_ml"].as_f64().unwrap();
            for value in [&first,&mid,&read,&end,&whole] {
                let bus = &value["conservation_bus"];
                assert_eq!(bus["snapshot"]["derived"]["gfr_ml_min"],0.);
                assert_eq!(bus["renal"]["urine_flow_ml_min"],0.);
            }
            assert_eq!(ml(&mid)+ml(&read)+ml(&end),0.);
            assert!((ml(&whole)-ml(&first)).abs()<1e-10 && ml(&first)<1e-6);
            assert_eq!(whole["conservation_bus"]["snapshot"],end["conservation_bus"]["snapshot"]);
            for control in [run(600.,false,dose,&Value::Null),run(600.,true,0.,&Value::Null),
                            run(600.,false,0.,&read["life_checkpoint"])] {
                assert!(control["conservation_bus"]["snapshot"]["derived"]["gfr_ml_min"].as_f64().unwrap()>0.);
                assert!(ml(&control)>0.);
            }
        }
    }

    #[test]
    fn cycling_blocker_uses_the_same_physical_knots_across_inputs_and_saves() {
        let eng = ResearchEngine::from_json(
            include_str!("../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            let run = |scalar: bool, start: f64, dose: f64, seconds: f64, cp: &Value| {
                let heat = if scalar {
                    json!({"enabled":true,"mechanical_power_w":125.,"work_duration_min":10.})
                } else {
                    json!({"enabled":true,"history":[{"start_min":0.,"duration_min":10.,"mechanical_power_w":125.}]})
                };
                let q = json!({"subject":subject,"elapsed_seconds":seconds,"emit_checkpoint":true,
                    "checkpoint":cp,"systemic_homeostasis_t2":{"heat_loss":heat},
                    "drugs":[{"id":"bisoprolol","dose_scale":dose,"start_day":start/86400.}],
                    "conservation_bus":{"maintenance_intake":"adaptive"}});
                step_json(&eng, &q.to_string()).unwrap_or_else(|err|
                    panic!("{subject} scalar={scalar} start={start} sec={seconds}: {err}"))
            };
            let stocks = |r: &Value| r["conservation_bus"]["snapshot"]["stocks"].clone();
            let pre = run(true, 120., 0.5, 120., &Value::Null);
            assert_eq!(stocks(&pre),stocks(&run(true, 0., 0., 120., &Value::Null)));
            let sham = run(true, 0., 0., 900., &Value::Null);
            for start in [0.,120.,317.375] {
                let direct = run(true, start, 0.5, 900., &Value::Null);
                let scheduled = run(false, start, 0.5, 900., &Value::Null);
                let first = run(true, start, 0.5, 83.75, &Value::Null);
                let read = run(true, start, 0.5, 0., &first["life_checkpoint"]);
                let split = run(true, start, 0.5, 816.25, &read["life_checkpoint"]);
                assert_eq!(stocks(&direct), stocks(&scheduled));
                assert_eq!(stocks(&direct), stocks(&split));
                assert_ne!(stocks(&direct), stocks(&sham));
                if start > 0. {
                    let edge = run(true, start, 0.5, start, &Value::Null);
                    let read = run(true, start, 0.5, 0., &edge["life_checkpoint"]);
                    let after = run(true, start, 0.5, 900. - start, &read["life_checkpoint"]);
                    assert_eq!(stocks(&direct), stocks(&after));
                }
            }
        }
    }

    #[test]
    fn residual_controls_acceptance() {
        // A two-cycle has a root. A jump across zero need not.
        let mut last = 0.;
        let root = beta_gfr_root(105., |g| {
            last = g;
            Ok(160. - g)
        }).unwrap();
        assert!((root - 80.).abs() < 1e-6 && (root - last).abs() < 1e-6);
        assert!(beta_gfr_root(105., |g| Ok(if g < 80. { 110. } else { 50. })).is_err());
        assert!(beta_gfr_root(105., |g| Ok(g + 1.)).is_err());
        assert!(beta_gfr_root(105., |_| Ok(f64::NAN)).is_err());
        assert_eq!(beta_gfr_root(105., |_| Ok(0.)).unwrap(), 0.);
    }

    #[test]
    fn bisoprolol_endpoint_closes_on_unchanged_stocks() {
        let eng = ResearchEngine::from_json(
            include_str!("../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for (sex, dose) in [("female_ref", 0.5), ("male_ref", 0.8)] {
            let mut q = json!({
                "subject":sex, "elapsed_seconds":1, "emit_checkpoint":true,
                "drugs":[{"id":"bisoprolol","dose_scale":dose}],
                "cardiovascular":{"mitral_eroa_cm2":0.8},
                "autonomic":{"exercise_drive":1.25,"freeze_baroreflex":true}
            });
            let req: LivingBodyRequest = serde_json::from_value(q.clone()).unwrap();
            let mut out = step_json(&eng, &q.to_string()).unwrap();
            let gfr = out["conservation_bus"]["snapshot"]["derived"]["gfr_ml_min"]
                .as_f64().unwrap();
            // Apply one extra projection at published filtration using the
            // same reference host and unrounded catalog occupancy.
            let mut host = pk_barrier::ClosedLoopClinicalState::evaluate(
                sex == "male_ref", 1., 0., 60., 0., 105., 1., 1.,
            );
            host.gfr_ml_min = gfr;
            host.cl_renal_scale = gfr / 105.;
            let occ = beta::at(&req, &host, Default::default(), 1_000_000).unwrap().cardiac;
            q["autonomic"]["beta1_blockade_occ"] = json!(occ);
            q["drugs"] = json!([]);
            q["elapsed_seconds"] = json!(0);
            q["checkpoint"] = out["life_checkpoint"].take();
            let check = step_json(&eng, &q.to_string()).unwrap();
            let a = &out["conservation_bus"]["snapshot"];
            let b = &check["conservation_bus"]["snapshot"];
            assert_eq!(a["stocks"], b["stocks"]);
            let projected = b["derived"]["gfr_ml_min"].as_f64().unwrap();
            assert!((projected - gfr).abs() < 1e-4, "{sex}: {gfr} -> {projected}");
        }
    }
}

#[test]
fn metoprolol_rate_keeps_all_daily_phases_after_day_three() {
    const H: u64 = 3_600_000_000;
    let midnight = 1460 * 24 * H;
    for first in [midnight - 6 * H, midnight, midnight + H / 3] {
        let knot = |t| pump_knot(t, None, Some(first));
        assert_eq!(knot(first - 1).2, first);
        // Count time spent at each sampled dose phase, including a
        // fractional start whose background clock crosses midnight.
        let mut held = [0_u64; 24];
        let mut t = first;
        let end = first + 365 * 24 * H;
        while t < end {
            let (background, rate, next) = knot(t);
            assert_eq!(background, t / (24 * H) * (24 * H));
            assert!(rate <= t && t < next && next <= rate + H);
            assert_eq!((rate - first) % H, 0);
            held[(((rate - first) / H) % 24) as usize] += next.min(end) - t;
            t = next;
        }
        assert_eq!(held, [365 * H; 24]);
        assert_eq!(knot(first + H + 1).1, first + H);
        assert_eq!(pump_knot(first + H / 4, Some(first), Some(first)).1, first + H / 4);
    }
    assert_eq!(pump_knot(midnight, None, None), (midnight, midnight, midnight + 24 * H));
}
