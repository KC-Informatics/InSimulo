//! Sodium inventory -> systemic vascular tone, for the fluid-closure bus.
//!
//! One chain, one owner of each link:
//! dietary Na enters the ECF sodium stock (bus), water follows (bus),
//! the renal law reads the same stocks for RAAS and natriuresis (bus), and
//! this adapter turns the SAME sodium inventory into the systemic
//! resistance stock `svr_log`. The vascular law itself is not re-written
//! here. It is `renal_tubular::dietary::vascular`, the function the reduced
//! daily salt loop already uses (venous recruitment, ANP, adapted AT1 tone,
//! flow-mediated shear), with the same adaptation time. The bus then
//! converts `svr_log` into pressure and flow in `Drive::perfusion`
//! (finite pump impedance, as in the cardiopulmonary adapter).
//!
//! Nothing here is fitted. Every constant is the one used by the daily loop
//! (cited there) except the closure listed below.
//!
//! Scope, stated so nobody has to guess:
//! * The signal is the sodium inventory relative to the reference body, and
//!   the two adaptation states remember the inventory the bed is used to.
//!   A subject adapted to a low-salt diet therefore starts a salt load from
//!   his or her own baseline, not from the reference inventory. Water loads
//!   move no sodium and do nothing. The inventory is bounded to +-4 L-eq.
//! * Only dilation is written to `svr_log`. Depletion (a deficit relative to
//!   the adapted inventory) moves the two states, so that a later load starts
//!   from the right baseline, but never constricts: that is the hypovolaemic
//!   limb, owned by the volume-loss reflex, and is not touched here.
//! * Withdrawal reduces the inventory through plasma loss. It retains
//!   its own perfusion reflex. Only cardiopulmonary and hepatic drives
//!   take over the resistance stock from this link.
//! * Only the explicit dietary sodium input of the fluid closure drives it. The
//!   daily meal plan, which owns its own sodium, is not coupled (out of scope).
//! * Off with reduced nephron mass or an injury course (the reduced loop has no
//!   ANP resistance or endothelial dysfunction), so CKD keeps its previous
//!   constant-resistance, salt-sensitive behaviour.
//! * The states advance one step per absolute five-minute bus tick, from the
//!   committed stocks at that tick (the same rule as the thirst decision), so
//!   any split or resume of a run reproduces the same bits.
//! * The macula-densa renin term of the daily loop needs tubular delivery
//!   state that is not on the bus. AT1 here is the volume/ANP term alone.
//! * Accommodation and adapted tone are two first-order states with the same
//!   36 h clock as the daily loop. They live in the fluid-closure
//!   checkpoint beside the stomach and diet ledgers, never as bus stocks.
use super::{CompartmentState, Subject};
use crate::renal_tubular::dietary::{
    angiotensin, blood_volume_l, vascular, BV_SHARE, VASCULAR_ADAPTATION_H,
};
use serde::{Deserialize, Serialize};

/// mmol of sodium per litre of isotonic ECF, the volume-equivalent of the
/// mobile inventory in the daily loop.
const NA_MMOL_PER_L: f64 = 140.;
const HOUR_US: f64 = 3.6e9;

/// Signed counterpart of the bus's exact observation: a decimal string, so a
/// checkpoint round-trips every bit (the JSON number parser may not).
mod exact {
    use serde::{Deserialize, Deserializer, Serializer};
    pub fn serialize<S: Serializer>(x: &f64, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&x.to_string())
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        let value = String::deserialize(d)?.parse::<f64>().map_err(serde::de::Error::custom)?;
        if !value.is_finite() {
            return Err(serde::de::Error::custom("invalid exact observation"));
        }
        Ok(value)
    }
}

/// State owned by this link. All zero is the reference body.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Vessel {
    /// Venous volume (L-equivalent) the bed has accommodated.
    #[serde(default, with = "exact")]
    pub accommodated_l: f64,
    /// Adapted AT1 tone minus its reference of one.
    #[serde(default, with = "exact")]
    pub tone_offset: f64,
    /// Contribution this link has already written to the `svr_log` stock.
    #[serde(default, with = "exact")]
    pub applied_log: f64,
}

impl Vessel {
    pub(crate) fn is_rest(&self) -> bool {
        *self == Self::default()
    }

    pub(crate) fn is_finite(&self) -> bool {
        [self.accommodated_l, self.tone_offset, self.applied_log]
            .iter()
            .all(|x| x.is_finite())
            && self.accommodated_l.abs() <= 4.
    }

    /// Sodium inventory relative to the reference body as litres of
    /// isotonic ECF, bounded only to keep the exponentials finite.
    pub(crate) fn excess_l(subject: Subject, s: &CompartmentState) -> f64 {
        let reference = CompartmentState::reference(subject);
        ((s.sodium_ecf_mmol - reference.sodium_ecf_mmol) / NA_MMOL_PER_L).clamp(-4., 4.)
    }

    /// Hand off only our contribution. The other vascular owners post
    /// increments, never replacements of the shared resistance stock.
    /// Preserve accommodation and AT1 memory for any later salt load.
    pub(crate) fn release(self) -> Self {
        Self { applied_log: 0., ..self }
    }

    /// The salt signal is excess above an accommodated background. An
    /// isotonic withdrawal carries away the same fraction of both pools.
    /// For inventory N and background B, N' - B' = (1 - f) (N - B).
    /// Debiting only N treats withdrawn baseline sodium as loss of load
    /// and duplicates the acute unloading already sensed by the pump.
    /// This changes only the comparator, which continues to adapt over
    /// the ordinary 36 h clock. Haemostasis alone debits actual sodium.
    pub(crate) fn withdraw(&mut self, subject: Subject, s: &CompartmentState, removed_mmol: f64) {
        if removed_mmol <= 0. || s.sodium_ecf_mmol <= 0. { return; }
        let fraction = removed_mmol / s.sodium_ecf_mmol;
        let reference = CompartmentState::reference(subject).sodium_ecf_mmol / NA_MMOL_PER_L;
        self.accommodated_l = (self.accommodated_l - fraction * (reference + self.accommodated_l))
            .clamp(-4., 4.);
    }

    /// Advance over `us` microseconds from the stocks at the left edge. A
    /// zero read and a reference body with no history return `self`
    /// untouched. The change in `applied_log` is the `svr_log_delta` to
    /// commit. The bus calls this once per absolute tick.
    pub(crate) fn advance(self, subject: Subject, s: &CompartmentState, us: u64) -> Self {
        let volume = Self::excess_l(subject, s);
        if us == 0 || (volume == 0. && self.is_rest()) {
            return self;
        }
        let bv = blood_volume_l(subject.male());
        // ANP follows stretch against the accommodated volume. AT1 follows
        // volume and ANP. Both read the left edge, as the daily loop does.
        let stretch = (BV_SHARE * (volume - self.accommodated_l) / bv).max(0.);
        let anp = 2. * (12. * stretch).tanh();
        let at = angiotensin(volume, anp);
        let step = -(-(us as f64) / (HOUR_US * VASCULAR_ADAPTATION_H)).exp_m1();
        let accommodated_l = self.accommodated_l + (volume - self.accommodated_l) * step;
        let tone = 1. + self.tone_offset;
        let tone = tone + (at - tone) * step;
        let now = vascular(bv, volume, accommodated_l, at, tone, 1., 1., 0.);
        let rest = vascular(bv, 0., 0., 1., 1., 1., 1., 0.);
        // Only the dilation of volume expansion is written. Constriction from
        // sodium or volume depletion belongs to the volume-loss reflex.
        let applied_log = ((now.sar + now.venous) / (rest.sar + rest.venous)).ln().min(0.);
        Self { accommodated_l, tone_offset: tone - 1., applied_log }
    }
}

/// Pump-impedance closure for a systemic resistance change on the shared
/// pump knot: the same algebra as the cardiopulmonary adapter with every
/// other tone neutral. Returns (hr, co, map).
/// `q = co0 * fill / (0.55 + 0.27 * systemic + 0.18)` is the finite
/// unloading reserve (no CO proportional to 1/SVR), and the baroreflex x
/// solves x^2 = HR/HR0 = 1 + 0.8 * max(0, 1 - MAP/MAP0) exactly.
pub(crate) fn pump_closure(
    [hr0, co0, map0, cvp0]: [f64; 4],
    fill: f64,
    svr_log: f64,
) -> (f64, f64, f64) {
    let systemic = svr_log.exp();
    let svr = (map0 - cvp0) / co0 * systemic;
    let cvp = cvp0 * fill;
    let q = co0 * fill / (0.55 + 0.27 * systemic + 0.18);
    let x = if cvp + q * svr < map0 {
        let b = 0.4 * q * svr / map0;
        (b * b + 1. + 0.8 * (1. - cvp / map0)).sqrt() - b
    } else {
        1.
    };
    let co = q * x;
    (hr0 * x * x, co, cvp + co * svr)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SUBJECTS: [Subject; 2] = [Subject::FemaleRef, Subject::MaleRef];
    const TICK_US: u64 = 300_000_000;

    fn stocks(subject: Subject, d_na: f64) -> CompartmentState {
        let mut s = CompartmentState::reference(subject);
        s.sodium_ecf_mmol += d_na;
        s
    }
    // The inventory is reached over the first 24 h (as dietary retention
    // does) and then held, never as a one-tick step.
    fn hold(subject: Subject, mut v: Vessel, d_na: f64, hours: usize) -> (Vessel, Vec<f64>) {
        let mut path = vec![];
        let from = v_inventory(subject, &v);
        for i in 0..hours * 12 {
            let w = ((i as f64 + 1.) / 288.).min(1.);
            let s = stocks(subject, from + (d_na - from) * w);
            v = v.advance(subject, &s, TICK_US);
            path.push(v.applied_log);
        }
        (v, path)
    }
    // Inventory (mmol) the bed is adapted to, inverted from its accommodated volume.
    fn v_inventory(_subject: Subject, v: &Vessel) -> f64 { v.accommodated_l * NA_MMOL_PER_L }

    #[test]
    fn reference_inventory_water_and_zero_reads_are_exactly_inert() {
        for subject in SUBJECTS {
            let rest = Vessel::default();
            assert_eq!(rest.advance(subject, &stocks(subject, 0.), TICK_US), rest);
            assert_eq!(rest.advance(subject, &stocks(subject, 250.), 0), rest);
            let mut s = stocks(subject, 0.);
            s.plasma_volume_l *= 1.1;
            s.interstitial_volume_l *= 1.05;
            assert_eq!(rest.advance(subject, &s, 3_600_000_000), rest);
            let moved = rest.advance(subject, &stocks(subject, 250.), TICK_US);
            assert!(!moved.is_rest() && moved.is_finite());
            assert_eq!(moved.advance(subject, &stocks(subject, 250.), 0), moved);
        }
    }

    #[test]
    fn plasma_withdrawal_preserves_the_unremoved_fraction_of_salt_load() {
        for subject in SUBJECTS {
            let mut s = stocks(subject, 90.);
            let mut bed = Vessel { accommodated_l: -0.6, ..Default::default() };
            let excess = Vessel::excess_l(subject, &s) - bed.accommodated_l;
            let fraction = 0.05;
            let loss = s.sodium_ecf_mmol * fraction;
            bed.withdraw(subject, &s, loss);
            s.sodium_ecf_mmol -= loss;
            let left = Vessel::excess_l(subject, &s) - bed.accommodated_l;
            assert!((left - (1. - fraction) * excess).abs() < 1e-14);
            let mut no_loss = bed;
            no_loss.withdraw(subject, &s, 0.);
            assert_eq!(bed, no_loss);
        }
    }

    #[test]
    fn sodium_excess_dilates_then_adapts_and_deeper_load_dilates_more() {
        for subject in SUBJECTS {
            let (_, path) = hold(subject, Vessel::default(), 270., 7 * 24);
            let nadir = path.iter().cloned().fold(0., f64::min);
            println!("T6VASC {subject:?} nadir {nadir} at h {} end {}",
                path.iter().position(|x| *x == nadir).unwrap() as f64 / 12., path.last().unwrap());
            assert!(nadir < -0.05, "{nadir}");
            // Adapts back toward zero with the inventory still held.
            assert!(*path.last().unwrap() > nadir + 0.02 && *path.last().unwrap() < 0.);
            let (_, big) = hold(subject, Vessel::default(), 400., 3 * 24);
            assert!(big.iter().cloned().fold(0., f64::min) < nadir);
        }
    }

    #[test]
    fn a_load_acts_from_the_adapted_baseline_not_the_reference_inventory() {
        for subject in SUBJECTS {
            // A week on a low-salt diet leaves the bed adapted to the deficit.
            let (adapted, _) = hold(subject, Vessel::default(), -200., 14 * 24);
            let (_, settled) = hold(subject, adapted, -200., 24);
            assert!(settled.last().unwrap().abs() < 0.01, "{}", settled.last().unwrap());
            // The same +270 mmol on top of that baseline dilates at once.
            let (_, load) = hold(subject, adapted, 70., 24);
            let (_, naive) = hold(subject, Vessel::default(), 70., 24);
            let low = load.iter().cloned().fold(0., f64::min);
            println!("T6VASC {subject:?} adapted-baseline day1 {low} vs from-reference {}",
                naive.iter().cloned().fold(0., f64::min));
            assert!(low < -0.05 && low < naive.iter().cloned().fold(0., f64::min));
        }
    }

    #[test]
    fn sodium_deficit_moves_the_adapted_state_but_never_writes_constriction() {
        for subject in SUBJECTS {
            let (v, path) = hold(subject, Vessel::default(), -250., 7 * 24);
            assert!(path.iter().all(|x| *x == 0.));
            assert!(v.accommodated_l < -1. && v.tone_offset > 0.);
        }
    }

    #[test]
    fn closure_is_identity_at_rest_and_closes_pressure_identity() {
        for (hr0, co0, map0, cvp0) in [(66., 5.016, 93.38134, 3.75637), (72., 4.608, 90.6663, 4.83225)] {
            let (hr, co, map) = pump_closure([hr0, co0, map0, cvp0], 1., 0.);
            assert!((hr - hr0).abs() < 1e-12 && (co - co0).abs() < 1e-12 && (map - map0).abs() < 1e-12);
            let mut last = (co0, f64::INFINITY);
            for log in [-0.05, -0.1, -0.15] {
                let (_, co, map) = pump_closure([hr0, co0, map0, cvp0], 1.07, log);
                let svr = (map0 - cvp0) / co0 * f64::exp(log);
                // MAP = CVP + CO * SVR (baroreflex off here: MAP stays above its set point).
                if map >= map0 {
                    assert!((map - (cvp0 * 1.07 + co * svr)).abs() < 1e-12);
                }
                // A deeper resistance fall raises flow and lowers pressure.
                assert!(co > last.0 && map < last.1);
                last = (co, map);
            }
        }
    }

    // The whole chain through the public host boundary: dietary sodium ->
    // sodium/ECF/PV stocks -> vascular tone -> integrated cardiovascular
    // block. Compared with a sham that stays on the low-salt diet.
    mod integrated {
        use crate::{living_body::step_json, research::ResearchEngine};
        use serde_json::{json, Value};

        fn engine() -> ResearchEngine {
            ResearchEngine::from_json(
                include_str!("../../../../data/routes/research/research_graph.json"),
                include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
            ).unwrap()
        }
        struct Day { map: f64, co: f64, svr: f64, pv: f64, na: f64, cum_na: f64, tone: f64 }
        fn chain(e: &ResearchEngine, subject: &str, high: f64, leg_h: f64) -> Vec<Day> {
            let mut out = vec![];
            let mut cp = Value::Null;
            let legs = (14. * 24. / leg_h) as usize;
            for i in 0..legs {
                let t = (i + 1) as f64 * leg_h;
                let diet = if t > 7. * 24. + 1e-9 { high } else { 30. };
                let mut q = json!({"subject":subject,"emit_checkpoint":true,"report_renal_interval":true,
                    "elapsed_seconds":leg_h * 3600.,
                    "conservation_bus":{"fluid_closure":{"enabled":true,"water_access":"free_access",
                        "diet_na_mmol_day":diet,"diet_k_mmol_day":75.}}});
                if !cp.is_null() { q["checkpoint"] = cp.clone(); }
                let r = step_json(e, &q.to_string()).unwrap();
                cp = r["life_checkpoint"].clone();
                if (t / 24.).fract() == 0. {
                    let c = &r["cardiovascular"];
                    let b = &r["conservation_bus"];
                    let f = |v: &Value| v.as_f64().unwrap();
                    out.push(Day { map: f(&c["map_mmhg"]), co: f(&c["forward_co_l_min"]),
                        svr: f(&c["svr_mmhg_min_l"]), pv: f(&b["snapshot"]["stocks"]["plasma_volume_l"]),
                        na: f(&b["snapshot"]["stocks"]["sodium_ecf_mmol"]),
                        cum_na: f(&b["fluid_closure"]["cum_diet_na_mmol"]),
                        tone: b["fluid_closure"]["vascular_tone"]["svr_log_from_sodium"].as_f64().unwrap_or(0.) });
                }
            }
            out
        }

        #[test]
        fn salt_load_gives_one_consistent_story_on_both_bodies() {
            let e = engine();
            for subject in ["male_ref", "female_ref"] {
                let load = chain(&e, subject, 250., 24.);
                let sham = chain(&e, subject, 30., 24.);
                // Before the load the two arms are the same run.
                for d in 0..7 {
                    assert_eq!(load[d].map, sham[d].map);
                    assert_eq!(load[d].tone, 0.);
                }
                // Day 2 of the load (index 8), against the matched sham.
                let (a, b) = (&load[8], &sham[8]);
                println!("T6INT {subject} d2 dMAP {:.2}% dCO {:.2}% dSVR {:.2}% dPV {:.2}% tone {:.3}",
                    100. * (a.map / b.map - 1.), 100. * (a.co / b.co - 1.), 100. * (a.svr / b.svr - 1.),
                    100. * (a.pv / b.pv - 1.), a.tone);
                // Sodium retained, plasma volume and flow up, resistance down,
                // pressure down: the human salt-resistant pattern, in one run.
                assert!(a.na > b.na && a.pv > b.pv && a.co > b.co);
                assert!(a.tone < -0.05 && a.svr < b.svr && a.map < b.map);
                // No dietary sodium is created: cumulative intake is the ledger.
                assert!((a.cum_na - (7. * 30. + 2. * 250.)).abs() < 1e-9);
                // Sham keeps constant resistance and no vascular record.
                assert!(sham.iter().all(|d| d.tone == 0.));
                // The vasodilation adapts: resistance climbs back by day 7.
                let end = &load[13];
                assert!(end.tone > a.tone + 0.05 && end.svr > a.svr);
            }
        }

        #[test]
        fn salt_loaded_withdrawal_follows_inventory_through_replay() {
            let e = engine();
            for subject in ["female_ref", "male_ref"] {
                let step = |cp: &Value, seconds: f64, na: f64, bleed: bool| {
                    let mut q = json!({
                        "subject": subject, "elapsed_seconds": seconds,
                        "emit_checkpoint": true, "report_renal_interval": true,
                        "conservation_bus": {"fluid_closure": {
                            "enabled": true, "water_access": "free_access",
                            "diet_na_mmol_day": na, "diet_k_mmol_day": 75.
                        }}
                    });
                    if !cp.is_null() { q["checkpoint"] = cp.clone(); }
                    if bleed {
                        q["trauma"] = json!({"haemorrhage": {
                            "whole_blood_loss_ml": 1000., "bleed_duration_min": 10.
                        }});
                    }
                    step_json(&e, &q.to_string()).unwrap()
                };
                let mut cp = Value::Null;
                for day in 0..10 {
                    cp = step(&cp, 86400., if day < 7 { 30. } else { 250. }, false)
                        ["life_checkpoint"].take();
                }
                let cut = 137.125;
                let part = step(&cp, cut, 250., true);
                let zero = step(&part["life_checkpoint"], 0., 250., false);
                let state = |v: &Value| v["life_checkpoint"]["stage1"]["current"].clone();
                assert!(state(&part).is_object());
                assert_eq!(state(&part), state(&zero));
                for minutes in [30., 120., 1440.] {
                    let sham = step(&cp, minutes * 60., 250., false);
                    let loss = step(&cp, minutes * 60., 250., true);
                    // Omitting the prescription retains its immutable history.
                    let replay = step(&zero["life_checkpoint"], minutes * 60. - cut, 250., false);
                    assert_eq!(state(&loss), state(&replay));
                    let delta = |k: &str| loss["cardiovascular"][k].as_f64().unwrap()
                        - sham["cardiovascular"][k].as_f64().unwrap();
                    let (map, hr) = (delta("map_mmhg"), delta("hr_bpm"));
                    println!("SALT_LOSS {subject} {minutes} dMAP={map} dHR={hr}");
                    assert!(map < 0. && hr > 0., "{subject} {minutes} min {map} {hr}");
                }
            }
        }

        #[test]
        fn six_hour_legs_reproduce_day_ends_bit_for_bit() {
            let e = engine();
            let (day, quarter) = (chain(&e, "male_ref", 250., 24.), chain(&e, "male_ref", 250., 6.));
            assert_eq!(day.len(), quarter.len());
            for (a, b) in day.iter().zip(&quarter) {
                assert_eq!((a.map, a.co, a.svr, a.pv, a.na, a.tone), (b.map, b.co, b.svr, b.pv, b.na, b.tone));
            }
        }

        #[test]
        fn reduced_nephron_mass_keeps_the_previous_constant_resistance() {
            let e = engine();
            let mut q = json!({"subject":"male_ref","emit_checkpoint":true,"elapsed_seconds":172800.,
                "excretion":{"elapsed_min":2880.,"renal_v2":{"active":true,
                    "indexed_gfr":{"ml_min_per_1_73m2":30.,"bsa_m2":1.73}}},
                "conservation_bus":{"fluid_closure":{"enabled":true,"water_access":"free_access",
                    "diet_na_mmol_day":250.,"diet_k_mmol_day":75.}}});
            let r = step_json(&e, &q.to_string()).unwrap();
            assert!(r["conservation_bus"]["fluid_closure"].get("vascular_tone").is_none());
            // The same two days with intact kidneys do carry the tone record.
            let mut intact = q.clone();
            intact.as_object_mut().unwrap().remove("excretion");
            let r = step_json(&e, &intact.to_string()).unwrap();
            assert!(r["conservation_bus"]["fluid_closure"]["vascular_tone"]["svr_log_from_sodium"].as_f64().unwrap() < 0.);
            q["subject"] = json!("female_ref");
            let r = step_json(&e, &q.to_string()).unwrap();
            assert!(r["conservation_bus"]["fluid_closure"].get("vascular_tone").is_none());
        }
    }
}
