//! External boundary for an explicit, controlled whole-blood withdrawal.
//! The protocol owns the measured component split. The host owns all
//! internal refill, pressure and filtration. Do not also book the standalone
//! assay's interstitial transfer or apply its derived Hct/GFR decrement.
use super::{Haemorrhage, ReferenceBlood, PACKED_HCT};
use crate::conservation_bus::{
    Boundary, CompartmentState, FluxChannel, FluxProposal, Subject, Transfers,
};
use serde::{Deserialize, Serialize};

const MINUTE: u64 = 60_000_000;
const DAY: u64 = 1440 * MINUTE;

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Course {
    origin_us: u64,
    protocol: Haemorrhage,
}

impl Course {
    /// Immutable prescription. A nested time is an observation check, never
    /// the duration of this step. Missing input on resume retains the course.
    pub fn bind(
        input: Option<Haemorrhage>,
        prior: Option<Self>,
        start_us: u64,
        end_us: u64,
    ) -> Result<Option<Self>, String> {
        if end_us < start_us {
            return Err("haemorrhage host clock reversed".into());
        }
        let Some(mut protocol) = input.or(prior.map(|p| p.protocol)) else {
            return Ok(None);
        };
        protocol.validate()?;
        let observed = protocol.elapsed_minutes.take();
        let course = Self {
            origin_us: prior.map_or(start_us, |p| p.origin_us),
            protocol,
        };
        if course.origin_us > start_us || prior.is_some_and(|old| old != course) {
            return Err("haemorrhage prescription or origin changed during replay".into());
        }
        if protocol.whole_blood_loss_ml + protocol.crystalloid_ml + protocol.packed_rbc_ml == 0. {
            return Ok(None);
        }
        let infusion = protocol.crystalloid_ml + protocol.packed_rbc_ml;
        if infusion > 0.
            && protocol.resuscitation_start_min + protocol.infusion_duration_min > 1440.
        {
            return Err("haemorrhage infusion extends beyond the 24-hour assay".into());
        }
        if observed.is_some_and(|t| (t * MINUTE as f64).round() as u64 != course.age(end_us)) {
            return Err("haemorrhage elapsed_minutes conflicts with host episode clock".into());
        }
        Ok(Some(course))
    }

    fn age(self, now: u64) -> u64 {
        now.saturating_sub(self.origin_us).min(DAY)
    }

    /// Left edge of the first microsecond with a represented transfer.
    /// Use the same fixed-point amounts as proposal(), even for very small
    /// bags. An observation exactly at a delayed start is still untreated.
    pub(crate) fn onset_through(self, end_us: u64) -> Option<u64> {
        let mut hi = self.age(end_us);
        let amounts = |us| self.protocol.amounts(us as f64 / MINUTE as f64);
        // Immediate withdrawal retains the admission stock sample at t=0.
        // Never use a future infusion to manufacture such a sample.
        if hi == 0 && amounts(1).0 > 0. {
            return Some(self.origin_us);
        }
        let empty = |us| amounts(us) == (0., 0., 0.);
        if empty(hi) {
            return None;
        }
        let mut lo = 0;
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if empty(mid) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some(self.origin_us + lo)
    }

    /// Bound the reflex by actual transfers, never by the future prescription.
    pub(crate) fn transferred_l(self, time_h: f64) -> (f64, f64) {
        let us = self.age((time_h * 3.6e9).round() as u64);
        let (loss, crystalloid, packed) = self.protocol.amounts(us as f64 / MINUTE as f64);
        (loss / 1000., (crystalloid + packed) / 1000.)
    }

    pub fn observed(self, now: u64) -> Haemorrhage {
        Haemorrhage {
            elapsed_minutes: Some(self.age(now) as f64 / MINUTE as f64),
            ..self.protocol
        }
    }

    /// The existing fixed-point central assay defines external RBC amounts.
    /// Its nominal pool sizes never replace the recipient's circulating stocks.
    /// Use a cumulative difference, including the rounding of packed cells
    /// at each endpoint. This telescopes even over a fractional preview.
    pub fn proposal(
        self,
        subject: Subject,
        stocks: &CompartmentState,
        start_us: u64,
        step_us: u64,
    ) -> Result<Option<FluxProposal>, String> {
        let end = start_us
            .checked_add(step_us)
            .ok_or("haemorrhage clock overflow")?;
        if start_us < self.origin_us {
            return Err("haemorrhage step precedes episode".into());
        }
        let a = self.age(start_us) as f64 / MINUTE as f64;
        let b = self.age(end) as f64 / MINUTE as f64;
        if a == b {
            return Ok(None);
        }
        let p = self.protocol;
        let external = |t| {
            let (loss, crystals, packed) = p.amounts(t);
            (loss, packed * PACKED_HCT, packed + crystals)
        };
        let (loss0, red0, fluid0) = external(a);
        let (loss1, red1, fluid1) = external(b);
        let withdrawn = loss1 - loss0;
        if withdrawn == 0. && fluid1 == fluid0 {
            return Ok(None);
        }
        let red_loss = if withdrawn > 0. {
            // The withdrawal mixture depends only on the reference volumes,
            // never on the oxygen or pressure readouts of the local assay.
            let blood = ReferenceBlood::new(subject == Subject::MaleRef, stocks.pao2_mmhg);
            let cells = |t: f64| p.simulate(blood, t.min(p.bleed_duration_min)).cells_lost;
            (cells(b) - cells(a)) / 1000.
        } else {
            0.
        };
        let plasma_loss = withdrawn / 1000. - red_loss;
        let red_in = (red1 - red0) / 1000.;
        let water_in = (fluid1 - fluid0) / 1000. - red_in;
        if plasma_loss >= stocks.plasma_volume_l || red_loss > stocks.rbc_volume_l {
            return Err("haemorrhage exhausts recipient stock before replacement".into());
        }
        // Same removable plasma species as the bus GI-loss owner. Volume
        // and packed fraction do not specify a bag's electrolyte or protein
        // composition. No transfusion solute credits or red-cell water debit.
        let frac = plasma_loss / stocks.ecf_l();
        let out = Boundary {
            water_l: water_in - plasma_loss,
            rbc_l: red_in - red_loss,
            sodium_mmol: -frac * stocks.sodium_ecf_mmol,
            potassium_mmol: -frac * stocks.potassium_ecf_mmol,
            chloride_mmol: -frac * stocks.chloride_ecf_mmol,
            bicarbonate_mmol: -frac * stocks.hco3_ecf_mmol,
            albumin_g: -(plasma_loss / stocks.plasma_volume_l) * stocks.albumin_plasma_g,
            ..Default::default()
        };
        let delta = Transfers {
            d_water_plasma_l: out.water_l,
            d_rbc_l: out.rbc_l,
            d_na_ecf_mmol: out.sodium_mmol,
            d_k_ecf_mmol: out.potassium_mmol,
            d_cl_ecf_mmol: out.chloride_mmol,
            d_hco3_ecf_mmol: out.bicarbonate_mmol,
            d_albumin_g: out.albumin_g,
            ..Default::default()
        };
        Ok(Some(FluxProposal::new(
            FluxChannel::Haemostasis,
            delta,
            out,
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const BOTH: [Subject; 2] = [Subject::FemaleRef, Subject::MaleRef];
    fn request() -> Haemorrhage {
        Haemorrhage {
            whole_blood_loss_ml: 1500.,
            bleed_duration_min: 30.,
            crystalloid_ml: 0.,
            packed_rbc_ml: 1500.,
            resuscitation_start_min: 30.,
            infusion_duration_min: 30.,
            elapsed_minutes: None,
            max_step_min: 1.,
        }
    }
    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-12, "{a} vs {b}");
    }
    fn start(q: Haemorrhage) -> Course {
        Course::bind(Some(q), None, 0, 0).unwrap().unwrap()
    }

    #[test]
    fn clock_and_restart() {
        let origin = 87 * MINUTE;
        let c = Course::bind(Some(request()), None, origin, origin + MINUTE)
            .unwrap()
            .unwrap();
        let at = origin + 12 * MINUTE + 20_740_680;
        let q = c.observed(at);
        close(q.elapsed_minutes.unwrap(), 12.345678);
        for input in [Some(q), None, Some(request())] {
            assert_eq!(Course::bind(input, Some(c), at, at).unwrap(), Some(c));
        }
        assert!(Course::bind(Some(q), Some(c), at, at + 1).is_err());
        assert!(Course::bind(None, Some(c), 0, 0).is_err());
        assert!(Course::bind(
            Some(Haemorrhage {
                whole_blood_loss_ml: 500.,
                ..q
            }),
            Some(c),
            at,
            at
        )
        .is_err());
        assert!(Course::bind(
            Some(Haemorrhage {
                resuscitation_start_min: 1440.,
                ..request()
            }),
            None,
            0,
            0
        )
        .is_err());
        let off = Haemorrhage {
            whole_blood_loss_ml: 0.,
            packed_rbc_ml: 0.,
            ..request()
        };
        assert!(Course::bind(Some(off), None, 0, MINUTE).unwrap().is_none());
    }

    #[test]
    fn loss_then_rescue_with_no_duplicate_water() {
        for subject in BOTH {
            let s = CompartmentState::reference(subject);
            let c = start(request());
            let m = 30 * MINUTE;
            let p = c.proposal(subject, &s, 0, m).unwrap().unwrap();
            assert_eq!(p.channel, FluxChannel::Haemostasis);
            close(p.boundary.rbc_l + p.boundary.water_l, -1.5);
            close(p.delta.d_water_isf_l, 0.);
            close(p.delta.d_water_plasma_l, p.boundary.water_l);
            close(p.delta.d_rbc_l, p.boundary.rbc_l);
            close(
                p.boundary.albumin_g,
                s.albumin_plasma_g * p.boundary.water_l / s.plasma_volume_l,
            );
            close(
                p.boundary.sodium_mmol,
                s.sodium_ecf_mmol * p.boundary.water_l / s.ecf_l(),
            );
            let res = c.proposal(subject, &s, m, m).unwrap().unwrap();
            assert_eq!(
                res.boundary,
                Boundary {
                    rbc_l: 0.9,
                    water_l: 0.6,
                    ..Default::default()
                }
            );
            for t in [0, 4 * MINUTE + 1, m, 2 * m, DAY] {
                assert!(c.proposal(subject, &s, t, 0).unwrap().is_none());
            }
            assert!(c.proposal(subject, &s, 2 * m, DAY).unwrap().is_none());
            for rbc in [true, false] {
                let mut depleted = s;
                if rbc {
                    depleted.rbc_volume_l = 0.01;
                } else {
                    depleted.plasma_volume_l = 0.01;
                }
                assert!(c.proposal(subject, &depleted, 0, m * 2).is_err());
            }
        }
    }

    #[test]
    fn fractional_component_ledger_matches_standalone_assay() {
        for subject in BOTH {
            let s = CompartmentState::reference(subject);
            for (crystalloid_ml, packed_rbc_ml) in
                [(0., 0.), (0., 1500.), (1500., 0.), (890., 710.)]
            {
                let protocol = Haemorrhage {
                    resuscitation_start_min: 18.38,
                    infusion_duration_min: 30.1,
                    crystalloid_ml,
                    packed_rbc_ml,
                    ..request()
                };
                let c = start(protocol);
                let blood = ReferenceBlood::new(subject == Subject::MaleRef, s.pao2_mmhg);
                let (mut r, mut w, mut from) = (0., 0., 0);
                for t in [
                    0., 4.125, 12.345678, 18.38, 29.75, 30., 37.0625, 48.48, 60., 1440.,
                ] {
                    let to = (t * MINUTE as f64).round() as u64;
                    if let Some(p) = c.proposal(subject, &s, from, to - from).unwrap() {
                        r += p.delta.d_rbc_l;
                        w += p.delta.d_water_plasma_l;
                    }
                    let local = protocol.simulate(blood, t).report(blood, t);
                    let get = |k: &str| local[k].as_f64().unwrap();
                    close(get("rbc_in_ml"), 0.60 * get("packed_rbc_infused_ml"));
                    close(r, (get("rbc_in_ml") - get("rbc_lost_ml")) / 1000.);
                    close(w, (get("plasma_in_ml") - get("plasma_lost_ml")) / 1000.);
                    from = to;
                }
            }
        }
    }
}
