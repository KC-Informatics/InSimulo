//! Local urea mass accounting. The hepatic solver owns production and
//! supplies the already donor-limited amount formed in this substep.
//! This assay has no shared renal stock, filtration or bladder clock.

use super::moved;

// Compensated atom counts keep the ureagenesis transfers on the same
// precision ledger as their NH3-N and aspartate-N donors (Knuth TwoSum).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Nitrogen {
    hi: f64,
    lo: f64,
}
impl Nitrogen {
    pub(super) fn from_f64(x: f64) -> Self {
        Self { hi: x, lo: 0.0 }
    }
    pub(crate) fn val(self) -> f64 {
        self.hi + self.lo
    }
    fn two_sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let v = s - a;
        let e = (a - (s - v)) + (b - v);
        (s, e)
    }
    pub(super) fn add_f64(&mut self, x: f64) {
        let (s, e) = Self::two_sum(self.hi, x);
        let lo = self.lo + e;
        let (hi2, lo2) = Self::two_sum(s, lo);
        self.hi = hi2;
        self.lo = lo2;
    }
    pub(super) fn add(self, other: Self) -> Self {
        let (s, e) = Self::two_sum(self.hi, other.hi);
        let lo = self.lo + other.lo + e;
        let (hi2, lo2) = Self::two_sum(s, lo);
        Self { hi: hi2, lo: lo2 }
    }
    pub(super) fn sub(self, other: Self) -> Self {
        self.add(Self {
            hi: -other.hi,
            lo: -other.lo,
        })
    }
}

// Each mmol of urea contains two mmol of N. The assay's first-order
// loss coefficient has units 1/min, not mL/min or a fraction of GFR.
const UMOL_N_PER_MMOL_UREA: f64 = 2000.0;
const LOSS_PER_MIN: f64 = 0.00175;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Pool {
    retained: Nitrogen,
    urinary: Nitrogen,
}

impl Pool {
    /// Caller owns the initial concentration and distribution volume.
    pub(crate) fn new(mmol_l: f64, litres: f64) -> Self {
        debug_assert!(mmol_l.is_finite() && mmol_l >= 0. && litres.is_finite() && litres > 0.);
        Self {
            retained: Nitrogen::from_f64(mmol_l * UMOL_N_PER_MMOL_UREA * litres),
            urinary: Nitrogen::default(),
        }
    }

    pub(crate) fn retained_n(self) -> Nitrogen {
        self.retained
    }

    /// Cumulative µmol N transferred out since this pool was opened.
    pub(crate) fn urinary_n(self) -> Nitrogen {
        self.urinary
    }

    pub(crate) fn concentration_mmol_l(self, litres: f64) -> f64 {
        debug_assert!(litres.is_finite() && litres > 0.);
        self.retained.val() / (UMOL_N_PER_MMOL_UREA * litres)
    }

    /// Preview for the assay's existing reference turnover calculation.
    pub(super) fn loss_umol_n(self, minutes: f64) -> f64 {
        moved(self.retained.val().max(0.), LOSS_PER_MIN, minutes)
    }

    /// Credit one N from each donor, then remove the same amount from
    /// retained N as is credited to urinary N. Formation is an interval
    /// amount in µmol of molecules, never a rate or a second basal input.
    #[must_use]
    pub(crate) fn advance(mut self, formed_umol: f64, minutes: f64) -> Self {
        debug_assert!(minutes.is_finite() && minutes >= 0.);
        debug_assert!(formed_umol.is_finite() && formed_umol >= 0.);
        if minutes == 0. {
            debug_assert_eq!(formed_umol, 0.);
            return self;
        }
        self.retained.add_f64(formed_umol);
        self.retained.add_f64(formed_umol);
        let loss = self.loss_umol_n(minutes);
        if loss == self.retained.val() {
            // At complete depletion transfer the low word too.
            self.urinary = self.urinary.add(self.retained);
            self.retained = Nitrogen::default();
        } else {
            self.retained.add_f64(-loss);
            self.urinary.add_f64(loss);
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_atoms(pool: Pool, expected_n: f64) {
        let remaining = pool.retained_n();
        let removed = pool.urinary_n();
        assert!((0.0..=expected_n).contains(&remaining.val()));
        assert!((0.0..=expected_n).contains(&removed.val()));
        let residual = remaining.add(removed).sub(Nitrogen::from_f64(expected_n));
        assert!(residual.val().abs() < 1e-12, "{residual:?}");
    }

    #[test]
    fn clearance_only_matches_analytic_decay_across_fractional_cuts() {
        for (litres, initial_n) in [(32., 320_000.), (42., 420_000.)] {
            let opening = Pool::new(5., litres);
            assert_eq!(opening.retained_n().val(), initial_n);
            assert_eq!(opening.urinary_n().val(), 0.);
            let mut split = opening;
            let mut time: f64 = 0.;
            for dt in [0., 1. / 60_000_000., 0.125, 17.375, 720., 2880.] {
                time += dt;
                split = split.advance(0., dt);
                check_atoms(split, initial_n);
                let analytic = initial_n * (-0.00175 * time).exp();
                let direct = opening.advance(0., time);
                for p in [direct, split] {
                    assert!((p.retained_n().val() - analytic).abs() < 1e-9);
                    assert!((p.urinary_n().val() - (initial_n - analytic)).abs() < 1e-9);
                }
            }
        }
    }

    #[test]
    fn formation_credits_two_nitrogens_before_clearance() {
        for litres in [32., 42.] {
            let mut pool = Pool::new(0., litres);
            check_atoms(pool.advance(0., 0.25), 0.);
            // Synthetic known inputs, one NH3-N and one Asp-N per molecule.
            // For equal pulses F, retained N = 2F (1-exp(-knh))/(exp(kh)-1).
            let pulse = 12.5;
            let h: f64 = 0.25;
            let z = 0.00175 * h;
            for i in 1..=17_280 {
                let previous = pool.urinary_n().val();
                pool = pool.advance(pulse, h);
                assert!(pool.urinary_n().val() >= previous);
                check_atoms(pool, 2. * pulse * f64::from(i));
            }
            let analytic = 2. * pulse * -(-z * 17_280.).exp_m1() / z.exp_m1();
            assert!((pool.retained_n().val() - analytic).abs() < 1e-9);
            assert!(
                (pool.concentration_mmol_l(litres) - analytic / (2000. * litres)).abs() < 1e-12
            );
            // Mathematical depletion limit, outside the host assay window.
            let empty = pool.advance(0., 1e6);
            assert_eq!(empty.retained_n().val(), 0.);
            check_atoms(empty, 432_000.);
        }
    }

    #[test]
    fn independent_assay_on_a_read_cannot_add_a_live_renal_transfer() {
        use serde_json::json;
        let engine = crate::research::ResearchEngine::from_json(
            include_str!("../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
        )
        .unwrap();
        for subject in ["female_ref", "male_ref"] {
            let step = |seconds, checkpoint: &serde_json::Value, minutes| {
                let req = json!({
                    "subject": subject, "elapsed_seconds": seconds, "checkpoint": checkpoint,
                    "emit_checkpoint": true, "report_renal_interval": true,
                    "conservation_bus": {"maintenance_intake": "adaptive"},
                    "biliary_and_hepatic_detox": {
                        "elapsed_min": minutes, "hepatic_detox_enabled": true,
                        "periportal_urea_capacity": 0.0
                    }
                });
                crate::living_body::step_json(&engine, &req.to_string()).unwrap()
            };
            let prefix = step(1800., &serde_json::Value::Null, 30.);
            let cp = &prefix["life_checkpoint"];
            let held = step(0., cp, 0.);
            let assay = step(0., cp, 60.);
            let path = "/biliary_and_hepatic_detox/hepatic_detox/nitrogen_and_ammonia/urea_mmol_l";
            assert_ne!(held.pointer(path).unwrap(), assay.pointer(path).unwrap());
            assert_eq!(assay["renal_interval"]["elapsed_us"], 0);
            assert_eq!(assay["renal_interval"]["water_ml"], 0.);
            assert_eq!(held["renal_interval"], assay["renal_interval"]);
            assert_eq!(held["conservation_bus"], assay["conservation_bus"]);
            assert_eq!(
                held["life_checkpoint"]["stage1"],
                assay["life_checkpoint"]["stage1"]
            );
        }
    }

    #[test]
    fn assay_without_formation_clears_only_the_opening_pool() {
        use super::super::{
            BiliaryHepaticContext, BiliaryHepaticInput, evaluate_biliary_and_hepatic_detox,
        };
        for is_male in [false, true] {
            let context = BiliaryHepaticContext {
                is_male,
                plasma_volume_l: if is_male { 3.1 } else { 2.6 },
                portal_flow_ml_min: 1050.,
                liver_fibrosis_scar: 0.,
                host_cholestyramine_occ: 0.,
            };
            for minutes in [0., 0.125, 60.125, 1440., 4320.] {
                let input = BiliaryHepaticInput {
                    hepatic_detox_enabled: true,
                    elapsed_min: Some(minutes),
                    periportal_urea_capacity: 0.,
                    ..Default::default()
                };
                input.validate().unwrap();
                let out = evaluate_biliary_and_hepatic_detox(&input, context);
                let detox = &out.json["hepatic_detox"];
                let n = &detox["nitrogen_and_ammonia"];
                assert_eq!(n["urea_formed_umol_molecules"], 0.);
                let expected = 5. * (-0.00175 * minutes).exp();
                assert_eq!(n["urea_mmol_l"], super::super::round6(expected));
                assert!(
                    detox["conservation"]["nitrogen_residual_umol_n"]
                        .as_f64()
                        .unwrap()
                        < 1e-9
                );
            }
        }
    }
}
