//! Post-meal kinetics for the shared extracellular pool. Glucose and
//! circulating insulin are always read from the current trial stocks.
//! Dalla Man et al. (2007, PMID 17926672), Table I, with the existing
//! host liver production, renal elimination and GI appearance laws.
//! Signals are filters, never a second delivery of glucose or insulin.
use super::{
    trial, CompartmentSnapshot, CompartmentState, Flux, Host, MetabolicDrive, Subject, MG_PER_MMOL,
};
use crate::gi_transit::GlucoseParams as Params;

#[derive(Debug, Clone, Copy, serde::Serialize)]
pub(crate) struct Gains {
    pub(crate) beta: f64,
    pub(crate) peripheral: f64,
    pub(crate) hepatic: f64,
    // Versioned by the GI protocol key, never an independent caller knob.
    #[serde(skip)]
    pub(crate) biphasic: bool,
}

impl Gains {
    pub(crate) fn with_capacity(mut self, eff_mito: f64) -> Self {
        self.peripheral *= (0.60 + 0.40 * eff_mito).clamp(0.5, 1.4);
        self
    }
}

impl Default for Gains {
    fn default() -> Self {
        Self {
            beta: 1.,
            peripheral: 1.,
            hepatic: 1.,
            biphasic: false,
        }
    }
}

// Fcns is the direct glucose sink (mg/kg/min). The basal tissue term
// and storage threshold must retain the original equilibrium partition.
const FCNS: f64 = 1.;

// The reference EGP slopes are private in gi_transit/exchange.rs.
// Mirror its normal-adult values, checked against the BIOMD379 route.
const KP3: f64 = 0.009;
const KP4: f64 = 0.0618;

fn independent_uptake(p: &Params, ketone_mmol_l: f64, mct1_brain: f64) -> f64 {
    // sim/metabolism/dallaman.py:625-632,841-847: 42.5% of total basal
    // uptake is cerebral. Preserve the non-cerebral portion of Fcns.
    // Use the shared concentration response instead of layering the
    // offline time proxy on top. No glucose/ketone stoichiometry inferred.
    let brain = 0.425 * p.egp;
    FCNS - brain * (1. - 1. / super::ketone_competition_adapted(ketone_mmol_l, mct1_brain))
}

// Remote X is an insulin *deviation*. Extend the published tangent
// below basal with the unique quadratic through (-Ib,0) matching both
// value and slope at X=0. In u=-X/Ib the derivative wrt X is linear
// between slope and 2*Vm0/Ib-slope, both nonnegative for allowed gains.
// This is an experimental dependence, not a measured GLUT4 fraction.
fn capacity(p: &Params, x: f64, gain: f64, linear: bool) -> f64 {
    if !linear || x >= 0. {
        return p.vm + p.vx * x * gain;
    }
    let u = -x / p.ib;
    (1. - u) * (p.vm + u * (p.vm - p.ib * p.vx * gain))
}

// Fractional substrate relief from the GI second-meal model. Count excess
// ketones as C16 carbon equivalents so low NEFA alone does not imply a lack
// of alternate substrate after a prolonged fast. This is a signal only.
fn substrate_relief(nefa: f64, ketones: f64) -> f64 {
    let alternate = (ketones - super::B0).max(0.) / super::C4_PER_C16;
    ((super::N0 - nefa - alternate) / 0.38).clamp(0., 1.)
}

fn oral_relief(nefa: f64, ketones: f64, incretin: f64) -> f64 {
    1. + 1.2 * incretin * substrate_relief(nefa, ketones)
}

// Fraction of the positive stimulated drive attributable to the gut in
// secretion_target. Only this share recruits the extra peripheral response.
fn oral_share(incretin: f64) -> f64 {
    incretin / (0.8 + incretin)
}

// Cooperative static increment only, preserving the tangent at Gb.
// Human islet saturation (PMID 17130494) motivates the shape, not
// the numerical scale. 3/4 Gb is an illustrative high-glucose scale
// in glucose increments, not a measured Km. It approximates the old
// response at high glucose, not its mathematical infinite-G limit.
fn static_drive(p: &Params, g: f64, linear: bool) -> f64 {
    let d = g - p.gb;
    if linear && d > 0. {
        let km = 0.75 * p.gb;
        p.beta * d / (1. + (d / km).powi(2)).sqrt()
    } else {
        (p.beta * d).max(-p.sb)
    }
}

// Synthetic catalog scale for the experimental shared host only.
// Peripheral basal replacement reference (PMC3781504, Methods).
// 0.1 mU/kg/min * 6 pmol/mU * 60 min/h. These are the same two
// reference masses as the metabolic solver. No adjustment to direct
// pmol/h inputs or to the separate catalog PK assay.
pub(crate) fn catalog_insulin_pmol_h(subject: Subject) -> f64 {
    let kg = match subject {
        Subject::FemaleRef => 60.,
        Subject::MaleRef => 73.,
    };
    (6. * 60. / 10.) * kg
}

fn gt0(p: &Params) -> f64 {
    (FCNS + p.k1 * p.vg * p.gb - p.egp) / p.k2
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conservation_bus::ConservationBusState;

    #[test]
    fn b124c_insulin_rescue_portal() {
        use serde_json::{json, Value};
        let eng = crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            let run = |q: Value| crate::living_body::step_json(&eng, &q.to_string()).unwrap();
            let pre = run(json!({"subject":subject,"elapsed_seconds":172800,"emit_checkpoint":true,
                "conservation_bus":{"maintenance_intake":"adaptive","metabolism":{"insulin_deficiency":0.7}}}));
            let rescue = |cp: &Value, sec: f64| run(json!({"subject":subject,
                "checkpoint":cp,"elapsed_seconds":sec,"emit_checkpoint":true,
                "conservation_bus":{"maintenance_intake":"adaptive",
                    "metabolism":{"insulin_deficiency":0.7,"insulin_infusion_pmol_h":15000},
                    "cardiorenal":{"mineral_supply":{"po4_mmol_day":0}}}}));
            let cp = &pre["life_checkpoint"];
            let direct = rescue(cp, 172800.);
            let cut = if subject == "female_ref" {130837.5} else {155713.};
            let part = rescue(cp, cut);
            let tail = rescue(&part["life_checkpoint"], 172800. - cut);
            // checked() rejects negative or non-finite portal at every
            // inner step. Check the emitted state on both sides of the cut.
            let portal = |x: &Value| {
                let s = &x["life_checkpoint"]["stage1"]["current"]["fed"][1];
                s.as_str().unwrap().parse::<f64>().unwrap()
            };
            for x in [&pre, &part, &direct, &tail] {
                assert!(portal(x).is_finite() && portal(x) >= 0.);
            }
            assert_eq!(portal(&direct), portal(&tail));
            let at = |x: &Value| x["conservation_bus"]["snapshot"]["stocks"].clone();
            assert_eq!(at(&direct), at(&tail));
            let d = &direct["conservation_bus"]["snapshot"]["derived"];
            println!("INS124C {subject} glucose={} po4={} portal={} tail={}",
                d["glucose_mg_dl"], d["minerals"]["serum_po4_mmol_l"], portal(&part), portal(&tail));
        }
    }

    #[test]
    fn clearance127_alternate_fuel_limits_oral_recruitment() {
        let n = super::super::N0;
        let b = super::super::B0;
        assert_eq!(oral_relief(n, b, 1.), 1.);
        assert_eq!(oral_relief(0., b, 0.), 1.);
        let low = n - 0.25;
        assert!(oral_relief(low, b, 1.) > oral_relief(low, b + 0.5, 1.));
        assert_eq!(oral_relief(low, b + 1., 1.), 1.);
        assert_eq!(oral_relief(0., b, 1.), 2.2);
    }

    #[test]
    fn oral_reserve127_is_bounded_by_demand_and_distinct_from_basal_action() {
        let p = Params::adult(false);
        for id in [Subject::FemaleRef, Subject::MaleRef] {
            let snap = ConservationBusState::reference(id).snapshot(0).unwrap();
            let mut a = Signals::start(&snap);
            let g = p.gb * 2.;
            let signal = static_drive(&p, g, true);
            assert_eq!(a.oral_reserve(&p, g, signal, 10., 1.), (signal, 0.));
            a.incretin = 0.8;
            assert_eq!(oral_share(a.incretin), 0.5);
            let (pool, rapid) = a.oral_reserve(&p, g, signal, 10., 1.);
            assert!(pool > signal && pool < p.beta * (g - p.gb));
            assert_eq!(rapid, p.sb / 2.);
            assert_eq!(a.oral_reserve(&p, g, signal, 0., 0.), (signal, 0.));
            a.static_beta = signal;
            assert_eq!(a.oral_reserve(&p, g, signal, 10., 1.).1, 0.);
            a.static_beta = pool;
            assert_eq!(a.oral_reserve(&p, g, signal, 0., 1.).1, 0.8 * (pool - signal));
            assert_eq!(a.oral_reserve(&p, 0., -p.sb, 0., 1.), (-p.sb, 0.));
        }
    }

    #[test]
    fn oral_reserve128_intrinsic_rate_and_shared_capacity() {
        let p = Params::adult(false);
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let snap = ConservationBusState::reference(subject).snapshot(0).unwrap();
            let mut a = Signals::start(&snap);
            for gut in [0., 0.4, 0.8, 1.] {
                a.incretin = gut;
                let d = MetabolicDrive::default();
                let gains = Gains { biphasic: true, ..Default::default() };
                assert_eq!(a.biphasic_target(&p, d, gains, 0., p.sb), 2. * p.sb);
                assert_eq!(a.biphasic_target(&p, d, gains, -p.sb, 0.), 0.);
                assert_eq!(a.biphasic_target(&p, d, Gains { beta: 0., ..gains }, p.sb, p.sb), p.sb);
                let deficient = MetabolicDrive { insulin_deficiency: 1., ..d };
                assert_eq!(a.biphasic_target(&p, deficient, gains, p.sb, p.sb), 0.);
                a.static_beta = 0.;
                let g = 4. * p.gb;
                let signal = static_drive(&p, g, true);
                let level = a.biphasic_reserve(&p, g, signal, 0.);
                assert_eq!(level, oral_share(gut) * p.sb);
                let rising = a.biphasic_reserve(&p, g, signal, 2. * p.sb);
                assert_eq!(rising - level, oral_share(gut) * p.sb);
                a.static_beta = 2. * p.sb;
                assert_eq!(a.biphasic_reserve(&p, p.gb, 0., 0.), p.sb);
                assert_eq!(a.biphasic_reserve(&p, 0., -p.sb, 0.), 0.);
            }
        }
    }

    #[test]
    fn beta_gain_scales_only_stimulated_secretion() {
        let p = Params::adult(false);
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let snap = ConservationBusState::reference(subject).snapshot(0).unwrap();
            let mut a = Signals::start(&snap);
            let target = |a: &Signals, beta, drive| {
                let d = MetabolicDrive { fasting: drive < 0., ..Default::default() };
                a.secretion_target(&p, d, Gains { beta, ..Default::default() }, drive)
            };
            let fasting = -0.5 * p.sb;
            assert_eq!(target(&a, 1., fasting), 0.5 * p.sb);
            assert_eq!(target(&a, 0.73, fasting), target(&a, 1., fasting));
            assert_eq!(target(&a, 0.73, 0.), p.sb);
            a.incretin = 0.8;
            let stimulated = target(&a, 1., p.sb) - p.sb;
            assert_eq!(stimulated, p.sb);
            assert!((target(&a, 0.73, p.sb) - p.sb - 0.73 * stimulated).abs() < 1e-12);
        }
    }

    #[test]
    fn both_references_start_at_a_stationary_two_pool_equilibrium() {
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let bus = ConservationBusState::reference(subject);
            let snap = bus.snapshot(300_000_000).unwrap();
            let mut state = Some(Signals::start(&snap));
            let start = state.unwrap();
            let response = super::super::Module::new(Default::default())
                .with_meal(&snap, 1., &mut state, None, 0.)
                .unwrap();
            let transfer = response[0].delta;
            for v in [
                transfer.d_glucose_mmol,
                transfer.d_glucose_tissue_mmol,
                transfer.d_insulin_pmol,
            ] {
                assert!(v.abs() < 1e-9, "basal drift {v}");
            }
            assert_eq!(Signals::decode(start.encode()).unwrap(), start);
            for (k, bad) in [(0, "-1"), (1, "NaN"), (2, "-100"), (3, "-200"), (4, "1.1")] {
                let mut wire = start.encode();
                wire[k] = bad.into();
                assert!(Signals::decode(wire).is_err());
            }
        }
    }
    #[test]
    fn hepatic122_converts_excess_signals_in_their_own_units() {
        let p = Params::adult(false);
        let bus = ConservationBusState::reference(Subject::FemaleRef);
        let route: serde_json::Value = serde_json::from_str(include_str!(
            "../../../../data/routes/metabolism/l1_glucose.json"
        )).unwrap();
        let egp = &route["subjects"]["normal"]["egp"];
        assert_eq!(egp["kp3_mg_kg_min_per_pmol_L"]["value"], KP3);
        assert_eq!(egp["kp4_mg_kg_min_per_pmol_kg"]["value"], KP4);
        let mut a = Signals::start(&bus.snapshot(300_000_000).unwrap());
        assert_eq!(a.egp_suppression(&p, 1.), 0.);
        a.portal += 2.;
        a.liver = (p.m2 + p.m4) * (p.ib + 10.) * p.vi / p.m1;
        for gain in [0., 1., 2.] {
            let actual = a.egp_suppression(&p, gain) * p.egp;
            let expected = gain * (KP3 * 10. + KP4 * 2.);
            assert!((actual - expected).abs() < 1e-14);
        }
    }

    #[test]
    fn hepatic122_continuity_and_renal_isolation() {
        use super::super::GlucoseModel;
        let p = Params::adult(false);
        let eps = 1e-9;
        for (subject, mass) in [(Subject::FemaleRef, 60.), (Subject::MaleRef, 73.)] {
            let snap = ConservationBusState::reference(subject).snapshot(300_000_000).unwrap();
            let mut x = snap.stocks;
            let host = Host {
                k_icf0: x.potassium_icf_mmol,
                ecf: x.ecf_l(), plasma: x.plasma_volume_l, mass,
                reserve: 1., co2: x.paco2_mmhg, reference_ph: super::super::hh(24., 1., 40.),
                work_reserve: None, thermal_kg: 0., lactate_clearance_scale: 1.,
            };
            let drive = MetabolicDrive {
                glucose_model: Some(GlucoseModel::TwoPoolLinear), ..Default::default()
            };
            let mut worst = 0_f64;
            for g in [91.8, 131.76, 180., 250.] {
                x.glucose_ecf_mmol = g * host.ecf * 10. / MG_PER_MMOL;
                for alpha in [0.5, 1., 2.] {
                    x.glucagon_plasma_pmol = alpha * super::super::A0 * host.plasma;
                    for hepatic in [0., 1., 4.] {
                        let gains = Gains { hepatic, ..Default::default() };
                        let sample = |di: f64, dl: f64, dp: f64| {
                            let mut s = x;
                            s.insulin_plasma_pmol = (p.ib + di) * host.plasma;
                            let mut a = Signals::start(&snap);
                            a.liver = (p.m2 + p.m4) * (p.ib + dl) * p.vi / p.m1;
                            a.portal += dp;
                            let f = host.turnover(&s, drive, 15. / 3600., Some(gains), Some((a, &p)), super::super::EndocrineMod::NEUTRAL);
                            assert!(f.gng >= f.renal_gng && f.renal_gng > 0. && f.liver_release >= 0.);
                            ((f.gng + f.liver_release) * MG_PER_MMOL / (60. * mass), f.renal_gng)
                        };
                        let test = |a: (f64, f64), b: (f64, f64)| {
                            assert!(b.0 <= a.0 && a.0 - b.0 < 1e-7, "{subject:?} G={g} {a:?} {b:?}");
                            a.0 - b.0
                        };
                        for (lo, hi) in [(-eps, 0.), (0., eps)] {
                            worst = worst.max(test(sample(lo, lo, lo), sample(hi, hi, hi)));
                            for d in [-eps, 0., eps, 1.] {
                                worst = worst.max(test(sample(lo, lo, d), sample(hi, hi, d)));
                                worst = worst.max(test(sample(lo, d, d), sample(hi, d, d)));
                                worst = worst.max(test(sample(d, d, lo), sample(d, d, hi)));
                            }
                        }
                        let floor = sample(0., 1e4, 1e4);
                        assert_eq!(floor.1, sample(0., 0., 0.).1);
                        if hepatic > 0. {
                            assert_eq!(floor.0, floor.1 * MG_PER_MMOL / (60. * mass));
                        }
                    }
                }
            }
            println!("CONT122 {subject:?} max_step={worst:e}");
        }
    }

    #[test]
    fn static_drive_is_tangent_bounded_and_preserves_old_controller() {
        let p = Params::adult(false);
        let h = 1e-7 * p.gb;
        assert_eq!(static_drive(&p, p.gb, true), 0.);
        for d in [-h, h] {
            assert!((static_drive(&p, p.gb + d, true) / d - p.beta).abs() < 2e-8);
        }
        let mut prev = -p.sb;
        for g in [0., p.gb / 2., p.gb, p.gb + h, 2. * p.gb, 350., 1000., 1e8] {
            let old = static_drive(&p, g, false);
            let new = static_drive(&p, g, true);
            assert_eq!(old, (p.beta * (g - p.gb)).max(-p.sb));
            if g <= p.gb { assert_eq!(new, old); }
            assert!(new >= prev && new < p.beta * p.gb);
            prev = new;
        }
    }

    #[test]
    fn capacity121_is_monotone_and_tangent_at_basal() {
        let p = Params::adult(false);
        for gain in [0., 1., 4.] {
            let v = |x| capacity(&p, x, gain, true);
            assert_eq!(v(-p.ib), 0.);
            assert_eq!(v(0.), p.vm);
            let h = p.ib * 1e-7;
            assert!(((v(0.) - v(-h)) / h - p.vx * gain).abs() < 2e-8);
            let mut previous = 0.;
            for i in -100..=100 {
                let x = p.ib * (i as f64 / 100.);
                assert!(v(x) >= previous);
                if i >= 0 {
                    assert_eq!(v(x), capacity(&p, x, gain, false));
                }
                previous = v(x);
            }
        }
    }

    #[test]
    fn substrate120_spares_only_the_basal_cerebral_share() {
        let p = Params::adult(false);
        let at = super::super::B0;
        let brain = p.egp * 0.425;
        assert_eq!(independent_uptake(&p, 0., 1.), FCNS);
        assert_eq!(independent_uptake(&p, at, 1.), FCNS);
        // Same perturbation used by basal_flux_disposal_ceiling_and_rescue.
        let b = at + 10.;
        assert!((independent_uptake(&p, b, 1.) - (FCNS - brain * 0.5)).abs() < 1e-14);
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let bus = ConservationBusState::reference(subject);
            let mut snap = bus.snapshot(300_000_000).unwrap();
            let kg = match subject {
                Subject::FemaleRef => 60.,
                Subject::MaleRef => 73.,
            };
            snap.stocks.ketone_ecf_mmol = b * snap.stocks.ecf_l();
            let host = Host {
                work_reserve: None,
                thermal_kg: 0.,
                k_icf0: snap.stocks.potassium_icf_mmol,
                ecf: snap.stocks.ecf_l(),
                plasma: snap.stocks.plasma_volume_l,
                mass: kg,
                lactate_clearance_scale: 1.,
                reserve: 1.,
                co2: snap.stocks.paco2_mmhg,
                reference_ph: super::super::hh(24., 1., 40.),
            };
            let dt = 15. / 3600.;
            // First half-step is the exact flux at this identical input.
            // Check the *whole* ECF difference, not just the helper.
            for remote in [0., p.ib, 2. * p.ib] {
                let sample = |model| {
                    let d = MetabolicDrive {
                        glucose_model: Some(model),
                        ..Default::default()
                    };
                    let mut state = Signals::start(&snap);
                    state.remote = remote;
                    state
                        .midpoint(&host, &snap.stocks, d, dt, &p, Gains::default(), 0., super::super::EndocrineMod::NEUTRAL)
                        .unwrap()
                        .0
                };
                use super::super::GlucoseModel;
                // Isolate the ketone term at equal tissue capacity.
                // Changing remote below basal also changes capacity.
                let old = sample(GlucoseModel::TwoPool);
                let test = sample(GlucoseModel::TwoPoolLinear);
                let saved = brain * 0.5 * kg * 60. / MG_PER_MMOL * dt * 0.5;
                assert!((test.glucose_ecf_mmol - old.glucose_ecf_mmol - saved).abs() < 1e-12);
                assert_eq!(
                    test.glucose_tissue_delta_mmol,
                    old.glucose_tissue_delta_mmol
                );
                assert_eq!(test.muscle_glycogen_mmol, old.muscle_glycogen_mmol);
                assert_eq!(test.liver_glycogen_mmol, old.liver_glycogen_mmol);
                assert_eq!(test.ketone_ecf_mmol, old.ketone_ecf_mmol);
                assert_eq!(test.insulin_plasma_pmol, old.insulin_plasma_pmol);
            }
        }
    }
}

pub(crate) fn basal_tissue(subject: Subject) -> f64 {
    let kg = match subject {
        Subject::FemaleRef => 60.,
        Subject::MaleRef => 73.,
    };
    kg * gt0(&Params::adult(false)) / MG_PER_MMOL
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Signals {
    liver: f64,       // hepatic insulin action, pmol/kg equivalent
    portal: f64,      // portal action, pmol/kg equivalent
    static_beta: f64, // above-basal secretion drive, pmol/kg/min
    remote: f64,      // interstitial insulin action above basal, pmol/L
    pub(crate) incretin: f64,    // normalized gut signal
}

impl Signals {
    // A lower stimulated response must not relieve sub-basal suppression.
    #[inline(always)]
    fn secretion_target(&self, p: &Params, d: MetabolicDrive, gains: Gains, drive: f64) -> f64 {
        let beta = drive.min(0.) + gains.beta * drive.max(0.) * (0.5 + 0.5 * self.incretin / 0.8);
        (p.sb + beta).max(0.) * (1. - d.insulin_deficiency)
    }

    // Research hypothesis. Preserve the bounded instantaneous response
    // and let the delayed pool approach the oral linear beta stimulus
    // (sim/metabolism/dallaman.py, dY) as alternate fuels recede. Both
    // terms are secretion rates in pmol/kg/min, never an insulin stock.
    fn oral_reserve(
        self, p: &Params, g: f64, signal: f64, dynamic: f64, relief: f64,
    ) -> (f64, f64) {
        let current = signal.max(0.);
        let primed = self.static_beta.max(0.);
        let linear = p.beta * (g - p.gb).max(0.);
        let pool = signal + self.incretin * relief * (linear - current);

        // Opposing differences make the two routes mutually exclusive.
        // During recruitment allow at most one basal rate of extra prompt
        // secretion, limited by the positive derivative and unfilled demand.
        // A primed surplus instead decays through the existing alpha filter.
        // Its release vanishes continuously at the low-glucose cutoff.
        let rapid = (current - primed).max(0.).min(dynamic).min(p.sb);
        let excess = (primed - current).max(0.).min((p.sb + signal).max(0.));
        (pool, self.incretin * excess + oral_share(self.incretin) * rapid)
    }

    // Oral challenge hypothesis. Separate the intrinsic positive glucose
    // slope from potentiation of the level response (Mari oral model).
    // A negative static signal still opposes recruitment, and neither
    // stimulated component bypasses beta capacity or insulin deficiency.
    fn biphasic_target(
        self, p: &Params, d: MetabolicDrive, gains: Gains, level: f64, dynamic: f64,
    ) -> f64 {
        let rate = (dynamic + level.min(0.)).max(0.);
        let suppressed = (dynamic + level).min(0.);
        let gut = 0.5 + 0.5 * self.incretin / 0.8;
        let response = suppressed + gains.beta * (rate + gut * level.max(0.));
        (p.sb + response).max(0.) * (1. - d.insulin_deficiency)
    }

    // Distinct ranges of the same demand (pmol/kg/min). Recruitment
    // below the current signal covers only the unprimed rising gap.
    // Oral potentiation above it is limited to the gap to the basal
    // tangent. Each uses at most one basal rate before gut weighting.
    // Previously primed surplus competes with the latter on the way
    // down. Priming already used incretin, so don't gate release twice.
    fn biphasic_reserve(self, p: &Params, g: f64, signal: f64, dynamic: f64) -> f64 {
        let current = signal.max(0.);
        let primed = self.static_beta.max(0.);
        let headroom = (p.beta * (g - p.gb).max(0.) - current).max(0.);
        let rising = (current - primed).max(0.).min(dynamic);
        let share = oral_share(self.incretin);
        let release = (primed - current).max(0.).min((p.sb + signal).max(0.));
        share * rising.min(p.sb) + (share * headroom.min(p.sb)).max(release)
    }

    pub(crate) fn recruited(self) -> bool { self.remote > 0. }

    pub(crate) fn start(s: &CompartmentSnapshot) -> Self {
        let p = Params::adult(false);
        let i = s.stocks.insulin_plasma_pmol / s.stocks.plasma_volume_l;
        Self {
            liver: (p.m2 + p.m4) * i * p.vi / p.m1,
            portal: p.sb * 2.,
            static_beta: 0.,
            remote: i - p.ib,
            incretin: 0.,
        }
    }

    // Fraction of total reference EGP removed from hepatic production.
    // Invert the initial liver equilibrium to express excess as pmol/L.
    // Portal excess stays in pmol/kg. Systemic glucose feedback is already
    // in the base drive, so do not subtract a second kp2 glucose term.
    pub(super) fn egp_suppression(self, p: &Params, gain: f64) -> f64 {
        let il0 = (p.m2 + p.m4) * p.ib * p.vi / p.m1;
        let delayed = (self.liver - il0).max(0.) * p.m1 / ((p.m2 + p.m4) * p.vi);
        gain * (KP3 * delayed + KP4 * (self.portal - 2. * p.sb).max(0.)) / p.egp
    }

    pub(crate) fn incretin_signal(self) -> f64 {
        self.incretin
    }

    pub(crate) fn encode(self) -> [String; 5] {
        [
            self.liver,
            self.portal,
            self.static_beta,
            self.remote,
            self.incretin,
        ]
        .map(|x| x.to_string())
    }

    pub(crate) fn decode(text: [String; 5]) -> Result<Self, String> {
        let mut v = [0.; 5];
        for (dst, src) in v.iter_mut().zip(text) {
            *dst = src
                .parse::<f64>()
                .map_err(|_| "invalid saved meal signal")?;
        }
        let [liver, portal, static_beta, remote, incretin] = v;
        Self {
            liver,
            portal,
            static_beta,
            remote,
            incretin,
        }
        .checked(&Params::adult(false))
    }

    #[inline]
    fn checked(self, p: &Params) -> Result<Self, String> {
        if ![
            self.liver,
            self.portal,
            self.static_beta,
            self.remote,
            self.incretin,
        ]
        .iter()
        .all(|v| v.is_finite())
            || self.liver < 0.
            || self.portal < 0.
            || self.static_beta < -p.sb
            || self.remote < -p.ib
            || !(0. ..=1.).contains(&self.incretin)
        {
            return Err("invalid meal response state".into());
        }
        Ok(self)
    }

    fn advance(self, d: Self, minutes: f64) -> Self {
        Self {
            liver: self.liver + minutes * d.liver,
            portal: self.portal + minutes * d.portal,
            static_beta: self.static_beta + minutes * d.static_beta,
            remote: self.remote + minutes * d.remote,
            incretin: self.incretin + minutes * d.incretin,
        }
    }

    // Both passes use one left-edge fluid volume. Renal glucose loss
    // and direct first-pass liver storage are committed once by stage 1.
    #[inline(always)]
    pub(super) fn midpoint(
        &mut self,
        host: &Host,
        s: &CompartmentState,
        d: MetabolicDrive,
        h: f64,
        p: &Params,
        gains: Gains,
        oral_mmol_h: f64,
        em: super::EndocrineMod,
    ) -> Result<(CompartmentState, Flux, f64), String> {
        let scale = host.mass * 60. / MG_PER_MMOL; // mg/kg/min to mmol/h
        let oral = oral_mmol_h / scale;
        // Keep the shared rates visible at both RK stages so the fixed
        // parameter and volume conversions can move outside the tick loop.
        #[inline(always)]
        fn rates(
            a: Signals, x: &CompartmentState, host: &Host, d: MetabolicDrive,
            h: f64, p: &Params, gains: Gains, scale: f64, oral: f64, em: super::EndocrineMod,
        ) -> Result<(Signals, Flux, f64), String> {
            let mut f = host.turnover(x, d, h, Some(gains), Some((a, p)), em);
            let g = x.glucose_ecf_mmol * MG_PER_MMOL / (host.ecf * 10.);
            let i = x.insulin_plasma_pmol / host.plasma;
            let gt = gt0(p) + x.glucose_tissue_delta_mmol * MG_PER_MMOL / host.mass;
            if gt < 0. {
                return Err("subdivide depleted glucose tissue".into());
            }
            let transport = p.k1 * g * p.vg - p.k2 * gt;
            let linear = d.glucose_model == Some(super::GlucoseModel::TwoPoolLinear);
            let nefa = x.nefa_ecf_mmol / host.ecf;
            let ketones = x.ketone_ecf_mmol / host.ecf;
            let fed = (oral / (p.f * p.egp)).min(1.);
            // Use the existing fed fraction so an arbitrarily small
            // positive receipt cannot switch on a whole-body response.
            let challenge = if linear && gains.biphasic { fed } else { 0. };
            // For peripheral recruitment sense the current delivery of
            // competing fuel, normalized by basal lipolysis (mmol/h).
            // This avoids waiting for both NEFA stock depletion and the
            // remote insulin filter. Use one signal for priming and
            // uptake, actual NEFA for partition and turnover. No second flux.
            let supply = if challenge > 0. {
                let delivery = super::N0 * f.lipolysis / (host.ecf * 1.5);
                (1. - challenge) * nefa + challenge * delivery
            } else { nefa };
            let relief = if linear && a.remote > 0. {
                oral_relief(supply, ketones, a.incretin * oral_share(a.incretin))
            } else { 1. };
            let vm = capacity(p, a.remote, gains.peripheral * relief, linear);
            let uid = (vm * gt / (p.km + gt)).max(0.);
            // The same partition as the exercise-free GI estimate. Storage
            // is part of utilization. Only non-stored glucose exits the ledger.
            let storage = 0.82 - 0.27 * fed * (1. - 0.4 * ((super::N0 - nefa) / super::N0).max(0.));
            let synth = (uid - (p.egp - FCNS)).max(0.) * storage;
            let muscle_ref = 83.3 * 0.4 * host.mass;
            let turnover = 0.00666 * (x.muscle_glycogen_mmol - muscle_ref).max(0.) * (1. - fed)
                / (1. + a.remote.max(0.) / p.ib);
            f.tissue = scale * (transport - uid);
            f.muscle_storage = scale * synth;
            f.muscle_use += 60. * turnover;
            let uii = if linear {
                independent_uptake(p, x.ketone_ecf_mmol / host.ecf, em.mct1_brain)
            } else {
                FCNS
            };
            f.uptake += scale * (uii + uid - synth);
            let dg = (f.gng + d.glucose_intake_mmol_h + f.liver_release
                - f.uptake
                - f.muscle_storage
                - f.tissue)
                * MG_PER_MMOL
                / (host.ecf * 10. * 60.);
            // Normalize the concentration derivative to the live plasma
            // volume. An independently prescribed insulin input is already pmol/h.
            let ip = i * p.vi;
            let secretion = 0.5 * a.portal;
            let he = (0.6 + p.m5 * (p.sb - secretion)).clamp(0., 0.95);
            f.insulin_net = host.plasma * 60. * (p.m1 * a.liver - (p.m2 + p.m4) * ip) / p.vi
                + d.insulin_infusion_pmol_h;
            // Competing research law. Use the instantaneous static target
            // instead of its lagged value. Keep the reference beta gain,
            // positive slope, portal delay, extraction and oral signal once.
            // Tangent at basal glucose with residual fasting beta reserve.
            let static_target = if linear && d.fasting && d.insulin_deficiency == 0. && g < p.gb {
                let gap = p.beta * (p.gb - g);
                let limit = 0.80 * p.sb;
                -limit * gap / (limit + gap)
            } else { static_drive(p, g, linear) };
            let signal = if linear { static_target } else { a.static_beta };
            let dynamic = p.k * dg.max(0.);
            let (pool, recruited) = if linear && a.incretin > 0. {
                a.oral_reserve(p, g, signal, dynamic, substrate_relief(supply, ketones))
            } else { (static_target, 0.) };
            let baseline = a.secretion_target(p, d, gains, signal + recruited + dynamic);
            let target = if challenge > 0. {
                let level = signal + a.biphasic_reserve(p, g, signal, dynamic);
                let active = a.biphasic_target(p, d, gains, level, dynamic);
                (1. - challenge) * baseline + challenge * active
            } else { baseline };
            Ok((
                Signals {
                    liver: p.m2 * ip + secretion - p.m1 * a.liver / (1. - he),
                    portal: target - secretion,
                    static_beta: p.alpha * (pool - a.static_beta),
                    remote: p.p2 * (i - p.ib - a.remote),
                    incretin: (oral / (oral + 0.5) - a.incretin) / 7.,
                },
                f,
                target,
            ))
        }
        let (k, start, target1) = rates(*self, s, host, d, h, p, gains, scale, oral, em)?;
        let mid = trial(*s, start.change(0.5 * h, d))?;
        let (slope, flow, target2) = rates(self.advance(k, 30. * h), &mid, host, d, h, p, gains, scale, oral, em)?;
        let dt = 60. * h;
        let mut next = self.advance(slope, dt);
        // At the secretion cutoff a positive first stage can be followed
        // by a zero target. Reject a nonphysical RK2 overshoot, integrating
        // linear removal exactly with the two nonnegative stage targets.
        // Keep the established midpoint solution on admissible steps.
        if next.portal < 0. {
            let exponent = -0.5 * dt;
            next.portal = self.portal * exponent.exp()
                + (-exponent.exp_m1() / 0.5) * (0.5 * (target1 + target2));
        }
        *self = next.checked(p)?;
        // The gas ledger needs this exact first-stage flux, before
        // insulin and tissue state move to the midpoint.
        Ok((mid, flow, start.cycling.appearance))
    }
}
