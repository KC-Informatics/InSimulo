//! Live coefficients for the common fast-cell integrator. Intracellular
//! rates are local projections, not additional whole-body substrate debits.
use super::{advance_excess, relative_removal, Capacity, FastCell, Flux, MitoState, ADENINE};
use crate::conservation_bus::CompartmentState;

const MTOR0: f64 = 0.35 / (0.55 + 0.35) * (1. - 0.75 * 0.2);
const GSH_POOL: f64 = 5.;
// Basal mix 63:35:2. Net LDH = export = 0.02. Balance NADH,
// proton current and ATP at the same fixed point (rates per minute).
const CI0: f64 = 0.0704 + 4. * 0.0504 + 3.875 * 0.028 + 3.5 * 0.0016 - 0.02;
const SYNTH0: f64 = (10. * 0.99 * CI0 + 6. * 0.0504 + 11.25 * 0.028 + 6. * 0.0016 - 0.4) / 4.;
const HYD0: f64 = 0.0704 + 0.0504 + 0.75 * 0.028 + 0.5 * 0.0016 + SYNTH0;

#[derive(Clone, Copy, Debug)]
pub(crate) struct BioInput {
    pub pao2_mmhg: f64,
    pub glucose_rel: f64,
    pub nefa_rel: f64,
    pub ketone_rel: f64,
    pub insulin_rel: f64,
    pub fed_signal: f64,
    pub work_effort: f64,
    pub metformin_um: f64,
    pub pi_avail: f64,
}
impl BioInput {
    pub(crate) fn from_bus(
        s: &CompartmentState,
        fed_signal: f64,
        work_effort: f64,
        metformin_um: f64,
    ) -> Self {
        let e = s.ecf_l();
        Self {
            pao2_mmhg: s.pao2_mmhg,
            glucose_rel: s.glucose_ecf_mmol / (91.76 / 18.016 * e),
            nefa_rel: s.nefa_ecf_mmol / (0.51 * e),
            ketone_rel: s.ketone_ecf_mmol / (0.1 * e),
            insulin_rel: s.insulin_plasma_pmol / (25.49 * s.plasma_volume_l),
            fed_signal,
            work_effort,
            metformin_um,
            pi_avail: 1.,
        }
    }
    pub(crate) fn with_pi_avail(mut self, pi: f64) -> Self {
        self.pi_avail = pi;
        self
    }
    fn glucose(self) -> f64 {
        self.glucose_rel / (0.2 + 0.8 * self.glucose_rel)
    }
    fn mix(self) -> [f64; 3] {
        // Opposing insulin responses, both normalized to one at basal insulin.
        let ins_fa = 1.6 / (1. + 0.6 * self.insulin_rel);
        let ins_pyr = 1.5 * self.insulin_rel / (0.5 + self.insulin_rel);
        let f = 0.35 * self.nefa_rel * ins_fa;
        let k = 0.02 * self.ketone_rel / (1. + 0.04 * (self.ketone_rel - 1.).max(0.));
        let g = 0.63 * self.glucose() * (1. + 1.2 * self.work_effort) * ins_pyr;
        let sum = g + f + k;
        if sum == 0. {
            return [0.; 3];
        }
        [g / sum, f / sum, k / sum]
    }
    fn oxygen(self) -> f64 {
        let delivery = |p: f64| p.powi(3) / (p.powi(3) + 26.8_f64.powi(3));
        delivery(self.pao2_mmhg) / delivery(95.)
    }
    fn capacity(self, x: MitoSignals) -> Capacity {
        let mass = x.mass();
        let damaged = (x.damaged / mass - 0.05).max(0.);
        let eff = x.eff();
        let mut c = super::inhibited_cell(self.metformin_um);
        c.mode = FuelMode::LiveBus(Mix {
            shares: self.mix(),
            pi_avail: self.pi_avail,
            availability: self.glucose(),
            damaged,
            eff,
            effort: self.work_effort,
        });
        c.oxygen = self.oxygen();
        c.leak = 0.4 * mass * (1. + 2. * damaged);
        c
    }
}

#[derive(Clone, Copy)]
pub(super) enum FuelMode {
    GlucoseOnly,
    LiveBus(Mix),
}
#[derive(Clone, Copy)]
pub(super) struct Mix {
    shares: [f64; 3],
    pi_avail: f64,
    availability: f64,
    damaged: f64,
    eff: f64,
    effort: f64,
}
impl Mix {
    #[inline(always)]
    pub(super) fn rates(
        self,
        c: &Capacity,
        s: FastCell,
        atp: f64,
        adp: f64,
        activation: f64,
        nad: f64,
    ) -> Flux {
        let [p, f, k] = self.shares;
        // Above basal AMP activation, relieve fatty-acid inhibition of PFK.
        let act = 4.5 * activation / (3.5 + activation);
        let excess = (activation - 1.).max(0.);
        let r0 = 0.2 + 0.8 * p;
        let randle = r0 + (1. - r0) * excess / (0.5 + excess);
        let glucose =
            0.05 * randle * self.availability * act * 0.92 * nad / (0.8 * (0.12 + nad));
        let ldh = 5. * s.pyruvate * s.nadh - 0.1 * s.lactate * nad;
        let demand = (adp - 1.).max(0.);
        let ox = 0.08 * self.eff * (1. + 1.5 * demand / (0.8 + demand)) * (nad / 0.8) * c.oxygen;
        let oxidation = ox * p * (s.pyruvate / 0.1);
        // HADH depends on matrix NAD+ in addition to the common oxidative drive.
        let fat = ox * f * (nad / 0.8);
        let ketone = ox * k;
        let v = s.pmf * s.pmf;
        let ci = CI0 * self.eff * c.ci * c.oxygen * (s.nadh / 0.2) * 2. / (1. + v);
        let ros =
            ci * 0.01 * v / (0.5 + s.nadh) * 0.7 * (1. + 3. * self.damaged + 1.5 * (1. - c.ci))
                + (0.002 * (1. - c.ci) + 0.008 * (1. - c.oxygen).max(0.)) * (s.nadh / 0.2);
        let pump = 10. * (ci - ros.min(ci)) + 6. * oxidation + 11.25 * fat + 6. * ketone;
        let synth = self.pi_avail * SYNTH0 * self.eff * v * (2.5 * adp / (1.5 + adp)) * (1. + 1.2 * demand);
        let gssg = (GSH_POOL - s.gsh) / 2.;
        let gpx = CI0 * 0.01 / (0.001 * 4.9 / 5.9) * s.ros * s.gsh / (1. + s.gsh);
        let gr = CI0 * 0.01 / 0.5 * gssg / (0.05 + gssg) * (0.4 + 0.6 * self.availability);
        Flux {
            glucose,
            ldh,
            oxidation,
            fat,
            ketone,
            ci,
            ros,
            pump,
            synth,
            gpx,
            gr,
            leak: c.leak * s.pmf,
            hydrolysis: HYD0 * (1. + 2.5 * self.effort) * (atp / 5.),
            export: 0.02 * s.lactate,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct MitoSignals {
    ampk: f64,
    mtorc1: f64,
    pgc1a: f64,
    healthy: f64,
    damaged: f64,
}

// Frozen coefficients over one accepted interval. Rates in inverse days.
#[derive(Clone, Copy)]
struct Turnover {
    source: f64,
    damage: f64,
    clear: f64,
}
impl Turnover {
    fn advance(self, x: &mut MitoSignals, days: f64) -> f64 {
        let h = 0.035 + self.damage;
        let d = self.clear;
        let eq = self.source / h;
        let delta = x.healthy - eq;
        // Integral of exp(-k*t). exp_m1 retains precision for short cells.
        let phi = |k: f64| {
            if k == 0. {
                days
            } else {
                -(-k * days).exp_m1() / k
            }
        };
        let transfer = self.damage * (eq * days + delta * phi(h));
        // Convolution of exp(-h*t) with exp(-d*t). Factoring out the
        // slower exponential avoids overflow and includes the h=d limit.
        let convolution = (-h.min(d) * days).exp() * phi((h - d).abs());
        x.damaged +=
            (self.damage * eq - d * x.damaged) * phi(d) + self.damage * delta * convolution;
        x.healthy += delta * (-h * days).exp_m1();
        transfer
    }
}
impl MitoSignals {
    pub(super) const REST: Self = Self {
        ampk: 0.2,
        mtorc1: MTOR0,
        pgc1a: 1.,
        healthy: 0.95,
        damaged: 0.05,
    };
    fn mass(self) -> f64 {
        self.healthy + self.damaged
    }
    fn eff(self) -> f64 {
        self.healthy / 0.95
    }
    fn rates(self, ros: f64, pmf: f64) -> Turnover {
        let oxidative = (ros / 0.001 - 1.).max(0.);
        let depolarized = (1. - pmf).max(0.);
        Turnover {
            source: 0.059375 * self.pgc1a / (1. + (self.mass() / 2.).powi(2)),
            damage: 0.015 * (1. + 1.8 * oxidative + 3. * depolarized),
            clear: 0.285
                * (1. + 2.5 * (self.ampk - 0.2)).max(0.3)
                * (1. - 1.2 * (self.mtorc1 - MTOR0)).max(0.35)
                * (1. + 0.5 * oxidative + 2. * depolarized),
        }
    }
    fn update(&mut self, input: BioInput, h: f64, [ratio, redox, ros, pmf]: [f64; 4]) {
        let relax = |x: f64, y: f64, t: f64| x + (y - x) * -(-h / t).exp_m1();
        self.ampk = relax(
            self.ampk,
            ratio * ratio / (ratio * ratio + 0.08 * 0.08),
            0.5,
        );
        let nutr =
            0.35 * input.insulin_rel / (0.65 + 0.35 * input.insulin_rel) + 0.55 * input.fed_signal;
        self.mtorc1 = relax(
            self.mtorc1,
            nutr / (0.55 + nutr) * (1. - 0.75 * self.ampk),
            1.,
        );
        let pgc = ((1. + 2.5 * (self.ampk - 0.2) * (0.5 + redox / (4. + redox)))
            * input.oxygen().min(1.).powi(3))
        .clamp(0.25, 3.5);
        self.pgc1a = relax(self.pgc1a, pgc, if pgc > self.pgc1a { 2. } else { 16. });
        self.rates(ros, pmf).advance(self, h / 24.);
    }
}

impl FastCell {
    fn values(self) -> [f64; 7] {
        [
            self.bonds,
            self.nadh,
            self.pyruvate,
            self.lactate,
            self.pmf,
            self.ros,
            self.gsh,
        ]
    }
    fn unpack([bonds, nadh, pyruvate, lactate, pmf, ros, gsh]: [f64; 7]) -> Self {
        Self {
            bonds,
            nadh,
            pyruvate,
            lactate,
            pmf,
            ros,
            gsh,
        }
    }
    #[inline(always)]
    fn sensors(self) -> [f64; 4] {
        let [atp, _, amp] = self.adenylates();
        [amp / atp, (1. - self.nadh) / self.nadh, self.ros, self.pmf]
    }
    #[inline(always)]
    fn stationary(self) -> bool {
        // Check the common moving coordinates first. Only a fixed point
        // of *all* seven rates may consume the entire remaining interval.
        const EPS: f64 = 1e-13;
        self.bonds.abs() < EPS && self.nadh.abs() < EPS && self.ros.abs() < EPS
            && self.pyruvate.abs() < EPS && self.lactate.abs() < EPS
            && self.pmf.abs() < EPS && self.gsh.abs() < EPS
    }
    fn physical(self) -> bool {
        self.valid() && self.nadh > 0. && self.pmf > 0.
    }
}

impl Capacity {
    // Only for long, stationary, untagged renal blocks. Solve the same
    // fast equations at the midpoint forcing, never extrapolate a clipped
    // partial or advance the slow pools inside a Newton trial.
    fn equilibrium(&self, mut s: FastCell) -> Option<FastCell> {
        for _ in 0..10 {
            let residual = self.derivative(s);
            if residual.stationary() {
                return Some(s);
            }
            let v = s.values();
            let r = residual.values();
            let mut j = [[0.; 8]; 7];
            for k in 0..7 {
                let mut q = v;
                // ADP recruitment is one-sided at the resting bond count.
                // Difference away from that corner to avoid changing branches.
                let mut h = f64::EPSILON.sqrt() * v[k].abs().max(1.);
                if k == 0 && v[k] < FastCell::REST.bonds {
                    h = -h;
                }
                q[k] += h;
                let f = self.derivative(FastCell::unpack(q)).values();
                for i in 0..7 {
                    j[i][k] = (f[i] - r[i]) / h
                }
                j[k][7] = -r[k];
            }
            for i in 0..7 {
                let pivot = (i..7).max_by(|&a, &b| j[a][i].abs().total_cmp(&j[b][i].abs()))?;
                j.swap(i, pivot);
                let a = j[i][i];
                if a.abs() < f64::EPSILON {
                    return None;
                }
                for k in i..8 {
                    j[i][k] /= a
                }
                for l in 0..7 {
                    if l == i {
                        continue;
                    }
                    let b = j[l][i];
                    for k in i..8 {
                        j[l][k] -= b * j[i][k]
                    }
                }
            }
            s = FastCell::unpack(std::array::from_fn(|i| v[i] + j[i][7]));
            if !s.physical() {
                return None;
            }
        }
        None
    }
}

impl MitoState {
    pub(crate) const REST_LIVE: Self = Self {
        live_mode: true,
        ..Self::REST
    };
    pub(crate) fn eff(self) -> f64 {
        self.signals.eff()
    }
    pub(crate) fn untagged(self) -> bool {
        self.tagged_mmol == 0. && self.control.is_none() && self.live_mode
    }
    pub(crate) fn encode_live(self) -> [String; 13] {
        let [b, n, p, l, v, r, g] = self.cell.values();
        let s = self.signals;
        [
            b,
            n,
            p,
            l,
            v,
            r,
            g,
            s.ampk,
            s.mtorc1,
            s.pgc1a,
            s.healthy,
            s.damaged,
            self.tagged_mmol,
        ]
        .map(|x| x.to_bits().to_string())
    }
    pub(crate) fn encode_reference(self) -> Option<[String; 7]> {
        self.control
            .map(|x| x.values().map(|v| v.to_bits().to_string()))
    }
    pub(crate) fn decode_live(
        bits: [String; 13],
        reference: Option<[String; 7]>,
    ) -> Result<Self, String> {
        let num = |s: String| s.parse().map(f64::from_bits).unwrap_or(f64::NAN);
        let a = bits.map(num);
        let [b, n, p, l, v, r, g, ampk, mtorc1, pgc1a, healthy, damaged, tagged_mmol] = a;
        let cell = FastCell::unpack([b, n, p, l, v, r, g]);
        let control = reference.map(|q| FastCell::unpack(q.map(num)));
        if !a.iter().all(|x| x.is_finite())
            || !cell.physical()
            || !(0. ..=1.).contains(&ampk)
            || !(0. ..=1.).contains(&mtorc1)
            || pgc1a <= 0.
            || healthy <= 0.
            || damaged < 0.
            || !(healthy + damaged).is_finite()
            || tagged_mmol < 0.
            || (tagged_mmol > 0. && control.is_none())
            || control.is_some_and(|s| !s.physical())
        {
            return Err("invalid live mitochondrial checkpoint".into());
        }
        Ok(Self {
            cell,
            signals: MitoSignals {
                ampk,
                mtorc1,
                pgc1a,
                healthy,
                damaged,
            },
            control,
            tagged_mmol,
            cumulative_excess_export_mmol: None,
            live_mode: true,
        })
    }
    pub(crate) fn block(&mut self, input: BioInput, h: f64) -> Option<()> {
        if !self.untagged() {
            return None;
        }
        let cap = input.capacity(self.signals);
        let Some(fixed) = cap.equilibrium(self.cell) else {
            // Preserve the accepted slow grid if the Newton predictor
            // crosses a kink in the fast ADP response.
            // No exposure or tracer on this branch. Bound the fallback
            // by the existing macro maximum rather than an unbounded solve.
            self.advance_live(input, 1., h, 1.).ok()?;
            return Some(());
        };
        self.cell = fixed;
        self.signals.update(input, h, self.cell.sensors());
        Some(())
    }
    pub(crate) fn advance_live(
        &mut self,
        input: BioInput,
        ecf: f64,
        h: f64,
        clearance: f64,
    ) -> Result<f64, String> {
        if h == 0. {
            return Ok(0.);
        }
        let before = self.tagged_mmol;
        if !self.live_mode {
            // Legacy exposed prefixes have only a resting glucose bath control.
            self.control = Some(FastCell::REST);
            self.live_mode = true;
        }
        let cap = input.capacity(self.signals);
        let paired = input.metformin_um > 0. || before > 0.;
        let avg = self.fast_interval(cap, paired, ecf, h, clearance)?;
        self.signals.update(input, h, avg);
        Ok(self.tagged_mmol - before)
    }

    pub(super) fn fast_interval(
        &mut self,
        cap: Capacity,
        paired: bool,
        ecf: f64,
        h: f64,
        clearance: f64,
    ) -> Result<[f64; 4], String> {
        // Select the matched drug/reference kernel once, outside the
        // midpoint loop. Preserve the same left-edge grid in each arm.
        if paired {
            self.integrate_fast::<true>(cap, ecf, h, clearance)
        } else {
            self.integrate_fast::<false>(cap, ecf, h, clearance)
        }
    }

    fn integrate_fast<const PAIRED: bool>(
        &mut self, cap: Capacity, ecf: f64, h: f64, clearance: f64,
    ) -> Result<[f64; 4], String> {
        let step = |c: &Capacity, s, slope, dt| {
            let (next, used) = c.substep(s, slope, dt)?;
            if used == dt { Ok(next) } else { c.advance(next, dt - used, 1) }
        };
        let before = self.tagged_mmol;
        let control = Capacity { ci: 1., ..cap };
        let mut reference = self.control.unwrap_or(self.cell);
        let mut excess = before / ecf;
        let mut sum = [0.; 4];
        let mut remaining = h * 60.;
        let mut current = self.cell;
        let mut sensors = current.sensors();
        while remaining > 0. {
            let dt = remaining.min(0.2);
            let slope = cap.derivative(current);
            let baseline_slope = PAIRED.then(|| control.derivative(reference));
            let fixed = slope.stationary() && baseline_slope.is_none_or(FastCell::stationary);
            let dt = if fixed { remaining } else { dt };
            let next = if fixed {
                current
            } else {
                step(&cap, current, slope, dt)?
            };
            if let Some(baseline_slope) = baseline_slope {
                let baseline = if fixed {
                    reference
                } else {
                    step(&control, reference, baseline_slope, dt)?
                };
                let export = 0.5
                    * ((next.lactate - baseline.lactate) + (current.lactate - reference.lactate));
                let removal = relative_removal(next, baseline) * clearance;
                if let Some(total) = &mut self.cumulative_excess_export_mmol {
                    *total += 2. * export * ecf * (dt / 60.);
                }
                // A negative incremental source can only withdraw existing
                // tagged acid. Exercise and basal lactate have other owners.
                excess = advance_excess(excess, export, removal, dt).max(0.);
                reference = baseline;
            }
            let right = next.sensors();
            for ((acc, a), b) in sum.iter_mut().zip(sensors).zip(right) {
                *acc += 0.5 * (a + b) * dt;
            }
            sensors = right;
            current = next;
            remaining -= dt;
        }
        self.cell = current;
        self.tagged_mmol = excess * ecf;
        self.control =
            (self.live_mode && (cap.ci < 1. || self.tagged_mmol > 0.)).then_some(reference);
        Ok(sum.map(|x| x / (60. * h)))
    }
    pub(crate) fn telemetry(self, input: BioInput) -> serde_json::Value {
        let c = self.cell;
        let [atp, adp, amp] = c.adenylates();
        let nad = 1. - c.nadh;
        let gssg = (GSH_POOL - c.gsh) / 2.;
        let s = self.signals;
        let mitophagy = s.rates(c.ros, c.pmf).clear * s.damaged;
        let [p, f, k] = input.mix();
        serde_json::json!({
            "atp_mm":atp,"adp_mm":adp,"amp_mm":amp,"amp_atp_ratio":amp/atp,
            "nad_mm":nad,"nadh_mm":c.nadh,"nad_nadh_ratio":nad/c.nadh,
            "pmf":c.pmf,"ros_um":1000.*c.ros,"gsh_mm":c.gsh,"gssg_mm":gssg,
            "pyruvate_mm":c.pyruvate,"cell_lactate_mm":c.lactate,
            "mito_healthy":s.healthy,"mito_damaged":s.damaged,
            "fuel_scope":"Relative substrate weights in the shared cell. Not additional whole-body fluxes.",
            "gsh_gssg_ratio":if gssg>0.{Some(c.gsh/gssg)}else{None},
            "ampk":s.ampk,"mtorc1":s.mtorc1,"pgc1a":s.pgc1a,
            "mito_mass":s.mass(),"mito_quality":s.healthy/s.mass(),"eff_mito":self.eff(),
            "autophagy_flux":0.035*s.healthy+mitophagy,"mitophagy_rate":mitophagy,
            "flux_unit":"reference mitochondrial mass/day",
            "fuel_share_carb":p,"fuel_share_fat":f,"fuel_share_ketone":k,
            "adenylate_residual_mm":atp+adp+amp-ADENINE,
            "redox_residual_mm":nad+c.nadh-1.,"gsh_residual_mm":c.gsh+2.*gssg-GSH_POOL
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conservation_bus::Subject;
    #[test]
    fn coupled_exponential123() {
        // Independent 60-digit reference for constant source 0.095,
        // lambda_h=.05, k_dmg=.015, lambda_d=.285. Freeze the source
        // too when testing subdivision (otherwise carrying capacity moves).
        for (days, healthy, damaged, transfer) in [
            (
                1.,
                0.9963320467243217,
                0.05031921845388631,
                0.014600385982703492,
            ),
            (
                16.,
                1.4731374840886395,
                0.07286475493058792,
                0.29905875477340815,
            ),
        ] {
            let x = MitoSignals {
                pgc1a: 2.,
                ..MitoSignals::REST
            };
            let law = x.rates(0.001, 1.);
            let mut a = x;
            let one = law.advance(&mut a, days);
            let mut b = x;
            let many: f64 = (0..240).map(|_| law.advance(&mut b, days / 240.)).sum();
            let exact = (a.healthy - healthy)
                .abs()
                .max((a.damaged - damaged).abs())
                .max((one - transfer).abs());
            let dh = (a.healthy - b.healthy).abs();
            let dd = (a.damaged - b.damaged).abs();
            let dt = (one - many).abs();
            println!("EXACT123 {days} {one} {exact:e} {dh:e} {dd:e} {dt:e}");
            assert!(exact < 1e-14 && dh.max(dd).max(dt) < 1e-12);
            assert!(
                (a.healthy - x.healthy - law.source * days + one * 0.05 / law.damage).abs() < 1e-14
            );
            let mut same = x;
            Turnover { clear: 0.05, ..law }.advance(&mut same, days);
            let z = (-0.05 * days).exp();
            assert!(
                (same.damaged - (0.05 * z + 0.015 * (1.9 * (1. - z) / 0.05 - 0.95 * days * z)))
                    .abs()
                    < 1e-14
            );
        }
    }

    fn log(subject: Subject, name: &str, h: f64, x: MitoState, a: BioInput) {
        let q = x.telemetry(a);
        for key in [
            "adenylate_residual_mm",
            "redox_residual_mm",
            "gsh_residual_mm",
        ] {
            assert!(q[key].as_f64().unwrap().abs() < 1e-12);
        }
        assert!(x.cell.physical() && x.signals.healthy > 0. && x.signals.damaged >= 0.);
        println!("BATH123 {subject:?} {name} {h} {q}");
    }
    #[test]
    fn cell_regimes123() {
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let s = CompartmentState::reference(subject);
            let rest = BioInput::from_bus(&s, 0., 0., 0.);
            let mut x = MitoState::REST_LIVE;
            for hours in [0., 24., 336.] {
                x.advance_live(rest, s.ecf_l(), hours, 1.).unwrap();
                log(subject, "rest", hours, x, rest);
                for (a, b) in x
                    .encode_live()
                    .iter()
                    .zip(MitoState::REST_LIVE.encode_live())
                {
                    let decode = |v: &str| f64::from_bits(v.parse().unwrap());
                    assert!((decode(a) - decode(&b)).abs() < 1e-13);
                }
            }
            for (name, a, n) in [
                (
                    "hypoxia",
                    BioInput {
                        pao2_mmhg: 45.,
                        ..rest
                    },
                    7,
                ),
                (
                    "surplus",
                    BioInput {
                        insulin_rel: 10.,
                        glucose_rel: 1.7,
                        fed_signal: 1.,
                        ..rest
                    },
                    21,
                ),
                (
                    "metformin",
                    BioInput {
                        metformin_um: 200.,
                        ..rest
                    },
                    2,
                ),
            ] {
                let mut m = MitoState::REST_LIVE;
                for tick in 1..=n * 288 {
                    let dt = 1. / 12.;
                    let acid = m.advance_live(a, s.ecf_l(), dt, 1.).unwrap();
                    if name != "metformin" {
                        assert_eq!(acid, 0.)
                    }
                    if tick == 72 || tick == 288 || tick == n * 288 {
                        log(subject, name, tick as f64 * dt, m, a);
                        let f = a.capacity(m.signals);
                        let v = f.rates(m.cell);
                        let d = f.derivative(m.cell);
                        assert!(
                            (6. * v.glucose
                                - 3. * (v.oxidation + v.export + d.pyruvate + d.lactate))
                                .abs()
                                < 1e-12
                        );
                    }
                }
            }
        }
    }
}
