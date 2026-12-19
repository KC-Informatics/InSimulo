//! Reduced adult arterial tree. Linear 1D transmission lines about a
//! resistive operating point with 3-element terminal Windkessels. Each
//! paired path is the parallel equivalent of two identical limbs. Geometry
//! rounded from data/routes/circulation/adavn_vessels.csv (Müller et al.)
//! with compliant large-vessel diameters informed by PMID 31442381.
//! All lengths/diameters in mm, pressure in mmHg, internal flows in mL/s.
use crate::{autonomic::AutonomicOutput, cardiovascular::Wave};
use serde::Deserialize;
use serde::Serialize;
use std::f64::consts::PI;

#[derive(Clone, Copy, Default, Debug, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct Stenosis {
    // Fractional diameter loss. Same stenosis applied to each member.
    renal: f64,
    coronary: f64,
    femoral: f64,
    left: Side,
    right: Side,
}
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
struct Side {
    renal: Option<f64>,
    femoral: Option<f64>,
    carotid: Option<f64>,
    coronary: Option<f64>,
    brachial: Option<f64>,
}
impl Stenosis {
    // DC branch of the same tree, before the pulsatile pressure solve.
    pub(crate) fn renal_fraction(self, male: bool, viscosity: f64, co_l_min: f64, map: f64) -> f64 {
        let pair = [
            self.left.renal.unwrap_or(self.renal),
            self.right.renal.unwrap_or(self.renal),
        ];
        if pair == [0.; 2] {
            return 1.;
        }
        let (_, _, _, diam, n, share) = TREE[8];
        let q0 = co_l_min * 1000. / 60. * share * 60. / n;
        let mut avg = 0.;
        for d in pair {
            let (a, b) = coefficients(
                8,
                d,
                diam * if male { 1.04 } else { 0.96 },
                viscosity * 0.001,
            );
            let z = map / q0 + a;
            avg += 0.5 * (2. * map / (z + (z * z + 4. * b * map).sqrt()));
        }
        (avg / q0).min(1.)
    }

    pub(crate) fn validate(&self) -> Result<(), String> {
        if [self.renal, self.coronary, self.femoral]
            .iter()
            .copied()
            .chain(
                [self.left, self.right]
                    .into_iter()
                    .flat_map(|s| [s.renal, s.femoral, s.carotid, s.brachial, s.coronary])
                    .flatten(),
            )
            .any(|ref d| !(0.0..=0.95).contains(d))
        {
            return Err("arterial stenosis requires diameter loss in [0,0.95]".into());
        }
        Ok(())
    }
}

const N: usize = 12;
const ROOT: usize = N;
// id, parent, length, diameter, multiplicity, nominal *terminal* CO fraction.
// Unresolved intercostal, splanchnic and pelvic beds remain explicit outlets.
const TREE: [(&str, usize, f64, f64, f64, f64); N] = [
    ("ascending_aorta", ROOT, 86., 36., 1., 0.),
    ("aortic_arch", 0, 134., 27., 1., 0.),
    ("carotid", 1, 81., 7.8, 2., 0.14),
    ("subclavian", 1, 57., 7.2, 2., 0.03),
    ("brachial", 3, 223., 4.5, 2., 0.04),
    ("radial", 4, 302., 2.53, 2., 0.01),
    ("descending_thoracic", 1, 160., 25., 1., 0.06),
    ("abdominal_aorta", 6, 130., 15., 1., 0.28),
    ("renal", 7, 38., 5.87, 2., 0.20),
    ("iliac", 7, 76., 8.59, 2., 0.08),
    ("femoral", 9, 351., 5.88, 2., 0.12),
    ("coronary", 0, 80., 3., 3., 0.04),
];
const RHO: f64 = 1060.;
const PA: f64 = 133.322;
#[derive(Default, Copy, Clone)]
struct Line {
    flow: f64,
    outlet: f64,
    resistance: f64,
    z: f64,
    delay: f64,
    mean: f64,
    t: f64,
    r1: f64,
    r2: f64,
    cap: f64,
    loss: f64,
}
#[derive(Clone, Copy, Default)]
struct Phasor(f64, f64);
impl Phasor {
    fn plus(self, b: Self) -> Self {
        Self(self.0 + b.0, self.1 + b.1)
    }
    fn scale(self, k: f64) -> Self {
        Self(self.0 * k, self.1 * k)
    }
    fn mul(self, b: Self) -> Self {
        Self(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0)
    }
    fn inv(self) -> Self {
        let d = self.0 * self.0 + self.1 * self.1;
        Self(self.0 / d, -self.1 / d)
    }
}

// Analytic periodic solution, Fourier transform of signed valve flow. Solve input
// admittance from leaves to root and propagate complex pressures outward.
// Z is rho*c/area. Each segment has series Poiseuille + linearized focal
// resistance upstream of its lossless transmission line.
fn waves(lines: &[Line; N], hr: f64, wave: &Wave) -> [(f64, f64); N] {
    const BINS: usize = 40;
    let mut pressure = [[0.; BINS]; N];
    let net = wave.flow.iter().sum::<f64>().max(1e-9);
    for harmonic in 1..=8 {
        let angle = 2. * PI * harmonic as f64;
        let omega = angle * hr / 60.;
        let mut y = [Phasor::default(); N + 1];
        let mut transfer = [Phasor::default(); N];
        for i in (0..N).rev() {
            let l = lines[i];
            if l.outlet > 0. {
                let terminal = Phasor(1. / l.r2, omega * l.cap)
                    .inv()
                    .plus(Phasor(l.r1, 0.))
                    .inv();
                y[i] = y[i].plus(terminal);
            }
            let (s, c) = (omega * l.delay).sin_cos();
            let q = y[i].scale(c).plus(Phasor(0., s / l.z));
            let p = Phasor(c, 0.)
                .plus(Phasor(0., s * l.z).mul(y[i]))
                .plus(q.scale(l.resistance + l.loss));
            transfer[i] = p.inv();
            let j = TREE[i].1;
            y[j] = y[j].plus(q.mul(transfer[i]));
        }
        // Signed sample-bin DFT retains the diastolic reversal in AR.
        let a = angle / wave.flow.len() as f64;
        let (s, c) = (-a).sin_cos();
        let mut ph = Phasor(1., 0.);
        let mut spectrum = Phasor::default();
        for &q in &wave.flow {
            spectrum = spectrum.plus(ph.scale(q));
            ph = ph.mul(Phasor(c, s));
        }
        // Match the valve to the proximal reservoir already present in
        // the beat model. The local RC is characteristic impedance times
        // the pump's systemic arterial compliance. DC flow is unchanged.
        let proximal_rc = lines[0].z * wave.aortic_compliance;
        let root = spectrum
            .scale(2. * lines[0].flow / net)
            .mul(y[ROOT].inv())
            .mul(Phasor(1., omega * proximal_rc).inv());
        let mut phase = Phasor(1., 0.);
        let (s, c) = (angle / BINS as f64).sin_cos();
        let basis: [Phasor; BINS] = std::array::from_fn(|_| {
            let old = phase;
            phase = phase.mul(Phasor(c, s));
            old
        });
        for i in 0..N {
            let parent = TREE[i].1;
            transfer[i] = transfer[i].mul(if parent == ROOT {
                root
            } else {
                transfer[parent]
            });
            for (v, b) in pressure[i].iter_mut().zip(&basis) {
                *v += transfer[i].mul(*b).0;
            }
        }
    }
    std::array::from_fn(|i| {
        let lo = pressure[i].iter().copied().fold(0., f64::min);
        let hi = pressure[i].iter().copied().fold(0., f64::max);
        ((lines[i].mean + lo).max(0.), lines[i].mean + hi)
    })
}

// ΔP = aQ + bQ². A short viscous throat plus separation loss, Q in
// mL/min per branch. Femoral tube resistance fit uses both endpoints
// of PMID 8813786, 68–94% AREA loss. Outside this range extrapolation.
fn coefficients(i: usize, d: f64, diam: f64, mu: f64) -> (f64, f64) {
    let area = (1. - d).powi(2);
    let contraction = 1. / area - 1.;
    if i == 10 {
        let x = contraction / (1. / 0.32 - 1.);
        let end: f64 = (1. / 0.06 - 1.) / (1. / 0.32 - 1.);
        return (
            0.0032 * x.powf((77.7f64 / 3.2).ln() / end.ln()),
            0.000009 * x.powf((0.578f64 / 0.009).ln() / end.ln()),
        );
    }
    let radius = diam / 2000.;
    let a = 8. * mu * 0.003 / (PI * radius.powi(4) * PA * 60e6) * (1. / area.powi(2) - 1.);
    let b = 1.52 * RHO / (2. * PA) * (contraction / (PI * radius.powi(2) * 60e6)).powi(2);
    (a, b)
}

pub(crate) fn evaluate(
    st: Stenosis,
    male: bool,
    host: &AutonomicOutput,
    viscosity: f64,
    age: f64,
    wave: Wave,
) -> Result<(Report, f64), String> {
    let co = host.json["baroreflex"]["cardiac_output_l_min"]
        .as_f64()
        .ok_or("missing arterial inflow")?
        * 1000.
        / 60.;
    let map = host.map_mmhg;
    if co <= 0. || map <= 0. || host.hr_bpm <= 0. {
        return Err("invalid arterial boundary".into());
    }
    // A periodic tree depends on its inlet and geometry, never the
    // observation clock. Match all boundary conditions without rounding.
    type Entry = (([u64; 6], Stenosis, Wave), (Report, f64));
    thread_local! {
        static TREES: std::cell::RefCell<std::collections::VecDeque<Entry>> =
            const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
    }
    let key = (
        [
            co,
            map,
            host.hr_bpm,
            viscosity,
            age,
            if male { 1. } else { 0. },
        ]
        .map(f64::to_bits),
        st,
        wave,
    );
    TREES.with(|cache| {
        let mut trees = cache.borrow_mut();
        if let Some((_, tree)) = trees.iter().find(|(k, _)| *k == key) {
            return Ok(tree.clone());
        }
        let tree = solve_tree(st, male, host.hr_bpm, viscosity, co, map, age, &wave)?;
        if trees.len() == 8 {
            trees.pop_front();
        }
        trees.push_back((key, tree.clone()));
        Ok(tree)
    })
}

// Mechanical systole shortens less than RR. Follow the pump's HR^0.45
// activation scaling, with an illustrative 0.36-cycle systolic window
// at 66 bpm (~327 ms, peak plus early relaxation). Sugiura et al.
// PMID 3578048 supports the direction, not these model coefficients.
// Keep the fractional bin so small rate changes do not move an entire bin.
fn systolic_fraction(hr: f64) -> f64 {
    0.36 * (hr / 66.).powf(0.45)
}

fn solve_tree(
    st: Stenosis,
    male: bool,
    hr: f64,
    viscosity: f64,
    co: f64,
    map: f64,
    age: f64,
    wave: &Wave,
) -> Result<(Report, f64), String> {
    let body = if male { 1.04 } else { 0.96 };
    let mu = viscosity * 0.001;
    let mut lines = [Line::default(); N];
    let mut focal = Named(Vec::with_capacity(5));
    let mut drops = [0.; N];
    let mut renal_ratio = 1.;
    let mut spare = 0.;
    let mut conduit_c = 0.;
    // Relative incremental wall modulus with faster ageing of elastic
    // conduits (ACCT, PMID 16256881). Moens-Korteweg c scales as sqrt(E).
    let years = (age - 25.).clamp(-7., 85.);
    let stiff = 1. + 0.012 * years + 0.00056 * years * years;
    let mut sides = Named(Vec::with_capacity(5));
    for (i, &(name, _, len, diam, n, share)) in TREE.iter().enumerate() {
        let l = &mut lines[i];
        let radius = diam * body / 2000.;
        let cross = PI * radius * radius;
        let length = len * body / 1000.;
        // Elastic power law and pressure-dependent tangent stiffness.
        let elastic = (radius / 0.0075).min(1.);
        let c =
            5.5 * (0.018 / radius).powf(0.30) * (map / 90. * (1. + elastic * (stiff - 1.))).sqrt();
        l.z = RHO * c / (cross * n * PA * 1e6);
        l.delay = length / c;
        l.cap = 1. / (c * c);
        conduit_c += l.delay / l.z;
        l.resistance = 8. * mu * length / (PI * radius.powi(4) * n * PA * 1e6);
        l.outlet = co * share;
        let (pair, reserve) = match i {
            2 => (
                [
                    st.left.carotid.unwrap_or(0.),
                    st.right.carotid.unwrap_or(0.),
                ],
                1.8,
            ),
            4 => (
                [
                    st.left.brachial.unwrap_or(0.),
                    st.right.brachial.unwrap_or(0.),
                ],
                3.,
            ),
            8 => (
                [
                    st.left.renal.unwrap_or(st.renal),
                    st.right.renal.unwrap_or(st.renal),
                ],
                1.85,
            ),
            10 => (
                [
                    st.left.femoral.unwrap_or(st.femoral),
                    st.right.femoral.unwrap_or(st.femoral),
                ],
                3.,
            ),
            11 => (
                [st.left.coronary.unwrap_or(st.coronary), st.right.coronary.unwrap_or(st.coronary)],
                3.2,
            ),
            _ => continue,
        };
        let q0 = l.outlet * 60. / n;
        let mut avg = [0.; 6];
        let mut pair_result = [Limb::default(); 2];
        // Reduced LV territory weights: two left-supplied equivalents and
        // one right-supplied equivalent, all subject to the same LV wave.
        // No inference about coronary dominance or RV perfusion.
        let uniform = i == 11 && pair[0] == pair[1];
        let pv = wave.ra.max(wave.edp).max(0.).min(map * 0.98);
        let systole = if i == 11 { systolic_fraction(hr) } else { 0. };
        let pressure = if i == 11 { map - pv } else { map };
        let mut diastolic_flow = 0.;
        let mut endo = 0.;
        for (side, d) in pair.into_iter().enumerate() {
            let (a, b) = coefficients(i, d, diam * body, mu);
            let solve = |reserve: f64| {
                let mut sum = [0.; 4];
                let bins = if i == 11 { wave.lv.len() } else { 1 };
                for (k, &p) in wave.lv[..bins].iter().enumerate() {
                    let z = map / (q0 * reserve) + a;
                    let conduct = |head: f64| 2. * head / (z + (z * z + 4. * b * head).sqrt());
                    // Use the live LV wave, already rate-dependent, including
                    // residual compression during early diastolic relaxation.
                    // Apply the bed's transmission factor to excess LV pressure
                    // above the filling floor, not to the floor itself.
                    let flow = if i == 11 {
                        let weight = (k as f64 + 1. - systole * bins as f64).clamp(0., 1.);
                        let excess = (p - pv).max(0.);
                        let bulk = conduct((map - pv - 0.8 * excess).max(0.));
                        sum[2] += weight * bulk;
                        // Subendocardial limiting case: full LV pressure
                        // transmission, same stenosis, only diastolic supply.
                        // This is a parallel diagnostic, not a second outlet.
                        sum[3] += weight * conduct((map - pv - excess).max(0.));
                        bulk
                    } else {
                        conduct(map)
                    };
                    sum[0] += flow;
                    sum[1] += flow * (a + b * flow);
                }
                [
                    sum[0] / bins as f64,
                    sum[1] / bins as f64,
                    sum[2] / sum[0].max(1e-12),
                    sum[3] / bins as f64,
                ]
            };
            let [q, dp, diastolic_flow_fraction, _] = solve(1.);
            let [hyper, h_dp, _, endo_supply] = solve(reserve);
            let weight = if uniform { 1. } else if i == 11 { (2 - side) as f64 / n } else { 0.5 };
            for (v, x) in avg.iter_mut().zip([q, dp, hyper, h_dp, d, a + 2. * b * q]) {
                *v += x * weight;
            }
            diastolic_flow += weight * q * diastolic_flow_fraction;
            endo += weight * endo_supply;
            pair_result[side] = Limb {
                branch_ml_min: q,
                diameter_loss: d,
                ffr: 1. - h_dp / pressure,
            };
            if uniform {
                pair_result[1] = pair_result[0];
                break;
            }
        }
        let [q, dp, hyper, h_dp, d, slope] = avg;
        let [left, right] = pair_result;
        let branches = if i == 11 {
            Branch::Coronary {
                back_pressure_mmhg: pv,
                diastolic_flow_fraction: diastolic_flow / q.max(1e-12),
                diastolic_fraction: 1. - systole,
                diastolic_time_ms: 60_000. * (1. - systole) / hr,
                left,
                right,
                subendocardial_diastolic_capacity_ml_beat: endo / hr,
                subendocardial_reserve_ratio: endo / q0,
            }
        } else {
            Branch::Paired { left, right }
        };
        sides.0.push((name, branches));
        let ratio = (q / q0).min(1.);
        if i == 8 {
            renal_ratio = ratio;
        }
        spare += l.outlet * (1. - ratio);
        l.outlet *= ratio;
        l.loss = slope * 60. / n;
        drops[i] = dp;
        focal.0.push((
            name,
            StenoticBed {
                branch_ml_min: q,
                diameter_loss: d,
                drop_mmhg: dp,
                ffr: 1. - h_dp / pressure,
                hyperemic_drop_mmhg: h_dp,
                hyperemic_ml_min: hyper,
            },
        ));
    }
    sides.sort();
    focal.sort();
    // Distribute displaced flow in proportion to unmodelled bed conductance.
    for i in [3, 5, 6, 7, 9] {
        lines[i].outlet += spare * TREE[i].5 / 0.46;
    }
    for i in (0..N).rev() {
        lines[i].flow += lines[i].outlet;
        if i > 0 {
            lines[TREE[i].1].flow += lines[i].flow;
        }
    }
    // Discharge toward the right atrium, not atmospheric pressure.
    let svr = (map - wave.ra.clamp(0., 0.98 * map)) / co;
    // Equivalent terminal compliance scales with body surface and
    // inverse distending pressure. Distribute by bed size and inverse
    // local squared wave speed (Bramwell-Hill). Calibrated reduction,
    // not a direct measurement of peripheral volume.
    let peripheral_c = 0.16 * body.powi(2) * 90. / map / stiff.sqrt();
    let weights: f64 = lines.iter().map(|l| l.outlet * l.cap).sum();
    for i in 0..N {
        let j = TREE[i].1;
        let (p, t) = if i == 0 {
            (map, 0.)
        } else {
            (lines[j].mean, lines[j].t)
        };
        let l = &mut lines[i];
        l.t = t + l.delay;
        let dp = drops[i];
        l.mean = (p - l.flow * l.resistance - dp).max(0.001);
        if l.outlet > 0. {
            let r = l.mean / l.outlet;
            l.r1 = l.z.min(r * 0.8);
            l.r2 = r - l.r1;
            l.cap *= peripheral_c * l.outlet / weights;
        } else {
            l.cap = 0.;
        }
    }
    let peaks = waves(&lines, hr, wave);
    let mut vessels = Named(Vec::with_capacity(N));
    let mut residual: f64 = 0.;
    for (i, l) in lines.iter().enumerate() {
        let (name, j, len, _, _, _) = TREE[i];
        let (dbp, sbp) = peaks[i];
        let child: f64 = (i + 1..N)
            .filter(|&k| TREE[k].1 == i)
            .map(|k| lines[k].flow)
            .sum();
        residual = residual.max((l.flow - child - l.outlet).abs());
        vessels.0.push((
            name,
            Vessel {
                c_ml_mmhg: l.cap,
                dbp_mmhg: dbp,
                map_mmhg: l.mean,
                ml_s: l.flow,
                outlet_ml_s: l.outlet,
                parent: TREE.get(j).map(|x| x.0),
                pp_mmhg: sbp - dbp,
                pwv_m_s: len * body / 1000. / l.delay,
                r1: l.r1,
                r2: l.r2,
                sbp_mmhg: sbp,
                transit_ms: l.t * 1000.,
            },
        ));
    }
    vessels.sort();
    let total_c = conduit_c + peripheral_c;
    let result = Report {
        age_years: age,
        aortic_pwv_m_s: (86. + 134. + 160. + 130.) * body / 1000. / lines[7].t,
        brachial_amplification: (peaks[4].1 - peaks[4].0) / (peaks[0].1 - peaks[0].0),
        cardiac_output_ml_s: co,
        compliance_ml_mmhg: total_c,
        mean_residual_ml_s: residual,
        rc_s: svr * total_c,
        resistance_mmhg_s_ml: svr,
        role: "illustrative_linear_1d_rcr",
        sides,
        stenosis: focal,
        vessels,
    };
    Ok((result, renal_ratio))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn coronary_time_partition_is_continuous() {
        for hr in [66., 70., 72.] {
            assert!((0.62..=0.66).contains(&(1. - systolic_fraction(hr))));
        }
        for rate in 30..220 {
            let hr = rate as f64;
            let f = systolic_fraction(hr);
            let g = systolic_fraction(hr + 1.);
            assert!(0. < f && f < g && g < 1.);
            assert!(f / hr > g / (hr + 1.));
            let sum: f64 = (1..=96).map(|i| (i as f64 - 96. * f).clamp(0., 1.)).sum();
            assert!((sum / 96. - (1. - f)).abs() < 1e-14);
        }
    }

    #[test]
    fn femoral_area_converts_to_diameter_before_loss() {
        for (area, rf, sv) in [(0.68_f64, 0.0032, 9e-6), (0.94, 0.0777, 578e-6)] {
            let (a, b) = coefficients(10, 1. - (1. - area).sqrt(), 5.88, 0.0035);
            assert!((a - rf).abs() < 1e-12 && (b - sv).abs() < 1e-12);
        }
    }

    #[test]
    fn continuity_in_nominal_geometry() {
        let share: f64 = TREE.iter().map(|x| x.5).sum();
        assert!((share - 1.).abs() < 1e-12);
        for (i, (_, parent, length, diam, n, _)) in TREE.iter().enumerate() {
            assert!(if i == 0 { *parent == ROOT } else { *parent < i });
            assert!(*length > 0. && *diam > 0. && *n >= 1.);
        }
    }
}

// The field order matches the canonical, sorted JSON object.
#[derive(Clone, serde::Serialize)]
struct Vessel {
    c_ml_mmhg: f64,
    dbp_mmhg: f64,
    pub(crate) map_mmhg: f64,
    ml_s: f64,
    outlet_ml_s: f64,
    parent: Option<&'static str>,
    pp_mmhg: f64,
    pwv_m_s: f64,
    r1: f64,
    r2: f64,
    sbp_mmhg: f64,
    transit_ms: f64,
}

#[derive(Clone, serde::Serialize)]
pub(crate) struct Report {
    age_years: f64,
    aortic_pwv_m_s: f64,
    brachial_amplification: f64,
    cardiac_output_ml_s: f64,
    compliance_ml_mmhg: f64,
    mean_residual_ml_s: f64,
    rc_s: f64,
    resistance_mmhg_s_ml: f64,
    role: &'static str,
    sides: Named<Branch>,
    stenosis: Named<StenoticBed>,
    vessels: Named<Vessel>,
}

// Small fixed vessel sets. Keep the wire order independent of traversal.
#[derive(Clone)]
struct Named<T>(Vec<(&'static str, T)>);
impl<T> Named<T> {
    fn sort(&mut self) {
        self.0.sort_unstable_by_key(|pair| pair.0);
    }
}
impl<T: Serialize> Serialize for Named<T> {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        s.collect_map(self.0.iter().map(|(k, v)| (*k, v)))
    }
}
#[derive(Clone, Copy, Default, Serialize)]
struct Limb {
    branch_ml_min: f64,
    diameter_loss: f64,
    ffr: f64,
}
#[derive(Clone, Serialize)]
#[serde(untagged)]
enum Branch {
    Coronary {
        back_pressure_mmhg: f64,
        diastolic_flow_fraction: f64,
        diastolic_fraction: f64,
        diastolic_time_ms: f64,
        left: Limb,
        right: Limb,
        subendocardial_diastolic_capacity_ml_beat: f64,
        // Hyperaemic diastolic capacity divided by nominal uncompressed
        // branch demand (illustrative sensitivity index, not clinical CFR).
        subendocardial_reserve_ratio: f64,
    },
    Paired {
        left: Limb,
        right: Limb,
    },
}
#[derive(Clone, Serialize)]
struct StenoticBed {
    branch_ml_min: f64,
    diameter_loss: f64,
    drop_mmhg: f64,
    ffr: f64,
    hyperemic_drop_mmhg: f64,
    hyperemic_ml_min: f64,
}
