//! Reduced adult portal/intestinal model. Units L, h, µmol. See R1_PHARMA.md
//! for parameters, evidence grades and restrictions. No AUCR lookup.
use super::lookup_drug_biophysics;

pub(super) fn rb(id: &str) -> f64 {
    match id {
        "midazolam" | "midazolam_iv" => 0.60,
        "diazepam" | "warfarin" | "simvastatin" => 0.58,
        "tacrolimus" => 15.,
        "metoprolol" => 1.13,
        _ => 1., // plasma/blood parity where not specified
    }
}

pub(super) fn ka(id: &str) -> f64 {
    match id {
        "diazepam" => 3.,
        "midazolam" | "rifampicin" | "metoprolol" => 2.,
        "metformin" => 0.51, // IR, Eur J Clin Pharmacol 73 (2017) 981-990
        "omeprazole" => 0.8,
        "sotalol" => 0.75,
        "paroxetine" => 0.908, // oral population prior PMC4577253
        "atorvastatin" => 1.6,
        // Mixing-cylinder absorption: area/volume = 2/r. Reuse
        // Qgut permeabilities (10^-4 cm/s), radius 1.75 cm. Effective
        // rate for dissolved material, not an extended-release model.
        _ => 2. * gut_properties(id).0 * 1e-4 * 3600. / 1.75,
    }
}

pub(super) fn fm(id: &str) -> f64 {
    match id {
        "midazolam" | "midazolam_iv" => 0.94,
        "diazepam" => 0.40, // plus 0.50 via CYP2C19
        "atorvastatin" => 0.85,
        // Lactone hydrolysis to the acid is a parallel exit (CES/PON),
        // not another PXR-inducible oxidation. Reduced pathway shares
        // assumed, not estimated by PMIDs 34045219 or 9321523.
        "simvastatin" => 0.75,
        "tacrolimus" => 0.95,
        "osimertinib" => 0.75,
        "bisoprolol" => 0.8,
        "diclofenac" => 0.5,
        _ => 1., // all nonrenal capacity allocated to the supplied route
    }
}

// Yang Qgut. Effective permeability (10^-4 cm/s) times smooth intestinal
// cylinder area (cm²) converted to L/h. Last column is fu,g CLint,g (L/h).
fn gut_properties(id: &str) -> (f64, f64) {
    match id {
        "midazolam" => (6., 5.),
        "diazepam" => (7., 0.12),
        "atorvastatin" => (1.5, 3.5),
        "simvastatin" => (4., 4.),
        "osimertinib" => (3., 0.5),
        "bisoprolol" => (4., 0.1),
        "tacrolimus" => (1., 1.5),
        _ => (3., 1.),
    }
}

pub(super) fn fg(id: &str, cyp3a: bool, enzyme: f64, flow: f64) -> f64 {
    if !cyp3a {
        return 1.;
    }
    let (peff, intrinsic) = gut_properties(id);
    let perm = peff * 1e-4 * 3000. * 3.6;
    let qv = 18. * flow.max(1e-6);
    let q = perm * qv / (perm + qv);
    let oxidative = if id == "simvastatin" { fm(id) } else { 1. };
    let hydrolysis = intrinsic * (1. - oxidative);
    q / (q + hydrolysis + intrinsic * oxidative * enzyme)
}

pub(super) fn fa(id: &str, pgp: bool) -> f64 {
    match id {
        "metformin" => 0.55,
        "omeprazole" => 0.39 / (1. - 624. / 1450.),
        "atorvastatin" => 0.72 * 0.85,
        _ if pgp => 0.72,
        _ => 1.,
    }
}

// Established oral perpetrator. A stagger is the elapsed time between
// the most recent perpetrator dose and the victim, modulo the interval.
#[derive(Clone, Copy, Default)]
pub(super) struct Schedule {
    pub interval_h: Option<f64>,
    pub stagger_h: f64,
}

#[derive(Clone, Copy)]
pub(super) struct Host {
    pub flow: f64,
    pub size: f64,
    pub albumin: f64,
    pub aag: f64,
    pub gfr: f64,
    pub cyp: f64,
    pub gut: f64,
}

impl Default for Host {
    fn default() -> Self {
        Self {
            flow: 1.,
            size: 1.,
            albumin: 1.,
            aag: 1.,
            gfr: 1.,
            cyp: 1.,
            gut: 1.,
        }
    }
}

const LN2: f64 = std::f64::consts::LN_2;
const N: usize = 96;

// Repeated-dose average. CLint is split into parallel oxidative and
// residual capacity BEFORE applying hepatic flow limitation. The azole
// substrate competes for its own CYP clearance. Solve for free inlet
// consistently with both Fh and Fg, without changing the administered dose.
struct Exposure {
    cl: f64,
    fg: f64,
    fh: f64,
    fu: f64,
    absorbed: f64,
    ke: f64,
    partition: f64,
    residual_cl: f64,
}

fn exposure(bp: super::DrugBiophysics, dose: f64, tau: f64, half: f64, h: Host) -> Exposure {
    let id = bp.id;
    let cl0 = bp.cl_total_healthy_ml_min * 0.06;
    let liver0 = cl0 * (1. - bp.f_renal);
    let intrinsic = liver0 / (1. - liver0 / 87.);
    let binding = if id == "diltiazem" {
        0.7 * h.aag + 0.3 * h.albumin
    } else {
        h.albumin
    };
    let fu = 1. / (1. + (1. / bp.fu_p - 1.) * binding);
    let q = 87. * h.flow;
    let renal = cl0 * bp.f_renal * h.gfr * fu / bp.fu_p;
    let absorbed = bp.typical_dose_mg * dose * 1000. / bp.mw_da * fa(id, bp.pgp_efflux);
    // Unmeasured capacity shares are explicit sensitivity assumptions.
    // Marok Table 1 (36840001): assumed K_m=Ki for KTZ, pKa 6.51.
    // Passive unbound partition uses pH 7.0 vs plasma 7.4. No measured
    // human Kp,uu=2-3 assumed. ITZ unbound Km from 15242978.
    let (fraction, km, partition) = match id {
        "ketoconazole" => (
            0.75,
            0.008,
            (1. + 10f64.powf(6.51 - 7.0)) / (1. + 10f64.powf(6.51 - 7.4)),
        ),
        "itraconazole" => (0.9, 0.0039, 1.),
        // Non-CYP3A Vmax is 10% of CYP3A Vmax at shared Km (19884323).
        "clarithromycin" => (1. / 1.1, f64::INFINITY, 1.),
        _ if bp.cyp_pathway == "CYP3A4" => (1., f64::INFINITY, 1.),
        _ => (0., f64::INFINITY, 1.),
    };
    let intrinsic = intrinsic * fu / bp.fu_p * h.size.powf(0.75);
    let mut activity = 1.;
    let mut e = Exposure {
        cl: cl0,
        fg: 1.,
        fh: 1.,
        fu,
        absorbed,
        ke: 0.,
        partition,
        residual_cl: 0.,
    };
    for _ in 0..48 {
        let capacity = intrinsic * ((1. - fraction) + fraction * h.cyp * activity);
        e.fh = q / (q + capacity);
        e.cl = renal + capacity * e.fh;
        e.residual_cl = intrinsic * (1. - fraction) * e.fh;
        e.fg = fg(id, bp.cyp_pathway == "CYP3A4", activity * h.gut, h.flow);
        let iu = partition * fu * absorbed * e.fg / tau * (e.fh / e.cl + 1. / q);
        let next = 1. / (1. + iu / km);
        if (next - activity).abs() < 1e-12 {
            break;
        }
        activity = next;
    }
    // Ketoconazole oral solution V/F = 88.31 ± 68.72 L (PMID 3767339).
    // Recover V with Fa=1, reference Fg and Fh=1-CLh/Qh. Nonlinear CL
    // makes a fixed terminal half-life inappropriate here. The resulting
    // V is invariant to dose and inhibition, with substantial uncertainty.
    let volume = if id == "ketoconazole" {
        88.31 * fg(id, true, 1., 1.) * (1. - liver0 / 87.)
    } else {
        cl0 * half / LN2
    };
    e.ke = e.cl / (volume * h.size);
    e
}

// A first-order pool with mean proportional to its driver. Periodic
// initial condition via a complete cycle followed by geometric summation.
// Ratios refer to effective concentrations, not fractions of dose.
fn pool(input: &[f64; N], dt: f64, half: f64, ratio: f64) -> [f64; N] {
    let k = LN2 / half;
    let a = -(-dt * k).exp_m1();
    let step = |x: f64, u: &f64| x + a * (ratio * u - x);
    let mut c = input.iter().fold(0., step) / -(-k * dt * N as f64).exp_m1();
    std::array::from_fn(|i| {
        let next = step(c, &input[i]);
        let mean = (c + next) * 0.5;
        c = next;
        mean
    })
}

// Fold the victim's concentration-time curve over one perpetrator cycle.
// Integrate exponential terms analytically over each bin. IV has no
// absorption delay. For midazolam this uses the same 2-compartment
// redistribution, oral convolution and clearance as the PK pulse.
fn weights(id: &str, oral: bool, tau: f64, h: Host, activity: f64) -> [f64; N] {
    let mut w = [0.; N];
    let dt = tau / N as f64;
    let mut add = |a: f64, k: f64| {
        let decay = (-k * dt).exp();
        let mut term = a * (-(-k * dt).exp_m1()) / (k * -(-k * tau).exp_m1());
        for v in &mut w {
            *v += term;
            term *= decay;
        }
    };
    if let Some(bp) = lookup_drug_biophysics(id) {
        let q = 87. * rb(id) * h.flow;
        let base = bp.cl_total_healthy_ml_min * 0.06;
        let liver = base * (1. - bp.f_renal);
        let factor = 1. + fm(id) * (activity * h.cyp - 1.);
        let cl = base * bp.f_renal * h.gfr
            + liver * factor / (1. - liver / (87. * rb(id)) + liver * factor / q);
        if super::dynamic::supported(id) {
            let (vc, vp, _) = super::dynamic::geometry(id, 0.);
            let vss = vc + vp;
            let p = super::dynamic::pulse(id, vss * h.size, 1., cl, oral);
            for term in p.terms {
                add(term.amp_mg_l, term.rate_s_inv * 3600.);
            }
        } else {
            let v = super::distribution_l(id, false, true, bp.mw_da, bp.log_p, bp.fu_p) * h.size;
            let k = cl / v;
            if oral {
                let a = ka(id);
                if (k - a).abs() < 1e-8 {
                    // Repeated equal-rate Bateman limit, t*exp(-k*t).
                    let den = -(-k * tau).exp_m1();
                    let g =
                        |t: f64| (-k * t).exp() * (1. + k * t + k * tau * (-k * tau).exp() / den);
                    for (i, b) in w.iter_mut().enumerate() {
                        *b = g(i as f64 * dt) - g((i + 1) as f64 * dt)
                    }
                } else {
                    add(a / (a - k), k);
                    add(-a / (a - k), a);
                }
            } else {
                add(1., k);
            }
        }
    } else {
        return [1. / N as f64; N];
    }
    let sum = w.iter().sum::<f64>();
    w.map(|x| x / sum)
}

#[derive(Default)]
pub(super) struct Cyp3a {
    drivers: Vec<(f64, [f64; 2], [f64; 2])>,
    competitive: [f64; 2],
    pub uptake_inhibitor: f64,
}
impl Cyp3a {
    #[cfg(test)]
    fn add(&mut self, id: &str, dose: f64, hours: f64) {
        self.add_course(
            id,
            dose,
            hours,
            "midazolam",
            true,
            Schedule::default(),
            Host::default(),
        );
    }

    pub fn add_course(
        &mut self,
        id: &str,
        dose: f64,
        hours: f64,
        victim: &str,
        oral: bool,
        schedule: Schedule,
        h: Host,
    ) {
        // Half-life (h), reversible Ki (µM), effective irreversible loss
        // (h^-1) and KI (µM). Infinity disables reversible parent binding.
        // Site-averaged losses are model assumptions, not microsomal min^-1.
        let (half, ki, kinact, ki_time) = match id {
            "rifampicin" => (3., f64::INFINITY, 0., 1.),
            // PMID 36840001 Table 1. V/F above supersedes the 3.5 h proxy.
            "ketoconazole" => (3.5, 0.008, 0., 1.),
            // Repeated-dose t½ PMID 2848442 regimen B, Ki PMID 31215774.
            "itraconazole" => (36.5, 0.001, 0., 1.),
            "fluconazole" => (30., 10., 0., 1.),
            // Clarithromycin KI 2.25 µM (Polasek 2006, recombinant CYP3A4).
            // 5 h and 0.072/h are effective proxies. PMID 19884323 supports
            // the two-site feedback mechanism but reports different fitted
            // losses (0.4/h liver, 4/h gut at KI 5.3 µM).
            "clarithromycin" => (5., f64::INFINITY, 0.072, 2.25),
            // Diltiazem t½ at 120 mg (PMID 2815230). The parent 0.12/h
            // and KI 1 µM are assumptions. PMID 17293381 supplies the
            // relative inactivation rate of N-desmethyldiltiazem (MA).
            "diltiazem" => (5.5, f64::INFINITY, 0.12, 1.),
            _ => return,
        };
        if dose == 0. || hours <= 0. {
            return;
        }
        let bp = lookup_drug_biophysics(id).unwrap();
        let tau = schedule.interval_h.unwrap_or(24. * bp.dosing_interval_days);
        let dt = tau / N as f64;
        let mut driver_host = h;
        let (e, plasma, inlet, gut, wgut) = {
            let trajectory = |driver_host: Host| {
                let e = exposure(bp, dose, tau, half, driver_host);
                let a = ka(id);
                let k = e.ke;
                let onset = -(-a * hours).exp_m1();
                let systemic = if (a - k).abs() < 1e-8 {
                    onset - a * hours * (-a * hours).exp()
                } else {
                    (a * -(-k * hours).exp_m1() - k * onset) / (a - k)
                };
                let mut plasma = [0.; N];
                let mut inlet = [0.; N];
                let mut gut = [0.; N];
                let mut wgut = [0.; N];
                let absorption = ka(victim);
                let norm = -(-absorption * dt).exp_m1() / -(-absorption * tau).exp_m1();
                for i in 0..N {
                    let t = (i as f64 + 0.5) * dt;
                    wgut[i] = norm * (-absorption * i as f64 * dt).exp();
                    // Keep victim weights. itz_inhibition below owns both
                    // parent and OH/keto/ND exposure (PMIDs 2848442,
                    // 17495874, 15242978). Skip the generic Bateman parent
                    // so the multi-dose capsule is counted exactly once.
                    if id == "itraconazole" { continue; }
                    let phase = (t + schedule.stagger_h).rem_euclid(tau);
                    let fold = |rate: f64| (-rate * phase).exp() / -(-rate * tau).exp_m1();
                    let influx = e.absorbed * a * fold(a) * onset;
                    let bateman = if (a - k).abs() < 1e-8 {
                        fold(a) * (phase + tau / ((a * tau).exp_m1()))
                    } else {
                        (fold(k) - fold(a)) / (a - k)
                    };
                    plasma[i] = e.fu * e.absorbed * e.fg * e.fh * k / e.cl * a * bateman * systemic;
                    inlet[i] = e.partition * (plasma[i] + e.fu * influx * e.fg / (87. * h.flow));
                    // Use unbound plasma fraction as the tissue binding proxy for
                    // incoming luminal drug, not the full dissolved concentration.
                    gut[i] = plasma[i] + e.fu * influx / (18. * h.flow);
                }
                (e, plasma, inlet, gut, wgut)
            };
            // Clarithromycin is both a CYP3A substrate and an inactivator.
            // Solve its own hepatic and intestinal availability with the same
            // turnover as the victim (19884323, 22777148). Renal and non-3A
            // capacity stay available. Do not apply this loop to the victim.
            if id == "clarithromycin" {
                for _ in 0..32 {
                    let (_, _, inlet, gut, _) = trajectory(driver_host);
                    let residual = |site: &[f64; N], kdeg: f64| {
                        let loss = site
                            .iter()
                            .map(|&u| kinact * u / (ki_time + u))
                            .sum::<f64>()
                            / N as f64;
                        1. - loss / (kdeg + loss) * -(-(kdeg + loss) * hours).exp_m1()
                    };
                    let cyp = h.cyp * residual(&inlet, 0.019);
                    let gut = h.gut * residual(&gut, 0.030);
                    let delta = (cyp - driver_host.cyp).abs() + (gut - driver_host.gut).abs();
                    driver_host.cyp = cyp;
                    driver_host.gut = gut;
                    if delta < 1e-10 {
                        break;
                    }
                }
            }
            trajectory(driver_host)
        };
        let k = e.ke;
        let mut ih = inlet.map(|x| x / ki);
        let mut ig = gut.map(|x| x / ki);
        let mut synth = [0.; 2];
        let mut loss = [0.; 2];
        if id == "ketoconazole" {
            // AADAC and UGT share non-CYP capacity equally in this
            // sensitivity model. M1 is short-lived under FMO3 (1 h
            // assumed). M2 is liver-retained, not an added plasma pool.
            // 36840001 Fig 5 supplies the 45.94 h model half-life and
            // uses the M1 inhibition constant for both metabolites.
            let flux = 0.5 * e.residual_cl * k / e.cl;
            let m1 = pool(&plasma, dt, 1., e.partition * flux / LN2);
            let m2 = pool(&m1, dt, 45.94, 45.94);
            for i in 0..N {
                ih[i] += (m1[i] * -(-LN2 * hours).exp_m1()
                    + m2[i] * -(-LN2 * hours / 45.94).exp_m1())
                    / 0.022;
            }
        }
        if id == "itraconazole" {
            (ih, ig) = itz_inhibition(&e, hours, tau, schedule.stagger_h, h);
        }
        for (j, site) in [&inlet, &gut].into_iter().enumerate() {
            if id == "diltiazem" {
                // MA/parent AUC 0.465 averages 0.48 and 0.45 at 60
                // and 120 mg, respectively, with similar half-lives
                // (2815230). Assume equal free fractions and local
                // formation at both sites. MA kinact ~4x, reversible
                // Ki 2.7 uM (17293381). Equal time-dependent KI assumed.
                let ma = pool(site, dt, half, 0.465);
                for i in 0..N {
                    let x = ma[i] * -(-LN2 * hours / half).exp_m1();
                    loss[j] += 4. * kinact * x / (ki_time + x) / N as f64;
                    if j == 0 {
                        ih[i] += x / 2.7
                    } else {
                        ig[i] += x / 2.7
                    }
                }
            }
            for &u in site {
                if id == "rifampicin" {
                    synth[j] += 16. * u / (0.32 + u) / N as f64;
                }
                loss[j] += kinact * u / (ki_time + u) / N as f64;
            }
        }
        if kinact > 0. || id == "rifampicin" {
            self.drivers.push((hours, synth, loss));
        }
        if ki.is_finite() || id == "diltiazem" || id == "clarithromycin" {
            // Average residual enzyme over exposure, then convert to
            // equivalent competitive strength for additive co-inhibitors.
            let mean = |w: &[f64; N], r: &[f64; N]| {
                w.iter()
                    .zip(r)
                    .map(|(a, b)| a * (b / (1. + b)))
                    .sum::<f64>()
            };
            let mut activity = 1.;
            let mut reduction = 0.;
            for _ in 0..16 {
                let w = weights(victim, oral, tau, h, activity);
                reduction = mean(&w, &ih);
                let next = 1. - reduction;
                if (activity - next).abs() < 1e-10 {
                    break;
                }
                activity = next;
            }
            self.competitive[0] += reduction / (1. - reduction);
            if oral {
                let reduction = mean(&wgut, &ig);
                self.competitive[1] += reduction / (1. - reduction);
            }
            if id == "clarithromycin" {
                let w = weights(victim, oral, tau, h, activity);
                self.uptake_inhibitor += w.iter().zip(inlet).map(|(a, b)| a * b / 5.1).sum::<f64>();
            }
        }
    }
    pub fn scales(mut self) -> [f64; 2] {
        self.drivers.sort_by(|a, b| b.0.total_cmp(&a.0));
        let mut result = [1.; 2];
        for (j, kdeg) in [0.019, 0.030].into_iter().enumerate() {
            let (mut production, mut decay) = (kdeg, kdeg);
            for (i, (hours, synth, loss)) in self.drivers.iter().enumerate() {
                production += kdeg * synth[j];
                decay += loss[j];
                let dt = hours - self.drivers.get(i + 1).map_or(0., |d| d.0);
                result[j] += (production / decay - result[j]) * -(-decay * dt).exp_m1();
            }
            result[j] /= 1. + self.competitive[j];
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn azole_feedback_is_mass_balanced_and_dose_dependent() {
        // Test-only nominal 3.5/25 h inputs. Neither sets the production
        // capsule kinetics. This invariant checks CL and Fg independent
        // of residence time, using Km from PMIDs 36840001 and 15242978.
        for (id, half, km) in [("ketoconazole", 3.5, 0.008), ("itraconazole", 25., 0.0039)] {
            let bp = lookup_drug_biophysics(id).unwrap();
            for tau in [12., 24.] {
                let mut previous = bp.cl_total_healthy_ml_min * 0.06;
                for dose in [0.5, 1., 2., 5.] {
                    let e = exposure(bp, dose, tau, half, Host::default());
                    let inlet =
                        e.partition * e.fu * e.absorbed * e.fg / tau * (e.fh / e.cl + 1. / 87.);
                    let activity = 1. / (1. + inlet / km);
                    assert!((e.fg - fg(id, true, activity, 1.)).abs() < 1e-10);
                    assert!(e.cl < previous && e.cl > e.residual_cl);
                    let renal = bp.cl_total_healthy_ml_min * 0.06 * bp.f_renal;
                    assert!((87. * (1. - e.fh) + renal - e.cl).abs() < 1e-11);
                    previous = e.cl;
                    println!(
                        "driver {id} tau {tau} dose {dose} CL/F {} half {} Kpuu {}",
                        e.cl / (fa(id, bp.pgp_efflux) * e.fg * e.fh),
                        LN2 / e.ke,
                        e.partition
                    );
                }
            }
        }
    }

    #[test]
    fn conserved_periodic_pools_and_victim_pulse_weights() {
        let x = std::array::from_fn(|i| if i == 8 { 1. } else { 0. });
        for half in [1., 5.5, 25., 45.94] {
            let y = pool(&x, 0.25, half, 0.465);
            assert!((y.iter().sum::<f64>() - 0.465).abs() < 1e-12);
            assert!(y[0] > 0. && y[9] > y[0]);
        }
        for tau in [12., 24.] {
            let iv = weights("midazolam_iv", false, tau, Host::default(), 1.);
            let po = weights("midazolam", true, tau, Host::default(), 1.);
            assert!(iv[0] > po[0]);
            for w in [iv, po] {
                assert!(w.iter().all(|x| *x > 0.));
                assert!((w.iter().sum::<f64>() - 1.).abs() < 1e-12);
            }
        }
        assert!(fg("simvastatin", true, 0., 1.) < 1.);
    }

    #[test]
    fn active_transporter_separate_from_cyp_and_delayed_inhibitor_onset() {
        let mut start = Cyp3a::default();
        start.add("ketoconazole", 1., 0.);
        assert_eq!(start.scales(), [1., 1.]);
        let mut current = Cyp3a::default();
        current.add("clarithromycin", 1., 24.);
        assert!(current.uptake_inhibitor > 0.);
        let [liver, gut] = current.scales();
        assert!(gut < liver && liver < 1.);
        for dose in [0., 1e-10, 1.] {
            let mut a = Cyp3a::default();
            a.add("rifampicin", dose, 72.);
            a.add("diltiazem", dose, 8.);
            let mut b = Cyp3a::default();
            b.add("diltiazem", dose, 8.);
            b.add("rifampicin", dose, 72.);
            assert_eq!(a.scales(), b.scales());
        }
    }
}

// Digoxin probe: inhibition constants depend on the transported probe.
// Integrate 1/(1+I/Ki) over matched first-order enteral transit rather
// than treating the whole oral dose as an unbound systemic concentration.
// Portal peak is estimated from initial absorption flux and gut blood flow.
// These are sensitivity assumptions, not measured local concentrations.
#[derive(Default)]
pub(super) struct Efflux {
    gut_peak: f64,
    renal: f64,
    biliary: f64,
}
impl Efflux {
    pub(super) fn add(
        &mut self,
        id: &str,
        scale: f64,
        h: Host,
    ) -> Option<(&'static str, &'static str)> {
        // Ki in micromolar, oral availability and nominal unbound fraction.
        // Verapamil and quinidine Ki from PMID 34668334. Ketoconazole
        // Caco-2 digoxin IC50 6.3 uM (FDA NDA 203214 PharmR p110), using
        // the same half-IC50 convention as the two other probes.
        let (name, pmid, ki, availability) = match id {
            "ketoconazole" => ("ketoconazole", "34668334", 6.3 / 2., 0.75),
            "verapamil" => ("verapamil", "2007320", 2., 0.25),
            "quinidine" => ("quinidine", "2295215", 0.8, 0.70),
            "clarithromycin" => {
                // Preserve the established nominal inhibition load, applied
                // only to transporter capacity. Renal secretion: 12848773.
                let load = 1.22 * scale;
                self.renal += load / h.gfr;
                self.gut_peak += load / h.flow;
                return Some(("clarithromycin", "12848773"));
            }
            _ => return None,
        };
        let b = lookup_drug_biophysics(id)?;
        let dose = b.typical_dose_mg * 1000. * scale / b.mw_da;
        let peak = dose * ka(id) / (18. * h.flow);
        let binding = 1. / (1. + (1. / b.fu_p - 1.) * h.albumin);
        let cl = b.cl_total_healthy_ml_min * 0.06 * h.size.powf(0.75);
        let circulating = availability * dose * binding / (cl * 24. * b.dosing_interval_days);
        self.gut_peak += peak / ki;
        self.biliary += (circulating + binding * peak * 18. / 87.) / ki;
        // No fall of renal digoxin clearance with verapamil in 2007320.
        if id != "verapamil" {
            self.renal += circulating / ki;
        }
        Some((name, pmid))
    }
    pub(super) fn apply(self, m: &mut super::DdiModulation, oral: bool) {
        if oral && self.gut_peak > 0. {
            m.gut_pgp_mult *= self.gut_peak.ln_1p() / self.gut_peak;
        }
        m.renal_pgp_mult /= 1. + self.renal;
        m.biliary_pgp_mult /= 1. + self.biliary;
    }
}

// Repeated oral ITZ. Anchor the concentration waveform to an independent
// multiple-dose parent PK study, never to the victim AUC. Regimen B in
// 2848442 reports day 15 Cmax 1070 ng/mL at 4.4 h and t1/2 36.5 h.
// Derive the first-order absorption rate from the peak condition. At
// other sizes and loads the existing saturable CL and F solution sets
// relative exposure and residence time. This avoids interpreting the
// catalog single-dose clearance as a steady-state clearance.
fn capsule_ka() -> f64 {
    let k = LN2 / 36.5;
    // Finite day-15 geometric sums, including the small residual
    // difference between the observed day and the infinite-dose limit.
    let sum = |r: f64| (-360. * r).exp_m1() / (-24. * r).exp_m1();
    let peak = |a: f64| ((a / k) * sum(a) / sum(k)).ln() / (a - k);
    let (mut lo, mut hi) = (k, 4.);
    for _ in 0..48 {
        let mid = (lo + hi) / 2.;
        if peak(mid) > 4.4 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.
}

// Finite superposition at a particular relative victim time. Mean is
// the asymptotic time-average, in micromolar. A fractional course uses
// a fractional final cycle of the geometric series. No jump at onset.
fn oral_profile(mean: f64, k: f64, a: f64, tau: f64, hours: f64, t: f64) -> f64 {
    let duration = (hours / tau).floor() * tau;
    let fraction = (hours - duration) / tau;
    let tail = |r: f64| (-r * t).exp() * (-r * duration).exp_m1() / (-r * tau).exp_m1();
    let shape = if (a - k).abs() < 1e-8 {
        if duration > 0. {
            tail(k) * (t + tau / (k * tau).exp_m1() - duration / (k * duration).exp_m1())
        } else {
            0.
        }
    } else {
        (tail(k) - tail(a)) / (a - k)
    };
    let age = t + duration;
    let partial = if (a - k).abs() < 1e-8 {
        age * (-k * age).exp()
    } else {
        ((-k * age).exp() - (-a * age).exp()) / (a - k)
    };
    mean * k * tau * a * (shape + fraction * partial)
}

fn itz_inhibition(
    e: &Exposure,
    hours: f64,
    tau: f64,
    stagger: f64,
    h: Host,
) -> ([f64; N], [f64; N]) {
    let b = lookup_drug_biophysics("itraconazole").unwrap();
    let reference = exposure(b, 1., 24., 36.5, Host::default());
    let rate = LN2 / 36.5;
    let a = capsule_ka();
    let reference_mean = (1070. / b.mw_da) / oral_profile(1., rate, a, 24., 360., 4.4);
    let relative = (e.absorbed * e.fg * e.fh / e.cl)
        / (reference.absorbed * reference.fg * reference.fh / reference.cl);
    let mean = reference_mean * relative * 24. / tau;
    let k = rate * e.ke / reference.ke;
    // Repeated-dose plasma means, nM (17495874 Table 1), with independent
    // Riccardi binding fractions (26037784). These are apparent systemic
    // product profiles, not three independent doses or three sequential
    // multiplications by an identical parent onset. OH and keto use 24 h
    // proxies, ND uses 64 h as a sensitivity assumption given its observed
    // persistence. Assume these ratios transfer from solution to capsules.
    let free = |fu: f64| 1. / (1. + (1. / fu - 1.) * h.albumin);
    let cp = 1. + 1. / 2.73;
    let oh = 409. / 301. * free(0.017) / 0.0082;
    let keto = 17. / 301. * free(0.010) * cp / 0.007;
    let nd = 20. / 301. * free(0.011) * cp / 0.00044;
    // Unbound CYP3A inhibition constants for parent and OH from 31215774
    // Table 1. Keto and ND use Cheng-Prusoff corrected 15242978 values.
    // At pKa 3.64 weak base trapping is negligible. Use passive partition
    // (pHi 7.0, plasma 7.4), not a fitted hepatic uptake multiplier.
    let partition = (1. + 10f64.powf(3.64 - 7.0)) / (1. + 10f64.powf(3.64 - 7.4));
    let mut hepatic = [0.; N];
    let mut gut = [0.; N];
    for i in 0..N {
        let t = ((i as f64 + 0.5) * tau / N as f64 + stagger).rem_euclid(tau);
        let plasma = oral_profile(mean, k, a, tau, hours, t) * e.fu / 0.001;
        let products = oral_profile(mean, LN2 / 24., a, tau, hours, t) * (oh + keto)
            + oral_profile(mean, LN2 / 64., a, tau, hours, t) * nd;
        let influx = e.absorbed * a * (-a * t).exp() * (-a * hours).exp_m1() / (-a * tau).exp_m1();
        let incoming = e.fu * influx / (0.001 * h.flow);
        hepatic[i] = partition * (plasma + incoming * e.fg / 87.) + products;
        gut[i] = plasma + incoming / 18. + products;
    }
    (hepatic, gut)
}

#[cfg(test)]
mod r3_tests {
    use super::*;

    #[test]
    fn geometric_course_matches_discrete_oral_doses() {
        let a = capsule_ka();
        let k = LN2 / 36.5;
        let tau = 24.;
        let shape = |n: f64, t: f64| oral_profile(1., k, a, tau, n * tau, t);
        let peak = shape(15., 4.4);
        assert!(peak > shape(15., 4.399) && peak > shape(15., 4.401));
        for n in 1..=20 {
            for t in [0., 0.01, 1., 4.4, 8., 16., 23.9] {
                let sum = (0..n)
                    .map(|j| {
                        let lag = t + j as f64 * tau;
                        k * tau * a / (a - k) * ((-k * lag).exp() - (-a * lag).exp())
                    })
                    .sum::<f64>();
                assert!((sum - shape(n as f64, t)).abs() < 1e-12);
                assert!(shape(n as f64 + 0.5, t) >= sum - 1e-12);
            }
        }
        for days in [1., 2., 3., 4., 7., 15.] {
            println!(
                "ITZ daily peak day {days}: {:.6} ng/ml",
                1070. * shape(days, 4.4) / peak
            );
        }
    }

    #[test]
    fn secretion_is_selective_and_oral_absorption_is_route_specific() {
        for p in ["ketoconazole", "verapamil", "quinidine", "clarithromycin"] {
            let mix = [(p, 1.)];
            let ddi = |name, pgp, oral| {
                super::super::compute_ddi_for_victim(name, "none", pgp, oral, &mix).0
            };
            let iv = ddi("digoxin", true, false);
            let po = ddi("digoxin", true, true);
            assert_eq!(iv.gut_pgp_mult, 1.);
            assert!(po.gut_pgp_mult < 1.);
            assert_eq!(iv.biliary_scale(), po.biliary_scale());
            assert_eq!(iv.renal_scale(), po.renal_scale());
            assert_eq!(po.renal_scale() == 1., p == "verapamil");
            assert_eq!(po.biliary_scale() == 1., p == "clarithromycin");
            assert!(ddi("metformin", false, true).is_neutral());
            assert!(ddi("digoxin", false, true).is_neutral());
            println!(
                "{p} gut {}, renal {}, biliary {}",
                po.gut_pgp_mult,
                po.renal_scale(),
                po.biliary_scale()
            );
        }
    }
}
