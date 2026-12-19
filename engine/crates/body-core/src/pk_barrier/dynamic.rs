//! Analytic concentration drives. Rates /s, plasma and effect-site µM
//! unbound. The PK owner's mean AUC supplies the *area* of a single pulse.
//! No numerical dosing loop and no sampling-grid dependence.
use super::{enteric, lookup_drug_biophysics, PkInput};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::BTreeMap;

pub(crate) fn supported(id: &str) -> bool {
    matches!(
        id,
        "metoprolol"
            | "digoxin"
            | "diltiazem"
            | "midazolam"
            | "midazolam_iv"
            | "propofol"
            | "remifentanil"
    )
}

// V1, V2 and Q in L, L, L/h. Reduced reference-adult compartments,
// not fitted to a study Cmax. Keep the catalog diclofenac Vss.
pub(super) fn geometry(id: &str, volume: f64) -> (f64, f64, f64) {
    match id {
        "diclofenac" => (3.5, volume - 3.5, 12.),
        "midazolam" | "midazolam_iv" => (15., 62., 42.),
        "propofol" => (6., 35., 90.),
        "remifentanil" => (5.1, 9.82, 2.05 * 60.),
        "metoprolol" => (30., 145., 80.),
        "digoxin" => (50., 400., 70.),
        "diltiazem" => (30., 180., 60.),
        _ => unreachable!("unknown dynamic drug"),
    }
}

pub(super) fn pulse(id: &str, volume: f64, amount: f64, cl: f64, oral: bool) -> PkInput {
    let (mut v1, mut v2, q) = geometry(id, volume);
    if supported(id) && volume > 0. {
        // Preserve the central/peripheral split at non-reference body sizes.
        let scale = volume / (v1 + v2);
        v1 *= scale;
        v2 *= scale;
    }
    let (k10, k12, k21) = (cl / v1, q / v1, q / v2);
    let sum = k10 + k12 + k21;
    let alpha = (sum + (sum * sum - 4. * k10 * k21).sqrt()) * 0.5;
    let beta = k10 * k21 / alpha;
    let f = (alpha - k21) / (alpha - beta);
    let mut p = PkInput::iv_bolus_2comp(
        amount * f / v1,
        alpha / 3600.,
        amount * (1. - f) / v1,
        beta / 3600.,
    );
    if oral {
        let mut ka = enteric::ka(id) / 3600.;
        if p.terms.iter().any(|x| (x.rate_s_inv - ka).abs() < 1e-10) {
            ka += 1e-9;
        }
        let mut a = 0.;
        for term in &mut p.terms {
            term.amp_mg_l *= ka / (ka - term.rate_s_inv);
            a -= term.amp_mg_l;
        }
        p.terms.push(crate::gen::drugflow::ExpTerm {
            amp_mg_l: a,
            rate_s_inv: ka,
        });
    }
    p
}

// Sum of identically spaced decays including a rectangular infusion
// (duration <= interval). The current administration can be incomplete.
fn train(k: f64, t: f64, tau: f64, duration: f64, last: f64) -> f64 {
    // Read the trough at an exact repeat boundary. A subsequent positive
    // interval owns the next administration, including after checkpointing.
    let n = ((last.min(t) / tau).ceil() - 1.).max(0.);
    let age = t - n * tau;
    let tail = (-k * tau).exp() * (-(-k * n * tau).exp_m1()) / (-(-k * tau).exp_m1());
    let decay = |a: f64| {
        if duration == 0. {
            (-k * a).exp()
        } else {
            (-k * (a - duration).max(0.)).exp() * -(-k * a.min(duration)).exp_m1() / (k * duration)
        }
    };
    // tail contains e^-kτ, so evaluate the completed infusions separately
    // to avoid exp(k*duration) overflow at fast rates.
    if duration > 0. && age < duration && n > 0. {
        decay(age) + decay(age + tau) * (-(-k * n * tau).exp_m1()) / (-(-k * tau).exp_m1())
    } else {
        decay(age) * (1. + tail)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct Clock {
    age: u64,
    last: u64,
    #[serde(with = "super::cns_decimal")]
    input: f64,
    #[serde(with = "super::cns_decimal")]
    cl: f64,
    #[serde(with = "super::cns_decimal")]
    initial: f64,
    #[serde(with = "super::cns_decimal")]
    duration: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    course: Option<Box<Course>>,
}

// A clearance change is not a new prescription. End each group of
// identical pulses at an actual administration boundary, retaining all
// three oral plasma modes and the effect-site tail for earlier groups.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Course {
    prescribed_us: u64,
    #[serde(with = "super::cns_decimal")]
    scale: f64,
    prior: Vec<Epoch>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Epoch {
    until_us: u64,
    #[serde(with = "super::cns_decimal")]
    input: f64,
    #[serde(with = "super::cns_decimal")]
    cl: f64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Sites {
    trains: BTreeMap<String, Clock>,
}

#[derive(Clone, Debug)]
pub(crate) struct Response {
    id: &'static str,
    clock: Clock,
    tau: f64,
    pk: PkInput,
    prior: Vec<(u64, PkInput)>,
    k: f64,
    affinity: f64,
    emax: f64,
}
impl Response {
    fn sample(&self, before: u64) -> (f64, f64) {
        if before > self.clock.age {
            return (0., 0.);
        }
        let age = self.clock.age - before;
        let mut cp = 0.;
        let mut ce = self.clock.initial * (-self.k * (age as f64 / 1e6)).exp();
        let mut start = 0;
        for (end, pk) in &self.prior {
            self.add_train(pk, age - start, end - start, &mut cp, &mut ce);
            if age <= *end {
                return (cp.max(0.), ce.max(0.));
            }
            start = *end;
        }
        self.add_train(&self.pk, age - start, self.clock.last - start, &mut cp, &mut ce);
        (cp.max(0.), ce.max(0.))
    }

    fn add_train(&self, pk: &PkInput, age: u64, last: u64, cp: &mut f64, ce: &mut f64) {
        let t = age as f64 / 1e6;
        let modal = |k| train(k, t, self.tau, self.clock.duration, last as f64 / 1e6);
        let site = modal(self.k);
        for x in &pk.terms {
            let val = modal(x.rate_s_inv);
            *cp += x.amp_mg_l * val;
            let diff = self.k - x.rate_s_inv;
            let lag = if diff.abs() < self.k * 1e-6 {
                let h = self.k * 1e-5;
                (modal(self.k - h) - modal(self.k + h)) / (2. * h)
            } else {
                (val - site) / diff
            };
            *ce += x.amp_mg_l * self.k * lag;
        }
    }

    pub(crate) fn rate(&self, before: u64) -> f64 {
        let ce = self.sample(before).1;
        1. - self.emax * ce / (self.affinity + ce)
    }
}

#[derive(Default)]
pub(crate) struct CardiacDrive {
    terms: Vec<Response>,
    pub respiratory: bool,
}
impl CardiacDrive {
    pub fn active(&self) -> bool {
        self.terms.iter().any(|r| r.emax > 0.)
    }
    pub fn rate(&self, before: u64) -> f64 {
        self.terms.iter().filter(|r| r.emax > 0.).fold(1., |hr, r| {
            hr * r.rate(before)
        })
    }
    pub fn regime(&self, end: u64) -> String {
        format!(
            "{:?}",
            self.terms
                .iter()
                .filter(|r| r.emax > 0.)
                .map(|r| (
                    r.id,
                    end.saturating_sub(r.clock.age),
                    r.clock.input,
                    r.clock.cl,
                    r.clock.duration
                ))
                .collect::<Vec<_>>()
        )
    }

    // Greco-style interaction on dimensionless burdens, with separate
    // hypnosis and ventilatory endpoints. No patient-specific BIS prediction.
    pub(crate) fn surface(&self, before: u64, antagonist: f64) -> (f64, f64) {
        let (mut p, mut m, mut r) = (0., 0., 0.);
        for term in &self.terms {
            if term.emax > 0. {
                continue;
            }
            let u = term.sample(before).1 / term.affinity;
            match term.id {
                "propofol" => p += u,
                "midazolam" | "midazolam_iv" => m += u,
                "remifentanil" => r += u / (1. + antagonist),
                _ => {}
            }
        }
        let h = p + m;
        let hypnosis = h * (1. + r);
        let vent = 0.43 * p + 0.12 * m + 0.77 * r + 0.5 * r * h;
        (1. / (1. + vent), hypnosis / (1. + hypnosis))
    }
}
const METOPROLOL_HALF_MIN: f64 = 45.;

impl Sites {
    /// Prepare one immutable timeline for the pre-pump preview and final
    /// commit. The callback samples PK only at absolute administration times.
    pub(crate) fn metoprolol(
        &self,
        req: &crate::living_body::LivingBodyRequest,
        start: u64,
        end: u64,
        time_varying: bool,
        mut target: impl FnMut(u64) -> Result<(f64, f64), String>,
    ) -> Result<Option<Response>, String> {
        let id = "metoprolol";
        let drug = req.drugs.iter().find(|d| d.id == id && d.dose_scale > 0.);
        let saved = self.trains.get(id);
        let prescribed = drug.map_or(0, |d| (d.start_day * 86_400_000_000.).round_ties_even() as u64);
        let active = drug.filter(|_| (end > prescribed && end > start)
            || (end == 0 && prescribed == 0 && saved.is_none()));
        if active.is_none() && saved.is_none() {
            return Ok(None);
        }
        let bp = lookup_drug_biophysics(id).unwrap();
        let tau = bp.dosing_interval_days * 86400.;
        let period = (tau * 1e6).round() as u64;
        let k = std::f64::consts::LN_2 / (METOPROLOL_HALF_MIN * 60.);
        let response = |clock: Clock| Response {
            id, tau, k, affinity: bp.ic50_um, emax: 0.20,
            pk: pulse(id, 0., clock.input, clock.cl, true),
            prior: clock.course.iter().flat_map(|rx| &rx.prior)
                .map(|e| (e.until_us, pulse(id, 0., e.input, e.cl, true))).collect(),
            clock,
        };
        let mut c = saved.cloned().unwrap_or_default();
        if c.age > start || c.last > c.age || !(0.0..=1e10).contains(&c.input)
            || c.age > 0 && !(0.0000001..=1e5).contains(&c.cl)
            || !(0.0..=tau).contains(&c.duration) || !(0.0..=1e10).contains(&c.initial)
        {
            return Err("invalid saved effect site".into());
        }
        if let Some(rx) = &c.course {
            let mut prev = 0;
            if !rx.scale.is_finite() || rx.scale <= 0. || rx.scale > 10. || rx.prescribed_us > start - c.age
                || rx.prior.iter().any(|e| {
                    let bad = e.until_us <= prev || e.until_us >= c.last || e.until_us % period != 0
                        || !(0.0..=1e10).contains(&e.input) || !(0.0000001..=1e5).contains(&e.cl);
                    prev = e.until_us;
                    bad
                })
            {
                return Err("invalid metoprolol history".into());
            }
        }
        if let Some(d) = active {
            let duration = d.infusion_minutes * 60.;
            let changed = c.course.as_ref().is_some_and(|rx|
                rx.scale != d.dose_scale || rx.prescribed_us != prescribed);
            // Explicit change/restart retains the existing new-course rule.
            // A legacy clock without course metadata resumes its old phase.
            if c.age == 0 || c.last < c.age || changed || c.duration != duration || prescribed > start {
                let off = prescribed.saturating_sub(start);
                let initial = if c.age == 0 { 0. } else {
                    response(c).sample(0).1 * (-k * off as f64 / 1e6).exp()
                };
                c = Clock { initial, duration, ..Default::default() };
            }
            let origin = start.max(prescribed) - c.age;
            let rx = c.course.get_or_insert_with(|| Box::new(Course {
                prescribed_us: prescribed, scale: d.dose_scale, prior: Vec::new(),
            }));
            let mut due = c.age.div_ceil(period) * period;
            c.age = end - origin;
            // The legacy day-zero assay reports a zero-aged site. A
            // positive interval still owns the first administration.
            while due < c.age || (due == 0 && end == 0) {
                let (mean, clear) = target(origin + due)?;
                let cl = clear * 0.06;
                let input = mean * cl * tau / 3600.;
                if due != 0 && (cl != c.cl || input != c.input) {
                    rx.prior.push(Epoch { until_us: due, input: c.input, cl: c.cl });
                }
                c.input = input;
                c.cl = cl;
                // All identical repeats can use the analytic train in O(1).
                if !time_varying {
                    break;
                }
                due += period;
            }
            c.last = c.age;
        } else {
            c.age += end - start;
        }
        Ok(Some(response(c)))
    }

    pub fn empty(&self) -> bool {
        self.trains.is_empty()
    }
    pub fn advance(
        &mut self,
        rows: &mut [Value],
        targets: &BTreeMap<&str, (f64, f64)>,
        drugs: &[crate::living_body::LivingDrugInput],
        elapsed_us: u64,
        dt: u64,
        host_beta: bool,
        metoprolol: Option<Response>,
    ) -> Result<CardiacDrive, String> {
        if self.trains.keys().any(|x| !supported(x)) {
            return Err("unknown effect-site clock".into());
        }
        let mut drive = CardiacDrive::default();
        if let Some(mut term) = metoprolol {
            if host_beta {
                term.emax = 0.;
            }
            let off = term.clock.last < term.clock.age;
            self.record(rows, &mut drive, term, METOPROLOL_HALF_MIN, "beta1", off);
        }
        for (id, half, emax, endpoint) in [
            ("digoxin", 240., 0.10, "av_node"),
            ("diltiazem", 30., 0.12, "calcium_channel"),
            ("midazolam", 5., 0., "sedation_proxy"),
            ("midazolam_iv", 5., 0., "sedation_proxy"),
            ("propofol", 2., 0., "hypnosis_proxy"),
            (
                "remifentanil",
                std::f64::consts::LN_2 / 0.595,
                0.,
                "opioid_proxy",
            ),
        ] {
            if !targets.contains_key(id) && !self.trains.contains_key(id) {
                continue;
            }
            let bp = lookup_drug_biophysics(id).unwrap();
            let k = std::f64::consts::LN_2 / (half * 60.);
            let tau = bp.dosing_interval_days * 86400.;
            let drug = drugs.iter().find(|d| d.id == id);
            let off = ((drug.map_or(0., |d| d.start_day) * 86_400_000_000.).round_ties_even()
                as u64)
                .saturating_sub(elapsed_us)
                .min(dt);
            let (mean, clear) = targets.get(id).copied().unwrap_or_default();
            let cl = clear * 0.06;
            let input = mean * cl * tau / 3600.;
            let duration = drug.map_or(0., |d| d.infusion_minutes * 60.);
            let mut c = self.trains.get(id).cloned().unwrap_or_default();
            if c.course.is_some() || c.age > 3_155_760_000_000_000
                || c.last > c.age
                || !(0.0..=1e10).contains(&c.input)
                || !(0.0000001..=1e5).contains(&c.cl) && c.age > 0
                || !(0.0..=tau).contains(&c.duration)
                || !(0.0..=1e10).contains(&c.initial)
            {
                return Err("invalid saved effect site".into());
            }
            let affinity = match id {
                "midazolam" | "midazolam_iv" => 0.031 * 1000. * bp.fu_p / bp.mw_da,
                "propofol" => 3. * 1000. * bp.fu_p / bp.mw_da,
                "remifentanil" => 0.002 * 1000. * bp.fu_p / bp.mw_da,
                _ => bp.ic50_um,
            };
            let response = |clock: Clock| Response {
                id,
                tau,
                k,
                affinity,
                emax,
                pk: pulse(id, 0., clock.input, clock.cl, bp.is_oral_route()),
                prior: Vec::new(),
                clock,
            };
            if input > 0.
                && (input != c.input || cl != c.cl || duration != c.duration || c.last < c.age)
            {
                let initial = if c.age > 0 {
                    response(c.clone()).sample(0).1 * (-k * off as f64 / 1e6).exp()
                } else {
                    0.
                };
                c = Clock {
                    input,
                    cl,
                    duration,
                    initial,
                    ..Default::default()
                };
            }
            c.age += dt - off;
            if input > 0. {
                c.last = c.age;
            }
            self.record(rows, &mut drive, response(c), half, endpoint, input == 0.);
        }
        Ok(drive)
    }

    fn record(&mut self, rows: &mut [Value], drive: &mut CardiacDrive,
              term: Response, half: f64, endpoint: &str, off: bool) {
        let id = term.id;
        let (cp, ce) = term.sample(0);
        if off && cp + ce < 1e-16 {
            self.trains.remove(id);
            return;
        }
        self.trains.insert(id.into(), term.clock.clone());
        drive.respiratory |= term.emax == 0. && id != "metoprolol";
        let affinity = term.affinity;
        drive.terms.push(term);
        if let Some(v) = rows.iter_mut().find(|v| v["drug_id"] == id) {
            let effect = ce / (affinity + ce);
            v["effect_site"] = json!({"ce_um":ce,"cu_plasma_um":cp,"ec50_unbound_um":affinity,
                "response_fraction":effect,"equilibration_half_min":half,"endpoint":endpoint,
                "scope":"Illustrative two-compartment plasma and effect-site simulation."});
            if id.starts_with("midazolam") {
                v["effect_site"]["eeg_change_pct"] = json!(16.3 * effect);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pulse_clock_only_restarts_on_changed_prescription() {
        let hour = 3_600_000_000;
        let request = |scale| serde_json::from_value(json!({
            "subject":"female_ref", "drugs":[{"id":"metoprolol","dose_scale":scale}]
        })).unwrap();
        let mut sites = Sites::default();
        let first = sites.metoprolol(&request(1.), 0, 5*hour, true, |at| {
            assert_eq!(at, 0);
            Ok((0.12, 900.))
        }).unwrap().unwrap();
        sites.trains.insert("metoprolol".into(), first.clock.clone());
        let resumed = sites.metoprolol(&request(1.), 5*hour, 24*hour, true, |_| {
            panic!("an unscheduled clearance update must never add a dose")
        }).unwrap().unwrap();
        assert_eq!(resumed.clock.age, 24*hour);
        let next = sites.metoprolol(&request(1.), 5*hour, 25*hour, true, |at| {
            assert_eq!(at, 24*hour);
            Ok((0.24, 450.))
        }).unwrap().unwrap();
        assert_eq!(next.sample(hour), resumed.sample(0));
        assert_eq!(next.sample(20*hour), first.sample(0));
        let stopped = sites.metoprolol(&request(0.), 5*hour, 25*hour, true, |_| {
            panic!("withdrawal must not redose")
        }).unwrap().unwrap();
        assert_eq!(stopped.clock.last, 5*hour);
        assert!(stopped.sample(0).1 < next.sample(0).1);
        let changed = sites.metoprolol(&request(0.5), 5*hour, 6*hour, true, |at| {
            assert_eq!(at, 5*hour);
            Ok((0.06, 900.))
        }).unwrap().unwrap();
        assert_eq!(changed.clock.age, hour);
        assert_eq!(changed.clock.initial, first.sample(0).1);
        let mut legacy = json!(sites);
        legacy["trains"]["metoprolol"].as_object_mut().unwrap().remove("course");
        let sites: Sites = serde_json::from_value(legacy).unwrap();
        let old = sites.metoprolol(&request(1.), 5*hour, 24*hour, true, |_| unreachable!()).unwrap().unwrap();
        assert_eq!(old.sample(0), resumed.sample(0));
    }

    #[test]
    fn iv_and_oral_area_and_infusion_edges() {
        for id in [
            "midazolam",
            "midazolam_iv",
            "propofol",
            "remifentanil",
            "diltiazem",
            "metoprolol",
            "digoxin",
            "diclofenac",
        ] {
            let bp = lookup_drug_biophysics(id).unwrap();
            let unit = pulse(id, 15., 1., 20., bp.is_oral_route());
            assert!((unit.auc_inf_mg_s_l() / 3600. - 0.05).abs() < 1e-12);
        }
        let k = 0.1;
        assert_eq!(train(k, 0., 60., 10., 0.), 0.);
        let exact = (1. - (-1f64).exp()) / (10. * k);
        assert!((train(k, 10., 60., 10., 10.) - exact).abs() < 1e-14);
        assert!((train(k, 60., 60., 0., 60.) - (-6f64).exp()).abs() < 1e-14);
        let at = 65.;
        let previous = exact * (-5.5f64).exp();
        let partial = 1. - (-0.5f64).exp();
        assert!((train(k, at, 60., 10., at) - previous - partial).abs() < 1e-14);
    }
}
