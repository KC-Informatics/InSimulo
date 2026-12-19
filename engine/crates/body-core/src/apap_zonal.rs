//! Conservative single-bolus model. A recirculating blood parcel passes
//! through all three zones. All substrate and products are mmol APAP
//! equivalents until serialization. No fixed hepatotoxic dose subtraction.
use serde_json::{json, Value};
const MW: f64 = 0.15116; // g/mmol

// GS-APAP formation by purified human CYP2E1, PMID 9548799.
// Preserve the low-substrate whole-body slope from cysteine and
// mercapturate recovery (18759860), not its excretion Km as enzyme Km.
pub(crate) const OX_KM_MM: f64 = 1.3;
const OX_VMAX: f64 = 0.004 * OX_KM_MM / 0.303;
const GSH_PER_KG: f64 = 0.021;
const STRESS_H: f64 = 6.;
pub(crate) const CYP: [f64; 3] = [0.15, 0.65, 2.20];
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Zone {
    pub gsh: f64,
    pub gsh_nadir: f64,
    gsh_initial: f64,
    gsh_synthesized: f64,
    gsh_oxidized: f64,
    paps: f64,
    pub loss: f64,
    sul: f64,
    glu: f64,
    napqi: f64,
    quenched: f64,
    adduct: f64,
    jnk: f64,
    mpt: f64,
    inlet: f64,
    outlet: f64,
}
#[derive(Clone, Copy, Debug)]
pub(crate) struct ApapTrace {
    pub dose: f64,
    pub hours: f64,
    pub nac: Option<f64>,
    pub z: [Zone; 3],
    pub alt: f64,
    pub ast: f64,
    pub nadir: f64,
    pub peak_loss: f64,
    pub peak_alt: f64,
    pub peak_ast: f64,
    gut: f64,
    body: f64,
    renal: f64,
    plasma_l: f64,
}
impl ApapTrace {
    pub fn reserve(&self, w: [f64; 3]) -> f64 {
        let lost: f64 = self.z.iter().zip(w).map(|(z, x)| x * z.loss).sum();
        (1. - lost / 3.).clamp(0., 1.)
    }
    pub fn napqi(&self) -> f64 {
        self.z.iter().map(|z| z.napqi).sum::<f64>() * MW
    }
    pub fn remaining(&self) -> f64 {
        (self.body + self.gut) * MW
    }
    pub fn report(&self) -> Value {
        if self.dose == 0. {
            return Value::Null;
        }
        let mut residual = self.dose / MW - self.body - self.gut - self.renal;
        let zones = self.z.map(|z| {
            residual -= z.glu + z.sul + z.napqi;
            json!({"inlet_mmol_l":z.inlet,"outlet_mmol_l":z.outlet,"sult_mmol":z.sul,
              "ugt_mmol":z.glu,"napqi_mmol":z.napqi,"gsh_conjugated_mmol":z.quenched,
              "cumulative_bound_mmol":z.napqi-z.quenched,"paps_fraction":z.paps,
              "gsh_fraction":z.gsh,"gsh_nadir_fraction":z.gsh_nadir,
              "gsh_initial_mmol":z.gsh_initial,"gsh_synthesized_mmol":z.gsh_synthesized,
              "gsh_oxidized_mmol":z.gsh_oxidized,
              "gsh_remaining_mmol":z.gsh*z.gsh_initial,
              "gsh_residual_mmol":z.gsh_initial*(1.-z.gsh)+z.gsh_synthesized-z.gsh_oxidized-z.quenched,
              "jnk_signal":z.jnk,"mpt_signal":z.mpt,"necrosis":z.loss})
        });
        json!({"role":"illustrative_single_oral_bolus","dose_g":self.dose,
          "unabsorbed_g":self.gut*MW,"systemic_g":self.body*MW,
          "plasma_mg_l":self.body*MW*1000./self.plasma_l,"renal_g":self.renal*MW,
          "zones":zones,"alt_u_l":self.alt,"ast_u_l":self.ast,"residual_mmol":residual,
          "cyp_reserve":self.reserve([0.35,0.85,1.8]),"gng_reserve":self.reserve([1.55,1.,0.45])})
    }
}

// Whole-body apparent Km and Vmax from PMID 18759860. Cysteine/mercapturate
// observations are a proxy for oxidation. Zonation, co-substrate pools and
// stress kinetics are development hypotheses, not human necrosis estimates.
pub(crate) fn simulate(
    dose: f64,
    hours: f64,
    nac: Option<f64>,
    male: bool,
    alcohol: f64,
    flow_ml_min: f64,
) -> ApapTrace {
    let kg = if male { 73. } else { 60. };
    let mut x = ApapTrace {
        dose,
        hours: 0.,
        nac,
        z: [Zone {
            gsh: 1.,
            gsh_nadir: 1.,
            gsh_initial: GSH_PER_KG * kg,
            paps: 1.,
            ..Default::default()
        }; 3],
        alt: 24.,
        ast: 22.,
        nadir: 1.,
        peak_loss: 0.,
        peak_alt: 24.,
        peak_ast: 22.,
        gut: dose / MW,
        body: 0.,
        renal: 0.,
        plasma_l: 0.85 * kg,
    };
    advance(&mut x, hours, male, alcohol, flow_ml_min);
    x
}

// The bus retains only complete grid points. Fractional requests are
// previews and must never repartition a later reaction or a NAC event.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ZonalStepper {
    trace: ApapTrace,
    male: bool,
    host: (f64, f64),
}

fn next_end(t: f64, nac: Option<f64>) -> f64 {
    let end = t + if t < 72. { 0.125 } else { 0.5 };
    nac.filter(|&start| start > t).map_or(end, |start| end.min(start))
}

impl ZonalStepper {
    pub(crate) fn new(dose: f64, nac: Option<f64>, male: bool, host: (f64, f64)) -> Self {
        let trace = simulate(dose, 0., nac, male, host.0, host.1);
        Self { trace, male, host }
    }
    pub(crate) fn can_resume(&self, dose: f64, nac: Option<f64>, host: (f64, f64), time: f64) -> bool {
        self.trace.dose == dose && self.trace.nac == nac && self.host == host && self.trace.hours <= time
    }
    pub(crate) fn at(&mut self, hours: f64) -> ApapTrace {
        debug_assert!(hours >= self.trace.hours);
        let mut t = self.trace.hours;
        while t < hours {
            let end = next_end(t, self.trace.nac);
            if end > hours { break; }
            t = end;
        }
        if t > self.trace.hours {
            advance(&mut self.trace, t, self.male, self.host.0, self.host.1);
        }
        let mut preview = self.trace;
        if hours > t {
            advance(&mut preview, hours, self.male, self.host.0, self.host.1);
        }
        preview
    }
}

// Four time-only factors recur on both fixed grids. Keep the exact
// same expressions for fractional observations and NAC boundaries.
#[inline]
fn interval_factors(dt: f64) -> [f64; 4] {
    let calculate = |h: f64| [
        -(-1.8 * h).exp_m1(),
        -(-0.012 * h).exp_m1(),
        (-std::f64::consts::LN_2 * h / 47.).exp(),
        (-std::f64::consts::LN_2 * h / 17.).exp(),
    ];
    if dt == 0.125 { calculate(0.125) }
    else if dt == 0.5 { calculate(0.5) }
    else { calculate(dt) }
}

/// Advance from a full APAP grid point. Clients preview partial ticks on a copy.
pub(crate) fn advance(x:&mut ApapTrace, hours:f64, male:bool, alcohol:f64, flow_ml_min:f64) {
    let mut t = x.hours;
    x.hours = hours;
    if x.dose == 0. {
        return;
    }
    let nac = x.nac;
    let kg = if male { 73. } else { 60. };
    let q = flow_ml_min * 0.06;
    let induction = 1. + 0.08 * alcohol.clamp(0., 8.);
    while t < hours {
        let end = next_end(t, nac).min(hours);
        let dt = end - t;
        let rescue = nac.is_some_and(|s| t >= s);
        let [absorb, excrete, alt, ast] = interval_factors(dt);
        let absorbed = x.gut * absorb;
        x.gut -= absorbed;
        let volume = (q * dt).min(x.plasma_l);
        let mut parcel = x.body * volume / x.plasma_l;
        x.body -= parcel;
        if volume > 0. {
            parcel += absorbed
        } else {
            x.body += absorbed
        }
        let mut killed = 0.;
        // Freeze pre-step neighbour stress. A paracrine redox wave may
        // spread outwards while the blood parcel moves towards the vein.
        // Only the signal crosses zones, never a second NAPQI dose.
        let stress = [x.z[1].jnk, x.z[2].jnk, 0.];
        for (i, z) in x.z.iter_mut().enumerate() {
            let c = if volume > 0. { parcel / volume } else { 0. };
            z.inlet = c;
            let cells = kg / 3. * (1. - z.loss) * dt;
            let glu = cells * [1.3, 1., 0.7][i] * 0.97 * c / (6.89 + c);
            let sul = cells * 0.011 * z.paps * c / (0.097 + c);
            let ox = cells * OX_VMAX * CYP[i] * induction * c / (OX_KM_MM + c);
            let paps_pool = 0.012 * kg;
            let available = (sul.min(z.paps * paps_pool)) + glu + ox;
            let a = if available > parcel {
                parcel / available
            } else {
                1.
            };
            let sulfate = sul.min(z.paps * paps_pool) * a;
            let reactive = ox * a;
            z.glu += glu * a;
            z.sul += sulfate;
            z.napqi += reactive;
            parcel = (parcel - available * a).max(0.);
            z.outlet = if volume > 0. { parcel / volume } else { 0. };
            z.paps += (1. - z.paps) * dt / 3. - sulfate / paps_pool;
            // Local glutathione capacity, trapping and replenishment. A very
            // small constitutive escape is distinct from the depletion wave.
            let pool = z.gsh_initial;
            let escape = 0.002 / (0.002 + z.gsh.powi(5));
            let bound = (reactive * (1. - escape)).min(z.gsh * pool);
            z.quenched += bound;
            // Only surviving hepatocytes regenerate antioxidant stores.
            // Oxidative stress consumes local GSH as well as propagating
            // to the adjacent shell (preclinical feedback, PMID 36333933).
            let restored = (1. - z.gsh) * (1. - z.loss) * dt * if rescue { 0.75 } else { 0.055 };
            z.gsh_synthesized += restored * pool;
            z.gsh += restored - bound / pool;
            let oxidized = z.gsh * -(-(stress[i] + z.jnk) * dt / STRESS_H).exp_m1();
            z.gsh_oxidized += oxidized * pool;
            z.gsh -= oxidized;
            z.gsh_nadir = z.gsh_nadir.min(z.gsh);
            // Adduction plus impaired antioxidant buffering drive JNK
            // (preclinical mechanism, PMID 33290831). Spare redox capacity
            // covers the first 60% of depletion in this illustrative
            // reduction. NAC replenishes thiols, not dead cells.
            let deficit = (1. - z.gsh / 0.4).max(0.);
            let oxidative = deficit / (deficit + z.gsh);
            // Causal cascade. NAC cannot reverse pre-existing necrosis.
            let death = (1. - z.loss) * (-(-z.mpt * dt / 12.).exp_m1());
            killed += death;
            z.loss += death - z.loss * dt / 240.;
            z.mpt += (z.jnk - z.mpt) * dt / 9.;
            z.jnk +=
                (oxidative * z.adduct.powi(2) / (0.04 + z.adduct.powi(2)) - z.jnk) * dt / STRESS_H;
            z.adduct += (reactive - bound) / pool - z.adduct * dt / 12.;
        }
        x.body += parcel;
        let renal = x.body * excrete;
        x.body -= renal;
        x.renal += renal;
        x.alt = 24. + (x.alt - 24.) * alt + 11000. * killed;
        x.ast = 22. + (x.ast - 22.) * ast + 14500. * killed;
        x.nadir = x.nadir.min(x.z[2].gsh);
        x.peak_loss = x.peak_loss.max(x.z[2].loss);
        x.peak_alt = x.peak_alt.max(x.alt);
        x.peak_ast = x.peak_ast.max(x.ast);
        t = end;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn local_gsh_and_serial_apap_stocks_close_during_and_after_exposure() {
        for male in [true, false] {
            for hours in [0., 0.375, 4., 7.125, 24., 48., 72., 96., 720.] {
                for dose in [1., 4., 12., 25.] {
                    let result = simulate(dose, hours, None, male, 0., 1450.);
                    let report = result.report();
                    assert!(report["residual_mmol"].as_f64().unwrap().abs() < 1e-12);
                    for (i, z) in result.z.iter().enumerate() {
                        assert!(z.gsh >= z.gsh_nadir && (0.0..=1.).contains(&z.gsh));
                        assert!(
                            (z.gsh_initial * (1. - z.gsh) + z.gsh_synthesized
                                - z.gsh_oxidized
                                - z.quenched)
                                .abs()
                                < 1e-12
                        );
                        if i > 0 {
                            assert_eq!(z.inlet, result.z[i - 1].outlet);
                        }
                    }
                }
            }
        }
    }
}
