//! U5. Opt-in development challenges, not variant interpretation or clinical
//! reference equations. Rates, residual functions and gains are illustrative.
//! Inputs specify resolved functional phenotypes, never raw alleles or aliases.
//! One clock in integer us. For these short, fixed-input assays the checkpoint
//! is a replay cursor: recompute from the same initial state rather than treating
//! a display sample or fractional integration step as a new biological event.
use crate::living_body::LivingBodyRequest;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

const MIN: u64 = 60_000_000;
const DAY: u64 = 1440 * MIN;
type Check<T> = Result<T, String>;
fn range(field: &str, v: f64, lo: f64, hi: f64) -> Check<()> {
    if v.is_finite() && (lo..=hi).contains(&v) {
        Ok(())
    } else {
        Err(format!("reserve_v2.{field} outside {lo}..={hi}"))
    }
}
fn unit(field: &str, v: f64) -> Check<()> {
    range(field, v, 0., 1.)
}
fn one() -> f64 {
    1.
}
fn removed(stock: f64, rate: f64, dt: f64) -> f64 {
    stock * -(-rate * dt).exp_m1()
}

fn mash_glp1_onset_days(reserve_us: u64, prescription_us: u64, glp1_day: f64) -> f64 {
    let reserve_origin_us = prescription_us.saturating_sub(reserve_us);
    if reserve_origin_us == 0 {
        return glp1_day;
    }
    let glp1_us = (glp1_day * DAY as f64).round() as u64;
    if glp1_us <= reserve_origin_us {
        0.0
    } else {
        (glp1_us - reserve_origin_us) as f64 / DAY as f64
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Reserve {
    #[serde(default = "crate::living_body::challenge_default")]
    active: bool,
    adrenal: Option<Adrenal>,
    beta: Option<Beta>,
    respiratory: Option<Respiratory>,
    #[serde(skip_serializing_if = "Option::is_none")]
    mash: Option<crate::tissue_microenv::Mash>,
    #[serde(skip_serializing_if = "Option::is_none")]
    ipf: Option<crate::tissue_microenv::Ipf>,
    #[serde(skip_serializing_if = "Option::is_none")]
    airway: Option<Airway>,
    #[serde(skip)]
    drivers: std::sync::OnceLock<ChallengeDrivers>,
}
pub fn decode<'de, D: serde::Deserializer<'de>>(de: D) -> Result<Option<Reserve>, D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Wire {
        Off(bool),
        Block(Reserve),
    }
    match Option::<Wire>::deserialize(de)? {
        None | Some(Wire::Off(false)) => Ok(None),
        Some(Wire::Off(true)) => Err(serde::de::Error::custom(
            "reserve_v2 requires a typed challenge",
        )),
        Some(Wire::Block(r)) => Ok(r.active.then_some(r)),
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Clock {
    pub elapsed_us: u64,
    protocol_sha256: String,
}
impl Reserve {
    pub fn validate(&self, req: &LivingBodyRequest) -> Check<()> {
        self.bind_challenges(req)?;
        if let Some(q) = self.ipf {
            q.validate()?;
        }
        if self.adrenal.is_none()
            && self.beta.is_none()
            && self.respiratory.is_none()
            && self.mash.is_none()
            && self.ipf.is_none()
            && self.airway.is_none()
        {
            return Err("empty reserve_v2".into());
        }
        if let Some(a) = &self.adrenal {
            a.validate()?;
            let e = &req.endocrine_axes;
            if e.adrenal_insufficiency_severity != 0.
                || e.hydrocortisone_load != 0.
                || e.prednisone_load != 0.
                || e.dexamethasone_load != 0.
                || e.surgical_stress_load != 0.
            {
                return Err("reserve_v2: conflicting adrenal or steroid owner".into());
            }
        }
        if let Some(b) = &self.beta {
            b.validate()?;
            if req.drugs.iter().any(|d| {
                d.dose_scale > 0.
                    && d.start_day <= req.horizon_days
                    && matches!(
                        d.id.as_str(),
                        "empagliflozin" | "dapagliflozin" | "canagliflozin" | "ertugliflozin"
                    )
            }) {
                return Err("use one SGLT2 occupancy in the beta challenge".into());
            }
        }
        if let Some(r) = &self.respiratory {
            r.validate(&req.subject)?;
        }
        for key in req.genes.keys() {
            if matches!(
                key.trim().to_ascii_uppercase().as_str(),
                "ABCC8"
                    | "KCNJ11"
                    | "HNF1A"
                    | "HNF1B"
                    | "CYP21A2"
                    | "CYP11B1"
                    | "SERPINA1"
                    | "GAA"
                    | "SLC5A2"
            ) {
                return Err(format!("ambiguous or duplicate reserve owner: {key}"));
            }
        }
        Ok(())
    }
    pub fn clock(&self, prior: Option<&Clock>, days: f64, subject: &str) -> Check<Clock> {
        let digest = |us: u64| {
            let bytes = match self.drivers.get() {
                Some(d) => serde_json::to_vec(&(subject, self, us, d)),
                None => serde_json::to_vec(&(subject, self, us)),
            };
            bytes
                .map(|bytes| crate::sha256::sha256_hex(&bytes))
                .map_err(|e| e.to_string())
        };
        if let Some(cp) = prior {
            if cp.protocol_sha256 != digest(cp.elapsed_us)? {
                return Err("reserve_v2: protocol or cursor changed during replay".into());
            }
        }
        let elapsed_us = prior
            .map_or(0, |p| p.elapsed_us)
            .checked_add((days * DAY as f64).round_ties_even() as u64)
            .ok_or("invalid reserve clock")?;
        if elapsed_us > 36525 * DAY || (self.beta.is_some() && elapsed_us > DAY) {
            return Err(
                "reserve_v2: beta challenges last at most 24 h, other protocols at most 100 y"
                    .into(),
            );
        }
        Ok(Clock {
            elapsed_us,
            protocol_sha256: digest(elapsed_us)?,
        })
    }
    pub fn adrenal(&self, t: u64) -> Check<Option<AdrenalResult>> {
        self.adrenal.as_ref().map(|a| a.evaluate(t)).transpose()
    }
    pub(crate) fn protection(&self) -> Protection {
        self.respiratory
            .as_ref()
            .map(Respiratory::protection)
            .unwrap_or_default()
    }
    pub fn evaluate(
        &self,
        t: u64,
        adrenal: Option<AdrenalResult>,
        gfr: f64,
        lung: Lung,
        block: BetaAntagonism,
    ) -> Check<Value> {
        self.evaluate_at(t, adrenal, gfr, lung, block, t)
    }

    // A reserve manoeuvre can be attached after a healthy checkpoint.
    // Drug start_day is always on the absolute prescription clock.
    pub(crate) fn evaluate_at(
        &self,
        t: u64,
        adrenal: Option<AdrenalResult>,
        gfr: f64,
        lung: Lung,
        block: BetaAntagonism,
        prescription_us: u64,
    ) -> Check<Value> {
        let mut d = match self.drivers.get() {
            Some(d) => *d,
            None if self.mash.is_none() && self.airway.is_none() => ChallengeDrivers::default(),
            None => return Err("reserve_v2: unbound challenge drivers".into()),
        };
        let days = t as f64 / DAY as f64;
        d.antagonism = block;
        let airway = self.airway.map(|a| a.evaluate(prescription_us, d, &lung));
        let mut out = json!({"active":true,"as_of_us":t,"role":"illustrative_mechanism_challenges_uncalibrated",
            "adrenal":adrenal.map(|a|a.output),
            "beta":self.beta.as_ref().map(|b|b.evaluate(t,gfr)).transpose()?,
            "respiratory":self.respiratory.as_ref().map(|r|r.evaluate(t,lung)).transpose()?});
        if let Some(q) = self.mash {
            let glp1 = d.semaglutide_scale / (0.5 + d.semaglutide_scale);
            // Reserve age `days` runs on [0, t]; convert absolute drug `start_day` onto that
            // reserve-local window so post-checkpoint starts activate on time, future starts
            // stay inactive, and pre-existing drugs never accrue retroactive exposure before `t = 0`.
            let onset = mash_glp1_onset_days(t, prescription_us, d.glp1_day);
            out["mash"] = q.evaluate(days, d.metabolic_load, glp1, onset);
        }
        if let Some(q) = self.ipf {
            out["ipf"] = q.evaluate(days);
        }
        if let Some(v) = airway {
            out["airway"] = v;
        }
        Ok(out)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Adrenal {
    #[serde(default = "one")]
    cyp21a2_activity: f64,
    #[serde(default = "one")]
    cyp11b1_activity: f64,
    #[serde(default)]
    phased_and_pseudogene_resolved: bool,
    stratum: Stratum,
    stimulus_us: Option<u64>,
    #[serde(default)]
    exogenous_cortisol_nmol_l: f64,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "snake_case")]
enum Stratum {
    Reference,
    Carrier,
    PediatricSaltWasting,
    PediatricSimpleVirilising,
    AdultNonclassic,
    Cyp11b1Deficiency,
}

pub struct AdrenalResult {
    pub endogenous: f64,
    pub exogenous: f64,
    pub acth: f64,
    output: Value,
}
// Plasma-equivalent 3 L compartment. Fluxes below are nmol/L/min.
// Michaelis-Menten transfers have one donor debit and an equal recipient
// credit. CYP11B1 in fasciculata is distinct from glomerulosa CYP11B2.
#[derive(Clone, Copy)]
struct Steroids {
    ohp: f64,
    deoxy: f64,
    cortisol: f64,
    progesterone: f64,
    doc: f64,
    acth: f64,
}
impl Steroids {
    fn total(&self) -> f64 {
        self.ohp + self.deoxy + self.cortisol + self.progesterone + self.doc
    }
    fn sample(self, minute: u64, bolus: f64) -> Value {
        json!({"sample_min":minute,"ohp17_nmol_l":self.ohp,"deoxycortisol_11_nmol_l":self.deoxy,
        "endogenous_cortisol_nmol_l":self.cortisol,"doc_nmol_l":self.doc,"progesterone_nmol_l":self.progesterone,
        "pituitary_acth_pmol_l":self.acth,"cosyntropin_equivalent_pmol_l":bolus})
    }
    fn advance(&mut self, a: &Adrenal, bolus: f64, dt: f64) -> (f64, f64) {
        let feedback =
            5.5 * (340. / (self.cortisol + a.exogenous_cortisol_nmol_l).max(12.)).powf(0.8);
        let drive = self.acth + bolus;
        let stim = drive * 22. / (5.5 * (16.5 + drive));
        let source = 4. * stim;
        let side = 0.48 * stim;
        let v21 = dt * 16. * a.cyp21a2_activity * self.ohp / (10. + self.ohp);
        let v11 = dt * 18. * a.cyp11b1_activity * self.deoxy / (9. + self.deoxy);
        let doc_in = dt * 2. * a.cyp21a2_activity * self.progesterone / (5. + self.progesterone);
        let doc_out = dt * 2. * a.cyp11b1_activity * self.doc / (5. + self.doc);
        let alternate = dt * 0.08 * self.ohp;
        let escape = dt * 0.05 * self.deoxy;
        let cleared = dt * 0.0108 * self.cortisol;
        let prog_out = dt * 0.07 * self.progesterone;
        let other_doc = dt * 0.04 * self.doc;
        self.ohp += source * dt - v21 - alternate;
        self.deoxy += v21 - v11 - escape;
        self.cortisol += v11 - cleared;
        self.progesterone += side * dt - doc_in - prog_out;
        self.doc += doc_in - doc_out - other_doc;
        self.acth += (feedback - self.acth) * -(-dt / 15.).exp_m1();
        (
            (source + side) * dt,
            alternate + escape + cleared + prog_out + other_doc + doc_out,
        )
    }
}
impl Adrenal {
    fn validate(&self) -> Check<()> {
        unit("cyp21a2_activity", self.cyp21a2_activity)?;
        unit("cyp11b1_activity", self.cyp11b1_activity)?;
        range(
            "exogenous_cortisol_nmol_l",
            self.exogenous_cortisol_nmol_l,
            0.,
            1500.,
        )?;
        if self.stimulus_us.is_some_and(|t| t > 36525 * DAY) {
            return Err("invalid ACTH event".into());
        }
        let loss21 = self.cyp21a2_activity < 1.;
        let loss11 = self.cyp11b1_activity < 1.;
        let valid = match self.stratum {
            Stratum::Reference => !loss21 && !loss11,
            Stratum::Cyp11b1Deficiency => loss11 && !loss21,
            _ => loss21 && !loss11,
        };
        if !valid || ((loss21 || loss11) && !self.phased_and_pseudogene_resolved) {
            return Err("adrenal: require one phased, locus-resolved residual activity consistent with clinical stratum".into());
        }
        Ok(())
    }
    fn evaluate(&self, t: u64) -> Check<AdrenalResult> {
        let mut s = Steroids {
            ohp: 3.,
            deoxy: 2.,
            cortisol: 340.,
            progesterone: 1.,
            doc: 1.,
            acth: 5.5,
        };
        // Settle the basal feedback loop with no future bolus in the forcing.
        for _ in 0..28800 {
            s.advance(self, 0., 0.1);
        }
        let initial = s.total();
        let mut samples = vec![s.sample(0, 0.)];
        let elapsed = self.stimulus_us.and_then(|start| t.checked_sub(start));
        let mut us = 0;
        let (mut source, mut sinks) = (0., 0.);
        let mut bolus = 0.;
        if let Some(end) = elapsed {
            // Stop the isolated challenge at 48 h. Retain its terminal
            // sample and balance, never extrapolate accumulated fluxes.
            let end = end.min(2 * DAY);
            while us < end {
                let step = (end - us).min(MIN / 10);
                let dt = step as f64 / MIN as f64;
                bolus = 90. * (-(us as f64 / MIN as f64 + 0.5 * dt) / 30.).exp();
                let (i, o) = s.advance(self, bolus, dt);
                source += i;
                sinks += o;
                us += step;
                if us == 30 * MIN || us == 60 * MIN {
                    samples.push(s.sample(us / MIN, 90. * (-(us as f64 / MIN as f64) / 30.).exp()));
                }
            }
            bolus = 90. * (-(us as f64 / MIN as f64) / 30.).exp();
        }
        let residual = (s.total() - initial - source + sinks).abs() / (initial + source).max(1.);
        if residual >= 1e-9 || !residual.is_finite() {
            return Err("steroid balance".into());
        }
        // Conceptual renal salt reserve reflects saturable glomerulosa
        // substrate delivery. CYP11B1 loss leaves CYP11B2 intact.
        let q = self.cyp21a2_activity;
        let aldosterone = 1.02 * q / (0.02 + q);
        // At fixed ACTH and substrate, export instantaneous donor fluxes
        // alongside the integrated steroid balance (3 L reference volume).
        let flux21 = 3. * 16. * q * s.ohp / (10. + s.ohp);
        let flux11 = 3. * 18. * self.cyp11b1_activity * s.deoxy / (9. + s.deoxy);
        let output = json!({"stratum":self.stratum,"samples":samples,"current":s.sample(us/MIN,bolus),
          "flux_21oh_nmol_min":flux21,"flux_11oh_nmol_min":flux11,
          "alternate_steroid_flux_nmol_min":3.*0.08*s.ohp,
          "stimulated":elapsed.is_some(),"aldosterone_reserve_fraction":aldosterone,
          "exogenous_cortisol_nmol_l":self.exogenous_cortisol_nmol_l,
          "compartment_l":3.0,"input_nmol":3.*source,"clearance_and_diversion_nmol":3.*sinks,
          "initial_steroid_nmol":3.*initial,"final_steroid_nmol":3.*s.total(),"relative_residual":residual});
        Ok(AdrenalResult {
            endogenous: s.cortisol,
            exogenous: self.exogenous_cortisol_nmol_l,
            acth: s.acth,
            output,
        })
    }
}

// A single functional measurement per assembled octamer (PMID 15579781,
// PMID 16885549). No inference from a diagnostic label, variant name or phase.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Channel {
    subunit: Subunit,
    open_shift: f64,
    constitutional: bool,
    functional_assay: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
enum Subunit {
    ABCC8,
    KCNJ11,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Beta {
    glucose_mmol_l: f64,
    glucose_clamp: bool,
    #[serde(default)]
    glucose_input_mmol_min: f64,
    #[serde(default)]
    exogenous_insulin_pmol_min: f64,
    /// Explicit absolute filtration for matched-load comparisons. Otherwise
    /// consume the closed-loop absolute GFR, not an indexed eGFR.
    gfr_ml_min: Option<f64>,
    katp: Option<Channel>,
    clamp_open_probability: Option<f64>,
    #[serde(default = "one")]
    hnf1a_pancreatic_reserve: f64,
    #[serde(default = "one")]
    hnf1a_renal_reserve: f64,
    #[serde(default)]
    sglt2_occupancy: f64,
    hnf1b: Option<Development>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Development {
    class: DevelopmentClass,
    pancreatic_volume_fraction: Option<f64>,
    cysts_observed: Option<bool>,
    nephron_reserve: Option<f64>,
    magnesium_mmol_l: Option<f64>,
    mg_reabsorption_fraction: Option<f64>,
    urate_umol_l: Option<f64>,
    urate_fractional_excretion: Option<f64>,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
enum DevelopmentClass {
    #[serde(rename = "17q12_deletion")]
    Deletion,
    #[serde(rename = "intragenic")]
    Intragenic,
}
impl Development {
    fn output(&self, gfr: f64) -> Value {
        // ERKNet 39156164. Relative cohort associations are metadata, never
        // individual transition probabilities or multipliers on measured GFR.
        let (ckd, mg, ua) = match self.class {
            DevelopmentClass::Deletion => (0.29, 2.12, 0.57),
            DevelopmentClass::Intragenic => (1., 1., 1.),
        };
        let loss = self
            .magnesium_mmol_l
            .zip(self.mg_reabsorption_fraction)
            .map(|(m, r)| gfr * 0.001 * m * 0.7 * (1. - r));
        let urate = self
            .urate_umol_l
            .zip(self.urate_fractional_excretion)
            .map(|(u, fe)| gfr * 0.001 * u * fe);
        json!({"observations":self,"urate_urine_umol_min":urate,"illustrative_mg_filtered_fraction":0.7,"mg_urine_mmol_min":loss,
          "cohort_only_hr_vs_intragenic":{"pmid":"39156164","ckd3":ckd,"hypomagnesaemia":mg,"hyperuricaemia":ua}})
    }
}
impl Beta {
    fn validate(&self) -> Check<()> {
        range("glucose_mmol_l", self.glucose_mmol_l, 1., 40.)?;
        range(
            "glucose_input_mmol_min",
            self.glucose_input_mmol_min,
            0.,
            10.,
        )?;
        range(
            "exogenous_insulin_pmol_min",
            self.exogenous_insulin_pmol_min,
            0.,
            5000.,
        )?;
        if let Some(v) = self.gfr_ml_min {
            range("absolute GFR", v, 0., 250.)?;
        }
        if let Some(c) = &self.katp {
            if !c.constitutional || !c.functional_assay {
                return Err(
                    "K-ATP requires confirmed constitutional functional phenotype, no focal calls"
                        .into(),
                );
            }
            range("open_shift", c.open_shift, -1., 1.)?;
        }
        if let Some(p) = self.clamp_open_probability {
            unit("clamp_open_probability", p)?;
        }
        unit("hnf1a_pancreatic_reserve", self.hnf1a_pancreatic_reserve)?;
        unit("hnf1a_renal_reserve", self.hnf1a_renal_reserve)?;
        unit("sglt2_occupancy", self.sglt2_occupancy)?;
        if let Some(h) = &self.hnf1b {
            for v in [
                h.nephron_reserve,
                h.pancreatic_volume_fraction,
                h.mg_reabsorption_fraction,
            ]
            .into_iter()
            .flatten()
            {
                unit("developmental fraction", v)?;
            }
            if let Some(m) = h.magnesium_mmol_l {
                range("magnesium", m, 0.01, 5.)?;
            }
            if let Some(fe) = h.urate_fractional_excretion {
                range("fractional urate excretion", fe, 0., 3.)?;
            }
            if let Some(u) = h.urate_umol_l {
                range("urate", u, 0., 3000.)?;
            }
        }
        Ok(())
    }
    fn flux(&self, g: f64, gfr: f64) -> BetaFlux {
        let atp = 1. + 4. * g * g / (36. + g * g);
        let adp = 0.2 + 0.8 / (1. + g / 5.);
        let basal = 1. / (1. + (atp / (4. * adp)).powi(3));
        let shift = self.katp.as_ref().map_or(0., |k| k.open_shift);
        let open = self.clamp_open_probability.unwrap_or(if shift >= 0. {
            basal + (1. - basal) * shift
        } else {
            basal * (1. + shift)
        });
        let conductance = 0.5 * open;
        let depolarised = 1. / (1. + (conductance / 0.16).powi(4));
        let reserve = self.hnf1a_pancreatic_reserve
            * self
                .hnf1b
                .as_ref()
                .and_then(|h| h.pancreatic_volume_fraction)
                .unwrap_or(1.);
        let release = 700. * reserve * depolarised * g / (2. + g);
        let filtered = g * gfr / 1000.;
        // One saturable Tm, then residual distal uptake, both donor limited.
        let capacity = 1.0 * self.hnf1a_renal_reserve * (1. - self.sglt2_occupancy);
        let reabsorbed = filtered.min(capacity);
        let residual = (filtered - reabsorbed).min(0.15);
        BetaFlux {
            atp_mmol_l: atp,
            adp_mmol_l: adp,
            open_probability: open,
            conductance_ns_pf: conductance,
            depolarised_fraction: depolarised,
            beta_reserve: reserve,
            insulin_release_pmol_min: release,
            c_peptide_release_pmol_min: release,
            filtered_mmol_min: filtered,
            sglt2_mmol_min: reabsorbed,
            residual_uptake_mmol_min: residual,
            urine_glucose_mmol_min: filtered - reabsorbed - residual,
        }
    }
    fn evaluate(&self, t: u64, absolute_gfr: f64) -> Check<Value> {
        // An observed absolute GFR already contains any developmental deficit.
        let renal_capacity = self
            .hnf1b
            .as_ref()
            .and_then(|h| h.nephron_reserve)
            .unwrap_or(1.);
        let gfr = self.gfr_ml_min.unwrap_or(absolute_gfr * renal_capacity);
        let initial = 12. * self.glucose_mmol_l;
        let mut stock = initial;
        let (mut insulin, mut peptide, mut exo) = (0., 0., 0.);
        let (mut production, mut disposal, mut urine, mut clamp) = (0., 0., 0., 0.);
        let (mut rel, mut ci, mut cp, mut cx) = (0., 0., 0., 0.);
        let mut now = 0;
        while now < t {
            let us = (t - now).min(MIN / 4);
            let dt = us as f64 / MIN as f64;
            let f = self.flux(stock / 12., gfr);
            let u = (dt * f.urine_glucose_mmol_min).min(stock);
            let use_g = removed(
                stock - u,
                0.004 + 0.012 * (insulin + exo) / (2000. + insulin + exo),
                dt,
            );
            let feed = self.glucose_input_mmol_min * dt;
            urine += u;
            disposal += use_g;
            production += feed;
            stock += feed - u - use_g;
            if self.glucose_clamp {
                clamp += initial - stock;
                stock = initial;
            }
            let (di, dc, dx) = (
                removed(insulin, 0.14, dt),
                removed(peptide, 0.035, dt),
                removed(exo, 0.14, dt),
            );
            let secreted = dt * f.insulin_release_pmol_min;
            insulin += secreted - di;
            peptide += secreted - dc;
            exo += dt * self.exogenous_insulin_pmol_min - dx;
            rel += secreted;
            ci += di;
            cp += dc;
            cx += dx;
            now += us;
        }
        let ext = self.exogenous_insulin_pmol_min * (t as f64 / MIN as f64);
        let residual = [
            (stock - initial - production - clamp + disposal + urine).abs()
                / (initial + production + clamp.max(0.)),
            (insulin - rel + ci).abs() / rel.max(1.),
            (peptide - rel + cp).abs() / rel.max(1.),
            (exo - ext + cx).abs() / ext.max(1.),
        ]
        .into_iter()
        .fold(0.0_f64, f64::max);
        if residual >= 1e-9 || !residual.is_finite() {
            return Err("beta balance".into());
        }
        Ok(
            json!({"glucose_mmol_l":stock/12.,"glucose_volume_l":12.,"gfr_ml_min":gfr,
            "channel":"4 SUR1 + 4 Kir6.2","current":self.flux(stock/12.,gfr),
            "insulin_pmol_l":insulin/6.,"c_peptide_pmol_l":peptide/12.,"exogenous_insulin_pmol_l":exo/6.,
            "insulin_volume_l":6.,"c_peptide_volume_l":12.,
            "hnf1b":self.hnf1b.as_ref().map(|h|h.output(gfr)),
            "ledger":{"initial_glucose_mmol":initial,"final_glucose_mmol":stock,"exogenous_glucose_mmol":production,
              "net_clamp_mmol":clamp,"disposal_mmol":disposal,"urine_glucose_mmol":urine,
              "equimolar_source_pmol":rel,"insulin_cleared_pmol":ci,"peptide_cleared_pmol":cp,
              "exogenous_insulin_pmol":ext,"exogenous_cleared_pmol":cx,"max_relative_residual":residual}}),
        )
    }
}
#[derive(Serialize)]
struct BetaFlux {
    atp_mmol_l: f64,
    adp_mmol_l: f64,
    open_probability: f64,
    conductance_ns_pf: f64,
    depolarised_fraction: f64,
    beta_reserve: f64,
    insulin_release_pmol_min: f64,
    c_peptide_release_pmol_min: f64,
    filtered_mmol_min: f64,
    sglt2_mmol_min: f64,
    residual_uptake_mmol_min: f64,
    urine_glucose_mmol_min: f64,
}

// Matched-reference manoeuvres. Resistance and compliance are effective
// one-compartment parameters. These are counterfactual litres, never measured
// patient spirometry. The renderer and the age-only % proxy are not inputs.
#[derive(Clone, Copy, Debug, Serialize, Deserialize, Default)]
enum Pi {
    #[default]
    MM,
    MZ,
    ZZ,
    NullNull,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Respiratory {
    #[serde(default)]
    serpina1: Pi,
    plasma_aat_clamp_g_l: Option<f64>,
    gaa: Option<Pompe>,
    reference: Option<Reference>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Pompe {
    adult_lopd: bool,
    limb_residual_activity: f64,
    diaphragm_residual_activity: f64,
    therapy_start_us: Option<u64>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Reference {
    protocol_id: String,
    subject: String,
    age_years: f64,
    height_cm: f64,
    post_bronchodilator: bool,
    effort_fraction: f64,
    fvc_l: f64,
    fev1_l: f64,
    mip_cmh2o: f64,
    limb_force_n: f64,
    dlco_mmol_min_kpa: f64,
    compliance_l_kpa: f64,
    /// Fraction of ventilated volume represented by the remodelled region.
    /// Require an explicit scenario: a local injury is not a whole-lung assay.
    affected_fraction: f64,
    predicted_seated_l: Option<f64>,
    predicted_supine_l: Option<f64>,
}
#[derive(Clone, Copy, Debug, Default, serde::Serialize)]
pub(crate) struct Protection {
    deficit: f64,
    retained_g_day: f64,
    pub offset_days: f64,
}
impl Protection {
    pub fn deficient(self) -> bool {
        self.deficit > 0.
    }
    pub fn retains(self) -> bool {
        self.retained_g_day > 0.
    }
    // AAT modulates the elastase term only. TIMP/MMP and smoke recruitment
    // stay on the native pathway. Basal release permits non-smoker injury.
    pub fn elastase(self, ne: f64) -> f64 {
        if self.deficient() {
            ne + self.deficit * (0.16 + 1.8 * ne)
        } else {
            ne
        }
    }
    fn polymer(self, days: f64) -> f64 {
        removed(self.retained_g_day / 0.02, 0.02, days)
    }
    pub fn stress(self, t: f64) -> f64 {
        let z = self.polymer(self.offset_days + t);
        0.28 * z / (4. + z)
    }
}
pub struct Lung {
    pub alveolar: f64,
    pub fibrosis: f64,
    pub initial_alveolar: f64,
    pub initial_fibrosis: f64,
    pub interval_days: f64,
}
impl Respiratory {
    fn validate(&self, subject: &str) -> Check<()> {
        if let Some(v) = self.plasma_aat_clamp_g_l {
            range("plasma AAT", v, 0., 4.)?;
        }
        if let Some(g) = &self.gaa {
            if !g.adult_lopd {
                return Err("only adult late-onset GAA challenge supported".into());
            }
            unit("limb_residual_activity", g.limb_residual_activity)?;
            unit("diaphragm_residual_activity", g.diaphragm_residual_activity)?;
            if g.therapy_start_us.is_some_and(|t| t > 36525 * DAY) {
                return Err("invalid treatment time".into());
            }
        }
        if let Some(r) = &self.reference {
            if r.subject != subject
                || subject == "both"
                || r.protocol_id.trim().is_empty()
                || r.fev1_l >= r.fvc_l
            {
                return Err(
                    "require a matched single-subject reference with 0 < FEV1 < FVC".into(),
                );
            }
            range("age_years", r.age_years, 18., 105.)?;
            range("height_cm", r.height_cm, 90., 245.)?;
            range("effort", r.effort_fraction, 0.01, 1.)?;
            range("reference FVC", r.fvc_l, 0.1, 15.)?;
            range("reference FEV1", r.fev1_l, 0.01, 15.)?;
            range("MIP", r.mip_cmh2o, 1., 300.)?;
            range("limb force", r.limb_force_n, 1., 10000.)?;
            range("DLCO", r.dlco_mmol_min_kpa, 0.01, 50.)?;
            unit("affected_fraction", r.affected_fraction)?;
            range("compliance", r.compliance_l_kpa, 0.01, 10.)?;
            for x in [r.predicted_seated_l, r.predicted_supine_l]
                .into_iter()
                .flatten()
            {
                range("predicted capacity", x, 0.1, 15.)?;
            }
        }
        Ok(())
    }
    fn rates(&self) -> (f64, f64, f64) {
        // g/day production, secretion, polymer retention. Unsecreted,
        // unretained material is degraded intracellularly. Null makes none.
        match self.serpina1 {
            Pi::MM => (1., 1., 0.),
            Pi::MZ => (1., 0.56, 0.25),
            Pi::ZZ => (1., 0.12, 0.50),
            Pi::NullNull => (0., 0., 0.),
        }
    }
    fn protection(&self) -> Protection {
        let (_, secretion, z) = self.rates();
        // Steady supply and clearance (k=0.2/day, 3 L plasma).
        let c = self.plasma_aat_clamp_g_l.unwrap_or(secretion / 0.6);
        Protection {
            deficit: (1. - 0.6 * c).clamp(0., 1.),
            retained_g_day: z,
            offset_days: 0.,
        }
    }
    fn evaluate(&self, t: u64, lung: Lung) -> Check<Value> {
        let days = t as f64 / DAY as f64;
        let p = self.protection();
        let (production, secreted, retained) = self.rates();
        let z = p.polymer(days);
        let degraded = production - secreted - retained;
        let polymer_disposal = (retained * days - z).max(0.);
        let plasma = self.plasma_aat_clamp_g_l.unwrap_or(secreted / 0.6);
        let clearance = 0.6 * plasma;
        let net_clamp = clearance - secreted;
        let closure = (production * days + net_clamp * days
            - degraded * days
            - clearance * days
            - polymer_disposal
            - z)
            .abs()
            / (production * days).max(1.);
        if closure >= 1e-9 {
            return Err("AAT balance".into());
        }
        let mut out = json!({"serpina1":self.serpina1,"aat_production_g_day":production,"secreted_g_day":secreted,
            "degraded_g_day":degraded,"retained_g_day":retained,"plasma_aat_g_l":plasma,"plasma_volume_l":3.,
            "aat_cleared_g_day":clearance,"external_clamp_net_g_day":net_clamp,
            "elastase_inhibition_fraction":1.-p.deficit,"hepatic_z_polymer_g":z,
            "polymer_disposal_g":polymer_disposal,"hepatic_er_stress":p.stress(days),
            "relative_residual":closure,"mechanics":null});
        let (limb, dia) = self.gaa.as_ref().map_or((1., 1.), |g| {
            (g.limb_residual_activity, g.diaphragm_residual_activity)
        });
        if self
            .gaa
            .as_ref()
            .and_then(|g| g.therapy_start_us)
            .is_some_and(|start| t >= start)
        {
            out["unavailable"] = json!("untreated LOPD censored at therapy");
            return Ok(out);
        }
        let l = Glycogen::at(limb, days);
        let d = Glycogen::at(dia, days);
        out["lysosomal_glycogen"] = json!({"limb":l,"diaphragm":d});
        let Some(r) = &self.reference else {
            out["unavailable"] = json!("matched reference manoeuvre absent");
            return Ok(out);
        };
        let now = r.manoeuvre(lung.alveolar, lung.fibrosis, d.reserve);
        let past = Glycogen::at(dia, (days - lung.interval_days).max(0.));
        let then = r.manoeuvre(lung.initial_alveolar, lung.initial_fibrosis, past.reserve);
        let slope = (lung.interval_days > 0.)
            .then(|| (now.fev1_l - then.fev1_l) * 1000. * 365.25 / lung.interval_days);
        let pp = r.predicted_supine_l.and_then(|pred| {
            (lung.interval_days > 0.).then(|| {
                100. * (now.fvc_supine_l - then.fvc_supine_l) / pred * 365.25 / lung.interval_days
            })
        });
        out["mechanics"] = json!({"matched_reference":r,"current":now,"interval_start":then,
            "interval_days":lung.interval_days,"fev1_change_ml_year":slope,
            "supine_change_percentage_points_year":pp,"limb_force_n":r.limb_force_n*l.reserve});
        Ok(out)
    }
}

#[derive(Serialize)]
struct Glycogen {
    initial_g: f64,
    input_g: f64,
    hydrolysis_g: f64,
    final_g: f64,
    reserve: f64,
}
impl Glycogen {
    fn at(activity: f64, days: f64) -> Self {
        // Two separate lysosomal reference compartments, each initially
        // at wild-type equilibrium. PYGM has no role in these fluxes.
        let initial_g = 0.1;
        let input_g = 0.001 * days;
        let x = 0.01 * activity * days;
        let extra = if x == 0. {
            input_g
        } else {
            input_g * (1. - activity) * (-(-x).exp_m1() / x)
        };
        let final_g = initial_g + extra;
        Self {
            initial_g,
            input_g,
            hydrolysis_g: (input_g - extra).max(0.),
            final_g,
            reserve: 1. / (1. + extra / 0.35),
        }
    }
}
#[derive(Serialize)]
struct Manoeuvre {
    mip_magnitude_cmh2o: f64,
    mip_magnitude_kpa: f64,
    fvc_seated_l: f64,
    fvc_supine_l: f64,
    postural_drop_pct: f64,
    seated_pct_pred: Option<f64>,
    supine_pct_pred: Option<f64>,
    fev1_l: f64,
    dlco_mmol_min_kpa: f64,
    intrinsic_compliance_l_kpa: f64,
    regional_resistance_kpa_s_l: f64,
    expiratory_time_s: [f64; 5],
    expiratory_volume_l: [f64; 5],
}
impl Reference {
    fn manoeuvre(&self, alveolar: f64, fibrosis: f64, dia: f64) -> Manoeuvre {
        // Positive inspiratory pressure magnitude. Accessory muscles supply
        // part of seated pressure. Supine abdominal loading reduces headroom.
        let pressure = self.mip_cmh2o * (0.25 + 0.75 * dia) * 0.0980665;
        // Two parallel regions, calibrated to the same matched healthy
        // manoeuvre. At fixed pressure, volumes and gas transfer add.
        let f = self.affected_fraction;
        let c0 = self.compliance_l_kpa;
        let c1 = c0 * (1. + 0.8 * (1. - alveolar));
        let compliance = c0 + f * (c1 - c0);
        let ceiling = self.fvc_l * self.effort_fraction;
        let available = pressure * self.effort_fraction;
        let capacity = |c: f64, p: f64| ceiling.min(c * p);
        let total = |p: f64| capacity(c0, p) + f * (capacity(c1, p) - capacity(c0, p));
        let seated = total(available);
        let supine = total(available * (0.62 + 0.38 * dia));
        // Passive V(t)=FVC*(1-exp(-t/RC)), invert measured FEV1/FVC for
        // the control time constant. No proxy percentages enter either limb.
        let tau0 = -1. / (-self.fev1_l / self.fvc_l).ln_1p();
        let resistance = tau0 / c0 * (1. + 2. * fibrosis) / alveolar.max(0.15);
        let times = [0., 0.25, 0.5, 1., 3.];
        let curve = times.map(|t| {
            let control = removed(capacity(c0, available), 1. / tau0, t);
            let affected = removed(capacity(c1, available), 1. / (resistance * c1), t);
            control + f * (affected - control)
        });
        Manoeuvre {
            mip_magnitude_cmh2o: pressure / 0.0980665,
            mip_magnitude_kpa: pressure,
            fvc_seated_l: seated,
            fvc_supine_l: supine,
            postural_drop_pct: 100. * (seated - supine) / seated,
            seated_pct_pred: self.predicted_seated_l.map(|x| 100. * seated / x),
            supine_pct_pred: self.predicted_supine_l.map(|x| 100. * supine / x),
            fev1_l: curve[3],
            dlco_mmol_min_kpa: self.dlco_mmol_min_kpa * (1. - f * (1. - alveolar)),
            intrinsic_compliance_l_kpa: compliance,
            regional_resistance_kpa_s_l: resistance,
            expiratory_time_s: times,
            expiratory_volume_l: curve,
        }
    }
}

/// In the absence of a perturbation the host glucose concentration is the
/// boundary condition. Solve secretion/clearance equilibrium without inventing
/// a glucose bolus, and share the same K-ATP gate as the dynamic protocol.
fn resting_beta(glucose: f64, gfr: f64, occupancy: f64, deficiency: f64) -> BetaFlux {
    let mut f = Beta {
        glucose_mmol_l: glucose, glucose_clamp: true, glucose_input_mmol_min: 0.,
        exogenous_insulin_pmol_min: 0., gfr_ml_min: None, katp: None,
        clamp_open_probability: None, hnf1a_pancreatic_reserve: 1.,
        hnf1a_renal_reserve: 1., sglt2_occupancy: occupancy, hnf1b: None,
    }.flux(glucose, gfr);
    f.beta_reserve *= 1. - deficiency;
    f.insulin_release_pmol_min *= 1. - deficiency;
    f.c_peptide_release_pmol_min = f.insulin_release_pmol_min;
    f
}

fn reference(male: bool) -> Reference {
    Reference {
        protocol_id:"illustrative_unmeasured_adult".into(),
        subject:if male {"male_ref"} else {"female_ref"}.into(),
        age_years:35., height_cm:if male {175.} else {165.},
        post_bronchodilator:true, effort_fraction:1., affected_fraction:0.1,
        fvc_l:if male {5.} else {4.}, fev1_l:if male {4.} else {3.2},
        mip_cmh2o:if male {100.} else {80.}, limb_force_n:if male {500.} else {400.},
        dlco_mmol_min_kpa:if male {10.} else {8.}, compliance_l_kpa:0.65,
        predicted_seated_l:None, predicted_supine_l:None,
    }
}

pub(crate) struct Rest {
    pub male: bool,
    pub glucose: f64,
    pub gfr: f64,
    pub sglt2: f64,
    pub insulin_deficiency:f64,
    pub elapsed_us: u64,
}
impl Rest {
    pub fn complete(&self, out: &mut Value, lung: Lung, hpa: &Value) -> Check<()> {
        if out["adrenal"].is_null() {
            // Positive steady roots of the two saturable precursor balances
            // under the HPA owner's ACTH. Cortisol stays under HPA control.
            let acth = hpa["acth_pmol_l"].as_f64().ok_or("missing host ACTH")?;
            let steady = |s:f64, vmax:f64, km:f64, k:f64| {
                let b = vmax + k*km - s;
                2.*s*km / (b + (b*b + 4.*k*s*km).sqrt())
            };
            let src = 4. * acth * 22. / (5.5 * (16.5 + acth));
            let ohp = steady(src,16.,10.,0.08);
            let deoxy = steady(src - 0.08*ohp,18.,9.,0.05);
            out["adrenal"] = json!({"owner":"hpa_adrenal","ohp17_nmol_l":ohp,
                "deoxycortisol_11_nmol_l":deoxy,"pituitary_acth_pmol_l":acth,
                "cortisol_nmol_l":hpa["cortisol_nmol_l"]});
        }
        if out["beta"].is_null() {
            let f = resting_beta(self.glucose,self.gfr,self.sglt2,self.insulin_deficiency);
            out["beta"] = json!({"current":f,"channel":"4 SUR1 + 4 Kir6.2",
                "role":"steady_host_glucose","glucose_mmol_l":self.glucose,"gfr_ml_min":self.gfr,
                "insulin_pmol_l":f.insulin_release_pmol_min/(6.*0.14),
                "c_peptide_pmol_l":f.c_peptide_release_pmol_min/(12.*0.035)});
        }
        let constitutive = out["respiratory"].is_null();
        if constitutive {
            out["respiratory"] = Respiratory { serpina1: Pi::MM,
                plasma_aat_clamp_g_l:None, gaa:None, reference:Some(reference(self.male))
            }.evaluate(self.elapsed_us,lung)?;
            // A resting snapshot is not a matched pair of observed manoeuvres.
            // Only a protocol with a reference interval can estimate a slope.
            if let Some(m) = out["respiratory"]["mechanics"].as_object_mut() {
                for key in ["interval_start","interval_days","fev1_change_ml_year",
                    "supine_change_percentage_points_year"] { m.remove(key); }
            }
        }
        finish_mechanics(out,self.male,constitutive)
    }
}

pub(crate) fn cohort_endpoints(male: bool, glucose: f64, deficiency:f64, gfr: f64, alveolar: f64, fibrosis: f64) -> (f64,f64) {
    (resting_beta(glucose,gfr,0.,deficiency).insulin_release_pmol_min,
        reference(male).manoeuvre(alveolar,fibrosis,1.).fev1_l)
}


// New challenges are opt-in. Capture only immutable external drivers from
// the validated request. Keep them out of client input, but include their
// values in the replay digest. No global cache and no second drug schedule.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize)]
struct ChallengeDrivers {
    metabolic_load: f64,
    semaglutide_scale: f64,
    glp1_day: f64,
    bronchospasm: f64,
    albuterol_mg: f64,
    albuterol_day: f64,
    interval_min: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    blockers: Option<[Blocker; 3]>,
    // Patient concentrations change with time. Only the prescribed
    // schedule belongs in the immutable challenge digest.
    #[serde(skip)]
    antagonism: BetaAntagonism,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize)]
struct Blocker {
    start_min: f64,
    dose_scale: f64,
}

/// Fraction occupied by maintenance antagonists before agonist challenge.
#[derive(Clone, Copy, Debug, Default, Serialize, PartialEq)]
pub struct BetaAntagonism {
    beta1: f64,
    beta2: f64,
}

impl BetaAntagonism {
    pub(crate) fn from_loads(sums: [f64; 2]) -> Self {
        let [beta1, beta2] = sums.map(|x| x / (1. + x));
        Self { beta1, beta2 }
    }

    /// Host adapter for the older, standardized pre/post challenge.
    /// Its 84% nominal relief sets A/EC50 = 0.84/0.16. Scale only the
    /// incremental albuterol response above any independent steroid relief.
    /// This manoeuvre is distinct from the instantaneous timed spirometry.
    pub fn adjust_challenge(self, lung: &mut Value) {
        if self.beta2 == 0. || lung["albuterol_active"] != true {
            return;
        }
        let (Some(pre), Some(post), Some(rev)) = (
            lung["fev1_pre_bronchodilator_pct"].as_f64(),
            lung["fev1_post_bronchodilator_pct"].as_f64(),
            lung["bronchodilator_reversibility_pct"].as_f64(),
        ) else {
            return;
        };
        let retained = (1. - self.beta2) / (1. - 0.84 * self.beta2);
        let independent = if lung["steroid_active"] == true { 0.48 / 0.92 } else { 0. };
        let fraction = independent + (1. - independent) * retained;
        let round = |x: f64| (x * 1000.).round() / 1000.;
        lung["fev1_post_bronchodilator_pct"] = json!(round(pre + fraction * (post - pre)));
        lung["bronchodilator_reversibility_pct"] = json!(round(rev * fraction));
    }
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Airway {
    #[serde(default)]
    copd_remodeling: f64,
    baseline_hr_bpm: Option<f64>,
    baseline_k_mmol_l: Option<f64>,
}

impl Reserve {
    fn bind_challenges(&self, req: &LivingBodyRequest) -> Check<()> {
        if self.mash.is_none() && self.airway.is_none() {
            return Ok(());
        }
        let mut host = ChallengeDrivers::default();
        if let Some(q) = self.mash {
            q.validate()?;
            host.metabolic_load = req.exposures.masld_metabolic_load;
            unit("masld_metabolic_load", host.metabolic_load)?;
            if let Some(d) = req
                .drugs
                .iter()
                .find(|d| d.id == "semaglutide" && d.dose_scale > 0.)
            {
                host.semaglutide_scale = d.dose_scale;
                host.glp1_day = d.start_day;
            }
        }
        if let Some(q) = self.airway {
            unit("copd_remodeling", q.copd_remodeling)?;
            if let Some(hr) = q.baseline_hr_bpm {
                range("baseline_hr_bpm", hr, 30., 200.)?;
            }
            if let Some(k) = q.baseline_k_mmol_l {
                range("baseline_k_mmol_l", k, 2., 8.)?;
            }
            host.bind_airway(req)?;
        }
        if self.drivers.get_or_init(|| host) != &host {
            return Err("reserve_v2: external drives changed after validation".into());
        }
        Ok(())
    }
}

impl ChallengeDrivers {
    fn bind_airway(&mut self, req: &LivingBodyRequest) -> Check<()> {
        self.bronchospasm = req.acute_clinical.asthma_exacerbation_severity;
        unit("bronchospasm", self.bronchospasm)?;
        if let Some(d) = req
            .drugs
            .iter()
            .find(|d| d.id == "albuterol" && d.dose_scale > 0.)
        {
            let drug = crate::pk_barrier::lookup_drug_biophysics("albuterol")
                .ok_or("missing inhaled albuterol catalog entry")?;
            self.albuterol_mg = drug.typical_dose_mg * d.dose_scale;
            self.interval_min = 1440. * drug.dosing_interval_days;
            self.albuterol_day = d.start_day;
            for (slot, id) in crate::pk_barrier::BETA_IDS.iter().enumerate() {
                if let Some(b) = req.drugs.iter().find(|v| v.id == *id && v.dose_scale > 0.) {
                    self.blockers.get_or_insert_with(Default::default)[slot] = Blocker {
                        start_min: 1440. * b.start_day,
                        dose_scale: b.dose_scale,
                    };
                }
            }
        }
        Ok(())
    }
}

/// Reuse the timed manoeuvre even without an explicit reserve assay.
/// A future dose and a zero-dose protocol cannot change the current host.
pub(crate) fn host_airway(
    req: &LivingBodyRequest, time_us: u64, alveolar: f64, scar: f64, block: BetaAntagonism,
) -> Check<Option<Bronchodilation>> {
    let explicit = req.reserve_v2.as_ref().and_then(|r| r.airway);
    if explicit.is_none() && req.acute_clinical.asthma_exacerbation_severity == 0.
        && !req.drugs.iter().any(|d| d.id == "albuterol" && d.dose_scale > 0.)
    {
        return Ok(None);
    }
    let mut d = ChallengeDrivers::default();
    d.bind_airway(req)?;
    d.antagonism = block;
    let minutes = time_us as f64 / MIN as f64;
    if explicit.is_none() && d.bronchospasm == 0. && time_us <= (d.albuterol_day * DAY as f64).round() as u64 {
        return Ok(None);
    }
    let airway = explicit.unwrap_or(Airway {
        copd_remodeling: 0., baseline_hr_bpm: None, baseline_k_mmol_l: None,
    });
    let r = airway.response(minutes, d, alveolar, scar);
    Ok((r.fixed_obstruction > 0. || r.smooth_muscle_tone > 0. || r.delta_hr_bpm > 0.)
        .then_some(r))
}

impl Reserve {
    pub(crate) fn airway_potassium(&self) -> Option<f64> {
        self.airway.and_then(|a| a.baseline_k_mmol_l)
    }
}

// Analytic transit of periodic inhaled pulses into an effect compartment.
// Sum both exponential modes geometrically, including incomplete washout.
// No history loop or phase rounding. Time constants in minutes.
fn effect(minutes: f64, interval: f64, amount: f64, rise: f64, decay: f64) -> f64 {
    if minutes <= 0. || amount == 0. {
        return 0.;
    }
    let prior = (minutes / interval).floor();
    let phase = minutes - prior * interval;
    let tail = |tau: f64| {
        (-(phase + interval) / tau).exp() * (-prior * interval / tau).exp_m1()
            / (-interval / tau).exp_m1()
    };
    let latest = (-phase / decay).exp() * -(-phase * (1. / rise - 1. / decay)).exp_m1();
    amount * decay / (decay - rise) * (latest + (tail(decay) - tail(rise)))
}

#[derive(Clone, Copy, Debug, Serialize)]
pub(crate) struct Bronchodilation {
    pub(crate) fixed_obstruction: f64,
    pub(crate) smooth_muscle_tone: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) beta_antagonism: Option<BetaAntagonism>,
    pub(crate) local_beta2_occupancy: f64,
    pub(crate) systemic_beta2_occupancy: f64,
    pub(crate) raw_kpa_s_l: f64,
    pub(crate) fev1_fvc: f64,
    pub(crate) fvc_pct_predicted: f64,
    pub(crate) fev1_pct_predicted: f64,
    pub(crate) delta_hr_bpm: f64,
    pub(crate) delta_k_mmol_l: f64,
}

impl Airway {
    // Regional resistance scales as r^-4. Smooth muscle can relax, while
    // matrix narrowing, dynamic collapse and lost recoil do not disappear
    // after an inhaled pulse. Invert the healthy 1 s expiratory fraction
    // to obtain RC, then re-integrate passive expiration at the changed RC.
    // 29273246, 16264058. Spillover directions 15189956, 7885977.
    fn response(
        self,
        minutes: f64,
        d: ChallengeDrivers,
        alveolar: f64,
        scar: f64,
    ) -> Bronchodilation {
        let now = (minutes * MIN as f64).round() as u64;
        let onset = (d.albuterol_day * DAY as f64).round() as u64;
        let block = if d.albuterol_mg > 0. && now > onset { d.antagonism } else { BetaAntagonism::default() };
        let minutes = now.saturating_sub(onset) as f64 / MIN as f64;
        let local = effect(minutes, d.interval_min, d.albuterol_mg, 4., 105.);
        let systemic = effect(minutes, d.interval_min, d.albuterol_mg, 20., 130.);
        let pump = effect(minutes, d.interval_min, d.albuterol_mg, 35., 140.);
        // Competitive binding A / (A + EC50 * (1 + sum(I/Kd))).
        // Scale A by free receptor fraction to keep the response surmountable.
        // The sinus drive is a beta1-sensitive proxy. Airway relaxation
        // and the skeletal-muscle potassium pump compete at beta2.
        let local = local * (1. - block.beta2);
        let pump = pump * (1. - block.beta2);
        let cardiac = systemic * (1. - block.beta1);
        let peripheral = systemic * (1. - block.beta2);
        let occupancy = local / (0.055 + local);
        let systemic_occupancy = peripheral / (1.5 + peripheral);
        let fixed = 1. - (1. - self.copd_remodeling) * alveolar * (1. - scar);
        let tone = (d.bronchospasm + (1. - d.bronchospasm) * 0.22 * fixed) * (1. - occupancy);
        let radius = (1. - 0.15 * fixed) * (1. - 0.24 * tone);
        let resistance = 1. / radius.powi(4);
        let ratio = -(-5_f64.ln() / (resistance * (1. + 0.55 * fixed))).exp_m1();
        let fvc = 100. * (1. - 0.16 * fixed);
        Bronchodilation {
            fixed_obstruction: fixed,
            smooth_muscle_tone: tone,
            beta_antagonism: (block.beta2 > 0.).then_some(block),
            local_beta2_occupancy: occupancy,
            systemic_beta2_occupancy: systemic_occupancy,
            raw_kpa_s_l: 0.20 * resistance,
            fev1_fvc: ratio,
            fvc_pct_predicted: fvc,
            fev1_pct_predicted: fvc * (ratio / 0.8),
            delta_hr_bpm: 17. * (cardiac / (1.5 + cardiac)),
            delta_k_mmol_l: -0.78 * pump / (1.25 + pump),
        }
    }
    fn evaluate(self, t: u64, d: ChallengeDrivers, lung: &Lung) -> Value {
        let response = self.response(t as f64 / MIN as f64, d, lung.alveolar, lung.fibrosis);
        let mut out = json!(response);
        out["baseline_hr_bpm"] = json!(self.baseline_hr_bpm);
        out["baseline_k_mmol_l"] = json!(self.baseline_k_mmol_l.unwrap_or(4.2));
        out["evidence_status"] = json!("illustrative");
        out["evidence_pmids"] = json!(["29273246", "16264058", "15189956", "7885977"]);
        if response.beta_antagonism.is_some() {
            out["evidence_pmids"] = json!(["29273246", "16264058", "15189956", "7885977",
                "28400472", "10882399", "15655528"]);
        }
        out
    }
}

// Scale the challenge to the adult reference already used for the resting
// manoeuvre. Restriction reduces available FVC and diffusion, obstruction
// changes the expiratory fraction. A supplied matched assay remains separate.
fn finish_mechanics(out: &mut Value, male: bool, constitutive: bool) -> Check<()> {
    if out["ipf"].is_null() && out["airway"].is_null() {
        return Ok(());
    }
    let r = reference(male);
    let number = |v: &Value| {
        v.as_f64()
            .ok_or_else(|| "missing reserve readout".to_string())
    };
    let (volume, diffusion, compliance) = if !out["ipf"].is_null() {
        let ipf = &mut out["ipf"];
        let volume = number(&ipf["fvc_pct_predicted"])? / 100.;
        let diffusion = number(&ipf["dlco_pct_predicted"])? / 100.;
        ipf["fvc_l"] = json!(volume * r.fvc_l);
        ipf["dlco_mmol_min_kpa"] = json!(diffusion * r.dlco_mmol_min_kpa);
        (volume, diffusion, number(&ipf["relative_compliance"])?)
    } else {
        (1., 1., 1.)
    };
    let flow = if let Some(airway) = out.get_mut("airway") {
        let base_hr = airway["baseline_hr_bpm"]
            .as_f64()
            .unwrap_or(if male { 66. } else { 72. });
        let dk = number(&airway["delta_k_mmol_l"])?;
        let transfer = -dk * if male { 14. } else { 12. };
        airway["baseline_hr_bpm"] = json!(base_hr);
        airway["heart_rate_bpm"] = json!(base_hr + number(&airway["delta_hr_bpm"])?);
        airway["serum_k_mmol_l"] = json!(number(&airway["baseline_k_mmol_l"])? + dk);
        // Redistribution through Na/K-ATPase, not renal potassium loss.
        airway["intracellular_k_gain_mmol"] = json!(transfer);
        airway["extracellular_k_change_mmol"] = json!(-transfer);
        let ratio = number(&airway["fev1_fvc"])?;
        let fvc = number(&airway["fvc_pct_predicted"])? * volume;
        airway["fvc_pct_predicted"] = json!(fvc);
        airway["fev1_pct_predicted"] = json!(number(&airway["fev1_pct_predicted"])? * volume);
        let liters = r.fvc_l * (fvc / 100.);
        airway["fvc_l"] = json!(liters);
        airway["fev1_l"] = json!(liters * ratio);
        Some((liters, ratio))
    } else {
        None
    };
    if constitutive {
        let now = &mut out["respiratory"]["mechanics"]["current"];
        let mut fvc = number(&now["fvc_seated_l"])? * volume;
        if let Some((liters, ratio)) = flow {
            fvc = liters;
            // Effective regional resistance includes expiratory flow
            // limitation. Whole-airway Raw remains a distinct measure.
            let tau = -1. / (-ratio).ln_1p();
            now["regional_resistance_kpa_s_l"] =
                json!(tau / (number(&now["intrinsic_compliance_l_kpa"])? * compliance));
            now["fev1_l"] = json!(liters * ratio);
            now["expiratory_volume_l"] =
                json!([0., 0.25, 0.5, 1., 3.].map(|s| -liters * (s * (-ratio).ln_1p()).exp_m1()));
        } else {
            now["fev1_l"] = json!(number(&now["fev1_l"])? * volume);
            for v in now["expiratory_volume_l"]
                .as_array_mut()
                .ok_or("volume curve missing")?
            {
                *v = json!(number(v)? * volume);
            }
        }
        let supine = number(&now["fvc_supine_l"])? / number(&now["fvc_seated_l"])?;
        now["fvc_seated_l"] = json!(fvc);
        now["fvc_supine_l"] = json!(fvc * supine);
        for (key, factor) in [
            ("dlco_mmol_min_kpa", diffusion),
            ("intrinsic_compliance_l_kpa", compliance),
        ] {
            now[key] = json!(number(&now[key])? * factor);
        }
    }
    Ok(())
}


#[cfg(test)]
mod airway_course_tests {
    use super::*;
    use std::{hint::black_box, time::Instant};
    #[test]
    fn timing_and_geometric_superposition() {
        let q = Airway {
            copd_remodeling: 0.,
            baseline_hr_bpm: None,
            baseline_k_mmol_l: None,
        };
        let d = ChallengeDrivers {
            interval_min: 1440.,
            albuterol_mg: 4.,
            bronchospasm: 1.,
            ..Default::default()
        };
        for minutes in [0., 0.1, 15., 60., 1440., 1480., 7200.25] {
            let single = |t: f64| {
                if t <= 0. {
                    0.
                } else {
                    4. * 140. / 105. * ((-t / 140.).exp() - (-t / 35.).exp())
                }
            };
            let sum: f64 = (0..6).map(|i| single(minutes - i as f64 * 1440.)).sum();
            assert!((effect(minutes, 1440., 4., 35., 140.) - sum).abs() < 1e-12);
            let r = q.response(minutes, d, 1., 0.);
            println!("{minutes} {r:?}");
        }
        let mut times = [0.; 5];
        for x in &mut times {
            let t = Instant::now();
            for j in 0..10000 {
                black_box(q.response(black_box(j as f64 * 0.1), d, 1., 0.));
            }
            *x = t.elapsed().as_secs_f64() * 100.;
        }
        println!("airway kernel us/course {times:?}");
    }
}

#[cfg(test)]
mod beta_challenge_tests {
    use super::*;

    #[test]
    fn standard_manoeuvre_preserves_steroid_and_pre_challenge_flow() {
        let base = json!({
            "fev1_pre_bronchodilator_pct": 59.2, "fev1_post_bronchodilator_pct": 93.472,
            "bronchodilator_reversibility_pct": 57.892, "albuterol_active": true,
            "steroid_active": false
        });
        let mut reversal = Vec::new();
        for id in ["none", "metoprolol", "carvedilol"] {
            let host = crate::pk_barrier::ClosedLoopClinicalState::evaluate(true, 1., 0., 60., 0., 105., 1., 1.);
            let free = crate::pk_barrier::evaluate_catalog_drug_pk_pd(
                id, 1., "heart", &host, &Default::default(), 0., 1.,
            ).unwrap().map_or(0., |row| row.cu_plasma_um);
            let load = crate::pk_barrier::beta_antagonist_load(id, free).unwrap_or_default();
            let mut sample = base.clone();
            BetaAntagonism::from_loads(load).adjust_challenge(&mut sample);
            assert_eq!(sample["fev1_pre_bronchodilator_pct"], base["fev1_pre_bronchodilator_pct"]);
            if id == "none" {
                assert_eq!(sample, base);
            }
            reversal.push(sample["bronchodilator_reversibility_pct"].as_f64().unwrap());
        }
        assert!(reversal[1] > 0.9 * reversal[0] && reversal[1] < reversal[0]);
        assert!(reversal[2] < 0.5 * reversal[0]);
        let mut dual = base.clone();
        dual["steroid_active"] = json!(true);
        dual["fev1_post_bronchodilator_pct"] = json!(96.736);
        BetaAntagonism { beta1: 0., beta2: 1. }.adjust_challenge(&mut dual);
        assert_eq!(dual["fev1_post_bronchodilator_pct"], json!(78.784));
    }
}

#[cfg(test)]
mod mash_chronology_tests {
    use super::*;

    fn load_engine() -> crate::research::ResearchEngine {
        let g = include_str!("../../../../data/routes/research/research_graph.json");
        let c = include_str!("../../../../data/routes/research/signatures_and_drugs.json");
        crate::research::ResearchEngine::from_json(g, c).unwrap()
    }

    #[test]
    fn mash_distinguishes_reserve_age_vs_semaglutide_treatment_age_both_sexes() {
        assert_eq!(mash_glp1_onset_days(60 * DAY, 60 * DAY, 30.0), 30.0);
        assert_eq!(mash_glp1_onset_days(30 * DAY, 60 * DAY, 30.0), 0.0);
        assert_eq!(mash_glp1_onset_days(30 * DAY, 60 * DAY, 45.0), 15.0);
        assert_eq!(mash_glp1_onset_days(30 * DAY, 60 * DAY, 10.0), 0.0);
        assert_eq!(mash_glp1_onset_days(0, 30 * DAY, 10.0), 0.0);

        let eng = load_engine();
        let step = |q: Value| crate::living_body::step_json(&eng, &q.to_string()).unwrap();

        for subject in ["female_ref", "male_ref"] {
            let cp30 = step(json!({
                "subject": subject,
                "horizon_days": 30,
                "emit_checkpoint": true
            }))["life_checkpoint"]
                .clone();

            // 1. Late semaglutide started at checkpoint restart (start_day=30, 30d->60d)
            //    matches fresh 30d reserve age with 30d treatment (start_day=0), not no-drug.
            let fresh_30_d0 = step(json!({
                "subject": subject,
                "horizon_days": 30,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} },
                "drugs": [{ "id": "semaglutide", "start_day": 0 }]
            }))["reserve_v2"]["mash"]
                .clone();
            let restart_at30 = step(json!({
                "subject": subject,
                "horizon_days": 30,
                "checkpoint": cp30,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} },
                "drugs": [{ "id": "semaglutide", "start_day": 30 }]
            }))["reserve_v2"]["mash"]
                .clone();
            let restart_nodrug = step(json!({
                "subject": subject,
                "horizon_days": 30,
                "checkpoint": cp30,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} }
            }))["reserve_v2"]["mash"]
                .clone();
            assert_eq!(restart_at30, fresh_30_d0, "{subject}: 30d->60d restart with start_day=30 must match fresh 30d");
            assert!(
                restart_at30["weight_loss_fraction"].as_f64().unwrap() > 0.02
                    && restart_at30["hepatic_fat_fraction"].as_f64().unwrap()
                        < restart_nodrug["hepatic_fat_fraction"].as_f64().unwrap(),
                "{subject}: late semaglutide must reduce hepatic fat during restart"
            );

            // 2. Prevent treatment before start (start_day=45 after 30d checkpoint):
            //    zero effect at 40d and exact boundary 45d; 15d treatment by 60d; split-invariant.
            let before_40 = step(json!({
                "subject": subject,
                "horizon_days": 10,
                "checkpoint": cp30,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} },
                "drugs": [{ "id": "semaglutide", "start_day": 45 }],
                "emit_checkpoint": true
            }));
            let before_40_nd = step(json!({
                "subject": subject,
                "horizon_days": 10,
                "checkpoint": cp30,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} }
            }));
            assert_eq!(before_40["reserve_v2"]["mash"], before_40_nd["reserve_v2"]["mash"], "{subject}: no effect before start_day=45 at 40d");
            let boundary_45 = step(json!({
                "subject": subject,
                "horizon_days": 15,
                "checkpoint": cp30,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} },
                "drugs": [{ "id": "semaglutide", "start_day": 45 }]
            }))["reserve_v2"]["mash"]
                .clone();
            let boundary_45_nd = step(json!({
                "subject": subject,
                "horizon_days": 15,
                "checkpoint": cp30,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} }
            }))["reserve_v2"]["mash"]
                .clone();
            assert_eq!(boundary_45, boundary_45_nd, "{subject}: no effect at exact boundary start_day=45");

            let single_60_s45 = step(json!({
                "subject": subject,
                "horizon_days": 30,
                "checkpoint": cp30,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} },
                "drugs": [{ "id": "semaglutide", "start_day": 45 }]
            }))["reserve_v2"]["mash"]
                .clone();
            let split_60_s45 = step(json!({
                "subject": subject,
                "horizon_days": 20,
                "checkpoint": before_40["life_checkpoint"],
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} },
                "drugs": [{ "id": "semaglutide", "start_day": 45 }]
            }))["reserve_v2"]["mash"]
                .clone();
            let fresh_30_s15 = step(json!({
                "subject": subject,
                "horizon_days": 30,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} },
                "drugs": [{ "id": "semaglutide", "start_day": 15 }]
            }))["reserve_v2"]["mash"]
                .clone();
            assert_eq!(single_60_s45, fresh_30_s15, "{subject}: 30d->60d with start_day=45 must match 15d treatment age");
            assert_eq!(split_60_s45, single_60_s45, "{subject}: split 30->40->60 must match single 30->60");
            assert!(
                single_60_s45["weight_loss_fraction"].as_f64().unwrap() > 0.0
                    && single_60_s45["weight_loss_fraction"].as_f64().unwrap()
                        < restart_at30["weight_loss_fraction"].as_f64().unwrap()
            );

            // 3. Prevent retroactive exposure when semaglutide pre-existed (start_day=10)
            //    before reserve_v2.mash attached at Day 30.
            let cp30_pre = step(json!({
                "subject": subject,
                "horizon_days": 30,
                "drugs": [{ "id": "semaglutide", "start_day": 10 }],
                "emit_checkpoint": true
            }))["life_checkpoint"]
                .clone();
            let pre_at0 = step(json!({
                "subject": subject,
                "horizon_days": 0,
                "checkpoint": cp30_pre,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} },
                "drugs": [{ "id": "semaglutide", "start_day": 10 }]
            }))["reserve_v2"]["mash"]
                .clone();
            assert_eq!(pre_at0["weight_loss_fraction"].as_f64().unwrap(), 0.0, "{subject}: zero retroactive weight loss at t=0");
            assert_eq!(pre_at0["excess_triglyceride_fraction"].as_f64().unwrap(), 0.0, "{subject}: zero retroactive TG at t=0");
            let pre_at30 = step(json!({
                "subject": subject,
                "horizon_days": 30,
                "checkpoint": cp30_pre,
                "exposures": { "masld_metabolic_load": 0.8 },
                "reserve_v2": { "mash": {} },
                "drugs": [{ "id": "semaglutide", "start_day": 10 }]
            }))["reserve_v2"]["mash"]
                .clone();
            assert_eq!(pre_at30, restart_at30, "{subject}: pre-existing semaglutide acts only over the 30d reserve age, not retroactively from day 10");
        }
    }
}
