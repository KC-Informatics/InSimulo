//! U3: opt-in, illustrative lipoprotein kinetics. No clinical prediction,
//! hazard, drug dose translation or feedback into the liver injury proxy.
//! Time is integer microseconds. Stocks are amounts, never concentrations.
//! Enable via living_body_step with lipid_v2 set to
//! {"active":true,"reference":"illustrative_v1","genotype":{"LPL":"S447X"}}.
//! Replay the same challenge with the returned life_checkpoint.
//! Evidence supports pathway directions, not these illustrative constants.
//! See APOB 12562873/11115503, APOC3 36040803, LPL 27984852 and PNPLA3
//! 31434800. This module adds no production graph edges.
//! One nmol of apoB is one nmol of particles (B48 and B100 tracked separately).
use crate::endocrine_axes::{evaluate_endocrine_axes, EndocrineContext};
use crate::living_body::LivingBodyRequest;
use crate::lymphatics::{self, LymphaticsContext, LymphaticsOutput};
use serde::{Deserialize, Deserializer, Serialize};
use serde_json::json;

const DAY: u64 = 86_400_000_000;
const MIN: u64 = 60_000_000;
const TICK: u64 = 15 * MIN;
// The lymph solver permits a single 72 h window. Give even the zero-meal
// control the same grid to avoid a numerical step at infinitesimal input.
const CHALLENGE: u64 = 4320 * MIN;
// Relative substrate access is illustrative. All substrates compete for
// the same maximal flux (g/day), including in the absorptive phase.
const CM_AFFINITY: f64 = 10.;
const MAX_TIME: u64 = 36500 * DAY;

// Explicit categorical calls. No inference from expression, ethnicity, a
// generic stop-gain, carrier status alone or a diagnosis in the host.
#[derive(Default, Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Loss {
    #[default]
    Wt,
    HetLof,
    CompleteLof,
}
#[derive(Default, Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Lipase {
    #[default]
    Wt,
    HetCatalyticLof,
    BiallelicFcs,
    #[serde(rename = "S447X", alias = "Ser474Ter")]
    Uptake,
}
#[derive(Default, Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ApoB {
    #[default]
    Wt,
    FhblPreEditHet,
    FhblPostEditHet,
    #[serde(rename = "R3500Q", alias = "Arg3527Gln")]
    Fdb,
}
#[derive(Default, Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum Droplet {
    #[default]
    #[serde(rename = "wt")]
    Wt,
    I148MHet,
    I148MHom,
}
#[derive(Default, Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum Lipidation {
    #[default]
    #[serde(rename = "wt")]
    Wt,
    E167KHet,
    E167KHom,
}
#[derive(Default, Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields, rename_all = "UPPERCASE")]
pub struct Genotype {
    lpl: Lipase,
    apoc3: Loss,
    angptl3: Loss,
    apob: ApoB,
    pnpla3: Droplet,
    tm6sf2: Lipidation,
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum Agent {
    Evinacumab,
    Vupanorsen,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Exposure {
    agent: Agent,
    start_us: u64,
    stop_us: u64,
    // Already translated exposure, not prescribed dose or a genotype.
    effect_01: f64,
}
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SignalCalibration {
    source: String,
    fat_signal_per_g: f64,
    water_signal: f64,
}
#[derive(Default, Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum Protocol {
    #[default]
    Fasting,
    Meal,
    Tracer,
    PostHeparin,
}
#[derive(Clone, Copy, Debug, Deserialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum Reference {
    IllustrativeV1,
}

/// Mechanism ablations fix exactly one upstream mediator to its WT value.
#[derive(Default, Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct Clamps {
    secretion: bool,
    receptor: bool,
    droplet_turnover: bool,
    lipidation: bool,
    lpl_capacity: bool,
    remnant_uptake: bool,
}
#[derive(Default, Clone, Debug, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct Input {
    #[serde(default = "crate::living_body::challenge_default")]
    active: bool,
    reference: Option<Reference>,
    #[serde(deserialize_with = "object")]
    genotype: Genotype,
    protocol: Protocol,
    excess_01: f64,
    #[serde(deserialize_with = "optional_object")]
    exposure: Option<Exposure>,
    #[serde(deserialize_with = "optional_object")]
    pdff_calibration: Option<SignalCalibration>,
    #[serde(deserialize_with = "object")]
    clamps: Clamps,
    // Alternative tracer hypothesis: less TG per particle with preserved
    // particle output (PMID 33170809 and PMID 37425717 are not interchangeable).
    preserve_particle_secretion: bool,
    summary_only: bool,
}

// Serde also accepts positional arrays for named structs. Never let an
// empty array of unresolved calls silently become wild type.
fn object<'de, D: Deserializer<'de>, T: Deserialize<'de>>(d: D) -> Result<T, D::Error> {
    struct Named<T>(std::marker::PhantomData<T>);
    impl<'de, T: Deserialize<'de>> serde::de::Visitor<'de> for Named<T> {
        type Value = T;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("a named object")
        }
        fn visit_map<M: serde::de::MapAccess<'de>>(self, m: M) -> Result<T, M::Error> {
            T::deserialize(serde::de::value::MapAccessDeserializer::new(m))
        }
    }
    d.deserialize_map(Named(std::marker::PhantomData))
}
fn optional_object<'de, D: Deserializer<'de>, T: Deserialize<'de>>(
    d: D,
) -> Result<Option<T>, D::Error> {
    object(d).map(Some)
}

pub(crate) fn decode<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Input>, D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Block {
        Flag(bool),
        Settings(#[serde(deserialize_with = "object")] Input),
    }
    match Option::<Block>::deserialize(d)? {
        None | Some(Block::Flag(false)) => Ok(None),
        Some(Block::Flag(true)) => {
            Err(serde::de::Error::custom("lipid_v2 requires typed settings"))
        }
        Some(Block::Settings(v)) => Ok(v.active.then_some(v)),
    }
}

#[derive(Default, Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Parcel {
    tg: f64,
    particles: f64,
    chol: f64,
}

impl Parcel {
    fn move_fraction(&mut self, to: &mut Self, f: f64) {
        let moved = Self {
            tg: self.tg * f,
            particles: self.particles * f,
            chol: self.chol * f,
        };
        self.tg -= moved.tg;
        self.particles -= moved.particles;
        self.chol -= moved.chol;
        to.add(moved);
    }
    fn add(&mut self, p: Self) {
        self.tg += p.tg;
        self.particles += p.particles;
        self.chol += p.chol;
    }
    fn valid(self) -> bool {
        [self.tg, self.particles, self.chol]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.)
    }
}

// Quantities per particle and rate constants below are illustrative adult
// reference assumptions. They are not inferred from case/control odds ratios.
#[derive(Default, Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct State {
    droplet: f64,
    // PUFA is a tagged subset of the droplet, never additional TG mass.
    droplet_pufa: f64,
    pufa_stored: f64,
    pufa_released: f64,
    er: f64,
    cm: Parcel,
    v1: Parcel,
    v2: Parcel,
    idl: Parcel,
    ldl: Parcel,
    hdl_chol: f64,
    peripheral: f64,
    idl_trim: f64,
    oxidized: f64,
    portal: f64,
    lymph: f64,
    dnl: f64,
    influx: f64,
    b48_in: f64,
    b48_out: f64,
    b100_in: f64,
    b100_out: f64,
    chol_in: f64,
    chol_out: f64,
    returned: f64,
    released: f64,
    export1: f64,
    export2: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Saved {
    subject: String,
    clock_us: u64,
    anchor_us: u64,
    // Only completed intervals are committed. A fractional observation
    // replays from this anchor, including its causal input cursor.
    deliveries: usize,
    history: String,
    checksum: String,
    stocks: State,
}

impl Saved {
    // Catch accidental changes to timing, consumption cursor or stocks
    // that conservation alone would miss. This is not authentication.
    fn digest(&self) -> String {
        let canonical = serde_json::to_vec(&(
            &self.subject,
            self.clock_us,
            self.anchor_us,
            self.deliveries,
            &self.history,
            self.stocks,
        ))
        .expect("finite lipid checkpoint");
        crate::sha256::sha256_hex(&canonical)
    }
}

fn day(us: u64) -> f64 {
    us as f64 / DAY as f64
}
fn time(days: f64) -> u64 {
    (days * DAY as f64).round() as u64
}
fn loss(x: Loss) -> f64 {
    match x {
        Loss::Wt => 0.,
        Loss::HetLof => 0.5,
        Loss::CompleteLof => 1.,
    }
}
fn fraction(rate: f64, dt: f64) -> f64 {
    -(-rate * dt).exp_m1()
}

#[derive(Clone, Copy)]
struct ReferenceArm {
    male: bool,
    plasma_l: f64,
    scale: f64,
}
impl ReferenceArm {
    fn new(subject: &str) -> Self {
        let male = subject == "male_ref";
        let plasma_l = if male { 3.1 } else { 2.6 };
        Self {
            male,
            plasma_l,
            scale: plasma_l / 3.,
        }
    }
    fn initial(self) -> State {
        let s = self.scale;
        // Identical per-sex stocks before either arm starts. CM arrives
        // only through the dietary interface, never a fasting source.
        State {
            droplet: 60. * s,
            droplet_pufa: 12. * s,
            er: 5. * s,
            v1: Parcel {
                tg: 1.55 * s,
                particles: 210. * s,
                chol: 0.45 * s,
            },
            v2: Parcel {
                tg: 0.95 * s,
                particles: 350. * s,
                chol: 0.8 * s,
            },
            idl: Parcel {
                tg: 0.27 * s,
                particles: 390. * s,
                chol: 0.85 * s,
            },
            ldl: Parcel {
                tg: 0.,
                particles: 3900. * s,
                chol: 9. * s,
            },
            hdl_chol: 3.8 * s,
            ..Default::default()
        }
    }
}

impl Input {
    pub(crate) fn basal(req: &LivingBodyRequest) -> Self {
        Self {
            active: true,
            reference: Some(Reference::IllustrativeV1),
            protocol: if req.lymphatics.dietary_long_chain_fat_g > 0. {
                Protocol::Meal
            } else { Protocol::Fasting },
            ..Self::default()
        }
    }

    fn validate(&self, req: &LivingBodyRequest) -> Result<(), String> {
        let unit = |x: f64| x.is_finite() && (0.0..=1.0).contains(&x);
        if !unit(self.excess_01) {
            return Err("lipid_v2.excess_01 outside 0..1".into());
        }
        if let Some(a) = self.exposure {
            if a.start_us >= a.stop_us || a.stop_us > MAX_TIME || !unit(a.effect_01) {
                return Err("invalid lipid_v2 exposure interval or effect".into());
            }
        }
        if let Some(c) = &self.pdff_calibration {
            if c.source.trim().is_empty()
                || c.source.len() > 128
                || ![c.fat_signal_per_g, c.water_signal]
                    .iter()
                    .all(|x| x.is_finite() && *x > 0. && *x <= 1e12)
            {
                return Err("invalid PDFF signal calibration".into());
            }
        }
        let meal = req.lymphatics.dietary_long_chain_fat_g > 0.;
        if meal != (self.protocol == Protocol::Meal)
            || (meal && req.lymphatics.elapsed_min.fract() != 0.)
        {
            return Err(
                "match positive dietary_long_chain_fat_g with meal protocol and a whole-minute lymph window"
                    .into(),
            );
        }
        if req.genes.keys().any(|s| {
            matches!(
                s.trim().to_ascii_uppercase().as_str(),
                "APOB" | "APOC3" | "ANGPTL3" | "LPL" | "PNPLA3" | "TM6SF2"
            )
        }) || req.drugs.iter().any(|d| {
            matches!(
                d.id.trim().to_ascii_lowercase().as_str(),
                "vupanorsen" | "evinacumab"
            )
        }) {
            return Err("lipid_v2 duplicate genotype/exposure owner".into());
        }
        Ok(())
    }
    fn treatment(&self, t: u64) -> (f64, f64) {
        match self.exposure.filter(|x| x.start_us <= t && t < x.stop_us) {
            Some(Exposure {
                agent: Agent::Evinacumab,
                effect_01,
                ..
            }) => (effect_01, 0.),
            Some(a) => (0., a.effect_01),
            None => (0., 0.),
        }
    }
}

struct Rates {
    capacity: f64,
    remnant_fcr: f64,
    cm_fcr: f64,
    ldlr_fcr: f64,
    hdl_fcr: f64,
    release: f64,
    pufa_release: f64,
    lipidation: f64,
    particles: f64,
    particles2: f64,
    apo_c: f64,
    ang: f64,
    catalytic: f64,
    ab: f64,
    aso: f64,
    uptake: f64,
}

impl Rates {
    fn new(x: &Input, t: u64, thyroid: f64) -> Self {
        let g = x.genotype;
        let c = &x.clamps;
        let (ab, aso) = x.treatment(t);
        let ang = (1. - loss(g.angptl3)) * (1. - aso) * (1. - ab);
        let apo_c = 1. - loss(g.apoc3);
        // S447X is an uptake phenotype. Never infer absent catalysis
        // from a terminal stop or confuse enzyme mass with activity.
        let catalytic = match g.lpl {
            Lipase::HetCatalyticLof => 0.5,
            Lipase::BiallelicFcs => 0.,
            _ => 1.,
        };
        let uptake = if g.lpl == Lipase::Uptake && !c.remnant_uptake {
            1.65
        } else {
            1.
        };
        let capacity = if c.lpl_capacity {
            1.
        } else {
            catalytic * 2.0 / (1. + 0.6 * apo_c + 0.4 * ang)
        };
        let disinhibition = if c.remnant_uptake { 0. } else { 1. - apo_c };
        let basal_uptake = uptake * (2.0 + 2.2 * disinhibition);
        // ANGPTL3-dependent endothelial remodelling of VLDL remnants
        // does not restore chylomicron lipolysis when LPL is absent.
        let remnant_fcr = basal_uptake
            + if c.remnant_uptake {
                0.
            } else {
                2.4 * (1. - ang)
            };
        let cm_fcr = 0.08 * basal_uptake;
        let ldlr_fcr = 0.32
            * thyroid
            * if g.apob == ApoB::Fdb && !c.receptor {
                0.55
            } else {
                1.
            };
        // Less ANGPTL3 releases endothelial lipase as well as LPL.
        let hdl_fcr = 0.27 * (1. + 0.65 * (1. - ang));
        // Distinct hepatocyte-specific ASO hypothesis, never assigned to
        // inherited ANGPTL3 loss or antibody neutralization (37712257,35369705).
        let m = match g.pnpla3 {
            Droplet::Wt => 0.,
            Droplet::I148MHet => 0.5,
            Droplet::I148MHom => 1.,
        };
        let retention = if c.droplet_turnover {
            0.
        } else {
            m * (0.42 + 0.35 * x.excess_01)
        };
        let release = 0.24 * (1. - retention) * (1. - 0.48 * aso);
        let k = match g.tm6sf2 {
            Lipidation::Wt => 0.,
            Lipidation::E167KHet => 0.5,
            Lipidation::E167KHom => 1.,
        };
        let lipidation: f64 = if c.lipidation { 1. } else { 1. - 0.45 * k };
        let fhbl = matches!(g.apob, ApoB::FhblPreEditHet | ApoB::FhblPostEditHet) && !c.secretion;
        let particle_lipidation = if x.preserve_particle_secretion {
            1.
        } else {
            lipidation.sqrt()
        };
        let particles2 = if fhbl { 0.5 } else { 1. };
        let particles = particles2 * particle_lipidation;
        Self {
            capacity,
            remnant_fcr,
            cm_fcr,
            ldlr_fcr,
            hdl_fcr,
            release,
            pufa_release: release * (1. - 0.5 * retention),
            lipidation,
            particles,
            particles2,
            apo_c,
            ang,
            catalytic,
            ab,
            aso,
            uptake,
        }
    }
}

impl State {
    fn plasma_tg(self) -> f64 {
        self.cm.tg + self.v1.tg + self.v2.tg + self.idl.tg
    }
    fn hepatic(self) -> f64 {
        self.droplet + self.er
    }
    fn b100(self) -> f64 {
        self.v1.particles + self.v2.particles + self.idl.particles + self.ldl.particles
    }
    fn cholesterol(self) -> f64 {
        self.v1.chol + self.v2.chol + self.idl.chol + self.ldl.chol + self.hdl_chol
    }
    fn delivery(&mut self, t: u64, grams: f64, x: &Input) {
        if t == 0 {
            self.er += grams;
            self.portal += grams;
        } else {
            // The pre-edit truncation can involve B48 as well as B100.
            // Condition on the same absorbed meal, alter particles per gram,
            // never subtract a second gastrointestinal loss.
            let pre = x.genotype.apob == ApoB::FhblPreEditHet && !x.clamps.secretion;
            let count = grams * if pre { 2.5 } else { 5. };
            self.cm.particles += count;
            self.b48_in += count;
            self.cm.tg += grams;
            self.lymph += grams;
        }
    }
    fn lpl_fcr(&self, r: &Rates, s: f64) -> f64 {
        // One shared saturable hydrolysis capacity for all TG-rich substrates.
        let substrate = self.plasma_tg() + (CM_AFFINITY - 1.) * self.cm.tg;
        288. * r.capacity / (36. + substrate / s)
    }
    fn advance(&mut self, arm: ReferenceArm, x: &Input, r: &Rates, dt: f64) {
        self.advance_constant(arm, x, r, dt, 1);
    }

    // Only the fasting cache supplies more than one tick. Before updating
    // cumulative ledgers, equality of the full state proves an exact fixed
    // point of this autonomous step. Otherwise consume just the first tick.
    fn advance_constant(&mut self, arm: ReferenceArm, x: &Input, r: &Rates, dt: f64, ticks: u64) -> u64 {
        let before = (ticks > 1).then(|| *self);
        let s = arm.scale;
        let synthesized = (5. + 12. * x.excess_01) * s * dt;

        // Simultaneously split ER substrate among oxidation, storage and
        // two VLDL routes. Only an actual cargo transfer debits the liver.
        let v1 = 3. * r.particles * r.lipidation;
        let v2 = 0.7 * r.particles2;
        let sum = 2. + 2.88 + v1 + v2;
        let out = self.er * fraction(sum, dt);
        let pufa = self.droplet_pufa * fraction(r.pufa_release, dt);
        let released = (self.droplet - self.droplet_pufa) * fraction(r.release, dt) + pufa;
        let storage = out * 2.88 / sum;
        // Fixed-composition deposition challenge. The PUFA label ends
        // at first release into ER, not an inferred plasma tracer assay.
        self.droplet_pufa += 0.20 * storage - pufa;
        let oxidation = out * 2. / sum;
        let export1 = out * v1 / sum;
        let export2 = out * v2 / sum;
        self.droplet += storage - released;
        self.er += synthesized + released - out;

        // B100 particle assembly and cholesterol loading have their own
        // inputs. Lipidation can change cargo per particle independently.
        let secreted1 = Parcel {
            tg: export1,
            particles: 1300. * s * r.particles * dt,
            chol: 2.9 * s * r.particles * dt,
        };
        let secreted2 = Parcel {
            tg: export2,
            particles: 530. * s * r.particles2 * dt,
            chol: 1.25 * s * r.particles2 * dt,
        };
        let hdl_entry = 1.02 * s * dt;

        let lpl = self.lpl_fcr(r, s);
        let lipolysis = fraction(lpl, dt);
        // Enhanced TG-rich exchange increases HDL turnover. This arm is
        // separate from ANGPTL3 disinhibition of endothelial lipase.
        let hdl_loss =
            self.hdl_chol * fraction(r.hdl_fcr * (0.65 + 0.13 * self.plasma_tg() / s), dt);
        self.hdl_chol += hdl_entry - hdl_loss;
        let cm_grams = self.cm.tg * fraction(CM_AFFINITY * lpl, dt);
        self.cm.tg -= cm_grams;
        let hydrolysed = [&mut self.v1, &mut self.v2, &mut self.idl].map(|parcel| {
            let grams = parcel.tg * lipolysis;
            parcel.tg -= grams;
            grams
        });
        // Move from downstream to upstream so a newly arrived particle
        // cannot traverse multiple compartments on one tick.
        let mut cleared = Parcel::default();
        self.ldl
            .move_fraction(&mut cleared, fraction(r.ldlr_fcr, dt));
        let mut liver = Parcel::default();
        let mut leaving = Parcel::default();
        self.idl
            .move_fraction(&mut leaving, fraction(r.remnant_fcr + 3., dt));
        leaving.move_fraction(&mut liver, r.remnant_fcr / (r.remnant_fcr + 3.));
        // Last residual TG exits during IDL -> LDL remodelling.
        let trim = leaving.tg;
        leaving.tg = 0.;
        self.ldl.add(leaving);
        let mut cm_return = Parcel::default();
        // Rapid apoB48 remnant uptake follows lipolysis. An independent
        // slow pathway remains possible in catalytic deficiency.
        self.cm
            .move_fraction(&mut cm_return, fraction(r.cm_fcr + 0.6 * lpl, dt));
        let returned = liver.tg + cm_return.tg;
        // Matched hepatic substrate challenge: recycled hepatic (B100)
        // cargo displaces fasting NEFA uptake up to the supply budget.
        // B48 meal return is additional. Never discard excess return.
        let supply = 23. * s * dt;
        self.er += supply.max(liver.tg) + cm_return.tg;
        let transit = 0.35 + 0.76 * lpl;
        self.v2
            .move_fraction(&mut self.idl, fraction(transit * r.uptake, dt));
        self.v1.move_fraction(&mut self.v2, fraction(transit, dt));
        self.v1.add(secreted1);
        self.v2.add(secreted2);

        let n = if before.as_ref() == Some(self) { ticks } else { 1 };
        // Never replace repeated additions by n * rate. Their exact
        // rounding order is part of the persisted mass balance.
        for _ in 0..n {
            self.dnl += synthesized;
            self.pufa_stored += 0.20 * storage;
            self.pufa_released += pufa;
            self.released += released;
            self.oxidized += oxidation;
            self.export1 += export1;
            self.export2 += export2;
            self.b100_in += secreted1.particles + secreted2.particles;
            self.chol_in += secreted1.chol + secreted2.chol + hdl_entry;
            self.chol_out += hdl_loss;
            self.b100_out += cleared.particles + liver.particles;
            self.chol_out += cleared.chol + liver.chol;
            self.b48_out += cm_return.particles;
            self.returned += returned;
            self.influx += (supply - liver.tg).max(0.);
            self.idl_trim += trim;
            self.peripheral += cm_grams;
            for grams in hydrolysed {
                self.peripheral += grams;
            }
        }
        n
    }

    fn balance(&self, initial: Self) -> Result<Balance, String> {
        if ![self.cm, self.v1, self.v2, self.idl, self.ldl]
            .iter()
            .all(|p| p.valid())
            || ![
                self.droplet,
                self.droplet_pufa,
                self.pufa_stored,
                self.pufa_released,
                self.er,
                self.hdl_chol,
                self.peripheral,
                self.idl_trim,
                self.oxidized,
                self.portal,
                self.lymph,
                self.dnl,
                self.influx,
                self.b48_in,
                self.b48_out,
                self.b100_in,
                self.b100_out,
                self.chol_in,
                self.chol_out,
                self.returned,
                self.released,
                self.export1,
                self.export2,
            ]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.)
            || self.ldl.tg != 0.
            || self.droplet_pufa > self.droplet
            || self.cm.chol != 0.
        {
            return Err("invalid lipid_v2 stock".into());
        }
        let external = self.portal + self.dnl + self.influx;
        let liver_in = initial.hepatic() + external + self.returned;
        let total_in = initial.hepatic() + initial.plasma_tg() + external + self.lymph;
        let ledgers = [
            (
                "droplet_pufa_g",
                initial.droplet_pufa + self.pufa_stored,
                self.droplet_pufa + self.pufa_released,
            ),
            (
                "hepatic_tg_g",
                liver_in,
                self.hepatic() + self.oxidized + self.export1 + self.export2,
            ),
            (
                "total_tg_g",
                total_in,
                self.hepatic() + self.plasma_tg() + self.peripheral + self.idl_trim + self.oxidized,
            ),
            ("apoB48_nmol", self.b48_in, self.cm.particles + self.b48_out),
            (
                "apoB100_nmol",
                initial.b100() + self.b100_in,
                self.b100() + self.b100_out,
            ),
            (
                "cholesterol_mmol",
                initial.cholesterol() + self.chol_in,
                self.cholesterol() + self.chol_out,
            ),
        ];
        let mut result = Balance::new();
        for (name, supply, accounted) in ledgers {
            let relative = (supply - accounted).abs() / supply.max(1.);
            if !relative.is_finite() || relative >= 1e-9 {
                return Err(format!("lipid_v2 {name} conservation failed"));
            }
            result.insert(name, Ledger::Stock { accounted, relative_error: relative, supply });
        }
        Ok(result)
    }
}

// Only the two unforced reference trajectories are shared. After ten years
// cache every tenth day (at most 6,936 states/sex over the 100-year limit).
// Even at steady concentrations the flux counters keep advancing. Generate
// each anchor once with the exact original order of floating-point additions,
// then jump straight to it. No interpolation, rounded equilibrium or patient
// state is ever inserted into this table.
fn fasting(arm: ReferenceArm, days: u64) -> State {
    const DAILY: u64 = 3650;
    thread_local! {
        static DAYS: std::cell::RefCell<[Vec<State>; 2]> = Default::default();
    }
    DAYS.with(|cache| {
        let mut cache = cache.borrow_mut();
        let trajectory = &mut cache[arm.male as usize];
        if trajectory.is_empty() {
            trajectory.push(arm.initial());
        }
        let x = Input::default();
        let r = Rates::new(&x, 0, 1.);
        let extra = days.saturating_sub(DAILY);
        let index = (days.min(DAILY) + extra / 10) as usize;
        while trajectory.len() <= index {
            let mut state = *trajectory.last().unwrap();
            let n = trajectory.len() as u64;
            let tick = if (n - 1) * DAY < CHALLENGE { MIN } else { TICK };
            let span = if n <= DAILY { DAY } else { 10 * DAY };
            let mut left = span / tick;
            while left > 0 {
                left -= state.advance_constant(arm, &x, &r, day(tick), left);
            }
            trajectory.push(state);
        }
        let mut state = trajectory[index];
        for _ in 0..(extra % 10) * DAY / TICK {
            state.advance(arm, &x, &r, day(TICK));
        }
        state
    })
}

// A bounded rolling knot for each non-reference trajectory. This contains
// only completed absolute-grid transfers, never a between-tick observation.
// The key includes the entire drug course (even future edges), exact thyroid
// drives used by thyroid(), and the actual ordered lymph cargo stream.
// Thus a different meal, genotype, intervention or sex cannot share a knot.
// Imported checkpoints always use their own validated stocks and cursor.
#[derive(PartialEq)]
struct PrefixKey {
    subject: String,
    input: Input,
    thyroid: (f64, f64, f64, f64, Option<f64>),
    deliveries: Vec<(u64, f64)>,
}

#[derive(Clone, Copy)]
struct Knot {
    anchor_us: u64,
    stocks: State,
    cursor: usize,
}

thread_local! {
    static PREFIXES: std::cell::RefCell<std::collections::VecDeque<(PrefixKey, Knot)>> =
        const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
}

impl PrefixKey {
    fn lookup(&self, end: u64) -> Option<Knot> {
        PREFIXES.with(|cache| {
            cache.borrow().iter().find(|(k, v)| k == self && v.anchor_us <= end)
                .map(|(_, v)| *v)
        })
    }

    fn record(self, saved: &Saved) {
        PREFIXES.with(|cache| {
            let mut table = cache.borrow_mut();
            if let Some(i) = table.iter().position(|(k, _)| *k == self) {
                table.remove(i);
            } else if table.len() == 16 {
                table.pop_front();
            }
            table.push_back((self, Knot {
                anchor_us: saved.anchor_us,
                stocks: saved.stocks,
                cursor: saved.deliveries,
            }));
        });
    }
}

// Save only causal history. A future treatment can be added to a continuation,
// but changing the part already administered must fail closed.
fn history(req: &LivingBodyRequest, x: &Input, until: u64) -> String {
    let l = &req.lymphatics;
    let t = &req.endocrine_axes;
    let course = x
        .exposure
        .filter(|d| d.start_us < until && d.effect_01 > 0.)
        .map(|mut d| {
            d.stop_us = d.stop_us.min(until);
            d
        });
    let thyroid = t.thyroid_therapy_start_day.filter(|d| time(*d) < until);
    let thyroid_seen = t.thyroid_therapy_start_day.is_none() || thyroid.is_some();
    let info = json!([
        x.genotype,
        x.excess_01,
        x.protocol,
        x.clamps,
        x.preserve_particle_secretion,
        l.dietary_long_chain_fat_g,
        l.elapsed_min,
        l.splanchnic_obstruction,
        l.peripheral_obstruction,
        l.portal_resistance_mult,
        l.portal_flow_override_mult,
        l.disable_exchange,
        l.delta_pven_mmhg,
        l.spill_conductance_scale,
        t.hypothyroid_severity,
        t.hyperthyroid_severity,
        if thyroid_seen && (t.levothyroxine_load > 0. || t.methimazole_load > 0.) {
            Some((thyroid, t.levothyroxine_load, t.methimazole_load))
        } else {
            None
        },
        course
    ]);
    crate::sha256::sha256_hex(info.to_string().as_bytes())
}

fn thyroid(req: &LivingBodyRequest, arm: ReferenceArm, t: u64) -> f64 {
    // Reuse the endocrine solver with its original onset, not a second
    // thyroid coefficient. Standardized challenge excludes acute NTI.
    evaluate_endocrine_axes(
        &req.endocrine_axes,
        EndocrineContext {
            is_male: arm.male,
            horizon_days: day(t),
            sepsis_severity: 0.,
            trauma_stress: 0.,
        },
    )
    .ldl_clearance_fold
}

pub(crate) struct ResultBlock {
    pub report: Report,
    pub checkpoint: Option<Saved>,
}

/// A standardized meal starts at absolute zero. Use the native lymph
/// transfer integrator, clipping its minute observations at the as-of time.
/// Do not apply a terminal clinical insult retroactively to earlier delivery.
pub(crate) fn evaluate(
    req: &LivingBodyRequest,
    subject: &str,
    x: &Input,
    prior: Option<&Saved>,
    ctx: LymphaticsContext,
) -> Result<(LymphaticsOutput, ResultBlock), String> {
    if req.lipid_v2.is_some() {
        x.validate(req)?;
    }
    // The standard sex-specific arm is always available. Assay-specific
    // PDFF or concentration observations still need external calibration.
    match x.reference.unwrap_or(Reference::IllustrativeV1) {
        Reference::IllustrativeV1 => {}
    }
    let arm = ReferenceArm::new(subject);
    let initial = arm.initial();
    let mut saved = prior.cloned().unwrap_or_else(|| Saved {
        subject: subject.into(),
        clock_us: 0,
        anchor_us: 0,
        deliveries: 0,
        history: String::new(),
        checksum: String::new(),
        stocks: initial,
    });
    if prior.is_some() {
        if saved.subject != subject
            || saved.checksum != saved.digest()
            || saved.clock_us > MAX_TIME
            || saved.anchor_us > saved.clock_us
            || saved.clock_us - saved.anchor_us >= TICK
            || saved.history != history(req, x, saved.clock_us)
        {
            return Err("incompatible lipid_v2 checkpoint or exposure history".into());
        }
        saved.stocks.balance(initial)?;
    }
    let end = saved.clock_us + time(req.horizon_days);
    if end > MAX_TIME {
        return Err("lipid_v2 clock out of bounds".into());
    }
    let mut stream = Vec::new();
    let lymph = if req.lymphatics.dietary_long_chain_fat_g > 0. {
        let mut l = req.lymphatics.clone();
        l.elapsed_min = l.elapsed_min.min((end / MIN) as f64);
        let reference = LymphaticsContext {
            hct_fraction: if arm.male { 0.44 } else { 0.40 },
            albumin_g_dl: 4.3,
            portal_flow_ml_min: 1050.,
            liver_fibrosis_scar: 0.,
            lvef_pct: 60.,
            ..ctx
        };
        // The standardized challenge owns all dietary cargo. Keep the
        // patient's fluid, protein, node and biologic readouts on live
        // haemodynamics instead of replacing them with the reference arm.
        let mut host = req.lymphatics.clone();
        host.dietary_long_chain_fat_g = 0.;
        host.enabled = true;
        let mut clinical = lymphatics::evaluate_lymphatics(&host, ctx);
        let meal = lymphatics::evaluate_with_delivery(&l, reference, |us, g| stream.push((us, g)));
        clinical.lipid_delivered_g = meal.lipid_delivered_g;
        let cargo = &mut clinical.json["cargo_transport"];
        for name in [
            "lipid_enterocyte_g",
            "lipid_lacteal_g",
            "lipid_delivered_g",
            "lipid_portal_balance_g",
            "lipid_residual_g",
        ] {
            cargo[name] = meal.json["cargo_transport"][name].clone();
        }
        cargo["lipid_window_min"] = json!(l.elapsed_min);
        cargo["lipid_context"] = json!("illustrative_v1_fixed_reference");
        clinical
    } else {
        lymphatics::evaluate_lymphatics(&req.lymphatics, ctx)
    };
    if prior.is_some() && saved.deliveries != stream.partition_point(|(t, _)| *t <= saved.anchor_us)
    {
        return Err("lipid_v2 delivery cursor mismatch".into());
    }
    let mut s = saved.stocks;
    let mut t = saved.anchor_us;
    // A matching protocol alone does not prove an imported stock is at
    // reference. Require exact agreement at its anchor before fast-forward.
    // A fractional anchor and any non-reference trajectory stay on the ODE.
    let target = end / DAY * DAY;
    let reference = req.lipid_v2.is_none() && x.protocol == Protocol::Fasting
        && !req.endocrine_axes.is_engaged();
    if reference && t < target && t % DAY == 0
        && (prior.is_none() || s == fasting(arm, t / DAY))
    {
        t = target;
        s = fasting(arm, t / DAY);
    }
    let mut cursor = saved.deliveries;
    let prefix = (prior.is_none() && !reference && end >= MIN).then(|| {
        let a = &req.endocrine_axes;
        PrefixKey {
            subject: subject.to_owned(),
            input: x.clone(),
            thyroid: (
                a.hypothyroid_severity,
                a.hyperthyroid_severity,
                a.levothyroxine_load,
                a.methimazole_load,
                a.thyroid_therapy_start_day,
            ),
            deliveries: stream.clone(),
        }
    });
    if let Some(knot) = prefix.as_ref().and_then(|p| p.lookup(end)) {
        t = knot.anchor_us;
        s = knot.stocks;
        cursor = knot.cursor;
    }
    let mut thyroid_fold = thyroid(req, arm, t);
    let onset = req
        .endocrine_axes
        .thyroid_therapy_start_day
        .filter(|_| {
            req.endocrine_axes.methimazole_load > 0. || req.endocrine_axes.levothyroxine_load > 0.
        })
        .map(time);
    // Each full interval ends on the same absolute grid or a real event.
    // A sample between ticks never becomes a numerical integration boundary.
    loop {
        while let Some(&(us, grams)) = stream.get(cursor) {
            if us != t {
                break;
            }
            s.delivery(t, grams, x);
            cursor += 1;
        }
        saved.stocks = s;
        saved.anchor_us = t;
        saved.deliveries = cursor;
        if t == end {
            break;
        }
        let tick = if t < CHALLENGE { MIN } else { TICK };
        let next = t + tick;
        let stop = next.min(end);
        if onset.is_some_and(|us| us < stop) {
            thyroid_fold = thyroid(req, arm, t + (stop - t) / 2);
        }
        // Integrate the rectangular exposure exactly over [t,stop).
        // A dose must not change the untreated numerical time step.
        let mut r = Rates::new(x, t, thyroid_fold);
        if let Some(d) = x.exposure {
            let duration = stop.min(d.stop_us).saturating_sub(t.max(d.start_us));
            if duration > 0 && duration < stop - t {
                let mut partial = x.clone();
                partial.exposure = Some(Exposure {
                    effect_01: d.effect_01 * duration as f64 / (stop - t) as f64,
                    ..d
                });
                r = Rates::new(&partial, d.start_us, thyroid_fold);
            }
        }
        s.advance(arm, x, &r, day(stop - t));
        if next > end {
            break;
        }
        t = next;
    }
    saved.clock_us = end;
    saved.history = history(req, x, end);
    saved.checksum = saved.digest();
    let r = Rates::new(x, end, thyroid(req, arm, end));
    let mut balance = s.balance(initial)?;
    let meal = req.lymphatics.dietary_long_chain_fat_g;
    let in_transit = meal - s.portal - s.lymph;
    if in_transit < -1e-9 || (s.lymph - lymph.lipid_delivered_g).abs() > 1e-9 {
        return Err("lipid_v2 lymph delivery mismatch".into());
    }
    if meal > 0. {
        let residual = lymph.json["cargo_transport"]["lipid_residual_g"]
            .as_f64()
            .ok_or("missing lymph residual")?;
        if residual.abs() / meal.max(1.) >= 1e-9 {
            return Err("meal TG mass balance failed".into());
        }
        balance.insert("meal", Ledger::Meal {
            diet_g: meal,
            in_transit_g: in_transit.max(0.),
            native_residual_g: residual,
            portal_g: s.portal,
            thoracic_g: s.lymph,
        });
    }
    let result = observations(s, arm, x, end, &r, balance);
    if let Some(key) = prefix {
        key.record(&saved);
    }
    Ok((
        lymph,
        ResultBlock {
            report: result,
            checkpoint: Some(saved),
        },
    ))
}

type Balance = std::collections::BTreeMap<&'static str, Ledger>;

#[derive(Serialize, Debug, PartialEq)]
#[serde(untagged)]
enum Ledger {
    Stock {
        accounted: f64,
        relative_error: f64,
        supply: f64,
    },
    Meal {
        diet_g: f64,
        in_transit_g: f64,
        native_residual_g: f64,
        portal_g: f64,
        thoracic_g: f64,
    },
}

fn observations(
    s: State,
    arm: ReferenceArm,
    x: &Input,
    end: u64,
    r: &Rates,
    balance: Balance,
) -> Report {
    let vol = arm.plasma_l;
    let tg = s.plasma_tg() / vol / 0.8857; // triolein-equivalent g per mmol
    let ldl = s.ldl.chol / vol;
    let b100 = s.b100() * 0.000512 / vol; // 512 kDa
    let b48 = s.cm.particles * 0.000241 / vol;
    let pdff = x.pdff_calibration.as_ref().map(|c| {
        let fat = s.hepatic() * c.fat_signal_per_g;
        100. * fat / (fat + c.water_signal)
    });
    const ROLE: &str = "Research sensitivity only. No clinical lipid prediction, CAD probability, dosing or injury feedback.";
    let full = !x.summary_only;
    Report {
        ab_occupancy: r.ab,
        active: true,
        available: true,
        clamps: Ordered(x.clamps.clone()),
        clock_us: end,
        conservation: balance,
        droplet_pufa_fraction: s.droplet_pufa / s.droplet,
        evidence: "illustrative",
        exposure_history: x
            .exposure
            .filter(|d| d.start_us < end && d.effect_01 > 0.)
            .map(|mut d| {
                d.stop_us = d.stop_us.min(end);
                d
            })
            .map(Ordered),
        fluxes_g_day: full.then(|| {
            (end > 0).then(|| {
                let days = day(end);
                Fluxes {
                    dnl: s.dnl / days,
                    droplet_release: s.released / days,
                    hepatic_influx: s.influx / days,
                    hydrolysis: s.peripheral / days,
                    idl_trim: s.idl_trim / days,
                    lymph_delivery: s.lymph / days,
                    oxidation: s.oxidized / days,
                    portal_delivery: s.portal / days,
                    remnant_return: s.returned / days,
                    vldl1_secretion: s.export1 / days,
                    vldl2_secretion: s.export2 / days,
                    window: "cumulative_mean",
                }
            })
        }),
        genotype: Ordered(x.genotype),
        hepatic_aso_knockdown: r.aso,
        hepatic_pdff_pct: pdff,
        hepatic_tg_g: s.hepatic(),
        mediators: full.then(|| Mediators {
            angptl3_active_fraction: r.ang,
            apo_b100_g_l: b100,
            apo_b48_g_l: b48,
            apoc3_fraction: r.apo_c,
            apoc3_mg_dl: (),
            assay_status: "absolute protein assays unavailable without measurement",
            circulating_angptl3_ng_ml: (),
            lpl_capacity_fold: r.capacity,
            lpl_catalytic_fraction: r.catalytic,
            lpl_mass_ng_ml: (),
            specific_lpl_activity_u_l: (),
            tm6sf2_lipidation: r.lipidation,
            uptake_fold: r.uptake,
        }),
        mg_dl: full.then(|| Concentrations {
            apo_b100: 100. * b100,
            ldl_c: ldl * 38.665,
            plasma_tg: tg * 88.57,
        }),
        pdff_mapping: x.pdff_calibration.as_ref().map(|c| c.source.clone()),
        pdff_status: if pdff.is_some() {
            "caller_supplied_signal_model"
        } else {
            "unavailable_without_calibration"
        },
        plasma_apob_g_l: b100 + b48,
        plasma_hdl_mmol_l: s.hdl_chol / vol,
        plasma_ldl_mmol_l: ldl,
        daily_chylomicron_tg_mmol_l:None,
        plasma_tg_mmol_l: tg,
        plasma_volume_l: vol,
        protocol: x.protocol,
        rates_per_day: full.then(|| RatesReport {
            droplet_release_fcr: r.release,
            hdl_base_fcr: r.hdl_fcr,
            ldlr_fcr: r.ldlr_fcr,
            lpl_fcr: s.lpl_fcr(r, arm.scale),
            remnant_fcr: r.remnant_fcr,
        }),
        reference: "illustrative_v1",
        role: ROLE,
        stocks: full.then_some(Ordered(s)),
        tm6sf2_particle_hypothesis: if x.preserve_particle_secretion {
            "preserved"
        } else {
            "reduced_vldl1"
        },
    }
}

// The public report uses lexical map order. Keep the underlying state
// derives in declaration order for historical checkpoint digests.
#[derive(Debug, PartialEq)]
struct Ordered<T>(T);
impl Serialize for Ordered<Genotype> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut st = serializer.serialize_struct("Genotype", 6)?;
        st.serialize_field("ANGPTL3", &self.0.angptl3)?;
        st.serialize_field("APOB", &self.0.apob)?;
        st.serialize_field("APOC3", &self.0.apoc3)?;
        st.serialize_field("LPL", &self.0.lpl)?;
        st.serialize_field("PNPLA3", &self.0.pnpla3)?;
        st.serialize_field("TM6SF2", &self.0.tm6sf2)?;
        st.end()
    }
}
impl Serialize for Ordered<Clamps> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut st = serializer.serialize_struct("Clamps", 6)?;
        st.serialize_field("droplet_turnover", &self.0.droplet_turnover)?;
        st.serialize_field("lipidation", &self.0.lipidation)?;
        st.serialize_field("lpl_capacity", &self.0.lpl_capacity)?;
        st.serialize_field("receptor", &self.0.receptor)?;
        st.serialize_field("remnant_uptake", &self.0.remnant_uptake)?;
        st.serialize_field("secretion", &self.0.secretion)?;
        st.end()
    }
}
impl Serialize for Ordered<Exposure> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut st = serializer.serialize_struct("Exposure", 4)?;
        st.serialize_field("agent", &self.0.agent)?;
        st.serialize_field("effect_01", &self.0.effect_01)?;
        st.serialize_field("start_us", &self.0.start_us)?;
        st.serialize_field("stop_us", &self.0.stop_us)?;
        st.end()
    }
}
impl Serialize for Ordered<Parcel> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut st = serializer.serialize_struct("Parcel", 3)?;
        st.serialize_field("chol", &self.0.chol)?;
        st.serialize_field("particles", &self.0.particles)?;
        st.serialize_field("tg", &self.0.tg)?;
        st.end()
    }
}
impl Serialize for Ordered<State> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut st = serializer.serialize_struct("State", 28)?;
        st.serialize_field("b100_in", &self.0.b100_in)?;
        st.serialize_field("b100_out", &self.0.b100_out)?;
        st.serialize_field("b48_in", &self.0.b48_in)?;
        st.serialize_field("b48_out", &self.0.b48_out)?;
        st.serialize_field("chol_in", &self.0.chol_in)?;
        st.serialize_field("chol_out", &self.0.chol_out)?;
        st.serialize_field("cm", &Ordered(self.0.cm))?;
        st.serialize_field("dnl", &self.0.dnl)?;
        st.serialize_field("droplet", &self.0.droplet)?;
        st.serialize_field("droplet_pufa", &self.0.droplet_pufa)?;
        st.serialize_field("er", &self.0.er)?;
        st.serialize_field("export1", &self.0.export1)?;
        st.serialize_field("export2", &self.0.export2)?;
        st.serialize_field("hdl_chol", &self.0.hdl_chol)?;
        st.serialize_field("idl", &Ordered(self.0.idl))?;
        st.serialize_field("idl_trim", &self.0.idl_trim)?;
        st.serialize_field("influx", &self.0.influx)?;
        st.serialize_field("ldl", &Ordered(self.0.ldl))?;
        st.serialize_field("lymph", &self.0.lymph)?;
        st.serialize_field("oxidized", &self.0.oxidized)?;
        st.serialize_field("peripheral", &self.0.peripheral)?;
        st.serialize_field("portal", &self.0.portal)?;
        st.serialize_field("pufa_released", &self.0.pufa_released)?;
        st.serialize_field("pufa_stored", &self.0.pufa_stored)?;
        st.serialize_field("released", &self.0.released)?;
        st.serialize_field("returned", &self.0.returned)?;
        st.serialize_field("v1", &Ordered(self.0.v1))?;
        st.serialize_field("v2", &Ordered(self.0.v2))?;
        st.end()
    }
}
#[derive(Serialize, Debug, PartialEq)]
struct RatesReport {
    droplet_release_fcr: f64,
    hdl_base_fcr: f64,
    ldlr_fcr: f64,
    lpl_fcr: f64,
    remnant_fcr: f64,
}

#[derive(Serialize, Debug, PartialEq)]
struct Mediators {
    angptl3_active_fraction: f64,
    #[serde(rename = "apoB100_g_l")]
    apo_b100_g_l: f64,
    #[serde(rename = "apoB48_g_l")]
    apo_b48_g_l: f64,
    apoc3_fraction: f64,
    apoc3_mg_dl: (),
    assay_status: &'static str,
    circulating_angptl3_ng_ml: (),
    lpl_capacity_fold: f64,
    lpl_catalytic_fraction: f64,
    lpl_mass_ng_ml: (),
    specific_lpl_activity_u_l: (),
    tm6sf2_lipidation: f64,
    uptake_fold: f64,
}

#[derive(Serialize, Debug, PartialEq)]
struct Concentrations {
    #[serde(rename = "apoB100")]
    apo_b100: f64,
    ldl_c: f64,
    plasma_tg: f64,
}

#[derive(Serialize, Debug, PartialEq)]
struct Fluxes {
    dnl: f64,
    droplet_release: f64,
    hepatic_influx: f64,
    hydrolysis: f64,
    idl_trim: f64,
    lymph_delivery: f64,
    oxidation: f64,
    portal_delivery: f64,
    remnant_return: f64,
    vldl1_secretion: f64,
    vldl2_secretion: f64,
    window: &'static str,
}

#[derive(Serialize, Debug, PartialEq)]
pub(crate) struct Report {
    ab_occupancy: f64,
    active: bool,
    available: bool,
    clamps: Ordered<Clamps>,
    clock_us: u64,
    conservation: Balance,
    #[serde(skip_serializing_if = "Option::is_none")]
    daily_chylomicron_tg_mmol_l: Option<f64>,
    droplet_pufa_fraction: f64,
    evidence: &'static str,
    exposure_history: Option<Ordered<Exposure>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    fluxes_g_day: Option<Option<Fluxes>>,
    genotype: Ordered<Genotype>,
    hepatic_aso_knockdown: f64,
    pub(crate) hepatic_pdff_pct: Option<f64>,
    pub(crate) hepatic_tg_g: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    mediators: Option<Mediators>,
    #[serde(skip_serializing_if = "Option::is_none")]
    mg_dl: Option<Concentrations>,
    pdff_mapping: Option<String>,
    pdff_status: &'static str,
    plasma_apob_g_l: f64,
    plasma_hdl_mmol_l: f64,
    plasma_ldl_mmol_l: f64,
    plasma_tg_mmol_l: f64,
    plasma_volume_l: f64,
    protocol: Protocol,
    #[serde(skip_serializing_if = "Option::is_none")]
    rates_per_day: Option<RatesReport>,
    reference: &'static str,
    role: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    stocks: Option<Ordered<State>>,
    tm6sf2_particle_hypothesis: &'static str,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rolling_knots_equal_full_integration_and_do_not_cross_inputs() {
        for subject in ["female_ref", "male_ref"] {
            let ctx = LymphaticsContext {
                is_male: subject == "male_ref",
                hct_fraction: 0.42,
                albumin_g_dl: 4.3,
                portal_flow_ml_min: 1050.,
                liver_fibrosis_scar: 0.,
                lvef_pct: 60.,
                primary_cancer_organ: None,
                cancer_burden: 0.,
            };
            let mut req: LivingBodyRequest = serde_json::from_value(json!({
                "subject": subject,
                "lipid_v2": {"active":true, "reference":"illustrative_v1",
                    "genotype":{"APOC3":"het_lof"}, "excess_01":0.5,
                    "exposure":{"agent":"evinacumab","effect_01":0.4,
                        "start_us":DAY + MIN/2,"stop_us":1825 * DAY + TICK/2}}
            })).unwrap();
            let run = |q: &LivingBodyRequest, prior: Option<&Saved>| {
                evaluate(q, subject, q.lipid_v2.as_ref().unwrap(), prior, ctx).unwrap().1
            };
            let check = |q: &LivingBodyRequest| {
                let cached = run(q, None);
                PREFIXES.with(|cache| cache.borrow_mut().clear());
                let direct = run(q, None);
                assert_eq!(cached.report, direct.report);
                let k = cached.checkpoint.unwrap();
                let full = direct.checkpoint.unwrap();
                assert_eq!(k.stocks, full.stocks);
                assert_eq!(k.checksum, full.checksum);
                full
            };
            req.horizon_days = 1825.;
            let start = run(&req, None).checkpoint.unwrap();
            PREFIXES.with(|c| {
                let table = c.borrow();
                let (key, k) = table.back().unwrap();
                assert_eq!(k.anchor_us, 1825 * DAY);
                assert_eq!(key.lookup(k.anchor_us + MIN).unwrap().stocks, start.stocks);
                assert!(key.lookup(k.anchor_us - 1).is_none());
            });
            req.horizon_days += 0.001;
            let first = check(&req);
            assert_eq!(first.anchor_us, start.anchor_us);
            req.horizon_days += 0.012;
            let last = check(&req);
            req.horizon_days = 0.012;
            let resumed = run(&req, Some(&first)).checkpoint.unwrap();
            assert_eq!(resumed.checksum, last.checksum);
            req.horizon_days = 1825.014;
            req.lipid_v2.as_mut().unwrap().excess_01 += 1e-10;
            check(&req);
            req.endocrine_axes.hypothyroid_severity = 0.4;
            check(&req);
            req.horizon_days = 1.127;
            check(&req);
            req.horizon_days += 0.001;
            check(&req);
        }
    }

    #[test]
    fn fasting_decade_jumps_preserve_every_stock_and_cumulative_flow() {
        let x = Input::default();
        let rates = Rates::new(&x, 0, 1.);
        for subject in ["female_ref", "male_ref"] {
            let arm = ReferenceArm::new(subject);
            let mut s = fasting(arm, 3650);
            let mut skipped = s;
            let ticks = 21 * DAY / TICK;
            assert_eq!(skipped.advance_constant(arm, &x, &rates, day(TICK), ticks), ticks);
            for day_index in 3651..=3671 {
                for _ in 0..DAY / TICK {
                    s.advance(arm, &x, &rates, day(TICK));
                }
                assert_eq!(s, fasting(arm, day_index));
            }
            assert_eq!(s, skipped);
        }
    }

    #[test]
    fn transfer_splits_all_and_only_donor_stocks() {
        let mut from = Parcel {
            tg: 8.,
            particles: 4.,
            chol: 2.,
        };
        let mut to = Parcel::default();
        from.move_fraction(&mut to, 0.25);
        assert_eq!((to.tg, to.particles, to.chol), (2., 1., 0.5));
        from.move_fraction(&mut to, 1.);
        assert_eq!((to.tg, to.particles, to.chol), (8., 4., 2.));
        assert_eq!((from.tg, from.particles, from.chol), (0., 0., 0.));
    }

    #[test]
    fn fasting_reference_and_single_mechanisms() {
        let arm = ReferenceArm::new("female_ref");
        for raw in [
            "{}",
            r#"{"LPL":"biallelic_fcs"}"#,
            r#"{"LPL":"het_catalytic_lof"}"#,
            r#"{"LPL":"S447X"}"#,
            r#"{"ANGPTL3":"complete_lof"}"#,
            r#"{"APOC3":"het_lof"}"#,
            r#"{"APOB":"fhbl_post_edit_het"}"#,
            r#"{"APOB":"R3500Q"}"#,
            r#"{"PNPLA3":"I148MHom"}"#,
            r#"{"TM6SF2":"E167KHom"}"#,
        ] {
            let x = Input {
                genotype: serde_json::from_str(raw).unwrap(),
                ..Default::default()
            };
            let mut s = arm.initial();
            let r = Rates::new(&x, 0, 1.);
            for _ in 0..(90 * DAY / TICK) {
                s.advance(arm, &x, &r, day(TICK));
            }
            s.balance(arm.initial()).unwrap();
            assert!(s.plasma_tg() > 0. && s.hepatic() > 0. && s.b100() > 0.);
        }
    }
}

// Daily gut receipts carry grams of dietary TG. The original PK meal
// challenge remains a separate owner and cannot run in parallel.
pub(crate) const G_PER_MMOL: f64 = 0.80732;
pub(crate) fn daily_capacity(x: Option<&Input>, t: u64) -> f64 {
    x.map_or(1., |v| Rates::new(v, t, 1.).capacity)
}

pub(crate) fn dietary_clearance(
    stock: f64,
    minutes: f64,
    capacity: f64,
    relative_insulin: f64,
) -> f64 {
    stock * -(-0.085 * capacity * (0.6 + 0.4 * relative_insulin) * minutes).exp_m1()
}

impl Report {
    pub(crate) fn add_dietary_tg(&mut self, cm_mmol: f64, plasma_l: f64) {
        if cm_mmol > 0. {
            let concentration = cm_mmol / plasma_l;
            self.daily_chylomicron_tg_mmol_l = Some(concentration);
            self.plasma_tg_mmol_l += concentration;
            if let Some(m) = &mut self.mg_dl {
                m.plasma_tg += concentration * G_PER_MMOL * 100.;
            }
        }
    }
}
