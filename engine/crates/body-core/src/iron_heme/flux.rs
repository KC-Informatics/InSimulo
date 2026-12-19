//! U1, adult iron fluxes and typed sensitivity challenges. All rates and gains below
//! are illustrative, not fitted population estimates or dosing parameters.
use super::{round3, round4, IronHemeContext, IronHemeInput, IronHemeOutput};
use crate::bone_mineral::{BoneMineralInput, BoneMineralOutput, FgfPools};
use serde::{Deserialize, Serialize};
use serde_json::json;

mod multirate;
mod renal;
pub(crate) use renal::RenalCourse;

const DAY: u64 = 86_400_000_000;
pub(crate) const TICK: u64 = DAY / 32;
// Shared by the live solver and checkpoint validator. Reaching this time
// permits a block proposal only; smoothness and defect tests still apply.
const FIRST_BLOCK: u64 = DAY;
const CAP: f64 = 10.0; // circulating transferrin capacity, mg Fe
const RES: f64 = 100.0; // resting macrophage pool, mg Fe

#[derive(Debug, Clone, Copy, Default, PartialEq)]
enum Controller {
    #[default]
    Reference,
    Hfe,
    Hjv,
    Tfr2,
    Irida,
}

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Input {
    #[serde(default = "crate::living_body::challenge_default")]
    pub active: bool,
    pub basal_diet_mg_day: Option<f64>,
    pub oral_fe_mg_day: f64,
    pub iv_fe_mg_day: f64,
    pub menstruating: Option<bool>,
    pub initial_store_fraction: Option<f64>,
    pub hfe_expression_01: Option<f64>,
    pub hepatic_signal_loss_01: Option<f64>,
    pub clamp_hepcidin_to_reference: bool,
    pub clamp_fpn_to_reference: bool,
    #[serde(skip)]
    controller: Controller,
    #[serde(skip)]
    xlh: bool,
    #[serde(skip)]
    adhr: bool,
}

pub(crate) fn decode<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> Result<Option<Box<Input>>, D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Block {
        Switch(bool),
        Options(Box<Input>),
    }
    match Option::<Block>::deserialize(d)? {
        None => Ok(None),
        Some(Block::Switch(false)) => Ok(Some(Box::default())),
        Some(Block::Options(u)) => Ok(Some(u)),
        Some(Block::Switch(true)) => Err(serde::de::Error::custom("use iron_v2.active")),
    }
}

impl Input {
    pub(crate) fn basal() -> Self { Self { active: true, ..Self::default() } }

    pub(crate) fn bind(&mut self, gene: &str, class: &str) -> Result<(), String> {
        if matches!(class, "ref" | "c282y/+" | "heterozygous_carrier") {
            return Ok(());
        }
        match gene {
            "PHEX" => self.xlh = true,
            "FGF23" => self.adhr = true,
            _ => {
                if self.controller != Controller::Reference {
                    return Err(
                        "multiple U1 hepatic defects require an adjudicated joint signal".into(),
                    );
                }
                self.controller = match gene {
                    "HFE" => Controller::Hfe,
                    "HJV" => Controller::Hjv,
                    "TFR2" => Controller::Tfr2,
                    "TMPRSS6" => Controller::Irida,
                    _ => return Err("unknown U1 owner".into()),
                };
            }
        }
        Ok(())
    }

    pub(crate) fn validate(
        &self,
        req: &crate::living_body::LivingBodyRequest,
    ) -> Result<(), String> {
        let i = &req.iron_heme;
        if !matches!(req.subject.as_str(), "female_ref" | "male_ref")
            || (req.subject == "male_ref" && self.menstruating == Some(true))
            || (self.hfe_expression_01.is_some() && self.controller != Controller::Hfe)
            || (self.hepatic_signal_loss_01.is_some()
                && !matches!(
                    self.controller,
                    Controller::Hfe | Controller::Hjv | Controller::Tfr2
                ))
            || (self.hepatic_signal_loss_01.is_some() && self.hfe_expression_01.is_some())
            || (self.adhr && self.xlh)
        {
            return Err("invalid U1 sex or conflicting controller/phenotype".into());
        }
        if ![
            self.initial_store_fraction,
            self.hfe_expression_01,
            self.hepatic_signal_loss_01,
        ]
        .into_iter()
        .flatten()
        .all(|x| (0.0..=1.0).contains(&x))
            || ![
                self.basal_diet_mg_day.unwrap_or(10.0),
                self.oral_fe_mg_day,
                self.iv_fe_mg_day,
            ]
            .into_iter()
            .all(|x| (0.0..=500.0).contains(&x))
        {
            return Err("invalid U1 stock fraction or mg Fe/day".into());
        }
        if i.oral_iron_load != 0.0
            || i.iv_iron_load != 0.0
            || (i.haemolysis_severity > 0.0 && (i.chronic.is_some() || i.g6pd.is_some()))
            || req.bone_mineral.renal_challenge.intact_fgf23_excess_01 > 0.0
            || req.genes.keys().any(|k| {
                matches!(
                    k.trim().to_ascii_uppercase().as_str(),
                    "HAMP"
                        | "HFE"
                        | "HJV"
                        | "HFE2"
                        | "TMPRSS6"
                        | "TFR2"
                        | "PHEX"
                        | "FGF23"
                        | "KL"
                        | "KLB"
                )
            })
        {
            return Err("U1 requires physical iron inputs and a single owner per mechanism".into());
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Stocks {
    tf: f64,
    ntbi: f64,
    res: f64,
    // Signed, exchangeable portion of the RES relative to the opening
    // reference inventory. Keep meal pulses separate from RBC recycling.
    #[serde(default, skip_serializing_if = "is_zero")]
    dietary_res_delta: f64,
    liver: f64,
    marrow: f64,
    rbc: f64,
    absorbed: f64,
    #[serde(default,skip_serializing_if="no_diet")]
    daily: [f64;4],
    iv: f64,
    obligatory: f64,
    bleed: f64,
    #[serde(default, skip_serializing_if = "is_zero")]
    packed_mg: f64,
    #[serde(default, skip_serializing_if="Option::is_none")]
    transit: Option<Transit>,
    microcytosis: f64,
    fgf: FgfPools,
    // In wire order: RBC, recycling RES, dietary RES, liver, marrow,
    // absorption, IV input, obligatory loss, bleeding. Numerical state
    // travels with each anchor, never as another physical observable.
    #[serde(default, skip_serializing)]
    carry: [f64; 9],
    // Food is a separate subtotal of absorption. Packed cells are an
    // external input, independent of both IV iron and bleeding.
    #[serde(default, skip_serializing)]
    food_carry: f64,
    #[serde(default, skip_serializing)]
    packed_carry: f64,
}

fn is_zero_carry(c: &[f64; 9]) -> bool {
    *c == [0.; 9]
}

// The convergence oracle compares just the physical Stocks. Checkpoint
// snapshots and grid cache identities also need the numerical remainders.
#[derive(Serialize)]
struct SavedStocks<'a> {
    #[serde(flatten)]
    stocks: &'a Stocks,
    #[serde(skip_serializing_if = "is_zero_carry")]
    carry: [f64; 9],
    #[serde(skip_serializing_if = "is_zero")]
    food_carry: f64,
    #[serde(skip_serializing_if = "is_zero")]
    packed_carry: f64,
}

impl Stocks {
    fn saved(&self) -> SavedStocks<'_> {
        SavedStocks {
            stocks: self,
            carry: self.carry,
            food_carry: self.food_carry,
            packed_carry: self.packed_carry,
        }
    }
}

fn save_stocks<S: serde::Serializer>(x: &Stocks, serializer: S) -> Result<S::Ok, S::Error> {
    x.saved().serialize(serializer)
}

#[inline]
fn credit(stock: &mut f64, change: f64, low: &mut f64) {
    (*stock, *low) = crate::conservation_bus::credited(*stock, change, *low);
}

fn no_diet(x:&[f64;4])->bool { *x==[0.;4] }
// Five daily cohorts of *deviations* from maintenance replacement.
// Signed quantities schedule production, not another store of Fe. All
// their iron is already accounted for by Stocks.marrow. A completed day
// supplies a uniform rate five days later (one-day age resolution).
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Transit {
    days: [f64; 5],
    today: f64,
    delivery_mg_day: f64,
    // Last accepted rate modifier for reporting only. Never a forcing
    // for the next step. Old saves predate reduced renal survival.
    #[serde(default, skip_serializing_if = "is_zero")]
    renal_hazard: f64,
}

impl Transit {
    fn empty() -> Self {
        Self {
            days: [0.; 5],
            today: 0.,
            delivery_mg_day: 0.,
            renal_hazard: 0.,
        }
    }
    fn valid(&self) -> bool {
        self.delivery_mg_day.is_finite()
            && self.delivery_mg_day >= 0.
            && (0.0..=1.0).contains(&self.renal_hazard)
            && self
                .days
                .iter()
                .chain([&self.today])
                .all(|v| v.is_finite() && v.abs() < 1e10)
    }
    fn release(&self) -> f64 {
        self.days[0]
    }
    fn close_day(&mut self) {
        self.days.rotate_left(1);
        self.days[4] = std::mem::take(&mut self.today);
    }
}

fn is_zero(x: &f64) -> bool {
    *x == 0.
}

impl Stocks {
    fn total(&self) -> f64 {
        self.tf + self.ntbi + self.res + self.dietary_res_delta + self.liver + self.marrow + self.rbc
    }
    fn residual(&self, start: f64) -> f64 {
        self.total() - start - self.absorbed - self.iv + self.obligatory + self.bleed - self.packed_mg
    }
    fn valid_carry(&self) -> bool {
        let bounded = |x: f64, low: f64| low.abs() <= x.abs() * f64::EPSILON;
        [self.rbc, self.res, self.dietary_res_delta, self.liver, self.marrow,
            self.absorbed, self.iv, self.obligatory, self.bleed]
            .into_iter().zip(self.carry).all(|(x, low)| bounded(x, low))
            && bounded(self.daily[0], self.food_carry)
            && bounded(self.packed_mg, self.packed_carry)
    }

    fn valid(&self, start: f64) -> bool {
        [
            self.tf,
            self.ntbi,
            self.res,
            self.res + self.dietary_res_delta,
            self.liver,
            self.marrow,
            self.rbc,
            self.absorbed,
            self.iv,
            self.obligatory,
            self.bleed,
            self.packed_mg,
            start,
        ]
        .iter()
        .all(|x| (0.0..1e10).contains(x))
            && self.daily.iter().all(|x|x.is_finite() && *x>=0.)
            && (0.0..=1.0).contains(&self.microcytosis)
            && self.tf <= CAP
            && self.valid_carry()
            && self.fgf.valid()
            && self.transit.as_ref().is_none_or(Transit::valid)
            && self.residual(start).abs() < 1e-9 * (start + self.absorbed + self.iv).max(1.0)
    }
}

// Peg partial observations to the last complete block, fine tick or therapy change. Resume
// by replaying its fractional tail rather than changing the numerical grid.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Checkpoint {
    clock_us: u64,
    anchor_us: u64,
    #[serde(serialize_with = "save_stocks")]
    anchor: Stocks,
    #[serde(serialize_with = "save_stocks")]
    current: Stocks,
    start_mg: f64,
    drivers: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    held_renal: Option<renal::Held>,
}

fn bind_transferrin(mass: f64, capacity: f64) -> (f64, f64) {
    (mass.min(capacity), (mass - capacity).max(0.0))
}

#[derive(Clone, Copy)]
struct Reference {
    tsat: f64,
    liver: f64,
    rbc: f64,
    demand: f64,
    menses: f64,
    hamp: f64,
    loss: f64,
    inflammation: f64,
    ckd: f64,
    haemolysis: f64,
    chemo: f64,
}

struct Flux {
    hepcidin: f64,
    fpn: f64,
    absorption: f64,
    delivery: f64,
    recycle: f64,
    release: f64,
    uptake: f64,
    export: f64,
    maturation: f64,
    deficiency: f64,
}

impl Reference {
    fn new(u: &Input, i: &IronHemeInput, ctx: IronHemeContext, menstruating: bool) -> Self {
        let male = ctx.is_male;
        let menses = if menstruating { 0.4 } else { 0.0 };
        let rbc = if male { 2500.0 } else { 2100.0 };
        // HFE penetrance scenarios, not probabilities. An unaffected stratum
        // is selectable in either sex. Do not infer clinical disease from C282Y.
        let loss = u.hepatic_signal_loss_01.unwrap_or(match u.controller {
            Controller::Hfe => {
                0.55 * u
                    .hfe_expression_01
                    .unwrap_or(if menstruating { 0.60 } else { 1.0 })
            }
            Controller::Hjv => 0.98,
            Controller::Tfr2 => 0.89,
            _ => 0.0,
        });
        Self {
            tsat: if male { 0.32 } else { 0.28 },
            liver: if male { 850.0 } else { 320.0 },
            rbc,
            demand: rbc / 120.0 + menses,
            menses,
            hamp: if male { 26.0 } else { 22.0 },
            loss,
            inflammation: (i.inflammation_il6_load
                + 1.15 * ctx.sepsis_severity
                + 0.72 * ctx.cancer_burden
                + 0.32 * ctx.il6_gene_l2.max(0.0).tanh())
            .clamp(0.0, 2.8),
            ckd: renal::drive(ctx.gfr_ml_min),
            haemolysis: i.haemolysis(),
            chemo: ctx.chemo_myelosuppression.clamp(0.0, 1.0),
        }
    }

    fn initial(&self, u: &Input) -> Stocks {
        let k = u.initial_store_fraction.unwrap_or(1.0);
        Stocks {
            tf: self.tsat * CAP,
            ntbi: 0.0,
            res: RES * k,
            dietary_res_delta: 0.,
            liver: self.liver * k,
            marrow: self.demand * 5.0,
            rbc: self.rbc,
            absorbed: 0.0,
            daily: [0.;4],
            iv: 0.0,
            obligatory: 0.0,
            bleed: 0.0,
            packed_mg: 0.0,
            transit: None,
            microcytosis: 0.0,
            fgf: FgfPools::default(),
            carry: [0.; 9],
            food_carry: 0.,
            packed_carry: 0.,
        }
    }

    fn rates(&self, u: &Input, s: Stocks) -> Flux {
        self.rates_at(u, &s, &WindowFactors::new(self))
    }

    #[inline]
    fn rates_at(&self, u: &Input, s: &Stocks, fixed: &WindowFactors) -> Flux {
        let sat = s.tf / CAP;
        let ratio = sat / self.tsat;
        let stores = s.liver / self.liver;
        let erythroid = (1.0 - s.rbc / self.rbc).max(0.0);
        // One HAMP drive. No direct proteolysis of HJV and no muscle signal.
        // Defaults are matched sensitivity contrasts, not a gene severity rank.
        // Diminishing store feedback above repletion. Unlike the rapid Tf
        // response, excess storage is buffered in the hepatic compartment.
        let reserve = stores.sqrt();
        let buffered = reserve.min(1.0) + 0.15 * (reserve - 1.0).max(0.0);
        let bmp = (0.55 * buffered + 0.45 * ratio).min(4.0) * (1.0 - self.loss);
        let brake_loss = if u.controller == Controller::Irida {
            5.5
        } else {
            0.0
        };
        let drive = (bmp * (1.0 - 0.55 * self.haemolysis) / (1.0 + 2.0 * erythroid)
            + brake_loss
            + 4.0 * self.inflammation
            + 2.2 * self.ckd)
            .min(14.0);
        let rel = if u.clamp_hepcidin_to_reference {
            1.0
        } else {
            drive
        };
        let fpn = if u.clamp_fpn_to_reference {
            0.5
        } else {
            1.0 / (1.0 + rel * rel)
        };
        let absorption0 = fixed.absorption0;
        let x = 2.0 * fpn;
        let absorption = if fpn > 0.5 {
            absorption0 + (0.40 - absorption0) * (x - 1.0)
        } else {
            // x^(7/4) for x >= 0. Both roots lower to f64.sqrt on WASM.
            let root = x.sqrt();
            absorption0 * (x * root * root.sqrt())
        };
        let recycle = s.rbc / 120.0 * (1.0 + 0.80 * self.haemolysis);
        let release_gate = if x >= 1.0 {
            1.0
        } else if x == 0.0 {
            0.0
        } else {
            x.powf(0.90)
        };
        let release = fixed.recycle0 * (s.res / RES) * release_gate;
        let delivery = self.demand
            * (1.0 + 0.6 * self.haemolysis + 2.0 * erythroid)
            * ratio.min(1.0)
            * fixed.chemo
            * fixed.renal;
        // Hepatic import accelerates as unoccupied binding capacity falls.
        // NTBI, if present, is cleared separately into hepatic storage.
        let occupied = |x: f64| x / (1.01 - x);
        // Below repletion, preferential uptake by erythroid precursors.
        let uptake = 4.0 * (1.0 - fpn) * ratio * ratio.min(1.0).powi(2)
            + 0.25 * (occupied(sat) - fixed.occupied0).max(0.0);
        let export = if stores == 0.0 {
            0.0
        } else {
            4.0 * fpn * stores.powf(0.3)
        };
        Flux {
            hepcidin: self.hamp * rel,
            fpn,
            absorption,
            recycle,
            release,
            delivery,
            uptake,
            export,
            maturation: s.marrow / 5.0,
            deficiency: (1.0 - ratio).max(0.0),
        }
    }
}

// Limit all three outgoing legs by a single donor fraction. Their
// actual sum is the debit, even when the last multiply rounds upward.
fn transferrin_debit(
    tf: f64, dt: f64, delivery: f64, uptake: f64, loss: f64,
) -> (f64, f64, f64, f64) {
    let legs = |span: f64| {
        let (a, b, c) = (span * delivery, span * uptake, span * loss);
        (a, b, c, a + b + c)
    };
    let full = legs(dt);
    if full.3 <= tf {
        return full;
    }
    let mut span = dt * (tf / full.3);
    let mut paid = legs(span);
    while paid.3 > tf {
        span = span.next_down();
        paid = legs(span);
    }
    paid
}

// Simultaneous transfers in mg Fe, limited by pre-step donors. Ingested
// material enters the system boundary only on successful gut absorption.
impl Stocks {
    fn advance(&mut self, r: &Reference, f: Flux, dt: f64, diet: f64, iv: f64, bleed: f64) {
        self.transfer(r, f, dt, diet, iv, bleed, None, None)
    }

    fn transfer(
        &mut self,
        r: &Reference,
        f: Flux,
        dt: f64,
        diet: f64,
        iv: f64,
        bleed: f64,
        live: Option<RenalReserve>,
        standard_meal: Option<f64>,
    ) {
        let direct = diet * f.absorption * dt;
        let mut gut = direct;
        if let Some(absorbed) = standard_meal {
            // Bridge the diurnal pulses from existing stores. At most one
            // day of maintenance is available before an accepted receipt.
            let accessible = (1. + r.menses).min(self.res) + self.dietary_res_delta;
            let release = (10. * f.absorption * dt).min((accessible + absorbed).max(0.));
            credit(&mut self.dietary_res_delta, absorbed - release, &mut self.carry[2]);
            credit(&mut self.daily[0], absorbed, &mut self.food_carry);
            gut += release;
        }
        let injected = iv * dt;
        // Lost blood carries its current red-cell iron concentration.
        let rbc_demand = f.recycle + (r.menses + bleed) * self.rbc / r.rbc;
        let rbc_dt = dt.min(self.rbc / rbc_demand.max(f64::MIN_POSITIVE));
        let removed = (rbc_dt * rbc_demand).min(self.rbc);
        let recycled = (rbc_dt * f.recycle).min(removed);
        // Scale basal losses down as the accessible pool empties.
        let obligatory = 1.0 - f.deficiency;
        let (delivery, uptake, loss, debit) =
            transferrin_debit(self.tf, dt, f.delivery, f.uptake, obligatory);
        let release = (dt * f.release).min(self.res);
        let export = (dt * f.export).min(self.liver);
        // Constitutive renewal balances 120-day senescence of the
        // surviving pool and physiological losses. A change in delivery
        // relative to that demand must traverse marrow before contributing
        // to circulating volume. Pathological lysis/external losses are
        // never offset by an instantaneous increase in production.
        let (matur, removed, recycled) = if let Some(reserve) = live {
            let renewal = self.rbc / 120. + r.menses * self.rbc / r.rbc;
            let transit = self.transit.get_or_insert_with(Transit::empty);
            transit.delivery_mg_day = delivery / dt;
            transit.today += delivery - renewal * dt;
            let matur = (dt * (renewal + transit.release()).max(0.)).min(self.marrow);
            transit.renal_hazard = reserve.excess_hazard();
            let decay = (1. + 0.80 * r.haemolysis + transit.renal_hazard) / 120.;
            let k = decay + (r.menses + bleed) / r.rbc;
            // Stable exponential solution with held release. Evaluate the
            // small change directly around the balanced renewal rate.
            let change = (matur / dt - k * self.rbc) * (-(-dt * k).exp_m1() / k);
            let removed = (matur - change).max(0.).min(self.rbc + matur);
            (matur, removed, removed * (decay / k))
        } else {
            ((dt * f.maturation).min(self.marrow), removed, recycled)
        };
        let labile = (self.ntbi * dt * 4.0).min(self.ntbi);
        credit(&mut self.rbc, matur - removed, &mut self.carry[0]);
        credit(&mut self.res, recycled - release, &mut self.carry[1]);
        credit(&mut self.liver, (uptake - export) + labile, &mut self.carry[3]);
        credit(&mut self.marrow, delivery - matur, &mut self.carry[4]);
        let incoming = gut + injected + release + export + (self.ntbi - labile);
        let available = self.tf + (incoming - debit);
        (self.tf, self.ntbi) = bind_transferrin(available, CAP);
        credit(&mut self.obligatory, loss, &mut self.carry[7]);
        credit(&mut self.bleed, removed - recycled, &mut self.carry[8]);
        // The oral prescription crosses the boundary independently of
        // food. Internal store release never counts as new absorption.
        credit(&mut self.absorbed, direct + standard_meal.unwrap_or(0.), &mut self.carry[5]);
        credit(&mut self.iv, injected, &mut self.carry[6]);
    }
}

/// Structural renal impairment on the existing iron-axis scale. The
/// instantaneous filtration used by HAMP is a separate, faster input.
#[derive(Clone, Copy, Default)]
pub(crate) struct RenalReserve(f64);

impl RenalReserve {
    pub(crate) fn new(gfr: f64) -> Self {
        Self(renal::drive(gfr))
    }

    pub(crate) fn epo_target(self, sensor: f64) -> f64 {
        // Loss of inducible EPO response, not subtraction of baseline
        // hormone (Mercadal et al., PMID 22096037). Keep the host's 30%
        // residual capacity at maximal injury. Scale the log response
        // only for a positive oxygen deficit. The existing renal factor
        // on delivery is downstream resistance, not a second EPO dose.
        let recruitment = if sensor > 0. { 1. - 0.70 * self.0 } else { 1. };
        (5.701637380261343 * sensor * recruitment).exp().min(10.)
    }

    fn excess_hazard(self) -> f64 {
        // Linear survival-time interpolation from 120 to 60 d (Li et al.,
        // PMID 31550724). Express the excess as multiples of normal
        // senescence. Independent lysis adds hazard, not a second Fe loss.
        self.0 / (2. - self.0)
    }
}

// A live bus step uses the same Fe stocks and transport law as the
// autonomous U1 course. There is no second erythroid inventory.
pub(crate) struct Marrow {
    r: Reference,
    u: Input,
    therapy: u64,
    bleed: f64,
    kl: f64,
    initial: Stocks,
    start_mg: f64,
}

impl Marrow {
    pub(crate) fn new(
        req: &crate::living_body::LivingBodyRequest,
        previous: Option<&Checkpoint>,
    ) -> Self {
        let u = req.iron_v2.as_deref().cloned().unwrap_or_else(Input::basal);
        let i = &req.iron_heme;
        let male = req.subject == "male_ref";
        let cycles = u
            .menstruating
            .unwrap_or(!male && req.bone_mineral.postmenopausal_estrogen_loss == 0.);
        let r = Reference::new(
            &u,
            i,
            IronHemeContext {
                is_male: male,
                horizon_days: 0.,
                gfr_ml_min: 105.,
                epo_mu_ml: 0.,
                sepsis_severity: 0.,
                cancer_burden: 0.,
                il6_gene_l2: req.genes.get("IL6").copied().unwrap_or(0.),
                chemo_myelosuppression: 0.,
                trauma_blood_loss_ml: 0.,
                trauma_fracture_hematoma_ml: 0.,
            },
            cycles,
        );
        let initial = r.initial(&u);
        Self {
            r,
            u,
            therapy: (i.iron_therapy_start_day.unwrap_or_default() * DAY as f64).round() as u64,
            bleed: i.chronic_blood_loss_ml_day * 0.45,
            kl: req
                .bone_mineral
                .renal_challenge
                .renal_membrane_klotho_competence,
            start_mg: previous.map_or(initial.total(), |p| p.start_mg),
            initial,
        }
    }

    // A delayed admission can follow a passive prefix. Preserve the
    // already dated dietary, obligatory and marrow throughputs at entry.
    pub(crate) fn admit(&self, prior: Option<&Checkpoint>, at: u64, immune: Option<crate::basal_immune_axis::Course>) -> Result<(Stocks, Stocks), String> {
        let initial;
        let cp = match prior {
            Some(cp) => cp,
            None => {
                initial = self.checkpoint(0, self.initial, 0, self.initial);
                &initial
            }
        };
        if cp.clock_us > at
            || cp.anchor_us > cp.clock_us
            || cp.start_mg <= 0.
            || cp.drivers.len() > 4096
        {
            return Err("invalid erythroid entry".into());
        }
        self.check(cp.anchor)?;
        self.check(cp.current)?;
        if cp.clock_us < at {
            let mut cp = cp.clone();
            if immune.is_none_or(|c| !cp.drivers.starts_with(&format!("u1{}", serde_json::to_string(&c).unwrap_or_default()))) {
                cp.anchor = cp.current;
                cp.anchor_us = cp.clock_us;
            }
            // Finish the passive prefix on the same absolute immune cells
            // as evaluate_with_meals. A fractional save is not a new cell.
            let grid = Grid::new();
            while cp.clock_us < at {
                let (end, extra) = immune.map_or((at, 0.), |c| c.iron_cell(cp.clock_us, at, TICK));
                let r = Reference { inflammation: (self.r.inflammation + extra).min(2.8), ..self.r };
                advance_window(&r, &self.u, &mut cp, end, self.therapy,
                    self.u.basal_diet_mg_day.unwrap_or(10.), self.bleed, self.kl, &grid)?;
                if immune.is_some_and(|c| c.therapy_at(end)) {
                    cp.anchor = cp.current;
                    cp.anchor_us = end;
                }
            }
            return Ok((cp.current, prior.map_or(self.initial, |p| p.anchor)));
        }
        Ok((cp.current, cp.anchor))
    }

    pub(crate) fn check(&self, s: Stocks) -> Result<(), String> {
        if !s.valid(self.start_mg) {
            return Err("invalid circulating iron ledger".into());
        }
        Ok(())
    }

    pub(crate) fn checkpoint(
        &self,
        anchor_us: u64,
        anchor: Stocks,
        clock_us: u64,
        current: Stocks,
    ) -> Checkpoint {
        Checkpoint {
            clock_us,
            anchor_us,
            anchor,
            current,
            start_mg: self.start_mg,
            drivers: "circulation".into(),
            held_renal: None,
        }
    }

    pub(crate) fn fraction(&self, s: Stocks) -> f64 {
        s.rbc / self.r.rbc
    }

    pub(crate) fn step(
        &self,
        s: &mut Stocks,
        at: u64,
        us: u64,
        gfr: f64,
        reserve: RenalReserve,
        epo_gain: f64,
        chemo: f64,
        external_fraction: f64,
        extra_inflammation: f64,
        meal_fe_mg: Option<(f64, Option<f64>)>,
    ) -> Result<f64, String> {
        let r = Reference {
            ckd: renal::drive(gfr),
            inflammation: (self.r.inflammation + extra_inflammation).min(2.8),
            chemo,
            ..self.r
        };
        let u = &self.u;
        let before = s.rbc;
        let mut left = at;
        while left < at + us {
            let mut f = r.rates(u, *s);
            // Replace the instantaneous erythroid drive, never stack it.
            let anaemia = (1. - self.fraction(*s)).max(0.);
            f.delivery *=
                (epo_gain + 0.6 * r.haemolysis) / (1. + 0.6 * r.haemolysis + 2. * anaemia);
            let mut end = (at + us).min((left / DAY + 1) * DAY);
            if left < self.therapy {
                end = end.min(self.therapy);
            }
            let (oral, iv) = if left >= self.therapy {
                (u.oral_fe_mg_day, u.iv_fe_mg_day)
            } else {
                (0., 0.)
            };
            // The accepted duodenal receipt replaces basal oral iron.
            let dt = (end - left) as f64 / DAY as f64;
            let (diet, standard_meal) = match meal_fe_mg {
                None => (u.basal_diet_mg_day.unwrap_or(10.), None),
                Some((mg, menu)) => {
                    let delivered = mg * ((end - left) as f64 / us as f64);
                    if let Some(ration) = menu {
                        // U1 uses a 10 mg/day reference diet. Normalize only
                        // the standard 12/15 mg menu, never a custom meal.
                        (0., Some(delivered * (10. / ration) * f.absorption))
                    } else {
                        credit(&mut s.daily[0], delivered * f.absorption, &mut s.food_carry);
                        (mg * DAY as f64 / us as f64, None)
                    }
                }
            };
            s.transfer(&r, f, dt, diet + oral, iv, self.bleed, Some(reserve), standard_meal);
            if end % DAY == 0 {
                if let Some(history) = &mut s.transit {
                    history.close_day();
                }
            }
            left = end;
        }
        let net = (s.rbc - before) / r.rbc;
        // Physical haemostasis already owns this external RBC packet.
        // Book only its Fe counterpart, never count it as marrow output.
        let external = external_fraction * r.rbc;
        credit(&mut s.rbc, external, &mut s.carry[0]);
        credit(&mut s.bleed, (-external).max(0.), &mut s.carry[8]);
        credit(&mut s.packed_mg, external.max(0.), &mut s.packed_carry);
        let deficit = (1. - s.tf / (r.tsat * CAP)).max(0.);
        let (relax, fgf) = weights(us);
        s.microcytosis += (deficit - s.microcytosis) * relax;
        s.fgf
            .advance_step(fgf, deficit, u.adhr, u.xlh, self.kl * (1. - r.ckd));
        self.check(*s)?;
        Ok(net)
    }
}

impl Checkpoint {
    pub(crate) fn edges(&self) -> (u64, u64) {
        (self.anchor_us, self.clock_us)
    }
}

// The renal drive can change at every held observation. Only duration
// weights span those changes. Keep the order of all state-dependent products.
struct WindowFactors {
    absorption0: f64,
    recycle0: f64,
    occupied0: f64,
    chemo: f64,
    renal: f64,
}

impl WindowFactors {
    fn new(r: &Reference) -> Self {
        Self {
            absorption0: (1. + r.menses) / 10.,
            recycle0: r.rbc / 120.,
            occupied0: r.tsat / (1.01 - r.tsat),
            chemo: 1. - 0.88 * r.chemo,
            renal: 1. - 0.30 * r.ckd,
        }
    }
}

type Weights = (f64, crate::bone_mineral::FgfStep);

fn weights(us: u64) -> Weights {
    let dt = us as f64 / DAY as f64;
    (-(-dt / 45.0).exp_m1(), crate::bone_mineral::FgfStep::new(dt))
}

type Daily = crate::living_body::daily::nutrition::Intake;
struct Grid<'a> {
    daily: Option<&'a Daily>,
    regular: Weights,
    fine: Weights,
}

impl Grid<'_> {
    fn new() -> Self {
        Self { daily:None, regular: weights(TICK), fine: weights(TICK / 8) }
    }
}

#[cfg(test)]
// A zero block limit runs the original fine grid as a convergence oracle.
fn integrate(
    r: &Reference,
    u: &Input,
    cp: &mut Checkpoint,
    end: u64,
    therapy: u64,
    diet: f64,
    bleed: f64,
    kl: f64,
    max_days: u64,
) -> Result<Stocks, String> {
    integrate_grid(r, u, cp, end, therapy, diet, bleed, kl, max_days, &Grid::new())
}

fn integrate_grid(
    r: &Reference,
    u: &Input,
    cp: &mut Checkpoint,
    end: u64,
    therapy: u64,
    diet: f64,
    bleed: f64,
    kl: f64,
    max_days: u64,
    grid_weights: &Grid,
) -> Result<Stocks, String> {
    let mut t = cp.anchor_us;
    let mut s = cp.anchor;
    let fixed = WindowFactors::new(r);
    let start_mg = cp.start_mg;
    let tick = |s: &mut Stocks, at:u64, width:u64, dt: f64, mut intake: f64, iv: f64, (relax, fgf): Weights| {
        let rates = r.rates_at(u, s, &fixed);
        if let Some(plan)=grid_weights.daily {
            let a=plan.nutrients(at,at+width);
            intake+=a.duodenal_fe_mg/dt;
            credit(&mut s.daily[0], a.duodenal_fe_mg * rates.absorption, &mut s.food_carry);
        }
        s.advance(r, rates, dt, intake, iv, bleed);
        let deficit = (1.0 - s.tf / (r.tsat * CAP)).max(0.0);
        s.microcytosis += (deficit - s.microcytosis) * relax;
        s.fgf.advance_step(fgf, deficit, u.adhr, u.xlh, kl);
        if !s.valid(start_mg) {
            return Err("invalid stock or U1 conservation failure".to_string());
        }
        Ok(())
    };
    while t < end {
        let (oral, iv) = if t >= therapy {
            (u.oral_fe_mg_day, u.iv_fe_mg_day)
        } else {
            (0.0, 0.0)
        };
        let boundary = if therapy > t { therapy.min(end) } else { end };
        // Resolve initial redistribution on the original grid, then try
        // autonomous blocks on day boundaries. A partial observation keeps
        // the block anchor for exact replay. A dose change always reanchors.
        if max_days > 0 && t >= FIRST_BLOCK && t % DAY == 0 && boundary - t >= TICK {
            let drive = multirate::Drive { diet: diet + oral, iv, bleed };
            if let Some((out, span, complete)) =
                multirate::block(r, u, s, drive, boundary - t, max_days)
            {
                if out.valid(cp.start_mg) {
                    s = out;
                    t += span;
                    if complete || t == therapy {
                        cp.anchor = s;
                        cp.anchor_us = t;
                    }
                    continue;
                }
            }
        }
        // The slope of occupied/(1.01-occupied) is steep near capacity.
        // Above 90% occupancy the finer fixed grid keeps the incremental
        // hepatic uptake response below one donor pool per step.
        // A run ends before any fine tick, clipped observation, therapy
        // change or multirate attempt. Validate every tick. Only the last
        // complete boundary needs to be copied to the replay anchor.
        if t % TICK == 0 && boundary - t >= TICK && s.tf <= 0.90 * CAP {
            let intake = diet + oral;
            loop {
                tick(&mut s, t,TICK,TICK as f64 / DAY as f64, intake, iv, grid_weights.regular)?;
                t += TICK;
                if boundary - t < TICK || s.tf > 0.90 * CAP
                    || (max_days > 0 && t >= FIRST_BLOCK && t % DAY == 0)
                {
                    break;
                }
            }
            cp.anchor = s;
            cp.anchor_us = t;
            continue;
        }
        let step = if s.tf > 0.90 * CAP { TICK / 8 } else { TICK };
        let grid = (t / step + 1) * step;
        let next = grid.min(boundary);
        let w = match next - t {
            TICK => grid_weights.regular,
            n if n == TICK / 8 => grid_weights.fine,
            n => weights(n),
        };
        tick(&mut s, t,next-t,(next - t) as f64 / DAY as f64, diet + oral, iv, w)?;
        t = next;
        if t == grid || t == therapy {
            cp.anchor = s;
            cp.anchor_us = t;
        }
    }
    Ok(s)
}

fn advance_window(
    r: &Reference, u: &Input, cp: &mut Checkpoint, end: u64,
    therapy: u64, diet: f64, bleed: f64, kl: f64, grid: &Grid,
) -> Result<(), String> {
    let initial = r.initial(u);
    let mut t = cp.anchor_us;
    let mut s = cp.anchor;
    // Balanced adult fixed point: solve the integrated throughputs exactly.
    // Internal iron exchange cancels. Do not fast-forward a depleted store,
    // changed menstrual demand, an ongoing treatment, or a residual FGF pool.
    if (r.loss == 0. || u.clamp_fpn_to_reference || u.clamp_hepcidin_to_reference) && r.haemolysis == 0. && r.inflammation == 0. && r.ckd == 0.
        && r.chemo == 0. && u.controller != Controller::Irida && !u.xlh
        && diet == 10. && bleed == 0. && u.oral_fe_mg_day == 0. && u.iv_fe_mg_day == 0.
        && s.tf == initial.tf && s.res == RES && s.liver == r.liver
        && s.marrow == initial.marrow && s.rbc == r.rbc && s.ntbi == 0.
        && s.microcytosis == 0. && s.fgf.at_reference()
    {
        // Integrate from the original equilibrium anchor if the entire
        // prefix has been at reference. Splitting cannot change a last bit.
        let previous = t as f64 / DAY as f64;
        if cp.start_mg == initial.total() && is_zero_carry(&s.carry)
            && s.iv == 0. && s.obligatory == previous
            && s.absorbed == previous*(1.+r.menses) && s.bleed == previous*r.menses {
            t = 0;
            s = initial;
        }
        let dt = (end - t) as f64 / DAY as f64;
        credit(&mut s.absorbed, dt * (1. + r.menses), &mut s.carry[5]);
        credit(&mut s.obligatory, dt, &mut s.carry[7]);
        credit(&mut s.bleed, dt * r.menses, &mut s.carry[8]);
        s.fgf.advance(dt, 0., false, false, kl);
        t = end;
        cp.anchor = s;
        cp.anchor_us = t;
    }
    // Share autonomous full-grid steps only. For resumed intervals require
    // exactly the same phase, starting stocks (including the FGF pools and
    // every cumulative ledger), sex-specific constants and driver history.
    // Do not cache a patient's request or endpoint. Always integrate the
    // last day, therapy boundaries and partial observations independently.
    thread_local! {
        static GRID: std::cell::RefCell<Vec<(String,u64,Stocks)>> = const { std::cell::RefCell::new(Vec::new()) };
    }
    let key = if end > t + 2*DAY && therapy == 0 && t % TICK == 0 {
        Some(serde_json::to_string(&(t, s.saved(), cp.start_mg, &cp.drivers, r.rbc, r.chemo))
            .map_err(|e| e.to_string())?)
    } else { None };
    let limit = end.saturating_sub(DAY) / DAY * DAY;
    if let Some(k) = &key {
        GRID.with_borrow(|grid| {
            if let Some((_,us,stocks)) = grid.iter().filter(|(id,us,_)| id==k && *us<=limit)
                .max_by_key(|(_,us,_)| *us) {
                cp.anchor_us = *us;
                cp.anchor = *stocks;
            }
        });
        if cp.anchor_us < limit {
            // Keep only the last *completed* block before the final day.
            // A dense observation inside it is never a valid restart state.
            let start = cp.anchor_us;
            integrate_grid(r, u, cp, limit, therapy, diet, bleed, kl, multirate::MAX_DAYS, grid)?;
            if cp.anchor_us > start {
                GRID.with_borrow_mut(|cache| {
                    if cache.len() == 64 { cache.remove(0); }
                    cache.push((k.clone(), cp.anchor_us, cp.anchor));
                });
            }
        }
    }
    let s = integrate_grid(r, u, cp, end, therapy, diet, bleed, kl, multirate::MAX_DAYS, grid)?;
    cp.current = s;
    cp.clock_us = end;
    Ok(())
}

pub(crate) struct Outcome {
    pub iron: IronHemeOutput,
    pub bone: BoneMineralOutput,
    pub checkpoint: Checkpoint,
}

#[cfg(test)]
fn evaluate(u:&Input, i:&IronHemeInput, ctx:IronHemeContext, b:&BoneMineralInput,
    bc: crate::bone_mineral::BoneMineralContext<'_>, saved:Option<&Checkpoint>,
    course:Option<RenalCourse>) -> Result<Outcome,String> {
    evaluate_with_meals(u,i,ctx,b,bc,saved,course,None,None)
}
pub(crate) fn evaluate_with_meals(
    u: &Input,
    i: &IronHemeInput,
    ctx: IronHemeContext,
    b: &BoneMineralInput,
    bc: crate::bone_mineral::BoneMineralContext<'_>,
    saved: Option<&Checkpoint>,
    course: Option<RenalCourse>,
    daily:Option<&Daily>,
    immune: Option<crate::basal_immune_axis::Course>,
) -> Result<Outcome, String> {
    // Do not backdate a terminal acute or oncology state to the entire
    // iron interval. Chronic inflammatory load can be changed at checkpoints.
    if ctx.trauma_blood_loss_ml > 0.0
        || ctx.trauma_fracture_hematoma_ml > 0.0
        || ctx.sepsis_severity > 0.0
        || ctx.cancer_burden > 0.0
        || ctx.chemo_myelosuppression > 0.0
    {
        return Err("U1 needs an exposure history for acute bleeding, sepsis or oncology".into());
    }
    let menstruating = u
        .menstruating
        .unwrap_or(!ctx.is_male && b.postmenopausal_estrogen_loss == 0.0);
    let r = Reference::new(u, i, ctx, menstruating);
    let initial = r.initial(u);
    // A unitless legacy challenge or a zero-rate prescription must not
    // split a conserved Fe tick or disable reuse of its original anchor.
    let therapy = if u.oral_fe_mg_day > 0. || u.iv_fe_mg_day > 0. {
        (i.iron_therapy_start_day.unwrap_or(0.0) * DAY as f64).round() as u64
    } else {
        0
    };
    let diet = if daily.is_some(){0.}else{u.basal_diet_mg_day.unwrap_or(10.0)};
    let bleed = i.chronic_blood_loss_ml_day * 0.45;
    let competence = b.renal_challenge.renal_membrane_klotho_competence;
    // The driver stamp only includes inputs acting at the observation
    // time. A future prescription must not change even the saved stocks.
    let immune_key = immune.map(|c| serde_json::to_string(&c))
        .transpose().map_err(|e| e.to_string())?;
    let stamp = |time: u64, ckd: f64| {
        let mut key = String::from("u1");
        if let Some(id) = &immune_key {
            key.push_str(id);
        }
        let scalars = [
            diet,
            bleed,
            r.menses,
            r.haemolysis,
            r.inflammation,
            ckd,
            r.loss,
            competence * (1.0 - ckd),
            if time >= therapy {
                u.oral_fe_mg_day
            } else {
                0.0
            },
            if time >= therapy { u.iv_fe_mg_day } else { 0.0 },
        ];
        for x in scalars {
            key.push('/');
            key.push_str(&x.to_string());
        }
        for flag in [
            u.controller == Controller::Irida,
            u.adhr,
            u.xlh,
            u.clamp_hepcidin_to_reference,
            u.clamp_fpn_to_reference,
        ] {
            key.push(if flag { 'T' } else { 'F' });
        }
        key
    };

    let mut cp = if let Some(prev) = saved {
        if prev.clock_us > DAY * 36500
            || prev.start_mg <= 0.0
            || prev.anchor_us > prev.clock_us
            || (prev.clock_us - prev.anchor_us >= TICK
                && (prev.anchor_us < FIRST_BLOCK
                    || prev.anchor_us % DAY != 0
                    || prev.clock_us - prev.anchor_us >= multirate::MAX_DAYS * DAY))
            || !prev.current.valid(prev.start_mg)
            || !prev.anchor.valid(prev.start_mg)
            || prev.drivers.len() > 4096
        {
            return Err("invalid iron_v2 checkpoint stocks or clock".into());
        }
        prev.clone()
    } else {
        Checkpoint {
            clock_us: 0,
            anchor_us: 0,
            anchor: initial,
            current: initial,
            start_mg: initial.total(),
            drivers: stamp(0, r.ckd),
            held_renal: None,
        }
    };
    let end = cp.clock_us + (ctx.horizon_days * DAY as f64).round() as u64;
    if end > DAY * 36500 {
        return Err("iron_v2 exceeds adult simulation window".into());
    }
    // Only past renal samples can force an iron transfer. Observe rates
    // at the actual endpoint after advancing the conserved stocks.
    let dated = course.is_some() || saved.is_some_and(|p| p.held_renal.is_some());
    let windows = renal::intervals(course, saved, end, r.ckd)?;
    let mut last = None;
    let mut grid = Grid::new();
    grid.daily=daily;
    let driven = |extra: f64, ckd| Reference {
        inflammation: (r.inflammation + extra).min(2.8),
        ckd,
        ..r
    };
    let mut spans = windows.spans.into_iter().peekable();
    while let Some(&(end_of_span, ckd)) = spans.peek() {
        let (until, extra) = immune.map_or((end_of_span, 0.), |c|
            c.iron_cell(cp.clock_us, end_of_span, TICK));
        if until == end_of_span { spans.next(); }
        let local = driven(extra, ckd);
        let kl = competence * (1.0 - ckd);
        // The first span may continue a saved block. All subsequent spans
        // are true changes, with no reuse of an earlier autonomous prefix.
        let changing = last.is_some();
        if changing || cp.drivers != stamp(cp.clock_us, ckd) {
            cp.anchor = cp.current;
            cp.anchor_us = cp.clock_us;
        }
        if daily.is_some() || (dated && ckd > 0. && until - cp.clock_us <= DAY) {
            cp.current = integrate_grid(&local, u, &mut cp, until, therapy, diet, bleed, kl, 0, &grid)?;
            cp.clock_us = until;
        } else {
            cp.drivers = stamp(cp.clock_us, ckd);
            advance_window(&local, u, &mut cp, until, therapy, diet, bleed, kl, &grid)?;
        }
        if immune.is_some_and(|c| c.therapy_at(until)) {
            cp.anchor = cp.current;
            cp.anchor_us = until;
        }
        last = Some(ckd);
    }
    if let Some(ckd) = last {
        cp.drivers = stamp(end, ckd);
    }
    cp.held_renal = windows.held;
    let r = driven(immune.map_or(0., |c| c.at(end).iron()), r.ckd);
    let s = cp.current;
    let f = r.rates(u, s);
    let tsat = 100.0 * s.tf / CAP;
    let (base_hb, base_iron, base_ferritin, base_mcv) = if ctx.is_male {
        (15.0, 21.0, 135.0, 90.0)
    } else {
        (13.5, 18.0, 75.0, 89.0)
    };
    let hb = base_hb * s.rbc / r.rbc;
    let serum = base_iron * s.tf / (CAP * r.tsat);
    let ferritin = base_ferritin * (s.liver + s.res) / (r.liver + RES)
        * (1.0 + 2.35 * r.inflammation + 0.55 * r.ckd + 0.45 * r.haemolysis);
    let retic = if let Some(history) = s.transit {
        // Reference retic percentage is per circulating cell, not per
        // original adult. A proportional cell withdrawal leaves it unchanged.
        let renewal = r.demand * (s.rbc / r.rbc);
        if renewal > 0. && s.marrow > 0. {
            1.2 * ((renewal + history.release()).max(0.) / renewal)
        } else {0.}
    } else {
        1.2 * f.maturation / r.demand * (1.0 + 3.0 * r.haemolysis)
    };
    let mcv = base_mcv - 22.0 * s.microcytosis;
    let resistance = (0.45 * (0.85 * r.inflammation).tanh() + 0.25 * r.ckd).min(0.95);
    let phenotype = if r.haemolysis > 0. && retic > 2. && hb < base_hb {
        "haemolytic_anaemia_reticulocytosis"
    } else if hb >= base_hb - 1.2 {
        "normal_erythropoiesis"
    } else if r.haemolysis > 0.0 {
        "haemolytic_anaemia_reticulocytosis"
    } else if tsat < 20.0 {
        "iron_restricted_anaemia"
    } else {
        "anaemia"
    };
    let mut body = json!({
        "active":true,"subject_sex":if ctx.is_male{"male_ref"}else{"female_ref"},
        "anaemia_phenotype":phenotype,"hb_g_dl":round3(hb),"mcv_fl":round3(mcv),
        "reticulocyte_pct":round3(retic),"serum_iron_umol_l":round3(serum),
        "transferrin_sat_pct":round3(tsat),"ferritin_ng_ml":round3(ferritin),
        "hepcidin_ng_ml":round3(f.hepcidin),"oral_iron_absorption_fraction":round4(f.absorption),
        "epo_resistance_index":round4(resistance),"coupled_gfr_ml_min":round3(ctx.gfr_ml_min),
        "coupled_epo_mu_ml":round3(ctx.epo_mu_ml),"coupled_chemo_myelosuppression":round4(r.chemo),
        "iron_v2":{
            "clock_us":end,"initial_mg":cp.start_mg,"final_mg":s.total(),
            "residual_mg":s.residual(cp.start_mg),"tf_capacity_mg":CAP,"tf_mg":s.tf,
            "ntbi_mg":s.ntbi,"hepatic_mg":s.liver,"res_mg":s.res+s.dietary_res_delta,"rbc_mg":s.rbc,"marrow_mg":s.marrow,
            "absorbed_mg":s.absorbed,"iv_mg":s.iv,"obligatory_loss_mg":s.obligatory,"bleed_mg":s.bleed,
            "fpn_access":f.fpn,"hepatic_signal_loss_01":r.loss,"haemolysis_severity":r.haemolysis,
            "menstruating":menstruating,"marrow_delivery_mg_day":f.delivery,"res_release_mg_day":f.release,
            "recycling_mg_day":f.recycle,"basal_absorption_mg_day":diet*f.absorption,
        },
        "scope":"Illustrative adult fluxes and sensitivity strata only. No penetrance, dosing or clinical prediction."
    });
    if immune.is_some() {
        // A concurrent isolated sepsis or oncology assay can own the outer
        // iron panel. Keep the observations from the dated stocks visible
        // without adding either assay's drive to the other.
        body["iron_v2"]["immune_course"] = json!({
            "hepcidin_ng_ml":f.hepcidin, "transferrin_sat_pct":tsat,
            "serum_iron_umol_l":serum, "hb_g_dl":hb,
        });
    }
    if let Some(history) = s.transit {
        if history.renal_hazard > 0. {
            body["iron_v2"]["recycling_mg_day"] =
                json!(s.rbc / 120. * (1. + 0.80 * r.haemolysis + history.renal_hazard));
        }
        body["iron_v2"]["marrow_delivery_mg_day"] = json!(history.delivery_mg_day);
        body["iron_v2"]["maturing_surplus_mg_day"] = json!(history.release());
    }
    if s.packed_mg > 0. {
        body["iron_v2"]["packed_cell_input_mg"] = json!(s.packed_mg);
    }
    super::annotate_survival(i, &mut body);
    if daily.is_some() {
        body["iron_v2"]["daily_absorption"]=json!(s.daily);
    }
    let iron = IronHemeOutput {
        active: true,
        serum_iron_umol_l: serum,
        transferrin_sat_pct: tsat,
        ferritin_ng_ml: ferritin,
        hepcidin_ng_ml: f.hepcidin,
        oral_iron_absorption_fraction: f.absorption,
        reticulocyte_pct: retic,
        hb_g_dl: hb,
        mcv_fl: mcv,
        epo_resistance_index: resistance,
        anaemia_phenotype: phenotype,
        json: body,
    };
    let bone = s.fgf.minerals(b, bc, &iron);
    Ok(Outcome {
        iron,
        bone,
        checkpoint: cp,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn renal_reserve_and_red_cell_survival() {
        let mut last = f64::INFINITY;
        let mut previous = f64::INFINITY;
        for gfr in [90., 60., 45., 30., 15., 10.] {
            let reserve = RenalReserve::new(gfr);
            let target = reserve.epo_target(0.2);
            let lifespan = 120. / (1. + reserve.excess_hazard());
            assert_eq!(reserve.epo_target(0.), 1.);
            assert!(target > 1. && target < last);
            assert!(lifespan < previous && (60.0..=120.).contains(&lifespan));
            last = target;
            previous = lifespan;
        }
        assert_eq!(previous, 60.);
        for deficit in [-0.1, 0., 0.2, 0.9] {
            assert_eq!(RenalReserve::new(65.).epo_target(deficit),
                (5.701637380261343 * deficit).exp().min(10.));
        }
    }

    #[test]
    fn split_ticks_conserve_iron_even_at_the_empty_and_full_boundaries() {
        let u = Input::default();
        let i = IronHemeInput::default();
        for male in [false, true] {
            let r = Reference::new(
                &u,
                &i,
                IronHemeContext {
                    is_male: male,
                    horizon_days: 1.0,
                    gfr_ml_min: 105.0,
                    epo_mu_ml: 12.0,
                    sepsis_severity: 0.0,
                    cancer_burden: 0.0,
                    il6_gene_l2: 0.0,
                    chemo_myelosuppression: 0.0,
                    trauma_blood_loss_ml: 0.0,
                    trauma_fracture_hematoma_ml: 0.0,
                },
                !male,
            );
            for k in [0.0, 1e-9, 1.0] {
                let mut s = r.initial(&u);
                s.tf = k * CAP;
                s.res *= k;
                s.rbc *= k;
                s.liver *= k;
                let start = s.total();
                for iv in [0., 500., 0.] {
                    for _ in 0..64 {
                        s.advance(&r, r.rates(&u, s), 1. / 32., 0., iv, 67.5);
                        assert!(s.valid(start));
                    }
                }
            }
        }
    }

    #[test]
    fn donor_limited_transferrin_pays_only_the_three_accepted_legs() {
        for tf in [0., 1e-18, 0.031, 0.1, 1., CAP] {
            for dt in [1. / 288., 1. / 32., 0.4] {
                let (a, b, c, debit) = transferrin_debit(tf, dt, 19.75, 1.5, 1.);
                assert_eq!(a + b + c, debit);
                assert!(debit <= tf && c >= 0.);
                let span = dt.min(tf / 22.25);
                for (v, rate) in [(a, 19.75), (b, 1.5), (c, 1.)] {
                    assert!((v - rate * span).abs() <= 4. * f64::EPSILON * rate * span);
                }
            }
        }
    }

    #[test]
    fn five_minute_boundary_sums_retain_sub_ulp_increments() {
        for rate in [1., 0.4, 1.4] {
            let (mut plain, mut sum, mut low) = (0., 0., 0.);
            for _ in 0..1825*288 {
                plain += rate / 288.;
                credit(&mut sum, rate / 288., &mut low);
            }
            println!("SUM_R2 {rate} naive={} compensated={}", plain - rate*1825., sum - rate*1825.);
            assert!((sum - rate * 1825.).abs() < 1e-12);
        }
    }

    #[test]
    fn transferrin_saturation_and_overflow_are_physical() {
        for (available, bound, overflow) in [(93., 93., 0.), (97., 97., 0.), (102., 100., 2.)] {
            assert_eq!(bind_transferrin(available, 100.), (bound, overflow));
        }
    }
}

/// Fast cohort uses current host drive, not an invented history of CKD.
pub(crate) fn instantaneous(i: &IronHemeInput, ctx: IronHemeContext) -> (f64, f64) {
    let u = Input::basal();
    let r = Reference::new(&u, i, ctx, !ctx.is_male);
    let mut s = r.initial(&u);
    let f = r.rates(&u, s);
    s.fgf.advance(ctx.horizon_days, f.deficiency, false, false, 1.-r.ckd);
    (f.hepcidin, s.fgf.intact_pool())
}
