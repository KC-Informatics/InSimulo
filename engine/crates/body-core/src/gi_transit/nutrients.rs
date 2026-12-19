//! Shared minute meal grid with a short esophageal prefix. Each bolus has a labelled stomach and
//! carbohydrate tracer. There is one CCK, bile, lymph and colonic history.
//! The immutable primitive can be queried by retries without a second debit.
use super::{GastricDrive, GiTransitInput, MealTrace, MotorHistory};
use crate::{
    biliary_and_hepatic_detox::MealBile,
    living_body::microbiome_exchange::DailyColon,
    living_body::{
        daily::nutrition::{Meal, MealForm},
        LivingBodyRequest,
    },
    lymphatics::DietaryTransit,
};
use serde_json::{json, Value};
use std::cell::{Ref, RefCell};

const MIN: u64 = 60_000_000;
const GRID: u64 = MIN;
const LEGACY: u64 = MIN / 8;
pub(crate) const HEX: f64 = 1. / 0.16214;
const N: f64 = 11.423;

fn moved(stock: f64, k: f64, dt: f64) -> f64 {
    stock * -(-k * dt).exp_m1()
}
fn brake(cck: f64, protein_rate: f64, pyy: f64) -> f64 {
    (1. / (1. + 0.55 * (cck - 1.5) / 11.5 + 0.25 * protein_rate / 0.45 + 0.18 * pyy))
        .clamp(0.30, 1.)
}

macro_rules! receipt {
    ($($f:ident),+) => {
        #[derive(Default,Copy,Clone,Debug,serde::Serialize)]
        pub(crate) struct NutrientReceipt {$(pub $f:f64,)+}
        impl NutrientReceipt {
            fn visit(&mut self, wire: &mut StateWire<'_>) { $(wire.word(&mut self.$f);)+ }
            fn add(&mut self,d:Self,err:&mut Self) {$(
                let v=d.$f-err.$f;
                let next=self.$f+v;
                err.$f=(next-self.$f)-v;
                self.$f=next;
            )+}
            fn between(self,prev:Self)->Self {Self{$($f:self.$f-prev.$f,)+}}
            fn interpolate(self,next:Self,f:f64)->Self {Self{$($f:self.$f+f*(next.$f-self.$f),)+}}
        }
    };
}
receipt!(
    water_ml,
    sodium_mmol,
    potassium_mmol,
    chloride_mmol,
    calcium_mmol,
    phosphate_mmol,
    magnesium_mmol,
    duodenal_fe_mg,
    duodenal_fat_g,
    emulsified_g,
    duct_g,
    protein_g,
    portal_aa_n_mmol,
    splanchnic_urea_n_mmol,
    scfa_mmol,
    colonic_hexose_mmol
);

// Only the constant-rate legs share fractions. A clipped motor or
// observation interval gets its own exact dt, including sub-second cuts.
#[derive(Clone, Copy)]
struct TransitStep {
    dt: f64,
    oes: f64,
    bowel: [f64; 3],
}
impl TransitStep {
    fn new(dt: f64) -> Self {
        Self {
            dt,
            oes: moved(1., 6.5, dt),
            bowel: [18., 96., 108.].map(|tau| moved(1., 1. / tau, dt)),
        }
    }
}

struct Parcel {
    onset: u64,
    meal: Meal,
    trace: MealTrace,
    motor: MotorHistory,
    carry: [f64; 6],
    kcal: f64,
    solid_fraction: f64,
    ground: f64,
    oes: f64,
    solid: f64,
    liquid: f64,
    bowel: [f64; 3],
}
impl Parcel {
    fn new(
        onset: u64,
        m: Meal,
        male: bool,
        rx: Option<&crate::living_body::LivingDrugInput>,
        end: u64,
    ) -> Result<Self, String> {
        let motor = MotorHistory::default()
            .resume(onset, 0, rx)?
            .through(end - onset);
        let q = GiTransitInput {
            active: true,
            meal_kcal: m.kcal(),
            digestible_carb_g: Some(m.carb_g as f64),
            meal_fiber_g: m.fibre_g,
            meal_water_ml: m.water_ml,
            ..Default::default()
        };
        let mut trace = MealTrace::daily(&q, male, &motor)?;
        // Include the initial point and a possible motor split. Avoid
        // repeatedly copying growing portal traces on long courses.
        trace.reserve((end - onset).min(4320 * MIN).div_ceil(GRID) as usize + 2);
        trace.daily_step(0., 0.);
        Ok(Self {
            onset,
            meal: m,
            motor,
            trace,
            carry: [0.; 6],
            kcal: q.meal_kcal,
            // Intrinsic fibre has bulk even without digestible calories.
            solid_fraction: match m.meal_form {
                Some(MealForm::Solid) => 1.,
                Some(MealForm::LiquidEmulsion) => 0.,
                None => {
                    super::default_solid_fraction()
                        * if m.fibre_g > 0. {
                            1.
                        } else {
                            (q.meal_kcal / 50.).min(1.)
                        }
                }
            },
            ground: 0.,
            oes: 1.,
            solid: 0.,
            liquid: 0.,
            bowel: [0.; 3],
        })
    }
    fn solutes(m: Meal, sol: f64, step: &mut NutrientReceipt) {
        step.water_ml += sol * m.water_ml;
        step.sodium_mmol += sol * m.sodium_mmol as f64 * 0.98;
        step.potassium_mmol += sol * m.potassium_mmol as f64 * 0.90;
        step.chloride_mmol += sol * m.chloride() * 0.98;
        step.calcium_mmol += sol * m.calcium_mmol;
        step.phosphate_mmol += sol * m.phosphate_mmol;
        step.magnesium_mmol += sol * m.magnesium_mmol;
        step.duodenal_fe_mg += sol * m.iron_mg;
    }
    fn gastric_out(&self, t: u64, dt: f64, sex: f64, feedback: f64) -> (f64, f64) {
        let age = (t - self.onset) as f64 / MIN as f64;
        let drive = GastricDrive::Meal {
            history: &self.motor,
            origin_us: self.onset,
        };
        let motility = (1. / (1. + 1.45 * drive.at(age, age))).clamp(0.18, 1.);
        let rate = super::daily_liquid(self.kcal, self.liquid - self.ground, age, sex * motility);
        let s = moved(self.solid, 0.0105 * sex * motility * feedback, dt);
        let out = moved(self.liquid, rate * feedback, dt);
        (s, out)
    }

    fn advance(
        &mut self,
        t: u64,
        to: u64,
        sex: f64,
        feedback: f64,
        cell: TransitStep,
        step: &mut NutrientReceipt,
    ) -> f64 {
        let m = self.meal;
        let solid = self.solid_fraction;
        let o = self.oes * cell.oes;
        let (s, out) = self.gastric_out(t, cell.dt, sex, feedback);
        self.ground += s - if self.liquid > 0. {
            self.ground * out / self.liquid
        } else {
            0.
        };
        use crate::conservation_bus::credited;
        (self.oes, self.carry[0]) = credited(self.oes, -o, self.carry[0]);
        (self.solid, self.carry[1]) = credited(self.solid, solid * o - s, self.carry[1]);
        (self.liquid, self.carry[2]) =
            credited(self.liquid, (1. - solid) * o + s - out, self.carry[2]);
        self.trace.daily_step(
            (to - self.onset) as f64 / MIN as f64,
            out * m.carb_g as f64 * 1000.,
        );
        // Soluble and proximal tracers start empty, receive the same
        // outflow, and obey the same 18-minute law with identical carries.
        // Read the pre-update donor once. Only stool fractions differ.
        let sol = self.bowel[0] * cell.bowel[0];
        let mut distal = out;
        for (j, donor) in self.bowel.iter_mut().enumerate() {
            let next = *donor * cell.bowel[j];
            (*donor, self.carry[j + 3]) = credited(*donor, distal - next, self.carry[j + 3]);
            distal = next;
        }
        step.colonic_hexose_mmol += distal * m.fibre_g * HEX;
        Self::solutes(m, sol, step);
        step.duodenal_fat_g += out * m.fat_g as f64;
        out * m.protein_g as f64
    }
}

// The host may rewind a fractional circulation cell (up to 15 minutes)
// or a dietary-iron tick (45 minutes). Keep the complete left donor at
// the last iron boundary covering both, never a clipped end preview.
const IRON: u64 = 45 * MIN;
const LIFE: u64 = 4320 * MIN;
fn anchor(origin: u64, clock: u64) -> u64 {
    origin + (clock - origin).saturating_sub(15 * MIN) / IRON * IRON
}

/// Only integration coordinates are saved. Meal identities, motor histories,
/// sex and biliary drives belong to the dated daily protocol. A compact
/// hexadecimal stream preserves every carry across JS double conversion.
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct NutrientCheckpoint {
    clock_us: u64,
    pub(crate) anchor_us: u64,
    drink: [String; 2],
    state: String,
    digest: String,
}

impl NutrientCheckpoint {
    pub(crate) fn drink(&self) -> Result<[f64; 2], String> {
        let mut water = [0.; 2];
        for (v, bits) in water.iter_mut().zip(&self.drink) {
            *v = u64::from_str_radix(bits, 16)
                .ok()
                .map(f64::from_bits)
                .filter(|n| n.is_finite() && *n >= 0.)
                .ok_or("invalid saved drink donor")?;
        }
        Ok(water)
    }
    pub(crate) fn seal(&mut self, key: &str, guild: f64, water: [f64; 2]) {
        self.drink = water.map(|v| format!("{:x}", v.to_bits()));
        self.digest = self.signature(key, guild);
    }

    fn signature(&self, key: &str, guild: f64) -> String {
        crate::sha256::sha256_hex(
            format!(
                "nutrients-v1:{key}:{:x}:{}:{}:{}:{}:{}",
                guild.to_bits(),
                self.clock_us,
                self.anchor_us,
                self.drink[0],
                self.drink[1],
                self.state
            )
            .as_bytes(),
        )
    }
}

/// Keep transient rounding errors with their corresponding conserved donors.
/// The public owner outputs deliberately omit these carries.
#[derive(Default)]
struct Balance {
    lymph: [f64; 2],
    colon: [f64; 3],
}

impl Balance {
    fn duct(&mut self, state: &mut DietaryTransit, incoming: f64, dt: f64, block: f64) -> f64 {
        use crate::conservation_bus::credited;
        // Evaluate the owner's two independent opening-donor exits before
        // crediting either. The first exit is the increment of an empty duct.
        let mut a = DietaryTransit::default();
        a.enterocyte_g = state.enterocyte_g;
        a.advance(0., dt, block);
        let packaged = a.thoracic_duct_g;
        let mut b = DietaryTransit::default();
        b.thoracic_duct_g = state.thoracic_duct_g;
        let released = b.advance(0., dt, block);
        (state.enterocyte_g, self.lymph[0]) =
            credited(state.enterocyte_g, incoming - packaged, self.lymph[0]);
        (state.thoracic_duct_g, self.lymph[1]) =
            credited(state.thoracic_duct_g, packaged - released, self.lymph[1]);
        released
    }

    fn ferment(
        &mut self,
        state: &mut DailyColon,
        incoming: f64,
        guild: f64,
        dt: f64,
        time: f64,
    ) -> f64 {
        use crate::conservation_bus::credited;
        // The existing colon owner alone sets kinetics and partition. Zero
        // product counters expose this cell's two exits at full precision.
        let mut cell = DailyColon::default();
        cell.residue_mmol = state.residue_mmol;
        cell.peak_mmol_h = state.peak_mmol_h;
        cell.peak_min = state.peak_min;
        let delivered = cell.step(0., guild, dt, time);
        let leaving = cell.fermented_mmol + cell.fecal_hexose_mmol;
        (cell.residue_mmol, self.colon[0]) =
            credited(state.residue_mmol, incoming - leaving, self.colon[0]);
        (cell.fermented_mmol, self.colon[1]) =
            credited(state.fermented_mmol, cell.fermented_mmol, self.colon[1]);
        (cell.fecal_hexose_mmol, self.colon[2]) = credited(
            state.fecal_hexose_mmol,
            cell.fecal_hexose_mmol,
            self.colon[2],
        );
        *state = cell;
        delivered
    }
}

#[derive(Default, Clone, Copy)]
pub(crate) struct Past {
    pub food: super::MealReceipt,
    pub lumen: f64,
    pub energy: f64,
    gastric_fat: f64,
    gastric_protein: f64,
    upper_fibre: f64,
}

impl Past {
    // A tracer's original 72-hour end freezes untransferred material.
    // Fold those exact terminal amounts into the prefix, including any
    // nonzero remainder under severe motor inhibition. Never discard mass.
    fn finish(&mut self, p: &Parcel) {
        let r = p.trace.receipt(0, LIFE);
        self.food.portal_mg += r.portal_mg;
        self.food.systemic_mg += r.systemic_mg;
        self.food.first_pass_storage_mg += r.first_pass_storage_mg;
        self.food.first_pass_disposal_mg += r.first_pass_disposal_mg;
        self.energy += 4. * (r.portal_mg / 1000.);
        self.lumen += p.trace.final_lumen_mg();
        let upper = p.oes + p.solid + p.liquid;
        self.gastric_protein += upper * p.meal.protein_g as f64;
        self.gastric_fat += upper * p.meal.fat_g as f64;
        self.upper_fibre += (upper + p.bowel.iter().sum::<f64>()) * p.meal.fibre_g * HEX;
    }
}

impl Parcel {
    // MealTrace owns the first-pass fractions and its samples are private.
    // Restore one opening sample through Exchange::record, using a 1 mg
    // coordinate unit. This local carrier never enters the body ledger.
    fn seed_trace(&mut self, age: u64, lumen: f64, portal: f64, male: bool) -> Result<(), String> {
        let q = GiTransitInput {
            digestible_carb_g: Some(0.001),
            ..Default::default()
        };
        let mut sample = super::Exchange::new(&q, male, 0.);
        sample.time = age as f64 / MIN as f64;
        sample.absorb(0., portal, 0.);
        if sample.absorb(sample.time, 0., 1.) != portal || lumen < 0. || portal < 0. {
            return Err("invalid saved daily carbohydrate stocks".into());
        }
        // Empty the carrier before loading the remaining lumen so that
        // adding a small donor never cancels against the old portal total.
        sample.absorb(0., lumen, 0.);
        self.trace.record(&sample);
        Ok(())
    }

    fn empty(&self) -> bool {
        self.oes == 0.
            && self.liquid == 0.
            && self.solid == 0.
            && self.bowel == [0.; 3]
            && self.carry == [0.; 6]
            && self.trace.final_lumen_mg() == 0.
    }
}

// Payload fields follow a single visitor for both directions. The seal
// includes the clock, protocol and guild and is checked before decoding.
struct StateWire<'a> {
    input: Option<std::str::SplitTerminator<'a, char>>,
    output: String,
    invalid: bool,
}
impl<'a> StateWire<'a> {
    fn new(src: Option<&'a str>) -> Self {
        Self {
            input: src.map(|s| s.split_terminator(',')),
            output: String::new(),
            invalid: false,
        }
    }
    fn word(&mut self, v: &mut f64) {
        if let Some(input) = &mut self.input {
            match input
                .next()
                .and_then(|s| u64::from_str_radix(s, 16).ok())
                .map(f64::from_bits)
            {
                Some(x) if x.is_finite() => *v = x,
                _ => self.invalid = true,
            }
        } else {
            use std::fmt::Write;
            write!(self.output, "{:x},", v.to_bits()).unwrap();
        }
    }
}
struct Accumulator {
    total: NutrientReceipt,
    carry: NutrientReceipt,
    protein_carry: f64,
    last_prot: f64,
    fed_ref: MealBile,
    balance: Balance,
}
impl Ledger {
    fn checkpoint_state(
        &mut self,
        a: &mut Accumulator,
        parcels: &mut [Parcel],
        at: u64,
        patent: bool,
        male: bool,
        src: Option<&str>,
    ) -> Result<String, String> {
        let mut w = StateWire::new(src);
        let mut past = self.past;
        let done = parcels.partition_point(|p| p.onset + LIFE <= at);
        for p in &parcels[..done] {
            past.finish(p);
        }
        let c = &mut self.colon;
        let l = &mut self.lymph;
        let food = &mut past.food;
        for x in [
            &mut past.gastric_fat,
            &mut past.gastric_protein,
            &mut past.upper_fibre,
            &mut past.energy,
            &mut past.lumen,
            &mut food.portal_mg,
            &mut food.systemic_mg,
            &mut food.first_pass_storage_mg,
            &mut food.first_pass_disposal_mg,
            &mut self.stool_n.0,
            &mut self.stool_n.1,
            &mut a.protein_carry,
            &mut a.last_prot,
            &mut self.min_brake,
            &mut self.protein_lumen_g,
            &mut self.max_fat_g_min,
            &mut self.max_protein_g_min,
            &mut self.first_3h_scfa,
            &mut self.peak_aa_n_mmol_min,
            &mut l.enterocyte_g,
            &mut l.thoracic_duct_g,
            &mut c.residue_mmol,
            &mut c.fermented_mmol,
            &mut c.fecal_hexose_mmol,
            &mut c.scfa_rate_mmol_h,
            &mut c.peak_mmol_h,
            &mut c.peak_min,
            &mut c.pyy_col,
        ] {
            w.word(x);
        }
        for x in a.balance.lymph.iter_mut().chain(&mut a.balance.colon) {
            w.word(x);
        }
        a.total.visit(&mut w);
        a.carry.visit(&mut w);
        self.bile.visit_state(|v| w.word(v));
        if !patent {
            a.fed_ref.visit_state(|v| w.word(v));
        }
        for p in &mut parcels[done..] {
            if p.onset >= at {
                break;
            }
            for x in [&mut p.ground, &mut p.oes, &mut p.solid, &mut p.liquid] {
                w.word(x);
            }
            for x in p.bowel.iter_mut().chain(&mut p.carry) {
                w.word(x);
            }
            let age = at - p.onset;
            let mut lumen = p.trace.final_lumen_mg();
            let mut portal = p.trace.receipt(0, age).portal_mg;
            w.word(&mut lumen);
            w.word(&mut portal);
            if src.is_some() {
                p.seed_trace(age, lumen, portal, male)?;
            }
        }
        if w.invalid || w.input.is_some_and(|mut r| r.next().is_some()) {
            return Err("invalid nutrient donor vector".into());
        }
        if src.is_some() {
            self.past = past;
        }
        Ok(w.output)
    }
}

pub(crate) struct Ledger {
    pub(crate) past: Past,
    parcels: Vec<Parcel>,
    pub(crate) saved: Option<NutrientCheckpoint>,
    origin: u64,
    points: Vec<(u64, NutrientReceipt)>,
    pub bile: MealBile,
    pub colon: DailyColon,
    pub lymph: DietaryTransit,
    pub lipid: Option<crate::lipoprotein_tg::Input>,
    pub min_brake: f64,
    pub protein_lumen_g: f64,
    stool_n: (f64, f64),
    nitrogen_balance: Option<f64>,
    pub max_fat_g_min: f64,
    pub max_protein_g_min: f64,
    pub first_3h_scfa: f64,
    pub peak_aa_n_mmol_min: f64,
    pub gastric_fat_g: f64,
    pub gastric_protein_g: f64,
    pub upper_fibre_mmol: f64,
}
// The ordered lunch/dinner descriptors are also needed by the public
// meal_events report. Only the current donor window owns actual tracers.
pub(crate) struct DailyLedger {
    pub(crate) events: Vec<(u64, Meal)>,
    stream: Option<(Inputs, RefCell<Cursor>)>,
}

struct Inputs {
    origin: u64,
    start: u64,
    end: u64,
    male: bool,
    bile: crate::biliary_and_hepatic_detox::BiliaryHepaticInput,
    lymph_block: f64,
    lipid: Option<crate::lipoprotein_tg::Input>,
    rx: Option<crate::living_body::LivingDrugInput>,
    guild: f64,
    rolling: bool,
    emit: bool,
    first_mixed: Option<u64>,
    saved: Option<NutrientCheckpoint>,
}

struct Cursor {
    ledger: Ledger,
    acc: Accumulator,
    t: u64,
    patent: bool,
    next: usize,
}

impl DailyLedger {
    pub(crate) fn plain(events: Vec<(u64, Meal)>) -> Self {
        Self { events, stream: None }
    }

    pub(crate) fn mixed(
        events: Vec<(u64, Meal)>,
        origin: u64,
        start: u64,
        end: u64,
        male: bool,
        req: &LivingBodyRequest,
        rx: Option<&crate::living_body::LivingDrugInput>,
        guild: f64,
        rolling: bool,
        saved: Option<&NutrientCheckpoint>,
        prior_key: &str,
    ) -> Result<Self, String> {
        if let Some(cp) = saved {
            if cp.clock_us != start || cp.anchor_us != anchor(origin, start)
                || cp.digest != cp.signature(prior_key, guild)
            {
                return Err("nutrient checkpoint is inconsistent with daily donors, clock or drives".into());
            }
        }
        let inputs = Inputs {
            origin, start, end, male, guild, rolling,
            saved: saved.cloned(),
            bile: req.biliary_and_hepatic_detox.clone(),
            lymph_block: req.lymphatics.splanchnic_obstruction,
            lipid: req.lipid_v2.clone(),
            rx: rx.cloned(),
            emit: rolling && (req.emit_checkpoint || req.checkpoint.is_some()),
            first_mixed: events.iter().find(|(_, m)| {
                m.fat_g > 0 || m.protein_g > 0 || m.fibre_g > 0. || m.meal_form.is_some()
            }).map(|v| v.0),
        };
        let cursor = Cursor::open(&inputs, &events)?;
        Ok(Self { events, stream: Some((inputs, RefCell::new(cursor))) })
    }

    pub(crate) fn lipid(&self) -> Option<&crate::lipoprotein_tg::Input> {
        self.stream.as_ref()?.0.lipid.as_ref()
    }

    // The separate iron sweep can return to the original anchor. Rebuild
    // only the private transit cursor, never re-post a bus transfer.
    pub(crate) fn interval(&self, from: u64, to: u64) -> Option<Ref<'_, Ledger>> {
        let (inputs, state) = self.stream.as_ref()?;
        let mut c = state.borrow_mut();
        if from < c.ledger.points[0].0 && !(from == inputs.origin && to == inputs.end) {
            *c = Cursor::open(inputs, &self.events).expect("validated nutrient opening");
        }
        c.advance(inputs, &self.events, to);
        drop(c);
        Some(Ref::map(state.borrow(), |c| &c.ledger))
    }

    // Read-only host summaries always see the terminal colon and bile.
    pub(crate) fn as_ref(&self) -> Option<Ref<'_, Ledger>> {
        let (inputs, _) = self.stream.as_ref()?;
        self.interval(inputs.origin, inputs.end)
    }
}

impl Cursor {
    fn open(inputs: &Inputs, events: &[(u64, Meal)]) -> Result<Self, String> {
        let Inputs { origin, male, end, .. } = *inputs;
        let b = &inputs.bile;
        // The same dated nutrient history in a patent, unbound tract
        // normalizes the fed bile-acid pool. This reference never supplies
        // material, and cannot cancel impaired emptying or failed recycling.
        let normal = Default::default();
        let fed_ref = MealBile::new(male, &normal);
        // If all inputs to MealBile::new/advance are identical, the measured
        // and patent reference follow the same trajectory, including carries.
        let patent = b.post_cholecystectomy == normal.post_cholecystectomy
            && b.cystic_obstruction == normal.cystic_obstruction
            && b.common_duct_obstruction == normal.common_duct_obstruction
            && b.obstruction_release_min == normal.obstruction_release_min
            && b.water_neural_drive == normal.water_neural_drive
            && b.sequestrant_binding_fraction == normal.sequestrant_binding_fraction
            && b.bile_external_loss_scale == normal.bile_external_loss_scale
            && b.bile_synthesis_scale == normal.bile_synthesis_scale;
        let mut ledger = Ledger {
            origin,
            past: Past::default(),
            parcels: Vec::new(),
            saved: None,
            points: Vec::new(),
            bile: MealBile::new(male, b),
            colon: Default::default(),
            lymph: Default::default(),
            lipid: inputs.lipid.clone(),
            min_brake: 1.,
            protein_lumen_g: 0.,
            stool_n: (0., 0.),
            nitrogen_balance: None,
            max_fat_g_min: 0.,
            max_protein_g_min: 0.,
            first_3h_scfa: 0.,
            peak_aa_n_mmol_min: 0.,
            gastric_fat_g: 0.,
            gastric_protein_g: 0.,
            upper_fibre_mmol: 0.,
        };
        let t = inputs.saved.as_ref().map_or(origin, |cp| cp.anchor_us);
        let mut next = events.partition_point(|v| v.0 + LIFE <= t);
        let mut parcels = Vec::new();
        while next < events.len() && events[next].0 <= t {
            let (at, m) = events[next];
            parcels.push(Parcel::new(at, m, male, inputs.rx.as_ref(), end)?);
            next += 1;
        }
        let mut acc = Accumulator {
            total: Default::default(),
            carry: Default::default(),
            protein_carry: 0.,
            last_prot: 0.,
            fed_ref,
            balance: Default::default(),
        };
        if let Some(cp) = &inputs.saved {
            ledger.checkpoint_state(&mut acc, &mut parcels, t, patent, male, Some(&cp.state))?;
        }
        ledger.points.push((t, acc.total));
        ledger.parcels = parcels;
        Ok(Self { ledger, acc, t, patent, next })
    }

    fn advance(&mut self, inputs: &Inputs, events: &[(u64, Meal)], through: u64) {
        if events.is_empty() || through <= self.t && (self.t != inputs.end || self.t != inputs.origin) {
            return;
        }
        let Inputs { origin, start, end, male, guild, rolling, emit, first_mixed, lymph_block, .. } = *inputs;
        let patent = self.patent;
        let ledger = &mut self.ledger;
        let acc = &mut self.acc;
        let b = &inputs.bile;
        let normal = Default::default();
        let seal_at = anchor(origin, end);
        let motor_edge = inputs.rx.as_ref().map(|d| crate::life_clock::ticks(d.start_day));
        let sex = if male { 1. } else { 0.91 };
        let regular = TransitStep::new(1.);
        let mut t = self.t;
        // Advance only as far as the bracket for this observation. The
        // next iron observation may replay its entire unfinished 45 min
        // cell, even when the bus has already observed a partial preview.
        let target = (origin + (through - origin).div_ceil(MIN) * MIN).min(end);
        let mut parcels = std::mem::take(&mut ledger.parcels);
        while t < target {
            if ledger.points.len() > 3 * (IRON / MIN) as usize + 4 {
                let cut = ledger.points.partition_point(|p| p.0 + 2 * IRON < t);
                ledger.points.drain(..cut.saturating_sub(1));
            }
            // Retire in ingestion order. Keep the whole overlapping tracer
            // until the last retry that can query it has expired.
            let done = parcels.partition_point(|p| p.onset + LIFE <= ledger.points[0].0);
            for p in parcels.drain(..done) {
                ledger.past.finish(&p);
            }
            if t == seal_at && emit {
                let state = ledger.checkpoint_state(acc, &mut parcels, t, patent, male, None)
                    .expect("encoding existing donors is infallible");
                ledger.saved = Some(NutrientCheckpoint {
                    clock_us: end, anchor_us: t, drink: Default::default(), state, digest: String::new(),
                });
            }
            while self.next < events.len() && events[self.next].0 <= t {
                let (at, m) = events[self.next];
                parcels.push(Parcel::new(at, m, male, inputs.rx.as_ref(), end)
                    .expect("active daily tracer with fresh motor history"));
                self.next += 1;
            }
            let active = parcels.len();
            let mut first = 0;
            while first < active && (parcels[first].onset + LIFE <= t
                || (parcels[first].onset + 1440 * MIN <= t && parcels[first].empty()))
            {
                first += 1;
            }
            let step = if !rolling || (active > 0 && first_mixed.is_none_or(|x| t < x)) {
                LEGACY
            } else if active > 0 && t - parcels[active - 1].onset < 2 * MIN {
                MIN / 4
            } else {
                GRID
            };
            let grid = origin + ((t - origin) / step + 1) * step;
            let to = grid
                .min(end)
                .min(motor_edge.filter(|x| *x > t).unwrap_or(end));
            let dt = (to - t) as f64 / MIN as f64;
            let minute = (t - origin) as f64 / MIN as f64;
            // Before the first parcel, every donor (including colon and
            // lymph) and its carry is exactly empty. Bile still circulates.
            // Respect the selected grid and receipt boundaries.
            // No epsilon cutoff is safe after feeding, even overnight.
            if t < events[0].0 {
                if !patent {
                    acc.fed_ref.advance(&normal, minute, dt, 0., 0., 0.);
                }
                ledger.bile.advance(b, minute, dt, 0., 0., 0.);
                if to >= events[0].0 || to == end {
                    if patent {
                        acc.fed_ref = ledger.bile;
                    }
                    ledger
                        .bile
                        .emulsification(&acc.fed_ref, b.sequestrant_binding_fraction);
                }
                if t < start && start < to {
                    ledger.points.push((start, acc.total));
                }
                t = to;
                if (t - origin) % MIN == 0 || t == start || t == end || Some(t) == motor_edge {
                    ledger.points.push((t, acc.total));
                }
                continue;
            }
            let feedback = brake(ledger.bile.cck_pmol_l, acc.last_prot, ledger.colon.pyy_col);
            ledger.min_brake = ledger.min_brake.min(feedback);
            let mut dr = NutrientReceipt::default();
            let mut prot = 0.;
            let mut dispersed_fat = 0.;

            // Recreate the exact saved partial cell from its left donors.
            // Do not split the forward grid or interpolate an old preview
            // using later meals. Only outward receipts enter the bus.
            if t < start && start < to {
                let w = (start - t) as f64 / MIN as f64;
                let mut q = NutrientReceipt::default();
                let mut protein = 0.;
                let mut dispersed = 0.;
                for p in &parcels[first..] {
                    if p.onset > t {
                        break;
                    }
                    Parcel::solutes(p.meal, moved(p.bowel[0], 1. / 18., w), &mut q);
                    let (_, out) = p.gastric_out(t, w, sex, feedback);
                    let before = q.duodenal_fat_g;
                    q.duodenal_fat_g += out * p.meal.fat_g as f64;
                    protein += out * p.meal.protein_g as f64;
                    if p.meal.meal_form == Some(MealForm::LiquidEmulsion) {
                        dispersed += q.duodenal_fat_g - before;
                    }
                }
                // Medium-chain TG enters calorimetry on emulsification.
                // Recreate the clipped bile response on copies only.
                let mut bile = ledger.bile;
                let mut reference = acc.fed_ref;
                let fat = q.duodenal_fat_g / w;
                bile.advance(b, minute, w, fat, protein / w, dispersed / w);
                if patent {
                    reference = bile;
                } else {
                    reference.advance(&normal, minute, w, fat, protein / w, dispersed / w);
                }
                q.emulsified_g = q.duodenal_fat_g
                    * bile.emulsification(&reference, b.sequestrant_binding_fraction);
                let mut duct = ledger.lymph;
                let mut colon = ledger.colon;
                q.duct_g = duct.advance(0., w, lymph_block);
                q.scfa_mmol = colon.step(0., guild, w, minute + w);
                q.protein_g = moved(ledger.protein_lumen_g, 0.020, w);
                let aa = q.protein_g * N * 0.95;
                q.portal_aa_n_mmol = 0.75 * aa;
                q.splanchnic_urea_n_mmol = 0.25 * aa;
                let mut sample = acc.total;
                let mut error = acc.carry;
                sample.add(q, &mut error);
                ledger.points.push((start, sample));
            }
            let cell = if to - t == GRID {
                regular
            } else {
                TransitStep::new(dt)
            };
            for p in &mut parcels[first..] {
                if p.onset > t {
                    break;
                }
                let before = dr.duodenal_fat_g;
                prot += p.advance(t, to, sex, feedback, cell, &mut dr);
                if p.meal.meal_form == Some(MealForm::LiquidEmulsion) {
                    dispersed_fat += dr.duodenal_fat_g - before;
                }
            }
            acc.last_prot = prot / dt;
            ledger.max_fat_g_min = ledger.max_fat_g_min.max(dr.duodenal_fat_g / dt);
            ledger.max_protein_g_min = ledger.max_protein_g_min.max(acc.last_prot);
            // The labelled lipid is a subset, never another dose.
            let fat = dr.duodenal_fat_g / dt;
            let dispersed = dispersed_fat / dt;
            ledger
                .bile
                .advance(b, minute, dt, fat, acc.last_prot, dispersed);
            if patent {
                acc.fed_ref = ledger.bile;
            } else {
                acc.fed_ref
                    .advance(&normal, minute, dt, fat, acc.last_prot, dispersed);
            }
            let f = ledger
                .bile
                .emulsification(&acc.fed_ref, b.sequestrant_binding_fraction);
            dr.emulsified_g = dr.duodenal_fat_g * f;
            dr.duct_g = if rolling {
                acc.balance
                    .duct(&mut ledger.lymph, 0.90 * dr.emulsified_g, dt, lymph_block)
            } else {
                ledger
                    .lymph
                    .advance(0.90 * dr.emulsified_g, dt, lymph_block)
            };
            dr.protein_g = moved(ledger.protein_lumen_g, 0.020, dt);
            (ledger.protein_lumen_g, acc.protein_carry) = crate::conservation_bus::credited(
                ledger.protein_lumen_g,
                prot - dr.protein_g,
                acc.protein_carry,
            );
            let entering = dr.protein_g * N;
            let absorbed = entering * 0.95;
            // Book the complementary (unabsorbed) exit in the same cell.
            // Never infer stool by subtracting two rounded lifetime totals.
            ledger.stool_n = crate::conservation_bus::credited(
                ledger.stool_n.0,
                entering - absorbed,
                ledger.stool_n.1,
            );
            dr.portal_aa_n_mmol = 0.75 * absorbed;
            dr.splanchnic_urea_n_mmol = 0.25 * absorbed;
            ledger.peak_aa_n_mmol_min = ledger.peak_aa_n_mmol_min.max(absorbed / dt);
            dr.scfa_mmol = if rolling {
                acc.balance.ferment(
                    &mut ledger.colon,
                    dr.colonic_hexose_mmol,
                    guild,
                    dt,
                    minute + dt,
                )
            } else {
                ledger
                    .colon
                    .step(dr.colonic_hexose_mmol, guild, dt, minute + dt)
            };
            acc.total.add(dr, &mut acc.carry);
            if to - origin <= 180 * MIN {
                ledger.first_3h_scfa = acc.total.scfa_mmol;
            }
            t = to;
            if (t - origin) % MIN == 0 || t == start || t == end || Some(t) == motor_edge {
                ledger.points.push((t, acc.total));
            }
        }
        self.t = t;
        ledger.parcels = parcels;
        if t < end { return; }
        // The report counts a bolus exactly at the observation, before
        // any transfer. The checkpoint above deliberately excludes it.
        while self.next < events.len() && events[self.next].0 == t {
            let (at, m) = events[self.next];
            ledger.parcels.push(Parcel::new(at, m, male, inputs.rx.as_ref(), end)
                .expect("active daily tracer with fresh motor history"));
            self.next += 1;
        }
        ledger.gastric_protein_g = ledger.past.gastric_protein;
        ledger.gastric_fat_g = ledger.past.gastric_fat;
        ledger.upper_fibre_mmol = ledger.past.upper_fibre;
        for p in &ledger.parcels {
            let upper = p.oes + p.solid + p.liquid;
            ledger.gastric_protein_g += upper * p.meal.protein_g as f64;
            ledger.gastric_fat_g += upper * p.meal.fat_g as f64;
            ledger.upper_fibre_mmol += (upper + p.bowel.iter().sum::<f64>()) * p.meal.fibre_g * HEX;
        }
        if rolling {
            // After weeks, even one ULP of total meal nitrogen can exceed
            // 1e-12 mmol. Include the original accumulation carries from
            // all five real exits/remaining donors in the audit. Kahan
            // receipts store the error to subtract, credited() the addend.
            let intake: f64 = events.iter().map(|(_, m)| m.protein_g as f64).sum();
            let mut sum = (0., 0.);
            // Add roundoff separately: a large cancelling exit must
            // not swallow the low word of a preceding product.
            let mut add = |x: f64| {
                let (next, low) = crate::conservation_bus::credited(sum.0, x, 0.);
                sum.0 = next;
                sum.1 += low;
            };
            for grams in [
                intake,
                -ledger.gastric_protein_g,
                -ledger.protein_lumen_g,
                -acc.protein_carry,
            ] {
                let hi = grams * N;
                add(hi);
                add(grams.mul_add(N, -hi));
            }
            for mmol in [
                -ledger.stool_n.0,
                -ledger.stool_n.1,
                -acc.total.portal_aa_n_mmol,
                acc.carry.portal_aa_n_mmol,
                -acc.total.splanchnic_urea_n_mmol,
                acc.carry.splanchnic_urea_n_mmol,
            ] {
                add(mmol);
            }
            ledger.nitrogen_balance = Some(sum.0 + sum.1);
        }
    }
}

impl Ledger {
    pub(crate) fn traces(&self) -> impl Iterator<Item = (u64, &Meal, &MealTrace)> {
        self.parcels.iter().map(|p| (p.onset, &p.meal, &p.trace))
    }

    pub(crate) fn cumulative(&self, at: u64) -> NutrientReceipt {
        if at <= self.origin {
            return Default::default();
        }
        // Only the index is predicted. An inserted edge falls back to the
        // original search unless the adjacent timestamps prove the bracket.
        let j = (at.saturating_sub(self.points[0].0) / MIN) as usize;
        let i = if self.points.get(j).is_some_and(|p| p.0 <= at)
            && self.points.get(j + 1).is_none_or(|p| p.0 > at)
        {
            j + 1
        } else {
            self.points.partition_point(|(t, _)| *t <= at)
        };
        let (t, r) = self.points[i - 1];
        if t == at || i == self.points.len() {
            return r;
        }
        let (u, next) = self.points[i];
        r.interpolate(next, (at - t) as f64 / (u - t) as f64)
    }
    pub(crate) fn receipt(&self, a: u64, b: u64) -> NutrientReceipt {
        self.cumulative(b).between(self.cumulative(a))
    }
}

use crate::{
    conservation_bus::CompartmentSnapshot,
    lipoprotein_tg::G_PER_MMOL,
    living_body::microbiome_exchange::PROP_TO_C6,
};
pub(crate) struct Posting {
    pub cm_tg_mmol: f64,
    pub scfa_mmol: f64,
    pub glucose_mmol: f64,
    pub export: Export,
}

impl NutrientReceipt {
    pub(crate) fn beta_gain(self, us: u64) -> f64 {
        if self.portal_aa_n_mmol == 0. || us == 0 {
            return 1.;
        }
        let enrichment =
            (self.portal_aa_n_mmol + self.splanchnic_urea_n_mmol) / (us as f64 / MIN as f64 * 1.05);
        1. + 0.25 * enrichment / 3.
    }
    pub(crate) fn post(
        self,
        s: &CompartmentSnapshot,
        us: u64,
        lpl: f64,
    ) -> Posting {
        let x = s.stocks;
        let minutes = us as f64 / MIN as f64;
        let relative = x.insulin_plasma_pmol / x.plasma_volume_l / 25.49;
        let cleared = crate::lipoprotein_tg::dietary_clearance(
            x.chylomicron_tg_plasma_delta_mmol,
            minutes,
            lpl,
            relative,
        );
        // Daily transfer uses only pre-step donors. Rejected cells and
        // zero-duration reads cannot spend a chylomicron twice.
        let tg = self.duct_g / G_PER_MMOL - cleared;
        let used = moved(x.scfa_portal_delta_mmol, 1. / 60., minutes);
        let scfa = self.scfa_mmol - used;
        Posting {
            cm_tg_mmol: tg,
            scfa_mmol: scfa,
            // Propionate contributes C6 outside oral incretin signalling.
            glucose_mmol: used * PROP_TO_C6,
            export: self.destinations(cleared * G_PER_MMOL),
        }
    }

    fn destinations(self, cleared_g: f64) -> Export {
        Export {
            lpl_adipose_tg_cleared_kg: 0.75 * cleared_g / 1000.,
            portal_aa_n_mmol: self.portal_aa_n_mmol,
            splanchnic_urea_n_mmol: self.splanchnic_urea_n_mmol,
        }
    }
}

#[derive(Clone, Copy, Default, serde::Serialize)]
pub(crate) struct Export {
    pub lpl_adipose_tg_cleared_kg: f64,
    pub portal_aa_n_mmol: f64,
    pub splanchnic_urea_n_mmol: f64,
}
impl Ledger {
    pub(crate) fn report(
        &self,
        at: u64,
        s: &CompartmentSnapshot,
        meals: &[(u64, Meal)],
        micro: [f64; 4],
    ) -> Value {
        let r = self.cumulative(at);
        let x = s.stocks;
        let cm = x.chylomicron_tg_plasma_delta_mmol;
        let clearance = (r.duct_g - cm * G_PER_MMOL).max(0.);
        let export = r.destinations(clearance);
        let sum = |f: fn(Meal) -> f64| meals.iter().map(|(_, m)| f(*m)).sum::<f64>();
        let fat = sum(|m| m.fat_g as f64);
        let protein = sum(|m| m.protein_g as f64);
        let fibre = sum(|m| m.fibre_g);
        let produced = self.colon.fermented_mmol * 1.8;
        let consumed = (r.scfa_mmol - x.scfa_portal_delta_mmol).max(0.);
        let stool = r.duodenal_fat_g - r.emulsified_g;
        let mut minerals = json!({});
        for (key, dose, exposed, absorbed) in [
            ("iron_mg", sum(|m| m.iron_mg), r.duodenal_fe_mg, micro[0]),
            (
                "calcium_mmol",
                sum(|m| m.calcium_mmol),
                r.calcium_mmol,
                micro[1],
            ),
            (
                "phosphate_mmol",
                sum(|m| m.phosphate_mmol),
                r.phosphate_mmol,
                micro[2],
            ),
            (
                "magnesium_mmol",
                sum(|m| m.magnesium_mmol),
                r.magnesium_mmol,
                micro[3],
            ),
            (
                "sodium_mmol",
                sum(|m| m.sodium_mmol as f64),
                r.sodium_mmol / 0.98,
                r.sodium_mmol,
            ),
            (
                "potassium_mmol",
                sum(|m| m.potassium_mmol as f64),
                r.potassium_mmol / 0.90,
                r.potassium_mmol,
            ),
            (
                "chloride_mmol",
                sum(Meal::chloride),
                r.chloride_mmol / 0.98,
                r.chloride_mmol,
            ),
        ] {
            minerals[key] = json!({"ingested":dose,"gut_remaining":(dose-exposed).max(0.),
                "absorbed":absorbed,"to_stool":(exposed-absorbed).max(0.)});
        }
        json!({"receipts":r,"phase2a":export,"bile":self.bile,"lymph":self.lymph,
            "min_gastric_multiplier":self.min_brake,"max_duodenal_fat_g_min":self.max_fat_g_min,
            "max_duodenal_protein_g_min":self.max_protein_g_min,"minerals":minerals,
            "fat":{"gastric_g":self.gastric_fat_g,"portal_medium_chain_g":0.1*r.emulsified_g,
                "stool_fat_g":stool,"plasma_cm_mmol":cm,"delta_tg_mmol_l":cm/x.plasma_volume_l,
                "peripheral_nefa_mmol":3.*0.25*clearance/G_PER_MMOL,
                "peripheral_nefa_equivalent_g":0.25*clearance,"lpl_activity":crate::lipoprotein_tg::daily_capacity(self.lipid.as_ref(),at),
                "residual_g":fat-self.gastric_fat_g-stool-0.1*r.emulsified_g-self.lymph.enterocyte_g
                    -self.lymph.thoracic_duct_g-cm*G_PER_MMOL-clearance},
            "protein":{"gastric_g":self.gastric_protein_g,"small_bowel_g":self.protein_lumen_g,
                "stool_n_mmol":if self.nitrogen_balance.is_some() {self.stool_n.0} else {r.protein_g*N*0.05},"urea_produced_mmol":0.5*r.splanchnic_urea_n_mmol,
                "max_portal_n_mmol_min":self.peak_aa_n_mmol_min,
                "residual_n_mmol":self.nitrogen_balance.unwrap_or((protein-self.gastric_protein_g-self.protein_lumen_g)*N
                    -r.protein_g*N*0.05-r.portal_aa_n_mmol-r.splanchnic_urea_n_mmol)},
            "colon":{"dynamics":self.colon,"ingested_fibre_g":fibre,"upper_hexose_mmol":self.upper_fibre_mmol,
                "stool_fibre_g":self.colon.fecal_hexose_mmol/HEX,"scfa_first_3h_portal_mmol":self.first_3h_scfa,
                "produced_mmol":produced,"acetate_mmol":0.60*produced,"propionate_mmol":0.25*produced,
                "butyrate_mmol":0.15*produced,"colonocyte_butyrate_mmol":crate::living_body::microbiome_exchange::colonocyte_butyrate_mmol(produced),
                "unassigned_fermentation_carbon_mmol":self.colon.fermented_mmol*(6.-1.8*2.55),
                "portal_stock_mmol":x.scfa_portal_delta_mmol,"propionate_gng_c6_mmol":consumed*PROP_TO_C6,
                "other_clearance_mmol":consumed*(1.-2.*PROP_TO_C6),
                "residual_hexose_mmol":fibre*HEX-self.upper_fibre_mmol-self.colon.residue_mmol
                    -self.colon.fermented_mmol-self.colon.fecal_hexose_mmol}})
    }
}

#[test]
fn daily_nutrition_cursor_bounds_and_rewind() {
    use crate::life_clock::DAY_US;
    for male in [false, true] {
        let id = if male { "male_ref" } else { "female_ref" };
        let req: LivingBodyRequest = serde_json::from_value(json!({
            "subject":id,"horizon_days":3650,"emit_checkpoint":true
        })).unwrap();
        let events = (0..3650u64).flat_map(|d| [480u16, 780, 1110].map(move |minute| {
            (d * DAY_US + u64::from(minute) * MIN, Meal {
                minute, carb_g: 67, protein_g: 20, fat_g: 16, fibre_g: 5.,
                sodium_mmol: 36, iron_mg: 4., ..Meal::default()
            })
        })).collect();
        let plan = DailyLedger::mixed(events, 0, 0, 3650 * DAY_US, male, &req, None, 1., true, None, "test").unwrap();
        let sample = |at: u64| {
            let to = at + 83_125_000;
            let state = plan.interval(at, to).unwrap();
            assert!(state.points.len() <= 140);
            assert!(state.parcels.len() <= 10);
            let food = state.traces().filter(|v| v.0 < to)
                .map(|(t, _, tr)| tr.receipt(at.saturating_sub(t), to - t).portal_mg.to_bits())
                .collect::<Vec<_>>();
            (food, serde_json::to_string(&state.receipt(at, to)).unwrap())
        };
        let a = 540 * MIN + 123_456;
        let early = sample(a);
        assert!(early.0.iter().any(|&x| x != 0));
        let late = sample(a + 8 * DAY_US);
        assert!(plan.interval(a + 8 * DAY_US, a + 8 * DAY_US).unwrap().past.energy > 0.);
        assert_eq!(sample(a), early);
        assert_eq!(sample(a + 8 * DAY_US), late);
        println!("{id} descriptors={} bytes={} receipt bytes={}", plan.events.len(),
            std::mem::size_of_val(plan.events.as_slice()), std::mem::size_of::<(u64, NutrientReceipt)>());
    }
}

#[test]
fn unified_t1_null_gains() {
    assert_eq!(brake(1.5, 0., 0.).to_bits(), 1_f64.to_bits());
    assert_eq!(
        NutrientReceipt::default().beta_gain(MIN).to_bits(),
        1_f64.to_bits()
    );
    let fed = NutrientReceipt {
        portal_aa_n_mmol: 1.5,
        splanchnic_urea_n_mmol: 0.5,
        ..Default::default()
    };
    assert!(fed.beta_gain(MIN) > 1.);
    assert_eq!(fed.beta_gain(0), 1.);
}

#[test]
fn speed124b_proximal_transfer_matches_independent_soluble_donor() {
    use crate::conservation_bus::credited;
    for male in [false, true] {
        let food = Meal { carb_g: 65, protein_g: 32, fat_g: 20, fibre_g: 8.,
            water_ml: 1., ..Default::default() };
        let mut parcel = Parcel::new(0, food, male, None, 72 * 60 * MIN).unwrap();
        let mut prev = (0., 0.);
        let mut t = 0;
        for i in 0..(72 * 60 * 8) {
            let us = if i == 200 { 1234567 } else { GRID };
            let dt = us as f64 / MIN as f64;
            let mut dr = NutrientReceipt::default();
            let input = parcel.advance(t, t + us, if male { 1. } else { 0.91 },
                0.75, TransitStep::new(dt), &mut dr) / food.protein_g as f64;
            let sol = moved(prev.0, 1. / 18., dt);
            assert_eq!(dr.water_ml.to_bits(), sol.to_bits());
            prev = credited(prev.0, input - sol, prev.1);
            assert_eq!(prev, (parcel.bowel[0], parcel.carry[3]));
            t += us;
        }
    }
}
