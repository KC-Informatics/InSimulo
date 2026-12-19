//! Repeated local-day intake on the shared clock. Absolute offsets only.
//! Partial observations re-query the original gastric and water grids.
use super::{Clock, HOUR, MINUTE};
use crate::gi_transit::nutrients::{DailyLedger, NutrientReceipt};
use crate::{
    gi_transit::{self as gi, GiTransitInput, MealReceipt, MealTrace},
    life_clock::DAY_US,
    living_body::LivingBodyRequest,
    systemic_homeostasis_t2::drink,
};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::{cell::RefCell, collections::VecDeque, sync::Arc};

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub(crate) enum Mode {
    Standard,
    None,
    WaterOnly,
    NoWater,
    Custom,
    ActivityOnly,
}

fn empty(x: &f64) -> bool {
    *x == 0.
}
// Physical form is independent of water content. The unlabelled
// reference remains the GI owner's ordinary mixed texture.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum MealForm {
    Solid,
    LiquidEmulsion,
}

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub(crate) struct Meal {
    pub(crate) minute: u16,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) meal_form: Option<MealForm>,
    pub(crate) carb_g: u16,
    pub(crate) fat_g: u16,
    pub(crate) protein_g: u16,
    pub(crate) sodium_mmol: u16,
    pub(crate) potassium_mmol: u16,
    #[serde(default, skip_serializing_if = "empty")]
    pub(crate) fibre_g: f64,
    #[serde(default, skip_serializing_if = "empty")]
    pub(crate) water_ml: f64,
    #[serde(default, skip_serializing_if = "empty")]
    pub(crate) phosphate_mmol: f64,
    #[serde(default, skip_serializing_if = "empty")]
    pub(crate) calcium_mmol: f64,
    #[serde(default, skip_serializing_if = "empty")]
    pub(crate) magnesium_mmol: f64,
    #[serde(default, skip_serializing_if = "empty")]
    pub(crate) iron_mg: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) chloride_mmol: Option<f64>,
}
impl Meal {
    pub(crate) fn chloride(self) -> f64 {
        self.chloride_mmol
            .unwrap_or(self.sodium_mmol as f64 + self.potassium_mmol as f64)
    }
    pub(crate) fn kcal(self) -> f64 {
        4. * (self.carb_g as f64 + self.protein_g as f64) + 9. * self.fat_g as f64
    }
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub(crate) struct Drink {
    minute: u16,
    duration_min: u16,
    water_ml: u16,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub(super) struct Plan {
    // An absent tag denotes a pre-unification checkpoint. Never reinterpret
    // a partially digested old meal using a different transfer law.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    unified: bool,
    // Older episodes keep the original 7.5 s integration grid for their
    // whole lifetime. Missing optional donor state alone only costs replay.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    rolling: bool,
    // Rebuilding the gut primitive under different static drives would
    // silently change the receipts of earlier meals on a checkpoint read.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    gut_context: Option<String>,
    mode: Mode,
    pub(super) meals: Vec<Meal>,
    drinks: Vec<Drink>,
}
fn mass(male: bool) -> f64 {
    if male {
        73.
    } else {
        60.
    }
}

impl Plan {
    pub(super) fn single_challenge(&self) -> bool {
        matches!(self.meals.as_slice(), [m] if m.minute == 0) && self.drinks.is_empty()
    }

    fn context(req: &LivingBodyRequest) -> String {
        let b = &req.biliary_and_hepatic_detox;
        crate::sha256::sha256_hex(
            json!([
                b.post_cholecystectomy,
                b.cystic_obstruction,
                b.common_duct_obstruction,
                b.obstruction_release_min,
                b.water_neural_drive,
                b.sequestrant_binding_fraction,
                b.bile_synthesis_scale,
                b.bile_external_loss_scale,
                req.lymphatics.splanchnic_obstruction,
                req.microbiome_preset,
                req.microbiome_exchange.butyrate_activity
            ])
            .to_string()
            .as_bytes(),
        )
    }

    pub(super) fn resolve(
        q: &super::Input,
        req: &LivingBodyRequest,
        male: bool,
    ) -> Result<Option<Self>, String> {
        let custom = q.meals.is_some() || q.drinks.is_some();
        // Explicit legacy assay owners (including controlled water studies)
        // keep their own inputs. A bare new daily clock gets the example day.
        let mode = q.nutrition.unwrap_or_else(|| {
            if custom {
                Mode::Custom
            } else if super::controlled_bus(req)
                || req.gi_transit.is_engaged()
                || req.systemic_homeostasis_t2.heat_loss.enabled
                || req.checkpoint.is_some()
            {
                Mode::ActivityOnly
            } else {
                Mode::Standard
            }
        });
        if custom && mode != Mode::Custom {
            return Err("custom meal/drink lists require nutrition custom".into());
        }
        if mode == Mode::ActivityOnly {
            return Ok(None);
        }
        let previous = req.checkpoint.as_ref().and_then(|c| c.daily_clock.as_ref())
            .and_then(|saved| saved.clock.plan.as_ref());
        let meals = match mode {
            Mode::Standard | Mode::NoWater => {
                // Maintain *delivered* energy at 30.16 MET h x 60/73 kg.
                // At normal bile activity the GI ledger transfers 1/(1+0.22^1.8)
                // of fat (duct + medium chains) and 95% of protein. Integer
                // grams nearest the original mix give 1809.65/2201.75 net kcal.
                // This sizes a new menu only. Never compensate malabsorption
                // or retroactively change a checkpoint's ration.
                // Illustrative mixed meals. Total salts match the existing
                // renal reference (0.105 and 0.0735 mmol/min, rounded).
                let portions = if male {
                    [(77, 24, 25), (96, 30, 31), (104, 35, 34)]
                } else {
                    [(61, 20, 21), (78, 25, 26), (84, 29, 30)]
                };
                [(450, 40, 30), (750, 53, 36), (1110, 58, 40)]
                    .into_iter()
                    .zip(portions)
                    .enumerate()
                    .map(
                        |(j, ((minute, sodium_mmol, potassium_mmol), (carb_g, fat_g, protein_g)))| {
                            let [fibre_g, moisture, phosphate_mmol, calcium_mmol, magnesium_mmol, iron_mg] =
                                if male {
                                    [[8.,150.,11.,7.,4.,4.],[10.,200.,14.,8.,5.,5.],[12.,200.,17.,10.,6.,6.]]
                                } else {
                                    [[7.,150.,9.,6.,3.,3.],[8.,150.,12.,7.,4.,4.],[10.,150.,14.,9.,5.,5.]]
                                }[j];
                            let (carb_g, fat_g, protein_g) = previous
                                .filter(|p| p.mode == mode)
                                .and_then(|p| p.meals.get(j))
                                .map_or((carb_g, fat_g, protein_g), |m| (m.carb_g, m.fat_g, m.protein_g));
                            Meal {
                                meal_form: None,
                                fibre_g, phosphate_mmol, calcium_mmol, magnesium_mmol, iron_mg,
                                // Balance the absorbed monovalent salts of the example menu.
                                // GI solute receipts use 98% Na and Cl but 90% K. Assuming
                                // all dietary K was KCl left 8.48 mmol/d unmatched chloride.
                                // A saved menu keeps its original doses, including implicit Cl.
                                chloride_mmol: match previous {
                                    Some(plan) if plan.meals.get(j).is_some_and(|m| m.chloride_mmol.is_none()) => None,
                                    _ => Some(sodium_mmol as f64 + potassium_mmol as f64 * (0.90 / 0.98)),
                                },
                                water_ml: if mode == Mode::NoWater {0.} else {moisture},
                                minute,
                                carb_g,
                                fat_g,
                                protein_g,
                                sodium_mmol,
                                potassium_mmol,
                            }
                        },
                    )
                    .collect()
            }
            Mode::Custom => q.meals.clone().unwrap_or_default(),
            _ => vec![],
        };
        let drinks = match mode {
            Mode::Standard | Mode::WaterOnly => [425, 480, 615, 750, 870, 990, 1110, 1230, 1320]
                .into_iter()
                .map(|minute| Drink {
                    minute,
                    duration_min: 10,
                    // Keep the existing 2115 mL total including food moisture.
                    water_ml: if mode == Mode::WaterOnly {
                        235
                    } else if !male {
                        185
                    } else if matches!(minute, 425 | 480) {
                        170
                    } else {
                        175
                    },
                })
                .collect(),
            Mode::Custom => q.drinks.clone().unwrap_or_default(),
            _ => vec![],
        };
        let p = Self {
            unified: true,
            rolling: previous.is_none_or(|plan| plan.rolling),
            gut_context: (!meals.is_empty()).then(|| Self::context(req)),
            mode,
            meals,
            drinks,
        };
        p.validate()?;
        Ok(Some(p))
    }

    fn validate(&self) -> Result<(), String> {
        if self.meals.iter().any(|m| m.meal_form == Some(MealForm::LiquidEmulsion) && m.fat_g == 0) {
            return Err("liquid_emulsion requires dietary lipid".into());
        }
        if self.meals.iter().any(|m| {
            m.minute >= 1440
                || (m.carb_g == 0
                    && m.fibre_g == 0.
                    && m.iron_mg == 0.
                    && m.calcium_mmol == 0.
                    && m.phosphate_mmol == 0.
                    && m.magnesium_mmol == 0.)
                || m.kcal() > 3000.
                || [
                    m.water_ml,
                    m.fibre_g,
                    m.chloride(),
                    m.calcium_mmol,
                    m.phosphate_mmol,
                    m.magnesium_mmol,
                    m.iron_mg,
                ]
                .iter()
                .any(|x| !x.is_finite() || !(0. ..=65535.).contains(x))
        }) || self.meals.windows(2).any(|p| p[0].minute >= p[1].minute)
            || self.drinks.iter().any(|d| {
                d.duration_min == 0
                    || d.water_ml == 0
                    || u32::from(d.minute) + u32::from(d.duration_min) > 1440
            })
            || self
                .drinks
                .windows(2)
                .any(|p| p[0].minute + p[0].duration_min > p[1].minute)
        {
            return Err("daily meals require carbohydrate, fibre or a mineral tracer, sorted distinct minutes and <=3000 kcal each. Drinks must be positive, ordered and nonoverlapping within the day".into());
        }
        Ok(())
    }
}

const HALF: u64 = MINUTE / 2;
// Net extrarenal water loss, inclusive of oxidative water. Reduced
// temperate resting budget (700 mL/day). No second thermal ledger.
pub(crate) fn net_loss_ml(duration_us: u64, fluid_closure_active: bool) -> f64 {
    if fluid_closure_active {
        0.
    } else {
        700. * duration_us as f64 / DAY_US as f64
    }
}

const FED: u64 = 4 * HOUR;
// Operational overnight fast after eight hours without calories. Human
// ketone time course PMC2952577. Not an empty-stomach detector: residual
// portal appearance is always delivered and plain drinks never break it.
const OVERNIGHT: u64 = 8 * HOUR;

#[derive(Default, Clone, Copy)]
struct Water {
    swallowed: f64,
    gut: f64,
}
impl Water {
    fn advance(mut self, rate: f64, dt: f64) -> Self {
        self.swallowed += rate * dt;
        self.gut += rate * dt;
        drink::absorb_water(&mut self.gut, dt, 0.);
        self
    }
    fn delivered(self) -> f64 {
        self.swallowed - self.gut
    }
}

// A retry can reopen a clipped cell. Keep its actual donors, never an
// interpolation of a prior preview or a fresh water bolus.
struct Drinks {
    events: Vec<(u64, u64, f64)>,
    origin: u64,
    initial: Water,
    first: u64,
    points: VecDeque<Water>,
}
impl Drinks {
    fn rate(&self, at: u64) -> f64 {
        self.events.get(self.events.partition_point(|v| v.1 <= at))
            .filter(|v| v.0 <= at).map_or(0., |v| v.2)
    }

    fn water(&mut self, at: u64) -> Water {
        if self.events.is_empty() { return Water::default(); }
        if at < self.first {
            self.first = self.origin;
            self.points.clear();
            self.points.push_back(self.initial);
        }
        let mut t = self.first + (self.points.len() - 1) as u64 * HALF;
        while t + HALF <= at {
            let next = self.points.back().unwrap().advance(self.rate(t), 0.5);
            self.points.push_back(next);
            if self.points.len() > 121 {
                self.points.pop_front();
                self.first += HALF;
            }
            t += HALF;
        }
        let offset = at - self.first;
        let left = self.points[(offset / HALF) as usize];
        let rem = offset % HALF;
        if rem == 0 { left } else {
            left.advance(self.rate(at - rem), rem as f64 / MINUTE as f64)
        }
    }
}

// Non-mixed carbohydrate assays have independent tracers. Keep at most
// one complete undated kernel per menu item, plus still active meals.
// Dated kernels cannot share their motor history.
#[derive(Default)]
struct SimpleMeals {
    next: usize,
    retired_through: u64,
    active: VecDeque<(u64, Meal, Arc<MealTrace>)>,
    kernels: Vec<(u16, Arc<MealTrace>)>,
    food: MealReceipt,
    salts: drink::Amount,
    kcal: f64,
    lumen: f64,
}

fn add_food(meal: &mut MealReceipt, r: MealReceipt) {
    meal.portal_mg += r.portal_mg;
    meal.systemic_mg += r.systemic_mg;
    meal.first_pass_storage_mg += r.first_pass_storage_mg;
    meal.first_pass_disposal_mg += r.first_pass_disposal_mg;
}

fn add_simple(meal: &mut MealReceipt, fluid: &mut drink::Amount, m: Meal, r: MealReceipt) {
    add_food(meal, r);
    let f = r.portal_mg / (m.carb_g as f64 * 1000.);
    fluid.sodium_mmol += m.sodium_mmol as f64 * f;
    fluid.potassium_mmol += m.potassium_mmol as f64 * f;
}

impl SimpleMeals {
    fn advance(&mut self, plan: &Intake, from: u64, to: u64) {
        let whole = from == plan.origin && to == plan.through;
        if !whole && from < self.retired_through { *self = Self::default(); }
        let cut = if whole { to } else { from };
        loop {
            while let Some((t, _, trace)) = self.active.front() {
                let stop = t + trace.end_us();
                if stop > cut { break; }
                let (_, m, trace) = self.active.pop_front().unwrap();
                let age = trace.end_us();
                add_simple(&mut self.food, &mut self.salts, m, trace.receipt(0, age));
                self.kcal += Intake::meal_kcal(&m, &trace, age);
                self.lumen += trace.final_lumen_mg();
                self.retired_through = stop;
            }
            let Some(&(start, m)) = plan.ledger.events.get(self.next) else { break; };
            if start > to { break; }
            let age = plan.through - start;
            let motor = gi::MotorHistory::default().resume(start, 0, plan.rx.as_ref())
                .expect("fresh motor history").through(age);
            let full = age >= 3 * DAY_US && motor.empty();
            let cached = self.kernels.iter().find(|v| full && v.0 == m.minute);
            let trace = if let Some((_, prior)) = cached { prior.clone() } else {
                let mut q = GiTransitInput {
                    active: true, meal_kcal: m.kcal(),
                    digestible_carb_g: Some(m.carb_g as f64), ..Default::default()
                };
                let mut trace = MealTrace::new(&q, 0, plan.male, &motor, 1.)
                    .expect("validated daily carbohydrate");
                trace.use_common_brake();
                q.elapsed_minutes = Some(age as f64 / MINUTE as f64);
                gi::trace_daily(&q, plan.male,
                    gi::GastricDrive::Meal { history: &motor, origin_us: start }, &mut trace);
                let shared = Arc::new(trace);
                if full { self.kernels.push((m.minute, shared.clone())); }
                shared
            };
            self.active.push_back((start, m, trace));
            self.next += 1;
        }
    }
}

pub(crate) struct Intake {
    clock: Clock,
    calorimetry_from: Option<u64>,
    pub(crate) ledger: DailyLedger,
    pub(crate) unified: bool,
    pub(crate) standard_fe_mg_day: Option<f64>,
    pub(crate) colon_reference: crate::basal_immune_axis::ColonReference,
    key: String,
    before_motor: Option<(u64, String)>,
    // One ownership switch for both stock debits and cumulative telemetry.
    pub(crate) fluid_closure_active: bool,
    // A proof of no scheduled absorption, independent of how far this
    // call generated meal traces. Never declare a small tail empty.
    pub(crate) quiet_until: u64,
    pub(crate) acute_onset: u64,
    origin: u64,
    through: u64,
    simple: RefCell<SimpleMeals>,
    male: bool,
    rx: Option<crate::living_body::LivingDrugInput>,
    guild: f64,
    drinks: RefCell<Drinks>,
    // End of each intake stroke is a physical edge, independent of the
    // observer's request. The same protocol key is used on continuation.
    pub edges: Vec<u64>,
}

// Resolve nutrition before configuring maintenance, otherwise the derived
// NoWaterOrSalts mode would look like a caller-controlled experiment.
pub(crate) fn default_fluid(req: &mut LivingBodyRequest) -> Result<bool, String> {
    use crate::conservation_bus::{FluidClosureOptions, WaterAccess};
    if req.conservation_bus.is_some_and(|b| b.fluid_closure.is_some() || b.maintenance_intake.is_some()) {
        return Ok(false);
    }
    let mode = if let Some(saved) = req.checkpoint.as_ref().and_then(|c| c.daily_clock.as_ref()) {
        saved.clock.plan.as_ref().map(|p| p.mode)
    } else if let Some(q) = req.daily_life.as_ref().filter(|q| q.enabled) {
        let mode = Plan::resolve(q, req, req.subject == "male_ref")?.map(|p| p.mode);
        if let Some(q) = &mut req.daily_life {
            q.nutrition = mode;
        }
        mode
    } else {
        None
    };
    let Some(mode) = mode else { return Ok(false) };
    let water_access = match mode {
        Mode::None | Mode::NoWater => WaterAccess::Restricted,
        _ => WaterAccess::FreeAccess,
    };
    req.conservation_bus.get_or_insert_with(Default::default).fluid_closure =
        Some(FluidClosureOptions { water_access, ..Default::default() });
    Ok(true)
}

impl Clock {
    pub(in crate::living_body) fn unified_nutrition(&self) -> bool {
        self.plan.as_ref().is_some_and(|p| p.unified)
    }

    pub(crate) fn intake(
        &self,
        req: &LivingBodyRequest,
        subject: &str,
        guild: f64,
        enter_rel: f64,
        end: u64,
    ) -> Result<Option<Intake>, String> {
        let saved = req.checkpoint.as_ref().and_then(|cp| cp.nutrient_checkpoint.as_deref());
        let Some(p) = self.plan.as_ref() else {
            return Ok(None);
        };
        p.validate()?;
        if p.unified && !p.meals.is_empty() && p.gut_context.as_ref() != Some(&Plan::context(req)) {
            return Err("cannot replay daily nutrition under different gut, bile or lymph drives. Restore the original inputs or start a new clock".into());
        }
        if p.unified
            && (req.biliary_and_hepatic_detox.meal_fat_g > 0.
                || req.biliary_and_hepatic_detox.meal_protein_g > 0.
                || req.lymphatics.dietary_long_chain_fat_g > 0.
                || req
                    .iron_v2
                    .as_ref()
                    .is_some_and(|u| u.basal_diet_mg_day.is_some())
                || req.diet_fiber_g_day.is_some())
        {
            return Err("daily nutrition owns dietary fat, protein, iron and fibre. Choose a separate assay".into());
        }
        let h = &req.systemic_homeostasis_t2.heat_loss;
        let opts = req.conservation_bus.unwrap_or_default();
        let closure = opts.fluid_closure.filter(|c| c.enabled);
        if let Some(c) = closure {
            use crate::conservation_bus::WaterAccess;
            if c.diet_na_mmol_day > 0. || c.diet_k_mmol_day > 0. {
                return Err("daily nutrition already owns dietary sodium and potassium".into());
            }
            if c.water_access == WaterAccess::Restricted && !p.drinks.is_empty() {
                return Err("restricted fluid_closure forbids scheduled daily drinks".into());
            }
        }
        if req.gi_transit.is_engaged()
            || h.first_drink_us().is_some()
            || h.fluid_replacement_ml > 0.
            || opts.finite_energy.is_some() || !opts.cardiorenal.mineral_supply.empty()
            || opts.metabolism != Default::default()
            || opts
                .maintenance_intake
                .is_some_and(|v| v != crate::conservation_bus::MaintenanceIntake::NoWaterOrSalts)
            || req.insulin_deficiency() > 0.
        {
            return Err("daily nutrition owns the gut, meal controller and fasting/maintenance inputs. Use activity_only for separate assays".into());
        }
        if req
            .checkpoint
            .as_ref()
            .is_some_and(|c| c.daily_clock.is_none() && c.stage1.is_some())
        {
            return Err("start a daily intake plan before admitting the shared circulation".into());
        }
        let male = subject == "male_ref";
        let mut edges = vec![];
        let mut events = vec![];
        // Challenge time is relative to admission. A scheduled meal
        // instead uses wall time and may wrap through midnight.
        let start_hour = if self.rested_meal() { 0 } else { self.start_hour };
        let at = |minute: u16| {
            self.origin_us
                + (DAY_US + u64::from(minute) * MINUTE - u64::from(start_hour) * HOUR) % DAY_US
        };
        let mut rx = None;
        let mut before_motor = None;
        if let Some((onset, scale)) = &self.motor {
            let dose = scale
                .parse::<f64>()
                .map_err(|_| "invalid daily motor dose")?;
            if !(dose > 0. && dose <= 10.) || *onset >= end {
                return Err("invalid daily gastric exposure".into());
            }
            rx = Some(crate::living_body::LivingDrugInput {
                id: "semaglutide".into(),
                start_day: *onset as f64 / DAY_US as f64,
                dose_scale: dose,
                infusion_minutes: 0.,
                dose_count: None,
            });
            edges.push(*onset);
            let mut prior = self.clone();
            prior.motor = None;
            before_motor = Some((*onset, prior.digest(subject, self.origin_us)));
        }
        let mixed = p.unified
            && p.meals.iter().any(|m| {
                m.meal_form.is_some()
                    || m.fat_g > 0
                    || m.protein_g > 0
                    || m.fibre_g > 0.
                    || m.water_ml > 0.
                    || m.iron_mg > 0.
                    || m.calcium_mmol > 0.
                    || m.phosphate_mmol > 0.
                    || m.magnesium_mmol > 0.
                    || m.sodium_mmol > 0
                    || m.potassium_mmol > 0
                    || m.chloride_mmol.is_some()
            });
        if saved.is_some() && (!mixed || !p.rolling) {
            return Err("nutrient checkpoint requires an active rolling meal clock".into());
        }
        let mut boluses = vec![];
        for m in &p.meals {
            let mut start = at(m.minute);
            if !mixed && m.carb_g == 0 && start <= end {
                return Err("missing daily GI tracer".into());
            }
            while start <= end {
                boluses.push((start, *m));
                edges.push(start);
                start += DAY_US;
            }
        }
        boluses.sort_by_key(|v| v.0);
        let key = self.digest(subject, self.origin_us);
        let ledger = if mixed {
            DailyLedger::mixed(
                boluses,
                self.origin_us,
                req.interval().start_us,
                end,
                male,
                req,
                rx.as_ref(),
                guild,
                p.rolling,
                saved,
                before_motor.as_ref().filter(|(onset, _)| *onset >= req.interval().start_us)
                    .map_or(key.as_str(), |(_, prior)| prior.as_str()),
            )?
        } else {
            DailyLedger::plain(boluses)
        };
        // Preserve the acute substrate model through the initial fed
        // window. Thereafter daily expenditure applies even overnight,
        // including on pure carbohydrate diets. Use a dated meal, not
        // a floating-point receipt, an observation edge or a future dose.
        let calorimetry_from = ledger.events.iter().find(|(_, m)| m.kcal() > 0.)
            .map(|(start, _)| start + FED).filter(|_| p.unified);
        if let Some(at) = calorimetry_from.filter(|t| *t <= end) {
            edges.push(at);
        }
        // Anchor the fasting transition even during uninterrupted sleep.
        // A later meal cancels the earlier timer, including across midnight.
        let skip = saved.map_or(0, |cp| ledger.events.partition_point(|m| m.0 + 3 * DAY_US <= cp.anchor_us));
        let meals = &ledger.events[skip..];
        for (i, (start, _)) in meals.iter().enumerate() {
            let overnight = start + OVERNIGHT;
            if overnight <= end && meals.get(i + 1).is_none_or(|m| overnight < m.0) {
                edges.push(overnight);
            }
        }
        for d in &p.drinks {
            let mut t = at(d.minute);
            while t <= end {
                let stop = t + u64::from(d.duration_min) * MINUTE;
                events.push((t, stop, d.water_ml as f64 / d.duration_min as f64));
                edges.extend([t, stop]);
                t += DAY_US;
            }
        }
        events.sort_by_key(|v| v.0);
        edges.sort_unstable();
        let origin = saved.map_or(self.origin_us, |cp| cp.anchor_us);
        let initial = match saved {
            Some(cp) => {
                let [swallowed, gut] = cp.drink()?;
                Water { swallowed, gut }
            }
            None => Water::default(),
        };
        let drinks = Drinks { events, origin, initial, first: origin, points: [initial].into() };
        // Only the initial held rest can be certified free of preceding
        // exercise or boluses. Never infer this from the clipped trace.
        let quiet_until = if self.drive(self.origin_us) == 0.
            && req.extended_pk.is_none() && req.custom_drug.is_none()
        {
            p.meals.iter().map(|m| at(m.minute))
                .chain(p.drinks.iter().map(|d| at(d.minute)))
                .fold(self.segment(self.origin_us).1, u64::min)
        } else { self.origin_us };
        // A future or zero dose must not change today's grid or the
        // saved protocol. Stop the quiet prefix at the actual onset.
        let acute_onset = req.drugs.iter().filter(|d| d.dose_scale > 0.).map(|d| d.start_day)
            .chain(req.mi_events.iter().map(|e| e.day))
            .chain(req.stroke_events.iter().map(|e| e.day))
            .map(|day| (day * DAY_US as f64).round() as u64)
            .min().unwrap_or(u64::MAX);
        if acute_onset < quiet_until && acute_onset < end {
            edges.push(acute_onset);
            edges.sort_unstable();
        }
        Ok(Some(Intake {
            clock: self.clone(),
            calorimetry_from,
            quiet_until, acute_onset,
            fluid_closure_active: closure.is_some(),
            origin: self.origin_us,
            through: end,
            male, rx, guild,
            simple: RefCell::default(),
            drinks: RefCell::new(drinks),
            edges,
            key,
            ledger,
            unified: p.unified,
            // Only the built-in menu has a known daily reference ration.
            // Never normalize a caller's doses by future meals.
            standard_fe_mg_day: matches!(p.mode, Mode::Standard | Mode::NoWater)
                .then(|| p.meals.iter().map(|m| m.iron_mg).sum::<f64>()).filter(|v| *v > 0.),
            colon_reference: {
                let (b0, _, enter, _, healthy) = crate::living_body::cached_healthy_gut_baseline(subject)?;
                let reference = healthy.daily_guild(Default::default());
                crate::basal_immune_axis::ColonReference {
                    b0,
                    enter: enter_rel / enter,
                    rate: crate::living_body::microbiome_exchange::scheduled_uptake(
                        if subject == "male_ref" { 30. } else { 25. }, reference),
                    // Identical healthy standard schedule and fermentation law:
                    // compare with its own time-matched pulse, even overnight.
                    matched: matches!(p.mode, Mode::Standard | Mode::NoWater)
                        && guild == reference,
                    motor_onset_us: self.motor.as_ref().map(|(at, _)| *at),
                }
            },
            before_motor,
        }))
    }
}

impl Intake {
    pub(crate) fn key_at(&self, at: u64) -> &str {
        match &self.before_motor {
            Some((start, prior)) if at < *start => prior,
            _ => &self.key,
        }
    }

    // Integrate the same piecewise MET schedule as the report, including
    // overnight, fractional and shifted activity intervals.
    pub(crate) fn work_kcal(&self, start: u64, end: u64) -> f64 {
        (self.clock.met_hours(end) - self.clock.met_hours(start)) * mass(self.male)
    }
    pub(crate) fn chronic_at(&self, at: u64) -> bool {
        self.calorimetry_from.is_some_and(|onset| at >= onset)
    }

    pub(crate) fn fasting_at(&self, at: u64) -> bool {
        let past = self.ledger.events.partition_point(|v| v.0 <= at);
        past == 0 || at - self.ledger.events[past - 1].0 >= OVERNIGHT
    }

    fn meal_kcal(meal: &Meal, trace: &MealTrace, age: u64) -> f64 {
        let carbs = trace.receipt(0, age).portal_mg / 1000.;
        meal.kcal() * carbs / meal.carb_g as f64
    }

    // Energy boundary of the represented carbohydrate pools. The net of
    // GNG, lipolysis, substrate use and storage must be funded. Do not
    // charge glucose oxidation again on top of the MET expenditure.
    // Mixed days credit digestible protein and portal or lymphatic TG.
    // A legacy clock retains its former carbohydrate appearance proxy.
    pub(in crate::living_body) fn energy(
        &self,
        clock: &Clock,
        at: u64,
        snapshot: &crate::conservation_bus::CompartmentSnapshot,
        report: bool,
    ) -> Result<Value, String> {
        let male = snapshot.subject == crate::conservation_bus::Subject::MaleRef;
        let kg = mass(male);
        let reference = clock.met_hours(at) * kg;
        let used = reference + snapshot.calorimetry.map_or(0., |q| q.adjustment_kcal);
        let mut propionate_kcal = 0.;
        let available = if let Some(l) = self.ledger.interval(at, at) {
            let mut kcal = l.past.energy;
            for (start, _, trace) in l.traces().take_while(|v| v.0 < at) {
                kcal += 4. * (trace.receipt(0, at - start).portal_mg / 1000.);
            }
            let r = l.cumulative(at);
            // Only C6 actually produced, excluding portal SCFA still
            // in transit, colonic extraction and all other clearance.
            let cleared = (r.scfa_mmol - snapshot.stocks.scfa_portal_delta_mmol).max(0.);
            propionate_kcal = cleared * crate::living_body::microbiome_exchange::PROP_TO_C6 * 0.18016 * 4.;
            kcal + propionate_kcal + (4. * 0.95 * r.protein_g + 9. * (r.duct_g + 0.1 * r.emulsified_g))
        } else {
            let mut meals = self.simple.borrow_mut();
            meals.advance(self, at, at);
            let mut kcal = meals.kcal;
            for (start, meal, trace) in meals.active.iter().take_while(|v| v.0 < at) {
                kcal += Self::meal_kcal(meal, trace, at - *start);
            }
            kcal
        };
        let x = snapshot.stocks;
        let b = crate::conservation_bus::CompartmentState::reference(snapshot.subject);
        let glucose = x.glucose_ecf_mmol - b.glucose_ecf_mmol + x.glucose_tissue_delta_mmol;
        let glycogen = (x.muscle_glycogen_mmol - b.muscle_glycogen_mmol)
            + (x.liver_glycogen_mmol - b.liver_glycogen_mmol);
        let c6 = (glucose + glycogen) * 0.18016 * 4.;
        // Conservative scope guard against an unlimited endogenous source.
        // Use an upper bound in fat equivalents, NOT a weight trajectory.
        // Same adult references and Janmahasatian law as AdultSize.
        let height: f64 = if male { 1.75 } else { 1.65 };
        let bmi = kg / height.powi(2);
        let lean = 9270. * kg
            / if male {
                6680. + 216. * bmi
            } else {
                8780. + 244. * bmi
            };
        let ceiling = 9000. * (kg - lean);
        // Urinary glucose is an external loss, never an oxidation or a
        // second TG debit. The metabolic proposal already excludes it.
        let urinary = snapshot.calorimetry.map_or(0., |q| q.urinary_glucose_kcal);
        let available = available - urinary;
        let net = available - used - c6;
        if !net.is_finite() || ceiling + net < 0. {
            return Err("daily energy demand exceeds represented endogenous reserve".into());
        }
        if !report {
            return Ok(Value::Null);
        }
        Ok(
            json!({"available_food_kcal":available,"expenditure_kcal":used,
            "glucose_and_glycogen_change_kcal":c6,"other_energy_change_kcal":net,
            "reserve_upper_bound_kcal":ceiling+net,
            "reference_met_kcal":reference,
            "propionate_glucose_kcal":propionate_kcal,
            "mixed_diet":snapshot.calorimetry,
            "scope":"Delivered energy after digestion and urinary glucose loss. Daily calorimetry begins after the first four-hour fed window, regardless of macronutrient mix. Other energy includes tissue protein and circulating lipid. Fat-equivalent reserve is a scope bound, not a prediction of survival."}),
        )
    }

    fn water(&self, at: u64) -> Water {
        if at <= self.origin { Water::default() } else { self.drinks.borrow_mut().water(at) }
    }

    pub(crate) fn receipt(&self, start: u64, end: u64)
        -> (MealReceipt, drink::Amount, Option<NutrientReceipt>)
    {
        let mut meal = MealReceipt::default();
        let mut fluid = drink::Amount {
            water_ml: self.water(end).delivered() - self.water(start).delivered(),
            ..Default::default()
        };
        if let Some(l) = self.ledger.interval(start, end) {
            if start == self.origin { meal = l.past.food; }
            for (t, _, trace) in l.traces().take_while(|v| v.0 < end) {
                if t + trace.end_us() > start {
                    add_food(&mut meal, trace.receipt(start.saturating_sub(t), end - t));
                }
            }
            let r = l.receipt(start, end);
            fluid.water_ml += r.water_ml;
            fluid.sodium_mmol += r.sodium_mmol;
            fluid.potassium_mmol += r.potassium_mmol;
            return (meal, fluid, Some(r));
        }
        let mut meals = self.simple.borrow_mut();
        meals.advance(self, start, end);
        if start == self.origin {
            meal = meals.food;
            fluid.sodium_mmol = meals.salts.sodium_mmol;
            fluid.potassium_mmol = meals.salts.potassium_mmol;
        }
        for (t, m, trace) in meals.active.iter().take_while(|v| v.0 < end) {
            if *t + trace.end_us() > start {
                add_simple(&mut meal, &mut fluid, *m, trace.receipt(start.saturating_sub(*t), end - *t));
            }
        }
        (meal, fluid, None)
    }

    pub(crate) fn nutrients(&self, from: u64, to: u64) -> NutrientReceipt {
        self.ledger.interval(from, to).map_or_else(Default::default, |l| l.receipt(from, to))
    }

    pub(in crate::living_body) fn attach(
        &self,
        clock: &Clock,
        snap: &crate::conservation_bus::CompartmentSnapshot,
        out: &mut Value,
    ) -> Result<(), String> {
        let male = snap.subject == crate::conservation_bus::Subject::MaleRef;
        let p = clock.plan.as_ref().unwrap();
        let (receipt, absorbed, _) = self.receipt(self.origin, self.through);
        let w = self.water(self.through);
        let mut kcal = 0.;
        let mut carb = 0.;
        let mut fat = 0.;
        let mut protein = 0.;
        let mut na = 0.;
        let mut k = 0.;
        let mut ingested = Vec::with_capacity(self.ledger.events.len());
        let foods = || self.ledger.events.iter().copied();
        for (t, m) in foods() {
            kcal += m.kcal();
            carb += m.carb_g as f64;
            fat += m.fat_g as f64;
            protein += m.protein_g as f64;
            na += m.sodium_mmol as f64;
            k += m.potassium_mmol as f64;
            ingested.push(json!({"at_us":t,"kcal":m.kcal(),"carb_g":m.carb_g}));
        }
        let gut = if let Some(l) = self.ledger.as_ref() {
            l.traces().fold(l.past.lumen, |sum, (_, _, trace)| sum + trace.final_lumen_mg())
        } else {
            let meals = self.simple.borrow();
            meals.active.iter().fold(meals.lumen, |sum, v| sum + v.2.final_lumen_mg())
        };
        let elapsed = self.through - self.origin;
        let used = out["daily_life"]["met_hours"].as_f64().unwrap() * mass(male);
        let phase = if self.fasting_at(self.through) {
            "fasting"
        } else if self
            .ledger.events
            .last()
            .is_some_and(|(t, _)| self.through - *t < FED)
        {
            "fed"
        } else {
            "post_absorptive"
        };
        let food_water = foods().map(|(_, m)| m.water_ml).sum::<f64>();
        let cl = foods().map(|(_, m)| m.chloride()).sum::<f64>();
        let mut report = json!({
            "mode":p.mode,"phase":phase,"meals":p.meals,"drinks":p.drinks,"meal_events":ingested,
            "ingested":{"kcal":kcal,"carb_g":carb,"fat_g":fat,"protein_g":protein,
                "water_ml":w.swallowed+food_water,"drink_ml":w.swallowed,"food_water_ml":food_water,"sodium_mmol":na,"potassium_mmol":k,"chloride_mmol":cl},
            "gut":{"water_ml":(w.swallowed+food_water-absorbed.water_ml).max(0.),"gastric_and_oesophageal_carb_mg":(carb*1000.-receipt.portal_mg-gut).max(0.),
                "intestinal_carb_mg":gut,"sodium_mmol":na-absorbed.sodium_mmol,
                "potassium_mmol":k-absorbed.potassium_mmol},
            "absorbed":{"water_ml":absorbed.water_ml,"sodium_mmol":absorbed.sodium_mmol,
                "potassium_mmol":absorbed.potassium_mmol,"chloride_mmol":absorbed.potassium_mmol+absorbed.sodium_mmol,
                "carbohydrate":receipt},
            "net_extrarenal_water_loss_ml":net_loss_ml(elapsed, self.fluid_closure_active),
            "energy":self.energy(clock,self.through,snap,true)?,
            "hydration":{"avp_drive":crate::bus_cardiorenal_pk::avp_drive(snap),
                "avp_units":"dimensionless renal drive","urine_ml_min":snap.derived.urine_flow_ml_min,
                "osmolality_mosm_kg":snap.derived.plasma_osmolality_mosm_kg,
                "sodium_mmol_l":snap.derived.serum_na_mmol_l,
                "plasma_l":snap.stocks.plasma_volume_l,"ecf_l":snap.stocks.ecf_l()},
            "activity_energy_kcal":used,"intake_minus_activity_kcal":kcal-used,
            "scope":"Repeated mixed meal tracers. Meal salt follows portal carbohydrate. Food uses 4/4/9. Activity energy uses reference kg. The energy ledger separately reports adaptive expenditure and mixed-diet storage. Fed denotes <4 hours since a meal, fasting denotes no meal yet or >=8 hours since the last meal. No caloric drip, separate thermal sweat or untracked glycogen replenishment."
        });
        if self.unified {
            report["scope"]=json!("Illustrative daily GI transfers. Stool means committed non-absorbed material, not timed defecation. Plasma TG and portal SCFA are shared stocks. Fat and nitrogen receipts feed the shared stores. Mineral amounts use accepted bus transfers.");
            report["ingested"]["fibre_g"] =
                json!(foods().map(|(_, m)| m.fibre_g).sum::<f64>());
            if let Some(l) = self.ledger.as_ref() {
                // Fe remains with iron_heme. The accepted bus already integrated
                // Ca, phosphate and Mg using each interval's opening calcitriol.
                let a = &out["conservation_bus"]["mineral_course"]["absorbed_mmol"];
                let micro = [
                    out["iron_heme"]["iron_v2"]["daily_absorption"][0].as_f64().ok_or("missing iron receipt")?,
                    a["ca"].as_f64().ok_or("missing calcium receipt")?,
                    a["po4"].as_f64().ok_or("missing phosphate receipt")?,
                    a["mg"].as_f64().ok_or("missing magnesium receipt")?,
                ];
                out["iron_heme"]["iron_v2"]["daily_absorption"] = json!(micro);
                let nutrients = l.report(self.through, snap, &self.ledger.events, micro);
                for key in [
                    "sodium_mmol",
                    "potassium_mmol",
                    "chloride_mmol",
                    "calcium_mmol",
                    "phosphate_mmol",
                    "magnesium_mmol",
                    "iron_mg",
                ] {
                    let m = &nutrients["minerals"][key];
                    report["gut"][key] = m["gut_remaining"].clone();
                    report["absorbed"][key] = m["absorbed"].clone();
                    report["ingested"][key] = m["ingested"].clone();
                    report["to_stool"][key] = m["to_stool"].clone();
                }
                out["bone_mineral"]["dietary_uptake_mmol"] =
                    json!({"calcium":micro[1],"phosphate":micro[2],"magnesium":micro[3]});
                out["lymphatics"]["dietary_transit"] = json!(l.lymph);
                out["biliary_and_hepatic_detox"]["dietary_cycle"] = json!(l.bile);
                report["nutrients"] = nutrients;
                if let (Some(cp), Some(saved)) = (out["life_checkpoint"].as_object_mut(), &l.saved) {
                    let mut saved = saved.clone();
                    let v = self.water(saved.anchor_us);
                    saved.seal(&self.key, self.guild, [v.swallowed, v.gut]);
                    cp.insert("nutrient_checkpoint".into(), json!(saved));
                }
            }
        }
        out["daily_life"]["nutrition"] = report;
        out["conservation_bus"]["maintenance_intake"] = json!("no_water_or_salts");
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{living_body::step_json, research::ResearchEngine};
    fn engine() -> ResearchEngine {
        ResearchEngine::from_json_with_odes(
            include_str!("../../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../../data/routes/research/signatures_and_drugs.json"),
            Some(include_str!(
                "../../../../../../data/routes/research/ode_bridges.json"
            )),
        )
        .unwrap()
    }
    #[test]
    fn b124_acid_base_pairs() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let run = |seconds: f64, mut q: Value| {
                q["subject"] = json!(id);
                q["elapsed_seconds"] = json!(seconds);
                q["emit_checkpoint"] = json!(true);
                step_json(&eng, &q.to_string()).unwrap()
            };
            let panel = |v: &Value| {
                let x = sample(v);
                [
                    x["s"]["hco3_ecf_mmol"].as_f64().unwrap() / x["ecf"].as_f64().unwrap(),
                    x["s"]["paco2_mmhg"].as_f64().unwrap(),
                    x["d"]["arterial_ph"].as_f64().unwrap(),
                ]
            };
            for h in [1, 6, 12, 24] {
                let v = run(f64::from(h * 3600), json!({"systemic_clinical":{"t1d_insulin_deficiency":0.95}}));
                let y = panel(&v);
                println!("ACID124 {id} dka{h} {y:?} {}", crate::sha256::sha256_hex(v.to_string().as_bytes()));
                assert!(y[0] < 24. && y[1] <= 40.);
            }
            // Egger et al. (PMC4262454), 0.3 g/kg. The bus accepts net
            // extracellular appearance, not swallowed grams. Show both the
            // original 90 mmol proxy and that same exposure per kg, with
            // the 73 kg reference as anchor. No absorption model inferred.
            let dose_g = 0.3 * mass(id == "male_ref");
            let reference_g = 0.3 * mass(true);
            for (name, work, t) in [("rest", 0., 3600.), ("cycle", 0.85, 1800.)] {
                let q = |rate: f64| {
                    let mut q = json!({"conservation_bus":{"metabolism":{
                        "exercise":work, "bicarbonate_mmol_h":rate}}});
                    if work == 0. {
                        // Avoid enrolling the zero-input arm into an automatic day.
                        q["conservation_bus"]["maintenance_intake"] = json!("adaptive");
                    }
                    q
                };
                let placebo = run(t, q(0.));
                let control = panel(&placebo);
                println!("ACID124 {id} {name} {control:?} {}", crate::sha256::sha256_hex(placebo.to_string().as_bytes()));
                let net = 90. * 3600. / t;
                for (kind, rate) in [("fixed", net), ("scaled", net * (dose_g / reference_g))] {
                    let b = run(t, q(rate));
                    let y = panel(&b);
                    let delta = [y[0] - control[0], y[1] - control[1], y[2] - control[2]];
                    println!("ALK124 {id} {name} {kind} {rate} {y:?} delta={delta:?}");
                    assert!(y[1] > 40. && y[1] < 55.);
                    if kind == "scaled" {
                        assert!((6.0..7.0).contains(&delta[0]));
                        assert!((2.0..4.0).contains(&delta[1]));
                        assert!((0.065..0.080).contains(&delta[2]));
                        let part = run(421.125, q(rate));
                        let mut resume = q(rate);
                        resume["checkpoint"] = part["life_checkpoint"].clone();
                        let read = run(0., resume.clone());
                        assert_eq!(panel(&part), panel(&read));
                        resume["checkpoint"] = read["life_checkpoint"].clone();
                        assert_eq!(panel(&run(t - 421.125, resume)), y);
                    }
                }
            }
        }
    }

    #[test]
    fn b124_clock_pairs() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            for hour in [None, Some(0), Some(8), Some(20), Some(23)] {
                let mut q = json!({"subject":id, "elapsed_seconds":300, "emit_checkpoint":true,
                    "daily_life":{"enabled":true,"meals":[{"minute":hour.unwrap_or(0)*60,
                    "carb_g":75,"fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0}]}});
                if let Some(h) = hour {
                    q["daily_life"]["start_hour"] = json!(h);
                }
                let v = step_json(&eng, &q.to_string()).unwrap();
                let x = sample(&v);
                let c = &v["circadian_endocrine"];
                println!("CLOCK124 {id} {hour:?} {} {} {} {} {} {} {} {}",
                    x["d"]["glucose_mg_dl"], x["insulin"], c["circadian_hour"],
                    c["si_circ_sleep"], c["beta_mult"], c["egp_mult"], v["daily_life"]["state"],
                    crate::sha256::sha256_hex(v.to_string().as_bytes()));
                if let Some(h) = hour {
                    assert_eq!(v["daily_life"]["start_hour"], h);
                    assert_eq!(v["daily_life"]["version"], 3);
                    if h == 23 || h == 0 {
                        assert!(c["beta_mult"].as_f64().unwrap() < 1.);
                    }
                } else {
                    assert_eq!(v["daily_life"]["start_hour"], 8);
                    assert_eq!(v["daily_life"]["state"], "lying");
                    assert_eq!(c["circadian_hour"], 8.);
                    for key in ["si_circ_sleep", "beta_mult", "egp_mult"] {
                        assert_eq!(c[key], 1.);
                    }
                    let g = if id == "male_ref" { 93.01723890456277 } else { 93.1855141765481 };
                    assert!((x["d"]["glucose_mg_dl"].as_f64().unwrap() - g).abs() < 0.01);
                }
                if hour.is_none() || hour == Some(0) {
                    q["elapsed_seconds"] = json!(97.25);
                    let part = step_json(&eng, &q.to_string()).unwrap();
                    let resume = |dt: f64, prev: &Value| {
                        let req = json!({"subject":id, "elapsed_seconds":dt, "emit_checkpoint":true,
                            "checkpoint":prev["life_checkpoint"]});
                        step_json(&eng, &req.to_string()).unwrap()
                    };
                    let read = resume(0., &part);
                    assert_eq!(sample(&read)["s"], sample(&part)["s"]);
                    let end = resume(202.75, &read);
                    assert_eq!(sample(&end)["s"], x["s"]);
                    assert_eq!(end["circadian_endocrine"], *c);
                }
            }
        }
    }

    #[test]
    fn quiet_seated_water_receipts() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            for slow in [false, true] {
                for active in [false, true] {
                    let mut cp = Value::Null;
                    let mut last = 0;
                    let mut prior = 0.;
                    for &stop in if slow { &[3600,7200,14400,21600][..] } else { &[7200,14400][..] } {
                        let mut q = json!({"subject":id,"emit_checkpoint":true,"elapsed_seconds":stop});
                        if slow && last > 0 {
                            q["checkpoint"] = cp.take();
                            q["elapsed_seconds"] = json!(stop-last);
                        } else {
                            let history: Vec<_> = (0..if slow {16} else {1}).map(|j| json!({
                                "start_min":15*j, "duration_min":if slow {1} else {15},
                                "drink_ml":if !active {0.} else if slow {62.5} else {500.}
                            })).collect();
                            q["daily_life"] = json!({"enabled":true,"schedule":[{"minute":0,"state":"sitting"}]});
                            q["conservation_bus"] = if slow {json!({"maintenance_intake":"adaptive"})}
                                else {json!({"metabolism":{"insulin_deficiency":1e-9}})};
                            q["systemic_homeostasis_t2"] = json!({"heat_loss":{"enabled":true,"history":history}});
                        }
                        if slow { q["report_renal_interval"] = json!(true); }
                        let mut v = step_json(&eng, &q.to_string()).unwrap();
                        let b = &v["conservation_bus"];
                        let ml = b["urine_ml"].as_f64().unwrap();
                        let a = &v["autonomic"]["baroreflex"];
                        let pool = a["pooled_venous_ml"].as_f64().unwrap();
                        let hr = a["hr_bpm"].as_f64().unwrap();
                        let delta = if slow { ml } else { ml - prior };
                        assert!(delta > 0. && (150. ..=200.).contains(&pool));
                        if slow { assert_eq!(v["renal_interval"]["water_ml"], ml); }
                        println!("WATER124B {id} slow={slow} active={active} stop={stop} pool={pool} hr={hr} gfr={} ml={delta}", b["snapshot"]["derived"]["gfr_ml_min"]);
                        cp = v["life_checkpoint"].take();
                        last = stop;
                        prior = ml;
                    }
                }
            }
        }
    }

    #[test]
    fn unified_t1_reference() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            for min in [0, 5, 15, 30, 60, 90, 120, 180, 240] {
                let q = json!({"subject":id,"elapsed_seconds":min*60,
                    "daily_life":{"enabled":true,"meals":[{"minute":0,"carb_g":75,
                    "fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0}]}});
                let x = sample(&step_json(&eng, &q.to_string()).unwrap());
                let g = x["d"]["glucose_mg_dl"].as_f64().unwrap().to_bits();
                let i = x["insulin"].as_f64().unwrap().to_bits();
                // Captured by the identical public request on the legacy native implementation.
                let expected: (u64, u64) = match (id, min) {
                    ("female_ref", 0) => (4636157452902612337, 4627868014838483517),
                    ("female_ref", 5) => (4636257764545023483, 4628800917949300378),
                    ("female_ref", 15) => (4636771213164537046, 4633423794158424961),
                    ("female_ref", 30) => (4637640158895198421, 4637781066968000627),
                    ("female_ref", 60) => (4638918148703464417, 4640870486237335955),
                    ("female_ref", 90) => (4639095650264345711, 4639981286854927346),
                    ("female_ref", 120) => (4638902351235663882, 4639384137039349373),
                    ("female_ref", 180) => (4637568671057727533, 4635588190934433212),
                    ("female_ref", 240) => (4636895965912497109, 4632314318693188307),
                    ("male_ref", 0) => (4636157452902612337, 4627868014838483516),
                    ("male_ref", 5) => (4636245923225457721, 4628686057613278743),
                    ("male_ref", 15) => (4636702601827568910, 4632822153136647395),
                    ("male_ref", 30) => (4637449353113332202, 4636764615671282835),
                    ("male_ref", 60) => (4638679184128388535, 4639774228614841986),
                    ("male_ref", 90) => (4638827570398142254, 4639123911415676577),
                    ("male_ref", 120) => (4638539306476220839, 4638410085584909141),
                    ("male_ref", 180) => (4637237982492810769, 4634416746968898216),
                    ("male_ref", 240) => (4636736451269372385, 4631400424659943713),
                    _ => unreachable!(),
                };
                assert_eq!((g, i), expected, "{id} {min}");
                println!("OGTT124 {id} {min} {g} {i}");
            }
        }
    }

    fn meal124(id: &str, t: f64, food: Value) -> Value {
        json!({"subject":id,"elapsed_seconds":t,"daily_life":{"enabled":true,"meals":[food]}})
    }
    fn check124(x: &Value) -> f64 {
        let n = &x["daily_life"]["nutrition"]["nutrients"];
        let mut max = 0_f64;
        for p in [
            "/fat/residual_g",
            "/protein/residual_n_mmol",
            "/colon/residual_hexose_mmol",
        ] {
            max = max.max(n.pointer(p).unwrap().as_f64().unwrap().abs());
        }
        let b = &n["bile"];
        let total = b["initial_umol"].as_f64().unwrap();
        let bile_error = [
            "hepatic_umol",
            "gallbladder_umol",
            "duodenal_umol",
            "intestinal_umol",
            "retained_umol",
            "faecal_umol",
        ]
        .iter()
        .fold(total, |v, k| v - b[*k].as_f64().unwrap())
            + b["synthesized_umol"].as_f64().unwrap();
        assert!(bile_error.abs() < 1e-12, "bile inventory {bile_error}");
        max = max.max(bile_error.abs());
        for (key, b) in n["minerals"].as_object().unwrap() {
            let f = |k: &str| b[k].as_f64().unwrap();
            let balance = f("ingested") - f("gut_remaining") - f("absorbed") - f("to_stool");
            assert!(balance.abs() < 1e-12, "{key} {balance}");
            max = max.max(balance.abs());
        }
        for field in ["mass", "ion", "volume"] {
            max = max.max(
                x["conservation_bus"]["audit"][format!("max_{field}_balance_residual")]
                    .as_f64()
                    .unwrap(),
            );
        }
        max
    }

    #[test]
    fn unified_t2_t3_lymph() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let mut baseline = 0.;
            let mut prior = -1.;
            for obs in [0., 0.5, 0.9] {
                let mut q = meal124(
                    id,
                    0.,
                    json!({"minute":0,"carb_g":10,"protein_g":15,"fat_g":60,"sodium_mmol":0,"potassium_mmol":0}),
                );
                q["biliary_and_hepatic_detox"] = json!({"common_duct_obstruction":obs});
                let mut peak = 0.;
                let mut when = 0;
                let mut residual = 0_f64;
                for min in (0..=720).step_by(15) {
                    q["elapsed_seconds"] = json!(60 * min);
                    let x = step_json(&eng, &q.to_string()).unwrap();
                    let n = &x["daily_life"]["nutrition"]["nutrients"];
                    let tg = n["fat"]["delta_tg_mmol_l"].as_f64().unwrap();
                    if tg > peak {
                        peak = tg;
                        when = min;
                    }
                    residual = residual.max(check124(&x));
                    if min == 720 {
                        if obs == 0. {
                            baseline = peak;
                            assert!((180..=240).contains(&when));
                            assert!(n["bile"]["min_gallbladder_ml"].as_f64().unwrap() < 28.);
                            assert!(tg < peak);
                            let mut cyst = q.clone();
                            cyst["biliary_and_hepatic_detox"] = json!({"cystic_obstruction":1.});
                            let blocked = step_json(&eng, &cyst.to_string()).unwrap();
                            assert!(
                                blocked["daily_life"]["nutrition"]["nutrients"]["fat"]
                                    ["stool_fat_g"]
                                    .as_f64()
                                    .unwrap()
                                    > n["fat"]["stool_fat_g"].as_f64().unwrap()
                            );
                            assert!(check124(&blocked) < 1e-12);
                        }
                        let stool = n["fat"]["stool_fat_g"].as_f64().unwrap();
                        println!(
                            "LIP124 {}",
                            json!({"id":id,"obs":obs,"peak":peak,"minute":when,"residual":residual,
                            "cck":n["bile"]["peak_cck_pmol_l"],"gb":n["bile"]["min_gallbladder_ml"],
                            "bile":n["bile"]["duodenal_bile_acid_rel"],"stool":stool,"tg12":tg,
                            "blunting":1.-peak/baseline,"adipose":n["phase2a"]["lpl_adipose_tg_cleared_kg"]})
                        );
                        assert!(
                            peak > 0.
                                && stool > prior
                                && n["bile"]["peak_cck_pmol_l"].as_f64().unwrap() > 1.5
                        );
                        assert!(residual < 1e-12);
                        if obs == 0.9 {
                            assert!(stool > 42. && peak / baseline < 0.25);
                            assert!(n["bile"]["duodenal_bile_acid_rel"].as_f64().unwrap() < 0.15);
                            let r = &n["receipts"];
                            assert!(
                                r["emulsified_g"].as_f64().unwrap()
                                    < 0.25 * r["duodenal_fat_g"].as_f64().unwrap()
                            );
                        }
                        prior = stool;
                    }
                }
            }
        }
    }

    #[test]
    fn unified_t4_nitrogen() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let mut q = meal124(
                id,
                86399.999999,
                json!({"minute":0,"carb_g":10,"protein_g":60,"fat_g":0,"sodium_mmol":0,"potassium_mmol":0}),
            );
            // Identical mineral tracer keeps both arms on the same mixed grid.
            q["daily_life"]["meals"][0]["iron_mg"] = json!(1);
            let x = step_json(&eng, &q.to_string()).unwrap();
            let n = &x["daily_life"]["nutrition"]["nutrients"];
            let aa = n["phase2a"]["portal_aa_n_mmol"].as_f64().unwrap();
            let u = n["protein"]["urea_produced_mmol"].as_f64().unwrap();
            println!(
                "PRO124 {}",
                json!({"id":id,"aa":aa,"urea":u,"residual":check124(&x),"max_rate":n["protein"]["max_portal_n_mmol_min"]})
            );
            assert!(aa > 0. && (aa - 6. * u).abs() < 1e-12);
            assert_eq!(n["receipts"]["scfa_mmol"], 0.);
            assert_eq!(
                n["phase2a"]["splanchnic_urea_n_mmol"].as_f64().unwrap(),
                2. * u
            );
            assert!(check124(&x) < 1e-12);
            q["daily_life"]["meals"][0]["protein_g"] = json!(0);
            let y = step_json(&eng, &q.to_string()).unwrap();
            assert_eq!(
                y["daily_life"]["nutrition"]["nutrients"]["protein"]["urea_produced_mmol"],
                0.
            );
            q["elapsed_seconds"] = json!(2 * 3600);
            let control = sample(&step_json(&eng, &q.to_string()).unwrap());
            q["daily_life"]["meals"][0]["protein_g"] = json!(60);
            let fed = sample(&step_json(&eng, &q.to_string()).unwrap());
            println!(
                "AA124 {id} {} {} {} {}",
                control["insulin"],
                fed["insulin"],
                control["d"]["glucose_mg_dl"],
                fed["d"]["glucose_mg_dl"]
            );
        }
    }

    #[test]
    fn unified_t5_colon() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let mut q = meal124(
                id,
                86399.999999,
                json!({"minute":0,"carb_g":0,"protein_g":0,"fat_g":0,"fibre_g":30,"sodium_mmol":0,"potassium_mmol":0}),
            );
            let x = step_json(&eng, &q.to_string()).unwrap();
            let n = &x["daily_life"]["nutrition"]["nutrients"];
            println!(
                "FER124 {}",
                json!({"id":id,"colon":n["colon"],"delivered":n["receipts"]["scfa_mmol"],"residual":check124(&x)})
            );
            assert!(check124(&x) < 1e-12);
            let when = n["colon"]["dynamics"]["peak_min"].as_f64().unwrap();
            assert!((360. ..=720.).contains(&when));
            let c = &n["colon"];
            let portal = n["receipts"]["scfa_mmol"].as_f64().unwrap();
            assert!(c["scfa_first_3h_portal_mmol"].as_f64().unwrap() < 0.05 * portal);
            assert!((150. ..=200.).contains(&portal));
            assert!((18. ..=25.).contains(&c["dynamics"]["peak_mmol_h"].as_f64().unwrap()));
            assert!((22. ..=30.).contains(&c["colonocyte_butyrate_mmol"].as_f64().unwrap()));
            assert!((9. ..=12.).contains(&c["stool_fibre_g"].as_f64().unwrap()));
            let carbon = |k: &str| c[k].as_f64().unwrap();
            let products = 2. * carbon("acetate_mmol")
                + 3. * carbon("propionate_mmol")
                + 4. * carbon("butyrate_mmol")
                + carbon("unassigned_fermentation_carbon_mmol");
            assert!(
                (6. * c["dynamics"]["fermented_mmol"].as_f64().unwrap() - products).abs() < 1e-12
            );
            q["daily_life"]["meals"].as_array_mut().unwrap().push(json!({"minute":480,"carb_g":50,"fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0}));
            q["elapsed_seconds"] = json!(9 * 3600);
            let portal = |x: &Value| {
                x["daily_life"]["nutrition"]["absorbed"]["carbohydrate"]["portal_mg"]
                    .as_f64()
                    .unwrap()
            };
            let with = step_json(&eng, &q.to_string()).unwrap();
            q["microbiome_exchange"] = json!({"butyrate_activity":0.});
            let without = step_json(&eng, &q.to_string()).unwrap();
            println!("PYY124 {id} {} {}", portal(&with), portal(&without));
            assert!(portal(&with) < portal(&without));
        }
    }

    #[test]
    fn unified_t6_minerals() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let mut refs = vec![];
            for (stock, il6, vitd) in [(1., 0., 0.), (0., 0., 0.), (1., 1., 0.), (1., 0., 0.8)] {
                let mut q = meal124(
                    id,
                    86399.999999,
                    json!({"minute":0,"carb_g":10,"fat_g":0,"protein_g":0,
                    "sodium_mmol":4,"potassium_mmol":3,"chloride_mmol":2,"calcium_mmol":10,
                    "magnesium_mmol":6,"phosphate_mmol":12,"iron_mg":15}),
                );
                q["iron_v2"] = json!({"active":true,"initial_store_fraction":stock});
                q["iron_heme"] = json!({"inflammation_il6_load":il6});
                q["bone_mineral"] = json!({"vitamin_d_deficiency_severity":vitd});
                let x = step_json(&eng, &q.to_string()).unwrap();
                let a = &x["daily_life"]["nutrition"]["absorbed"];
                println!(
                    "MIN124 {}",
                    json!({"id":id,"stock":stock,"il6":il6,"vitd":vitd,"absorbed":a,
                    "hepcidin":x["iron_heme"]["hepcidin_ng_ml"],"d":x["bone_mineral"]["calcitriol_pg_ml"],"residual":check124(&x)})
                );
                assert!(check124(&x) < 1e-12);
                assert!(a["chloride_mmol"].as_f64().unwrap() <= 2.);
                refs.push([
                    a["iron_mg"].as_f64().unwrap(),
                    a["calcium_mmol"].as_f64().unwrap(),
                    a["phosphate_mmol"].as_f64().unwrap(),
                ]);
            }
            assert!(refs[1][0] > 2.2 * refs[0][0] && refs[2][0] < 0.35 * refs[0][0]);
            assert!(refs[3][1] < refs[0][1] && refs[3][2] < refs[0][2]);
            for mode in ["water_only", "none"] {
                let x = run(&eng, id, mode, 86400., &Value::Null);
                assert_eq!(x["iron_heme"]["iron_v2"]["absorbed_mg"], 0.);
            }
        }
    }

    #[test]
    fn unified_t7_duplicates() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            for conflict in [
                json!({"biliary_and_hepatic_detox":{"meal_fat_g":12}}),
                json!({"biliary_and_hepatic_detox":{"meal_protein_g":10}}),
                json!({"lymphatics":{"dietary_long_chain_fat_g":30}}),
                json!({"conservation_bus":{"maintenance_intake":"adaptive"}}),
                json!({"iron_v2":{"active":true,"basal_diet_mg_day":5}}),
                json!({"diet_fiber_g_day":10}),
            ] {
                let mut q = query(id, "standard", 60., &Value::Null);
                q.as_object_mut()
                    .unwrap()
                    .extend(conflict.as_object().unwrap().clone());
                let err = step_json(&eng, &q.to_string()).unwrap_err();
                assert!(err.contains("daily nutrition"), "{id} {conflict} {err}");
            }
        }
    }

    #[test]
    fn speed124b_quiet_previews_and_intake_edges() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let run_day = |t, cp: &Value| run(&eng, id, "standard", t, cp);
            let full = run_day(7.5 * 3600., &Value::Null);
            for cut in [300., 601.125, 899.999999, 900., 6157.125, 25167.25] {
                let a = run_day(cut, &Value::Null);
                let z = run_day(0., &a["life_checkpoint"]);
                let tail = run_day(7.5 * 3600. - cut, &z["life_checkpoint"]);
                for p in ["/life_checkpoint/stage1", "/life_checkpoint/iron_v2",
                          "/life_checkpoint/hematopoiesis", "/conservation_bus/snapshot/stocks"] {
                    assert!(a.pointer(p).is_some(), "{p}");
                    assert!(a.pointer(p) == z.pointer(p), "zero {id} {cut} {p}");
                    assert!(tail.pointer(p) == full.pointer(p), "tail {id} {cut} {p}");
                }
                let flow = |x: &Value| x["conservation_bus"]["urine_ml"].as_f64().unwrap();
                let error = flow(&a) + flow(&tail) - flow(&full);
                println!("QUIET {id} {cut} {} urine_error_ml={error}",
                    a["life_checkpoint"]["stage1"]["anchor"]["elapsed_us"]);
                assert!(error.abs() < 1e-12 && flow(&z) == 0.);
                if cut == 601.125 {
                    assert_eq!(a["life_checkpoint"]["stage1"]["anchor"]["elapsed_us"], 600_000_000);
                }
            }
            for minute in [0, 12] {
                let mut q = query(id, "custom", 601.125, &Value::Null);
                q["daily_life"]["drinks"] = json!([{"minute":minute,"duration_min":10,"water_ml":200}]);
                let a = step_json(&eng, &q.to_string()).unwrap();
                assert_eq!(a["life_checkpoint"]["stage1"]["anchor"]["elapsed_us"], 600_000_000);
            }
        }
    }

    #[test]
    fn speed124b_quiet_collections_are_monotone_at_refinement() {
        let eng = engine();
        // Adjacent integer microseconds where a preview-length based
        // controller used to change the already delivered urine volume.
        for (id, cuts) in [
            ("female_ref", [345504924_u64, 691009848, 787356095]),
            ("male_ref", [399397608, 798795216, 871385223]),
        ] {
            for cut in cuts {
                let amount = |t: u64| run(&eng, id, "standard", t as f64 / 1e6, &Value::Null)
                    ["conservation_bus"]["urine_ml"].as_f64().unwrap();
                let change = amount(cut) - amount(cut - 1);
                println!("CONTINUITY {id} {cut} {change}");
                assert!(change >= 0. && change < 1e-6);
            }
        }
    }

    #[test]
    fn unified_t8_split() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let q = |t: f64, cp: &Value| {
                let mut q = query(id, "standard", t, cp);
                if cp.is_null() {
                    // First labelled bolus at t=0. The early split therefore
                    // cuts an actual transfer instead of an empty stomach.
                    q["daily_life"] = json!({"enabled":true,"meals":[
                        {"minute":0,"carb_g":50,"protein_g":22,"fat_g":18,"sodium_mmol":40,
                         "potassium_mmol":30,"chloride_mmol":55,"calcium_mmol":6,"phosphate_mmol":9,
                         "iron_mg":4,"magnesium_mmol":3,"water_ml":150,"fibre_g":8},
                        {"minute":480,"carb_g":80,"protein_g":35,"fat_g":23,"sodium_mmol":50,
                         "potassium_mmol":32,"fibre_g":10}],
                         "drinks":[{"minute":0,"duration_min":10,"water_ml":200}]});
                }
                step_json(&eng, &q.to_string()).unwrap()
            };
            let full = q(86400., &Value::Null);
            let mut altered = query(id, "", 0., &full["life_checkpoint"]);
            altered["biliary_and_hepatic_detox"] = json!({"common_duct_obstruction":0.9});
            assert!(step_json(&eng, &altered.to_string())
                .unwrap_err()
                .contains("cannot replay daily nutrition"));
            for cut in [427.5, 427.53125, 1.85 * 3600., 3.35 * 3600., 9.12 * 3600.] {
                let a = q(cut, &Value::Null);
                assert!(
                    a["daily_life"]["nutrition"]["nutrients"]["receipts"]["duodenal_fat_g"]
                        .as_f64()
                        .unwrap()
                        > 0.
                );
                let read = q(0., &a["life_checkpoint"]);
                let tail = q(86400. - cut, &read["life_checkpoint"]);
                for p in [
                    "/daily_life",
                    "/conservation_bus/snapshot/stocks",
                    "/life_checkpoint/stage1",
                    "/life_checkpoint/iron_v2",
                    "/lymphatics/dietary_transit",
                    "/biliary_and_hepatic_detox/dietary_cycle",
                    "/microbiome_exchange/dietary_colon",
                ] {
                    assert!(
                        a.pointer(p).unwrap() == read.pointer(p).unwrap(),
                        "zero {id} {cut} {p}"
                    );
                    assert!(
                        tail.pointer(p).unwrap() == full.pointer(p).unwrap(),
                        "tail {id} {cut} {p}"
                    );
                }
                println!("SPL124 {id} {cut} {}", check124(&tail));
                assert!(check124(&tail) < 1e-12);
            }
        }
    }
    #[test]
    fn unified_t8_multiday() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            for day in [1., 2., 3.] {
                let x = run(&eng, id, "standard", day * 86400., &Value::Null);
                let max = check124(&x);
                println!("DAY124 {id} {day} {max}");
                assert!(max < 1e-12, "{id} {day} {max}");
            }
        }
    }
    // Same time, salts, minerals, fluid and fibre as Standard. Only the
    // three macronutrients vary. Quantities round to whole grams per meal.
    fn ration(id: &str, kind: &str) -> Value {
        let request: LivingBodyRequest =
            serde_json::from_value(query(id, "standard", 0., &Value::Null)).unwrap();
        let mut p = Plan::resolve(request.daily_life.as_ref().unwrap(), &request, id == "male_ref")
            .unwrap().unwrap();
        let scale = 1. - 400. / p.meals.iter().map(|m| m.kcal()).sum::<f64>();
        for (j,m) in p.meals.iter_mut().enumerate() {
            match kind {
                "maintenance" => {}
                "restriction" => {
                    for g in [&mut m.carb_g, &mut m.protein_g, &mut m.fat_g] {
                        *g = (*g as f64 * scale).round() as u16;
                    }
                }
                "low_fat" => {
                    m.carb_g = m.carb_g.div_ceil(2);
                    m.protein_g = m.protein_g.div_ceil(2);
                    m.fat_g = 2;
                }
                "surplus" => m.carb_g += [28,35,37][j],
                _ => unreachable!(),
            }
        }
        json!({"enabled":true, "nutrition":"custom", "meals":p.meals, "drinks":p.drinks})
    }

    fn course(e: &ResearchEngine, id: &str, kind: &str, days: f64, cp: &Value) -> Value {
        let mut q = json!({"subject":id, "horizon_days":days, "emit_checkpoint":true});
        if cp.is_null() {
            q["daily_life"] = ration(id,kind);
        } else {
            q["checkpoint"] = cp.clone();
        }
        let v = step_json(e,&q.to_string()).unwrap_or_else(|err| panic!("{id} {kind} {days} {err}"));
        let bus = &v["conservation_bus"];
        let energy = &v["daily_life"]["nutrition"]["energy"];
        let stock = &bus["snapshot"]["stocks"];
        let n = &bus["nitrogen_balance"];
        let mut residual = 0_f64;
        for field in ["max_mass_balance_residual","max_volume_balance_residual","max_ion_balance_residual"] {
            residual = residual.max(bus["audit"][field].as_f64().unwrap().abs());
        }
        for field in ["max_n_residual_mmol","max_c6_residual_mmol"] {
            residual = residual.max(n[field].as_f64().unwrap().abs());
        }
        println!("DIET126 {}",json!({"id":id, "arm":kind, "days":days, "fresh":cp.is_null(),
            "mass":bus["body_composition"], "energy":energy, "residual":residual,
            "muscle":stock["muscle_glycogen_mmol"], "liver":stock["liver_glycogen_mmol"],
            "fat_change":stock["adipose_tg_delta_kg"], "protein_change":stock["muscle_protein_delta_kg"],
            "bun":n["bun_mg_dl"], "glucose":bus["snapshot"]["derived"]["glucose_mg_dl"]}));
        assert!(residual < 1e-12);
        assert!(stock["muscle_glycogen_mmol"].as_f64().unwrap() >= 0.);
        assert!(bus["body_composition"]["cum_lipolysis_kg"].as_f64().unwrap() >= 0.);
        v
    }

    #[test]
    fn chronic_diet_mixed_balance() {
        let eng = engine();
        for id in ["female_ref","male_ref"] {
            let change = |r: &Value| r["conservation_bus"]["snapshot"]["stocks"]
                ["adipose_tg_delta_kg"].as_f64().unwrap();
            let maintenance = course(&eng,id,"maintenance",365.,&Value::Null);
            let month = course(&eng,id,"restriction",30.,&Value::Null);
            let deficit = course(&eng,id,"restriction",365.,&Value::Null);
            let surplus = course(&eng,id,"surplus",365.,&Value::Null);
            assert!(change(&maintenance).abs() < 0.25);
            // Early mobilization versus prescribed restriction. Over a year
            // compare with actual energy debt after expenditure adapts.
            assert!(change(&month) < -0.5 * 30. * 400. / 9000.);
            let other = |r: &Value| r["daily_life"]["nutrition"]["energy"]
                ["other_energy_change_kcal"].as_f64().unwrap();
            let stored = |r: &Value| {
                let bus = &r["conservation_bus"];
                let x = &bus["snapshot"]["stocks"];
                let aa = bus["nitrogen_balance"]["amino_acid_ecf_mmol"].as_f64().unwrap();
                let cm = x["chylomicron_tg_plasma_delta_mmol"].as_f64().unwrap();
                9000. * change(r) + cm * crate::lipoprotein_tg::G_PER_MMOL * 9.
                    + 4000. * (x["muscle_protein_delta_kg"].as_f64().unwrap()
                        + aa / crate::conservation_bus::PROTEIN_N)
            };
            let debt = other(&month) - other(&deficit);
            let residual = debt - (stored(&month) - stored(&deficit));
            println!("P3_KCAL {id} d30-365 debt={debt} residual={residual}");
            assert!(residual.abs() < 1e-6, "{id} {residual} kcal");
            assert!(debt > 0. && 9000. * (change(&month) - change(&deficit)) > 0.9 * debt);
            assert!(deficit["conservation_bus"]["snapshot"]["stocks"]["muscle_protein_delta_kg"]
                .as_f64().unwrap() < 0.);
            assert!(change(&surplus) > 0.);
            assert!(surplus["conservation_bus"]["snapshot"]["stocks"]["liver_glycogen_mmol"]
                .as_f64().unwrap() <= 2. * crate::bus_metabolism_acidbase::LIVER0);
            let energy = |r: &Value| r["daily_life"]["nutrition"]["energy"].clone();
            assert!(energy(&deficit)["mixed_diet"]["adaptation_kcal_day"].as_f64().unwrap() < 0.);
            assert!(energy(&surplus)["mixed_diet"]["dnl_kg"].as_f64().unwrap()
                > energy(&maintenance)["mixed_diet"]["dnl_kg"].as_f64().unwrap());
        }
    }

    #[test]
    fn chronic_diet_low_fat_depleted_muscle_and_replay() {
        let eng = engine();
        for id in ["female_ref","male_ref"] {
            let run = |days, cp: &Value| course(&eng,id,"low_fat",days,cp);
            let full = run(90., &Value::Null);
            let early = run(84., &Value::Null);
            let edge = run(1., &early["life_checkpoint"]);
            let partial = run(0.015625, &edge["life_checkpoint"]);
            let zero = run(0., &partial["life_checkpoint"]);
            same_projection(&partial,&zero);
            let resumed = run(4.984375, &zero["life_checkpoint"]);
            same_projection(&full,&resumed);
        }
    }

    #[test]
    fn chronic_diet_extreme_has_finite_energy_reserves() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            // A year at 6 g fat/day with half the usual protein and
            // carbohydrate cannot be funded from these initial stores.
            let q = json!({"subject":id,"horizon_days":365.,"daily_life":ration(id,"low_fat")});
            let err = step_json(&eng,&q.to_string()).err().expect("finite TG donor");
            println!("P3_RESERVE {id} {err}");
            assert_eq!(err, "mixed diet exceeds represented endogenous energy reserve");
        }
    }

    #[test]
    fn chronic_diet_first_fed_window_is_composition_independent() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let meal = |protein: Value, fat: Value, fibre: f64| json!({
                "subject":id, "elapsed_seconds":86400., "emit_checkpoint":true,
                "daily_life":{"enabled":true, "nutrition":"custom","drinks":[],
                    "meals":[{"minute":0,"carb_g":75,"protein_g":protein,"fat_g":fat,
                        "fibre_g":fibre,"sodium_mmol":0,"potassium_mmol":0,"water_ml":300.}]}});
            // The public fields are integer grams. Reject fractional doses
            // rather than silently rounding them to the glucose-only arm.
            for q in [meal(json!(1e-9),json!(0),0.),meal(json!(0),json!(1e-9),0.)] {
                assert!(serde_json::from_value::<LivingBodyRequest>(q).is_err());
            }
            let measure = |v:&Value| {
                let e = &v["daily_life"]["nutrition"]["energy"];
                let tg = v["conservation_bus"]["snapshot"]["stocks"]["adipose_tg_delta_kg"]
                    .as_f64().unwrap();
                (tg, e["expenditure_kcal"].as_f64().unwrap())
            };
            let mut control = None;
            for (protein, fat, fibre) in [(0,0,0.),(1,0,0.),(0,1,0.),(0,0,25.)] {
                let input = meal(json!(protein),json!(fat),fibre);
                let read = |t:f64,old:&Value| {
                    let mut q = if old.is_null() {input.clone()} else {
                        json!({"subject":id,"emit_checkpoint":true,"checkpoint":old["life_checkpoint"]})
                    };
                    q["elapsed_seconds"] = json!(t);
                    step_json(&eng,&q.to_string()).unwrap()
                };
                let full = read(86400., &Value::Null);
                let cut = read(14399.875, &Value::Null);
                let edge = read(0.125, &cut);
                same_projection(&edge, &read(14400.,&Value::Null));
                let energy = |v:&Value| v["daily_life"]["nutrition"]["energy"].clone();
                assert!(energy(&edge)["mixed_diet"].is_null());
                let after = read(0.125, &edge);
                assert!(energy(&after)["mixed_diet"].is_object());
                let fast = read(32400., &after);
                assert_eq!(fast["daily_life"]["nutrition"]["phase"],"fasting");
                let zero = read(0., &fast);
                same_projection(&fast,&zero);
                same_projection(&full,&read(39599.875, &zero));
                let (tg, spent) = measure(&full);
                let prop = energy(&full)["propionate_glucose_kcal"].as_f64().unwrap();
                println!("P3_EDGE {id} protein={protein} fat={fat} fibre={fibre} tg={tg} spent={spent} prop={prop}");
                let c6 = full["daily_life"]["nutrition"]["nutrients"]["colon"]
                    ["propionate_gng_c6_mmol"].as_f64().unwrap();
                assert_eq!(prop, c6 * 0.18016 * 4.);
                if fibre == 0. {
                    assert_eq!(prop,0.);
                    let (tg0, spent0) = *control.get_or_insert((tg, spent));
                    // A single gram cannot move the day between a basal
                    // tracer and a whole-body energy budget.
                    assert!((spent-spent0).abs() < 9.);
                    assert!((tg-tg0).abs() < 0.003);
                } else {
                    assert!(prop > 0.);
                }
            }
        }
    }

    #[test]
    fn chronic_diet_glucose_only() {
        let eng = engine();
        for id in ["female_ref","male_ref"] {
            for wet in [false,true] {
                for min in [0,5,15,30,60,90,120,180,240] {
                    let mut q = json!({"subject":id,"elapsed_seconds":min*60,
                        "daily_life":{"enabled":true,"meals":[{"minute":0,"carb_g":75,
                            "fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0}]}});
                    if wet {
                        q["daily_life"]["meals"][0]["water_ml"]=json!(300.);
                        q["daily_life"]["meals"][0]["fibre_g"]=json!(0.);
                        q["daily_life"]["nutrition"]=json!("custom");
                        q["daily_life"]["drinks"]=json!([]);
                        q["elapsed_seconds"]=json!(min as f64 * 60.);
                    }
                    let v = step_json(&eng,&q.to_string()).unwrap();
                    let b = &v["conservation_bus"]["snapshot"];
                    let g = b["derived"]["glucose_mg_dl"].as_f64().unwrap();
                    let i = b["stocks"]["insulin_plasma_pmol"].as_f64().unwrap()
                        / b["stocks"]["plasma_volume_l"].as_f64().unwrap();
                    println!("P3BITS {id} {wet} {min} {} {}",g.to_bits(),i.to_bits());
                    assert!(v["daily_life"]["nutrition"]["energy"]["mixed_diet"].is_null());
                }
            }
        }
    }

    fn query(subject: &str, mode: &str, sec: f64, cp: &Value) -> Value {
        let mut q = json!({"subject":subject,"elapsed_seconds":sec,"emit_checkpoint":true,
                         "checkpoint":cp,"report_renal_interval":true});
        if cp.is_null() {
            q["daily_life"] = json!({"enabled":true,"nutrition":mode});
        }
        q
    }
    fn run(e: &ResearchEngine, subject: &str, mode: &str, sec: f64, cp: &Value) -> Value {
        step_json(e, &query(subject, mode, sec, cp).to_string()).unwrap()
    }
    fn sample(r: &Value) -> Value {
        let b = &r["conservation_bus"];
        let s = &b["snapshot"]["stocks"];
        let d = &b["snapshot"]["derived"];
        let pv = s["plasma_volume_l"].as_f64().unwrap();
        let ecf = pv
            + s["interstitial_volume_l"].as_f64().unwrap()
            + s["extravascular_lung_water_l"].as_f64().unwrap();
        json!({"s":s,"d":d,"ecf":ecf,"insulin":s["insulin_plasma_pmol"].as_f64().unwrap()/pv,
            "renal":r["renal_interval"],"audit":b["audit"],"nutrition":r["daily_life"]["nutrition"]})
    }
    #[test]
    fn stage124_three_meals() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let zero = run(&eng, id, "water_only", 86400., &Value::Null);
            let control = &zero["conservation_bus"];
            assert_eq!(control["nitrogen_balance"]["cum_diet_n_mmol"], 0.);
            assert_eq!(control["body_composition"]["cum_diet_tg_kg"], 0.);
            assert_eq!(control["body_composition"]["adaptive_bmr_factor"],
                zero["circadian_endocrine"]["bmr_fold"]);
            for k in ["ca", "po4", "mg"] {
                assert_eq!(control["mineral_course"]["absorbed_mmol"][k], 0.);
            }
            let day = run(&eng, id, "standard", 86400., &Value::Null);
            let food = &day["daily_life"]["nutrition"];
            let x = &food["nutrients"];
            let b = &day["conservation_bus"];
            let positive = |v: &Value| {
                let n = v.as_f64().unwrap();
                assert!(n > 0.);
                n
            };
            assert_eq!(food["meals"].as_array().unwrap().len(), 3);
            let fat = positive(&x["phase2a"]["lpl_adipose_tg_cleared_kg"]);
            let aa = positive(&x["phase2a"]["portal_aa_n_mmol"]);
            let urea = positive(&x["phase2a"]["splanchnic_urea_n_mmol"]);
            let scfa = positive(&x["receipts"]["scfa_mmol"]);
            assert!((positive(&b["body_composition"]["cum_diet_tg_kg"]) - fat).abs() < 1e-12);
            assert!((positive(&b["nitrogen_balance"]["cum_diet_n_mmol"]) - (aa + urea)).abs() < 1e-12);
            assert!(positive(&b["nitrogen_balance"]["cum_formed_urea_mmol"]) >= urea / 2.);
            let minerals = &b["mineral_course"]["absorbed_mmol"];
            for (key, ion) in [("calcium_mmol","ca"), ("phosphate_mmol","po4"), ("magnesium_mmol","mg")] {
                assert_eq!(positive(&food["absorbed"][key]), positive(&minerals[ion]));
            }
            let fe = positive(&food["absorbed"]["iron_mg"]);
            assert_eq!(day["iron_heme"]["iron_v2"]["daily_absorption"][0], fe);
            let err = check124(&day);
            assert!(err < 1e-12);
            println!("MEALS124 {id} fat_kg={fat} aa_n={aa} first_pass_urea={} scfa={scfa} fe={fe} minerals={minerals} err={err:e}", urea/2.);
        }
    }

    #[test]
    fn future_events_keep_living_day123() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let mut q = json!({"subject":id,"horizon_days":1});
            let call = |v: &Value| crate::living_body::step_string(&e, &v.to_string()).unwrap();
            let control = call(&q);
            for key in ["mi_events","stroke_events"] {
                q[key] = json!([{"day":10}]);
                let actual = call(&q);
                if control != actual {
                    let a: Value = serde_json::from_str(&control).unwrap();
                    let b: Value = serde_json::from_str(&actual).unwrap();
                    panic!("{id} {key} changed {:?}", a.as_object().unwrap().keys()
                        .filter(|k| a[*k] != b[*k]).collect::<Vec<_>>());
                }
                q.as_object_mut().unwrap().remove(key);
            }
        }
    }

    #[test]
    fn daily_seal_stays_external123b() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let first = run(&e, id, "standard", 46311.375, &Value::Null);
            let mut cp = first["life_checkpoint"].clone();
            let saved = &mut cp["stage1"];
            assert!(saved["protocol"].as_str().unwrap().contains("fluid_closure_v1"));
            let digest = &mut saved["fluid_closure"]["digest"];
            assert_eq!(digest.as_str().unwrap().len(), 64);
            *digest = json!("");
            for duration in [0., 86400.] {
                let raw = query(id, "standard", duration, &cp).to_string();
                assert!(step_json(&e, &raw).unwrap_err().contains("fluid_closure"));
            }
        }
    }

    #[test]
    fn combined_living_day123() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let call = |hours: f64, cp: &Value| {
                let mut q = query(id, "standard", hours * 3600., cp);
                if cp.is_null() {
                    q["systemic_homeostasis_t2"] = json!({"heat_loss":{"enabled":true,
                        "history":[{"start_min":0,"duration_min":540,"air_temp_c":38.}]}});
                }
                step_json(&e, &q.to_string()).unwrap()
            };
            let asleep = call(7., &Value::Null);
            let awake = call(9., &Value::Null);
            let whole = call(48., &Value::Null);
            let n = |x: &Value, k: &str| x[k].as_f64().unwrap_or_else(|| panic!("missing {k}"));
            for x in [&asleep,&awake,&whole] {
                let food = &x["daily_life"]["nutrition"];
                let fluid = &x["conservation_bus"]["fluid_closure"];
                println!("COMBINED123 {id} {} {fluid} {}",food["phase"],x["cellular_bioenergetics"]);
                assert_eq!(food["net_extrarenal_water_loss_ml"],0.);
                assert!(n(fluid,"water_closure_residual_l").abs() < 1e-12);
                assert!(n(fluid,"cum_insensible_ml") > 0.);
                let balance = n(&food["absorbed"],"water_ml") + n(fluid,"cum_thirst_absorbed_ml")
                    - n(fluid,"cum_insensible_ml") - n(fluid,"cum_sweat_water_ml") - n(&x["renal_interval"],"water_ml");
                assert!((balance/1000.-n(&x["conservation_bus"]["audit"]["boundary"],"water_l")).abs()<1e-12);
            }
            assert_eq!(asleep["conservation_bus"]["fluid_closure"]["thirst_bout_count"],0);
            assert!(n(&awake["conservation_bus"]["fluid_closure"],"thirst_bout_count") > 0.);
            assert!(n(&whole["conservation_bus"]["fluid_closure"],"cum_sweat_water_ml") > 0.);
            assert_eq!(whole["daily_life"]["nutrition"]["meal_events"].as_array().unwrap().len(),6);
            for k in ["atp_mm","ampk","mtorc1"] {
                assert_ne!(n(&asleep["cellular_bioenergetics"],k),n(&awake["cellular_bioenergetics"],k));
            }
            let cut = 27907.375/3600.;
            let prefix = call(cut,&Value::Null);
            let read = call(0.,&prefix["life_checkpoint"]);
            assert!(prefix["life_checkpoint"]["stage1"] == read["life_checkpoint"]["stage1"]);
            let split = call(48.-cut,&read["life_checkpoint"]);
            for path in ["/life_checkpoint/stage1","/daily_life/nutrition","/cellular_bioenergetics"] {
                assert!(whole.pointer(path).unwrap() == split.pointer(path).unwrap(),"{id} {path}");
            }
        }
    }

    #[test]
    fn single_owner123() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            for cfg in [json!({"diet_na_mmol_day":1.}), json!({"diet_k_mmol_day":1.}),
                        json!({"water_access":"restricted"}), json!({"enabled":false}),json!({})] {
                let mut q = query(id,"standard",86400.,&Value::Null);
                q["conservation_bus"] = json!({"fluid_closure":cfg});
                let r = step_json(&e, &q.to_string());
                if cfg.get("enabled").is_some() || cfg == json!({}) {
                    let x=r.unwrap();
                    assert_eq!(x["daily_life"]["nutrition"]["net_extrarenal_water_loss_ml"],
                        if cfg == json!({}) {0.} else {700.});
                } else {
                    assert!(r.is_err());
                }
            }
        }
    }

    #[test]
    fn daily_nutrition_water_window_matches_original_knots() {
        for id in ["female_ref", "male_ref"] {
            let req: LivingBodyRequest = serde_json::from_value(json!({
                "subject":id, "horizon_days":3650,
                "daily_life":{"enabled":true,"nutrition":"standard"}
            })).unwrap();
            let clock = Clock::resolve(&req, id).unwrap().unwrap();
            let plan = clock.intake(&req, id, 1., 1., 3650 * DAY_US).unwrap().unwrap();
            assert_eq!(plan.ledger.events.len(), 10950);
            let mut water = Water::default();
            let mut early = None;
            for n in 0..(5 * DAY_US / HALF) {
                let t = n * HALF;
                let rate = plan.drinks.borrow().rate(t);
                let expected = water.advance(rate, 0.125);
                let actual = plan.water(t + HALF / 4);
                assert_eq!(actual.swallowed.to_bits(), expected.swallowed.to_bits());
                assert_eq!(actual.gut.to_bits(), expected.gut.to_bits());
                if n == 1200 { early = Some(expected); }
                water = water.advance(rate, 0.5);
            }
            assert!(plan.drinks.borrow().points.len() <= 121);
            let replay = plan.water(1200 * HALF + HALF / 4);
            assert_eq!(replay.gut.to_bits(), early.unwrap().gut.to_bits());
            assert!(replay.swallowed > 0.);
            let d = plan.drinks.borrow();
            println!("{id} 10y schedule allocated bytes meals={} drinks={} edges={}",
                plan.ledger.events.capacity() * std::mem::size_of::<(u64, Meal)>(),
                d.events.capacity() * std::mem::size_of::<(u64, u64, f64)>(),
                plan.edges.capacity() * std::mem::size_of::<u64>());
        }
    }

    #[test]
    fn daily_nutrition_inventory() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            for mode in ["standard", "water_only", "no_water", "none"] {
                for sec in [0., 27000., 30600., 50400., 72000., 86400., 172800., 259200.] {
                    let q = query(id, mode, sec, &Value::Null);
                    let x = step_json(&eng, &q.to_string()).unwrap();
                    println!(
                        "DAY122 {}",
                        json!({"subject":id,"mode":mode,"sec":sec,"row":sample(&x)})
                    );
                    if mode == "no_water" {
                        let food = &x["daily_life"]["nutrition"]["ingested"];
                        assert_eq!(food["water_ml"], 0.);
                        if sec >= 86400. {
                            assert!(food["kcal"].as_f64().unwrap() > 0.);
                            assert!(
                                x["conservation_bus"]["audit"]["boundary"]["water_l"]
                                    .as_f64()
                                    .unwrap()
                                    < 0.
                            );
                        }
                    }
                    let a = &x["conservation_bus"]["audit"];
                    for k in ["mass", "volume", "ion"] {
                        assert!(a[format!("max_{k}_balance_residual")].as_f64().unwrap() < 1e-12);
                    }
                    for k in ["water_ml", "sodium_mmol", "potassium_mmol"] {
                        assert_eq!(x["renal_interval"][format!("maintenance_{k}")], 0.);
                    }
                }
            }
        }
    }

    #[test]
    fn daily_nutrition_trajectory() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let before = sample(&run(&eng, id, "none", 0., &Value::Null));
            for mode in ["standard", "water_only", "none"] {
                let mut prior = before.clone();
                let mut cp = Value::Null;
                let mut min_g = f64::INFINITY;
                let mut max_g = 0_f64;
                let mut min_i = f64::INFINITY;
                let mut max_i = 0_f64;
                let n = |q: &Value, k: &str| q.pointer(k).unwrap().as_f64().unwrap();
                for hour in 1..=72 {
                    let r = run(&eng, id, mode, 3600., &cp);
                    cp = r["life_checkpoint"].clone();
                    let z = sample(&r);
                    let g = n(&z, "/d/glucose_mg_dl");
                    let i = n(&z, "/insulin");
                    min_g = min_g.min(g);
                    max_g = max_g.max(g);
                    min_i = min_i.min(i);
                    max_i = max_i.max(i);
                    let energy = &z["nutrition"]["energy"];
                    let amount = |k: &str| energy[k].as_f64().unwrap();
                    assert!(
                        (amount("available_food_kcal")
                            - amount("expenditure_kcal")
                            - amount("glucose_and_glycogen_change_kcal")
                            - amount("other_energy_change_kcal"))
                        .abs()
                            < 1e-12
                    );
                    if hour % 24 == 0 {
                        let whole = run(&eng, id, mode, hour as f64 * 3600., &Value::Null);
                        assert_eq!(
                            r["conservation_bus"]["snapshot"]["stocks"],
                            whole["conservation_bus"]["snapshot"]["stocks"],
                            "{id} {mode} {hour}"
                        );
                        assert_eq!(r["daily_life"], whole["daily_life"]);
                        let delta = |k: &str| n(&z, k) - n(&prior, k);
                        if mode == "standard" {
                            assert!(z["nutrition"]["ingested"]["kcal"].as_f64().unwrap() > 0.);
                            assert!(n(&z, "/d/ketone_mmol_l") < n(&before, "/d/ketone_mmol_l"));
                            assert!(
                                n(&z, "/s/liver_glycogen_mmol")
                                    > n(&before, "/s/liver_glycogen_mmol")
                            );
                        } else {
                            assert_eq!(z["nutrition"]["ingested"]["kcal"], 0.);
                            assert!(delta("/s/liver_glycogen_mmol") < 0.);
                            assert!(delta("/d/ketone_mmol_l") > 0.);
                            assert!(delta("/nutrition/energy/reserve_upper_bound_kcal") < 0.);
                            if mode == "none" {
                                assert_eq!(z["nutrition"]["ingested"]["water_ml"], 0.);
                                assert!(
                                    delta("/d/serum_na_mmol_l") > 0.
                                        && delta("/d/plasma_osmolality_mosm_kg") > 0.
                                );
                                assert!(delta("/s/plasma_volume_l") < 0.);
                                assert!(n(&z, "/s/hco3_ecf_mmol") < n(&before, "/s/hco3_ecf_mmol"));
                                assert!(n(&z, "/nutrition/hydration/avp_drive") > 0.);
                                assert!(
                                    n(&z, "/d/urine_flow_ml_min")
                                        < n(&before, "/d/urine_flow_ml_min")
                                );
                            } else {
                                assert!(
                                    z["nutrition"]["ingested"]["water_ml"].as_f64().unwrap() > 0.
                                );
                                assert!(n(&z, "/d/arterial_ph") < n(&before, "/d/arterial_ph"));
                            }
                        }
                        prior = z.clone();
                    }
                    println!(
                        "HOUR122 {}",
                        json!({"id":id,"mode":mode,"hour":hour,"glucose":g,"insulin":i,
                        "ketone":z["d"]["ketone_mmol_l"],"sodium":z["d"]["serum_na_mmol_l"],
                        "osm":z["d"]["plasma_osmolality_mosm_kg"],"ecf":z["ecf"],"liver":z["s"]["liver_glycogen_mmol"]})
                    );
                }
                println!("RANGE122 {id} {mode} glucose {min_g} {max_g} insulin {min_i} {max_i}");
                if mode == "standard" {
                    assert!(
                        min_g < n(&before, "/d/glucose_mg_dl")
                            && max_g > n(&before, "/d/glucose_mg_dl")
                    );
                    assert!(min_i < n(&before, "/insulin") && max_i > n(&before, "/insulin"));
                }
            }
        }
    }

    #[test]
    fn daily_nutrition_choices() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let mut q = query(id, "standard", 86400., &Value::Null);
            q["daily_life"] = json!({"enabled":true});
            let standard = step_json(&eng, &q.to_string()).unwrap();
            assert_eq!(standard["daily_life"]["nutrition"]["mode"], "standard");
            assert_eq!(
                standard["conservation_bus"]["snapshot"],
                run(&eng, id, "standard", 86400., &Value::Null)["conservation_bus"]["snapshot"]
            );
            for missing in ["stage1", "daily_clock"] {
                let mut broken = standard["life_checkpoint"].clone();
                broken.as_object_mut().unwrap().remove(missing);
                assert!(step_json(&eng, &query(id, "", 0., &broken).to_string()).is_err());
            }
            let mut custom = json!({"enabled":true,"start_hour":7,"meals":[
                {"minute":450,"carb_g":50,"fat_g":20,"protein_g":20,"sodium_mmol":22,"potassium_mmol":14}],
                "drinks":[{"minute":450,"water_ml":250,"duration_min":10}]});
            q["daily_life"] = custom.clone();
            q["elapsed_seconds"] = json!(1799.875);
            let before = step_json(&eng, &q.to_string()).unwrap();
            assert_eq!(before["daily_life"]["nutrition"]["ingested"]["kcal"], 0.);
            q["elapsed_seconds"] = json!(2100.);
            let during = step_json(&eng, &q.to_string()).unwrap();
            let n = &during["daily_life"]["nutrition"];
            assert_eq!(n["ingested"]["kcal"], 460.);
            assert_eq!(n["ingested"]["water_ml"], 125.);
            assert!(n["gut"]["water_ml"].as_f64().unwrap() > 0.);
            let split = run(&eng, id, "", 300.125, &before["life_checkpoint"]);
            assert_eq!(
                split["conservation_bus"]["snapshot"],
                during["conservation_bus"]["snapshot"]
            );
            assert_eq!(split["daily_life"], during["daily_life"]);
            custom["drinks"][0]["water_ml"] = json!(251);
            q["checkpoint"] = during["life_checkpoint"].clone();
            q["daily_life"] = custom;
            assert!(step_json(&eng, &q.to_string()).is_err());
            for bad in [
                json!({"enabled":true,"nutrition":"none","drinks":[]}),
                json!({"enabled":true,"meals":[{"minute":0,"carb_g":0,"fat_g":10,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0}]}),
                json!({"enabled":true,"drinks":[{"minute":1438,"duration_min":5,"water_ml":275}]}),
            ] {
                assert!(step_json(
                    &eng,
                    &json!({"subject":id,"daily_life":bad,"elapsed_seconds":120}).to_string()
                )
                .is_err());
            }
            let manual = json!({"subject":id,"elapsed_seconds":3600,
                "conservation_bus":{"maintenance_intake":"adaptive"},"daily_life":{"enabled":true}});
            assert_eq!(
                step_json(&eng, &manual.to_string()).unwrap()["daily_life"]["nutrition"]["mode"],
                "activity_only"
            );
            let mut conflict = manual;
            conflict["daily_life"]["nutrition"] = json!("standard");
            assert!(step_json(&eng, &conflict.to_string()).is_err());
        }
    }
    #[test]
    fn daily_nutrition_replay() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            for mode in ["standard", "water_only", "no_water", "none"] {
                let mut last = 0.;
                let mut cp = Value::Null;
                for sec in [
                    25761.125, 27907.375, 86400., 95399.875, 95400., 95400.125, 151032.125, 259200.,
                ] {
                    let leg = run(&eng, id, mode, sec - last, &cp);
                    let read = run(&eng, id, mode, 0., &leg["life_checkpoint"]);
                    let whole = run(&eng, id, mode, sec, &Value::Null);
                    for (kind, x) in [("zero", &read), ("split", &whole)] {
                        for path in [
                            "/conservation_bus/snapshot/stocks",
                            "/daily_life/nutrition",
                            "/life_checkpoint/stage1",
                        ] {
                            assert_eq!(
                                leg.pointer(path).unwrap(),
                                x.pointer(path).unwrap(),
                                "{id} {mode} {sec} {kind} {path}"
                            );
                        }
                    }
                    assert_eq!(read["conservation_bus"]["urine_ml"], 0.);
                    cp = read["life_checkpoint"].clone();
                    last = sec;
                }
            }
        }
    }

    #[test]
    fn ordinary_day_is_the_same_with_or_without_observers() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            // An observer must not change even the serialized restart.
            let mut cut = json!({"subject":id,"elapsed_seconds":27907.375,"emit_checkpoint":true});
            let a = step_json(&e, &cut.to_string()).unwrap();
            cut["conservation_bus"] = json!({});
            let b = step_json(&e, &cut.to_string()).unwrap();
            cut["daily_life"] = json!({"enabled":true});
            let c = step_json(&e, &cut.to_string()).unwrap();
            assert_eq!(a["life_checkpoint"], b["life_checkpoint"]);
            assert_eq!(a["life_checkpoint"], c["life_checkpoint"]);
            let mut early = None;
            for hour in [1, 4, 8, 12, 14, 18, 22, 24] {
                let mut q = json!({"subject":id,"horizon_days":hour as f64 / 24.});
                let bare = step_json(&e, &q.to_string()).unwrap();
                let z = sample(&bare);
                let n = &z["nutrition"];
                let expected = match hour {
                    1 | 4 => 0,
                    8 | 12 => 1,
                    14 | 18 => 2,
                    _ => 3,
                };
                assert_eq!(n["mode"], "standard");
                assert_eq!(n["meal_events"].as_array().unwrap().len(), expected);
                let g = z["d"]["glucose_mg_dl"].as_f64().unwrap();
                let i = z["insulin"].as_f64().unwrap();
                if hour == 4 {
                    early = Some((g, i));
                }
                if hour == 8 || hour == 14 {
                    let (g0, i0) = early.unwrap();
                    assert!(g > g0 && i > i0, "{id} {hour} {g} {i} {g0} {i0}");
                    assert!(n["gut"]["intestinal_carb_mg"].as_f64().unwrap() > 0.);
                    assert!(n["absorbed"]["carbohydrate"]["portal_mg"].as_f64().unwrap() > 0.);
                }
                for observation in [
                    json!({"daily_life":{"enabled":true}}),
                    json!({"conservation_bus":{}}),
                ] {
                    q = json!({"subject":id,"horizon_days":hour as f64 / 24.});
                    q.as_object_mut()
                        .unwrap()
                        .extend(observation.as_object().unwrap().clone());
                    let response = step_json(&e, &q.to_string()).unwrap();
                    for key in ["conservation_bus", "daily_life", "gi_transit"] {
                        assert_eq!(bare[key], response[key], "{id} h{hour} {key}");
                    }
                    assert!(
                        bare == response,
                        "{id} h{hour} {} {observation}",
                        bare.as_object()
                            .unwrap()
                            .keys()
                            .find(|k| bare[*k] != response[*k])
                            .map_or("extra key", String::as_str)
                    );
                }
                q["report_renal_interval"] = json!(true);
                let reported = step_json(&e, &q.to_string()).unwrap();
                assert_eq!(bare["conservation_bus"], reported["conservation_bus"]);
                assert_eq!(
                    bare["conservation_bus"]["maintenance_intake"],
                    "no_water_or_salts"
                );
                for key in [
                    "maintenance_water_ml",
                    "maintenance_sodium_mmol",
                    "maintenance_potassium_mmol",
                ] {
                    assert_eq!(reported["renal_interval"][key], 0.);
                }
                println!(
                    "PARITY122 {}",
                    json!({"id":id,"hour":hour,"glucose":g,"insulin":i,
                    "meals":expected,"water_ml":n["ingested"]["water_ml"],"phase":n["phase"],
                    "intestinal_mg":n["gut"]["intestinal_carb_mg"],"portal_mg":n["absorbed"]["carbohydrate"]["portal_mg"]})
                );
            }
        }
    }

    #[test]
    fn nightly_fasting_restarts_without_resetting_stores() {
        use crate::bus_metabolism_acidbase::{FUEL_TRACE, RENAL_TRACE};
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let mut cp = Value::Null;
            let mut before = (0., 0., 0.);
            let mut midnight_egp = None;
            let mut last = 0;
            for h in [0, 5, 6, 20, 23, 24, 29, 30, 44, 47, 48, 53, 54] {
                let sample_egp = h % 24 == 6 || h == 24 || h == 48;
                if sample_egp {
                    RENAL_TRACE.with(|r| r.set(0.));
                    FUEL_TRACE.with(|r| r.set(Some([0.; 12])));
                }
                let r = run(&e, id, "standard", (h - last) as f64 * 3600., &cp);
                last = h;
                cp = r["life_checkpoint"].clone();
                let z = sample(&r);
                let ketone = z["d"]["ketone_mmol_l"].as_f64().unwrap();
                let liver = z["s"]["liver_glycogen_mmol"].as_f64().unwrap();
                let insulin = z["insulin"].as_f64().unwrap();
                let phase = &z["nutrition"]["phase"];
                if h % 24 == 0 {
                    before = (liver, ketone, insulin);
                    if h > 0 {
                        assert_eq!(phase, "post_absorptive");
                    }
                } else if h % 24 == 20 {
                    assert_eq!(phase, "fed");
                }
                if sample_egp {
                    let f = FUEL_TRACE.with(|r| r.take().unwrap());
                    let renal = RENAL_TRACE.with(|r| r.get());
                    // Net hepatic contribution, excluding renal GNG and
                    // exogenous glucose. The daily release already credits
                    // the portion of two-pool storage diverted to the liver.
                    let liver_egp = f[1] - renal + f[2];
                    let residual = liver - before.0;
                    println!(
                        "NIGHT122 {}",
                        json!({"id":id,"hour":h,"phase":phase,
                        "glucose":z["d"]["glucose_mg_dl"],"insulin":insulin,"liver":liver,
                        "ketone":ketone,"midnight":before,"hepatic_mmol_h":liver_egp,
                        "renal_mmol_h":renal,"trace":f})
                    );
                    assert!((f[0] - 1.).abs() < 1e-10, "{id} h{h} {f:?}");
                    assert_eq!(f[3], 0.);
                    if h % 24 == 0 {
                        midnight_egp = Some(liver_egp);
                        continue;
                    }
                    if let Some(evening) = midnight_egp {
                        assert!(liver_egp > evening, "{id} h{h} {evening} {liver_egp}");
                    }
                    assert_eq!(phase, "fasting");
                    assert!(liver_egp > 0. && f[2] > 0. && residual < 0.);
                    assert!(
                        ketone > before.1 && insulin < before.2,
                        "{id} h{h} {before:?} {ketone} {insulin}"
                    );
                }
            }
        }
    }

    #[test]
    fn ordinary_day_protocol_ownership() {
        for (raw, active) in [
            (json!({"horizon_days":14}), true),
            (json!({"elapsed_seconds":0,"horizon_days":30}), true),
            (json!({"horizon_days":14.01}), true),
            (json!({"horizon_days":28}), true),
            (json!({"horizon_days":28.01}), true),
            (json!({"horizon_days":31}), true),
            (json!({"horizon_days":31.01}), true),
            (json!({"elapsed_seconds":3650. * 86400.}), true),
            (json!({"horizon_days":3650, "daily_life":{"enabled":false}}), false),
            (json!({"horizon_days":3650, "conservation_bus":{"maintenance_intake":"adaptive"}}), false),
            (
                json!({"conservation_bus":{"metabolism":{"fasting":true}}}),
                false,
            ),
            (
                json!({"conservation_bus":{"maintenance_intake":"adaptive"}}),
                false,
            ),
            (json!({"gi_transit":{"meal_kcal":300}}), false),
            (json!({"neuro":{"circadian_hour":8}}), false),
            (
                json!({"systemic_homeostasis_t2":{"heat_loss":{"enabled":true}}}),
                false,
            ),
            (
                json!({"systemic_homeostasis_t2":{"sleep_clock":{"enabled":true}}}),
                false,
            ),
            (json!({"autonomic":{"tilt_angle_deg":30}}), false),
            (json!({"autonomic":{"exercise_drive":0.3}}), false),
            (json!({"daily_life":{"enabled":false}}), false),
        ] {
            let mut req: LivingBodyRequest = serde_json::from_value(raw.clone()).unwrap();
            super::super::select_default(&mut req, &raw.to_string(), None).unwrap();
            assert_eq!(
                req.daily_life.as_ref().is_some_and(|q| q.active()),
                active,
                "{raw}"
            );
        }
        // An unrelated caller may never label a prescribed glucose
        // infusion as ongoing absorption from an earlier scheduled meal.
        let drive = crate::bus_metabolism_acidbase::MetabolicDrive {
            fasting: true,
            glucose_intake_mmol_h: 1.,
            ..Default::default()
        };
        assert!(drive.validate().is_err());
        assert_eq!(net_loss_ml(DAY_US, false), 700.);
        for owned in [698., 805.] {
            assert_eq!(owned + net_loss_ml(DAY_US, true), owned);
        }
    }
    #[test]
    fn ordinary_day_causal_drug_controls() {
        use crate::living_body::step_string;
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let mut q = json!({"subject":id,"horizon_days":1});
            let bare = step_string(&eng, &q.to_string()).unwrap();
            let a: Value = serde_json::from_str(&bare).unwrap();
            assert_eq!(
                a["daily_life"]["nutrition"]["meal_events"]
                    .as_array()
                    .unwrap()
                    .len(),
                3
            );
            let mut failures = vec![];
            for drug in ["lisinopril", "metoprolol", "semaglutide", "insulin"] {
                for (onset, scale) in [(10., 1.), (1., 1.), (0., 0.)] {
                    q["drugs"] = json!([{"id":drug,"start_day":onset,"dose_scale":scale}]);
                    let packet = step_string(&eng, &q.to_string()).unwrap();
                    if packet != bare {
                        let b: Value = serde_json::from_str(&packet).unwrap();
                        let changed: Vec<_> = a
                            .as_object()
                            .unwrap()
                            .keys()
                            .chain(b.as_object().unwrap().keys())
                            .filter(|k| a[*k] != b[*k])
                            .collect::<std::collections::BTreeSet<_>>()
                            .into_iter()
                            .collect();
                        failures.push(format!("{id} {drug} {onset} {scale} {changed:?}"));
                    }
                }
            }
            assert!(failures.is_empty(), "{failures:?}");
            println!("CAUSAL122 {id} 12 matched {} bytes", bare.len());
            for drug in ["lisinopril", "metoprolol"] {
                q["drugs"] = json!([{"id":drug,"start_day":0.5}]);
                q["emit_checkpoint"] = json!(true);
                let whole = step_json(&eng, &q.to_string()).unwrap();
                assert_eq!(
                    whole["daily_life"]["nutrition"]["ingested"],
                    a["daily_life"]["nutrition"]["ingested"]
                );
                assert_ne!(whole["cardiovascular"], a["cardiovascular"]);
                let early = json!({"subject":id,"emit_checkpoint":true,"horizon_days":0.5});
                let before = step_json(&eng, &early.to_string()).unwrap();
                let mut half = early.clone();
                half["drugs"] = q["drugs"].clone();
                let first = step_json(&eng, &half.to_string()).unwrap();
                assert!(
                    first == before,
                    "{id} {drug} changed at onset: {:?}",
                    first
                        .as_object()
                        .unwrap()
                        .keys()
                        .filter(|k| first[*k] != before[*k])
                        .collect::<Vec<_>>()
                );
                half["checkpoint"] = first["life_checkpoint"].clone();
                let tail = step_json(&eng, &half.to_string()).unwrap();
                for path in ["/daily_life/nutrition", "/conservation_bus/snapshot/stocks"] {
                    assert_eq!(
                        whole.pointer(path).unwrap(),
                        tail.pointer(path).unwrap(),
                        "{id} {drug} {path}"
                    );
                }
                println!("ACTIVE122 {id} {drug} fed and split");
            }
        }
    }

    #[test]
    fn ordinary_day_drug_owner_boundaries() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            for days in [1, 2] {
                let mut q = json!({"subject":id,"horizon_days":days,"emit_checkpoint":true,
                    "drugs":[{"id":"furosemide"}]});
                let run =
                    |v: &Value| crate::living_body::step_string(&eng, &v.to_string()).unwrap();
                let control = run(&q);
                let data: Value = serde_json::from_str(&control).unwrap();
                assert!(data["conservation_bus"]["glucose_model"].is_string());
                assert_eq!(
                    data["daily_life"]["nutrition"]["meal_events"]
                        .as_array()
                        .unwrap()
                        .len(),
                    3 * days
                );
                q["drugs"]
                    .as_array_mut()
                    .unwrap()
                    .push(json!({"id":"insulin","start_day":2.}));
                assert!(
                    run(&q) == control,
                    "{id} changed before insulin at day {days}"
                );
            }
            let mut meal = json!({"subject":id,"horizon_days":0.5,"emit_checkpoint":true,
                "drugs":[{"id":"semaglutide","start_day":0.5}]});
            let before = step_json(&eng, &meal.to_string()).unwrap();
            assert!(before["daily_life"]["nutrition"].is_object());
            let mut plain = json!({"subject":id,"horizon_days":0.5,"emit_checkpoint":true});
            assert!(before == step_json(&eng, &plain.to_string()).unwrap());
            plain["horizon_days"] = json!(1.);
            let untreated = step_json(&eng, &plain.to_string()).unwrap();
            meal["horizon_days"] = json!(1.);
            let full = step_json(&eng, &meal.to_string()).unwrap();
            let n = &full["daily_life"]["nutrition"];
            assert_eq!(
                n["ingested"],
                untreated["daily_life"]["nutrition"]["ingested"]
            );
            assert_ne!(
                n["absorbed"]["carbohydrate"]["portal_mg"],
                untreated["daily_life"]["nutrition"]["absorbed"]["carbohydrate"]["portal_mg"]
            );
            // A treated trajectory must not become its own healthy reference.
            for path in [
                "/daily_life/nutrition/nutrients/receipts/scfa_mmol",
                "/gut_liver_axis/portal_lps_endotoxin_fold",
            ] {
                let observed = full.pointer(path).unwrap().as_f64().unwrap();
                let baseline = untreated.pointer(path).unwrap().as_f64().unwrap();
                println!("MOTOR124B {id} {path} {baseline} -> {observed}");
                assert_ne!(observed, baseline, "{id} {path}");
            }
            for cut in [27907.375, 43200., 52003.125] {
                meal["elapsed_seconds"] = json!(cut);
                let part = step_json(&eng, &meal.to_string()).unwrap();
                let read = json!({"subject":id,"elapsed_seconds":0,"emit_checkpoint":true,
                    "checkpoint":part["life_checkpoint"]});
                let zero = step_json(&eng, &read.to_string()).unwrap();
                assert_eq!(part["daily_life"], zero["daily_life"]);
                meal["checkpoint"] = zero["life_checkpoint"].clone();
                meal["elapsed_seconds"] = json!(86400. - cut);
                let tail = step_json(&eng, &meal.to_string()).unwrap();
                for path in [
                    "/daily_life",
                    "/conservation_bus/snapshot/stocks",
                    "/life_checkpoint/stage1",
                ] {
                    assert!(
                        tail.pointer(path).unwrap() == full.pointer(path).unwrap(),
                        "{id} {cut} {path}"
                    );
                }
                meal["drugs"][0]["start_day"] = json!(0.);
                assert!(step_json(&eng, &meal.to_string()).is_err());
                meal["drugs"][0]["start_day"] = json!(0.5);
                meal["checkpoint"] = Value::Null;
            }
            println!("OWNER122 {id} furosemide pending insulin exact, dated gastric course replay");
        }
    }

    fn projection(eng: &ResearchEngine, id: &str, days: f64, cp: &Value, explicit: bool) -> Value {
        let mut q = json!({"subject":id, "horizon_days":days, "emit_checkpoint":true});
        if !cp.is_null() {
            q["checkpoint"] = cp.clone();
        }
        if explicit {
            q["daily_life"] = json!({"enabled":true,"nutrition":"standard"});
        }
        let raw = q.to_string();
        let start = std::time::Instant::now();
        let result = step_json(eng, &raw);
        let ms = start.elapsed().as_secs_f64() * 1000.;
        println!("TIME125 {id} {days} fresh={} explicit={explicit} ms={ms:.3}", cp.is_null());
        let v = result.unwrap_or_else(|e| panic!("{id} {days} days: {e}"));
        let daily = &v["daily_life"];
        let bus = &v["conservation_bus"];
        let food = &daily["nutrition"];
        let whole = daily["elapsed_us"].as_u64().unwrap() / DAY_US;
        let d = &bus["snapshot"]["derived"];
        let body = &bus["body_composition"];
        let hep = &v["iron_heme"]["hepcidin_ng_ml"];
        let cl = bus["snapshot"]["stocks"]["chloride_ecf_mmol"].as_f64().unwrap()
            / food["hydration"]["ecf_l"].as_f64().unwrap();
        println!("DAY125 {}", json!({"id":id,"days":days,"whole":whole,"fresh":cp.is_null(),
            "explicit":explicit,"ms":ms,"count":food["meal_events"].as_array().map(Vec::len),
            "intake":food["ingested"],"sleep":daily["totals_seconds"]["sleep"],"mass":body,
            "hepcidin":hep,"cl":cl,"nitrogen":bus["nitrogen_balance"],"derived":d,"energy":food["energy"],"audit":bus["audit"]}));
        if whole >= 90 {
            let reference = if id == "male_ref" { [73., 13.5, 10.5] } else { [60., 16.5, 6.2] };
            for (key, base) in ["body_mass_kg", "adipose_tg_kg", "muscle_protein_kg"]
                .into_iter().zip(reference)
            {
                let value = body[key].as_f64().unwrap();
                assert!((value / base - 1.).abs() < 0.02, "{id} {whole} {key} {value}");
            }
        }
        assert!(d["strong_ion_diff_meq_l"].as_f64().unwrap() > 0., "{id} {days} SID");
        assert!(daily["default_duration_limit_days"].is_null());
        assert_eq!(food["mode"], "standard");
        assert_eq!(food["meal_events"].as_array().unwrap().len() as u64, 3 * whole);
        assert_eq!(food["ingested"]["water_ml"], 2115. * whole as f64);
        assert!(daily["totals_seconds"]["sleep"].as_f64().unwrap() > 0.);
        for x in bus["snapshot"]["stocks"].as_object().unwrap().values() {
            assert!(x.as_f64().unwrap().is_finite());
        }
        for x in [hep, &body["body_mass_kg"], &body["water_kg"], &d["serum_na_mmol_l"],
            &d["serum_k_mmol_l"], &d["glucose_mg_dl"]] {
            let x = x.as_f64().unwrap();
            assert!(x.is_finite() && x > 0.);
        }
        for field in ["max_n_residual_mmol", "max_c6_residual_mmol"] {
            assert!(bus["nitrogen_balance"][field].as_f64().unwrap().abs() < 1e-12);
        }
        for field in ["mass", "ion", "volume"] {
            let r = bus["audit"][format!("max_{field}_balance_residual")].as_f64().unwrap();
            assert!(r.abs() <= 1e-12, "{id} {days} {field} {r}");
        }
        v
    }

    fn same_projection(a: &Value, b: &Value) {
        for path in ["/daily_life/nutrition/ingested", "/daily_life/nutrition/meal_events",
                     "/conservation_bus/snapshot/stocks", "/daily_life", "/life_checkpoint/stage1"] {
            assert!(a.pointer(path).unwrap() == b.pointer(path).unwrap(), "{path}");
        }
    }

    #[test]
    fn ordinary_day_long_projection() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let day31 = projection(&eng, id, 31., &Value::Null, false);
            for (days, tail) in [(31.01, 0.01), (32., 1.)] {
                let bare = projection(&eng, id, days, &Value::Null, false);
                let explicit = projection(&eng, id, days, &Value::Null, true);
                let split = projection(&eng, id, tail, &day31["life_checkpoint"], false);
                same_projection(&bare, &explicit);
                same_projection(&bare, &split);
            }
        }
    }

    #[test]
    fn ordinary_day_long_quarter() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let direct = projection(&eng, id, 90., &Value::Null, false);
            let midway = projection(&eng, id, 45., &Value::Null, false);
            let split = projection(&eng, id, 45., &midway["life_checkpoint"], false);
            same_projection(&direct, &split);
        }
    }

    #[test]
    fn ordinary_day_long_year() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            projection(&eng, id, 365., &Value::Null, false);
        }
    }

    #[test]
    fn ordinary_day_long_multiyear() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let v = projection(&eng, id, 730., &Value::Null, false);
            assert!(v["conservation_bus"]["snapshot"]["stocks"]["nefa_ecf_mmol"]
                .as_f64().unwrap() >= 0.);
        }
    }

    #[test]
    fn ordinary_day_seven_years() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let year = projection(&eng, id, 365., &Value::Null, false);
            let later = projection(&eng, id, 2555., &Value::Null, false);
            // Compare at the same clock phase, excluding initial gut fill
            // and the first replenishment of tissue glucose and glycogen.
            let net = |x: &Value| x["daily_life"]["nutrition"]["energy"]
                ["other_energy_change_kcal"].as_f64().unwrap();
            let drift = (net(&later) - net(&year)) / (2555. - 365.);
            assert!(drift.abs() < 0.1, "{id} {drift} kcal/day");
        }
    }

    #[test]
    fn daily_nutrition_r3_menu_and_saved_portions() {
        let eng = engine();
        for (id, old) in [
            ("female_ref", [(62, 18, 22), (79, 22, 26), (85, 26, 30)]),
            ("male_ref", [(76, 22, 25), (96, 28, 31), (103, 32, 35)]),
        ] {
            for mode in ["standard", "no_water"] {
                let q = query(id, mode, 3600., &Value::Null);
                let mut req: LivingBodyRequest = serde_json::from_value(q.clone()).unwrap();
                let input = req.daily_life.as_ref().unwrap();
                let fresh = Plan::resolve(input, &req, id == "male_ref").unwrap().unwrap();
                let mut energy = 0.;
                for m in &fresh.meals {
                    let gap = 0.98 * (m.chloride() - m.sodium_mmol as f64)
                        - 0.9 * m.potassium_mmol as f64;
                    assert!(gap.abs() < 1e-12);
                    energy += 4. * (m.carb_g as f64 + 0.95 * m.protein_g as f64)
                        + 9. * m.fat_g as f64 / (1. + 0.22_f64.powf(1.8));
                }
                assert!((energy - 30.16 * mass(id == "male_ref")).abs() < 0.1);
                // Exercise re-resolution of a previously selected plan. No
                // altered digest is passed to the live checkpoint decoder.
                let result = step_json(&eng, &q.to_string()).unwrap();
                req.checkpoint = Some(serde_json::from_value(result["life_checkpoint"].clone()).unwrap());
                let clock = &mut req.checkpoint.as_mut().unwrap().daily_clock.as_mut().unwrap().clock;
                let saved = clock.plan.as_mut().unwrap();
                for (m, (c,f,p)) in saved.meals.iter_mut().zip(old) {
                    (m.carb_g, m.fat_g, m.protein_g) = (c,f,p);
                }
                let saved = saved.clone();
                assert_ne!(saved, fresh);
                assert_eq!(Plan::resolve(input, &req, id == "male_ref").unwrap().unwrap(), saved);
            }
        }
    }

    #[test]
    fn daily_nutrition_protein_fixed_grams() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let bun = |g| {
                let raw = json!({"subject":id,"horizon_days":119,
                    "conservation_bus":{"maintenance_intake":"adaptive",
                        "finite_energy":{"diet_protein_g_day":g}}});
                let v = step_json(&eng, &raw.to_string()).unwrap();
                let b = &v["conservation_bus"];
                let n = &b["nitrogen_balance"];
                let d = &b["snapshot"]["derived"];
                println!("BUN_FLOW {id} {g} gfr={} aa={} urine={} Na={} PV={} protein={}",
                    d["gfr_ml_min"], n["amino_acid_mmol_l"], d["urine_flow_ml_min"],
                    d["serum_na_mmol_l"], b["snapshot"]["stocks"]["plasma_volume_l"],
                    b["body_composition"]["muscle_protein_kg"]);
                n["bun_mg_dl"].as_f64().unwrap()
            };
            let (a, b) = (bun(80.), bun(140.));
            println!("BUN_FIXED {id} 80={a} 140={b} diff={}", b-a);
            assert!(b > a);
            assert!((1.73..=6.23).contains(&(b-a)));
        }
    }

    #[test]
    fn ordinary_day_crosses_two_weeks() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let leg = |days: f64, cp: &Value| {
                let q = json!({"subject":id,"horizon_days":days,"checkpoint":cp,"emit_checkpoint":true});
                step_json(&eng, &q.to_string()).unwrap()
            };
            let week = leg(7., &Value::Null);
            for days in [14., 14.01] {
                let full = leg(days, &Value::Null);
                let split = leg(days - 7., &week["life_checkpoint"]);
                assert_eq!(
                    full["daily_life"]["nutrition"]["meal_events"]
                        .as_array()
                        .unwrap()
                        .len(),
                    42
                );
                assert_eq!(
                    full["daily_life"]["nutrition"]["ingested"]["water_ml"],
                    29610.
                );
                for path in [
                    "/daily_life",
                    "/conservation_bus/snapshot/stocks",
                    "/life_checkpoint/stage1",
                ] {
                    assert_eq!(
                        full.pointer(path).unwrap(),
                        split.pointer(path).unwrap(),
                        "{id} {days} {path}"
                    );
                }
                println!("WEEK122 {id} {days} shared stocks, nutrition, daily schedule and Stage 1 exact");
            }
        }
    }

    // Run explicitly on a release binary. No elapsed-time pass criterion.
    #[test]
    #[ignore = "paired native release measurements"]
    fn speed124c_nutrient_timings() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let step = |q: Value| {
                let wire = q.to_string();
                let now = std::time::Instant::now();
                let v = step_json(&eng, &wire).unwrap();
                (now.elapsed().as_secs_f64() * 1000., v)
            };
            for day in [1, 3, 30] {
                for rep in 0..12 {
                    let (ms, v) = step(json!({"subject":id,"horizon_days":day}));
                    let n = &v["daily_life"]["nutrition"];
                    let cell = &v["conservation_bus"]["snapshot"];
                    let s = &cell["stocks"];
                    let pl = s["plasma_volume_l"].as_f64().unwrap();
                    if rep == 0 {
                        println!(
                            "OUT124C {}",
                            json!({"id":id,"day":day,"nut":n["nutrients"],"glucose":cell["derived"]["glucose_mg_dl"],
                        "insulin":s["insulin_plasma_pmol"].as_f64().unwrap()/pl,"pv":pl,"audit":v["conservation_bus"]["audit"]})
                        );
                    }
                    println!("TIME124C {id} day{day} {rep} {ms}");
                }
            }
            for rep in 0..12 {
                let mut cp = Value::Null;
                for day in 1..=5 {
                    let (ms, mut v) = step(
                        json!({"subject":id,"horizon_days":1,"emit_checkpoint":true,"checkpoint":cp}),
                    );
                    cp = v["life_checkpoint"].take();
                    assert!(cp.is_object());
                    println!("TIME124C {id} chain{day} {rep} {ms}");
                }
            }
            let mut auc = 0.;
            let mut prior = 0.;
            for min in (0..=720).step_by(15) {
                let q = meal124(
                    id,
                    (min * 60) as f64,
                    json!({"minute":0,"carb_g":10,"protein_g":15,"fat_g":60,"sodium_mmol":0,"potassium_mmol":0}),
                );
                let (_, v) = step(q);
                let tg = v["daily_life"]["nutrition"]["nutrients"]["fat"]["delta_tg_mmol_l"]
                    .as_f64()
                    .unwrap();
                if min > 0 {
                    auc += (prior + tg) * 7.5;
                }
                prior = tg;
            }
            println!("AUC124C {id} {auc}");
        }
    }
    #[test]
    fn speed124c_glucose_wire() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            for min in [0, 5, 15, 30, 60, 90, 120, 180, 240] {
                for wet in [false, true] {
                    let mut q = meal124(
                        id,
                        (min * 60) as f64,
                        json!({"minute":0,"carb_g":75,
                        "fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0}),
                    );
                    if wet {
                        q["daily_life"]["nutrition"] = json!("custom");
                        q["daily_life"]["drinks"] = json!([]);
                        q["daily_life"]["meals"][0]["water_ml"] = json!(300.);
                        q["daily_life"]["meals"][0]["fibre_g"] = json!(0.);
                    }
                    let v = step_json(&eng, &q.to_string()).unwrap();
                    let snap = &v["conservation_bus"]["snapshot"];
                    let s = &snap["stocks"];
                    let g = snap["derived"]["glucose_mg_dl"].as_f64().unwrap();
                    let i = s["insulin_plasma_pmol"].as_f64().unwrap()
                        / s["plasma_volume_l"].as_f64().unwrap();
                    println!("OG124C {id} {wet} {min} {} {}", g.to_bits(), i.to_bits());
                    let pair = match (id, wet, min) {
                        // Independently recorded before changing the nutrient grid on 400297ce.
                        ("female_ref", false, 0) => {
                            (4636157452902612337_u64, 4627868014838483517_u64)
                        }
                        ("female_ref", true, 0) => {
                            (4636157452902612337_u64, 4627868014838483517_u64)
                        }
                        ("female_ref", false, 5) => {
                            (4636257762159284305_u64, 4628793846459917061_u64)
                        }
                        ("female_ref", true, 5) => {
                            (4636257134223491173_u64, 4628790731522038699_u64)
                        }
                        ("female_ref", false, 15) => {
                            (4636771172577117471_u64, 4633416634953337087_u64)
                        }
                        ("female_ref", true, 15) => {
                            (4636766845599244733_u64, 4633402591182059868_u64)
                        }
                        ("female_ref", false, 30) => {
                            (4637640262304937160_u64, 4637775538107208098_u64)
                        }
                        ("female_ref", true, 30) => {
                            (4637629393747322912_u64, 4637749496324638783_u64)
                        }
                        ("female_ref", false, 60) => {
                            (4638918695131747976_u64, 4640869438281607643_u64)
                        }
                        ("female_ref", true, 60) => {
                            (4638908611838338657_u64, 4640843574691497627_u64)
                        }
                        ("female_ref", false, 90) => {
                            (4639097140638487091_u64, 4639984686403637339_u64)
                        }
                        ("female_ref", true, 90) => {
                            (4639086966146501322_u64, 4639967106048977389_u64)
                        }
                        ("female_ref", false, 120) => {
                            (4638905226475257797_u64, 4639390094616933220_u64)
                        }
                        ("female_ref", true, 120) => {
                            (4638897829486405256_u64, 4639367940280789634_u64)
                        }
                        ("female_ref", false, 180) => {
                            (4637577829109964074_u64, 4635616148907541404_u64)
                        }
                        ("female_ref", true, 180) => {
                            (4637578911141232206_u64, 4635618557517111354_u64)
                        }
                        ("female_ref", false, 240) => {
                            (4636901325365309923_u64, 4632341688411467822_u64)
                        }
                        ("female_ref", true, 240) => {
                            (4636903142305366122_u64, 4632357089282004858_u64)
                        }
                        ("male_ref", false, 0) => {
                            (4636157452902612337_u64, 4627868014838483516_u64)
                        }
                        ("male_ref", true, 0) => (4636157452902612337_u64, 4627868014838483516_u64),
                        ("male_ref", false, 5) => {
                            (4636246093584612076_u64, 4628680137138485488_u64)
                        }
                        ("male_ref", true, 5) => (4636245542591646206_u64, 4628677270910075256_u64),
                        ("male_ref", false, 15) => {
                            (4636702920270625278_u64, 4632816449254597805_u64)
                        }
                        ("male_ref", true, 15) => {
                            (4636699148383820464_u64, 4632804108662829687_u64)
                        }
                        ("male_ref", false, 30) => {
                            (4637449927438839399_u64, 4636760639453269196_u64)
                        }
                        ("male_ref", true, 30) => {
                            (4637440679176674978_u64, 4636739181401724272_u64)
                        }
                        ("male_ref", false, 60) => {
                            (4638680817872713801_u64, 4639774041781138089_u64)
                        }
                        ("male_ref", true, 60) => {
                            (4638664151883485003_u64, 4639751200718985672_u64)
                        }
                        ("male_ref", false, 90) => {
                            (4638829162666308562_u64, 4639127159505134024_u64)
                        }
                        ("male_ref", true, 90) => {
                            (4638820997661143822_u64, 4639109933202860532_u64)
                        }
                        ("male_ref", false, 120) => {
                            (4638544595997603803_u64, 4638421949262897981_u64)
                        }
                        ("male_ref", true, 120) => {
                            (4638533497703588025_u64, 4638385643360978841_u64)
                        }
                        ("male_ref", false, 180) => {
                            (4637243911845777397_u64, 4634432981434720989_u64)
                        }
                        ("male_ref", true, 180) => {
                            (4637245531241240929_u64, 4634438190640537064_u64)
                        }
                        ("male_ref", false, 240) => {
                            (4636740730541495069_u64, 4631420097296942257_u64)
                        }
                        ("male_ref", true, 240) => {
                            (4636742239079421997_u64, 4631432282382025614_u64)
                        }
                        _ => unreachable!(),
                    };
                    assert_eq!((g.to_bits(), i.to_bits()), pair, "{id} {wet} {min}");
                }
            }
        }
    }
    #[test]
    fn speed124c_donor_restart() {
        let eng = engine();
        for id in ["female_ref", "male_ref"] {
            let step = |days: f64, cp: &Value| run(&eng, id, "standard", days * 86400., cp);
            let compare = |a: &Value, b: &Value, day: f64| {
                for path in [
                    "/daily_life/nutrition",
                    "/conservation_bus/snapshot/stocks",
                    "/life_checkpoint/nutrient_checkpoint",
                    "/life_checkpoint/stage1",
                    "/life_checkpoint/iron_v2",
                ] {
                    assert!(
                        a.pointer(path).is_some() && a.pointer(path) == b.pointer(path),
                        "{id} {day} {path}"
                    );
                }
            };
            for ends in [&[0.5, 1.5][..], &[1., 2., 3., 4., 5.][..]] {
                let mut cp = Value::Null;
                let mut last = 0.;
                for &day in ends {
                    let leg = step(day - last, &cp);
                    let read = step(0., &leg["life_checkpoint"]);
                    compare(&leg, &read, day);
                    compare(&leg, &step(day, &Value::Null), day);
                    cp = read["life_checkpoint"].clone();
                    let mut fallback = cp.clone();
                    fallback
                        .as_object_mut()
                        .unwrap()
                        .remove("nutrient_checkpoint");
                    compare(&leg, &step(0., &fallback), day);
                    if day == 3. {
                        // Cross two days of parcel retirements without a day-four checkpoint.
                        let jump = step(2., &cp);
                        compare(&jump, &step(5., &Value::Null), 5.);
                        compare(&jump, &step(0., &jump["life_checkpoint"]), 5.);
                        assert!(check124(&jump) < 1e-12);
                        println!("JUMP124C {id} 3->5 residual={}", check124(&jump));
                    }
                    let saved = &cp["nutrient_checkpoint"];
                    let through = (day * DAY_US as f64).round() as u64;
                    assert_eq!(saved["clock_us"], through);
                    assert!(through - saved["anchor_us"].as_u64().unwrap() < HOUR);
                    println!(
                        "SPEED124C_SPLIT {id} {day} bytes={} residual={}",
                        saved.to_string().len(),
                        check124(&leg)
                    );
                    last = day;
                }
                for name in ["state", "digest", "clock_us"] {
                    let mut bad = cp.clone();
                    bad["nutrient_checkpoint"][name] = if name == "clock_us" {
                        json!(0)
                    } else {
                        json!("0")
                    };
                    let q = query(id, "standard", 60., &bad);
                    assert!(step_json(&eng, &q.to_string())
                        .unwrap_err()
                        .contains("nutrient checkpoint"));
                }
            }
        }
    }
    #[test]
    fn speed124c_long_donor() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let v = run(&e, id, "standard", 30. * 86400., &Value::Null);
            let n = &v["daily_life"]["nutrition"]["nutrients"];
            println!(
                "LONG124C {id} fat={} protein={} colon={} bile={} cpbytes={}",
                n["fat"]["residual_g"],
                n["protein"]["residual_n_mmol"],
                n["colon"]["residual_hexose_mmol"],
                n["bile"],
                v["life_checkpoint"]["nutrient_checkpoint"]
                    .to_string()
                    .len()
            );
            assert!(check124(&v) < 1e-12, "{id} {}", check124(&v));
            let w = run(&e, id, "standard", 0., &v["life_checkpoint"]);
            for path in [
                "/daily_life/nutrition",
                "/life_checkpoint/nutrient_checkpoint",
                "/conservation_bus/snapshot/stocks",
            ] {
                assert!(
                    v.pointer(path).unwrap() == w.pointer(path).unwrap(),
                    "{id} {path}"
                );
            }
        }
    }
}
