//! Versioned daily routine on the accepted host clock. The routine is independent
//! of the heat prescription: a change of posture never replaces an oral course.
use super::LivingBodyRequest;
use crate::life_clock::DAY_US;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

pub(crate) mod nutrition;
use nutrition::{Mode, Plan, Meal, Drink};

const MINUTE: u64 = 60_000_000;
const HOUR: u64 = 60 * MINUTE;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub(super) enum State {
    Sleep,
    Lying,
    Sitting,
    Standing,
    Light,
    Walking,
}

use State::*;

impl State {
    fn posture(self) -> &'static str {
        match self {
            Sleep | Lying => "lying",
            Sitting => "sitting",
            _ => "standing",
        }
    }
    fn tilt(self) -> (f64, f64) {
        match self {
            Sleep | Lying => (0., 0.),
            // Effective vertical column with horizontal thighs and light
            // calf tone. This is a hydrostatic proxy, not a trunk angle.
            Sitting => (27., 0.15),
            Standing => (90., 0.05),
            Light | Walking => (90., 0.45),
        }
    }
    fn activity(self) -> &'static str {
        match self {
            Sleep => "sleep",
            Light => "light",
            Walking => "walking",
            _ => "rest",
        }
    }
    // Conventional gross METs, 2024 Adult Compendium codes 07030, 07011,
    // 07021, 07040, 05050 and 17170. These are example task intensities.
    fn mets(self) -> f64 {
        match self {
            Sleep | Lying | Sitting => 1.,
            Standing => 1.3,
            Light => 2.,
            Walking => 3.,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Change {
    minute: u16,
    state: State,
}
impl Change {
    fn at(self) -> u64 {
        self.minute as u64 * MINUTE
    }
}

// Illustrative working day, not a population or fitness target. Explicit
// standing breaks bracket the walks. Sleep and awake bed rest are distinct.
fn normal() -> Vec<Change> {
    [
        (0, 0, Sleep),
        (7, 0, Lying),
        (7, 5, Sitting),
        (7, 10, Light),
        (7, 35, Sitting),
        (7, 55, Standing),
        (8, 0, Walking),
        (8, 19, Standing),
        (8, 20, Sitting),
        (9, 20, Light),
        (9, 30, Sitting),
        (10, 25, Standing),
        (10, 27, Walking),
        (10, 35, Standing),
        (10, 36, Sitting),
        (11, 30, Light),
        (11, 45, Sitting),
        (12, 15, Light),
        (12, 30, Sitting),
        (12, 50, Standing),
        (12, 52, Walking),
        (13, 7, Standing),
        (13, 8, Sitting),
        (14, 0, Light),
        (14, 10, Sitting),
        (15, 0, Standing),
        (15, 3, Walking),
        (15, 10, Standing),
        (15, 11, Sitting),
        (16, 5, Light),
        (16, 20, Sitting),
        (17, 10, Standing),
        (17, 12, Walking),
        (17, 31, Standing),
        (17, 32, Light),
        (18, 15, Sitting),
        (18, 45, Light),
        (19, 15, Sitting),
        (20, 0, Standing),
        (20, 2, Walking),
        (20, 14, Standing),
        (20, 15, Sitting),
        (21, 15, Light),
        (21, 35, Sitting),
        (22, 15, Light),
        (22, 35, Sitting),
        (22, 50, Lying),
        (23, 0, Sleep),
    ]
    .into_iter()
    .map(|(h, m, state)| Change {
        minute: h * 60 + m,
        state,
    })
    .collect()
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Input {
    enabled: bool,
    start_hour: Option<u8>,
    schedule: Option<Vec<Change>>,
    nutrition: Option<Mode>,
    meals: Option<Vec<Meal>>,
    drinks: Option<Vec<Drink>>,
}
// Distinguish protocol controls from requests for telemetry. In particular,
// {} and an execution order alone prescribe no boundary inputs.
fn controlled_bus(req: &LivingBodyRequest) -> bool {
    req.conservation_bus.is_some_and(|b| {
        b.probe || b.finite_energy.is_some() || b.maintenance_intake.is_some() || b.gi_bleed_duration_h.is_some()
            || b.metabolism != Default::default()
            || b.cardiorenal != Default::default()
            || b.lung_circulation != Default::default()
            || b.liver_coag_brain != Default::default()
    })
}

// Select the normal day at the individual request boundary, before the
// resting controllers are enabled. Never retrofit a clock onto an old save.
// A future injury cannot retroactively suppress the routine before its onset.
pub(super) fn select_default(
    req: &mut LivingBodyRequest, raw: &str, restored: Option<&Value>,
) -> Result<(), String> {
    if req.daily_life.is_some() || req.checkpoint.is_some()
        || controlled_bus(req) || req.gi_transit.is_engaged()
        || req.systemic_homeostasis_t2.is_engaged() || req.autonomic.is_engaged()
        || req.mi_events.iter().any(|e| e.day <= 0.)
        || req.stroke_events.iter().any(|e| e.day <= 0.)
        || req.extended_pk.is_some() || req.custom_drug.is_some()
        // These explicitly supplied legacy dietary protocols own their
        // substrate. Explicitly combining them with daily meals still fails.
        || req.lymphatics.dietary_long_chain_fat_g > 0.
        || req.diet_fiber_g_day.is_some()
        || req.iron_v2.as_ref().is_some_and(|v| v.basal_diet_mg_day.is_some())
    {
        return Ok(());
    }
    // Presence matters even at zero in a timed assay, a manual
    // sympathetic / glucose control, or an imposed circadian phase.
    let decoded;
    let wire = if let Some(v) = restored { v } else {
        decoded = serde_json::from_str::<Value>(raw).map_err(|e| e.to_string())?;
        &decoded
    };
    let prescribed = |name: &str| wire[name].as_object().is_some_and(|o| !o.is_empty());
    // A timed withdrawal changes the circulating stocks, not the background
    // day. Keep the same posture, sleep and intake at zero and positive loss.
    // An independent elapsed_minutes assay still owns its own clock.
    let timed_withdrawal = req.trauma.haemorrhage.is_some_and(|h|
        h.elapsed_minutes.is_none() || req.elapsed_seconds.is_some() || req.horizon_days > 0.
    ) && wire["trauma"].as_object().is_some_and(|obj| obj.len() == 1);
    if wire["neuro"].get("circadian_hour").is_some()
        || wire["systemic_homeostasis_t2"].get("heat_loss").is_some()
        || (prescribed("trauma") && !timed_withdrawal)
        || ["acute_clinical", "systemic_clinical", "cardiovascular",
            "autonomic", "excretion", "nephron_segments", "biliary_and_hepatic_detox",
            "endocrine_axes"].iter().any(|name| prescribed(name))
    {
        return Ok(());
    }
    req.daily_life = Some(Input {
        enabled: true, start_hour: None, schedule: None, nutrition: None,
        meals: None, drinks: None,
    });
    Ok(())
}

impl Input {
    pub(crate) fn active(&self) -> bool {
        self.enabled
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Clock {
    version: u8,
    origin_us: u64,
    start_hour: u8,
    schedule: Vec<Change>,
    #[serde(default,skip_serializing_if="Option::is_none")]
    plan: Option<Plan>,
    // Bind the dated motor course only after actual exposure. Store the
    // scale losslessly across JS checkpoint serialization.
    #[serde(default, skip_serializing_if="Option::is_none")]
    motor: Option<(u64, String)>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Saved {
    clock: Clock,
    through_us: u64,
    digest: String,
}
impl Clock {
    fn digest(&self, subject: &str, t: u64) -> String {
        crate::sha256::sha256_hex(json!([subject, t, self]).to_string().as_bytes())
    }
    pub(super) fn resolve(req: &LivingBodyRequest, subject: &str) -> Result<Option<Self>, String> {
        let at = req.interval().start_us;
        let input = req.daily_life.as_ref();
        let saved = req
            .checkpoint
            .as_ref()
            .and_then(|cp| cp.daily_clock.as_ref());
        if saved.is_some_and(|v|v.clock.plan.is_some())
            != req.checkpoint.as_ref().and_then(|c|c.stage1.as_ref()).is_some_and(|v|v.daily_intake()) {
            return Err("daily nutrition requires both the original clock and the shared ledger".into());
        }
        if let Some(old) = saved {
            if !(1..=4).contains(&old.clock.version) || (old.clock.version >= 3) != old.clock.plan.is_some()
                || (old.clock.rested_meal() && (old.clock.start_hour != 8
                    || old.clock.schedule != [Change { minute: 0, state: Lying }]
                    || !old.clock.plan.as_ref().is_some_and(Plan::single_challenge)))
                || old.through_us != at
                || old.clock.origin_us > at
                || old.digest != old.clock.digest(subject, at)
            {
                return Err("invalid daily life checkpoint or clock".into());
            }
        }
        if let Some(q) = input {
            if q.start_hour.is_some_and(|h| h >= 24) {
                return Err("daily_life.start_hour must be 0..23".into());
            }
            if !q.enabled {
                if saved.is_some() {
                    return Err(
                        "cannot erase daily history on resume, start a fresh simulation".into(),
                    );
                }
                if q.start_hour.is_some() || q.schedule.is_some() || q.nutrition.is_some()
                    || q.meals.is_some() || q.drinks.is_some() {
                    return Err("disabled daily_life cannot specify a schedule".into());
                }
                return Ok(None);
            }
        } else if saved.is_none() {
            return Ok(None);
        }
        let mut clock = if let Some(old) = saved {
            if input.is_some_and(|q| {
                q.start_hour.is_some_and(|h| h != old.clock.start_hour)
                    || q.schedule
                        .as_ref()
                        .is_some_and(|s| s != &old.clock.schedule)
            }) {
                return Err(
                    "cannot replace a running daily routine or shift its day origin".into(),
                );
            }
            if let Some(q)=input.filter(|q|q.nutrition.is_some() || q.meals.is_some() || q.drinks.is_some()) {
                if Plan::resolve(q,req,subject=="male_ref")? != old.clock.plan {
                    return Err("cannot replace a running nutrition plan".into());
                }
            }
            old.clock.clone()
        } else {
            let plan = Plan::resolve(input.unwrap(),req,subject=="male_ref")?;
            // A lone time-zero meal without a clock or activity schedule is
            // a rested challenge. Persist that distinction so legacy midnight
            // saves and explicit clock-time protocols retain their phase.
            let rested = input.is_some_and(|q| q.start_hour.is_none() && q.schedule.is_none())
                && plan.as_ref().is_some_and(Plan::single_challenge);
            Self {
                version: if rested { 4 } else if plan.is_some() { 3 } else { 2 },
                plan,
                motor: None,
                origin_us: at,
                start_hour: input.and_then(|q| q.start_hour).unwrap_or(if rested { 8 } else { 0 }),
                schedule: if rested {
                    vec![Change { minute: 0, state: Lying }]
                } else {
                    input.and_then(|q| q.schedule.clone()).unwrap_or_else(normal)
                },
            }
        };
        if clock.start_hour >= 24
            || clock.schedule.len() > 1440
            || clock.schedule.first().is_none_or(|x| x.minute != 0)
            || clock.schedule.iter().any(|s| s.minute >= 1440)
            || clock
                .schedule
                .windows(2)
                .any(|v| v[0].minute >= v[1].minute || v[0].state == v[1].state)
        {
            return Err("daily_life.schedule requires distinct consecutive states starting at minute 0 and increasing whole minutes below 1440".into());
        }
        let h = &req.systemic_homeostasis_t2.heat_loss;
        if h.posture.is_some()
            || req.systemic_homeostasis_t2.sleep_clock.enabled
            || req.autonomic.initial_posture_deg != 0.
            || req.autonomic.tilt_angle_deg != 0.
            || req.autonomic.tilt_start_min.is_some()
            || req.autonomic.muscle_pump_fraction != 0.
        {
            return Err(
                "daily_life cannot share manual posture, tilt, muscle pump or sleep protocols"
                    .into(),
            );
        }
        if h.mechanical_power_w > 0.
            || h.excess_metabolic_w > 0.
            || h.has_scheduled_work()
            || req.autonomic.exercise_drive > 0.
        {
            return Err("choose either daily activity or an explicit exercise protocol".into());
        }
        // Never erase or backdate an already credited meal. This daily
        // tracer supports one stable course. A read needs no new order.
        if clock.plan.as_ref().is_some_and(|p| !p.meals.is_empty()) && req.interval().duration_us > 0 {
            let rx = req.drugs.iter()
                .find(|d| d.id == "semaglutide" && d.dose_scale > 0.)
                .map(|d| (crate::life_clock::ticks(d.start_day), d.dose_scale.to_string()))
                .filter(|(start, _)| *start < req.interval().end_us());
            if clock.motor.is_some() && clock.motor != rx {
                return Err("daily meals require the original semaglutide course on continuation".into());
            }
            if clock.motor.is_none() && saved.is_some() && rx.as_ref().is_some_and(|(t, _)| *t < at) {
                return Err("cannot backdate semaglutide across saved daily meals".into());
            }
            clock.motor = rx;
        }
        Ok(Some(clock))
    }
    fn local_us(&self, at: u64) -> u64 {
        ((at - self.origin_us) % DAY_US + u64::from(self.start_hour) * HOUR) % DAY_US
    }
    fn end(&self, i: usize) -> u64 {
        self.schedule.get(i + 1).map_or(DAY_US, |v| v.at())
    }
    // Shifted periodic antiderivative. Runtime depends on the number of daily
    // changes, not how many days the observer skipped or how often they read.
    fn totals(&self, at: u64) -> [u64; 6] {
        let start = u64::from(self.start_hour) * HOUR;
        let end = start + (at - self.origin_us);
        let mut out = [0; 6];
        for (i, v) in self.schedule.iter().enumerate() {
            let width = self.end(i) - v.at();
            let until =
                |t: u64| t / DAY_US * width + (t % DAY_US).saturating_sub(v.at()).min(width);
            out[v.state as usize] += until(end) - until(start);
        }
        out
    }
    pub(super) fn hour(&self, at: u64) -> f64 {
        self.local_us(at) as f64 / HOUR as f64
    }

    pub(crate) fn origin_us(&self) -> u64 {
        self.origin_us
    }

    pub(super) fn rested_meal(&self) -> bool {
        self.version == 4
    }

    pub(crate) fn schedule_key(&self) -> String {
        let bytes = serde_json::to_vec(&(self.origin_us, self.start_hour, &self.schedule))
            .expect("serializable daily schedule");
        crate::sha256::sha256_hex(&bytes)
    }

    pub(crate) fn is_asleep(&self, at: u64) -> bool {
        self.schedule[self.index(at)].state == Sleep
    }

    pub(crate) fn sleep_hours_24h(&self) -> f64 {
        let mut us = 0u64;
        for (i, v) in self.schedule.iter().enumerate() {
            if v.state == Sleep {
                us += self.end(i) - v.at();
            }
        }
        us as f64 / HOUR as f64
    }

    /// Minutes elapsed since start of the current contiguous `Sleep` episode,
    /// wrapping seamlessly across midnight on repeating schedules.
    pub(crate) fn sleep_elapsed_min(&self, at: u64) -> Option<f64> {
        let local = self.local_us(at);
        let k = self.index(at);
        if self.schedule[k].state != Sleep {
            return None;
        }
        let mut elapsed = local - self.schedule[k].at();
        let mut i = k;
        let n = self.schedule.len();
        for _ in 0..n {
            if self.schedule[i].at() == 0 {
                let prev = n - 1;
                if prev != i && self.schedule[prev].state == Sleep {
                    elapsed += DAY_US - self.schedule[prev].at();
                    i = prev;
                    continue;
                }
                break;
            }
            let prev = i - 1;
            if self.schedule[prev].state == Sleep {
                elapsed += self.end(prev) - self.schedule[prev].at();
                i = prev;
            } else {
                break;
            }
        }
        Some(elapsed as f64 / MINUTE as f64)
    }

    /// Minutes elapsed since the most recent `Sleep -> awake` transition.
    /// Returns `None` while asleep or when the schedule contains no sleep.
    pub(crate) fn woke_elapsed_min(&self, at: u64) -> Option<f64> {
        let local = self.local_us(at);
        let k = self.index(at);
        if self.schedule[k].state == Sleep || !self.schedule.iter().any(|s| s.state == Sleep) {
            return None;
        }
        let mut elapsed = local - self.schedule[k].at();
        let mut i = k;
        let n = self.schedule.len();
        for _ in 0..n {
            let prev = if i == 0 { n - 1 } else { i - 1 };
            if self.schedule[prev].state == Sleep {
                return Some(elapsed as f64 / MINUTE as f64);
            }
            elapsed += self.end(prev) - self.schedule[prev].at();
            i = prev;
        }
        None
    }

    pub(crate) fn circadian_sample(
        &self,
        at: u64,
        phase_advance_min: f64,
        mel_amp_rel: f64,
    ) -> crate::circadian_endocrine::ClockSample {
        if self.rested_meal() {
            return crate::circadian_endocrine::ClockSample::default();
        }
        let hour_circ = (self.hour(at) + phase_advance_min / 60.0).rem_euclid(24.0);
        crate::circadian_endocrine::ClockSample {
            has_daily_schedule: true,
            hour_circ,
            is_asleep: self.is_asleep(at),
            sleep_elapsed_min: self.sleep_elapsed_min(at),
            woke_elapsed_min: self.woke_elapsed_min(at),
            sleep_hours_24h: self.sleep_hours_24h(),
            sleep_pressure: self.sleep_pressure(at),
            mel_amp_rel,
            light_supp: 0.0,
        }
    }

    // Exact solution of the existing 0.5 min O2 response over a held target.
    // One day's exponential decays to zero at f64 precision. For any number
    // of complete days the last full cycle gives the maximum of the peaks
    // because the response starts at zero and the forcing is nonnegative.
    pub(super) fn oxygen(&self, at: u64) -> crate::systemic_homeostasis_t2::DailySample {
        let elapsed = at - self.origin_us;
        let day = |duration: u64, mut oxygen: f64, mut peak: f64| {
            let mut t = self.origin_us;
            while t < self.origin_us + duration {
                let i = self.index(t);
                let dt = (self.origin_us + duration - t).min(self.end(i) - self.local_us(t));
                let target = (self.schedule[i].state.mets() - 1.) * 3.5;
                let f = -(-(dt as f64) / (0.5 * MINUTE as f64)).exp_m1();
                oxygen += (target - oxygen) * f;
                peak = peak.max(oxygen);
                t += dt;
            }
            (oxygen, peak)
        };
        let (mut oxygen, mut peak) = (0., 0.);
        for _ in 0..(elapsed / DAY_US).min(2) {
            (oxygen, peak) = day(DAY_US, oxygen, peak);
        }
        (oxygen, peak) = day(elapsed % DAY_US, oxygen, peak);
        let times = self.totals(at);
        let gross = [Standing, Light, Walking]
            .into_iter()
            .map(|s| times[s as usize] as f64 / MINUTE as f64 * (s.mets() - 1.) * 3.5)
            .sum::<f64>();
        let state = self.schedule[self.index(at)].state;
        crate::systemic_homeostasis_t2::DailySample {
            posture: state.posture(),
            activity: state.activity(),
            extra_ml_kg_min: oxygen,
            peak_extra_ml_kg_min: peak,
            used_ml_kg: (gross - 0.5 * oxygen).max(0.),
            elapsed_us: elapsed,
        }
    }

    fn index(&self, at: u64) -> usize {
        self.schedule
            .partition_point(|v| v.at() <= self.local_us(at))
            - 1
    }
    // Same 3.5 and 50 mL/kg/min reference endpoints as work_reserve.
    // A scheduled gross load is independent of the crank and the drink.
    pub(super) fn drive(&self, at: u64) -> f64 {
        let met = self.schedule[self.index(at)].state.mets();
        (met - 1.) * 3.5 / (50. - 3.5)
    }

    pub(super) fn state_index(&self, at: u64) -> usize {
        self.schedule[self.index(at)].state as usize
    }

    pub(super) fn has_contractions(&self) -> bool {
        self.schedule
            .iter()
            .any(|v| matches!(v.state, Light | Walking))
    }

    pub(super) fn contraction(&self, at: u64) -> f64 {
        if at < self.origin_us {
            return 0.;
        }
        match self.schedule[self.index(at)].state {
            Light | Walking => self.drive(at),
            Sleep | Lying | Sitting | Standing => 0.,
        }
    }

    // Exact solution of d(theta)/dt=(target-theta)/15 seconds.
    // The initial state has already been held. Integrate backwards over
    // complete prescribed edges, never from the latest read or resume.
    pub(super) fn posture(&self, at: u64) -> (f64, f64) {
        let t = at.max(self.origin_us);
        let (mut angle, pump) = self.schedule[self.index(t)].state.tilt();
        let mut cursor = t;
        let mut target = angle;
        while cursor > self.origin_us {
            let i = self.index(cursor);
            let edge = cursor.saturating_sub(self.local_us(cursor) - self.schedule[i].at());
            if edge <= self.origin_us || t - edge >= Self::HISTORY {
                break;
            }
            cursor = edge - 1;
            let before = self.schedule[self.index(cursor)].state.tilt().0;
            angle += (before - target) * (-((t - edge) as f64) / Self::TAU as f64).exp();
            target = before;
        }
        (angle.clamp(0., 90.), pump)
    }
    const TAU: u64 = 15_000_000;
    // Point samples still resolve forty time constants. Only the held
    // pressure and QT inputs use two stages before settling to the target.
    const HISTORY: u64 = 40 * Self::TAU;
    const INITIAL: u64 = 2 * Self::TAU;
    const SETTLED: u64 = 6 * Self::TAU;

    fn segment(&self, t: u64) -> (u64, u64) {
        let i = self.index(t);
        let local = self.local_us(t);
        let edge = t.saturating_sub(local - self.schedule[i].at()).max(self.origin_us);
        (edge, t + (self.end(i) - local))
    }

    pub(super) fn target(&self, at: u64) -> (f64, f64) {
        self.schedule[self.index(at)].state.tilt()
    }

    // Integrate the exponential response over a physical hold [a,b).
    // Schedule boundaries can shorten either stage. An observation or
    // fractional restart must never shorten the averaging interval.
    pub(super) fn tilt_holds(&self, edge: u64) -> impl Iterator<Item = (u64, (f64, f64))> {
        let (_, stop) = self.segment(edge);
        let (angle, pump) = self.target(edge);
        let delta = self.posture(edge).0 - angle;
        let span = (stop - edge).min(Self::SETTLED);
        [(0, Self::INITIAL), (Self::INITIAL, Self::SETTLED)]
            .into_iter()
            .filter(move |&(a, _)| delta != 0. && a < span)
            .map(move |(a, b)| {
                let b = b.min(span);
                let width = (b - a) as f64 / Self::TAU as f64;
                let mean = (-(a as f64) / Self::TAU as f64).exp() * -(-width).exp_m1() / width;
                (edge + b, (angle + delta * mean, pump))
            })
    }

    fn hold(&self, t: u64) -> ((f64, f64), u64) {
        let (edge, stop) = self.segment(t);
        if t - edge < Self::SETTLED {
            if let Some((until, pose)) = self.tilt_holds(edge).find(|&(until, _)| t < until) {
                return (pose, until);
            }
        }
        (self.target(t), stop)
    }

    pub(super) fn held_pose(&self, t: u64) -> (f64, f64) {
        self.hold(t).0
    }

    pub(super) fn knots(&self, start: u64, end: u64, minutes: f64) -> Vec<super::loops::WorkKnot> {
        let mut work = Vec::new();
        // A zero read exactly at a boundary needs the preceding hold.
        let mut t = if start == end && start > self.origin_us {
            start - 1
        } else {
            start
        };
        loop {
            let (at, next) = self.segment(t);
            let reserve = self.drive(t);
            work.push(super::loops::WorkKnot {
                at,
                reserve,
                exercise_drive: reserve,
                minutes,
            });
            if next >= end {
                break;
            }
            t = next;
        }
        work
    }

    // Advance only over the time actually spent at each preceding workload.
    // The observation applies a possible new RR target with zero duration.
    // Cache within this call only. A static host can reuse a beat per state.
    pub(super) fn qt_history(
        &self,
        start: u64,
        end: u64,
        mut prior: Option<crate::ecg_synthesis::Memory>,
        mut heart_rate: impl FnMut(f64, bool, (f64, f64)) -> f64,
    ) -> Option<crate::ecg_synthesis::Memory> {
        let mut t = start;
        let mut rates = std::collections::HashMap::new();
        let mut previous_day = None;
        while t < end {
            let i = self.index(t);
            let local = self.local_us(t);
            // Once the repeated full-day transform leaves the exact memory
            // unchanged we may skip whole cycles, retaining the final tail.
            if local == 0 {
                if previous_day == Some(prior) {
                    t += (end - t) / DAY_US * DAY_US;
                    if t == end {
                        break;
                    }
                }
                previous_day = Some(prior);
            }
            let (pose, stop) = self.hold(t);
            let next = end.min(stop);
            let key = (
                self.schedule[i].state as usize,
                pose.0.to_bits(),
                pose.1.to_bits(),
            );
            let rr = *rates
                .entry(key)
                .or_insert_with(|| 60000. / heart_rate(self.drive(t), self.is_asleep(t), pose).clamp(20., 300.));
            prior = Some(crate::ecg_synthesis::Memory::advance(prior, rr, next - t));
            t = next;
        }
        prior
    }

    // Integrate the same two-process homeostatic pressure law as the sleep
    // assay (16 h awake, 5 h asleep). Compose affine maps so the cost stays
    // independent of the number of complete days, including across midnight.
    fn sleep_pressure(&self, at: u64) -> f64 {
        if self.rested_meal() {
            return crate::circadian_endocrine::ClockSample::default().sleep_pressure;
        }
        let elapsed = at - self.origin_us;
        let map = |duration: u64| {
            let mut t = self.origin_us;
            let stop = t + duration;
            let (mut a, mut b) = (1., 0.);
            while t < stop {
                let i = self.index(t);
                let dt = (stop - t).min(self.end(i) - self.local_us(t));
                let sleep = self.schedule[i].state == Sleep;
                let decay = (-(dt as f64) / (HOUR as f64 * if sleep { 5. } else { 16. })).exp();
                a *= decay;
                b = b * decay + if sleep { 0. } else { 1. - decay };
                t += dt;
            }
            (a, b)
        };
        let n = elapsed / DAY_US;
        let mut pressure = 0.25;
        if self.version >= 2 {
            // The exemplar is a recurring day. Start at the fixed point
            // for this phase. V1 saves retain their explicit 0.25 origin.
            let (a, b) = map(DAY_US);
            pressure = b / (1. - a);
        } else if n > 0 {
            let (a, b) = map(DAY_US);
            let k = a.powf(n as f64);
            pressure = pressure * k + b * (1. - k) / (1. - a);
        }
        let (a, b) = map(elapsed % DAY_US);
        pressure * a + b
    }
    fn met_hours(&self, at:u64)->f64 {
        let u=self.totals(at);
        [Sleep, Lying, Sitting, Standing, Light, Walking]
            .into_iter()
            .map(|s| u[s as usize] as f64 / 1e6 * s.mets() / 3600.)
            .sum()
    }
    pub(super) fn attach(&self, at: u64, subject: &str, out: &mut Value) {
        let local = self.local_us(at);
        let k = self.schedule.partition_point(|v| v.at() <= local) - 1;
        let state = self.schedule[k].state;
        let u = self.totals(at);
        let seconds = |s: State| u[s as usize] as f64 / 1e6;
        let met_hours = self.met_hours(at);
        out["daily_life"] = json!({
            "version":self.version,"start_hour":self.start_hour,"origin_us":self.origin_us,
            "default_duration_limit_days":null,
            "duration_scope":"Duration does not select the routine. Saved clocks retain their original plan.",
            "elapsed_us":at-self.origin_us,"host_us":at,"local_second":local as f64/1e6,
            "state":state,"posture":state.posture(),"activity":state.activity(),
            "segment_index":k,"segment_elapsed_us":local-self.schedule[k].at(),
            "schedule":self.schedule,"met":state.mets(),"met_hours":met_hours,
            "walking_distance_m":seconds(Walking)*2.5*1609.344/3600.,
            "totals_seconds":{"sleep":seconds(Sleep),"rest":seconds(Lying)+seconds(Sitting)+seconds(Standing),
                "light":seconds(Light),"walking":seconds(Walking)},
            "posture_seconds":{"lying":seconds(Sleep)+seconds(Lying),"sitting":seconds(Sitting),
                "standing_still":seconds(Standing),"upright_active":seconds(Light)+seconds(Walking)},
            "homeostatic_sleep_pressure":self.sleep_pressure(at),
            "sleep_pressure_origin":if self.rested_meal() {"rested_morning"}else if self.version==1 {"legacy_0.25"}else{"repeating_day"},
            "oxygen_demand_ml_kg_min":state.mets()*3.5,"exercise_drive":self.drive(at),
            "scope":"Illustrative routine. The scheduled metabolic load drives cardiac effort. Clock phase drives the brain report. Distance assumes level walking at 2.5 mph. Sleep pressure is modelled separately from blood pressure and urine. Thermal and ventilation assays retain their own inputs."
        });
        if self.plan.is_none() {
            out["daily_life"]["nutrition"]=json!({"mode":"activity_only",
                "scope":"Posture and activity only. Independent GI, fluid and maintenance inputs keep their own settings."});
        }
        if let Some(cp) = out.get_mut("life_checkpoint").filter(|v| v.is_object()) {
            cp["daily_clock"] =
                json!({"clock":self,"through_us":at,"digest":self.digest(subject,at)});
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn speed124b_activity_edges_keep_transients() {
        let c = Clock {
            version: 1, plan: None, motor: None, origin_us: 0, start_hour: 0,
            schedule: normal(),
        };
        let knots = c.knots(0, DAY_US, 0.);
        assert_eq!(knots.len(), c.schedule.len());
        let mut short = 0;
        for k in &knots {
            let mut from = k.at;
            for (until, pose) in c.tilt_holds(k.at) {
                short += 1;
                assert_eq!(pose, c.held_pose(until - 1));
                assert_eq!(pose, c.held_pose(from));
                let target = c.target(k.at).0;
                let width = (until - from) as f64 / Clock::TAU as f64;
                let integral = target * width + c.posture(from).0 - c.posture(until).0;
                assert!((pose.0 * width - integral).abs() < 1e-12);
                from = until;
                let cut = until - 12345;
                assert_eq!(c.knots(cut, cut + 1, 0.)[0].at, k.at);
            }
        }
        assert!(short > 0);
        println!("activity segments={} transient holds={short}", knots.len());
        let t = knots.iter().find(|k| c.tilt_holds(k.at).count() == 2).unwrap().at;
        let end = t + Clock::SETTLED;
        assert_ne!(c.posture(end), c.target(t));
        assert_eq!(c.held_pose(end), c.target(t));
    }

    #[test]
    fn speed124c_uniform_anchor_and_work_boundaries() {
        use crate::{living_body::step_string, research::ResearchEngine};
        use serde_json::{json, Value};
        let e = ResearchEngine::from_json(
            include_str!("../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            let run = |seconds: f64, checkpoint: &Value| {
                let mut q = json!({"subject":subject,"elapsed_seconds":seconds,
                    "emit_checkpoint":true,"checkpoint":checkpoint,"report_renal_interval":true});
                if checkpoint.is_null() {
                    q["daily_life"] = json!({"enabled":true,"nutrition":"standard"});
                }
                serde_json::from_str::<Value>(&step_string(&e, &q.to_string()).unwrap()).unwrap()
            };
            let urine = |x: &Value| x["conservation_bus"]["urine_ml"].as_f64().unwrap();
            let full = run(86400., &Value::Null);
            for cut in [601.125, 25200., 25761.125, 45862.75, 81782.375] {
                let part = run(cut, &Value::Null);
                let saved = &part["life_checkpoint"];
                if cut == 601.125 {
                    assert_eq!(saved["stage1"]["anchor"]["elapsed_us"], 600_000_000);
                }
                let zero = run(0., saved);
                let tail = run(86400. - cut, &zero["life_checkpoint"]);
                for key in ["stage1", "iron_v2", "hematopoiesis"] {
                    assert!(saved.get(key).is_some());
                    assert!(saved[key] == zero["life_checkpoint"][key], "zero {subject} {cut} {key}");
                    assert!(tail["life_checkpoint"][key] == full["life_checkpoint"][key],
                        "resume {subject} {cut} {key}");
                }
                assert_eq!(urine(&zero), 0.);
                assert!((urine(&part) + urine(&tail) - urine(&full)).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn daily_clock_periodic() {
        let c = Clock {
            version: 1,
            plan: None,
            motor: None,
            origin_us: 12345,
            start_hour: 23,
            schedule: normal(),
        };
        let full = c.totals(c.origin_us + DAY_US);
        assert_eq!(full.iter().sum::<u64>(), DAY_US);
        assert_eq!(full[Sleep as usize], 8 * HOUR);
        assert_eq!(full[Walking as usize], 80 * MINUTE);
        assert!(full[Standing as usize] < HOUR);
        assert_eq!(
            c.totals(c.origin_us + 3650 * DAY_US),
            full.map(|v| v * 3650)
        );
        for change in &c.schedule {
            let at = c.origin_us + HOUR + change.at();
            assert_eq!(c.local_us(at), change.at());
            let k = change.state as usize;
            assert_eq!(c.totals(at + 1)[k], c.totals(at)[k] + 1);
            assert_eq!(c.totals(at - 1).iter().sum::<u64>(), at - c.origin_us - 1);
        }
    }
}


/// Repeatable public end-to-end timing probe. Explicitly run with --ignored
/// in the same native profile for both revisions. No clocks in the engine.
#[test]
#[ignore]
fn speed124b_day() {
    use crate::{living_body::step_string, research::ResearchEngine, sha256::sha256_hex};
    let e = ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    ).unwrap();
    for subject in ["female_ref", "male_ref"] {
        for days in [1, 3] {
            let input = serde_json::json!({"subject":subject, "horizon_days":days}).to_string();
            let run = || {
                let start = std::time::Instant::now();
                let raw = step_string(&e, &input).unwrap();
                (start.elapsed().as_secs_f64()*1000., raw)
            };
            let (first, raw) = run();
            let mut times = [0.; 3];
            for t in &mut times {
                let (ms, warm) = run();
                *t = ms;
                assert_eq!(warm.as_bytes()==raw.as_bytes(), true, "repeated output changed");
            }
            let mut sorted = times;
            sorted.sort_by(f64::total_cmp);
            println!("native {subject} days={days} first_ms={first} warm_ms={times:?} median_ms={} bytes={} sha={}",
                sorted[1], raw.len(), sha256_hex(raw.as_bytes()));
            let x:serde_json::Value = serde_json::from_str(&raw).unwrap();
            for path in ["/conservation_bus/snapshot/stocks","/iron_heme/iron_v2",
                "/daily_life","/gi_transit","/cerebral_autoregulation","/ecg"] {
                if let Some(v)=x.pointer(path) {
                    println!("digest {subject} {days} {path} {}",sha256_hex(v.to_string().as_bytes()));
                }
            }
            println!("stocks {subject} {days} {}",x["conservation_bus"]["snapshot"]["stocks"]);
        }
    }
}
