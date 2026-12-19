//! Oral delivery from an immutable half-minute heat schedule. The thermal
//! model supplies only gut absorption. The circulation owns all later
//! distribution, renal loss and maintenance when its full ledger is live.
use super::{Balance, HeatLossInput, SystemicHomeostasisT2Context as Context};
use serde::{Deserialize, Serialize};
const MIN: u64 = 60_000_000;
const STEP: u64 = MIN / 2;

// The source and a replayed partial cell must perform the same conversion.
// Converting the integer remainder instead can change the last few bits
// and invalidate a saved solver preview.
pub(super) fn step_minutes(end_min: f64, start_min: f64) -> f64 {
    (end_min - start_min).min(0.5)
}

#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub(crate) enum Law {
    #[default]
    OralV1,
    OralV2,
    OralV3,
    OralV4,
    OralV5,
    OralV6,
}

impl Law {
    fn legacy(&self) -> bool { *self == Self::OralV1 }
}

// Keep the thermal source at its entry conditions. A later change in the
// receiving kidney must not reconstruct earlier absorption from its endpoint.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Source {
    origin_us: u64,
    gfr: String,
    sweat: String,
    signature: String,
    #[serde(default, skip_serializing_if = "Law::legacy")]
    law: Law,
}

impl Source {
    fn sign(&self, stimulus: &str, male: bool) -> String {
        crate::sha256::sha256_hex(
            format!(
                "{}|{}|{}|{}|{}|{}",
                match self.law {
                    Law::OralV1 => "oral_v1",
                    Law::OralV2 => "oral_v2",
                    Law::OralV3 => "oral_v3",
                    Law::OralV4 => "oral_v4",
                    Law::OralV5 => "oral_v5",
                    Law::OralV6 => "oral_v6",
                },
                male, self.origin_us, self.gfr, self.sweat, stimulus
            )
            .as_bytes(),
        )
    }

    pub(crate) fn new(origin_us: u64, gfr: f64, sweat: f64, stimulus: &str, male: bool) -> Self {
        let mut source = Self {
            origin_us,
            gfr: gfr.to_string(),
            sweat: sweat.to_string(),
            signature: String::new(),
            law: Law::OralV6,
        };
        source.signature = source.sign(stimulus, male);
        source
    }

    pub(crate) fn check(
        &self,
        stimulus: &str,
        male: bool,
        cursor: u64,
        age: u64,
    ) -> Result<(), String> {
        if self.origin_us.checked_add(age) != Some(cursor)
            || self.signature != self.sign(stimulus, male)
            || [&self.gfr, &self.sweat]
                .iter()
                .any(|s| s.parse::<f64>().map_or(true, |x| !x.is_finite() || x < 0.))
        {
            return Err("invalid scheduled drink source or clock".into());
        }
        Ok(())
    }
}

impl HeatLossInput {
    pub(crate) fn saved_protocol(stimulus: &str) -> Result<Self, String> {
        // The signed internal serialization includes absent challenges as
        // null. The public reader requires numbers when these keys occur.
        // Restore absence only in this copy. Keep numeric zero and the
        // authenticated bytes intact.
        let mut value: serde_json::Value =
            serde_json::from_str(stimulus).map_err(|_| "invalid saved drink protocol")?;
        let fields = value.as_object_mut().ok_or("invalid saved drink protocol")?;
        for key in [
            "pyrogenic_il6_pg_ml",
            "pyrogenic_il1b_tnf_01",
            "sepsis_severity_01",
            "antipyretic_block_01",
            "septic_shock_perfusion_collapse_01",
        ] {
            if fields.get(key).is_some_and(serde_json::Value::is_null) {
                fields.remove(key);
            }
        }
        let mut prior: HeatLossInput =
            serde_json::from_value(value).map_err(|_| "invalid saved drink protocol")?;
        prior.check_schedule()?;
        prior.enabled = true;
        Ok(prior)
    }
}

impl Source {
    // A disabled, independent or replacement window cannot discard water
    // or electrolytes. Replay the original source through the exact cut.
    pub(crate) fn check_detach(&self, prior: &HeatLossInput, age: u64, male: bool) -> Result<(), String> {
        if age <= prior.first_drink_us().ok_or("missing saved drink")? {
            return Ok(());
        }
        let trace = Trace::new(prior, self, age, male)?;
        let last = trace.samples.steps.last().ok_or("missing saved gut state")?;
        if last.gut.iter().any(|&amount| amount != 0.) {
            return Err("unabsorbed scheduled drink remains in the gut. Continue the saved heat history or restart from before intake".into());
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Default, Debug, Serialize)]
pub(crate) struct Amount {
    pub water_ml: f64,
    pub sodium_mmol: f64,
    pub potassium_mmol: f64,
}

#[derive(Clone, Copy)]
struct Left {
    absorbed: Amount,
    gut: [f64; 3],
    deficit_ml: f64,
}

#[derive(Default)]
pub(super) struct Samples {
    pub(super) sweat_deliveries: Option<Vec<(f64, f64, f64, f64)>>,
    steps: Vec<Left>,
    serial: Vec<Transit>,
    // The original per-cell operands avoid reconstructing a small last
    // transfer by subtracting two large cumulative amounts.
    pub(super) deliveries: Vec<(f64, f64, f64)>,
}
impl Samples {
    pub(super) fn push(
        &mut self,
        b: &Balance,
        water_ml: f64,
        sodium_mmol: f64,
        potassium_mmol: f64,
    ) {
        self.steps.push(Left {
            absorbed: Amount {
                water_ml,
                sodium_mmol,
                potassium_mmol,
            },
            gut: [b.gut_ml, b.skin_bed.gut_na, b.skin_bed.gut_k],
            deficit_ml: b.deficit_ml,
        });
    }
}

// Exact solution of dG/dt = u - aG, dI/dt = aG - bI on a constant
// drinking interval. All coordinates are amounts (mL, mmol Na, mmol K).
// Mudie et al. (PMID 25115349) measured a gastric T50 of 13 +/- 1 min.
// Keep the existing dilute gastric half-time. The 15 min intestinal mean
// residence is a development hypothesis, NOT an additional half-life
// measured by the whole-drink tracer study (PMID 21997675).
const GASTRIC: f64 = std::f64::consts::LN_2 / 12.;
const INTESTINAL: f64 = 1. / 15.;

#[derive(Clone, Copy, Default)]
struct Transit {
    start_min: f64,
    gastric: [f64; 3],
    small: [f64; 3],
    intake: [f64; 3],
    carry: [f64; 3],
    served: [f64; 3],
}

impl Transit {
    fn advance(&mut self, sip: [f64; 3], dt: f64, previous: Amount, gastric: f64, intestinal: f64) -> Left {
        let x = gastric * dt;
        let y = intestinal * dt;
        let eg = (-x).exp();
        let ei = (-y).exp();
        // Uniform intake over dt, never a bolus at the left edge.
        let mean = |z: f64| -(-z).exp_m1() / z;
        let sip_g = mean(x);
        let sip_i = x * (sip_g - mean(y)) / (y - x);
        let g_i = x * eg * mean(y - x);
        let mut paid = [previous.water_ml, previous.sodium_mmol, previous.potassium_mmol];
        let mut gut = [0.; 3];
        for j in 0..3 {
            (self.intake[j], self.carry[j]) = crate::conservation_bus::credited(
                self.intake[j], sip[j], self.carry[j],
            );
            self.small[j] = self.small[j] * ei + self.gastric[j] * g_i + sip[j] * sip_i;
            self.gastric[j] = self.gastric[j] * eg + sip[j] * sip_g;
            // Absorption is the complement of both stores. At the last
            // representable bit a receipt can neither reverse nor exceed
            // the input. Detachment uses this same unposted inventory.
            let remaining = self.gastric[j] + self.small[j];
            paid[j] = (self.intake[j] - remaining).max(paid[j]).min(self.intake[j]);
            gut[j] = self.intake[j] - paid[j];
        }
        Left {
            absorbed: Amount { water_ml: paid[0], sodium_mmol: paid[1], potassium_mmol: paid[2] },
            gut,
            deficit_ml: 0.,
        }
    }
}

impl Samples {
    // The signed history already persists every input and the source clock.
    // Reconstruct both stores on that clock, retaining the left edges for
    // fractional bus queries. No checkpoint inventory or second debit.
    fn serial(h: &HeatLossInput) -> (Self, f64) {
        let mut residual = 0_f64;
        let mut samples = Self::default();
        let mut state = Transit::default();
        let mut left = Left { absorbed: Amount::default(), gut: [0.; 3], deficit_ml: 0. };
        let mut skin = super::thermal::Skin::default();
        let mut current = h.clone();
        let mut period = None;
        let mut opening = state;
        for step in h.thermal_ticks(false) {
            // Anchor the integral at the start of each constant-rate
            // period, including gaps. Thirty rounded 1/30 doses need
            // not sum to the prescribed volume, even with TwoSum.
            let selected = skin.select_work(h, &mut current, step.minute);
            if selected != period {
                period = selected;
                opening = state;
                opening.start_min = step.minute;
            }
            samples.steps.push(left);
            samples.serial.push(opening);
            state = opening;
            let elapsed = step.elapsed - opening.start_min;
            skin.oral = [0.; 3];
            skin.interval(h, &mut current, step.minute, elapsed);
            let prior = left.absorbed;
            left = state.advance(skin.oral, elapsed, prior, GASTRIC, INTESTINAL);
            let paid = left.absorbed;
            for (j, v) in [paid.water_ml, paid.sodium_mmol, paid.potassium_mmol].into_iter().enumerate() {
                let error = (v + state.gastric[j] + state.small[j] - state.intake[j]).abs();
                residual = residual.max(error);
            }
            samples.deliveries.push((
                left.absorbed.water_ml - prior.water_ml,
                left.absorbed.sodium_mmol - prior.sodium_mmol,
                left.absorbed.potassium_mmol - prior.potassium_mmol,
            ));
        }
        samples.steps.push(left);
        (samples, residual)
    }
}

// The old 12 min half-time described the *whole* dilute oral path.
// Preserve that path's mean residence time, rather than adding a second
// delay on top. Allocate one minute (the interval from 12 to the upper
// estimate of 13 min, PMID 21997675) to the intestinal stage. This split
// is a reduced-model assumption, not a separately measured gut rate.
const SMALL_MEAN_MIN: f64 = 1.;
const PYLORIC: f64 = 1. / (1. / GASTRIC - SMALL_MEAN_MIN);

impl Transit {
    // The v1 pressure-limited capacity acts in series. Throttle the
    // upstream flow to that same capacity, so the intestine cannot
    // become an unbounded queue even during a large bolus. Use one
    // smooth saturation, with the coefficient frozen at the predicted
    // midpoint, and integrate the serial transfer analytically. When
    // pressure rises, any excess intestinal outflow (including salts)
    // waits in that pool. Do not apply another smooth attenuation.
    fn bounded(&mut self, served: [f64; 3], dt: f64, left: Left, male: bool) -> Left {
        let sip = std::array::from_fn(|j| served[j] - self.served[j]);
        self.served = served;
        let kg = if male { 75. } else { 63. }; // Balance::new thermal reference
        let expansion = (-left.deficit_ml / (kg * 3.)).clamp(0., 1.);
        let ceiling = 25. - 9. * expansion;
        let rate = |v: f64| PYLORIC / (1. + (PYLORIC * v / ceiling).powi(2)).sqrt();
        let g = self.gastric[0];
        let midpoint = g + 0.5 * (sip[0] - rate(g) * g * dt);
        let mut next = self.advance(sip, dt, left.absorbed, rate(midpoint), 1. / SMALL_MEAN_MIN);
        let capacity = dt * ceiling;
        let potential = next.absorbed.water_ml - left.absorbed.water_ml;
        if potential > capacity {
            let fraction = capacity / potential;
            let before = left.absorbed;
            let [water, na, k] = [before.water_ml, before.sodium_mmol, before.potassium_mmol];
            let a = &mut next.absorbed;
            for (j, (paid, prior)) in [
                (&mut a.water_ml, water), (&mut a.sodium_mmol, na), (&mut a.potassium_mmol, k),
            ].into_iter().enumerate() {
                let held = (*paid - prior) * (1. - fraction);
                self.small[j] += held;
                *paid -= held;
                next.gut[j] = self.intake[j] - *paid;
            }
        }
        next
    }
}

// Only present during the signed source pass. The thermal solver calls
// deliver once per tick, before updating plasma deficit. Published traces
// are immutable and retain the accepted cells, never the predictor.
#[derive(Default)]
struct Recording {
    state: Transit,
    plan: Vec<(f64, [f64; 3])>,
    samples: Samples,
    residual: f64,
}

impl Recording {
    fn tick(&mut self, trace: &Trace, tick: usize, b: &mut Balance) -> (f64, f64, f64) {
        let start = tick as f64 * 0.5;
        let end = trace.protocol.elapsed_min.min(start + 0.5);
        let left = self.samples.steps.last_mut().unwrap();
        left.deficit_ml = b.deficit_ml;
        let left = *left;
        let (origin, served) = self.plan[tick];
        if origin != self.state.start_min {
            self.state.start_min = origin;
            self.state.served = [0.; 3];
        }
        self.samples.serial.push(self.state);
        let next = self.state.bounded(served, end - start, left, trace.ctx.is_male);
        let a = next.absorbed;
        for (j, v) in [a.water_ml, a.sodium_mmol, a.potassium_mmol].into_iter().enumerate() {
            let error = (v + self.state.gastric[j] + self.state.small[j] - self.state.intake[j]).abs();
            self.residual = self.residual.max(error);
        }
        self.samples.steps.push(next);
        [b.gut_ml, b.skin_bed.gut_na, b.skin_bed.gut_k] = next.gut;
        let delivered = (
            a.water_ml - left.absorbed.water_ml,
            a.sodium_mmol - left.absorbed.sodium_mmol,
            a.potassium_mmol - left.absorbed.potassium_mmol,
        );
        self.samples.deliveries.push(delivered);
        delivered
    }
}

pub(crate) struct Trace {
    bounded: bool,
    pub(crate) law: Law,
    recording: Option<Box<std::cell::RefCell<Recording>>>,
    pub key: String,
    pub first_us: u64,
    origin: u64,
    through: u64,
    protocol: HeatLossInput,
    ctx: Context,
    samples: Samples,
}

impl Trace {
    pub(crate) fn new(
        h: &HeatLossInput,
        source: &Source,
        age: u64,
        male: bool,
    ) -> Result<Self, String> {
        let mut protocol = h.clone();
        protocol.elapsed_min = age as f64 / MIN as f64;
        let ctx = Context {
            is_male: male,
            gfr_ml_min: source.gfr.parse().map_err(|_| "invalid oral source GFR")?,
            sweat_capacity_rel: source
                .sweat
                .parse()
                .map_err(|_| "invalid oral source sweat capacity")?,
            // None of the following fields enters scheduled heat exchange.
            albumin_g_dl: 0.,
            sleep_phase_advance_min: 0.,
            sleep_mel_amp_rel: 1.,
            airway_mucociliary_vel_scale: 1.,
        };
        if !source.law.legacy() {
            return Self::serial_trace(protocol, ctx, source, age);
        }
        let mut samples = Samples::default();
        let (_, residual) = super::eval_heat_loss_traced(&protocol, ctx, Some(&mut samples), None, None);
        if !residual.is_finite()
            || residual >= 1e-9
            || samples.steps.len() != age.div_ceil(STEP) as usize + 1
            || samples.deliveries.len() + 1 != samples.steps.len()
        {
            return Err("invalid scheduled absorption trace".into());
        }
        let first = h.first_drink_us().ok_or("missing scheduled drink")?;
        Ok(Self {
            key: source.signature.clone(),
            first_us: source.origin_us + first,
            origin: source.origin_us,
            through: source.origin_us + age,
            protocol,
            ctx,
            samples,
            bounded: false,
            law: Law::OralV1,
            recording: None,
        })
    }

    fn serial_trace(protocol: HeatLossInput, ctx: Context, source: &Source, age: u64) -> Result<Self, String> {
        let first = protocol.first_drink_us().ok_or("missing scheduled drink")?;
        let mut trace = Self {
            key: source.signature.clone(),
            first_us: source.origin_us + first,
            origin: source.origin_us,
            through: source.origin_us + age,
            protocol: protocol.clone(),
            ctx,
            samples: Samples::default(),
            bounded: matches!(source.law, Law::OralV3 | Law::OralV4 | Law::OralV5 | Law::OralV6),
            law: source.law,
            recording: None,
        };
        if trace.bounded {
            let mut pass = Recording::default();
            pass.samples.steps.push(Left { absorbed: Amount::default(), gut: [0.; 3], deficit_ml: 0. });
            let mut current = protocol.clone();
            let mut skin = super::thermal::Skin::default();
            let mut period = None;
            let mut origin = 0.;
            for step in protocol.thermal_ticks(false) {
                let selected = skin.select_work(&protocol, &mut current, step.minute);
                if selected != period {
                    period = selected;
                    origin = step.minute;
                }
                skin.oral = [0.; 3];
                skin.interval(&protocol, &mut current, step.minute, step.elapsed - origin);
                pass.plan.push((origin, skin.oral));
            }
            trace.recording = Some(Box::new(std::cell::RefCell::new(pass)));
            // Use the same scheduled thermal observer as the host. All other
            // observations are disabled, and only this recording pays the gut.
            let thermal = super::SystemicHomeostasisT2Input {
                heat_loss: protocol.clone(),
                ..Default::default()
            };
            let err = super::evaluate_observation(&thermal, ctx, Some(&trace))
                .max_conservation_error.ok_or("missing scheduled heat exchange")?;
            let pass = trace.recording.take().unwrap().into_inner();
            if !err.is_finite() || !pass.residual.is_finite() || err.max(pass.residual) >= 1e-9 {
                return Err("invalid scheduled absorption trace".into());
            }
            trace.accept_samples(pass.samples, age)?;
        } else {
            let (samples, residual) = Samples::serial(&protocol);
            if !residual.is_finite() || residual >= 1e-9 {
                return Err("invalid scheduled absorption trace".into());
            }
            trace.accept_samples(samples, age)?;
        };
        Ok(trace)
    }

    fn accept_samples(&mut self, samples: Samples, age: u64) -> Result<(), String> {
        if samples.steps.len() != age.div_ceil(STEP) as usize + 1
            || samples.deliveries.len() + 1 != samples.steps.len()
        {
            return Err("invalid scheduled absorption trace".into());
        }
        self.samples = samples;
        Ok(())
    }

    pub(crate) fn check_window(&self, input: &HeatLossInput, male: bool) -> Result<(), String> {
        if input.elapsed_min != self.protocol.elapsed_min || self.ctx.is_male != male
            || input.history != self.protocol.history
        {
            return Err("scheduled absorption and thermal observation windows differ".into());
        }
        Ok(())
    }

    // The skin bed has recorded intake. Consume only the signed source's
    // transfer, and retain that source's exact residual gut inventory.
    pub(super) fn deliver(&self, tick: usize, b: &mut Balance) -> (f64, f64, f64) {
        if let Some(pass) = &self.recording {
            return pass.borrow_mut().tick(self, tick, b);
        }
        [b.gut_ml, b.skin_bed.gut_na, b.skin_bed.gut_k] = self.samples.steps[tick + 1].gut;
        self.samples.deliveries[tick]
    }

    pub(crate) fn finished_at(&self, us: u64) -> bool {
        let Some(offset) = us.checked_sub(self.origin) else { return false };
        // Conservatively keep the source if it emptied during an incomplete
        // half-minute cell. Never infer clearance from a tiny receipt.
        self.protocol.last_sip_us().is_some_and(|last| last <= offset)
            && self.samples.steps.get((offset / STEP) as usize)
                .is_some_and(|s| s.gut == [0.; 3])
    }

    fn cumulative(&self, us: u64) -> Amount {
        if us <= self.first_us {
            return Amount::default();
        }
        if us >= self.through {
            return self.samples.steps.last().unwrap().absorbed;
        }
        let offset = us - self.origin;
        let left = self.samples.steps[(offset / STEP) as usize];
        if offset % STEP == 0 {
            return left.absorbed;
        }
        // Only the final fractional step is recomputed, from the same
        // starting gut and plasma deficit and the original mixing law.
        let mut b = Balance::new(self.ctx, &self.protocol);
        [b.gut_ml, b.skin_bed.gut_na, b.skin_bed.gut_k] = left.gut;
        b.deficit_ml = left.deficit_ml;
        let t = (offset / STEP) as f64 * 0.5;
        let dt = step_minutes(offset as f64 / MIN as f64, t);
        let mut h = self.protocol.clone();
        if let Some(mut state) = self.samples.serial.get((offset / STEP) as usize).copied() {
            let elapsed = offset as f64 / MIN as f64 - state.start_min;
            b.skin_bed.interval(&self.protocol, &mut h, t, elapsed);
            if self.bounded {
                return state.bounded(b.skin_bed.oral, dt, left, self.ctx.is_male).absorbed;
            }
            return state.advance(b.skin_bed.oral, elapsed, left.absorbed, GASTRIC, INTESTINAL).absorbed;
        }
        let oral = b.skin_bed.interval(&self.protocol, &mut h, t, dt);
        let (v, na, k) = b.drink(oral, dt);
        Amount {
            water_ml: left.absorbed.water_ml + v,
            sodium_mmol: left.absorbed.sodium_mmol + na,
            potassium_mmol: left.absorbed.potassium_mmol + k,
        }
    }
    pub(crate) fn receipt(&self, start: u64, end: u64) -> Amount {
        let a = self.cumulative(start);
        let b = self.cumulative(end);
        Amount {
            water_ml: b.water_ml - a.water_ml,
            sodium_mmol: b.sodium_mmol - a.sodium_mmol,
            potassium_mmol: b.potassium_mmol - a.potassium_mmol,
        }
    }
}

// Shared temperature-neutral oral water transfer. Caller owns the gut stock.
pub(crate) fn absorb_water(gut: &mut f64, dt: f64, expansion: f64) -> f64 {
    if *gut <= 0. { return 0.; }
    let k = std::f64::consts::LN_2 / 12.;
    // Net portal delivery is slowed by rising venous backpressure.
    // A distended stomach can empty rapidly while a large water
    // surplus limits intestinal absorption. The gut is well mixed.
    let scale = (25. - 9. * expansion) / k;
    if *gut < 1e-8 {
        return std::mem::take(gut);
    }
    let primitive = |v: f64| {
        let r = (1. + v * v).sqrt();
        r + (v / (1. + r)).ln()
    };
    let mut u = *gut / scale;
    let mut at = primitive(u);
    let target = at - k * dt;
    for i in 0..4 {
        let prior = u;
        u *= ((target - at) / (1. + u * u).sqrt()).exp();
        // A bit-fixed Newton iterate repeats for all remaining passes.
        if i == 3 || u.to_bits() == prior.to_bits() { break; }
        at = primitive(u);
    }
    let delivered = *gut - u * scale;
    *gut -= delivered;
    delivered
}

// Immutable thermal forcing on the source clock. A fractional read uses
// just the overlapping portion of each canonical half-minute parcel.
// No local kidney, refill, replacement or urine transfer crosses this link.
pub(crate) struct SkinTrace {
    pub key: String,
    origin: u64,
    cells: Vec<(f64, f64, f64, f64)>,
}

impl SkinTrace {
    pub(crate) fn new(h: &HeatLossInput, origin: u64, age: u64, ctx: Context,
                      stimulus: &str, prefix: &[super::PostureSpan]) -> Result<Self, String> {
        let mut protocol = h.clone();
        protocol.posture_prefix = prefix.to_vec();
        let n = age.div_ceil(STEP);
        protocol.elapsed_min = n as f64 * 0.5;
        let mut samples = Samples { sweat_deliveries: Some(Vec::with_capacity(n as usize)),
            ..Samples::default() };
        if n > 0 {
            super::eval_heat_loss_traced(&protocol, ctx, Some(&mut samples), None, None);
        }
        let cells = samples.sweat_deliveries.unwrap();
        if cells.len() != n as usize || cells.iter().any(|&(a,b,c,t)|
            [a,b,c,t].iter().any(|x| !x.is_finite() || *x < 0.)) {
            return Err("invalid fluid_closure thermal trace".into());
        }
        let mut identity = format!("{origin}|{stimulus}|{:?}|{}", h.shared_sweat, ctx.sweat_capacity_rel);
        if !prefix.is_empty() {
            identity.push_str(&serde_json::to_string(prefix).map_err(|e| e.to_string())?);
        }
        let key = crate::sha256::sha256_hex(identity.as_bytes());
        Ok(Self { key, origin, cells })
    }

    pub(crate) fn sweat_slice(&self, start: u64, end: u64) -> Result<(Amount, f64), String> {
        let mut at = start.checked_sub(self.origin).ok_or("thermal clock precedes origin")?;
        let stop = end - self.origin;
        let mut a = Amount::default();
        let mut heat = 0.;
        while at < stop {
            let i = at / STEP;
            let next = ((i + 1) * STEP).min(stop);
            let &(water, na, k, degrees) = self.cells.get(i as usize).ok_or("missing sweat parcel")?;
            let f = (next - at) as f64 / STEP as f64;
            a.water_ml += water * f;
            a.sodium_mmol += na * f;
            a.potassium_mmol += k * f;
            heat += degrees * (next - at) as f64;
            at = next;
        }
        Ok((a, 37. + heat / (end - start).max(1) as f64))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn signed_law_preserves_v1_and_rejects_switches() {
        for male in [false, true] {
            let fresh = Source::new(40, 105., 1., "schedule", male);
            let mut wire = serde_json::to_value(&fresh).unwrap();
            assert_eq!(wire["law"], "oral_v6");
            let mut v5 = fresh.clone();
            v5.law = Law::OralV5;
            assert!(v5.check("schedule", male, 55, 15).is_err());
            v5.signature = v5.sign("schedule", male);
            assert_eq!(serde_json::to_value(&v5).unwrap()["law"], "oral_v5");
            v5.check("schedule", male, 55, 15).unwrap();
            let mut v4 = fresh.clone();
            v4.law = Law::OralV4;
            assert!(v4.check("schedule", male, 55, 15).is_err());
            v4.signature = v4.sign("schedule", male);
            assert_eq!(serde_json::to_value(&v4).unwrap()["law"], "oral_v4");
            v4.check("schedule", male, 55, 15).unwrap();
            let mut v3 = fresh.clone();
            v3.law = Law::OralV3;
            v3.signature = v3.sign("schedule", male);
            assert_eq!(serde_json::to_value(&v3).unwrap()["law"], "oral_v3");
            v3.check("schedule", male, 55, 15).unwrap();
            let mut v2 = fresh.clone();
            v2.law = Law::OralV2;
            v2.signature = v2.sign("schedule", male);
            assert_eq!(serde_json::to_value(&v2).unwrap()["law"], "oral_v2");
            v2.check("schedule", male, 55, 15).unwrap();
            fresh.check("schedule", male, 55, 15).unwrap();
            wire.as_object_mut().unwrap().remove("law");
            let edited: Source = serde_json::from_value(wire.clone()).unwrap();
            assert!(edited.check("schedule", male, 55, 15).is_err());
            wire["signature"] = json!(crate::sha256::sha256_hex(
                format!("oral_v1|{male}|40|105|1|schedule").as_bytes()
            ));
            let old: Source = serde_json::from_value(wire.clone()).unwrap();
            old.check("schedule", male, 55, 15).unwrap();
            assert_eq!(serde_json::to_value(old).unwrap(), wire);
        }
    }

    #[test]
    fn bateman_sip_closes_and_matches_integral() {
        // Independent integral of the two-exponential survival function
        // for a uniform 15 minute drink followed by an empty interval.
        let dose = [500., 25., 5.];
        let mut h: HeatLossInput = serde_json::from_value(json!({
            "enabled":true,"history":[{"start_min":0,"duration_min":15,"drink_ml":500,
                "drink_na_mmol_l":50,"drink_k_mmol_l":10}]
        })).unwrap();
        h.elapsed_min = 720.;
        h.check_schedule().unwrap();
        let (trace, residual) = Samples::serial(&h);
        let mut prior = Amount::default();
        let mut worst = residual / 1000.;
        for tick in 1..=1440 {
            let at = trace.steps[tick];
            let t = tick as f64 / 2.;
            let time = t.min(15.);
            let area = |k: f64| ((-k * (t - time)).exp() - (-k * t).exp()) / k;
            let a = GASTRIC;
            let b = INTESTINAL;
            let expected = (time - (b * area(a) - a * area(b)) / (b - a)) / 15.;
            let paid = at.absorbed;
            assert!(paid.water_ml >= prior.water_ml);
            assert!(paid.sodium_mmol >= prior.sodium_mmol);
            assert!(paid.potassium_mmol >= prior.potassium_mmol);
            for (j, value) in [paid.water_ml, paid.sodium_mmol, paid.potassium_mmol].into_iter().enumerate() {
                let total = dose[j] * time / 15.;
                assert!((value / dose[j] - expected).abs() < 1e-14);
                assert!(at.gut[j] >= 0.);
                worst = worst.max((value + at.gut[j] - total).abs() / 1000.);
            }
            prior = paid;
        }
        assert_eq!([prior.water_ml, prior.sodium_mmol, prior.potassium_mmol], dose);
        println!("ORALV2 worst L or mol {worst:e}");
        assert!(worst <= 1e-15);
    }

    #[test]
    fn bounded_appearance_and_pressure_limit() {
        let mut worst = 0_f64;
        for male in [false, true] {
            for volume in [1., 300., 1460.] {
                let mut transit = Transit::default();
                transit.gastric = [volume, volume * 0.05, volume * 0.01];
                transit.intake = transit.gastric;
                let mut left = Left { gut: transit.gastric, absorbed: Amount::default(), deficit_ml: 0. };
                let start = transit;
                let mut probe = start;
                let early = probe.bounded([0.; 3], 1e-6, left, male);
                assert!(early.absorbed.water_ml < volume * 1e-12);
                let mut half = None;
                let mut peak = 0_f64;
                for tick in 1..=1440 {
                    let prior = left.absorbed.water_ml;
                    left = transit.bounded([0.; 3], 0.5, left, male);
                    let flow = (left.absorbed.water_ml - prior) * 2.;
                    assert!((0. ..=25.).contains(&flow));
                    peak = peak.max(flow);
                    let a = left.absorbed;
                    for (j, v) in [a.water_ml, a.sodium_mmol, a.potassium_mmol].into_iter().enumerate() {
                        worst = worst.max((v + transit.gastric[j] + transit.small[j] - transit.intake[j]).abs() / 1000.);
                    }
                    if half.is_none() && a.water_ml >= volume / 2. {
                        half = Some((tick - 1) as f64 * 0.5 + (volume / 2. - prior) / flow);
                    }
                }
                println!("ORAL3 male={male} volume={volume} half={} peak={peak} worst={worst:e}", half.unwrap());
                if volume <= 300. { assert!((11. ..=14.).contains(&half.unwrap())); }
                assert_eq!(left.gut, [0.; 3]);
            }
            let mut backlog = Transit::default();
            backlog.small[0] = 1000.;
            backlog.intake = backlog.small;
            let full = Left { gut: backlog.small, absorbed: Amount::default(), deficit_ml: -500. };
            let saturated = backlog.bounded([0.; 3], 0.5, full, male);
            assert!(saturated.absorbed.water_ml <= 16. * 0.5);
        }
        assert!(worst <= 1e-15);
    }

    #[test]
    fn serial_fractional_receipts_keep_the_original_prefix() {
        let h: HeatLossInput = serde_json::from_value(json!({
            "enabled":true,"history":[
                {"start_min":0.5,"duration_min":7,"drink_ml":500,"drink_na_mmol_l":50},
                {"start_min":9,"duration_min":6,"drink_ml":350,"drink_k_mmol_l":10}
            ]
        })).unwrap();
        h.check_schedule().unwrap();
        for male in [false, true] {
            let source = Source::new(0, 105., 1., "two drinks", male);
            let end = 240 * MIN;
            let trace = Trace::new(&h, &source, end, male).unwrap();
            for t in [STEP, STEP + 1, 103_125_000, 342_625_000, 813_250_000, 1_221_875_000] {
                let prefix = Trace::new(&h, &source, t, male).unwrap();
                let at = trace.receipt(0, t);
                let split = prefix.receipt(0, t);
                let zero = trace.receipt(t, t);
                let rest = trace.receipt(t, end);
                let full = trace.receipt(0, end);
                let arr = |a: Amount| [a.water_ml, a.sodium_mmol, a.potassium_mmol];
                assert_eq!(arr(at), arr(split));
                assert_eq!(arr(zero), [0.; 3]);
                for j in 0..3 {
                    assert!(arr(at)[j] >= 0. && arr(rest)[j] >= 0.);
                    assert!((arr(at)[j] + arr(rest)[j] - arr(full)[j]).abs() / 1000. <= 1e-15);
                }
            }
        }
    }
}
