//! A day samples its inputs at the absolute midpoint and emits at its closing
//! boundary. A read cannot close a partial day or spend another random draw.
use super::{Interval, SplitMix64, StochasticContext, DAY_US, TAG_MS};
use serde::{Deserialize, Serialize};

const VERSION: u8 = 1;
const BASE_RATE: f64 = 0.0022;
const HALF: u64 = DAY_US / 2;

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct MsHistory {
    version: u8,
    elapsed_us: u64,
    // Earlier seeded checkpoints can lack this sampler's history entirely.
    history_from_us: u64,
    // One-based absolute day. Zero means no qualifying event observed.
    last_relapse_day: u64,
    #[serde(with = "exact_rate")]
    midpoint_rate: f64,
}

// Preserve the threshold even through the fast JSON reader and a JS save.
mod exact_rate {
    use serde::{Deserialize, Deserializer, Serializer};

    pub fn serialize<S: Serializer>(rate: &f64, s: S) -> Result<S::Ok, S::Error> {
        s.collect_str(rate)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        String::deserialize(d)?
            .parse()
            .map_err(serde::de::Error::custom)
    }
}

impl MsHistory {
    pub(crate) fn validate(self, start_us: u64, seeded: bool) -> Result<(), String> {
        let last = self.last_relapse_day;
        let phase = start_us % DAY_US;
        if !seeded
            || self.version != VERSION
            || self.elapsed_us != start_us
            || self.history_from_us >= start_us
            || last > start_us / DAY_US
            || (last != 0 && last * DAY_US - HALF < self.history_from_us)
            || !(0.0..=2.0 * BASE_RATE).contains(&self.midpoint_rate)
            || (self.midpoint_rate > 0.0
                && (phase <= HALF || start_us - phase + HALF < self.history_from_us))
        {
            return Err("invalid MS event history or sampler clock".into());
        }
        Ok(())
    }
}

pub(super) struct Report {
    pub active: bool,
    pub days: Vec<f64>,
    pub burden: f64,
    pub history: Option<MsHistory>,
    pub history_from_us: Option<u64>,
}

pub(super) fn sample(
    ctx: &StochasticContext,
    clock: Interval,
    prior: Option<MsHistory>,
    steroid_at: impl Fn(f64) -> f64,
) -> Report {
    let active = ctx.ms_relapse_activity > 1e-6;
    let mut result = Report {
        active,
        days: Vec::new(),
        burden: 0.0,
        history: prior,
        history_from_us: None,
    };
    if !active && prior.is_none() {
        return result;
    }
    let mut state = prior.unwrap_or(MsHistory {
        version: VERSION,
        elapsed_us: clock.start_us,
        history_from_us: clock.start_us,
        last_relapse_day: 0,
        midpoint_rate: 0.0,
    });
    if state.history_from_us > 0 && active {
        result.history_from_us = Some(state.history_from_us);
    }
    if clock.duration_us == 0 {
        return result;
    }
    let end = clock.end_us();
    let drive = ctx.ms_relapse_activity.clamp(0.0, 2.0);
    // Inputs apply on [start, end). Events belong to (start, end]. A switch
    // exactly at noon supplies the new input. A later switch cannot revise it.
    let mut day = clock.start_us / DAY_US;
    while day * DAY_US < end {
        let noon = day * DAY_US + HALF;
        if clock.start_us <= noon && noon < end && active {
            let attenuation = (1.0 - 0.45 * steroid_at(day as f64 + 0.5)).clamp(0.40, 1.0);
            state.midpoint_rate = BASE_RATE * drive * attenuation;
        }
        let close = (day + 1) * DAY_US;
        if close > end {
            break;
        }
        let rate = std::mem::take(&mut state.midpoint_rate);
        if rate > 0.0 {
            let mut rng = SplitMix64::from_day(ctx.seed, TAG_MS, day);
            for _ in 0..rng.next_poisson(rate) {
                // Raw hits still contribute to the interval's burden. Only
                // reported dates observe the 30-day consolidation window.
                result.burden += 0.14 + 0.22 * rng.next_f64();
                if state.last_relapse_day == 0 || day + 1 - state.last_relapse_day >= 30 {
                    result
                        .days
                        .push((close - clock.start_us) as f64 / DAY_US as f64);
                    state.last_relapse_day = day + 1;
                }
            }
        }
        day += 1;
    }
    state.elapsed_us = end;
    result.history = Some(state);
    result
}
