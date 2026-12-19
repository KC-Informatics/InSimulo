//! Accepted host observations for the fast cytokine window. Each point is
//! effective until the next committed left edge. A fractional read never
//! replaces the opening sample of an unfinished step.
use crate::conservation_bus::CompartmentState;
use serde::{Deserialize, Serialize};

pub(crate) const MAX_WINDOW_US: u64 = 43_200 * 60_000_000;

pub(crate) fn blood_fraction(hct: f64, s: &CompartmentState, reference: &CompartmentState) -> f64 {
    if s.rbc_volume_l == reference.rbc_volume_l && s.plasma_volume_l == reference.plasma_volume_l {
        return hct;
    }
    let cells = hct * (s.rbc_volume_l / reference.rbc_volume_l);
    let plasma = (1. - hct) * (s.plasma_volume_l / reference.plasma_volume_l);
    cells / (cells + plasma)
}

pub(crate) fn plasma_l(male: bool, hct: f64) -> f64 {
    if male {
        3.1 * ((1. - hct) / 0.56).clamp(0.75, 1.35)
    } else {
        2.6 * ((1. - hct) / 0.60).clamp(0.75, 1.35)
    }
}

// Keep saved values exact even across the fast JSON reader and JS.
mod exact {
    use serde::{Deserialize, Deserializer, Serializer};
    pub fn serialize<S: Serializer>(value: &f64, s: S) -> Result<S::Ok, S::Error> {
        s.collect_str(value)
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        String::deserialize(d)?
            .parse()
            .map_err(serde::de::Error::custom)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Point {
    pub at_us: u64,
    #[serde(with = "exact")]
    pub plasma_l: f64,
    #[serde(with = "exact")]
    pub suppression: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Drive {
    at_us: u64,
    #[serde(with = "exact")]
    value: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct HostHistory {
    origin_us: u64,
    through_us: u64,
    pub(super) points: Vec<Point>,
    // The treatment signal can move between blood samples, e.g. at an
    // episode hour after a fractional onset. Save its own exact edges.
    #[serde(default)]
    drive: Vec<Drive>,
}

impl HostHistory {
    pub(crate) fn validate(&self, now: u64, origin: Option<u64>) -> Result<(), String> {
        let end = now.saturating_sub(self.origin_us).min(MAX_WINDOW_US);
        // A pulmonary challenge cannot take a stationary multistep shortcut.
        let tick = crate::conservation_bus::active::TICK;
        let valid = origin == Some(self.origin_us)
            && self.origin_us < now
            && self.through_us == now
            && self.points.first().is_some_and(|p| p.at_us == 0)
            && self.points.windows(2).all(|p| {
                p[0].at_us < p[1].at_us && p[1].at_us - p[0].at_us <= tick
            })
            && self.points.last().is_some_and(|p| end.saturating_sub(p.at_us) <= tick)
            && self.drive.first().is_none_or(|d| d.at_us == 0)
            && self.drive.windows(2).all(|d| d[0].at_us < d[1].at_us)
            && self.drive.iter().all(|d| d.at_us < end && (0.0..=1.0).contains(&d.value))
            && self.points.iter().all(|p| {
                p.at_us < end
                    && (1.5..=3.1 * 1.35).contains(&p.plasma_l)
                    && (0.0..=0.85).contains(&p.suppression)
            });
        if valid {
            Ok(())
        } else {
            Err("invalid cytokine host history".into())
        }
    }

    pub(crate) fn edges(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.drive.iter().map(|d| (d.at_us as f64 / 60_000_000., d.value))
    }

    pub(crate) fn advance(
        prior: Option<&Self>,
        origin_us: u64,
        now: u64,
        samples: &[(u64, f64)],
        untreated: f64,
        changes: &[(u64, f64)],
        mut suppression_at: impl FnMut(u64, f64) -> Result<f64, String>,
    ) -> Result<Option<Self>, String> {
        let mut trace = prior
            .filter(|t| t.origin_us == origin_us)
            .cloned()
            .unwrap_or(Self {
                origin_us,
                through_us: origin_us,
                points: Vec::new(),
                drive: Vec::new(),
            });
        if trace.through_us > origin_us && trace.drive.is_empty() {
            // Early saves had no treatment signal. Treat this as missing
            // history too, never project the current plan over that gap.
            return Ok(None);
        }
        let drive_at = |at| {
            let i = changes.partition_point(|&(t, _)| t <= at);
            i.checked_sub(1).map_or(untreated, |n| changes[n].1)
        };
        let start = trace.through_us;
        for (t, value) in std::iter::once((start, drive_at(start)))
            .chain(changes.iter().copied().filter(|&(t, _)| t > start)) {
            if t >= now || t - origin_us >= MAX_WINDOW_US { break; }
            if trace.drive.last().is_none_or(|d| d.value != value) {
                trace.drive.push(Drive { at_us: t - origin_us, value });
            }
        }
        for &(t, plasma_l) in samples {
            if t < trace.through_us || t >= now || t - origin_us >= MAX_WINDOW_US {
                continue;
            }
            let at_us = t - origin_us;
            if trace.points.is_empty() && at_us != 0 {
                // Old save or late opt-in. Do not manufacture a prefix.
                return Ok(None);
            }
            trace.points.push(Point {
                at_us,
                plasma_l,
                suppression: suppression_at(t, drive_at(t))?,
            });
        }
        if trace.points.is_empty() {
            return Ok(None);
        }
        trace.through_us = now;
        trace.validate(now, Some(origin_us))?;
        Ok(Some(trace))
    }
}
