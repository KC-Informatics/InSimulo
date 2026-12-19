//! Absolute treatment edges for the structural liver solve. The host's
//! terminal active list is an observation, not the history of exposure.
use super::{
    build_time_grid, LiverState, LivingBodyRequest, ValidatedMiEvent, ValidatedStrokeEvent,
};
use serde::{Deserialize, Serialize};

const DAY: u64 = 86_400_000_000;
fn us(d: f64) -> u64 {
    (d * DAY as f64).round() as u64
}
fn days(t: u64) -> f64 {
    t as f64 / DAY as f64
}

// Same presence-based pharmacodynamics and cap as the original solver.
// Iteration order is fixed regardless of input prescription order.
const BLOCKS: [(&str, f64); 3] = [
    ("pioglitazone", 0.38),
    ("semaglutide", 0.30),
    ("empagliflozin", 0.14),
];
pub(super) fn attenuation(has: impl Fn(&str) -> bool) -> f64 {
    let mut block = 0_f64;
    for (id, effect) in BLOCKS {
        if has(id) {
            block += effect;
        }
    }
    block.min(0.60)
}

pub(super) fn step_days(s: LiverState) -> f64 {
    if s.irreversible_cirrhosis_scar > 0. {
        0.5
    } else {
        4.
    }
}

// A checkpoint can cut an RK interval. Save only its opening state and
// elapsed time. The partial endpoint is already in OrganMemory::liver.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Window {
    left: LiverState,
    span_us: u64,
}

impl Window {
    pub(super) fn valid(self, at: u64) -> bool {
        self.span_us > 0
            && self.span_us <= at
            && self.span_us < us(step_days(self.left))
            && self.left.irreversible_cirrhosis_scar <= 0.92
    }
}

pub(super) struct Course {
    origin: u64,
    prior: Option<Window>,
    changes: Vec<(u64, f64)>,
    anchors: Vec<u64>,
    portal: Vec<(u64, f64)>,
}

impl Course {
    pub(super) fn new(
        req: &LivingBodyRequest,
        events: &[ValidatedMiEvent],
        strokes: &[ValidatedStrokeEvent],
    ) -> Option<Self> {
        Self::with_portal(req, events, strokes, Vec::new(), false)
    }

    pub(super) fn with_portal(
        req: &LivingBodyRequest,
        events: &[ValidatedMiEvent],
        strokes: &[ValidatedStrokeEvent],
        portal: Vec<(u64, f64)>,
        comparison: bool,
    ) -> Option<Self> {
        let mut starts = Vec::new();
        for d in &req.drugs {
            if d.dose_scale > 0. && d.start_day > 0. && BLOCKS.iter().any(|&(id, _)| d.id == id) {
                starts.push(us(d.start_day));
            }
        }
        if !comparison && starts.is_empty() && portal.is_empty() {
            return None;
        }
        let cp = req.checkpoint.as_ref();
        let origin = cp
            .and_then(|c| c.regional_brain.as_ref())
            .map_or_else(|| us(req.elapsed_at_start()), |r| r.elapsed_us);
        starts.push(0);
        starts.sort_unstable();
        starts.dedup();
        let mut changes: Vec<(u64, f64)> = Vec::new();
        for at in starts {
            let block = attenuation(|id| {
                req.drugs
                    .iter()
                    .any(|d| d.id == id && d.dose_scale > 0. && us(d.start_day) <= at)
            });
            if changes.last().is_none_or(|&(_, b)| b != block) {
                changes.push((at, block));
            }
        }
        // Retain the original event/cessation grid on the host axis.
        // A request endpoint itself is a preview, not a new RK anchor.
        let absolute = |q: f64| days(origin + us(q));
        let mut mi = events.to_vec();
        let mut brain = strokes.to_vec();
        for e in &mut mi {
            e.day = absolute(e.day);
        }
        for e in &mut brain {
            e.day = absolute(e.day);
        }
        let anchors = build_time_grid(
            absolute(3650.),
            &mi,
            &brain,
            req.exposures.quit_day.map(absolute),
            req.exposures.alcohol_quit_day.map(absolute),
        )
        .into_iter()
        .map(us)
        .collect();
        Some(Self {
            anchors,
            portal,
            origin,
            prior: cp
                .and_then(|c| c.continuation.as_ref())
                .and_then(|m| if comparison && m.neutral_liver.is_some() {
                    m.neutral_window
                } else {
                    m.liver_window
                }),
            changes,
        })
    }

    pub(super) fn portal_at(&self, t: f64) -> Option<f64> {
        if self.portal.is_empty() { return None; }
        // A validated preview can start just before the checkpoint.
        let at = self.origin.saturating_add_signed((t * DAY as f64).round() as i64);
        let i = self.portal.partition_point(|&(edge, _)| edge <= at);
        Some(if i == 0 { 1. } else { self.portal[i - 1].1 })
    }

    // Right-continuous drive on [left, next). Each RK stage, including
    // the final slope just before the next dose, uses this same drive.
    fn drive(&self, left: u64) -> (f64, u64) {
        let i = self.changes.partition_point(|&(at, _)| at <= left);
        let j = self.portal.partition_point(|&(at, _)| at <= left);
        let drug_edge = self.changes.get(i).map_or(u64::MAX, |c| c.0);
        let gut_edge = self.portal.get(j).map_or(u64::MAX, |c| c.0);
        (self.changes[i - 1].1, drug_edge.min(gut_edge))
    }

    pub(super) fn daily_drive(&self, t: f64, target: f64) -> (f64, f64) {
        let (block, edge) = self.drive(self.origin + us(t));
        (block, target.min(days(edge - self.origin)))
    }

    pub(super) fn advance(
        &self,
        mut state: LiverState,
        chart: &[f64],
        step: impl Fn(LiverState, f64, f64, f64) -> LiverState,
        mut sample: impl FnMut(&LiverState),
        mut opening: impl FnMut(u64, LiverState),
    ) -> (LiverState, Option<Window>) {
        let start = self.origin;
        let end = start + us(*chart.last().unwrap());
        if end == start {
            for _ in &chart[1..] {
                sample(&state);
            }
            return (state, self.prior);
        }
        // Display-only samples inside a step never reset the integration.
        let interval = |t: u64, s: LiverState| {
            let (block, change) = self.drive(t);
            let i = self.anchors.partition_point(|&a| a <= t);
            let stop = self.anchors.get(i).map_or(change, |&a| change.min(a));
            (block, stop.min(t + us(step_days(s))))
        };
        let local = |t: u64| (t as f64 - start as f64) / DAY as f64;
        let mut t = start;
        if let Some(w) = self.prior {
            let left = start - w.span_us;
            let (block, edge) = interval(left, w.left);
            // Changed exposures, a new prescription crossing the interval,
            // or a scar floor invalidate replay. Keep the committed stocks.
            if edge > start && step(w.left, local(left), days(w.span_us), block) == state {
                t = left;
                state = w.left;
            }
        }
        let mut i = 1;
        loop {
            if !self.portal.is_empty() {
                opening(t, state);
            }
            let (block, edge) = interval(t, state);
            let stop = edge.min(end);
            let at = |x| step(state, local(t), days(x - t), block);
            let next = at(stop);
            while i < chart.len() && start + us(chart[i]) <= stop {
                let x = start + us(chart[i]);
                let point = if x == stop { next } else { at(x) };
                sample(&point);
                i += 1;
            }
            if stop == end {
                let pending = (stop < edge).then_some(Window {
                    left: state,
                    span_us: stop - t,
                });
                return (next, pending);
            }
            t = stop;
            state = next;
        }
    }
}
