//! Cardiorenal host timing. Only the most recent incomplete renal RK step
//! needs to survive a save. A changed prescription or LV drive commits
//! the observed kidney state instead of applying new forcing to the past.
use super::{mi_history, HeartState, KidneyState, WallLoad};
use serde::{Deserialize, Serialize};

const DAY: u64 = 86_400_000_000;
const STEP: u64 = crate::conservation_bus::active::CAPACITY_STEP;

pub(super) fn hypoperfusion(lv_pct: f64) -> f64 {
    0.52 * ((50.0 - lv_pct).max(0.0) / 35.0).clamp(0.0, 1.0)
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Window {
    left: KidneyState,
    span_us: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    wall_left: Option<[f64; 3]>,
}

impl Window {
    // An infarct observed exactly at the right edge leaves the pre-event
    // renal step intact. Copy only the paired wall state from the preview.
    pub(super) fn attach_wall(&mut self, prefix: Self) {
        if self.wall_left.is_none() && self.span_us == prefix.span_us && self.left == prefix.left {
            self.wall_left = prefix.wall_left;
        }
    }

    pub(super) fn valid(self, at: u64) -> bool {
        self.span_us > 0
            && self.span_us < STEP
            && self.span_us <= at % STEP
            && self.wall_left.is_none_or(|[f,h,d]| (0.0..=0.25).contains(&f)
                && (0.0..=1.0).contains(&h) && (0.0..=1.0).contains(&d))
            && self.left.interstitial_fibrosis <= 0.95
            && self.left.nephron_loss_fraction <= 0.92
    }
}

pub(super) fn wall_block(all_drug_ids: &[&str]) -> f64 {
    let has = |id: &str| all_drug_ids.contains(&id);

    // Cardioprotective attenuation of adverse post-MI ventricular dilation & remote fibrosis
    // (SAVE PMID 1386652; SOLVD PMID 2057034; CAPRICORN PMID 11356434).
    // NEVER regenerates necrotic/dead cardiomyocytes!
    let mut block: f64 = 0.0;
    if has("lisinopril") || has("losartan") {
        block += 0.34;
    }
    if has("metoprolol") || has("carvedilol") || has("bisoprolol") {
        block += 0.28;
    }
    if has("spironolactone") {
        block += 0.18;
    }
    if has("empagliflozin") {
        block += 0.10;
    }
    block.min(0.68)
}

pub(super) fn kidney_block(all_drug_ids: &[&str]) -> f64 {
    let has = |id: &str| all_drug_ids.contains(&id);

    // Nephroprotective attenuation of intraglomerular hyperfiltration & RAAS/TGFB1 fibrosis
    // (Lewis 1993 NEJM PMID 8413456; CREDENCE PMID 30990260; DAPA-CKD PMID 32970396; EMPA-KIDNEY PMID 36331190)
    // Slows progression without falsely regrowing already-sclerosed glomeruli!
    let mut block: f64 = 0.0;
    if has("lisinopril") || has("losartan") {
        block += 0.34;
    }
    if has("empagliflozin") {
        block += 0.32;
    }
    if has("spironolactone") {
        block += 0.12;
    }
    if has("semaglutide") {
        block += 0.10;
    }
    block.min(0.68)
}

// Both structural solvers use the existing presence-based protection laws.
// Only a material change to one of them introduces an extra RK boundary.
#[derive(Clone, Copy, PartialEq)]
struct Protection {
    kidney: f64,
    wall: f64,
}

#[derive(Clone)]
pub(super) struct Schedule {
    initial: Protection,
    changes: Vec<(u64, Protection)>,
}

impl Schedule {
    pub(super) fn new(drugs: &[super::LivingDrugInput], start: u64, end: u64) -> Option<Self> {
        let onset = |d: &super::LivingDrugInput| (d.start_day * DAY as f64).round() as u64;
        let mut dates: Vec<_> = drugs.iter().filter(|d| d.dose_scale > 0.)
            .map(onset).filter(|&at| at != 0 && at >= start && at < end).collect();
        if dates.is_empty() { return None; }
        dates.sort_unstable();
        dates.dedup();
        let active = |at| {
            let ids: Vec<_> = drugs.iter().filter(|d| d.dose_scale > 0. && onset(d) <= at)
                .map(|d| d.id.as_str()).collect();
            Protection { kidney: kidney_block(&ids), wall: wall_block(&ids) }
        };
        let initial = active(dates[0] - 1);
        let mut current = initial;
        let mut changes = Vec::new();
        for at in dates {
            let next = active(at);
            if next != current {
                changes.push((at, next));
                current = next;
            }
        }
        (!changes.is_empty()).then_some(Self { initial, changes })
    }

    pub(super) fn wall_at(&self, now: u64) -> f64 {
        self.at(now).wall
    }

    pub(super) fn next_change(&self, now: u64) -> Option<u64> {
        self.changes.iter().find(|v| v.0 > now).map(|v| v.0)
    }

    fn at(&self, now: u64) -> Protection {
        self.changes.iter().rev().find(|v| v.0 <= now).map_or(self.initial, |v| v.1)
    }
}

pub(super) struct History<'a> {
    pub(super) start: u64,
    pub(super) end: u64,
    pub(super) pump: &'a mi_history::History,
    pub(super) pending: Option<Window>,
    pub(super) samples: Vec<(u64, f64)>,
    pub(super) schedule: Option<Schedule>,
}

impl History<'_> {
    pub(super) fn next_edge(&self, now: u64) -> u64 {
        let grid = (now / STEP + 1) * STEP;
        self.schedule.as_ref().and_then(|s| s.next_change(now))
            .map_or(grid, |at| grid.min(at))
    }

    // A save exactly at first dose still describes the untreated observation.
    // Commit that observation before applying the new law, even at a plateau.
    pub(super) fn starts_here(&self) -> bool {
        self.schedule.as_ref().is_some_and(|s| s.changes[0].0 == self.start)
    }

    // Use actual microsecond boundaries. Requested chart dates sample the
    // RK trajectory without changing its partition. At a jump the old LV
    // drives the interval ending there, the new LV drives the next one.
    pub(super) fn integrate(
        &mut self,
        days: &[f64],
        mut state: KidneyState,
        baseline: f64,
        attenuation: f64,
        advance: impl Fn(KidneyState, f64, f64, f64) -> KidneyState,
        mut emit: impl FnMut(&KidneyState),
    ) -> KidneyState {
        let days_of = |us: u64| us as f64 / DAY as f64;
        if self.start == self.end {
            // A zero-duration observation inside a partial window still
            // needs its held drive. Otherwise the endpoint GFR changes the
            // protocol key and silently discards its integrator history.
            if let Some(old) = self.pending {
                let drive = if self.pump.knots.is_empty() { baseline }
                    else { hypoperfusion(self.pump.held_at(self.start)) };
                if advance(old.left, days_of(old.span_us), drive, attenuation) == state {
                    self.samples.push((self.start, old.left.egfr_proxy_ml_min()));
                }
            }
            return state;
        }
        if self.starts_here() { self.pending = None; }
        let mut now = self.start;
        let mut chart = days
            .iter()
            .skip(1)
            .map(|d| self.start + (d * DAY as f64).round() as u64)
            .peekable();
        let mut changes = self
            .pump
            .knots
            .iter()
            .map(|k| k.0)
            .filter(|&at| at > self.start && at < self.end)
            .peekable();
        let mut left = now;
        while now < self.end {
            let attenuation = self.schedule.as_ref().map_or(attenuation, |s| s.at(now).kidney);
            let drive = if self.pump.knots.is_empty() {
                baseline
            } else {
                hypoperfusion(self.pump.at(now))
            };
            if let Some(old) = self.pending.take() {
                // Reuse an unfinished step only if the previous observation
                // is exactly reproducible under the present coefficients.
                if advance(old.left, days_of(old.span_us), drive, attenuation) == state {
                    left = now - old.span_us;
                    state = old.left;
                }
            }
            let gfr = state.egfr_proxy_ml_min();
            if self.samples.last().is_none_or(|x| x.1 != gfr) {
                self.samples.push((now, gfr));
            }
            let edge = self.next_edge(now).min(changes.peek().copied().unwrap_or(u64::MAX));
            let stop = edge.min(self.end);
            let next = advance(state, days_of(stop - left), drive, attenuation);
            while let Some(&t) = chart.peek().filter(|&&t| t <= stop) {
                if t == stop {
                    emit(&next);
                } else {
                    emit(&advance(state, days_of(t - left), drive, attenuation));
                }
                chart.next();
            }
            if stop < edge && state != next {
                self.pending = Some(Window {
                    left: state,
                    span_us: stop - left,
                    wall_left: None,
                });
            }
            if changes.peek() == Some(&stop) {
                changes.next();
            }
            state = next;
            left = stop;
            now = stop;
        }
        if self.samples.len() == 1 && self.samples[0].1 == state.egfr_proxy_ml_min() {
            self.samples.clear();
        }
        state
    }

    pub(super) fn at(&self, us: u64) -> Option<f64> {
        let n = self.samples.partition_point(|&(time, _)| time <= us);
        n.checked_sub(1).map(|i| self.samples[i].1)
    }
}

// The host and the causal pressure trace share one pulmonary transfer law.
pub(super) fn pulmonary(lung: super::LungState) -> (f64, f64) {
    let loss = (0.85 - lung.alveolar_integrity).max(0.);
    let pvr = if loss > 0. {
        (1. + 2.6 * loss + 0.55 * lung.airway_fibrosis).clamp(1., 3.2)
    } else {
        1.
    };
    (pvr, (1.15 * (pvr - 1.) / 1.5).tanh().clamp(0., 1.))
}

// Preserve the lung integrator sample at the last physical wall edge.
// This is a forcing cursor only. Never replace a saved organ with it.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct PressureHold {
    lung: super::LungState,
    key: String,
}

impl PressureHold {
    pub(super) fn valid(&self) -> bool {
        self.key.len() == 64 && self.key.bytes().all(|b| b.is_ascii_hexdigit())
            && (0.15..=1.).contains(&self.lung.alveolar_integrity)
            && (0.0..=0.90).contains(&self.lung.airway_fibrosis)
    }
}

// Project only to complete grid edges, using the existing lung RK solver.
// A chart date, the final partial sample and a save are not forcing knots.
pub(super) fn pressure_trace(
    k: &History<'_>,
    exp: &super::ExposuresInput,
    x: &impl Fn(&str) -> f64,
    initial: super::LungState,
    pm: Option<&crate::environment_exposure::Pm25Series>,
    saved: Option<&super::OrganMemory>,
) -> (Vec<f64>, Option<PressureHold>) {
    let key = crate::sha256::sha256_hex(format!("{:?}", (
        exp.smoking_pack_years, exp.active_smoker, exp.pm25_ug_m3, exp.protection,
        ["MMP9", "TIMP1", "TGFB1", "IL6", "TNF"].map(x),
    )).as_bytes());
    // A local quit date can shift at every save while the underlying
    // event stays fixed. Keep undated keys unchanged. PM series still
    // belong to the current request and cannot be rewound.
    let quit_us = exp.quit_day.and_then(|day| {
        let offset = (day * DAY as f64).round() as u64;
        k.start.checked_add(offset).filter(|&at| at < u64::MAX)
    });
    let key = match quit_us {
        Some(at) => crate::sha256::sha256_hex(format!("{key}:quit_us={at}").as_bytes()),
        None => key,
    };
    let replayable = pm.is_none() && (exp.quit_day.is_none() || quit_us.is_some());
    let old = saved.and_then(|m| m.wall_pressure.as_ref())
        .filter(|p| replayable && p.key == key);
    let span = saved.and_then(|m| m.renal_window).map_or(0, |w| w.span_us);
    let begin = if old.is_some() { k.start - span } else { k.start };
    // Both the full projection and any missing prefixes measure t
    // from the held wall edge, which can precede the request start.
    let mut replay;
    let exp = if let Some(at) = quit_us.filter(|_| begin < k.start) {
        replay = exp.clone();
        replay.quit_day = Some((at - begin) as f64 / DAY as f64);
        &replay
    } else {
        exp
    };
    let mut lung = old.map_or(initial, |p| p.lung);
    let mut times = vec![0.];
    let mut last = begin;
    while k.next_edge(last) <= k.end {
        last = k.next_edge(last);
        times.push((last - begin) as f64 / DAY as f64);
    }
    let mut loads = vec![0.22 * pulmonary(lung).1];
    if times.len() > 1 {
        let mut knots = Vec::new();
        let run = super::integrate_lungs(exp, &times, x, None, pm, Some(lung), Some(&mut knots));
        for (_, state) in knots {
            lung = state;
            loads.push(0.22 * pulmonary(lung).1);
        }
        // A quiescent lung fast path emits no knots. A non-grid date
        // (e.g. a local quit date) can also end the exact cache prefix.
        // In the latter case sample only the missing prefixes, never
        // substitute a later value or silently turn the pressure off.
        for i in loads.len()..times.len() {
            lung = if run.initial == run.end_state || i + 1 == times.len() {
                run.end_state
            } else {
                super::integrate_lungs(exp, &times[..=i], x, None, pm, Some(run.initial), None).end_state
            };
            loads.push(0.22 * pulmonary(lung).1);
        }
    }
    // Retain a partial anchor only if the renal cursor covers that
    // same interval. A treatment change can commit an earlier preview.
    // If a clipped pulmonary sample was advanced to the admission dose
    // above, the pre-dose interval belongs to the preceding request.
    if begin < k.start && k.starts_here() { loads.remove(0); }
    let aligned = last == k.end || k.pending.is_some_and(|w| w.span_us == k.end - last);
    (loads, (replayable && aligned).then_some(PressureHold { lung, key }))
}

// Event-free renal wall stress uses the kidney solver's physical left edges.
// Output dates sample the trajectory without becoming extra integration steps.
pub(super) struct WallPath<'a, 'b> {
    pub(super) kidney: &'a mut History<'b>,
    pub(super) prior: Option<Window>,
    pub(super) lv: Vec<(u64, f64)>,
    pub(super) pulmonary_loads: Vec<f64>,
    pub(super) renal_dilation: f64,
}
impl WallPath<'_, '_> {
    pub(super) fn advance(
        &mut self, mut heart: HeartState, days: &[f64], fib: f64, attenuation: f64,
        mut emit: impl FnMut(&HeartState),
    ) -> HeartState {
        let k = &mut *self.kidney;
        let mut chart = days.iter().skip(1)
            .map(|d| k.start + (d * DAY as f64).round() as u64).peekable();
        let mut now = k.start;
        let mut pulmonary = self.pulmonary_loads.iter().copied();
        // The contribution reported to the host is relative to the
        // admission heart, so keep a renal-only counterfactual on that path.
        let mut renal_only = heart;
        if k.starts_here() { self.prior = None; }
        loop {
            let gfr = k.at(now).expect("structural path starts at the left edge");
            let attenuation = k.schedule.as_ref().map_or(attenuation, |s| s.at(now).wall);
            let renal = super::renal_wall_load(gfr);
            let extra = pulmonary.next().unwrap_or(0.);
            let load = WallLoad::new(renal + extra, fib, attenuation);
            let mut left = now;
            // A treatment change commits the observation. Otherwise reconstruct
            // the left edge of an interrupted RK4 step exactly.
            if let Some(w) = self.prior.take() {
                if let Some([f,h,d]) = w.wall_left {
                    let old = HeartState { remote_fibrosis: f, border_zone_hypertrophy: h,
                        ventricular_dilation_index: d, ..heart };
                    let mut trial = old;
                    load.advance(&mut trial, w.span_us as f64 / DAY as f64);
                    if trial == heart {
                        left -= w.span_us;
                        heart = old;
                    }
                }
            }
            let lv = heart.lvef_proxy_pct();
            if self.lv.last().is_none_or(|v| v.1 != lv) { self.lv.push((now,lv)); }
            if k.start == k.end {
                load.advance(&mut heart, (now - left) as f64 / DAY as f64);
                break;
            }
            let edge = k.next_edge(now);
            let stop = k.end.min(edge);
            let sample = |at| {
                let mut y = heart;
                load.advance(&mut y, (at - left) as f64 / DAY as f64);
                y
            };
            while let Some(&at) = chart.peek().filter(|&&at| at <= stop) {
                emit(&sample(at));
                chart.next();
            }
            if stop < edge {
                if let Some(w) = k.pending.as_mut().filter(|w| w.span_us == stop - left) {
                    w.wall_left = Some([heart.remote_fibrosis, heart.border_zone_hypertrophy,
                        heart.ventricular_dilation_index]);
                }
            }
            if !self.pulmonary_loads.is_empty() && renal > 0. {
                WallLoad::new(renal, fib, attenuation)
                    .advance(&mut renal_only, (stop - now) as f64 / DAY as f64);
            }
            heart = sample(stop);
            now = stop;
            if now == k.end { break; }
        }
        self.renal_dilation = if self.pulmonary_loads.is_empty() {
            heart.ventricular_dilation_index
        } else {
            renal_only.ventricular_dilation_index
        };
        heart
    }
}
