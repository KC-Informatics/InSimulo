//! The pump used to advance stocks is the last cardiac sample, not
//! the instantaneous LVEF reported at the end of the observation.
use super::{integrate_heart, HeartSimOutput, HeartState, ValidatedMiEvent, TERRITORY_NAMES};
use serde::{Deserialize, Serialize};

const DAY: u64 = 86_400_000_000;
fn us(day: f64) -> u64 {
    (day * DAY as f64).round() as u64
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Hold {
    onset_us: u64,
    lv_pct: f64,
    territory: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    open: Option<OpenStep>,
}

impl Hold {
    pub(super) fn pump_edge(self, at: u64) -> bool {
        RECOVERY_DAYS.iter().any(|&day| self.onset_us.checked_add(us(day)) == Some(at))
    }

    // A saved early infarct can have no regional scar yet. Retain the
    // event's location without applying the injury a second time.
    pub(super) fn resume(self, heart: &mut HeartSimOutput) -> Result<(), String> {
        let name = *TERRITORY_NAMES
            .get(self.territory)
            .ok_or("invalid MI territory")?;
        if heart.json["mi_event_count"] == 0 {
            heart.dominant_territory = name.to_owned();
            heart.json["current"]["dominant_territory"] = name.into();
            if heart.end_state.acute_phase() {
                heart.active_occlusion_territory = Some(name.to_owned());
            }
        }
        Ok(())
    }
}

pub(super) struct History {
    pub(super) knots: Vec<(u64, f64)>,
    pub(super) hold: Option<Hold>,
    end: u64,
    endpoint: f64,
}

impl History {
    pub(super) fn wall(end: u64, endpoint: f64, knots: Vec<(u64,f64)>) -> Self {
        Self { knots, hold: None, end, endpoint }
    }

    pub(super) fn at(&self, t: u64) -> f64 {
        if t == self.end { return self.endpoint; }
        self.held_at(t)
    }

    // At a zero-duration read, observation and integration have the
    // same timestamp but different roles. Keep the RK window's drive.
    pub(super) fn held_at(&self, t: u64) -> f64 {
        if self.knots.is_empty() { return self.endpoint; }
        // The first knot is always the left edge of this request.
        self.knots[self.knots.partition_point(|&(at, _)| at <= t) - 1].1
    }

    // Use the heart integrator's acute step and existing recovery
    // landmarks. Only the most recent MI owns the recovery calendar.
    // Event dates are relative to this interval (as in the heart solver).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn sample(
        start: u64,
        dt: u64,
        prior: Option<Hold>,
        saved: Option<HeartState>,
        endpoint: f64,
        events: &[ValidatedMiEvent],
        drugs: &[&str],
        load: f64,
        genes: &impl Fn(&str) -> f64,
    ) -> Result<Self, String> {
        let end = start + dt;
        let mut out = Self {
            knots: Vec::new(),
            hold: None,
            end,
            endpoint,
        };
        let (times, onset) = calendar(start, end, prior, saved, events)?;
        let Some((last, territory)) = onset else {
            return Ok(out);
        };

        // A resume between knots must keep the pre-save hold. The
        // checkpoint's actual heart state continues the ODE independently.
        let left = prior.map_or_else(
            || saved.unwrap_or_else(HeartState::healthy).lvef_proxy_pct(),
            |p| p.lv_pct,
        );
        out.knots.push((start, left));
        if !times.is_empty() {
            let mut days = vec![0.];
            days.extend(
                times
                    .iter()
                    .filter(|&&at| at > start)
                    .map(|&at| (at - start) as f64 / DAY as f64),
            );
            // The bus clock quantises events to integer microseconds. Use
            // that same clock on this private trajectory, so an event
            // falling between microseconds cannot miss its own knot.
            let mut local = events.to_vec();
            for event in &mut local {
                event.day = us(event.day) as f64 / DAY as f64;
            }
            let path = integrate_heart(&local, &days, drugs, load, genes, None, saved, None);
            for (at, lv) in days.into_iter().zip(path.pump_lv) {
                let t = start + us(at);
                if t == start {
                    if times[0] == start {
                        out.knots[0].1 = lv;
                    }
                } else {
                    out.knots.push((t, lv));
                }
            }
        }
        out.hold = Some(Hold {
            onset_us: last,
            territory,
            lv_pct: out.knots.last().unwrap().1,
            open: None,
        });
        Ok(out)
    }
}

const RECOVERY_DAYS: &[f64] = &[
    0.0, 0.25, 0.5, 0.75, 1., 2., 3., 5., 7., 10., 14., 21., 30., 60., 90., 120., 180.,
    270., 365., 540., 730., 1095., 1460., 1825., 2555., 3650.,
];

// RK uses the saved scar and remote fibrosis as lower clamp bounds.
// Check them *before* trying to reproduce a fractional observation.
pub(super) fn valid_heart(s: &HeartState) -> bool {
    (0.0..=1.0).contains(&s.necrotic_cumulative_loss)
        && (0.0..=s.necrotic_cumulative_loss).contains(&s.replacement_scar)
        && (0.0..=0.25).contains(&s.remote_fibrosis)
        && [s.necrotic_debris, s.border_zone_hypertrophy, s.ventricular_dilation_index]
            .iter().all(|x| (0.0..=1.0).contains(x))
        && [s.acute_neutrophils, s.m1_macrophages, s.m2_macrophages, s.cardiac_myofibroblasts]
            .iter().all(|x| (0.0..=1.5).contains(x))
        && s.territory_viable.iter().chain(&s.territory_scar)
            .all(|x| (0.0..=1.0).contains(x))
}

/// Shared by the legacy pump and the coupled structural course.
fn calendar(
    start: u64, end: u64, prior: Option<Hold>, saved: Option<HeartState>, events: &[ValidatedMiEvent],
) -> Result<(Vec<u64>, Option<(u64, usize)>), String> {
    if let Some(p) = prior {
        let s = saved.ok_or("missing myocardial pump state")?;
        if p.onset_us > start || p.territory >= TERRITORY_NAMES.len()
            || !(12.0..=60.0).contains(&p.lv_pct)
            || !valid_heart(&s) || s.necrotic_cumulative_loss <= 0.
        {
            return Err("invalid myocardial pump checkpoint".into());
        }
        if let Some(w) = p.open {
            // An unfinished RK step cannot cross a pump landmark. Only at
            // that landmark is the held LV recoverable from the left state.
            let age = start - p.onset_us;
            let mark = RECOVERY_DAYS.iter().rev().map(|&d| us(d))
                .find(|&t| t <= age).unwrap_or(0) + p.onset_us;
            let h = &w.heart;
            if !valid_heart(h) || w.left_us < mark || w.left_us >= start
                || start - w.left_us >= us(super::heart_step_days(h))
                || w.left_us / STEP != start / STEP
                || (w.left_us == mark && h.lvef_proxy_pct() != p.lv_pct)
                || h.necrotic_cumulative_loss != s.necrotic_cumulative_loss
                || h.territory_viable != s.territory_viable
                || h.replacement_scar > s.replacement_scar
                || h.remote_fibrosis > s.remote_fibrosis
                || h.territory_scar.iter().zip(s.territory_scar).any(|(&a,b)| a > b)
            {
                return Err("invalid partial myocardial step".into());
            }
        }
    }

    let mut onset = prior.map(|p| (p.onset_us, p.territory));
    let mut times = Vec::new();
    let mut schedule = |from: u64, until: u64| {
        for &age in RECOVERY_DAYS {
            let at = from + us(age);
            if at >= until {
                break;
            }
            if at > start || at == from && at == start {
                times.push(at);
            }
        }
    };
    for ev in events
        .iter()
        .filter(|e| e.occlusion_fraction > 0. && us(e.day) <= end - start)
    {
        let at = start + us(ev.day);
        if let Some((from, _)) = onset {
            schedule(from, at);
        }
        onset = Some((at, ev.territory_idx));
    }
    if let Some((last, _)) = onset {
        schedule(last, end + 1);
    }
    Ok((times, onset))
}

// Only the unfinished RK4 stage crosses a checkpoint. A treatment change
// that cannot reproduce the observation starts at that observation.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct OpenStep {
    left_us: u64,
    heart: HeartState,
}

const STEP: u64 = crate::conservation_bus::active::CAPACITY_STEP;

/// Deterministic progressive CKD with an infarct. Reuse the renal solver
/// between existing MI pump landmarks. Its left-edge samples are structural
/// GFR, before age, drug clearance or acute perfusion modifiers.
pub(super) struct Course<'a> {
    start: u64,
    end: u64,
    exp: &'a super::ExposuresInput,
    kidney: super::KidneyState,
    window: Option<super::renal_history::Window>,
    schedule: Option<super::renal_history::Schedule>,
    prior: Option<Hold>,
    times: Vec<u64>,
    pub(super) history: History,
    pub(super) endpoint_wall: Option<super::renal_history::Window>,
}

impl<'a> Course<'a> {
    pub(super) fn new(
        start: u64, dt: u64, events: &[ValidatedMiEvent], prior: Option<Hold>,
        saved: Option<&super::OrganMemory>, exp: &'a super::ExposuresInput,
        schedule: Option<super::renal_history::Schedule>,
    ) -> Result<Self, String> {
        let end = start + dt;
        let (times, last) = calendar(start, end, prior, saved.and_then(|m| m.heart), events)?;
        let (onset_us, territory) = last.ok_or("missing MI origin")?;
        let hold = Hold { onset_us, territory, lv_pct: 0., open: None };
        Ok(Self {
            start, end, exp, prior, times, schedule,
            endpoint_wall: None,
            kidney: saved.and_then(|m| m.kidney).unwrap_or_else(super::KidneyState::healthy),
            window: saved.and_then(|m| m.renal_window),
            history: History { end, endpoint: 0., hold: Some(hold), knots: Vec::new() },
        })
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn advance(
        &mut self, mut h: HeartState, days: &[f64], drugs: &[&str],
        genes: &impl Fn(&str) -> f64, fib: f64, attenuation: f64,
        rk: impl Fn(&HeartState, f64, f64, f64) -> HeartState,
        mut event: impl FnMut(f64, &mut HeartState),
        mut emit: impl FnMut(&HeartState),
    ) -> HeartState {
        use super::renal_history;
        let days_of = |span: u64| span as f64 / DAY as f64;
        let mut chart = days.iter().skip(1).map(|&day| self.start + us(day)).peekable();
        // Distinct chart dates can round to the same microsecond, even
        // at admission. Emit each requested sample from one committed state.
        let mut now = self.start;
        while chart.peek() == Some(&now) {
            emit(&h);
            chart.next();
        }
        let mut held = self.prior.map_or_else(|| h.lvef_proxy_pct(), |p| p.lv_pct);
        let mut open = self.prior.and_then(|p| p.open);
        // An MI at the left endpoint was applied by the common heart entry.
        let mut before_mi = self.prior.is_none() && h.necrotic_cumulative_loss == 0.;
        if self.times.first() == Some(&now) || self.prior.is_some_and(|p| p.pump_edge(now)) {
            held = h.lvef_proxy_pct();
            open = None;
            self.window = None;
        }
        self.history.knots.push((now, held));
        let start = self.start;
        let mut edges = self.times.iter().copied().filter(|&at| at > start);
        while now < self.end {
            let mark = edges.next();
            let stop = mark.unwrap_or(self.end);
            // The renal ODE sees only the LV already held at this edge.
            // Preview on a private copy. The caller commits the renal history
            // once from the same pump knots, without a second GFR debit.
            let pump = History::wall(stop, held, vec![(now, held)]);
            let prior = self.window.take();
            let mut renal = renal_history::History {
                start: now, end: stop, pump: &pump, pending: prior, samples: Vec::new(),
                schedule: self.schedule.clone(),
            };
            // A new treatment owns the interval after the save, never
            // the held fraction that ended at first administration.
            if renal.starts_here() {
                open = None;
            }
            let next = super::integrate_kidney_timed(
                self.exp, &[0., days_of(stop - now)], drugs, 0., genes,
                None, Some(self.kidney), None, Some(&mut renal),
            );
            if renal.samples.is_empty() {
                renal.samples.push((now, self.kidney.egfr_proxy_ml_min()));
            }
            self.kidney = next.end_state;
            if before_mi {
                // Identical event-free prefix, including an interrupted wall
                // step from a pre-infarct checkpoint. Emit the MI itself below.
                let mut points = vec![0.];
                while chart.peek().is_some_and(|&at| at < stop) {
                    points.push(days_of(chart.next().unwrap() - now));
                }
                let mut path = renal_history::WallPath {
                    kidney: &mut renal, prior, lv: Vec::new(),
                    pulmonary_loads: Vec::new(), renal_dilation: h.ventricular_dilation_index,
                };
                h = path.advance(h, &points, fib, attenuation, &mut emit);
                // Only the first infarct exactly at observation ends a wall-only prefix.
                if mark == Some(self.end) {
                    self.endpoint_wall = path.kidney.pending;
                }
                self.history.knots.pop();
                self.history.knots.extend(path.lv);
                now = stop;
                before_mi = false;
            } else {
                while now < stop {
                    let load = super::renal_wall_load(renal.at(now).expect("renal left edge"));
                    let protection = renal.schedule.as_ref().map_or(attenuation, |s| s.wall_at(now));
                    let mut left = now;
                    if let Some(old) = open.take() {
                        if rk(&old.heart, days_of(now - old.left_us), load, protection) == h {
                            h = old.heart;
                            left = old.left_us;
                        }
                    }
                    let dt = super::heart_step_days(&h);
                    let edge = (left + us(dt)).min(renal.next_edge(now));
                    let right = edge.min(stop);
                    while chart.peek().is_some_and(|&at| at < right) {
                        let at = chart.next().unwrap();
                        emit(&rk(&h, days_of(at - left), load, protection));
                    }
                    if right < edge && mark.is_none() {
                        open = Some(OpenStep { left_us: left, heart: h });
                    }
                    h = rk(&h, days_of(right - left), load, protection);
                    now = right;
                    while now < stop && chart.peek() == Some(&now) {
                        emit(&h);
                        chart.next();
                    }
                }
            }
            if mark.is_some() {
                event(days_of(now - self.start), &mut h);
                held = h.lvef_proxy_pct();
                self.history.knots.push((now, held));
            }
            while chart.peek() == Some(&now) {
                emit(&h);
                chart.next();
            }
        }
        self.history.endpoint = h.lvef_proxy_pct();
        debug_assert!(chart.next().is_none());
        if let Some(p) = &mut self.history.hold {
            p.lv_pct = held;
            p.open = open;
        }
        h
    }
}

// Paired public CKD protocol. The event day belongs to the current segment.
#[cfg(test)]
mod tests {
    use crate::research::ResearchEngine;
    use serde_json::{json, Value};

    #[test]
    fn validate_open_step_before_attempting_replay() {
        use super::{calendar, us, HeartState, Hold, OpenStep};
        let mut h = HeartState::healthy();
        h.necrotic_cumulative_loss = 0.1;
        h.necrotic_debris = 0.1;
        h.territory_viable[0] -= 0.1;
        let open = OpenStep { left_us: 0, heart: h };
        let hold = Hold { onset_us: 0, territory: 0, lv_pct: h.lvef_proxy_pct(), open: Some(open) };
        let at = us(0.125);
        let valid = |p| calendar(at, at + 1, Some(p), Some(h), &[]).is_ok();
        assert!(valid(hold));
        assert!(!valid(Hold { lv_pct: 12., ..hold }));
        assert!(!valid(Hold { territory: 3, ..hold }));
        assert!(!valid(Hold { open: Some(OpenStep { left_us: at + 1, ..open }), ..hold }));
        for heart in [
            HeartState { remote_fibrosis: 0.26, ..h },
            HeartState { replacement_scar: 0.11, ..h },
            HeartState { acute_neutrophils: 1.51, ..h },
            HeartState { ventricular_dilation_index: -0.01, ..h },
            HeartState { remote_fibrosis: 0.01, ..h },
        ] {
            assert!(!valid(Hold { open: Some(OpenStep { heart, ..open }), ..hold }));
        }
        // Age is less than one acute step from the left, but the
        // intervening quarter-day landmark closes that step.
        let prior = Hold { open: Some(OpenStep { left_us: us(0.2), ..open }), ..hold };
        assert!(calendar(us(0.3), us(0.4), Some(prior), Some(h), &[]).is_err());
    }

    #[test]
    fn chart_dates_share_the_quantized_admission_and_final_state() {
        use super::{us, Course, HeartState, ValidatedMiEvent};
        let exp = super::super::ExposuresInput::default();
        let mi = ValidatedMiEvent {
            day: 0., territory_idx: 0, territory_name: "lad_anterior",
            occlusion_fraction: 1., reperfusion_delay_hours: 8.,
        };
        let h = HeartState::healthy();
        for days in [&[0., 2e-12][..], &[0., 2e-12, 1e-11, 1.2e-11][..]] {
            let end = us(*days.last().unwrap());
            let mut course = Course::new(0, end, std::slice::from_ref(&mi), None, None, &exp, None).unwrap();
            let mut rows = vec![h];
            let last = course.advance(h, days, &[], &|_| 1., 1., 0.,
                |s, dt, _, _| HeartState { remote_fibrosis: s.remote_fibrosis + dt, ..*s },
                |_, _| {}, |s| rows.push(*s));
            assert_eq!(rows.len(), days.len());
            assert_eq!(rows[1], h);
            assert_eq!(*rows.last().unwrap(), last);
            if end != 0 { assert_eq!(rows[2], rows[3]); }
        }
    }

    #[test]
    fn progressive_ckd_single_mi_uses_only_prior_wall_load() {
        let eng = ResearchEngine::from_json(
            include_str!("../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            for mi in [1400., 1520.] {
                let run = |ends: &[f64], first_dose: Option<f64>| {
                    let mut from = 0.;
                    let mut out = Value::Null;
                    for &to in ends {
                        let mut q = json!({
                            "subject":subject, "horizon_days":to-from, "emit_checkpoint":true,
                            "exposures":{"chronic_hypertension_mmhg":180.,"chronic_hyperglycemia_mmol_l":14.}
                        });
                        if let Some(day) = first_dose {
                            // Prescriptions are absolute even after a save.
                            q["drugs"] = json!([{"id":"lisinopril", "start_day":day, "dose_scale":1.}]);
                        }
                        if from < mi && mi <= to {
                            q["mi_events"] = json!([{"day":mi-from,"territory":"lad_anterior",
                                "occlusion_fraction":1.,"reperfusion_delay_hours":8.}]);
                        }
                        if from > 0. {
                            q["checkpoint"] = out["life_checkpoint"].take();
                        }
                        out = super::super::step_json(&eng, &q.to_string()).unwrap();
                        from = to;
                    }
                    out
                };
                let direct = run(&[1550.], None);
                let at = direct["days"].as_array().unwrap().iter()
                    .position(|v| v.as_f64() == Some(1095.)).unwrap();
                assert_eq!(direct["heart"]["series"]["lvef_proxy_pct"][at].as_f64(), Some(60.));
                assert_eq!(direct["heart"]["series"]["scar_fraction"][at].as_f64(), Some(0.));
                let cp = &direct["life_checkpoint"];
                assert_eq!(cp["mi_pump"]["onset_us"].as_u64(), Some(super::us(mi)));
                for cuts in [[1460.,1550.], [mi+0.125,1550.]] {
                    let resumed = run(&cuts, None);
                    let replay = &resumed["life_checkpoint"];
                    for organ in ["heart","kidney"] {
                        let expected = &cp["continuation"][organ];
                        assert!(expected.is_object());
                        assert_eq!(expected, &replay["continuation"][organ], "{subject} {mi} {cuts:?}");
                    }
                    assert_eq!(cp["mi_pump"], replay["mi_pump"]);
                }

                // Fractional non-grid onset before and after the infarct.
                for day in [mi - 5.375, mi + 5.375] {
                    let treated = run(&[1550.], Some(day));
                    let split = run(&[day, day + 0.125, 1550.], Some(day));
                    for organ in ["heart", "kidney"] {
                        let state = &treated["life_checkpoint"]["continuation"][organ];
                        assert_eq!(state, &split["life_checkpoint"]["continuation"][organ],
                            "{subject} MI={mi} treatment={day} {organ}");
                    }
                    assert_eq!(treated["life_checkpoint"]["mi_pump"], split["life_checkpoint"]["mi_pump"]);
                    for (i, t) in direct["days"].as_array().unwrap().iter().enumerate() {
                        if t.as_f64().unwrap() > day { break; }
                        for key in ["lvef_proxy_pct","ventricular_dilation_index","scar_fraction"] {
                            assert_eq!(direct["heart"]["series"][key][i], treated["heart"]["series"][key][i]);
                        }
                    }
                    assert!(treated["heart"]["current"]["ventricular_dilation_index"].as_f64().unwrap()
                        < direct["heart"]["current"]["ventricular_dilation_index"].as_f64().unwrap());
                }
            }
        }
    }
}
