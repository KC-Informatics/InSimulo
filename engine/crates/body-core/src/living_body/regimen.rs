//! Compile one absolute prescription schedule for dated organ histories.
//! Consumers keep their own integration cadence and unrounded stocks.
use super::{
    brain_neuro, environment_exposure, integrate_lungs, integrate_vessels, round4, ExposuresInput,
    LivingBodyRequest, LivingDrugInput, LungSimOutput, LungState, ResearchEngine, VesselSimOutput,
    VesselState, LIVING_BODY_NATIVE_DRUGS,
};
use crate::life_clock::{ticks, Interval, DAY_US};
use serde_json::{json, Value};
use std::collections::BTreeMap;

pub(super) fn marrow_drug(id: &str) -> bool {
    matches!(id, "doxorubicin" | "5-FU" | "mercaptopurine")
}

// Resolve before constructing any PK list, graph, age signal or marrow sample.
// An absolute date is already a complete instruction. A repeated undated
// drug keeps its own onset. A substitution or restart starts at the cut.
pub(super) fn resolve_marrow(req: &mut LivingBodyRequest) -> Result<(), String> {
    let Some(cp) = &req.checkpoint else {
        return Ok(());
    };
    let clock = req.interval();
    let v1 = cp.v1_marrow_onsets_us.as_ref();
    if let Some(onsets) = v1 {
        if cp.schema_version != 1
            || onsets
                .iter()
                .any(|(id, &t)| !marrow_drug(id) || t > clock.start_us)
        {
            return Err("invalid V1 marrow treatment calendar".into());
        }
    }
    let v2 = cp.continuation.as_ref().filter(|_| cp.schema_version == 2);
    for drug in &mut req.drugs {
        if drug.start_day != 0. || drug.dose_scale <= 0. || !marrow_drug(&drug.id) {
            continue;
        }
        if let Some(onsets) = v1 {
            let onset_us = onsets.get(&drug.id).copied().unwrap_or(clock.start_us);
            drug.start_day = onset_us as f64 / DAY_US as f64;
        } else if let Some(saved) = v2 {
            drug.start_day = saved
                .chemo_onsets
                .get(&drug.id)
                .copied()
                .unwrap_or_else(|| clock.absolute_day(0.));
        }
    }
    Ok(())
}

pub(super) fn legacy_marrow_assumption(req: &LivingBodyRequest) -> bool {
    req.checkpoint.as_ref().is_some_and(|cp| {
        cp.v1_marrow_onsets_us.is_none() && (cp.schema_version != 2 || cp.continuation.is_none())
    }) && req.interval().start_us > 0
        && req
            .drugs
            .iter()
            .any(|d| d.start_day == 0. && d.dose_scale > 0. && marrow_drug(&d.id))
}

pub(super) fn marrow_onsets_us(req: &LivingBodyRequest) -> BTreeMap<&str, u64> {
    let day = req.observation_day();
    req.drugs
        .iter()
        .filter(|d| {
            marrow_drug(&d.id) && d.dose_scale > 0. && (d.start_day == 0. || d.start_day < day)
        })
        .map(|d| (d.id.as_str(), ticks(d.start_day)))
        .collect()
}

// Only these drugs switch terms in integrate_vessels. The separate
// seeded plaque-vulnerability process has its own stabilisation inputs.
pub(super) fn vascular_switch(id: &str) -> bool {
    matches!(
        id,
        "atorvastatin" | "lisinopril" | "losartan" | "empagliflozin" | "semaglutide"
    )
}

// Share the same prescription clock between both vessel trajectories.
// Use the existing LifeGrid onset law and exact checkpoint dates.
pub(super) struct RegimenWindows<'a> {
    clock: Interval,
    pub(super) scheduled: Vec<(&'a LivingDrugInput, f64)>,
    graphs: Vec<(f64, f64, BTreeMap<String, f64>)>,
    pub(super) calendar_knots: Vec<f64>,
    pub(super) organ_knots: Vec<f64>,
}

impl<'a> RegimenWindows<'a> {
    // A zero-duration read has one observation and no integration interval.
    pub(super) fn spans(points: &[f64]) -> impl Iterator<Item = &[f64]> {
        points
            .windows(2)
            .chain((points.len() == 1).then_some(points))
    }

    pub(super) fn new(
        req: &'a LivingBodyRequest,
        eng: &ResearchEngine,
        r_obj: &Value,
        pm25_series: Option<&environment_exposure::Pm25Series>,
        clock: Interval,
    ) -> Result<Self, String> {
        // Like research_horizon::blend_delayed_subject_row, solve one static
        // graph per regimen. Weight each successive change by the onset at
        // the *start* of the integration step, never by its terminal value.
        use crate::research::oncology::{drug_onset_factor, drug_pd_onset_tau_days};
        let start_us = clock.start_us;
        let observed = req.observation_day();
        let end_us = clock.end_us();
        let mut scheduled = Vec::new();
        for d in req.drugs.iter().filter(|d| d.dose_scale > 0.0) {
            let onset = d.start_day;
            if onset == 0.0 || onset < observed {
                scheduled.push((d, onset));
            }
        }
        let mut stages = vec![0.0];
        stages.extend(scheduled.iter().map(|&(_, t)| t));
        stages.sort_by(f64::total_cmp);
        stages.dedup();
        let mut graphs = Vec::new();
        let mut calendar_knots = vec![0.0, req.horizon_days];
        let mut organ_knots = calendar_knots.clone();
        if stages.len() > 1 {
            for start in stages {
                let mut catalog = Vec::new();
                let mut tau = f64::INFINITY;
                for &(drug, t) in &scheduled {
                    if t == start {
                        tau = tau.min(drug_pd_onset_tau_days(&drug.id));
                    }
                    if t <= start && !LIVING_BODY_NATIVE_DRUGS.contains(&drug.id.as_str()) {
                        catalog.push(json!({"id":drug.id, "dose_scale":drug.dose_scale}));
                    }
                }
                let mut request = (*r_obj).clone();
                request["drugs"] = json!(catalog);
                let response = eng.run_json(&request.to_string())?;
                let mut values = BTreeMap::new();
                for gene in response["propagated_genes"]
                    .as_array()
                    .into_iter()
                    .flatten()
                {
                    if let (Some(id), Some(v)) = (gene["symbol"].as_str(), gene["log2_fc"].as_f64())
                    {
                        values.insert(id.to_owned(), v);
                    }
                }
                graphs.push((start, tau, values));
                if start > 0.0 {
                    // Split at the same event instant in both solvers. Keep
                    // the established interval-day cadence for other organs.
                    let first = ticks(start).max(start_us);
                    for (points, origin) in [(&mut calendar_knots, 0), (&mut organ_knots, start_us)]
                    {
                        let mut at = first;
                        while at < end_us {
                            points.push((at - start_us) as f64 / DAY_US as f64);
                            if drug_onset_factor(at as f64 / DAY_US as f64, start, tau) == 1.0 {
                                break;
                            }
                            at = origin + ((at - origin) / DAY_US + 1) * DAY_US;
                        }
                    }
                }
            }
        }
        if let Some(ser) = pm25_series {
            for k in ser.all_knots() {
                if k > 0.0 && k < req.horizon_days {
                    calendar_knots.push(k);
                    organ_knots.push(k);
                }
            }
        }
        for points in [&mut calendar_knots, &mut organ_knots] {
            points.sort_by(f64::total_cmp);
            points.dedup();
        }
        Ok(Self {
            clock,
            scheduled,
            graphs,
            calendar_knots,
            organ_knots,
        })
    }

    pub(super) fn active(&self, end: f64) -> Vec<&str> {
        let observed = self.clock.absolute_day(end);
        self.scheduled
            .iter()
            .filter(|&&(_, onset)| onset == 0.0 || onset < observed)
            .map(|(drug, _)| drug.id.as_str())
            .collect()
    }

    pub(super) fn fold(&self, start: f64, k: &str, x: &impl Fn(&str) -> f64) -> f64 {
        self.fold_at(self.clock.absolute_day(start), k, x)
    }

    // A fractional save does not start a new day of the existing ramp.
    // Recover the last sampling edge for the remainder of that day.
    pub(super) fn held_fold(&self, start: f64, k: &str, x: &impl Fn(&str) -> f64) -> f64 {
        let day = self.clock.absolute_day(start);
        let held = if start == 0.0 && day.fract() > 0.0 {
            self.graphs
                .iter()
                .rev()
                .find(|(t, _, _)| *t <= day)
                .map_or(day.floor(), |(t, _, _)| day.floor().max(*t))
        } else {
            day
        };
        self.fold_at(held, k, x)
    }

    fn fold_at(&self, day: f64, k: &str, x: &impl Fn(&str) -> f64) -> f64 {
        use crate::research::oncology::drug_onset_factor;
        if self.graphs.is_empty() || brain_neuro::NEURO_NATIVE_GENES.contains(&k) {
            return x(k);
        }
        let mut v = 0.0;
        let mut previous = 0.0;
        for (onset, tau, values) in &self.graphs {
            let level = values.get(k).copied().unwrap_or(0.0);
            v += drug_onset_factor(day, *onset, *tau) * (level - previous);
            previous = level;
        }
        round4(v)
    }

    pub(super) fn changes_lung_drive(&self) -> bool {
        // Match the inputs of integrate_lungs. Leave unrelated courses on
        // their existing grid, including any explicitly inactive drug.
        self.graphs.windows(2).any(|pair| {
            ["MMP9", "TIMP1", "TGFB1", "IL6", "TNF"].iter().any(|&id| {
                let at = |i: usize| pair[i].2.get(id).copied().unwrap_or(0.);
                at(0) != at(1)
            })
        })
    }

    pub(super) fn lungs(
        &self,
        exp: &ExposuresInput,
        days: &[f64],
        x: &impl Fn(&str) -> f64,
        pm25: Option<&environment_exposure::Pm25Series>,
        saved: Option<LungState>,
    ) -> Result<LungSimOutput, String> {
        self.project(
            days,
            |times, previous: Option<&LungSimOutput>| {
                let state = previous.map(|p| p.end_state).or(saved);
                let mut part = integrate_lungs(
                    exp,
                    times,
                    &|k: &str| self.held_fold(times[0], k, x),
                    None,
                    pm25,
                    state,
                    None,
                );
                if let Some(first) = previous {
                    part.initial = first.initial;
                }
                part
            },
            |part| &mut part.json,
        )
    }

    pub(super) fn vessels(
        &self,
        exp: &ExposuresInput,
        days: &[f64],
        x: &impl Fn(&str) -> f64,
        pm25: Option<&environment_exposure::Pm25Series>,
        saved: Option<VesselState>,
    ) -> Result<VesselSimOutput, String> {
        self.project(
            days,
            |times, previous: Option<&VesselSimOutput>| {
                integrate_vessels(
                    exp,
                    times,
                    &self.active(*times.last().unwrap()),
                    &|k: &str| self.held_fold(times[0], k, x),
                    None,
                    pm25,
                    previous.map(|p| p.end_state).or(saved),
                    None,
                )
            },
            |part| &mut part.json,
        )
    }

    // Each window owns its right endpoint. Carry unrounded solver state
    // across prescription changes and expose only the caller's sample days.
    fn project<T>(
        &self,
        days: &[f64],
        solve: impl Fn(&[f64], Option<&T>) -> T,
        report: impl Fn(&mut T) -> &mut Value,
    ) -> Result<T, String> {
        let mut series = BTreeMap::<String, Vec<Value>>::new();
        let mut next = 0;
        let mut last = None;
        for w in self.calendar_knots.windows(2) {
            let (start, end) = (w[0], w[1]);
            let from = next;
            while next < days.len() && days[next] <= end {
                next += 1;
            }
            let mut times = Vec::with_capacity(next - from + 2);
            if from > 0 {
                times.push(start);
            }
            times.extend_from_slice(&days[from..next]);
            if times.last() != Some(&end) {
                times.push(end);
            }
            let mut part = solve(&times, last.as_ref());
            for (key, values) in report(&mut part)["series"]
                .as_object()
                .ok_or("missing organ series")?
            {
                let values = values.as_array().ok_or("invalid organ samples")?;
                if values.len() != times.len() {
                    return Err("incomplete organ interval".into());
                }
                series.entry(key.clone()).or_default().extend(
                    values
                        .iter()
                        .skip((from > 0) as usize)
                        .take(next - from)
                        .cloned(),
                );
            }
            last = Some(part);
        }
        let mut out = last.ok_or("empty dated organ course")?;
        if next != days.len() {
            return Err("incomplete dated organ course".into());
        }
        report(&mut out)["series"] = json!(series);
        Ok(out)
    }
}
