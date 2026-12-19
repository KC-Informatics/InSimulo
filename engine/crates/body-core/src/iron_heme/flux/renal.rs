//! Left-held renal forcing in absolute mL/min on the host's elapsed clock.
//! An observation clips a grid cell. It never moves the next sample or
//! extends an endpoint renal deficit backwards through a completed interval.
use super::{Checkpoint, DAY};
use crate::conservation_bus::active::IronRun;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Held {
    step_us: u64,
    ckd: f64,
    at_stop: f64,
}

pub(crate) struct RenalCourse {
    start_us: u64,
    step_us: u64,
    samples: Vec<IronRun>,
    at_stop: f64,
}

// Same transfer function for steady observations and trajectory samples.
pub(super) fn drive(gfr_ml_min: f64) -> f64 {
    ((65.0 - gfr_ml_min) / 55.0).clamp(0.0, 1.0)
}

impl RenalCourse {
    // Samples are owned by the original circulation pass, never a new
    // forward solve or a response assembled from rounded UI values.
    pub(crate) fn acute(start_us: u64, samples: Vec<IronRun>, end_gfr: f64) -> Option<Self> {
        (!samples.is_empty()).then_some(Self {
            start_us,
            step_us: super::TICK,
            samples,
            at_stop: drive(end_gfr),
        })
    }

    /// The displayed kidney series is rounded and its reporting knots move
    /// with a save. Use the host's own RK solve on absolute daily boundaries
    /// only where the monotone structural or age trajectory changes the drive.
    pub(crate) fn chronic(
        start_us: u64,
        duration_us: u64,
        opening_proxy: f64,
        closing_proxy: f64,
        dense: impl FnOnce(&[f64]) -> Vec<f64>,
        absolute: impl Fn(u64, f64) -> f64,
    ) -> Option<Self> {
        if duration_us == 0 {
            return None;
        }
        let end = start_us + duration_us;
        let opening = absolute(start_us, opening_proxy);
        // Use identical absolute-age arithmetic on either side of a save.
        // Adding two floating durations can spuriously change the phase.
        let at_stop = drive(absolute(end, closing_proxy));
        if drive(opening) == at_stop {
            return None;
        }
        let mut days = vec![0.];
        let mut t = (start_us / DAY + 1) * DAY;
        while t < end {
            days.push((t - start_us) as f64 / DAY as f64);
            t += DAY;
        }
        let mut samples = vec![(start_us, (start_us / DAY + 1) * DAY, opening)];
        if days.len() > 1 {
            // Do not ask the existing RK4 solver to take a sub-resolution
            // first step when resuming just before midnight. Use the saved
            // opening stock at that instant, without advancing the host.
            let mut us = (start_us / DAY + 1) * DAY;
            if days[1] <= 1e-6 {
                samples.push((us, us + DAY, absolute(us, opening_proxy)));
                us += DAY;
                days.remove(1);
            }
            if days.len() > 1 {
                for proxy in dense(&days) {
                    samples.push((us, us + DAY, absolute(us, proxy)));
                    us += DAY;
                }
            }
        }
        Some(Self {
            start_us,
            step_us: DAY,
            samples,
            at_stop,
        })
    }
}

pub(super) struct Intervals {
    // Each entry holds (exclusive end, CKD drive over the interval).
    pub spans: Vec<(u64, f64)>,
    pub held: Option<Held>,
}

pub(super) fn intervals(
    course: Option<RenalCourse>,
    saved: Option<&Checkpoint>,
    end: u64,
    terminal: f64,
) -> Result<Intervals, String> {
    let start = saved.map_or(0, |p| p.clock_us);
    let prior = saved.and_then(|p| p.held_renal);
    if let Some(h) = prior {
        if ![DAY, super::TICK].contains(&h.step_us)
            || start % h.step_us == 0
            || !(0.0..=1.0).contains(&h.ckd)
            || !(0.0..=1.0).contains(&h.at_stop)
        {
            return Err("invalid iron renal phase".into());
        }
    }
    if start == end {
        return Ok(Intervals {
            spans: vec![],
            held: prior,
        });
    }
    let Some(course) = course else {
        if let Some(h) = prior.filter(|h| h.at_stop == terminal) {
            let boundary = (start / h.step_us + 1) * h.step_us;
            let mut spans = vec![(end.min(boundary), h.ckd)];
            if boundary < end {
                spans.push((end, terminal));
            }
            return Ok(Intervals {
                spans,
                held: (end < boundary).then_some(h),
            });
        }
        return Ok(Intervals {
            spans: vec![(end, terminal)],
            held: None,
        });
    };
    let step = course.step_us;
    if start != course.start_us || course.samples.is_empty() {
        return Err("iron renal course clock mismatch".into());
    }
    let mut spans = Vec::new();
    let mut next = start;
    let mut level = terminal;
    for (us, until, gfr) in course.samples {
        // Runs cover an exact half-open interval. Reject gaps, overlap
        // and out-of-window timestamps, including on a cache hit.
        if us != next
            || us >= end
            || until <= us
            || until % step != 0
            || until > end.div_ceil(step) * step
            || !gfr.is_finite()
            || gfr < 0.
        {
            return Err("invalid iron renal sample".into());
        }
        let mut value = drive(gfr);
        if us == start {
            // A genuine change of the instantaneous boundary takes effect
            // at the save. Otherwise finish the original partially used cell.
            if let Some(h) = prior.filter(|h| h.step_us == step && h.at_stop == value) {
                value = h.ckd;
            }
        } else if value != level {
            spans.push((us, level));
        }
        level = value;
        next = until;
    }
    if next < end {
        return Err("incomplete iron renal course".into());
    }
    spans.push((end, level));
    let held = (end % step != 0 && level != course.at_stop).then_some(Held {
        step_us: step,
        ckd: level,
        at_stop: course.at_stop,
    });
    Ok(Intervals { spans, held })
}

#[cfg(test)]
mod tests {
    use super::super::{evaluate, Input, IronHemeContext, IronHemeInput};
    use super::*;
    use crate::bone_mineral::{BoneMineralContext, BoneMineralInput};

    fn advance(
        male: bool,
        days: f64,
        endpoint: f64,
        saved: Option<&Checkpoint>,
        path: Option<RenalCourse>,
    ) -> Checkpoint {
        let ctx = IronHemeContext {
            is_male: male,
            horizon_days: days,
            gfr_ml_min: endpoint,
            epo_mu_ml: 12.,
            sepsis_severity: 0.,
            cancer_burden: 0.,
            il6_gene_l2: 0.,
            chemo_myelosuppression: 0.,
            trauma_blood_loss_ml: 0.,
            trauma_fracture_hematoma_ml: 0.,
        };
        let bc = BoneMineralContext {
            is_male: male,
            horizon_days: days,
            gfr_ml_min: endpoint,
            bone_metastasis_burden: 0.,
            glucocorticoid_excess: 0.,
            endocrine_input: None,
            sepsis_severity: 0.,
            trauma_stress: 0.,
        };
        let result = evaluate(
            &Input::basal(),
            &IronHemeInput::default(),
            ctx,
            &BoneMineralInput::default(),
            bc,
            saved,
            path,
        )
        .unwrap()
        .checkpoint;
        assert!(result.current.valid(result.start_mg));
        result
    }

    #[test]
    fn renal_fractions_are_causal_and_replay_the_same_left_cell() {
        for male in [false, true] {
            // An undated low endpoint cannot force the elapsed high-GFR day.
            let first = RenalCourse::chronic(0, DAY, 105., 40., |_| unreachable!(), |_, v| v);
            let at_one = advance(male, 1., 40., None, first);
            let healthy = advance(male, 1., 105., None, None);
            assert_eq!(at_one.current.rbc, healthy.current.rbc);
            assert_eq!(at_one.current.absorbed, healthy.current.absorbed);
            let fixed = advance(male, 1., 40., Some(&at_one), None);
            let path = RenalCourse::chronic(0, 2 * DAY, 105., 25., |_| vec![40.], |_, v| v);
            let whole = advance(male, 2., 25., None, path);
            assert_eq!(whole.current.rbc, fixed.current.rbc);
            assert_eq!(whole.current.absorbed, fixed.current.absorbed);
            assert!(whole.current.absorbed < 2. * healthy.current.absorbed);

            let cut = DAY + DAY / 7;
            let a = RenalCourse::chronic(0, cut, 105., 37., |_| vec![40.], |_, v| v);
            let part = advance(male, cut as f64 / DAY as f64, 37., None, a);
            let paused = advance(male, 0., 37., Some(&part), None);
            let b =
                RenalCourse::chronic(cut, 2 * DAY - cut, 37., 25., |_| unreachable!(), |_, v| v);
            let resumed = advance(
                male,
                (2 * DAY - cut) as f64 / DAY as f64,
                25.,
                Some(&paused),
                b,
            );
            assert_eq!(
                serde_json::to_string(&whole).unwrap(),
                serde_json::to_string(&resumed).unwrap()
            );
        }
    }

    #[test]
    fn carry_roundtrip_and_legacy_iron_checkpoints() {
        for male in [false, true] {
            let rest = advance(male, 0., 105., None, None);
            let legacy = serde_json::to_string(&rest).unwrap();
            assert!(!legacy.contains("carry"));
            let decoded: Checkpoint = serde_json::from_str(&legacy).unwrap();
            assert_eq!(decoded.current.carry, [0.; 9]);
            assert_eq!(decoded.anchor.carry, [0.; 9]);
            assert_eq!(serde_json::to_string(&decoded).unwrap(), legacy);

            // A missing-key save can also contain a partially observed,
            // perturbed course. The old rounded masses are authoritative.
            let course = advance(male, 1.1251, 40., Some(&decoded), None);
            let mut wire = serde_json::to_value(&course).unwrap();
            let restored: Checkpoint = serde_json::from_value(wire.clone()).unwrap();
            assert_eq!(restored.anchor.carry, course.anchor.carry);
            assert_eq!(restored.current.carry, course.current.carry);
            assert_ne!(restored.current.carry, [0.; 9]);
            let mut forged = wire.clone();
            forged["current"]["carry"][0] = serde_json::json!(1.);
            let bad: Checkpoint = serde_json::from_value(forged).unwrap();
            assert!(!bad.current.valid(bad.start_mg));
            for key in ["anchor", "current"] {
                wire[key].as_object_mut().unwrap().remove("carry");
            }
            let old: Checkpoint = serde_json::from_value(wire).unwrap();
            assert_eq!(old.current.carry, [0.; 9]);
            let next = advance(male, 1., 40., Some(&old), None);
            assert!(next.current.residual(next.start_mg).abs() < 1e-9);
        }
    }

    #[test]
    fn progressive_renal_iron_uses_host_course_and_conserves_mg() {
        use crate::{living_body::step_json, research::ResearchEngine};
        use serde_json::{json, Value};
        let eng = ResearchEngine::from_json(
            include_str!("../../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../../data/routes/research/signatures_and_drugs.json"),
        )
        .unwrap();
        for subject in ["female_ref", "male_ref"] {
            let run = |days: f64, cp: &Value| {
                step_json(&eng, &json!({
                    "subject":subject,"horizon_days":days,"checkpoint":cp,"emit_checkpoint":true,
                    "exposures":{"chronic_hypertension_mmhg":175,"chronic_hyperglycemia_mmol_l":13.0}
                }).to_string()).unwrap()
            };
            let whole = run(1825., &Value::Null);
            let initial = run(730., &Value::Null);
            let split = run(1095., &initial["life_checkpoint"]);
            assert_eq!(whole["iron_heme"]["hb_g_dl"], split["iron_heme"]["hb_g_dl"]);
            for field in [
                "absorbed_mg",
                "rbc_mg",
                "tf_mg",
                "res_mg",
                "hepatic_mg",
                "marrow_mg",
            ] {
                let a = whole["iron_heme"]["iron_v2"][field].as_f64().unwrap();
                let b = split["iron_heme"]["iron_v2"][field].as_f64().unwrap();
                println!(
                    "{subject} {field} whole {a:.12} resumed {b:.12} delta {:.12} mg",
                    b - a
                );
                assert!((a - b).abs() < 1e-6);
            }
            for (label, v) in [("730", &initial), ("1825", &whole), ("730+1095", &split)] {
                let iron = &v["iron_heme"]["iron_v2"];
                println!("IRON_R2 {subject} {label} residual_mg={}", iron["residual_mg"]);
                assert!(iron["residual_mg"].as_f64().unwrap().abs() < 1e-9);
            }
            let checkpoint = &initial["life_checkpoint"]["iron_v2"];
            assert_eq!(checkpoint["current"]["carry"].as_array().unwrap().len(), 9);
            assert_eq!(whole["iron_heme"]["iron_v2"], split["iron_heme"]["iron_v2"]);
            assert_eq!(whole["life_checkpoint"]["iron_v2"], split["life_checkpoint"]["iron_v2"]);
        }
    }

    #[test]
    fn acute_iron_has_one_clock_across_inert_edges_pulses_and_renal_drugs() {
        use crate::{living_body::step_json, research::ResearchEngine};
        use serde_json::{json, Value};
        let eng = ResearchEngine::from_json(
            include_str!("../../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../../data/routes/research/signatures_and_drugs.json"),
        )
        .unwrap();
        for subject in ["female_ref", "male_ref"] {
            let run = |seconds: f64, inputs: &Value, cp: &Value| {
                let mut req = inputs.clone();
                req["subject"] = json!(subject);
                req["elapsed_seconds"] = json!(seconds);
                req["emit_checkpoint"] = json!(true);
                req["checkpoint"] = cp.clone();
                step_json(&eng, &req.to_string()).unwrap()
            };
            let hf = json!({"cardiovascular":{"contractility_scale":0.57,"mitral_eroa_cm2":0.5}});
            let control = run(43200., &hf, &Value::Null);
            for severity in [0., 0.8] {
                let mut future = hf.clone();
                future["conservation_bus"] = json!({"cardiorenal":{
                    "injury_onset_h":67.625,"injury_severity":severity
                }});
                let marked = run(43200., &future, &Value::Null);
                assert_eq!(
                    control["conservation_bus"]["snapshot"],
                    marked["conservation_bus"]["snapshot"]
                );
                assert_eq!(control["iron_heme"], marked["iron_heme"]);
            }
            let pulse = json!({
                "acute_clinical":{"bacterial_sepsis_inoculum":0.8,"sepsis_antibiotic_delay_hours":4.25},
                "drugs":[{"id":"albuterol","start_day":0.15630125}]
            });
            let loop_only = json!({"drugs":[{"id":"furosemide"}]});
            let delayed = json!({"conservation_bus":{"cardiorenal":{
                "injury_onset_h":7.625,"injury_severity":0.8
            }}});
            for (q, hours, cut) in [
                (&hf, 12., 4.75),
                (&pulse, 12., 4.75),
                (&pulse, 12., 4.8),
                (&loop_only, 72., 28.8),
                (&delayed, 36., 7.625),
                (&loop_only, 192., 28.8),
                (&loop_only, 720., 288.),
            ] {
                let whole = run(hours * 3600., q, &Value::Null);
                let first = run(cut * 3600., q, &Value::Null);
                let zero = run(0., q, &first["life_checkpoint"]);
                assert_eq!(
                    zero["life_checkpoint"]["iron_v2"],
                    first["life_checkpoint"]["iron_v2"]
                );
                let resumed = run((hours - cut) * 3600., q, &zero["life_checkpoint"]);
                assert_eq!(
                    whole["conservation_bus"]["snapshot"],
                    resumed["conservation_bus"]["snapshot"]
                );
                assert_eq!(
                    whole["iron_heme"]["iron_v2"], resumed["iron_heme"]["iron_v2"],
                    "{subject} at {hours} h, split at {cut} h"
                );
                assert_eq!(
                    whole["life_checkpoint"]["iron_v2"],
                    resumed["life_checkpoint"]["iron_v2"]
                );
                // A second query can reuse only the canonical prefix.
                let warm = run(hours * 3600., q, &Value::Null);
                assert_eq!(whole["iron_heme"], warm["iron_heme"]);
            }
        }
    }

    #[test]
    fn acute_iron_runs_cover_the_exact_window() {
        let tick = super::super::TICK;
        for broken in [
            vec![(0, tick, 45.), (2 * tick, 3 * tick, 43.)],
            vec![(0, 2 * tick, 45.), (tick, 3 * tick, 43.)],
            vec![(0, 4 * tick, 45.)],
            vec![(0, 3 * tick - 1, 45.)],
            vec![(0, 3 * tick, f64::NAN)],
        ] {
            assert!(intervals(
                RenalCourse::acute(0, broken, 45.),
                None,
                3 * tick,
                drive(45.)
            )
            .is_err());
        }
        let course =
            RenalCourse::acute(0, vec![(0, 2 * tick, 55.), (2 * tick, 3 * tick, 25.)], 40.);
        let out = intervals(course, None, 2 * tick + 1, drive(40.)).unwrap();
        assert_eq!(
            out.spans,
            vec![(2 * tick, drive(55.)), (2 * tick + 1, drive(25.))]
        );
    }
}
