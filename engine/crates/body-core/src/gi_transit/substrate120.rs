//! Comparisons use the same reference inputs across revisions. No outcome targets.
use super::*;
use crate::bus_metabolism_acidbase::FUEL_TRACE;

fn audit(prev: &Value, r: &Value, min: i32) -> Value {
    let f = FUEL_TRACE.with(|slot| slot.take().unwrap());
    let [hours, gng, release, replenish, input, uptake, tissue, synthesis, use_m, generation, utilisation, insulin] =
        f;
    let urine = &r["renal_interval"];
    let b = &r["conservation_bus"]["audit"]["boundary"];
    let delta = |name: &str| n(stock(r), name) - n(stock(prev), name);
    let slow = |v: &Value| stock(v)["glucose_tissue_delta_mmol"].as_f64().unwrap_or(0.);
    let q = amount(r);
    // The reduced stationary solver can discard trial ticks and replace
    // them by a projected block. Only the accepted boundary is authoritative
    // there. Never interpret discarded substeps as paid glucose.
    if r["conservation_bus"]["glucose_model"].is_null() {
        assert_eq!(slow(r), 0.);
        let boundary = [
            carbon(r) - carbon(prev) - n(b, "glucose_equiv_mmol"),
            delta("ketone_ecf_mmol") - n(b, "ketone_mmol"),
            delta("insulin_plasma_pmol") - n(b, "insulin_pmol"),
            q[0] - q[1] - q[2] - q[3],
        ];
        assert!(boundary.iter().all(|x| x.abs() < 1e-8), "{boundary:?}");
        let a = n(&r["conservation_bus"]["audit"], "max_mass_balance_residual");
        assert!(a < 1e-12);
        return json!({"boundary":boundary,"q":q,"state":observe(r),"audit":a,
                      "blood":n(stock(r),"glucose_ecf_mmol"),"tissue":slow(r)});
    }
    assert!(
        (hours - min as f64 / 60.).abs() < 1e-9,
        "midpoint observer missed an interval: {hours} {min}"
    );
    let residual = [
        delta("glucose_ecf_mmol")
            - (gng + release + input - uptake - synthesis - tissue - n(urine, "glucose_mmol")),
        slow(r) - slow(prev) - tissue,
        delta("liver_glycogen_mmol") - (replenish - release + q[2] / 180.16),
        delta("muscle_glycogen_mmol") - (synthesis - use_m),
        delta("ketone_ecf_mmol") - (generation - utilisation - n(urine, "ketone_mmol")),
        delta("insulin_plasma_pmol") - insulin,
        carbon(r) - carbon(prev) - n(b, "glucose_equiv_mmol"),
        delta("ketone_ecf_mmol") - n(b, "ketone_mmol"),
        delta("insulin_plasma_pmol") - n(b, "insulin_pmol"),
        input * 180.16 - q[1],
        q[0] - q[1] - q[2] - q[3],
    ];
    assert!(residual.iter().all(|v| v.abs() < 1e-8), "{residual:?}");
    let bus = &r["conservation_bus"];
    assert!(n(&bus["audit"], "max_mass_balance_residual") < 1e-12);
    if bus["glucose_model"].is_string() {
        assert!(n(bus, "tissue_glucose_mmol") > 0.);
    }
    json!({"error":residual,"flux":f,"q":q,"state":observe(r),"blood":n(stock(r),"glucose_ecf_mmol"),
        "tissue":slow(r),"audit":bus["audit"]["max_mass_balance_residual"]})
}

// Inspect endogenous source and disposal on the final complete hour.
// A clipped cell must not contribute twice to the observation.
#[test]
fn deficiency121_budget() {
    let e = engine();
    for subject in ["female_ref", "male_ref"] {
        for model in [RED, OLD, LINEAR] {
            let leg = |sec, cp: &Value| run(&e, request(subject, 12, sec, cp, model,
                json!({"fasting":true,"insulin_deficiency":1.}), &Value::Null));
            for hours in [12, 48] {
                let before = leg((hours * 3600 - 3600) as f64, &Value::Null);
                FUEL_TRACE.with(|slot| slot.set(Some([0.; 12])));
                let last = leg(3600., &before);
                let trace = FUEL_TRACE.with(|slot| slot.take().unwrap());
                let direct = leg((hours * 3600) as f64, &Value::Null);
                assert_eq!(stock(&last), stock(&direct));
                let kg_min = 60. * if subject == "female_ref" { 60. } else { 73. };
                let urine = n(&direct["renal_interval"], "glucose_mmol");
                let budget = if model == RED { Value::Null } else {
                    assert!((trace[0] - 1.).abs() < 1e-9, "{trace:?}");
                    json!({"supply":(trace[1]+trace[2])*180.16/kg_min,
                        "use":trace[5]*180.16/kg_min,"tissue":trace[6]*180.16/kg_min})
                };
                println!("LOSS121 {}", json!({"s":subject,"h":hours,"m":model,
                    "obs":observe(&direct),"urine":urine,"mg_kg_min":budget}));
            }
        }
    }
}

fn curve(subject: &str, model: &str, name: &str) {
    let e = engine();
    let long = name == "fast72";
    let pre = if long || name == "rest" { 0. } else { 43200. };
    let night = run(
        &e,
        request(
            subject,
            12,
            pre,
            &Value::Null,
            model,
            json!({"fasting":pre>0.}),
            &Value::Null,
        ),
    );
    let gi = match name {
        "mixed" => {
            json!({"meal_kcal":600,"meal_solid_fraction":0.7,"digestible_carb_g":75.,"meal_water_ml":225.})
        }
        "liquid" => meal(75., 225.),
        "zero" => meal(0., 0.),
        _ => Value::Null,
    };
    let leg = |t: f64, cp: &Value, fast: bool| {
        run(
            &e,
            request(subject, 12, t, cp, model, json!({"fasting":fast}), &gi),
        )
    };
    let mut last = 0;
    let mut prev = night.clone();
    let stops = if long {
        vec![60, 360, 720, 1440, 2880, 3120, 4320, 4320 + 60, 4320 + 360]
    } else {
        vec![5, 15, 30, 45, 60, 90, 120, 180, 240, 300, 360]
    };
    let mut end_fast = None;
    println!(
        "START120 {}",
        json!({"s":subject,"model":model,"case":name,"state":observe(&night)})
    );
    for t in stops {
        FUEL_TRACE.with(|slot| slot.set(Some([0.; 12])));
        let r = leg((t - last) as f64 * 60., &prev, long && t <= 4320);
        let row = audit(&prev, &r, t - last);
        println!(
            "FUEL120 {}",
            json!({"s":subject,"model":model,"case":name,"min":t,"r":row})
        );
        if long && t == 4320 {
            end_fast = Some(r.clone());
        }
        prev = r;
        last = t;
    }
    let duration = if long { 4320. * 60. } else { 360. * 60. };
    let direct = leg(duration, &night, long);
    let cut = if long { 52. * 3600. + 17.125 } else { 1073.625 };
    let a = leg(cut, &night, long);
    let z = leg(0., &a, long);
    let tail = leg(duration - cut, &z, long);
    assert_eq!(stock(&a), stock(&z));
    assert_eq!(amount(&z), [0.; 4]);
    assert_eq!(stock(&direct), stock(&tail));
    assert_eq!(stock(&direct), stock(end_fast.as_ref().unwrap_or(&prev)));
    for j in 0..4 {
        assert!((amount(&direct)[j] - amount(&a)[j] - amount(&tail)[j]).abs() < 1e-7);
    }
    println!("SPLIT120 {subject} {model} {name}");
}

#[test]
fn substrate120_courses() {
    for s in ["female_ref", "male_ref"] {
        for m in [RED, OLD, LINEAR] {
            for c in ["rest", "fast72", "sham", "zero", "mixed", "liquid"] {
                // Fresh per-arm native prefix cache, joined before starting another arm.
                std::thread::Builder::new()
                    .stack_size(32 * 1024 * 1024)
                    .spawn(move || curve(s, m, c))
                    .unwrap()
                    .join()
                    .unwrap();
            }
        }
    }
}
