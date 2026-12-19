//! Native matched liquid-emulsion and mixed-solid checks.
use crate::{living_body::step_json, research::ResearchEngine};
use serde_json::{json, Value};

fn engine() -> ResearchEngine {
    ResearchEngine::from_json_with_odes(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
        Some(include_str!(
            "../../../../../data/routes/research/ode_bridges.json"
        )),
    )
    .unwrap()
}

fn request(id: &str, meal: &Value, min: f64) -> Value {
    json!({"subject":id,"elapsed_seconds":min*60.,
        "daily_life":{"enabled":true,"nutrition":"custom","meals":[meal],"drinks":[]}})
}

fn food(c: u16, f: u16, p: u16, fibre: f64, water: f64) -> Value {
    json!({"minute":0,"carb_g":c,"fat_g":f,"protein_g":p,"sodium_mmol":if f>0 {10}else{0},
        "potassium_mmol":if f>0 {5}else{0},"fibre_g":fibre,"water_ml":water})
}

fn n(v: &Value, k: &str) -> f64 {
    v[k].as_f64().unwrap_or_else(|| panic!("missing {k}"))
}
fn run(e: &ResearchEngine, id: &str, m: &Value, min: f64) -> Value {
    let v = step_json(e, &request(id, m, min).to_string()).unwrap();
    v["daily_life"]["nutrition"]["nutrients"].clone()
}

fn gb(e: &ResearchEngine, id: &str, tag: &str, m: &Value) -> (f64, f64, f64) {
    let fast = if id == "male_ref" { 32. } else { 28. };
    let start = n(m, "minute");
    let x = run(e, id, m, start + 210.);
    let b = &x["bile"];
    let ef = 100. * (1. - n(b, "min_gallbladder_ml") / fast);
    let nadir = n(b, "min_gallbladder_min") - start;
    let peak = n(b, "peak_cck_pmol_l");
    let onset = run(e, id, m, start);
    assert_eq!(n(&onset["bile"], "gallbladder_ml"), fast);
    assert_eq!(n(&onset["bile"], "cck_pmol_l"), 1.5);
    let at = run(e, id, m, start + nadir);
    assert_eq!(n(&at["bile"], "gallbladder_ml"), n(b, "min_gallbladder_ml"));
    for offset in [-1., 1.] {
        let q = run(e, id, m, start + nadir + offset);
        assert!(n(&q["bile"], "gallbladder_ml") > n(b, "min_gallbladder_ml"));
    }
    println!(
        "GB124B {id} {tag} ef={ef} cck={peak} min_ml={} t_min={nadir} fat_rate={}",
        n(b, "min_gallbladder_ml"),
        n(&x, "max_duodenal_fat_g_min")
    );
    (ef, nadir, peak)
}

#[test]
fn unified_ogtt_bits() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        for min in [0, 5, 15, 30, 60, 90, 120, 180, 240] {
            for wet in [false, true] {
                let q = if wet {
                    request(id, &food(75, 0, 0, 0., 300.), min as f64)
                } else {
                    json!({"subject":id,"elapsed_seconds":min*60,
                    "daily_life":{"enabled":true,"meals":[{"minute":0,"carb_g":75,
                    "fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0}]}})
                };
                let out = step_json(&e, &q.to_string()).unwrap();
                let snap = &out["conservation_bus"]["snapshot"];
                let stocks = &snap["stocks"];
                let g = n(&snap["derived"], "glucose_mg_dl");
                let i = n(stocks, "insulin_plasma_pmol") / n(stocks, "plasma_volume_l");
                // Scheduled meals, pre-128 native reference b3380285. The
                // legacy dry and custom wet inputs each pin all 18 pairs.
                // Both also reproduced independently on e5e94dec.
                let expected: (u64, u64) = match (id, wet, min) {
                    ("female_ref", false, 0) => (4636157452902612337, 4627868014838483517),
                    ("female_ref", true, 0) => (4636157452902612337, 4627868014838483517),
                    ("female_ref", false, 5) => (4636257612431407160, 4628806175553777103),
                    ("female_ref", true, 5) => (4636256984509952069, 4628803055874987566),
                    ("female_ref", false, 15) => (4636761899920569282, 4633747126021074127),
                    ("female_ref", true, 15) => (4636757611808620917, 4633731201180258330),
                    ("female_ref", false, 30) => (4637607083226683160, 4638720493224615328),
                    ("female_ref", true, 30) => (4637596347472254341, 4638698412694842944),
                    ("female_ref", false, 60) => (4638755763981163628, 4640589808246050424),
                    ("female_ref", true, 60) => (4638746759525194005, 4640575546652821722),
                    ("female_ref", false, 90) => (4638645532518079742, 4638913672034459749),
                    ("female_ref", true, 90) => (4638630083715952971, 4638882727936823997),
                    ("female_ref", false, 120) => (4638020726321160361, 4638443541231795721),
                    ("female_ref", true, 120) => (4638014955654241123, 4638395863334599067),
                    ("female_ref", false, 180) => (4636811370844676335, 4633817292604466538),
                    ("female_ref", true, 180) => (4636819153787683919, 4633854358862144953),
                    ("female_ref", false, 240) => (4636773844994884332, 4631595878212961640),
                    ("female_ref", true, 240) => (4636773660964082416, 4631607007164796927),
                    ("male_ref", false, 0) => (4636157452902612337, 4627868014838483516),
                    ("male_ref", true, 0) => (4636157452902612337, 4627868014838483516),
                    ("male_ref", false, 5) => (4636245969968109916, 4628690536776606791),
                    ("male_ref", true, 5) => (4636245418985549667, 4628687666816127093),
                    ("male_ref", false, 15) => (4636694987804310734, 4633098433591574874),
                    ("male_ref", true, 15) => (4636691248312106360, 4633084524652636052),
                    ("male_ref", false, 30) => (4637411766611555310, 4637468397799946482),
                    ("male_ref", true, 30) => (4637402653031324209, 4637440057815936338),
                    ("male_ref", false, 60) => (4638426108572525365, 4639620054151930461),
                    ("male_ref", true, 60) => (4638411032686119322, 4639606045785741967),
                    ("male_ref", false, 90) => (4638294353886323315, 4637777811129547228),
                    ("male_ref", true, 90) => (4638281590726894457, 4637729360108108067),
                    ("male_ref", false, 120) => (4637701372639569483, 4637050236984304594),
                    ("male_ref", true, 120) => (4637696444691529248, 4637013990614810333),
                    ("male_ref", false, 180) => (4636731324728132202, 4632798944760295030),
                    ("male_ref", true, 180) => (4636737534113226892, 4632828464415702446),
                    ("male_ref", false, 240) => (4636638510687016552, 4630924721863339399),
                    ("male_ref", true, 240) => (4636638476298795700, 4630936347226739880),
                    _ => unreachable!(),
                };
                assert_eq!((g.to_bits(), i.to_bits()), expected, "{id} {wet} {min}");
                println!("PURE124B {id} {wet} {min} {} {}", g.to_bits(), i.to_bits());
                if wet {
                    let b = &out["daily_life"]["nutrition"]["nutrients"]["bile"];
                    assert_eq!(n(b, "peak_cck_pmol_l"), 1.5);
                    assert_eq!(n(b, "cck_pmol_l"), 1.5);
                }
            }
        }
    }
}

#[test]
fn unified_matrices() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let mut meal = food(36, 12, 12, 0., 300.);
        let old = gb(&e, id, "original", &meal);
        meal["minute"] = json!(30);
        let ordinary = gb(&e, id, "unspecified", &meal);
        assert_eq!(old, ordinary);
        meal["meal_form"] = json!("solid");
        let solid = gb(&e, id, "solid", &meal);
        meal["meal_form"] = json!("liquid_emulsion");
        let liquid = gb(&e, id, "liquid", &meal);
        let fast = if id == "male_ref" { 32. } else { 28. };
        assert!((72. ..=78.).contains(&liquid.0));
        assert!((6. ..=8.).contains(&(fast * (1. - liquid.0 / 100.))));
        assert!((45. ..=65.).contains(&liquid.1));
        assert!((7. ..=11.).contains(&liquid.2));
        assert!((45. ..=65.).contains(&solid.0));
        assert!(solid.2 < liquid.2);
    }
}

fn inventory(nut: &Value) -> f64 {
    let b = &nut["bile"];
    let residual = [
        "hepatic_umol",
        "gallbladder_umol",
        "duodenal_umol",
        "intestinal_umol",
        "retained_umol",
        "faecal_umol",
    ]
    .into_iter()
    .fold(n(b, "initial_umol"), |a, k| a - n(b, k))
        + n(b, "synthesized_umol");
    assert!(residual.abs() < 1e-12, "bile {residual}");
    assert!(n(&nut["fat"], "residual_g").abs() < 1e-12);
    residual.abs()
}

#[test]
fn unified_emulsion_ownership() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let mut meal = food(36, 12, 12, 0., 300.);
        meal["minute"] = json!(30);
        meal["meal_form"] = json!("liquid_emulsion");
        let step = |seconds: f64, cp: &Value| {
            let mut q = if cp.is_null() {
                request(id, &meal, 0.)
            } else {
                json!({"subject":id,"checkpoint":cp})
            };
            q["emit_checkpoint"] = json!(true);
            q["elapsed_seconds"] = json!(seconds);
            step_json(&e, &q.to_string()).unwrap()
        };
        let direct = step(14400., &Value::Null);
        let mut err = 0_f64;
        for sec in [1800., 1854.53125, 4197.875, 6300.125] {
            let a = step(sec, &Value::Null);
            let z = step(0., &a["life_checkpoint"]);
            let end = step(14400. - sec, &z["life_checkpoint"]);
            for (x, y) in [(&a, &z), (&direct, &end)] {
                for p in [
                    "/daily_life/nutrition/nutrients",
                    "/conservation_bus/snapshot/stocks",
                ] {
                    assert!(
                        x.pointer(p).is_some() && x.pointer(p) == y.pointer(p),
                        "{id} {p} {sec}"
                    );
                }
                err = err.max(inventory(&y["daily_life"]["nutrition"]["nutrients"]));
            }
        }
        let mut q = request(id, &meal, 0.);
        q["checkpoint"] = direct["life_checkpoint"].clone();
        q["daily_life"]["meals"][0]["meal_form"] = json!("solid");
        assert!(step_json(&e, &q.to_string())
            .unwrap_err()
            .contains("cannot replace"));
        println!("READ124B {id} replay=4 inventory={err:e}");
    }
}

#[test]
fn unified_obstruction() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let mut reference = 0.;
        let mut err = 0_f64;
        for blocked in [false, true] {
            let mut peak = 0_f64;
            for min in (0..=720).step_by(15) {
                let mut meal = food(10, 60, 15, 0., 0.);
                meal["sodium_mmol"] = json!(0);
                meal["potassium_mmol"] = json!(0);
                let mut q = request(id, &meal, min as f64);
                q["biliary_and_hepatic_detox"] =
                    json!({"common_duct_obstruction":if blocked{0.9}else{0.}});
                let v = step_json(&e, &q.to_string()).unwrap();
                let x = &v["daily_life"]["nutrition"]["nutrients"];
                err = err.max(inventory(x));
                peak = peak.max(n(&x["fat"], "delta_tg_mmol_l"));
                if min == 720 && blocked {
                    let stool = n(&x["fat"], "stool_fat_g");
                    let blunting = 1. - peak / reference;
                    println!("BLOCK124B {id} patent={reference} blocked={peak} blunting={blunting} stool={stool} inventory={err:e}");
                    assert!(stool > 45. && blunting > 0.80);
                }
            }
            if !blocked {
                reference = peak;
            }
        }
    }
}
