//! Whole-body low-grade inflammatory tone. All gains are illustrative.
//! The existing circulating albumin and iron ledgers remain the sole mass owners.
//! No request switches this on. A missing history encodes the healthy fixed point.
use serde::{Deserialize, Serialize};
const H: u64 = 3_600_000_000;
const IL6: f64 = 1.2;
const TNF: f64 = 1.;
const CRP: f64 = 0.8;
const IL6_BREACH: f64 = 4.8;
const TNF_BREACH: f64 = 3.6;

// Compare like compartments: colonocyte uptake on the meal clock,
// guild flux on the independent continuous-diet assay.
pub(crate) fn barrier(b0: f64, butyrate: f64, reference: f64, enter_rel: f64) -> (f64, f64) {
    let ratio = butyrate / reference;
    let b = if ratio == 1. {
        b0
    } else {
        (b0 * (0.55 + 0.45 * (ratio / (ratio + 0.5)) / (1. / 1.5))).clamp(0.25, 1.10)
    };
    (b, (enter_rel / (b / b0).powf(1.6)).clamp(0.5, 12.))
}

#[derive(Copy, Clone, Debug, PartialEq)]
pub(crate) struct State {
    il6: f64,
    tnf: f64,
    crp: f64,
}
impl State {
    pub(crate) const REST: Self = Self {
        il6: IL6,
        tnf: TNF,
        crp: CRP,
    };
    pub(crate) fn sensitivity(self) -> f64 {
        // Keep the blueprint's concentration scales for *excess* cytokine.
        (1. / (1. + 0.16 * (self.tnf - TNF).max(0.) / 1.2 + 0.06 * (self.il6 - IL6).max(0.) / 1.5))
            .max(0.55)
    }
    pub(crate) fn synthesis(self) -> f64 {
        1. / (1. + 0.10 * ((self.crp - CRP).max(0.) / 15.).ln_1p())
    }
    pub(crate) fn iron(self) -> f64 {
        ((self.il6 - IL6) / 12.).clamp(0., 1.5)
    }
    pub(crate) fn report(self) -> serde_json::Value {
        serde_json::json!({"il6_pg_ml":self.il6,"il6_rel":self.il6/IL6,
            "tnfa_pg_ml":self.tnf,"crp_mg_l":self.crp,"si_immune":self.sensitivity(),
            "alb_synth_immune":self.synthesis(),"il6_iron_drive":self.iron(),
            "scope":"Illustrative low-grade and acute response. Independent assay concentrations are not additive."})
    }
}

// Store exact floating-point anchors as bits, never rounded endpoint samples.
// A protocol change commits the old preview. An observation alone cannot
// introduce a new integration boundary (including on the conservation bus).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Targets {
    il6: u64,
    tnf: u64,
    reserve: u64,
}
impl Targets {
    pub(crate) fn new(
        lps: f64,
        fat_ratio: f64,
        sasp: f64,
        sepsis: f64,
        crs: f64,
        reserve: f64,
    ) -> Self {
        let breach = (lps - 1.).max(0.);
        let adip = (fat_ratio - 1.15).max(0.);
        let il6 = IL6 + IL6_BREACH * breach + 3.5 * adip + 18.5 * sasp + 45. * sepsis + crs;
        let tnf = TNF + TNF_BREACH * breach + 2.4 * adip + 32. * sepsis;
        Self {
            il6: il6.to_bits(),
            tnf: tnf.to_bits(),
            reserve: reserve.to_bits(),
        }
    }
    fn valid(self) -> bool {
        (IL6..=1e6).contains(&f64::from_bits(self.il6))
            && (TNF..=1e4).contains(&f64::from_bits(self.tnf))
            && (0.0..=1.).contains(&f64::from_bits(self.reserve))
    }
    fn rest(self) -> bool {
        self.il6 == IL6.to_bits() && self.tnf == TNF.to_bits()
    }
}
#[derive(Copy, Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Course {
    origin_us: u64,
    initial: [u64; 3],
    target: Targets,
    // At most one antibiotic onset in the host's current infection.
    therapy: Option<(u64, Targets)>,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Saved {
    schema_version: u8,
    male: bool,
    clock_us: u64,
    #[serde(with = "exact")]
    course: Course,
}

// The surrounding JSON can cross a JavaScript number parser. Keep
// the exact bit patterns inside a string rather than unprotected u64s.
mod exact {
    use super::Course;
    use serde::{Deserialize, Deserializer, Serializer};
    pub(super) fn serialize<S: Serializer>(c: &Course, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&serde_json::to_string(c).map_err(serde::ser::Error::custom)?)
    }
    pub(super) fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Course, D::Error> {
        serde_json::from_str(&String::deserialize(d)?).map_err(serde::de::Error::custom)
    }
}

#[derive(Clone, Copy)]
pub(crate) struct ColonReference {
    pub b0: f64,
    pub enter: f64,
    pub rate: f64,
    pub matched: bool,
    pub motor_onset_us: Option<u64>,
}

// A filtered daily-equivalent uptake, not an additional material stock.
// Its associated cytokines evolve from the opening barrier of each bus cell.
#[derive(Clone, Copy, PartialEq, Debug)]
pub(crate) struct Epithelium {
    rate: f64,
    pub state: State,
}

impl Epithelium {
    pub(crate) fn start(r: ColonReference, state: State) -> Self {
        Self { rate: r.rate, state }
    }

    pub(crate) fn output(self, r: ColonReference, at: u64) -> (f64, f64) {
        // Match the healthy pulse only until a motor intervention becomes active.
        let matched = r.matched && r.motor_onset_us.is_none_or(|onset| at < onset);
        let reference = if matched && self.rate > 0. { self.rate } else { r.rate };
        barrier(r.b0, self.rate, reference, r.enter)
    }

    pub(crate) fn advance(self, r: ColonReference, course: Option<Course>, at: u64, us: u64, portal: f64) -> Self {
        use crate::living_body::microbiome_exchange::{colonocyte_butyrate_mmol, PORTAL_SHARE};
        if us == 0 { return self; }
        let h = us as f64 / H as f64;
        let uptake = colonocyte_butyrate_mmol(portal / PORTAL_SHARE);
        let rate = relax(self.rate, uptake * 24. / h, h, 1. / 36.);
        let mut t = course.map_or_else(|| Targets::new(1., 1., 0., 0., 0., 1.), |c|
            c.therapy.filter(|(edge, _)| *edge <= at).map_or(c.target, |(_, t)| t));
        let breach = (self.output(r, at).1 - 1.).max(0.);
        t.il6 = (f64::from_bits(t.il6) + IL6_BREACH * breach).to_bits();
        t.tnf = (f64::from_bits(t.tnf) + TNF_BREACH * breach).to_bits();
        Self { rate, state: evolve(self.state, t, us) }
    }

    pub(crate) fn encode(self) -> [String; 4] {
        [self.rate, self.state.il6, self.state.tnf, self.state.crp].map(|x| x.to_bits().to_string())
    }

    pub(crate) fn decode(bits: &[String; 4]) -> Result<Self, String> {
        let mut v = [0.; 4];
        for (x, b) in v.iter_mut().zip(bits) {
            *x = f64::from_bits(b.parse().map_err(|_| "invalid epithelial checkpoint")?);
            if !x.is_finite() || *x < 0. { return Err("invalid epithelial state".into()); }
        }
        let [rate, il6, tnf, crp] = v;
        Ok(Self { rate, state: State { il6, tnf, crp } })
    }
}

fn relax(x: f64, target: f64, h: f64, k: f64) -> f64 {
    let gain = -(-k * h).exp_m1();
    if gain == 1. {
        target
    } else {
        x + (target - x) * gain
    }
}
fn evolve(start: State, target: Targets, us: u64) -> State {
    if us == 0 {
        return start;
    }
    let h = us as f64 / H as f64;
    let il6 = |t| relax(start.il6, f64::from_bits(target.il6), t, 0.5);
    // Exponential midpoint with concentration held within each half hour.
    // After 48 IL-6 time constants the double-precision drive is constant.
    // Once even the slow decay gain rounds to unity the CRP tail
    // depends only on the plateau. Avoid replaying the initial transient
    // on each five-minute cell of a long-standing input.
    let mut t = if h > 96. && -(-(h - 96.) * std::f64::consts::LN_2 / 19.).exp_m1() == 1. {
        96.
    } else {
        0.
    };
    let mut crp = start.crp;
    while t < h {
        let next = if t < 96. { (t + 0.5_f64).min(h) } else { h };
        let excess = (il6((t + next) * 0.5) - IL6).max(0.);
        let set = (f64::from_bits(target.reserve) * (CRP + 4.5 * (excess / 1.5).powf(1.25)))
            .clamp(0.1, 350.);
        // 19 hours is a half-life, not an e-folding time (JCI 18921).
        crp = relax(
            crp,
            set,
            next - t,
            if set > crp {
                1. / 12.
            } else {
                std::f64::consts::LN_2 / 19.
            },
        );
        t = next;
    }
    State {
        il6: il6(h),
        tnf: relax(start.tnf, f64::from_bits(target.tnf), h, 1. / 1.5),
        crp,
    }
}
impl Course {
    fn initial(self) -> State {
        let [il6, tnf, crp] = self.initial.map(f64::from_bits);
        State { il6, tnf, crp }
    }
    pub(crate) fn resume(
        old: Option<Saved>,
        male: bool,
        start: u64,
        dt: u64,
        target: Targets,
        therapy: Option<(u64, Targets)>,
    ) -> Result<Option<Self>, String> {
        if !target.valid() || therapy.is_some_and(|(_, t)| !t.valid()) {
            return Err("invalid innate drive".into());
        }
        let initial = if let Some(saved) = old {
            let c = saved.course;
            let s = c.initial();
            if saved.schema_version != 1
                || saved.clock_us != start
                || saved.male != male
                || c.origin_us > start
                || !c.target.valid()
                || c.therapy.is_some_and(|(_, x)| !x.valid())
                || !(0.0..=1e6).contains(&s.il6)
                || !(0.0..=1e4).contains(&s.tnf)
                || !(0.0..=350.).contains(&s.crp)
            {
                return Err("invalid basal immune checkpoint".into());
            }
            if dt == 0 || (c.target == target && c.therapy == therapy) {
                return Ok(Some(c));
            }
            c.at(start)
        } else {
            State::REST
        };
        if initial == State::REST
            && (dt == 0 || (target.rest() && therapy.is_none_or(|(_, x)| x.rest())))
        {
            return Ok(None);
        }
        Ok(Some(Self {
            origin_us: start,
            initial: [initial.il6, initial.tnf, initial.crp].map(f64::to_bits),
            target,
            therapy,
        }))
    }
    pub(crate) fn save(self, male: bool, clock_us: u64) -> Saved {
        Saved {
            schema_version: 1,
            clock_us,
            male,
            course: self,
        }
    }
    pub(crate) fn at(self, us: u64) -> State {
        if let Some((edge, treated)) = self.therapy.filter(|(edge, _)| *edge < us) {
            let elapsed = edge.saturating_sub(self.origin_us);
            let at = evolve(self.initial(), self.target, elapsed);
            evolve(at, treated, us.saturating_sub(edge.max(self.origin_us)))
        } else {
            evolve(
                self.initial(),
                self.target,
                us.saturating_sub(self.origin_us),
            )
        }
    }
    pub(crate) fn therapy_edge(self) -> Option<u64> { self.therapy.map(|(at, _)| at) }
    pub(crate) fn therapy_at(self, us: u64) -> bool {
        self.therapy.is_some_and(|(t, _)| t == us)
    }
    // Canonical cells for the iron solver. Never force the whole history
    // with the final cytokine measurement. After settling, reuse its usual
    // autonomous multirate solver until the next physical change.
    pub(crate) fn iron_cell(self, us: u64, end: u64, step: u64) -> (u64, f64) {
        let mut origin = self.origin_us;
        let mut stop = end;
        if let Some((t, _)) = self.therapy {
            if t <= us {
                origin = origin.max(t)
            } else {
                stop = stop.min(t)
            }
        }
        let left = origin.max(us / step * step);
        if left < origin + 96 * H {
            stop = stop.min((us / step + 1) * step);
        }
        (stop, self.at(left).iron())
    }
}

#[cfg(test)]
mod tests {
    use serde_json::{json, Value};
    fn engine() -> crate::research::ResearchEngine {
        crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        )
        .unwrap()
    }
    fn step(
        eng: &crate::research::ResearchEngine,
        id: &str,
        seconds: f64,
        cp: &Value,
        mut q: Value,
    ) -> Value {
        q["subject"] = json!(id);
        q["elapsed_seconds"] = json!(seconds);
        q["emit_checkpoint"] = json!(true);
        if !cp.is_null() {
            q["checkpoint"] = cp.clone();
        }
        crate::living_body::step_json(eng, &q.to_string()).unwrap()
    }
    #[test]
    fn future_fibre_is_causal() {
        let e = engine();
        let plan = |fibre| json!({"daily_life":{"enabled":true,"start_hour":8,
            "schedule":[{"minute":0,"state":"sitting"}],
            "meals":[{"minute":480,"carb_g":75,"fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0},
                     {"minute":900,"carb_g":75,"fat_g":0,"protein_g":0,"sodium_mmol":0,"potassium_mmol":0,"fibre_g":fibre}]}});
        let lps = "/gut_liver_axis/portal_lps_endotoxin_fold";
        let glucose = "/conservation_bus/snapshot/derived/glucose_mg_dl";
        for id in ["female_ref", "male_ref"] {
            let run = |t, fibre| step(&e, id, t, &Value::Null, plan(fibre));
            let a = run(7200., 0.001);
            let b = run(7200., 25.);
            for path in [lps, glucose] {
                assert_eq!(val(&a, path).to_bits(), val(&b, path).to_bits());
            }
            assert_eq!(val(&run(0., 25.), lps), 1.);
            let late = run(86400., 25.);
            let low = run(86400., 0.001);
            assert!(val(&late, lps) < val(&low, lps));
            let cut = run(62013.125, 25.);
            let mut bad = plan(25.);
            bad["subject"] = json!(id);
            bad["checkpoint"] = cut["life_checkpoint"].clone();
            let rate = bad.pointer_mut("/checkpoint/stage1/epithelium/1/0").unwrap();
            let bits = rate.as_str().unwrap().parse::<u64>().unwrap();
            *rate = json!((bits ^ 1).to_string());
            for seconds in [0., 30.] {
                bad["elapsed_seconds"] = json!(seconds);
                let err = crate::living_body::step_json(&e, &bad.to_string()).unwrap_err();
                assert!(err.contains("inconsistent epithelium preview"), "{err}");
            }
            let read = step(&e, id, 0., &cut["life_checkpoint"], plan(25.));
            let split = step(&e, id, 24386.875, &read["life_checkpoint"], plan(25.));
            println!("FIBRE124B {id} 10h LPS={} glucose={} late LPS={}/{}",val(&a,lps),val(&a,glucose),val(&low,lps),val(&late,lps));
            for path in [lps, glucose, "/basal_immune/il6_pg_ml", "/life_checkpoint/stage1/epithelium"] {
                assert!(late.pointer(path).is_some());
                assert_eq!(cut.pointer(path), read.pointer(path), "{path}");
                assert_eq!(late.pointer(path), split.pointer(path), "{path}");
            }
        }
    }

    #[test]
    fn phase4a_reference_wire() {
        // Pin the shared challenge to the integrated 124b wire. The immune
        // baseline, iron and checkpoint assertions are independent of this pin.
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            for (label, t, req) in [
                ("rest", 14. * 86400., json!({})),
                (
                    "shared",
                    7200.,
                    json!({"conservation_bus":{"maintenance_intake":"adaptive"},"gi_transit":{"meal_kcal":300,"digestible_carb_g":75,"meal_solid_fraction":0}}),
                ),
                (
                    "ogtt",
                    7200.,
                    json!({"gi_transit":{"meal_kcal":300,"digestible_carb_g":75,"meal_solid_fraction":0}}),
                ),
            ] {
                let x = step(&e, id, t, &Value::Null, req);
                assert!(x.get("basal_immune").is_none());
                assert!(x.pointer("/life_checkpoint/basal_immune").is_none());
                assert!(x.pointer("/life_checkpoint/stage1/basal_immune").is_none());
                assert_eq!(val(&x, "/gut_liver_axis/portal_lps_endotoxin_fold"), 1.);
                assert_eq!(
                    val(&x, "/iron_heme/hepcidin_ng_ml"),
                    if id == "female_ref" { 22. } else { 26. }
                );
                if label == "shared" {
                    assert_eq!(
                        val(&x, "/conservation_bus/snapshot/derived/glucose_mg_dl"),
                        if id == "female_ref" {
                            145.50907222698478
                        } else {
                            135.09039167281077
                        }
                    );
                }
                println!(
                    "BASE {id} {label} {} {} glucose={} lps={} b={} hb={}",
                    crate::sha256::sha256_hex(x.to_string().as_bytes()),
                    crate::sha256::sha256_hex(x["life_checkpoint"].to_string().as_bytes()),
                    x["conservation_bus"]["snapshot"]["derived"]["glucose_mg_dl"],
                    x["gut_liver_axis"]["portal_lps_endotoxin_fold"],
                    x["gut_liver_axis"]["butyrate_mmol_day"],
                    x["iron_heme"]["hb_g_dl"]
                );
            }
        }
    }

    fn val(x: &Value, field: &str) -> f64 {
        x.pointer(field)
            .and_then(Value::as_f64)
            .unwrap_or_else(|| panic!("missing {field}"))
    }
    #[test]
    fn phase4a_gut_iron() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            for d in [14., 90.] {
                let r = step(&e, id, d * 86400., &Value::Null, json!({}));
                let x = step(
                    &e,
                    id,
                    d * 86400.,
                    &Value::Null,
                    json!({"diet_fiber_g_day":0.}),
                );
                let a = &x["iron_heme"];
                let b = &r["iron_heme"];
                println!(
                    "GUT {id} {d}d {} {}\n IRON {id} resting={b} challenged={a}",
                    x["gut_liver_axis"], x["basal_immune"]
                );
                assert!((2. ..=3.5).contains(&val(&x, "/gut_liver_axis/portal_lps_endotoxin_fold")));
                assert!(val(&x, "/basal_immune/si_immune") < 1.);
                assert!(val(&x, "/basal_immune/alb_synth_immune") < 1.);
                for p in ["/iron_v2/res_mg", "/hepcidin_ng_ml", "/ferritin_ng_ml"] {
                    assert!(val(a, p) > val(b, p), "{p}")
                }
                for p in [
                    "/iron_v2/fpn_access",
                    "/serum_iron_umol_l",
                    "/oral_iron_absorption_fraction",
                    "/transferrin_sat_pct",
                    "/hb_g_dl",
                ] {
                    assert!(val(a, p) < val(b, p), "{p}")
                }
                assert!(val(a, "/iron_v2/residual_mg").abs() < 1e-8);
            }
        }
    }
    #[test]
    fn phase4a_fractional() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let q = json!({"microbiome_exchange":{"butyrate_activity":0.},"conservation_bus":{"maintenance_intake":"adaptive"},
                 "gi_transit":{"meal_kcal":300,"digestible_carb_g":75,"meal_solid_fraction":0}});
            let at = |t, cp| step(&e, id, t, cp, q.clone());
            let a = at(6923.125, &Value::Null);
            let z = at(0., &a["life_checkpoint"]);
            let b = at(7321.25, &z["life_checkpoint"]);
            let x = at(14244.375, &Value::Null);
            let plain = at(7321.25, &a["life_checkpoint"]);
            println!(
                "SPLIT {id} {} {}",
                x["basal_immune"], x["conservation_bus"]["snapshot"]["derived"]["glucose_mg_dl"]
            );
            for p in [
                "/basal_immune/il6_pg_ml",
                "/basal_immune/tnfa_pg_ml",
                "/basal_immune/crp_mg_l",
                "/iron_heme/iron_v2/tf_mg",
                "/iron_heme/iron_v2/res_mg",
                "/conservation_bus/snapshot/stocks/albumin_plasma_g",
                "/conservation_bus/snapshot/derived/glucose_mg_dl",
            ] {
                let read = (val(&a, p) - val(&z, p)).abs();
                let split = (val(&b, p) - val(&x, p))
                    .abs()
                    .max((val(&plain, p) - val(&x, p)).abs());
                println!("REPLAY {id} {p} {read:e} {split:e}");
                assert!(read < 1e-12 && split < 1e-12);
            }
        }
    }

    #[test]
    fn phase4a_sepsis() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let q = json!({"conservation_bus":{"lung_circulation":{"sepsis":0.25}}});
            let pulse = |t| step(&e, id, t * 3600., &Value::Null, q.clone());
            let zero = pulse(0.);
            assert!(zero.get("basal_immune").is_none());
            let early = pulse(1.);
            let peak = pulse(24.);
            let post = |t| {
                step(
                    &e,
                    id,
                    t * 3600.,
                    &peak["life_checkpoint"],
                    json!({"conservation_bus":{"lung_circulation":{"sepsis":0.}}}),
                )
            };
            let crp = |v: &Value| val(v, "/basal_immune/crp_mg_l");
            let mut points = Vec::new();
            for h in [0., 0.5, 1., 2., 6., 24., 43., 62.] {
                let v = post(h);
                points.push((h + 24., crp(&v)));
            }
            println!(
                "PULSE {id} t1={} t24={} post={points:?}",
                early["basal_immune"], peak["basal_immune"]
            );
            assert_eq!(crp(&peak), points[0].1);
            assert!(crp(&early) > 0.8 && crp(&early) < crp(&peak));
            let max = points.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
            assert!((24. ..=48.).contains(&max.0));
            assert!((((points[7].1 - 0.8) / (points[6].1 - 0.8)) - 0.5).abs() < 1e-8);
        }
    }
    #[test]
    fn phase4a_age_and_diet() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let off = step(
                &e,
                id,
                14. * 86400.,
                &Value::Null,
                json!({"ageing_senescence":{"enabled":false,"baseline_age_years":75.}}),
            );
            assert!(off.get("basal_immune").is_none());
            let mut last = (1.2, 0.8);
            for q in [
                json!({"ageing_senescence":{"enabled":true,"baseline_age_years":55.}}),
                json!({"ageing_senescence":{"enabled":true,"baseline_age_years":75.}}),
                json!({"bmi":32.}),
                json!({"microbiome_preset":"antibiotic_day4"}),
                json!({"humoral_immune":{"t_cell_activation_drive":0.2}}),
            ] {
                let x = step(&e, id, 14. * 86400., &Value::Null, q.clone());
                println!(
                    "TONE {id} {q} lps={} {}",
                    x["gut_liver_axis"]["portal_lps_endotoxin_fold"], x["basal_immune"]
                );
                if q.get("ageing_senescence").is_some() {
                    let tone = (
                        val(&x, "/basal_immune/il6_pg_ml"),
                        val(&x, "/basal_immune/crp_mg_l"),
                    );
                    assert!(tone.0 > last.0 && tone.1 > last.1);
                    last = tone;
                }
                assert!(val(&x, "/basal_immune/il6_pg_ml") > 1.2);
                assert!(val(&x, "/basal_immune/crp_mg_l") > 0.8);
            }
            for fiber in [25., 30.] {
                let x = step(
                    &e,
                    id,
                    14. * 86400.,
                    &Value::Null,
                    json!({"diet_fiber_g_day":fiber}),
                );
                assert_eq!(val(&x, "/gut_liver_axis/portal_lps_endotoxin_fold"), 1.);
                assert!(x.get("basal_immune").is_none());
                println!(
                    "FIBER {id} {fiber} {} {}",
                    x["gut_liver_axis"], x["basal_immune"]
                );
            }
        }
    }
    #[test]
    fn phase4a_flux() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let meal = |activity| {
                step(
                    &e,
                    id,
                    7200.,
                    &Value::Null,
                    json!({"microbiome_exchange":{"butyrate_activity":activity},"conservation_bus":{"maintenance_intake":"adaptive"},"gi_transit":{"meal_kcal":300,"digestible_carb_g":75,"meal_solid_fraction":0}}),
                )
            };
            let a = meal(1.);
            let b = meal(0.);
            let glu = |v: &Value| val(v, "/conservation_bus/snapshot/derived/glucose_mg_dl");
            let alb = |v: &Value| {
                val(v, "/conservation_bus/snapshot/stocks/albumin_plasma_g")
                    + v.pointer("/conservation_bus/snapshot/stocks/albumin_isf_delta_g")
                        .map_or(0., |x| x.as_f64().unwrap())
            };
            println!(
                "FLUX {id} glucose {} -> {} albumin {} -> {}",
                glu(&a),
                glu(&b),
                alb(&a),
                alb(&b)
            );
            assert!(glu(&b) > glu(&a));
            assert!(alb(&b) < alb(&a));
        }
    }
    #[test]
    fn phase4a_fixed_point_and_recovery() {
        use super::*;
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let male = id == "male_ref";
            let healthy = Targets::new(1., 1., 0., 0., 0., 1.);
            let x = evolve(State::REST, healthy, 14 * 24 * H);
            assert_eq!(x, State::REST);
            assert_eq!(
                (x.il6 / IL6, x.sensitivity(), x.synthesis(), x.iron()),
                (1., 1., 1., 0.)
            );
            let r = step(&e, id, 14. * 86400., &Value::Null, json!({}));
            let iron = &r["iron_heme"]["iron_v2"];
            println!("IRON124B {id} hepcidin={} absorbed={} mg residual={} mg",
                r["iron_heme"]["hepcidin_ng_ml"], iron["absorbed_mg"], iron["residual_mg"]);
            assert!((val(iron, "/absorbed_mg") - val(iron, "/daily_absorption/0")).abs() < 1e-9);
            assert!(val(iron, "/residual_mg").abs() < 1e-9);
            let old = &r["life_checkpoint"];
            assert!(old.get("basal_immune").is_none());
            let idle = step(&e, id, 0., old, json!({}));
            let rest = step(&e, id, 37.5, &idle["life_checkpoint"], json!({}));
            assert_eq!(
                val(&rest, "/iron_heme/hepcidin_ng_ml"),
                if male { 26. } else { 22. }
            );
            assert!(rest.get("basal_immune").is_none());
            // A single-owner legacy fibre assay must start from a passive
            // save. Keep the preceding bare-day and read checks live.
            let diet = json!({"diet_fiber_g_day":0.});
            let mut conflict = diet.clone();
            conflict["subject"] = json!(id);
            conflict["checkpoint"] = old.clone();
            conflict["elapsed_seconds"] = json!(9234.125);
            assert!(crate::living_body::step_json(&e, &conflict.to_string()).is_err());
            let passive = step(&e, id, 14. * 86400., &Value::Null, json!({"daily_life":{"enabled":false}}));
            let old = &passive["life_checkpoint"];
            let a = step(&e, id, 9234.125, old, diet.clone());
            let read = step(&e, id, 0., &a["life_checkpoint"], diet.clone());
            let b = step(&e, id, 863451.5625, &read["life_checkpoint"], diet.clone());
            let x = step(&e, id, 872685.6875, old, diet);
            assert_eq!(
                a["life_checkpoint"]["basal_immune"],
                read["life_checkpoint"]["basal_immune"]
            );
            assert_eq!(b["basal_immune"], x["basal_immune"]);
            assert_eq!(b["iron_heme"]["iron_v2"], x["iron_heme"]["iron_v2"]);
            let after = step(
                &e,
                id,
                7. * 86400.,
                &b["life_checkpoint"],
                json!({"diet_fiber_g_day":30.}),
            );
            assert!(val(&after, "/basal_immune/crp_mg_l") < val(&b, "/basal_immune/crp_mg_l"));
            assert!(
                val(&after, "/iron_heme/hepcidin_ng_ml") < val(&b, "/iron_heme/hepcidin_ng_ml")
            );
            let mut bad: Saved =
                serde_json::from_value(a["life_checkpoint"]["basal_immune"].clone()).unwrap();
            let us = bad.clock_us;
            bad.course.initial[0] = f64::NAN.to_bits();
            assert!(Course::resume(Some(bad), male, us, 0, healthy, None).is_err());
            println!(
                "PASSIVE {id} rest={} recovered_crp={} recovered_hepcidin={}",
                State::REST.report(),
                after["basal_immune"]["crp_mg_l"],
                after["iron_heme"]["hepcidin_ng_ml"]
            );
        }
    }
    #[test]
    fn phase4a_lag_boundaries() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let on = |t, cp, delayed| {
                let mut q = json!({"conservation_bus":{"lung_circulation":{"sepsis":0.2}}});
                if delayed {
                    q["acute_clinical"] = json!({"sepsis_antibiotic_delay_hours":2.125});
                }
                step(&e, id, t, cp, q)
            };
            let a = on(7650., &Value::Null, true);
            let control = on(7650., &Value::Null, false);
            assert_eq!(a["basal_immune"], control["basal_immune"]);
            let x = on(43200., &Value::Null, true);
            let b = on(35550., &a["life_checkpoint"], true);
            let untreated = on(43200., &Value::Null, false);
            assert_eq!(b["basal_immune"], x["basal_immune"]);
            assert_eq!(b["iron_heme"]["iron_v2"], x["iron_heme"]["iron_v2"]);
            assert!(
                val(&x, "/basal_immune/il6_pg_ml") < val(&untreated, "/basal_immune/il6_pg_ml")
            );
            println!(
                "DELAY {id} treated={} untreated={}",
                x["basal_immune"]["il6_pg_ml"], untreated["basal_immune"]["il6_pg_ml"]
            );
        }
    }
    #[test]
    fn phase4a_clinical_assay_is_separate() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let simulate = |t, hepatic| {
                step(
                    &e,
                    id,
                    t,
                    &Value::Null,
                    json!({
                        "acute_clinical":{"bacterial_sepsis_inoculum":0.2},
                        "conservation_bus":{"liver_coag_brain":{"fibrosis_frac":hepatic}}
                    }),
                )
            };
            let a = simulate(60., 0.);
            let b = simulate(24. * 3600., 0.);
            let impaired = simulate(24. * 3600., 0.5);
            let crp = |v: &Value| val(v, "/basal_immune/crp_mg_l");
            let hamp = |v: &Value| val(v, "/iron_heme/iron_v2/immune_course/hepcidin_ng_ml");
            assert!(crp(&b) > crp(&a));
            assert!(hamp(&b) > hamp(&a));
            assert!(crp(&impaired) < crp(&b));
            assert_eq!(
                val(&b, "/basal_immune/il6_pg_ml"),
                val(&impaired, "/basal_immune/il6_pg_ml")
            );
            println!(
                "CLINICAL {id} hepcidin_1min={} hepcidin_24h={} CRP_24h={} reduced_reserve={}",
                hamp(&a),
                hamp(&b),
                crp(&b),
                crp(&impaired)
            );
        }
    }
}
