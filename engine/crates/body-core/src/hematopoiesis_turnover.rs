//! Slow blood cell kinetics. The iron checkpoint retains the only Fe pools.
//! A clipped observation is disposable until the forcing actually changes.
use super::LivingBodyRequest;
use crate::conservation_bus::{CompartmentSnapshot, CompartmentState};
use crate::iron_heme::flux::{Checkpoint, Marrow, RenalReserve, Stocks};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::cell::Cell;

const DAY: f64 = 86_400_000_000.;
const STEP: u64 = 300_000_000;

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Cells {
    epo: f64,
    sensor: f64,
    prog: f64,
    mat1: f64,
    mat2: f64,
    total: f64,
    cgp: f64,
    mk: f64,
    pub(crate) platelets: f64,
}

fn relax(x: f64, target: f64, rate_dt: f64) -> f64 {
    x + (target - x) * -(-rate_dt).exp_m1()
}

impl Cells {
    pub(crate) const REST: Self = Self {
        epo: 1.,
        sensor: 0.,
        prog: 1.,
        mat1: 1.,
        mat2: 1.,
        total: 7.2,
        cgp: 3.6,
        mk: 1.,
        platelets: 250.,
    };

    fn check(self) -> Result<(), String> {
        if self.total <= 0.
            || self.cgp > self.total
            || self.epo <= 0.
            || self.epo > 10.
            || !self.sensor.is_finite()
            || ![
                self.prog,
                self.mat1,
                self.mat2,
                self.total,
                self.cgp,
                self.mk,
                self.platelets,
            ]
            .iter()
            .all(|x| x.is_finite() && *x >= 0.)
        {
            return Err("invalid marrow state".into());
        }
        Ok(())
    }

    fn tpo(self, reserve: f64) -> f64 {
        (reserve / (0.25 + 0.75 * self.platelets / 250.)).clamp(0.15, 6.)
    }

    // A Phase 3B cortisol sample and an exogenous glucocorticoid equivalent
    // enter a single receptor drive. Redistribution cannot change total.
    fn partition(&mut self, cort_rel: f64, exo_gc_potency: f64, hours: f64) {
        let p = (cort_rel + exo_gc_potency).powf(0.65);
        self.cgp = relax(self.cgp, self.total * p / (1. + p), hours / 0.5);
    }

    fn turnover(&mut self, dt: f64, reserve: f64, shunt: f64, age: f64, dose: f64, gcsf: bool) {
        let (kill, growth, transit) = crate::acute_clinical::marrow_rates(age, gcsf, dose);
        let suppression = if age <= 6.5 { dose.min(1.) } else { 0. };
        let removal = 1. + 0.85 * shunt;
        let tpo = self.tpo(reserve);
        self.platelets = relax(self.platelets, 250. * self.mk / removal, dt * removal / 9.);
        self.mk = relax(self.mk, tpo.powf(0.65) * (1. - 0.75 * suppression), dt / 4.);

        // At equal partition k_clear * CGP = k_clear * total/2.
        // Exchange alone must not alter production or survival.
        let prior = self.total;
        self.total = relax(prior, 7.2 * self.mat2, dt * 2.31 / 2.);
        self.cgp *= self.total / prior;
        self.mat2 = relax(self.mat2, self.mat1, dt * transit);
        self.mat1 = relax(self.mat1, self.prog, dt * transit);
        let capacity = 1. + 0.25 * suppression;
        let source = growth * self.prog.max(0.02);
        let rate = source + kill;
        self.prog = relax(self.prog, source * capacity / rate, dt * rate);
    }

    pub(crate) fn report(self, reserve: f64) -> Value {
        json!({"epo_fold":self.epo,"circulating_neutrophils_1e9_l":self.cgp,
            "marginated_neutrophils_1e9_l":self.total-self.cgp,
            "tpo_rel":self.tpo(reserve),"megakaryocyte_rel":self.mk,
            "platelet_baseline_1e9_l":self.platelets,
            "scope":"Illustrative pre-haemostasis pools. Acute binding and transfusion are local assays."})
    }
}

// Both anchors share the accepted solver clock. No extra conserved blood
// stock: only the maturation, hormone and distribution variables live here.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Memory {
    anchor_us: u64,
    end_us: u64,
    anchor: Cells,
    pub(crate) current: Cells,
    protocol: String,
    shared: bool,
}

impl Memory {
    fn check(&self, at: u64) -> Result<(), String> {
        self.anchor.check()?;
        self.current.check()?;
        if self.end_us != at
            || self.anchor_us > at
            // In shared mode the bus and iron anchors must also agree.
            // The autonomous marrow clock still has five-minute cells.
            || at - self.anchor_us >= if self.shared {
                crate::conservation_bus::active::QUIET_TICK
            } else { STEP }
            || self.protocol.len() != 64
            || !self.protocol.bytes().all(|b| b.is_ascii_hexdigit())
        {
            return Err("invalid marrow clock".into());
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Handoff {
    pub(crate) iron: Checkpoint,
    pub(crate) memory: Memory,
}

fn endocrine(req: &LivingBodyRequest) -> bool {
    req.endocrine_axes.adrenal_engaged(0., 0.)
        || req
            .drugs
            .iter()
            .any(|d| super::regimen::marrow_drug(&d.id) && d.dose_scale > 0.)
}

// Resolve the existing absolute host clock once. An unphased adult is
// the mean endocrine state, never an invented local time at each resume.
pub(super) fn phase(daily: Option<&super::daily::Clock>, at: u64) -> Option<u64> {
    daily.map(|clock| {
        ((clock.hour(at) * 3.6e9).round() as u64 + DAY as u64 - at % DAY as u64) % DAY as u64
    })
}

fn forcing(req: &LivingBodyRequest, phase: Option<u64>) -> String {
    let mut axes = req.endocrine_axes.clone();
    axes.elapsed_us_at_start = 0;
    let drugs: Vec<_> = req
        .drugs
        .iter()
        .filter(|d| super::regimen::marrow_drug(&d.id) || d.id == "filgrastim")
        .map(|d| {
            (
                &d.id,
                d.dose_scale,
                d.start_day,
                req.pharmacogenomics.marrow_scale(&d.id),
            )
        })
        .collect();
    let key = format!(
        "{phase:?}/{axes:?}/{drugs:?}/{:?}/{:?}/{:?}/{:?}",
        req.iron_heme,
        req.iron_v2,
        req.genes.get("IL6"),
        (
            req.bone_mineral.postmenopausal_estrogen_loss,
            req.bone_mineral
                .renal_challenge
                .renal_membrane_klotho_competence
        )
    );
    crate::sha256::sha256_hex(key.as_bytes())
}

fn advance_cells(
    c: &mut Cells,
    phase: Option<u64>,
    req: &LivingBodyRequest,
    at: u64,
    us: u64,
    reserve: f64,
    shunt: f64,
    cort_rel: Option<f64>,
) {
    let day = at as f64 / DAY;
    let dt = us as f64 / DAY;
    let (mut dose, mut age, mut gcsf) = (0., f64::INFINITY, false);
    for d in &req.drugs {
        if d.dose_scale <= 0. || day < d.start_day {
            continue;
        }
        if d.id == "filgrastim" {
            gcsf = true;
        }
        if super::regimen::marrow_drug(&d.id) {
            let level = d.dose_scale * req.pharmacogenomics.marrow_scale(&d.id);
            if day - d.start_day <= 6.5 && level > dose {
                dose = level;
                age = day - d.start_day;
            }
        }
    }
    c.turnover(dt, reserve, shunt, age, dose, gcsf);
    // Sample the host HPA trajectory on the left. Its existing receptor
    // equivalent already includes exogenous steroids. Never add them twice.
    let x = &req.endocrine_axes;
    let excess = if x.adrenal_engaged(0., 0.) {
        let mut axis = x.clone();
        axis.elapsed_us_at_start = 0;
        crate::endocrine_axes::glucocorticoid_excess_at_day(&axis, 0., 0., day)
    } else {
        0.
    };
    // Existing T2.5 unit-mean endogenous circadian multiplier. The host
    // receptor excess, including exogenous steroid, is additive only.
    let circadian = cort_rel.unwrap_or_else(|| phase.map_or(1., |origin| {
        let angle = std::f64::consts::TAU * ((origin + at) % DAY as u64) as f64 / DAY;
        1. + 0.45 * (angle - 2.).cos()
    }));
    c.partition(circadian, excess, dt * 24.);
}

// Without a shared circulation only a dated endocrine or marrow challenge
// needs a cursor. No healthy passive JSON or checkpoint field is required.
pub(crate) fn standalone(
    req: &LivingBodyRequest,
    start: u64,
    dt: u64,
    phase: Option<u64>,
) -> Result<Option<Memory>, String> {
    let old = req
        .checkpoint
        .as_ref()
        .and_then(|p| p.hematopoiesis.as_deref());
    if old.is_none() && phase.is_none() && !endocrine(req) {
        return Ok(None);
    }
    let protocol = forcing(req, phase);
    if let Some(m) = old {
        m.check(start)?;
    }
    let (mut at, mut c) = match old {
        Some(m) if !m.shared && m.protocol == protocol => (m.anchor_us, m.anchor),
        Some(m) => (start, m.current),
        None => (start, Cells::REST),
    };
    let end = start + dt;
    while end - at >= STEP {
        advance_cells(&mut c, phase, req, at, STEP, 1., 0., None);
        at += STEP;
    }
    let anchor = c;
    if end > at {
        advance_cells(&mut c, phase, req, at, end - at, 1., 0., None);
    }
    c.check()?;
    Ok(Some(Memory {
        anchor_us: at,
        end_us: end,
        anchor,
        current: c,
        protocol,
        shared: false,
    }))
}

#[derive(Clone, Copy)]
pub(crate) struct Tick(Cells, Stocks);

// One immutable erythroid reference per host solve. Each edge still admits
// and validates its own dated iron stocks, independently of the template.
pub(crate) struct Prepared<'a> {
    req: &'a LivingBodyRequest,
    phase: Option<u64>,
    marrow: Marrow,
    protocol: String,
    renal_protocol: String,
}

impl<'a> Prepared<'a> {
    pub(crate) fn new(req: &'a LivingBodyRequest, phase: Option<u64>, prior: Option<&Handoff>) -> Self {
        let cp = prior.map(|p| &p.iron)
            .or_else(|| req.checkpoint.as_ref().and_then(|p| p.iron_v2.as_ref()));
        let protocol = forcing(req, phase);
        let renal_protocol = crate::sha256::sha256_hex(format!("renal_marrow_v1/{protocol}").as_bytes());
        Self { req, phase, marrow: Marrow::new(req, cp), protocol, renal_protocol }
    }
}

pub(crate) struct Session<'a> {
    req: &'a LivingBodyRequest,
    phase: Option<u64>,
    marrow: &'a Marrow,
    protocol: &'a str,
    pub(crate) same: bool,
    pub(crate) tick: Cell<Tick>,
    previous: Tick,
    legacy_read: bool,
}

impl<'a> Session<'a> {
    fn capacity(req: &LivingBodyRequest, structural_gfr: f64) -> f64 {
        req.excretion.renal().and_then(|renal| renal.indexed_gfr)
            .map_or(structural_gfr, |g| g.ml_min_per_1_73m2)
    }

    pub(crate) fn open(
        prepared: &'a Prepared<'_>,
        prev: Option<&Handoff>,
        start: u64,
        anchor: u64,
        disturbed: bool,
        immune: Option<crate::basal_immune_axis::Course>,
        structural_gfr: f64,
        read_only: bool,
    ) -> Result<Option<Self>, String> {
        let (req, phase) = (prepared.req, prepared.phase);
        let prior = req.checkpoint.as_ref();
        let old = prev
            .map(|p| &p.memory)
            .or_else(|| prior.and_then(|p| p.hematopoiesis.as_deref()));
        let cp = prev
            .map(|p| &p.iron)
            .or_else(|| prior.and_then(|p| p.iron_v2.as_ref()));
        if old.is_none()
            && phase.is_none()
            && !disturbed
            && !endocrine(req)
            && !req.iron_heme.is_engaged()
            && req.iron_v2.is_none()
            && req.genes.get("IL6").copied().unwrap_or(0.) <= 0.
        {
            // The equilibrium net flow is identically zero. U1 keeps its
            // ordinary dietary and obligatory losses on the autonomous clock.
            return Ok(None);
        }
        let marrow = &prepared.marrow;
        let (opening, left) = marrow.admit(cp, start, immune)?;
        // Old fractional CKD saves contain a preview integrated under the
        // healthy turnover law. Verify a read with that law. At the first
        // positive continuation, a different forcing key promotes the
        // observed edge, never replaying past time under new physiology.
        let impaired = Self::capacity(req, structural_gfr) < 65.;
        let legacy_read = impaired && read_only
            && old.is_some_and(|m| m.shared && m.protocol == prepared.protocol);
        let protocol = if impaired && !legacy_read {
            prepared.renal_protocol.as_str()
        } else {
            prepared.protocol.as_str()
        };
        let same = if let Some(m) = old {
            m.check(start)?;
            if m.shared
                && (cp.map(Checkpoint::edges) != Some((m.anchor_us, start))
                    || m.anchor_us != anchor)
            {
                return Err("mismatched blood and iron anchors".into());
            }
            m.shared && m.protocol == protocol
        } else {
            false
        };
        let previous = Tick(old.map_or(Cells::REST, |m| m.current), opening);
        let tick = Cell::new(if same {
            marrow.check(left)?;
            Tick(old.unwrap().anchor, left)
        } else {
            previous
        });
        Ok(Some(Self {
            req,
            phase,
            marrow,
            protocol,
            same,
            tick,
            previous,
            legacy_read,
        }))
    }

    pub(crate) fn reset(&self) {
        self.tick.set(self.previous);
    }

    pub(crate) fn finish(self, anchor_us: u64, left: Tick, end_us: u64) -> Handoff {
        let current = self.tick.get();
        Handoff {
            iron: self.marrow.checkpoint(anchor_us, left.1, end_us, current.1),
            memory: Memory {
                anchor_us,
                end_us,
                anchor: left.0,
                current: current.0,
                protocol: self.protocol.to_owned(),
                shared: true,
            },
        }
    }

    pub(crate) fn trial(
        &self,
        s: &CompartmentSnapshot,
        structural_gfr: f64,
        at: u64,
        us: u64,
        external_l: f64,
        shunt: f64,
        cort_rel: Option<f64>,
        extra_inflammation: f64,
        meal_fe_mg: Option<(f64, Option<f64>)>,
    ) -> Result<(Tick, f64), String> {
        let Tick(mut c, mut iron) = self.tick.get();
        let reference = CompartmentState::reference(s.subject);
        let r = reference.rbc_volume_l;
        let dt = us as f64 / 3.6e9;
        // Reuse the existing donation/altitude sensor, EPO half life and
        // saturating marrow response. Do not apply the independent recovery
        // assay's production a second time to these circulating Fe stocks.
        let z = self.req.iron_heme.altitude_m;
        let sat = if z <= 2000. {
            0.975 - 0.051 * z / 2000.
        } else if z <= 3000. {
            0.924 - 0.044 * (z - 2000.) / 1000.
        } else {
            0.88 - 0.082 * (z - 3000.) / 1000.
        };
        use crate::gen::oxygen::hill_so2 as oxygen;
        let saturation = (sat / 0.975).min(oxygen(s.stocks.pao2_mmhg) / oxygen(95.));
        let ratio = self.marrow.fraction(iron);
        let hct = r / (r + reference.plasma_volume_l);
        let deficit = 1. - saturation * ratio / (1. - hct + hct * ratio);
        let e = (3.2684785256547895 * c.epo.ln()).clamp(-40., 40.).exp();
        let gain = 2.2 * e / (1.2 + e);
        // Use the left-held capacity, never filtration during a bleed,
        // transient hypoperfusion, or the end of the requested trajectory.
        let reserve = if self.legacy_read {
            RenalReserve::default()
        } else {
            RenalReserve::new(Self::capacity(self.req, structural_gfr))
        };
        let target = reserve.epo_target(c.sensor);
        c.sensor = relax(c.sensor, deficit, dt / 1.5);
        c.epo = relax(c.epo, target, dt * std::f64::consts::LN_2 / 5.2);
        let chemo = (1. - c.mat2).clamp(0., 1.);
        let net = self.marrow.step(
            &mut iron,
            at,
            us,
            s.derived.gfr_ml_min,
            reserve,
            gain,
            chemo,
            external_l / r,
            extra_inflammation,
            meal_fe_mg,
        )?;
        advance_cells(
            &mut c,
            self.phase,
            self.req,
            at,
            us,
            s.stocks.hepatic_synthetic_reserve,
            shunt,
            cort_rel,
        );
        c.check()?;
        Ok((Tick(c, iron), net * r))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{living_body::step_json, research::ResearchEngine};
    const BOTH: [&str; 2] = ["female_ref", "male_ref"];
    fn engine() -> ResearchEngine {
        ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        )
        .unwrap()
    }
    fn run(e: &ResearchEngine, id: &str, q: &Value, seconds: f64, prev: &Value) -> Value {
        let mut r = q.clone();
        r["subject"] = json!(id);
        r["elapsed_seconds"] = json!(seconds);
        r["emit_checkpoint"] = json!(true);
        r["checkpoint"] = prev["life_checkpoint"].clone();
        step_json(e, &r.to_string()).unwrap_or_else(|err| panic!("{id} {seconds} {q} {err}"))
    }
    fn val(v: &Value, path: &str) -> f64 {
        v.pointer(path)
            .and_then(Value::as_f64)
            .unwrap_or_else(|| panic!("missing {path}"))
    }
    fn loss() -> Value {
        json!({"trauma":{"haemorrhage":{"whole_blood_loss_ml":500.,"bleed_duration_min":10.}}})
    }
    fn liver() -> Value {
        json!({"conservation_bus":{"liver_coag_brain":{"fibrosis_frac":0.7,"portosystemic_shunt_frac":0.5}}})
    }
    fn altitude() -> Value {
        json!({"conservation_bus":{"maintenance_intake":"adaptive"},"iron_heme":{"altitude_m":3000.}})
    }
    fn steroid() -> Value {
        json!({"endocrine_axes":{"dexamethasone_load":2.0}})
    }
    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-12, "{a} != {b}");
    }
    fn cells(v: &Value) -> &Value {
        &v["iron_heme"]["hematopoiesis"]
    }
    fn rbc(v: &Value) -> f64 {
        val(v, "/conservation_bus/snapshot/stocks/rbc_volume_l")
    }
    fn heme(v: &Value, n: &str) -> f64 {
        v["iron_heme"][n].as_f64().unwrap()
    }
    #[test]
    fn resting_fixed_point_and_old_checkpoint() {
        let e = engine();
        for id in BOTH {
            let q = json!({"conservation_bus":{"maintenance_intake":"adaptive"}});
            let a = run(&e, id, &q, 0., &Value::Null);
            let pv = "/conservation_bus/snapshot/stocks/plasma_volume_l";
            for day in [14., 30., 90.] {
                let b = run(&e, id, &q, day * 86400., &Value::Null);
                println!(
                    "rest {id} {day} rbc {} plasma {} cells {} retic {}",
                    rbc(&b),
                    val(&b, pv),
                    cells(&b),
                    heme(&b, "reticulocyte_pct")
                );
                close(rbc(&a), rbc(&b));
                // The host fluid solver has its own numerical drift.
                // Compare cell contributions at the identical plasma stock.
                let hct = |cells: f64, plasma: f64| cells / (cells + plasma);
                close(hct(rbc(&b), val(&b, pv)), hct(rbc(&a), val(&b, pv)));
                let delta = hct(rbc(&b), val(&b, pv)) - hct(rbc(&a), val(&a, pv));
                println!("host Hct {id} {day} delta={delta:e}");
                assert!(delta.abs() < 1e-7);
                assert_eq!(cells(&a), cells(&b));
                close(heme(&b, "reticulocyte_pct"), 1.2);
            }
            // Bare days now have active marrow. Exercise old-save admission
            // using an actual passive clock, with no daily schedule.
            let passive = run(&e, id, &json!({"daily_life":{"enabled":false}}), 86400., &Value::Null);
            assert!(passive["life_checkpoint"].get("hematopoiesis").is_none());
            assert!(passive["iron_heme"].get("hematopoiesis").is_none());
            let later = run(&e, id, &loss(), 600., &passive);
            assert!(rbc(&later) < rbc(&a));
        }
    }

    #[test]
    fn standard_iron_has_one_food_boundary_and_distinct_oral_input() {
        let e = engine();
        for id in BOTH {
            for oral in [0., 1.] {
                let q = json!({"daily_life":{"enabled":true,"start_hour":8},
                    "iron_v2":{"active":true,"oral_fe_mg_day":oral}});
                let v = run(&e, id, &q, 86400., &Value::Null);
                let iron = &v["iron_heme"]["iron_v2"];
                let food = val(iron, "/daily_absorption/0");
                let extra = val(iron, "/absorbed_mg") - food;
                assert!(food > 0. && val(iron, "/residual_mg").abs() < 1e-9);
                if oral == 0. {
                    assert_eq!(extra, 0.);
                } else {
                    assert!(extra > 0. && extra < oral);
                }
                println!("FOOD124B {id} absorbed food={food} extra={extra}");
            }
        }
    }

    #[test]
    fn altitude_reference_keeps_live_marrow() {
        let e = engine();
        for id in BOTH {
            let q = json!({"iron_heme":{"active":true,"altitude_m":3454}});
            let r = run(&e, id, &q, 28. * 86400., &Value::Null);
            let iron = &r["iron_heme"];
            let reference = &iron["recovery"];
            assert_eq!(reference["role"], "post_refill_constant_plasma_reference");
            let fold = val(reference, "/hb_mass_fold");
            let peak = val(reference, "/peak_growth_day");
            assert!(fold > 1. && (0.0..=28.).contains(&peak));
            let pv = val(&r, "/conservation_bus/snapshot/stocks/plasma_volume_l");
            let hb = val(iron, "/iron_v2/hb_mass_g") / (10. * (rbc(&r) + pv));
            assert!((hb - heme(&r, "hb_g_dl")).abs() <= 0.0005);
            println!("ALT124B {id} fold={fold} peak={peak} hb={hb}");
        }
    }

    #[test]
    fn donation_and_hypoxia() {
        let e = engine();
        for id in BOTH {
            let f = id == "female_ref";
            let ref_fe = if f { 2100. } else { 2500. };
            let ref_l = if f {
                2.6 * 0.4 / 0.6
            } else {
                3.1 * 0.44 / 0.56
            };
            for (label, q) in [("withdrawal", loss()), ("altitude", altitude())] {
                let mut past = Value::Null;
                let mut time = 0.;
                let mut last = ref_l;
                let mut low = ref_l;
                for seconds in [
                    600.,
                    86400.,
                    5. * 86400.,
                    14. * 86400.,
                    42. * 86400.,
                    60. * 86400.,
                ] {
                    let v = run(&e, id, &q, seconds - time, &past);
                    let iron = &v["iron_heme"]["iron_v2"];
                    let x = rbc(&v);
                    let residual = x - ref_l * val(iron, "/rbc_mg") / ref_fe;
                    let pv = val(&v, "/conservation_bus/snapshot/stocks/plasma_volume_l");
                    let audit = &v["conservation_bus"]["audit"];
                    let ledger = x - last - val(audit, "/boundary/rbc_l");
                    let epo = val(cells(&v), "/epo_fold");
                    let retic = heme(&v, "reticulocyte_pct");
                    println!("{id} {label} d={} RBC={x} Hct={} Hb={} retic={retic} EPO={epo} FeLoss={} FeResidual={} link={residual:e} boundary={ledger:e}",seconds/86400.,x/(pv+x),heme(&v,"hb_g_dl"),iron["bleed_mg"],iron["residual_mg"]);
                    let expected_hb = x / ref_l
                        * if f {
                            13.5 * 10. * (ref_l + 2.6)
                        } else {
                            15. * 10. * (ref_l + 3.1)
                        };
                    let hb_error = val(iron, "/hb_mass_g") - expected_hb;
                    println!(
                        "Hb mass delta_g={hb_error:e} audit_L={:e}",
                        val(audit, "/max_volume_balance_residual")
                    );
                    close(hb_error, 0.);
                    close(residual, 0.);
                    close(ledger, 0.);
                    assert!(val(audit, "/max_volume_balance_residual") < 1e-12);
                    if seconds == 600. {
                        close(retic, 1.2);
                        if label == "withdrawal" {
                            assert!(x < ref_l);
                            low = x;
                        } else {
                            close(x, ref_l);
                        }
                    }
                    if seconds == 86400. {
                        assert!(epo > 1.);
                        close(x, low);
                        close(retic, 1.2);
                    }
                    if seconds == 5. * 86400. {
                        assert!(retic > 1.2);
                    }
                    if seconds >= 42. * 86400. {
                        assert!(x > low);
                    }
                    past = v;
                    last = x;
                    time = seconds;
                }
            }
        }
    }
    #[test]
    fn daily_clock_and_chemo() {
        let e = engine();
        for id in BOTH {
            let q = json!({"daily_life":{"enabled":true,"start_hour":0}});
            let morning = run(&e, id, &q, 8. * 3600., &Value::Null);
            let night = run(&e, id, &q, 20. * 3600., &Value::Null);
            let a = val(cells(&morning), "/circulating_neutrophils_1e9_l");
            let b = val(cells(&night), "/circulating_neutrophils_1e9_l");
            println!("clock {id} {a} {b}");
            assert!(a > 3.6 && b < 3.6);
            for v in [&morning, &night] {
                close(
                    val(cells(v), "/circulating_neutrophils_1e9_l")
                        + val(cells(v), "/marginated_neutrophils_1e9_l"),
                    7.2,
                );
            }
            let mut c = Cells::REST;
            for _ in 0..(6 * 288) {
                c.turnover(1. / 288., 1., 0., 1., 1., false);
            }
            let nadir = c.cgp;
            let plt = c.platelets;
            for _ in 0..(40 * 288) {
                c.turnover(1. / 288., 1., 0., 10., 0., false);
            }
            println!("marrow {id} {nadir} {} {plt} {}", c.cgp, c.platelets);
            assert!(nadir < 3.6 && c.cgp > nadir && plt < 250. && c.platelets > plt);
        }
    }

    #[test]
    fn reversible_partition_and_steroid() {
        let e = engine();
        for id in BOTH {
            let mut c = Cells::REST;
            for hour in 0..48 {
                let cort = 1. + 0.65 * (std::f64::consts::TAU * (hour as f64 - 8.) / 24.).cos();
                c.partition(cort, 0., 1.);
                close(c.total, 7.2);
                if hour == 8 {
                    assert!(c.cgp > 4.03 && c.cgp < 4.40);
                    println!("morning {id} {}", c.cgp);
                }
            }
            c.partition(1., 3., 8.);
            println!("partition c4 {id} {}", c.cgp);
            assert!(c.cgp > 5.1);
            close(c.total, 7.2);
            c.partition(1., 0., 24.);
            close(c.cgp, 3.6);
            let v = run(&e, id, &steroid(), 8. * 3600., &Value::Null);
            println!("steroid {id} {}", cells(&v));
            let circ = val(cells(&v), "/circulating_neutrophils_1e9_l");
            let m = val(cells(&v), "/marginated_neutrophils_1e9_l");
            assert!(circ > 3.6 && m < 3.6);
            close(circ + m, 7.2);
        }
    }
    #[test]
    fn hepatic_tpo_and_recovery() {
        let e = engine();
        for id in BOTH {
            let mut past = Value::Null;
            let mut last = 250.;
            let mut day = 0.;
            for end in [1., 4., 14., 21., 30., 60.] {
                let q = if end <= 30. { liver() } else { json!({}) };
                let v = run(&e, id, &q, (end - day) * 86400., &past);
                let p = val(cells(&v), "/platelet_baseline_1e9_l");
                println!(
                    "hepatic {id} {end}d {} coag {}",
                    cells(&v),
                    v["coagulation"]["circulating_platelets_1e9_l"]
                );
                if end <= 30. {
                    assert!(p < last);
                } else {
                    assert!(p > last);
                }
                if end == 1. {
                    assert!(p > 220.);
                }
                if end == 30. {
                    assert!(p < 150.);
                }
                assert_eq!(
                    val(&v, "/coagulation/circulating_platelets_1e9_l"),
                    (p * 1000.).round() / 1000.
                );
                last = p;
                day = end;
                past = v;
            }
        }
    }
    #[test]
    fn iron_donor_and_module_order() {
        let e = engine();
        for id in BOTH {
            let a = run(&e, id, &altitude(), 14. * 86400., &Value::Null);
            let mut q = altitude();
            q["iron_v2"] = json!({"initial_store_fraction":0.});
            let b = run(&e, id, &q, 14. * 86400., &Value::Null);
            println!("available Fe vs depleted {id}: {} {}", rbc(&a), rbc(&b));
            assert!(rbc(&a) > rbc(&b));
            for k in ["tf_mg", "res_mg", "marrow_mg", "rbc_mg", "hepatic_mg"] {
                assert!(b["iron_heme"]["iron_v2"][k].as_f64().unwrap() >= 0.);
            }
            let mut q = loss();
            let normal = run(&e, id, &q, 6. * 86400. + 79.8125, &Value::Null);
            for order in [
                json!("reversed"),
                json!({"shuffled":7}),
                json!({"shuffled":128}),
                json!({"shuffled":389}),
            ] {
                q["conservation_bus"] = json!({"order":order});
                let other = run(&e, id, &q, 6. * 86400. + 79.8125, &Value::Null);
                assert_eq!(rbc(&normal), rbc(&other));
                assert_eq!(normal["iron_heme"], other["iron_heme"]);
            }
        }
    }

    #[test]
    fn releases_after_causal_withdrawal_and_reserve_recovery() {
        let e = engine();
        for id in BOTH {
            let q = loss();
            let entry = run(&e, id, &q, 300.123456, &Value::Null);
            let zero = run(&e, id, &q, 0., &entry);
            let end = 7. * 86400. + 0.875;
            let final_leg = run(&e, id, &q, end - 300.123456, &zero);
            let direct = run(&e, id, &q, end, &Value::Null);
            assert_eq!(
                final_leg["life_checkpoint"]["iron_v2"],
                direct["life_checkpoint"]["iron_v2"]
            );
            assert_eq!(rbc(&final_leg), rbc(&direct));
            assert_eq!(cells(&final_leg), cells(&direct));
            let mut bad = zero.clone();
            bad["life_checkpoint"]["hematopoiesis"]["end_us"] = json!(0);
            assert!(step_json(
                &e,
                &json!({"subject":id,"elapsed_seconds":1.,"checkpoint":bad["life_checkpoint"]})
                    .to_string()
            )
            .is_err());
            let mut c = Cells::REST;
            for _ in 0..(30 * 288) {
                c.turnover(1. / 288., 0.3, 0.5, 0., 0., false);
            }
            let depressed = c.platelets;
            for _ in 0..(30 * 288) {
                c.turnover(1. / 288., 1., 0., 0., 0., false);
            }
            println!("reserve release {id} {depressed} -> {}", c.platelets);
            assert!(c.platelets > depressed && c.platelets < 260.);
        }
    }

    #[test]
    fn ckd_marrow_and_fractional_replay() {
        let e = engine();
        for id in BOTH {
            let q = json!({"daily_life":{"enabled":true},
                "excretion":{"renal_v2":{"indexed_gfr":{"ml_min_per_1_73m2":30,"bsa_m2":1.73}}}});
            let end = 90. * 86400. + 31.125;
            let direct = run(&e, id, &q, end, &Value::Null);
            let healthy = run(&e, id, &json!({}), end, &Value::Null);
            assert!(rbc(&direct) < rbc(&healthy));
            assert!(heme(&direct, "hb_g_dl") < heme(&healthy, "hb_g_dl"));
            let oxygen = "/closed_loop_physiology/arterial_o2_content_ml_dl";
            assert!(val(&direct, oxygen) < val(&healthy, oxygen));
            let fe = &direct["iron_heme"]["iron_v2"];
            let days = val(fe, "/rbc_mg") / val(fe, "/recycling_mg_day");
            close(days, 120. - 60. * (65. - 30.) / 55.);
            assert!(val(fe, "/residual_mg").abs() < 1e-9);
            for field in ["max_volume_balance_residual", "max_ion_balance_residual",
                "max_mass_balance_residual"] {
                assert!(direct["conservation_bus"]["audit"][field].as_f64().unwrap().abs() < 1e-12);
            }

            let cut = 37. * 86400. + 7234.567891;
            let first = run(&e, id, &q, cut, &Value::Null);
            let zero = run(&e, id, &q, 0., &first);
            let split = run(&e, id, &q, end - cut, &zero);
            for (a, b) in [(&first, &zero), (&direct, &split)] {
                for path in ["/life_checkpoint/hematopoiesis", "/life_checkpoint/iron_v2",
                    "/iron_heme/hematopoiesis", "/conservation_bus/snapshot/stocks"] {
                    assert_eq!(a.pointer(path), b.pointer(path), "{id} {path}");
                }
            }
            // Even profound acute hypoperfusion is not loss of renal tissue.
            let shock = run(&e, id, &json!({"trauma":{"haemorrhage":{
                "whole_blood_loss_ml":if id=="female_ref" {1950.} else {2491.},
                "bleed_duration_min":10.}}}), 3600., &Value::Null);
            assert!(heme(&shock, "coupled_gfr_ml_min") < 30.);
            let x = &shock["iron_heme"]["iron_v2"];
            close(val(x, "/rbc_mg") / val(x, "/recycling_mg_day"), 120.);
        }
    }

    #[test]
    fn fractional_and_zero() {
        let e = engine();
        for id in BOTH {
            for q in [loss(), altitude(), liver(), steroid()] {
                let end = 7. * 86400. + 31.125;
                let direct = run(&e, id, &q, end, &Value::Null);
                let first = run(&e, id, &q, 7234.567891, &Value::Null);
                let zero = run(&e, id, &q, 0., &first);
                let split = run(&e, id, &q, end - 7234.567891, &zero);
                for (a, b) in [(&first, &zero), (&direct, &split)] {
                    for path in [
                        "/life_checkpoint/hematopoiesis",
                        "/life_checkpoint/iron_v2",
                        "/iron_heme/hematopoiesis",
                        "/conservation_bus/snapshot/stocks/rbc_volume_l",
                    ] {
                        assert_eq!(a.pointer(path), b.pointer(path), "{id} {q} {path}");
                    }
                }
                println!("replay {id} {q} OK");
            }
        }
    }
}

#[cfg(test)]
#[test]
fn phase4b_passive_packet_signatures() {
    let engine = crate::research::ResearchEngine::from_json(
        include_str!("../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
    )
    .unwrap();
    for subject in ["female_ref", "male_ref"] {
        for days in [0., 0.500001, 14., 30., 90.] {
            for save in [false, true] {
                let req = serde_json::json!({"subject":subject,"horizon_days":days,"emit_checkpoint":save});
                let raw = crate::living_body::step_string(&engine, &req.to_string()).unwrap();
                println!(
                    "passive_sha {subject} {days} {save} {} {}",
                    raw.len(),
                    crate::sha256::sha256_hex(raw.as_bytes())
                );
            }
        }
    }
}
