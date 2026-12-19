//! Pre-pump antagonist boundary. Use catalog free plasma (unrounded µM),
//! never tissue occupancy at the currently selected target organ.
use super::*;

#[derive(Clone, Copy, Default)]
pub(super) struct BetaDrive {
    pub airway: u5::BetaAntagonism,
    pub cardiac: f64,
    pub all: f64,
}

pub(super) fn autonomic_owns_met(req: &LivingBodyRequest) -> bool {
    req.autonomic.couple_host_context || req.autonomic.exercise_drive > 0.
        || req.systemic_homeostasis_t2.heat_loss.pump_challenge()
}

/// Absolute host clock for both the blocker and every perpetrator.
pub(super) fn scales(req: &LivingBodyRequest, day: f64) -> Vec<(&str, f64)> {
    req.drugs.iter().filter_map(|d| {
        let eff = effective_drug_scale_at(d, day);
        (eff > 0.).then(|| (d.id.as_str(), ddi_drive(d, day, eff)))
    }).collect()
}

/// Sample the full prescribed pulse, including only interactions present
/// at this administration. Maintenance occupancy has its own onset ramp.
pub(super) fn metoprolol_pulse(
    req: &LivingBodyRequest,
    host: &pk_barrier::ClosedLoopClinicalState,
    fp: pk_barrier::GutFirstPassInput,
    us: u64,
) -> Result<(f64, f64), String> {
    let id = "metoprolol";
    let day = us as f64 / 86_400_000_000.;
    let d = req.drugs.iter().find(|d| d.id == id).ok_or("missing metoprolol")?;
    let bp = pk_barrier::lookup_drug_biophysics(id).ok_or("missing metoprolol PK")?;
    let (ddi, _) = pk_barrier::compute_ddi_for_victim_at(
        id, bp.cyp_pathway, bp.pgp_efflux, bp.is_oral_route(),
        &scales(req, day), (&req.drugs, day),
    );
    let pk = pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
        id, d.dose_scale, "heart", host, &req.pharmacogenomics, 0., 1., fp, ddi,
    )?.ok_or("missing metoprolol pulse")?;
    Ok((pk.cu_plasma_um, pk.cl_patient_ml_min))
}

pub(super) fn at(
    req: &LivingBodyRequest,
    host: &pk_barrier::ClosedLoopClinicalState,
    fp: pk_barrier::GutFirstPassInput,
    us: u64,
) -> Result<BetaDrive, String> {
    const DAY: f64 = 86_400_000_000.;
    let day = us as f64 / DAY;
    let active = |d: &LivingDrugInput| {
        d.dose_scale > 0. && us > (d.start_day * DAY).round() as u64
    };
    if !req.drugs.iter().any(|d| active(d) && pk_barrier::BETA_IDS.contains(&d.id.as_str())) {
        return Ok(BetaDrive::default());
    }
    let current = scales(req, day);
    let mut out = BetaDrive::default();
    let mut loads = [0.; 2];
    let mut functional = 0.;
    let mut met = 0.;
    for id in pk_barrier::BETA_IDS {
        let Some(d) = req.drugs.iter().find(|d| d.id == id && active(d)) else { continue };
        let bp = pk_barrier::lookup_drug_biophysics(id).ok_or("missing beta drug")?;
        let (ddi, _) = pk_barrier::compute_ddi_for_victim_at(
            id, bp.cyp_pathway, bp.pgp_efflux, bp.is_oral_route(), &current, (&req.drugs, day),
        );
        let row = pk_barrier::evaluate_catalog_drug_pk_pd_with_ddi(
            id, d.dose_scale, "heart", host, &req.pharmacogenomics, 0., 1., fp, ddi,
        )?.ok_or("missing beta PK")?;
        let cu = row.cu_plasma_um * (effective_drug_scale_at(d, day) / d.dose_scale);
        let load = pk_barrier::beta_antagonist_load(id, cu).ok_or("missing beta affinity")?;
        loads[0] += load[0];
        loads[1] += load[1];
        if id == "metoprolol" {
            met = cu / bp.ic50_um;
        } else {
            functional += cu / bp.ic50_um;
        }
    }
    out.airway = u5::BetaAntagonism::from_loads(loads);
    out.all = (functional + met) / (1. + functional + met);
    out.cardiac = if autonomic_owns_met(req) {
        out.all
    } else {
        functional / (1. + functional)
    };
    Ok(out)
}

#[cfg(test)]
mod pulse_tests {
    use super::*;

    fn run(eng: &ResearchEngine, sex: &str, q: &Value, ends: &[f64]) -> Value {
        let mut t = 0.;
        let mut r = Value::Null;
        for &end in ends {
            let mut req = q.clone();
            req["subject"] = json!(sex);
            req["emit_checkpoint"] = json!(true);
            req["elapsed_seconds"] = json!((end - t) * 3600.);
            if t > 0. {
                req["checkpoint"] = r["life_checkpoint"].take();
            }
            r = serde_json::from_str(&step_string(eng, &req.to_string()).unwrap()).unwrap();
            t = end;
        }
        r
    }
    fn site(r: &Value) -> &Value {
        &r["drug_pk_pd"].as_array().unwrap().iter()
            .find(|d| d["drug_id"] == "metoprolol").unwrap()["effect_site"]
    }

    #[test]
    fn metoprolol_clock_is_independent_of_save_points() {
        let eng = ResearchEngine::from_json(
            include_str!("../../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        let m = json!({"id":"metoprolol"});
        let control = json!({"drugs":[m]});
        let thyroid = json!({"endocrine_axes":{"hyperthyroid_severity":0.85},"drugs":[m]});
        let combined = json!({
            "endocrine_axes":thyroid["endocrine_axes"],
            "acute_clinical":{"asthma_exacerbation_severity":0.85,"bacterial_sepsis_inoculum":0.85},
            "cardiovascular":{"contractility_scale":0.60,"mitral_eroa_cm2":0.50},
            "drugs":[{"id":"albuterol"},{"id":"metoprolol","start_day":0.125}]
        });
        let ddi = json!({"drugs":[m,{"id":"paroxetine","start_day":0.125}]});
        for sex in ["female_ref", "male_ref"] {
            for (name, q, ends) in [
                ("rest", &control, &[5.,6.][..]),
                ("zero step", &control, &[0.,6.]),
                ("steady DDI", &json!({"drugs":[m,{"id":"paroxetine"}]}), &[12.,24.,25.]),
                ("thyroid fractional", &thyroid, &[0.25,5.999999,6.]),
                ("meal DDI", &json!({"drugs":ddi["drugs"],"gi_transit":{"meal_kcal":600,"meal_water_ml":400}}), &[2.,12.,24.,25.]),
                ("thyroid", &thyroid, &[5.,6.]),
                ("combined", &combined, &[24.,25.]),
                ("combined irregular", &combined, &[2.,10.,24.,25.]),
                ("ddi boundary", &ddi, &[24.,24.000001]),
                ("ddi fractional", &ddi, &[3.,12.375,24.999,25.]),
                ("ddi multiple", &ddi, &[23.125,24.,47.625,49.]),
            ] {
                let a = run(&eng, sex, q, &[*ends.last().unwrap()]);
                let b = run(&eng, sex, q, ends);
                let clock = |v: &Value| v["life_checkpoint"]["cardiac_sites"].clone();
                eprintln!("{sex} {name}: HR {} / {}, Ce {} / {}, age {}",
                    a["cardiovascular"]["hr_bpm"],b["cardiovascular"]["hr_bpm"],
                    site(&a)["ce_um"],site(&b)["ce_um"],clock(&b)["trains"]["metoprolol"]["age"]);
                assert_eq!(clock(&a), clock(&b),"{name} {sex}");
                assert_eq!(site(&a), site(&b),"{name} {sex}");
                assert_eq!(a["cardiovascular"]["hr_bpm"], b["cardiovascular"]["hr_bpm"],"{name} {sex}");
            }
            for t in [1.,3.,4.,23.999999,24.] {
                assert_eq!(site(&run(&eng,sex,&control,&[t])),site(&run(&eng,sex,&ddi,&[t])));
            }
            let pre = run(&eng,sex,&ddi,&[24.]);
            let post = run(&eng,sex,&ddi,&[24.000001]);
            assert!((site(&post)["ce_um"].as_f64().unwrap() - site(&pre)["ce_um"].as_f64().unwrap()).abs() < 1e-8);
            let ce = |q| site(&run(&eng,sex,q,&[25.]))["ce_um"].as_f64().unwrap();
            assert!(ce(&ddi)>ce(&control));
        }
    }
}
