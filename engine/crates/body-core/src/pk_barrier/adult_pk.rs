//! A paired, single-administration adult sensitivity panel. No DNA input.
//! Each listed probe is a separate monotherapy on the same virtual draws.
//! Sex and age define strata, not treatment or clinical recommendations.
use super::{
    hepatic_input, lookup_drug_biophysics, ClosedLoopClinicalState, DrugBiophysics,
    PharmacogenomicsInput,
};
use crate::cohort::{norm_icdf, quantile, splitmix64};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::BTreeMap;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Panel {
    pub subject: String,
    pub seed: u64,
    pub n_patients: usize,
    pub age_min_years: f64,
    pub age_max_years: f64,
    pub horizon_hours: f64,
    pub drugs: Vec<Probe>,
    #[serde(default)]
    pub include_draws: bool,
    /// Established exposures, distinct from the parallel victim probes.
    #[serde(default)]
    perpetrators: Vec<Driver>,
    #[serde(default)]
    cyp3a5_functional_copies: Option<u8>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Probe {
    id: String,
    dose_scale: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Driver {
    id: String,
    dose_scale: f64,
    #[serde(default)]
    interval_h: Option<f64>,
    #[serde(default)]
    stagger_h: f64,
}

impl Panel {
    pub(crate) fn validate(&self) -> Result<(), String> {
        if !matches!(self.subject.as_str(), "female_ref" | "male_ref")
            || !(18.0..=85.0).contains(&self.age_min_years)
            || !(self.age_min_years..=85.0).contains(&self.age_max_years)
            || !(10..=4096).contains(&self.n_patients)
            || self.include_draws && self.n_patients > 500
            || !(0.01..=168.0).contains(&self.horizon_hours)
            || !(1..=10).contains(&self.drugs.len())
        {
            return Err("adult_pk requires one subject, ages 18..85, n=10..4096 (500 with draws), 0.01..168 hours and 1..10 probes".into());
        }
        if self.cyp3a5_functional_copies.is_some_and(|n| n > 2) {
            return Err("CYP3A5 copies must be 0..2".into());
        }
        for (i, d) in self.perpetrators.iter().enumerate() {
            let scheduled = d.interval_h.is_some() || d.stagger_h != 0.;
            let tau = d.interval_h.unwrap_or_else(|| {
                lookup_drug_biophysics(&d.id).map_or(24., |b| 24. * b.dosing_interval_days)
            });
            if !(1.0..=72.).contains(&tau)
                || !(0.0..tau).contains(&d.stagger_h)
                || scheduled
                    && (!matches!(
                        d.id.as_str(),
                        "ketoconazole"
                            | "itraconazole"
                            | "diltiazem"
                            | "rifampicin"
                            | "clarithromycin"
                            | "fluconazole"
                    ) || self.drugs.iter().any(|p| {
                        lookup_drug_biophysics(&p.id).is_none_or(|b| b.cyp_pathway != "CYP3A4")
                    }))
            {
                return Err("CYP3A schedules require supported drivers, CYP3A probes, interval_h in 1..72 and stagger_h in [0,interval_h)".into());
            }
            if !matches!(
                d.id.as_str(),
                "rifampicin"
                    | "clarithromycin"
                    | "ketoconazole"
                    | "itraconazole"
                    | "diltiazem"
                    | "fluconazole"
                    | "verapamil"
                    | "quinidine"
                    | "fluoxetine"
                    | "paroxetine"
                    | "amiodarone"
                    | "fluvoxamine"
            ) || !(0.0..=2.5).contains(&d.dose_scale)
                || self.perpetrators[..i].iter().any(|p| p.id == d.id)
            {
                return Err("invalid or duplicate adult DDI driver".into());
            }
        }
        for (idx, p) in self.drugs.iter().enumerate() {
            if !matches!(
                p.id.as_str(),
                "metoprolol"
                    | "digoxin"
                    | "midazolam"
                    | "midazolam_iv"
                    | "simvastatin"
                    | "tacrolimus"
                    | "warfarin"
                    | "omeprazole"
                    | "diazepam"
                    | "atorvastatin"
                    | "metformin"
                    | "diclofenac"
                    | "caffeine"
                    | "bisoprolol"
                    | "sotalol"
            ) || !(0.0..=4.0).contains(&p.dose_scale)
                || self.drugs[..idx].iter().any(|d| d.id == p.id)
            {
                return Err("unknown or duplicate adult probe or invalid dose_scale (0..4)".into());
            }
        }
        Ok(())
    }
}

// Independent keyed streams prevent changes in dose, panel order or panel
// size from changing an existing draw. The same seed pairs the two sexes.
fn draw(seed: u64, i: usize, dim: u64) -> f64 {
    let bits = splitmix64(seed ^ splitmix64(((i as u64) << 8) | dim));
    ((bits >> 11) as f64 + 0.5) * (1.0 / 9007199254740992.0)
}
fn lognormal(z: f64, log_sd: f64) -> f64 {
    (z * log_sd - 0.5 * log_sd * log_sd).exp()
}

#[derive(Serialize)]
struct Person {
    age_years: f64,
    height_cm: f64,
    weight_kg: f64,
    bmi: f64,
    bsa_m2: f64,
    gfr_indexed_ml_min_1_73m2: f64,
    gfr_ml_min: f64,
    hepatic_flow_ml_min: f64,
    albumin_g_l: f64,
    aag_g_l: f64,
    cyp2c19: f64,
    cyp2c9: f64,
    cyp2d6: f64,
    cyp3a4: f64,
    cyp3a5: f64,
    gut_cyp3a: f64,
    slco1b1: f64,
    phenotypes: [&'static str; 6],
}
const GENES: [&str; 6] = ["CYP2C19", "CYP2C9", "CYP2D6", "CYP3A4", "CYP3A5", "SLCO1B1"];
fn category(u: f64, thresholds: &[f64], values: &[&'static str]) -> &'static str {
    values[thresholds.partition_point(|&v| v <= u)]
}
impl Person {
    fn sample(q: &Panel, i: usize) -> Self {
        let male = q.subject == "male_ref";
        let u = |d| draw(q.seed, i, d);
        let z = |d| norm_icdf(u(d));
        let age = q.age_min_years + (q.age_max_years - q.age_min_years) * u(0);
        let excess = (age - 35.).max(0.);
        // Illustrative adult body-size marginals; BMI, BSA and weight are
        // linked, never sampled independently. Mosteller BSA (PMID 3657876).
        let height = (if male { 175.5 } else { 162.0 }) + 6.8 * z(1) - 0.07 * (age - 50.).max(0.);
        let bmi = ((if male { 27.8 } else { 28.1 }) * lognormal(z(2), 0.19) + 0.035 * (age - 45.))
            .clamp(17., 45.);
        let weight = bmi * (height * 0.01).powi(2);
        let bsa = (height * weight / 3600.).sqrt();
        // PMID 30466393: measured GFR in 2,974 UK donor candidates.
        let indexed = (100. - excess * if male { 0.66 } else { 0.77 }) * lognormal(z(3), 0.13);
        let gfr = indexed * bsa / 1.73;
        let flow = 1450. * (bsa / 1.85) * (1. - 0.005 * excess) * lognormal(z(4), 0.14);
        // Shared residual acute-phase axis, opposite binding protein signs.
        let phase = z(5);
        let albumin = (44. - 0.06 * excess + 2. * z(6) - phase).clamp(30., 55.);
        let aag = 0.8 * lognormal(0.6 * phase + 0.8 * z(7), 0.24);
        // Aggregate sensitivity strata only. PMID 37234706 supplies the
        // 2D6, 3A5, reduced 1B1 and aggregate 2C9 contrasts. Within-group
        // splits and 2C19 weights are illustrative; no population inference.
        let a = category(
            u(8),
            &[0.025, 0.295, 0.717, 0.960],
            &["PM", "IM", "NM", "RM", "UM"],
        );
        let b = category(u(9), &[0.032, 0.332], &["PM", "IM", "NM"]);
        let c = category(u(10), &[0.050, 0.363, 0.954], &["PM", "IM", "EM", "UM"]);
        let d = category(u(11), &[1. - 0.963 * 0.963], &["reduced", "normal"]);
        let e = category(
            u(12),
            &[0.681, 0.955],
            &["nonexpresser", "intermediate", "normal"],
        );
        let e = q.cyp3a5_functional_copies.map_or(e, |n| {
            ["nonexpresser", "intermediate", "normal"][n as usize]
        });
        let f = category(u(13), &[0.020, 0.187], &["poor", "decreased", "normal"]);
        let pg = PharmacogenomicsInput {
            cyp2c19_phenotype: a.into(),
            cyp2c9_phenotype: b.into(),
            cyp2d6: c.into(),
            ..Default::default()
        };
        // One latent hepatic factor. Log abundance has a shared component
        // for 3A4/5 and 2C9 (direction from PMID 24879845, no fitted copula).
        let common = z(14);
        let linked =
            |dim, loading: f64| loading * common + (1. - loading * loading).sqrt() * z(dim);
        Self {
            age_years: age,
            height_cm: height,
            weight_kg: weight,
            bmi,
            bsa_m2: bsa,
            gfr_indexed_ml_min_1_73m2: indexed,
            gfr_ml_min: gfr,
            hepatic_flow_ml_min: flow,
            albumin_g_l: albumin,
            aag_g_l: aag,
            cyp2c19: super::functional_2c19(pg.cyp2c19_scale().unwrap()) * lognormal(linked(15, 0.35), 0.38),
            cyp2c9: pg.cyp2c9_scale().unwrap() * lognormal(linked(16, 0.65), 0.32),
            cyp2d6: pg.cyp2d6_scale().unwrap() * lognormal(linked(17, 0.2), 0.38),
            gut_cyp3a: lognormal(linked(20, 0.35), 0.45),
            cyp3a4: (if d == "reduced" { 0.6 } else { 1. }) * lognormal(linked(18, 0.85), 0.40),
            cyp3a5: (match e {
                "normal" => 1.,
                "intermediate" => 0.5,
                _ => 0.,
            }) * lognormal(linked(19, 0.82), 0.38),
            slco1b1: (match f {
                "poor" => 0.2,
                "decreased" => 0.55,
                _ => 1.,
            }) * lognormal(linked(20, 0.3), 0.25),
            phenotypes: [a, b, c, d, e, f],
        }
    }
}

const ENDPOINTS: [&str; 12] = [
    "clearance_ml_min",
    "hepatic_ml_min",
    "renal_ml_min",
    "fu",
    "volume_l",
    "bioavailability",
    "auc_inf_mg_h_l",
    "auc_window_mg_h_l",
    "cmax_mg_l",
    "tmax_h",
    "unbound_cmax_um",
    "peak_occupancy_pct",
];

// Exact one-compartment Bateman response. The auc_window term is the
// eliminated fraction at the end of the window times dose/CL.
fn disposition(k: f64, oral: bool, t: f64, ka: f64) -> (f64, f64, f64) {
    if !oral {
        return (0., 1., -(-k * t).exp_m1());
    }

    let diff = ka - k;
    if diff.abs() < 1e-7 {
        let peak = 1. / k;
        return (peak, (-1f64).exp(), 1. - (1. + k * t) * (-k * t).exp());
    }
    let peak = (ka / k).ln() / diff;
    let eliminated = (-ka * (-k * t).exp_m1() + k * (-ka * t).exp_m1()) / diff;
    (peak, (-k * peak).exp(), eliminated.clamp(0., 1.))
}

// Reduced Rodgers–Rowland composition model. Kp from pH-dependent
// aqueous, neutral lipid, phospholipid and binding pools. Normalise the
// two composite tissue pools to existing 70 kg reference V estimates.
// Not an assertion of measured tissue Kp or independent absolute Vss.
fn distribution(b: DrugBiophysics, fu: f64, lean: f64, fat: f64, reference: f64) -> f64 {
    let (pka, charge) = match b.id {
        "metformin" => (12.4, 1.),
        "metoprolol" | "bisoprolol" => (9.6, 1.),
        "sotalol" => (9.2, 1.),
        "warfarin" => (5.05, -1.),
        "diclofenac" => (3.99, -1.),
        "atorvastatin" => (4.46, -1.),
        "midazolam" | "midazolam_iv" => (6.15, 1.),
        "diazepam" => (3.4, 1.),
        "omeprazole" => (4., 1.),
        _ => (0., 0.),
    };
    let ion = |ph| {
        if charge == 0. {
            0.
        } else {
            10f64.powf(charge * (pka - ph))
        }
    };
    let denom = 1. + ion(7.4);
    let kp = |free: f64, adipose: bool| {
        let (ew, iw, nl, np, protein, ap) = if adipose {
            (0.135, 0.017, 0.853, 0.0016, 0.049, 0.4)
        } else {
            (0.118, 0.63, 0.0238, 0.0072, 0.064, 1.)
        };
        let lipid = 10f64.powf(if adipose {
            1.115 * b.log_p - 1.35
        } else {
            b.log_p
        });
        let water = ew + iw * (1. + ion(7.0)) / denom;
        let lip = (nl * lipid + np * (0.3 * lipid + 0.7)) / denom;
        // Composite acidic phospholipid affinity is unmeasured.
        let binding = if charge > 0. && pka > 7. {
            ap * ion(7.0) / denom
        } else {
            protein
                * (1. / free - 1. - (0.003 * lipid + 0.002 * (0.3 * lipid + 0.7)) / denom).max(0.)
        };
        free * (water + lip + binding)
    };
    let blood = 0.075 * super::enteric::rb(b.id);
    let reference_tissues =
        (56. * (1. - 0.075) * kp(b.fu_p, false) + 14. * kp(b.fu_p, true)).max(1e-9);
    let scale = (reference - 56. * blood) / reference_tissues;
    lean * blood + scale * (lean * (1. - 0.075) * kp(fu, false) + fat * kp(fu, true))
}

fn kinetics(
    p: &Person,
    b: DrugBiophysics,
    male: bool,
    scale: f64,
    hours: f64,
    ddi: super::DdiModulation,
) -> [f64; 12] {
    let basic = matches!(b.id, "metoprolol" | "bisoprolol");
    let aag_share = if basic { 0.7 } else { 0.0 };
    let binding = (1. - aag_share) * p.albumin_g_l / 43. + aag_share * p.aag_g_l / 0.8;
    let fu = 1. / (1. + (1. / b.fu_p - 1.) * binding);
    let mut host = ClosedLoopClinicalState::evaluate(male, 1., 0., 60., 0., p.gfr_ml_min, 1., 1.);
    host.hepatic_blood_flow_ml_min = p.hepatic_flow_ml_min;
    let pg = PharmacogenomicsInput {
        slco1b1_activity: p.slco1b1,
        ..Default::default()
    };
    let liver = hepatic_input(
        b.id,
        false,
        &host,
        &pg,
        b.fu_p,
        b.cl_total_healthy_ml_min,
        // Metformin is excreted unchanged (PMID 21241070); its active
        // secretion is included in the intact-nephron clearance anchor.
        if b.id == "metformin" { 1.0 } else { b.f_renal },
    );
    let enzyme = match b.cyp_pathway {
        _ if b.id == "digoxin" => ddi.biliary_scale(),
        "CYP2C19" => super::pathway_2c19(b.id, p.cyp2c19 * ddi.cyp2c19_mult),
        "CYP2C9" => 1. + super::enteric::fm(b.id) * (p.cyp2c9 * ddi.cyp2c9_mult - 1.),
        "CYP2D6" => super::pathway_2d6(p.cyp2d6 * ddi.cyp2d6_mult),
        "CYP1A2" => 0.021 + 0.979 * ddi.cyp1a2_mult,
        "CYP3A4" => {
            let mix = if b.id == "tacrolimus" {
                p.cyp3a4 + p.cyp3a5
            } else {
                0.85 * p.cyp3a4 + 0.15 * p.cyp3a5 / 0.182
            };
            1. + super::enteric::fm(b.id) * (mix * ddi.cyp3a4_mult - 1.)
                + if b.id == "diazepam" {
                    0.5 * (p.cyp2c19 * ddi.cyp2c19_mult - 1.)
                } else {
                    0.
                }
        }
        _ => 1.,
    };
    let size = p.bsa_m2 / 1.85;
    let uptake = if b.id == "atorvastatin" {
        (13. + 63. * p.slco1b1 * ddi.oatp_mult) / (13. + 63. * p.slco1b1)
    } else {
        1.
    };
    let intrinsic =
        liver.capacity * uptake * size * (1. - 0.003 * (p.age_years - 35.).max(0.)) * enzyme;
    let fh = liver.flow / (liver.flow + fu * intrinsic);
    let hepatic = fu * intrinsic * fh;
    let renal = liver.renal * p.gfr_ml_min / 105. * fu / b.fu_p * ddi.renal_scale();
    let cl = hepatic + renal;
    let oral = b.is_oral_route();
    let availability = if oral {
        let gut = super::enteric::fg(
            b.id,
            b.cyp_pathway == "CYP3A4",
            p.gut_cyp3a * ddi.gut_cyp3a4_mult,
            p.hepatic_flow_ml_min / 1450.,
        );
        let pgp = if b.pgp_efflux {
            1. / (0.72 + 0.28 * ddi.gut_pgp_mult)
        } else {
            1.
        };
        fh * gut * super::enteric::fa(b.id, b.pgp_efflux) * pgp
    } else {
        1.
    };
    let litres_per_kg = super::disposition::panel_l_kg(b.id).expect("validated panel probe");
    // Janmahasatian lean weight, kg.
    let lean = 9270. * p.weight_kg
        / if male {
            6680. + 216. * p.bmi
        } else {
            8780. + 244. * p.bmi
        };
    let volume = distribution(b, fu, lean, p.weight_kg - lean, 70. * litres_per_kg);
    let dose = b.typical_dose_mg * scale;
    let (tmax, peak, fraction) =
        disposition(0.06 * cl / volume, oral, hours, super::enteric::ka(b.id));
    let auc = dose * availability / (cl * 0.06);
    let cmax = dose * availability / volume * peak;
    let cu = cmax * 1000. * fu / b.mw_da;
    [
        cl,
        hepatic,
        renal,
        fu,
        volume,
        availability,
        auc,
        auc * fraction,
        cmax,
        tmax,
        cu,
        100. * cu / (cu + b.ic50_um),
    ]
}

fn summary(values: &mut [f64]) -> Value {
    values.sort_unstable_by(f64::total_cmp);
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let sd = (values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.)).sqrt();
    let gm = (values[0] > 0.).then(|| (values.iter().map(|x| x.ln()).sum::<f64>() / n).exp());
    json!({"n":values.len(),"p05":quantile(values,0.05),"p25":quantile(values,0.25),
        "p50":quantile(values,0.50),"p75":quantile(values,0.75),"p95":quantile(values,0.95),
        "mean":mean,"geometric_mean":gm,"cv_pct":(mean>0.).then(||100.*sd/mean)})
}

pub(crate) fn run(q: &Panel) -> Result<Value, String> {
    q.validate()?;
    let male = q.subject == "male_ref";
    let persons: Vec<_> = (0..q.n_patients).map(|i| Person::sample(q, i)).collect();
    let mut cov = BTreeMap::new();
    macro_rules! field { ($($key:ident),*)=>{$(
        cov.insert(stringify!($key),summary(&mut persons.iter().map(|p|p.$key).collect::<Vec<_>>()));
    )*} }
    field!(
        age_years,
        height_cm,
        weight_kg,
        bmi,
        bsa_m2,
        gfr_indexed_ml_min_1_73m2,
        gfr_ml_min,
        hepatic_flow_ml_min,
        albumin_g_l,
        aag_g_l,
        cyp2c19,
        cyp2c9,
        cyp2d6,
        cyp3a4,
        cyp3a5,
        slco1b1
    );
    let mut phenotypes = BTreeMap::new();
    for (i, name) in GENES.iter().enumerate() {
        let mut counts = BTreeMap::new();
        for p in &persons {
            *counts.entry(p.phenotypes[i]).or_insert(0usize) += 1;
        }
        phenotypes.insert(name, counts);
    }
    let mut drugs = BTreeMap::new();
    for probe in &q.drugs {
        let b = lookup_drug_biophysics(&probe.id).ok_or("missing drug")?;
        let drivers = q
            .perpetrators
            .iter()
            .map(|d| (d.id.as_str(), d.dose_scale))
            .collect::<Vec<_>>();
        let schedules = q
            .perpetrators
            .iter()
            .map(|d| {
                (
                    d.id.as_str(),
                    super::enteric::Schedule {
                        interval_h: d.interval_h,
                        stagger_h: d.stagger_h,
                    },
                )
            })
            .collect::<Vec<_>>();
        let values: Vec<_> = persons
            .iter()
            .map(|p| {
                let host = super::enteric::Host {
                    flow: p.hepatic_flow_ml_min / 1450.,
                    size: p.weight_kg / 70.,
                    albumin: p.albumin_g_l / 43.,
                    aag: p.aag_g_l / 0.8,
                    gfr: p.gfr_ml_min / 100.,
                    cyp: p.cyp3a4,
                    gut: p.gut_cyp3a,
                };
                let ddi = super::compute_ddi_in_host(
                    b.id,
                    b.cyp_pathway,
                    b.pgp_efflux,
                    b.is_oral_route(),
                    &drivers,
                    (&[], 0.),
                    host,
                    &schedules,
                )
                .0;
                kinetics(p, b, male, probe.dose_scale, q.horizon_hours, ddi)
            })
            .collect();
        let count = if b.ic50_um >= 1e10 {
            ENDPOINTS.len() - 1
        } else {
            ENDPOINTS.len()
        };
        let mut metrics = BTreeMap::new();
        for (j, k) in ENDPOINTS[..count].iter().enumerate() {
            metrics.insert(
                *k,
                summary(&mut values.iter().map(|v| v[j]).collect::<Vec<_>>()),
            );
        }
        let mut v =
            json!({"dose_mg":b.typical_dose_mg*probe.dose_scale,"route":b.route,"metrics":metrics});
        if q.include_draws {
            v["columns"] = json!(&ENDPOINTS[..count]);
            v["rows"] = Value::Array(values.iter().map(|x| json!(&x[..count])).collect());
        }
        drugs.insert(&probe.id, v);
    }
    let mut out = json!({"schema":"kc-body-adult-pk/v1","subject":q.subject,"seed":q.seed.to_string(),
    "n_patients":q.n_patients,"horizon_hours":q.horizon_hours,"covariates":cov,
    "phenotype_counts":phenotypes,"phenotype_order":GENES,"drugs":drugs,
    "rng":"splitmix64-keyed-icdf/v1","scope":"Adult parallel single doses with optional established perpetrators. Window AUC ends at horizon. Cmax and Tmax are full-course. Occupancy is an illustrative unbound peak proxy, not clinical efficacy.",
    "provenance":{
      "measured":["30466393","24879845","37234706","466764","26071488","2643548",
          "3443140","8786959","12909816","2315973","2878941","2702793","8346722","21241070"],
      "structural":["3657876","17431751"],"calibrated":"Reference clearance anchors and PGx activity scales inherited from pk_barrier.",
      "illustrative":"CYP3A4 reduced-function stratum based on PMID 36068297. Reference-normalised reduced Rodgers–Rowland lean/adipose partitioning, one-compartment disposition, transfer of aggregate frequencies, within-group splits, anthropometric and binding marginals, latent correlations, abundance gains and pharmacodynamics. No ancestry assignment or individual prediction."
    }});
    if q.include_draws {
        out["draws"] = json!(persons);
    }
    Ok(out)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn near_equal_rates_and_iv() {
        for k in [1.2 - 1e-10, 1.2, 1.2 + 1e-10] {
            let (_, peak, f) = disposition(k, true, 1., 1.2);
            assert!((peak - (-1f64).exp()).abs() < 1e-9);
            assert!((f - (1. - 2.2 * (-1.2f64).exp())).abs() < 1e-9);
        }
        assert_eq!(disposition(1., false, 0., 1.2), (0., 1., 0.));
    }
    #[test]
    fn quantiles_omit_undefined_logs() {
        let x = summary(&mut [0., 1., 2., 3., 4.]);
        assert_eq!(x["p25"], 1.0);
        assert_eq!(x["p75"], 3.0);
        assert!(x["geometric_mean"].is_null());
        assert!(summary(&mut [0., 0.])["cv_pct"].is_null());
    }
}
