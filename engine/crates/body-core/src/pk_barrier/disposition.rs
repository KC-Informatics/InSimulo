//! Adult distribution volumes (L), depot uptake (/h), and continuous
//! readouts of the same exponential response used by tissue transport.
//! Reference volumes are effective PK parameters, not organ water volumes.
use super::{dynamic, enteric, lookup_drug_biophysics, PkInput};

// Panel priors are shared with adult_pk. Its virtual population reweights
// the same reference by individual lean/fat partitions and free fraction.
pub(super) fn panel_l_kg(id: &str) -> Option<f64> {
    Some(match id {
        "midazolam" | "midazolam_iv" => 1.1,
        "tacrolimus" => 110. / 70., // blood reference
        "simvastatin" => 2.,
        "digoxin" => 7.,
        "metoprolol" => 2.5,     // PMID 3443140
        "warfarin" => 12. / 70., // PMID 8786959
        "metformin" => metformin_l(56.) / 70.,
        "omeprazole" => 0.23,       // PMID 2315973
        "bisoprolol" => 226. / 70., // PMID 2878941
        "diazepam" => 1.2,          // PMID 2702793
        "sotalol" => 1.8,           // PMID 8346722
        "caffeine" | "caffeine_oral" => 0.63,
        "diclofenac" => 0.22,
        "atorvastatin" => 381. / 70.,
        _ => return None,
    })
}

// Eur J Clin Pharmacol 73 (2017) 981-990, population model, Tables 1/2.
// Vc/F 123 L, Vp/F 335 L, assumed F 0.55. Collapse by matching the
// disposition mean residence time Vss/CL, not by using Vc as Vss or
// importing a terminal slope. Lean scaling around median LBW 63 kg is
// structural (transporter-rich lean tissue), not a fitted covariate.
fn metformin_l(lean: f64) -> f64 {
    (123. + 335.) * 0.55 * lean / 63.
}

// Oie-Tozer, PMC11196289 eqs 1-2. With no pKa, use the neutral estimate
// (logP proxy for logD). No inference of active uptake from binding alone.
fn passive_l_kg(log_p: f64, fu: f64) -> f64 {
    let fut = 10f64
        .powf(0.008 - 0.2294 * log_p + 0.8885 * fu.log10())
        .min(1.);
    0.0436 + 0.151 * fu + 1.4 * 0.0436 * (1. - fu) + 0.38 * fu / fut
}

// Convert an *apparent oral* volume once, with reference F. Neither a
// new inhibitor nor a failing liver can retroactively change the prior.
fn oral_volume(id: &str, apparent: f64) -> f64 {
    let b = lookup_drug_biophysics(id).expect("catalog volume");
    let fh = 1. - b.cl_total_healthy_ml_min * (1. - b.f_renal) / (1450. * enteric::rb(id));
    apparent
        * fh
        * enteric::fa(id, b.pgp_efflux)
        * enteric::fg(id, b.cyp_pathway == "CYP3A4", 1., 1.)
}

pub(super) fn volume(id: &str, male: bool, mw: f64, log_p: f64, fu: f64) -> f64 {
    let (kg, height): (f64, f64) = if male { (73., 1.75) } else { (60., 1.65) };
    let bmi = kg / height.powi(2);
    let lean = 9270. * kg
        / if male {
            6680. + 216. * bmi
        } else {
            8780. + 244. * bmi
        };
    // Protocol-specific IV reference masses retained. Oral and IV
    // caffeine share disposition. Dynamic drugs use their actual V1+V2.
    let probe_kg = if male { 90. } else { 88. };
    if dynamic::supported(id) {
        let (vc, vp, _) = dynamic::geometry(id, 0.);
        return vc + vp;
    }
    match id {
        "caffeine" | "caffeine_oral" => 0.63 * probe_kg,
        "diclofenac" => 0.22 * probe_kg,
        "antipyrine" => 0.77 * probe_kg,
        "atorvastatin" => 381.,
        "metformin" => metformin_l(lean),
        // Adult label/SmPC disposition anchors. Apparent volumes are
        // explicitly separated from IV/systemic priors (see PK_CURVES.md).
        // The population panel reports tacrolimus in whole blood. The
        // plasma curve needs the plasma reference (EMA Modigraf 5.2).
        "tacrolimus" => 1300.,
        "hydralazine" => 1.5 * kg,
        "paroxetine" => oral_volume(id, 17. * kg),
        "fluvastatin" => 0.35 * kg,
        "quinidine" => 2.5 * kg,
        "fluconazole" => 0.75 * kg,
        "fluoxetine" => 30. * kg,
        "amiodarone" => 60. * kg,
        "acetaminophen" => kg,
        "losartan" => 34.,
        "levothyroxine" => 11.6,
        "sildenafil" => 105.,
        "carvedilol" => 115.,
        "aspirin" => 10.,
        "filgrastim" => 0.15 * kg,
        "semaglutide" => 8.,
        "doxorubicin" => 900. * (kg * height * 100. / 3600.).sqrt(),
        "empagliflozin" => oral_volume(id, 73.8),
        "temozolomide" => oral_volume(id, 0.4 * kg),
        "osimertinib" => oral_volume(id, 918.),
        "erlotinib" => oral_volume(id, 232.),
        "sunitinib" => oral_volume(id, 2230.),
        "vemurafenib" => oral_volume(id, 106.),
        "olaparib" => oral_volume(id, 158.),
        "venetoclax" => oral_volume(id, (256. + 321.) / 2.),
        "palbociclib" => oral_volume(id, 2583.),
        "rapamycin" => oral_volume(id, 12. * kg),
        "fluvoxamine" => oral_volume(id, 25. * kg),
        "enzalutamide" => oral_volume(id, 110.),
        "belzutifan" => 119.,
        "sotorasib" => 211.,
        // Reduced class priors, not clinical parameter estimates.
        "insulin" | "5-FU" | "broad_spectrum_antibiotic" => 0.2 * kg,
        "alteplase" | "erythropoietin_alfa" => 0.1 * kg,
        "albuterol" => 2.2 * kg,
        "levodopa" => kg,
        "nac" => 0.47 * kg,
        "rifampicin" | "rifampicin_iv" => 0.8 * kg,
        "itraconazole" => 10. * kg,
        "verapamil" => 5. * kg,
        "mercaptopurine" => 0.9 * kg,
        "lisinopril" => 1.8 * kg,
        "methotrexate" => 0.7 * kg,
        "pioglitazone" => 0.63 * kg,
        _ if mw >= 15000. => 6. * kg / 70.,
        _ => kg * panel_l_kg(id).unwrap_or_else(|| passive_l_kg(log_p, fu)),
    }
}

// Fraction of administered dose reaching systemic circulation and
// effective first-order depot rate per hour for non-enteral products.
// Rate constants approximate uptake, not an instantaneous IV pulse.
pub(super) fn depot(id: &str) -> (f64, f64) {
    match id {
        "semaglutide" => (0.89, 0.025),
        "adalimumab" => (0.64, 0.02),
        "erythropoietin_alfa" => (0.20, 0.04),
        "filgrastim" => (0.65, 0.4),
        "insulin" => (1., 1.),
        "albuterol" => (0.2, 6.),
        _ => (1., 0.),
    }
}

// For a first-order depot feeding a sum of positive disposition
// exponentials the slope changes sign once. Locate the zero in seconds
// before rounding or sampling; permit a window ending before the peak.
pub(super) fn peak(pk: &PkInput, limit_s: f64) -> (f64, f64) {
    let rising = |t: f64| {
        pk.terms
            .iter()
            .map(|x| -x.rate_s_inv * x.amp_mg_l * (-x.rate_s_inv * t).exp())
            .sum::<f64>()
            > 0.
    };
    if !rising(0.) {
        return (0., pk.plasma_conc_at(0.));
    }
    let mut lo = 0.;
    let mut hi = limit_s.min(3600.);
    while hi < limit_s && rising(hi) {
        hi = (hi * 2.).min(limit_s);
    }
    for _ in 0..60 {
        let t = (lo + hi) * 0.5;
        if rising(t) {
            lo = t;
        } else {
            hi = t;
        }
    }
    (hi / 3600., pk.plasma_conc_at(hi))
}

pub(super) struct Window {
    pub auc: f64,
    pub tmax: f64,
    pub cmax: f64,
    tail_s: f64,
}
impl Window {
    pub fn new(pk: &PkInput, tau: f64) -> Self {
        let cycles = (86400. / tau).floor();
        let tail_s = 86400. - cycles * tau;
        let area = |t: f64| {
            pk.terms
                .iter()
                .map(|x| x.amp_mg_l * (-(-x.rate_s_inv * t).exp_m1()) / x.rate_s_inv)
                .sum::<f64>()
        };
        let auc = (cycles * area(tau) + area(tail_s)) / 3600.;
        let (tmax, cmax) = peak(pk, tau.min(86400.));
        Self {
            auc,
            tmax,
            cmax,
            tail_s,
        }
    }

    // Integrated tissue ODE. Full periods have zero net storage;
    // subtract the actual residual storage change for a partial period.
    pub fn tissue_auc(&self, pk: &PkInput, kin: f64, kout: f64, c0: f64) -> f64 {
        let delta = c0 * (-kout * self.tail_s).exp_m1() + kin * pk.convolve_exp(kout, self.tail_s);
        (kin * self.auc - delta / 3600.) / kout
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pk_barrier::{
        apply_steady_state_superposition, compute_micro_pk_profile, ClosedLoopClinicalState,
        PharmacogenomicsInput,
    };
    use serde_json::Value;

    fn profile(male: bool, id: &str, dose: f64) -> Value {
        let h = ClosedLoopClinicalState::evaluate(male, 1., 0., 60., 0., 105., 1., 1.);
        compute_micro_pk_profile(
            id,
            dose,
            &h,
            &PharmacogenomicsInput::default(),
            male,
            0.,
            1.,
            None,
        )
        .unwrap()
    }
    fn n(p: &Value, k: &str) -> f64 {
        p[k].as_f64().unwrap()
    }
    #[test]
    fn passive_partition_has_the_correct_binding_direction() {
        for lp in [-3., 0., 2., 4.] {
            let v = |fu| passive_l_kg(lp, fu);
            assert!(v(0.001) < v(0.1) && v(0.1) < v(1.));
        }
        assert!(passive_l_kg(3., 0.1) > passive_l_kg(0., 0.1));
    }
    #[test]
    fn terminal_beta_and_peak_come_from_the_same_curve() {
        for male in [false, true] {
            for id in [
                "digoxin",
                "metoprolol",
                "diltiazem",
                "midazolam",
                "midazolam_iv",
                "propofol",
                "remifentanil",
                "diclofenac",
            ] {
                let p = profile(male, id, 1.);
                let one = &p["single_administration"];
                let v = n(&p, "vd_l");
                let (v1, v2, _) = dynamic::geometry(id, v);
                assert!((v - v1 - v2).abs() < 1e-10);
                let cl = 0.06
                    * (n(&p, "renal_cl_plasma_ml_min")
                        + n(&p, "hepatic_cl_plasma_ml_min")
                        + n(&p, "esterase_cl_plasma_ml_min"));
                let pulse = dynamic::pulse(
                    id,
                    v,
                    n(&p, "dose_mg") * n(one, "bioavailability"),
                    cl,
                    p["administration_route"] == "oral",
                );
                let half = std::f64::consts::LN_2 / pulse.terms[1].rate_s_inv / 3600.;
                assert!((n(one, "disposition_half_h") - half).abs() < 1e-10);
                assert!((pulse.auc_inf_mg_s_l() / 3600. - n(one, "auc_inf_mg_h_l")).abs() < 1e-9);
                let peak = n(one, "cmax_mg_l");
                let t = n(one, "tmax_h") * 3600.;
                assert!((pulse.plasma_conc_at(t) - peak).abs() < 1e-10);
                assert!(
                    pulse.plasma_conc_at(t + 1.) <= peak && pulse.plasma_conc_at(t - 1.) <= peak
                );
            }
        }
    }
    #[test]
    fn route_and_dose_closure() {
        for male in [false, true] {
            for id in [
                "metformin",
                "warfarin",
                "amiodarone",
                "semaglutide",
                "adalimumab",
                "erythropoietin_alfa",
                "insulin",
                "filgrastim",
                "albuterol",
                "cholestyramine",
                "high_fermentable_fibre",
            ] {
                let p = profile(male, id, 1.);
                let zero = profile(male, id, 0.);
                assert_eq!(zero["auc_0_24_mg_h_l"], 0.);
                assert_eq!(zero["cmax_mg_l"], 0.);
                if p["administration_route"] == "luminal" {
                    assert_eq!(p["auc_0_24_mg_h_l"], 0.);
                    assert_eq!(p["cmax_mg_l"], 0.);
                    assert!(p["single_administration"].is_null());
                    continue;
                }
                let one = &p["single_administration"];
                let cl =
                    0.06 * (n(&p, "renal_cl_plasma_ml_min") + n(&p, "hepatic_cl_plasma_ml_min"));
                let f = n(one, "bioavailability");
                let a = n(&p, "ka_per_h");
                // Derive ke independently with the unrounded dose volume;
                // the display-only vd_l has only three decimal places.
                let bp = lookup_drug_biophysics(id).unwrap();
                let v = volume(id, male, bp.mw_da, bp.log_p, bp.fu_p);
                assert!((n(one, "vd_over_f_l") * f - v).abs() < 1e-10);
                let k = cl / v;
                let t = n(one, "tmax_h");
                assert!(
                    t > 0. && (t - (a / k).ln() / (a - k)).abs() < 0.001,
                    "{id} {t}"
                );
                assert!((n(one, "auc_inf_mg_h_l") * cl - f * n(&p, "dose_mg")).abs() < 1e-9);
                if p["dosing_interval_days"] == 1. {
                    assert!(
                        (n(one, "auc_inf_mg_h_l") - n(&p, "auc_0_24_mg_h_l")).abs() <= 0.000051
                    );
                }
            }
        }
    }
    #[test]
    fn arbitrary_interval_auc_includes_residual_tissue_storage() {
        let mut p = PkInput::oral_1comp(17., 0.7, 0.6 / 3600., 64., 12. / 3600.);
        let tau = 7. * 3600.;
        let single = p.auc_inf_mg_s_l();
        apply_steady_state_superposition(&mut p, tau);
        let w = Window::new(&p, tau);
        let (k_in, k_out) = (0.0003, 0.0006);
        let c0 = k_in * p.convolve_exp(k_out, tau) / (-(-k_out * tau).exp_m1());
        let end = c0 * (-k_out * w.tail_s).exp() + k_in * p.convolve_exp(k_out, w.tail_s);
        let tissue = w.tissue_auc(&p, k_in, k_out, c0);
        assert!((3600. * (k_in * w.auc - k_out * tissue) - (end - c0)).abs() < 1e-12);
        let rest: f64 = p
            .terms
            .iter()
            .map(|a| a.amp_mg_l / a.rate_s_inv * (1. - (-a.rate_s_inv * 10800.).exp()))
            .sum();
        assert!((3600. * w.auc - (3. * single + rest)).abs() < 1e-9);
    }
}
