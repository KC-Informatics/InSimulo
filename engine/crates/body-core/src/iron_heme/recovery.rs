//! Whole-blood donation, plasma refill and sustained altitude. Mirrors the compartment
//! ordering of sim/blood/erythropoiesis.py, normalized to baseline RBC volume.
//! Iron input caps incremental production, never the basal recycled flux.
use super::{IronHemeContext, IronHemeInput};
use serde_json::{json, Value};

type State = [f64; 16];
const OXYGEN_GAIN: f64 = 5.701637380261343;
const MARROW_GAIN: f64 = 3.2684785256547895;
const LOSS: f64 = 1. / (116.7 * 24.);
const FE: f64 = 1.178274225;
fn rhs(y: State, hypoxia: f64, hct: f64, reserve: f64, rcv: f64, oral: f64) -> State {
    let mut d = [0.; 16];
    let deficit = (1. - y[0]).max(0.);
    let sat = y[0] / (1. - hct + y[0] * hct);
    let sustained = 0.75 * deficit.min(y[13]) * deficit / (deficit + 0.04);
    let drive = 1. - sat * (1. - hypoxia) - 0.9448166987626394 * y[5] + sustained;
    let exponent = MARROW_GAIN
        * (y[3].max(1e-12).ln() / (1. + 6. * y[13] + 220. * y[13].min(deficit) * deficit)
            + OXYGEN_GAIN * 0.30 * (y[4] - hypoxia));
    let e = exponent.clamp(-40., 40.).exp();
    let target = 2.2 * e / (1.2 + e);
    let demand = LOSS * y[11];
    let destroyed = LOSS * y[0];
    let absorbed = ((1. + oral) / 24.) * (1. - y[14].max(0.) / reserve.max(800.)).max(0.);
    let extra = (demand - destroyed).max(0.);
    let available = (0.02272 / 24. * y[14].max(0.) + absorbed) / (FE * rcv);
    let allowed =
        0.5 * (extra + available - ((extra - available).powi(2) + (0.05 * LOSS).powi(2)).sqrt());
    let produced = demand.min(destroyed + allowed.max(0.));
    d[0] = produced - destroyed;
    d[1] = produced - (LOSS + 1. / 24.) * y[1];
    d[2] = (drive - y[2]) / 1.5;
    d[3] = ((OXYGEN_GAIN * y[2]).exp().min(10.) - y[3]) * std::f64::consts::LN_2 / 5.2;
    d[4] = (hypoxia - y[4]) / 72.;
    d[5] = (y[4] - y[5]) / 72.;
    for k in 6..12 {
        let upstream = if k == 6 { target } else { y[k - 1] };
        d[k] = (upstream - y[k]) / (24. * (1.1 + 3.5 * y[4]));
    }
    d[12] = (deficit - y[12]) / 72.;
    d[13] = (y[12] - y[13]) / 72.;
    d[14] = -d[0] * FE * rcv + absorbed;
    d[15] = absorbed;
    d
}

pub(super) fn solve(i: &IronHemeInput, ctx: &IronHemeContext) -> (Value, f64, f64) {
    let (bv, hct) = if ctx.is_male {
        (5000., 0.45)
    } else {
        (4100., 0.40)
    };
    let rcv = bv * hct;
    let reserve = i.recovery_store_mg.unwrap_or(800.);
    let mut y = [0.; 16];
    y[0] = 1. - i.donation_ml / bv;
    let retic = LOSS / (LOSS + 1. / 24.);
    y[1] = y[0] * retic;
    y[3] = 1.;
    y[6..12].fill(1.);
    y[14] = reserve;
    let z = i.altitude_m;
    let sao2 = if z <= 2000. {
        0.975 - 0.051 * z / 2000.
    } else if z <= 3000. {
        0.924 - 0.044 * (z - 2000.) / 1000.
    } else {
        0.88 - 0.082 * (z - 3000.) / 1000.
    };
    let hypoxia = 1. - sao2 / 0.975;
    let end = if z > 0. || i.donation_ml > 0. {
        24. * ctx.horizon_days.min(365.)
    } else {
        0.
    };
    let mut t = 0.0;
    let (mut peak, mut peak_day, mut fastest, mut growth_day) = (1., 0., 0., 0.);
    let mut t80 = None;
    let initial = y[0];
    // Recovery is measured against post-refill Hb loss, not the near-zero
    // concentration change at withdrawal. RCV and BV initially fall together.
    let donation = i.donation_ml > 0. && z == 0.;
    let start = i.iron_therapy_start_day.unwrap_or(0.) * 24.;
    while t < end {
        let dt = (end - t)
            .min(1.)
            .min(if start > t { start - t } else { 1. });
        let oral = if t >= start {
            4.5 * i.oral_iron_load
        } else {
            0.
        };
        let f = |v| rhs(v, hypoxia, hct, reserve, rcv, oral);
        let next = |k: State, w: f64| std::array::from_fn(|j| y[j] + w * dt * k[j]);
        let a = f(y);
        let b = f(next(a, 0.5));
        let c = f(next(b, 0.5));
        let d = f(next(c, 1.));
        let prior = y[0];
        y = std::array::from_fn(|j| y[j] + dt * (a[j] + 2. * b[j] + 2. * c[j] + d[j]) / 6.);
        t += dt;
        if y[3] > peak {
            peak = y[3];
            peak_day = t / 24.;
        }
        let rate = (y[0] - prior) / dt;
        if rate > fastest {
            fastest = rate;
            growth_day = t / 24.;
        }
        if donation && t80.is_none() && y[0] >= 0.8 + 0.2 * initial {
            t80 = Some(t / 24.);
        }
    }
    // Observation only. Assume linear plasma replacement over 24 h
    // (illustrative lower end of the 24–48 h window, PMC6467450).
    // No second fluid credit to the host and no change to the EPO drive.
    // Once BV is restored, Hb concentration tracks relative red-cell mass.
    let (ratio, role) = if donation {
        let missing = (1. - initial) * (1. - t / 24.).max(0.);
        let role = if missing > 0. {
            "whole_blood_withdrawal_refilling_reference"
        } else {
            "post_refill_normovolemic_donation"
        };
        (y[0] / (1. - missing), role)
    } else {
        (y[0] / (1. - hct + hct * y[0]), "post_refill_constant_plasma_reference")
    };
    let retic_ratio = y[1] / y[0] / retic;
    (
        json!({
            "role":role,"elapsed_h":t,
            "horizon_capped":end>0. && ctx.horizon_days>365.,
            "altitude_m":z,"donation_ml":i.donation_ml,"sao2":sao2,
            "epo_fold":y[3],"peak_epo_fold":peak,"peak_epo_day":peak_day,
            "peak_growth_day":growth_day,"hb_mass_fold":y[0],"hb_concentration_fold":ratio,
            "reticulocyte_fold":retic_ratio,"recovery_80_day":t80,
            "reserve_mg":y[14],"extra_absorbed_mg":y[15],
            "iron_residual_mg":(y[0]-initial)*rcv*FE+y[14]-reserve-y[15]
        }),
        ratio,
        retic_ratio,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn b124c_recovery() {
        for is_male in [false, true] {
            let observe = |label: &str, donation_ml, altitude_m, horizon_days, oral_iron_load| {
                let ctx = IronHemeContext {
                    is_male,
                    horizon_days,
                    gfr_ml_min: if is_male { 115. } else { 105. },
                    epo_mu_ml: 12.,
                    sepsis_severity: 0.,
                    cancer_burden: 0.,
                    il6_gene_l2: 0.,
                    chemo_myelosuppression: 0.,
                    trauma_blood_loss_ml: 0.,
                    trauma_fracture_hematoma_ml: 0.,
                };
                let input = IronHemeInput {
                    donation_ml, altitude_m, oral_iron_load, ..Default::default()
                };
                let (r, ratio, _) = solve(&input, &ctx);
                println!("DONOR124C male={is_male} {label} {ratio} {r}");
                assert!(r["iron_residual_mg"].as_f64().unwrap().abs() < 1e-8);
                r
            };
            let pre = observe("pre", 0., 0., 0., 0.);
            assert_eq!(pre["hb_concentration_fold"], 1.);
            let withdrawn = observe("withdrawn", 470., 0., 1. / 86400. * 60., 0.);
            assert!(withdrawn["hb_mass_fold"].as_f64().unwrap() < 0.91);
            assert!((withdrawn["hb_concentration_fold"].as_f64().unwrap() - 1.).abs() < 0.001);
            let day2 = observe("donor", 470., 0., 2., 0.);
            assert_eq!(day2["hb_mass_fold"], day2["hb_concentration_fold"]);
            let hb = if is_male { 15. } else { 13.5 };
            let drop = hb * (1. - day2["hb_concentration_fold"].as_f64().unwrap());
            assert!((drop - if is_male { 1.39 } else { 1.52 }).abs() < 0.01);

            // Exact reference outputs from 400297ce, before the observation change.
            let epo = observe("maeda", 400., 0., 56., 0.);
            assert_eq!(epo["peak_epo_fold"], if is_male { 1.45804906942331 } else { 1.645871972490056 });
            assert_eq!(epo["peak_epo_day"], if is_male { 8.208333333333334 } else { 8.25 });
            let height = observe("altitude", 0., 3454., 28., 0.);
            assert_eq!(height["hb_mass_fold"], if is_male { 1.0480934257473238 } else { 1.0471105054997598 });
            assert_eq!(height["peak_growth_day"], 11.916666666666666);
            let kiss = observe("kiss", 500., 0., 100., 1.);
            assert_eq!(kiss["recovery_80_day"], if is_male { 31.125 } else { 33.458333333333336 });
        }
    }
}
