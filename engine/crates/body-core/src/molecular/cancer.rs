//! Optional small-domain TME scenarios. These are sensitivity presets,
//! not patient growth rates, fitted oxygen measurements or treatment advice.
//! See docs/CANCER_SECTIONS.md for equations, assumptions and evidence.
use super::{json, linspace, renkin_crone, solve_spherical_po2, tme_drug, Value, SUBJECTS};
// Reference masses for parent compounds, not salts or dose formulations.
// The antibody class uses a single rounded IgG mass. Do not infer different
// affinities or fit decay constants to heterogeneous experimental endpoints.
struct Transport {
    class: &'static str,
    mass_da: f64,
    ps: f64,
    length: f64,
    pmid: u32,
}

fn targeted(name: &str) -> Option<Transport> {
    let (mass_da, pmid): (f64, u32) = match name {
        "trastuzumab" => (150_000., 33727230),
        "cetuximab" => (150_000., 20525277),
        "osimertinib" => (499.6, 36808835),
        "olaparib" => (434.5, 32210725),
        "enzalutamide" => (464.4, 31628408),
        "vemurafenib" => (489.9, 32024067),
        "venetoclax" => (868.4, 27993930),
        "sorafenib" => (464.8, 32024067),
        "sunitinib" => (398.5, 21980135),
        "palbociclib" => (447.5, 26354993),
        // Parent compounds, masses rounded to 0.1 Da. PMIDs identify trial
        // context only. The same mobility law applies to all small molecules.
        "belzutifan" => (383.3, 34818478),
        "temozolomide" => (194.2, 15758009),
        _ => return None,
    };
    // Compact-solute radius ~ mass^(1/3), relative diffusivity ~ 1/r.
    // In a diffusion/loss model length ~ sqrt(D/k). An illustrative
    // twofold loss term represents a binding barrier for intact antibodies.
    let antibody = matches!(name, "trastuzumab" | "cetuximab");
    let mobility = (500. / mass_da).cbrt();
    let loss = if antibody { 2. } else { 1. };
    Some(Transport {
        class: if antibody {
            "antibody"
        } else {
            "small molecule"
        },
        mass_da,
        ps: 0.018 * mobility,
        length: 140. * (mobility / loss).sqrt(),
        pmid,
    })
}

struct Profile {
    id: &'static str,
    organ: &'static str,
    feature: &'static str,
    supply: f64,
    matrix: f64,
    access: f64,
    recruitment: f64,
}
const PROFILES: [Profile; 12] = [
    p(
        "LUAD",
        "lung",
        "Pulmonary adenocarcinoma",
        1.,
        0.24,
        1.,
        0.65,
    ),
    p(
        "BRCA_ER",
        "breast",
        "ER-positive phenotype",
        0.91,
        0.38,
        1.,
        0.36,
    ),
    p(
        "BRCA_HER2",
        "breast",
        "HER2-positive phenotype",
        1.1,
        0.31,
        1.,
        0.60,
    ),
    p(
        "BRCA_TNBC",
        "breast",
        "Triple-negative phenotype",
        0.96,
        0.34,
        1.,
        0.83,
    ),
    p(
        "CRC",
        "colon",
        "Colorectal adenocarcinoma",
        0.95,
        0.4,
        1.,
        0.62,
    ),
    p(
        "KIRC",
        "kidney",
        "Clear-cell renal carcinoma",
        1.34,
        0.18,
        1.,
        0.75,
    ),
    p(
        "PDAC",
        "pancreas",
        "Dense stroma · limited vascular supply",
        0.52,
        0.92,
        1.,
        0.23,
    ),
    p(
        "GBM",
        "brain",
        "Pseudopalisading edge · barrier scenario",
        0.88,
        0.28,
        0.42,
        0.34,
    ),
    p("SKCM", "skin", "Cutaneous melanoma", 1.10, 0.21, 1., 0.95),
    p(
        "LIHC",
        "liver",
        "Hepatocellular carcinoma",
        1.28,
        0.32,
        1.,
        0.56,
    ),
    p(
        "PRAD",
        "prostate",
        "Prostatic adenocarcinoma",
        0.84,
        0.48,
        1.,
        0.32,
    ),
    p(
        "LAML",
        "bone_marrow",
        "Diffuse marrow infiltration",
        1.,
        0.,
        1.,
        0.42,
    ),
];
const fn p(
    id: &'static str,
    organ: &'static str,
    feature: &'static str,
    supply: f64,
    matrix: f64,
    access: f64,
    recruitment: f64,
) -> Profile {
    Profile {
        id,
        organ,
        feature,
        supply,
        matrix,
        access,
        recruitment,
    }
}
fn canonical(s: &str) -> &str {
    match s {
        "BRCA" | "LUMINAL" | "BRCA_ER+" | "ER+" => "BRCA_ER",
        "HER2" | "HER2+" | "BRCA_HER2+" => "BRCA_HER2",
        "TNBC" => "BRCA_TNBC",
        "COAD" | "READ" => "CRC",
        "ccRCC" | "CCRCC" => "KIRC",
        "PAAD" => "PDAC",
        "HCC" => "LIHC",
        "AML" => "LAML",
        "MELANOMA" => "SKCM",
        "PROSTATE" => "PRAD",
        _ => s,
    }
}
fn crossing(r: &[f64], v: &[f64], threshold: f64) -> f64 {
    let i = v.partition_point(|&x| x < threshold);
    if i == 0 {
        return 0.;
    }
    if i == v.len() {
        return r[i - 1];
    }
    r[i - 1] + (r[i] - r[i - 1]) * (threshold - v[i - 1]) / (v[i] - v[i - 1])
}
pub(super) fn days(d: &Value) -> Result<u64, String> {
    d.as_u64()
        .filter(|x| (1..=3650).contains(x))
        .ok_or_else(|| "Expected 1–3650 whole days".into())
}
pub(super) fn radius(days: u64) -> f64 {
    960. * ((0.25_f64).ln() * (-(days as f64) / 340.).exp()).exp()
}
pub(super) fn run(req: &Value) -> Result<Value, String> {
    let map = req.as_object().ok_or("Expected a JSON object")?;
    if map.keys().any(|k| {
        !matches!(
            k.as_str(),
            "subject" | "organ" | "cancer_id" | "horizon_days" | "drug"
        )
    }) {
        return Err("Unknown profile input".into());
    }
    let subject = req["subject"]
        .as_str()
        .filter(|s| SUBJECTS.contains(s))
        .ok_or("Unknown subject")?;
    let organ = req["organ"].as_str().ok_or("Unknown organ")?;
    let organ = match organ {
        "bone marrow" | "marrow" => "bone_marrow",
        "lungs" => "lung",
        "cerebral cortex" => "brain",
        _ => organ,
    };
    let profile = if let Some(s) = req.get("cancer_id") {
        let upper = s.as_str().ok_or("Invalid cancer ID")?.to_ascii_uppercase();
        let id = canonical(upper.strip_prefix("CANCER_").unwrap_or(&upper));
        PROFILES.iter().find(|p| p.id == id)
    } else {
        PROFILES.iter().find(|p| p.organ == organ)
    }
    .ok_or("Unknown cancer profile")?;
    if profile.organ != organ {
        return Err("Cancer profile and host organ disagree".into());
    }
    if profile.id == "PRAD" && subject != "male_ref" {
        return Err("Prostate requires male_ref".into());
    }
    let days = match req.get("horizon_days") {
        None => 90,
        Some(d) => self::days(d)?,
    };
    let drug = req["drug"].as_str().ok_or("Missing compound")?;
    let transport = targeted(drug);
    let (ps, free_length) = if let Some(tp) = &transport {
        (tp.ps, tp.length)
    } else {
        let dp = tme_drug(drug).ok_or("Unknown compound")?;
        (dp.ps, dp.length)
    };
    let marrow = profile.id == "LAML";
    let mut refs = vec![14219541, 2096690, 16361566, 22293174];
    match profile.id {
        "PDAC" => refs.push(22439937),
        "GBM" => refs.extend([14871821, 40916832]),
        "BRCA_ER" | "BRCA_HER2" | "BRCA_TNBC" => refs.push(29233559),
        "LAML" => refs = vec![14219541, 28816238],
        _ => (),
    }
    // Gompertz log-distance to asymptote. AML uses an occupancy proxy
    // in a fixed marrow window. It has no spherical core or tumour radius.
    let rem = (-(days as f64) / 340.).exp();
    let growth = |start: f64, end: f64| end * (rem * (start / end).ln()).exp();
    let occupancy = growth(0.08, 0.90);
    let radius = if marrow { 120. } else { self::radius(days) };
    let supply = profile.supply;
    let po2_edge = 42. * supply;
    let r = linspace(0., radius, 161);
    let o2 = if marrow {
        // x=0 at a sinusoid. No radial symmetry or concentric tumour zones.
        r.iter()
            .map(|x| po2_edge * (-x * (1. + occupancy) / 140.).exp())
            .collect::<Vec<_>>()
    } else {
        // Decreasing specific growth demand, with basal consumption.
        solve_spherical_po2(&r, po2_edge, 0.0016 * (0.28 + 0.72 * rem), 7.23e-14, 1.)
    };
    let mut out = json!({"subject":subject,"organ":organ,"cancer_id":profile.id,"feature":profile.feature,
        "horizon_days":days,"drug":drug,"references":refs,"r_um":r,"po2":o2,
        "geometry":if marrow{"marrow"}else{"spheroid"},"boundary_uM":2.,
        "supply_index":supply,"matrix_index":profile.matrix,"recruitment_index":profile.recruitment,
        "barrier_access":profile.access,"evidence_tier":"illustrative","prognosis":false});
    if marrow {
        out["marrow_fraction"] = json!(occupancy);
        out["window_um"] = json!(radius);
    } else {
        let core = crossing(&r, &o2, 5.);
        let band = crossing(&r, &o2, 10.);
        let c = (core / radius).powi(3);
        let b = (band / radius).powi(3);
        // Dimensionless diagram weights. No immune counts, local vessel
        // density, immune dynamics or expression of HIF/VEGF is measured.
        let access_length = 95. / (1. + profile.matrix);
        let access: Vec<_> = r
            .iter()
            .zip(&o2)
            .map(|(&x, &po2)| {
                if po2 < 5. {
                    0.
                } else {
                    profile.recruitment * (-(radius - x) / access_length).exp()
                }
            })
            .collect();
        out["immune_access"] = json!(access);
        out["sprout_index"] = json!(supply * (1. + (b - c)));
        out["radius_um"] = json!(radius);
        out["core_radius_um"] = json!(core);
        out["band_outer_um"] = json!(band);
        out["band_width_um"] = json!(band - core);
        out["zones"] = json!({"necrotic_core_lt5_mmHg":c,"hypoxic_hif1a_rim_5_10_mmHg":b-c,"normoxic_shell_gt10_mmHg":1.-b});
    }
    // Effective lengths and a scalar barrier describe illustrative access.
    // Report concentration only, never dosing, tumour kill or response.
    if let Some(tp) = transport {
        let refs = out["references"].as_array_mut().expect("reference array");
        refs.push(json!(tp.pmid));
        if drug == "temozolomide" {
            refs.push(json!(15173079)); // Plasma/CSF study, no fitted BBB coefficient.
        }
        if drug == "trastuzumab" {
            refs.push(json!(20525277));
        }
        out["transport"] = json!({"class":tp.class,"mass_da":tp.mass_da,"ps_index":tp.ps,
            "free_length_um":tp.length, "pmid":tp.pmid, "role":"illustrative",
            "label":"Illustrative transport model — not clinical dosing"});
    }
    let length = free_length
        / (1.
            + profile.matrix * (1. + (1. - rem) * 0.6)
            + if marrow { occupancy * 0.4 } else { 0. });
    let q = 0.01 * supply;
    let entry = 2. * profile.access * (q / 0.01) * renkin_crone(ps, q) / (1. + supply);
    let drug_curve: Vec<_> = r
        .iter()
        .map(|x| entry * (-(if marrow { *x } else { radius - *x }) / length).exp())
        .collect();
    out["concentration"] = json!(drug_curve);
    out["half_um"] = json!(length * std::f64::consts::LN_2);
    out[if marrow { "far_near" } else { "core_rim" }] = json!((-radius / length).exp());
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn renal_and_brain_profiles_preserve_the_site_boundary() {
        for (site, organ, drug, mass, access, pmid) in [
            ("KIRC", "kidney", "belzutifan", 383.3, 1.0, 34818478),
            ("GBM", "brain", "temozolomide", 194.2, 0.42, 15758009),
        ] {
            for subject in SUBJECTS {
                let v = run(&json!({"subject":subject, "organ":organ, "cancer_id":site,
                                    "drug":drug, "horizon_days":365}))
                .unwrap();
                let tp = &v["transport"];
                assert_eq!(v["drug"], drug);
                assert_eq!(tp["mass_da"], mass);
                assert_eq!(tp["pmid"], pmid);
                assert_eq!(v["barrier_access"], access);
                let u = (500.0_f64 / mass).cbrt();
                assert!((tp["ps_index"].as_f64().unwrap() - 0.018 * u).abs() < 1e-12);
                assert!((tp["free_length_um"].as_f64().unwrap() - 140.0 * u.sqrt()).abs() < 1e-12);
                let supply = v["supply_index"].as_f64().unwrap();
                let q = 0.01 * supply;
                let rim = 2.0 * access * supply * (1.0 - (-0.018 * u / q).exp()) / (1.0 + supply);
                assert!((v["concentration"][160].as_f64().unwrap() - rim).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn targeted_transport_uses_the_correct_exposed_face() {
        let names = [
            "osimertinib",
            "olaparib",
            "enzalutamide",
            "vemurafenib",
            "venetoclax",
            "sorafenib",
            "sunitinib",
            "palbociclib",
            "belzutifan",
            "temozolomide",
            "trastuzumab",
            "cetuximab",
        ];
        for (site, organ) in [("BRCA_HER2", "breast"), ("LAML", "bone_marrow")] {
            for subject in SUBJECTS {
                let mut small = f64::INFINITY;
                let mut large: f64 = 0.;
                for name in names {
                    let v = run(&json!({"subject":subject,"organ":organ,"cancer_id":site,
                                       "drug":name,"horizon_days":365}))
                    .unwrap();
                    let mut y: Vec<f64> =
                        serde_json::from_value(v["concentration"].clone()).unwrap();
                    if site != "LAML" {
                        y.reverse();
                    }
                    assert_eq!(y.len(), 161);
                    assert!(y.windows(2).all(|a| a[0] > a[1] && a[1] > 0.));
                    assert!(y[0] < 2.);
                    let half = v["half_um"].as_f64().unwrap();
                    let span = v["r_um"][160].as_f64().unwrap();
                    assert!((y[160] / y[0] - 0.5_f64.powf(span / half)).abs() < 1e-12);
                    if name.ends_with("mab") {
                        large = large.max(half);
                    } else {
                        small = small.min(half);
                    }
                }
                assert!(small > 2. * large && large > 0.);
            }
        }
        assert!(targeted("doxorubicin").is_none());
    }

    #[test]
    fn all_profiles_and_horizons() {
        for p in PROFILES {
            for sex in SUBJECTS {
                let mut previous = (0., 0., 1.);
                for day in [1, 30, 90, 180, 365, 730, 1095, 3650] {
                    let result = run(
                        &json!({"subject":sex,"organ":p.organ,"cancer_id":p.id,"drug":"doxorubicin","horizon_days":day}),
                    );
                    if p.id == "PRAD" && sex == "female_ref" {
                        assert!(result.is_err());
                        continue;
                    }
                    let r = result.unwrap();
                    let marrow = p.id == "LAML";
                    for key in ["po2", "concentration"] {
                        let arr = r[key].as_array().unwrap();
                        assert_eq!(arr.len(), 161);
                        assert!(arr
                            .iter()
                            .all(|x| x.as_f64().is_some_and(|y| y >= 0. && y.is_finite())));
                        assert!(arr.windows(2).all(|w| if marrow {
                            w[0].as_f64() >= w[1].as_f64()
                        } else {
                            w[0].as_f64() <= w[1].as_f64()
                        }));
                    }
                    if marrow {
                        let occ = r["marrow_fraction"].as_f64().unwrap();
                        assert!(
                            r.get("zones").is_none()
                                && r.get("radius_um").is_none()
                                && occ > previous.0
                        );
                        previous.0 = occ;
                    } else {
                        let size = r["radius_um"].as_f64().unwrap();
                        let core = r["core_radius_um"].as_f64().unwrap();
                        let ratio = r["core_rim"].as_f64().unwrap();
                        assert!(
                            size > previous.0 && core > previous.1 && ratio < previous.2,
                            "{} {}",
                            p.id,
                            day
                        );
                        previous = (size, core, ratio);
                        let zones = r["zones"].as_object().unwrap();
                        assert!(zones.values().all(|v| v.as_f64().unwrap() > 0.));
                        assert!(
                            (zones.values().map(|v| v.as_f64().unwrap()).sum::<f64>() - 1.).abs()
                                < 1e-10
                        );
                    }
                }
            }
        }
    }
    #[test]
    fn invalid_scenarios_are_rejected() {
        let req = json!({"subject":"male_ref","organ":"brain","drug":"5-FU","cancer_id":"GBM"});
        for t in [
            json!(-1),
            json!(0),
            json!(3651),
            json!(1.5),
            Value::Null,
            json!("30"),
        ] {
            let mut x = req.clone();
            x["horizon_days"] = t;
            assert!(run(&x).is_err());
        }
        let mut x = req;
        x["organ"] = json!("skin");
        assert!(run(&x).is_err());
    }
}
