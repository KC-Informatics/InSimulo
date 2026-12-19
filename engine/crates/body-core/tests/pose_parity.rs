//! The Rust pose (body_core::pose, what the viewer draws with) against tools/motion/pose.py, the master copy: every
//! sample point of engine/testdata/motion/<subject>_pose_parity.json (bones, muscles, skin, points near every joint and
//! bike points, at six crank angles) must land within 0.1 mm of where the Python put it, and its normal within 1e-4 of its length.
use body_core::pose::BodyPose;
use serde_json::Value;
use std::path::PathBuf;

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../")
}

fn p3(v: &Value) -> [f64; 3] {
    [v[0].as_f64().unwrap(), v[1].as_f64().unwrap(), v[2].as_f64().unwrap()]
}

fn check(subject: &str) {
    let pose_json = std::fs::read_to_string(repo().join(format!("data/routes/motion/{subject}_pose.json"))).unwrap();
    let pose = BodyPose::parse(&pose_json).unwrap();
    let fx: Value = serde_json::from_str(&std::fs::read_to_string(repo().join(format!("engine/testdata/motion/{subject}_pose_parity.json"))).unwrap()).unwrap();
    let tol = fx["tolerance_m"].as_f64().unwrap();
    assert!(tol <= 1e-4);
    let thetas: Vec<f64> = fx["thetas_deg"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    let (mut n_pts, mut n_nrm, mut worst, mut worst_n) = (0usize, 0usize, 0.0f64, 0.0f64);
    for case in fx["cases"].as_array().unwrap() {
        let mode = case["mode"].as_u64().unwrap() as u32;
        let rest = case["rest"].as_array().unwrap();
        let normals = case.get("normals").and_then(|n| n.as_array());
        for (ti, th) in thetas.iter().enumerate() {
            let posed = case["posed"][ti].as_array().unwrap();
            for (i, r) in rest.iter().enumerate() {
                let n = normals.map(|nn| p3(&nn[i]));
                let (p, pn) = pose.pose_point(p3(r), n, mode, *th);
                let q = p3(&posed[i]);
                let d = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
                worst = worst.max(d);
                assert!(d <= tol, "{subject} {} mode {mode} theta {th} point {i}: {:?} vs python {:?} ({:.3} mm)", case["package"], p, q, d * 1e3);
                if let (Some(pn), Some(_)) = (pn, n) {
                    let qn = p3(&case["posed_normals"][ti][i]);
                    // relative to the normal's length: the skin's normal length carries its body sites (up to ~400)
                    let len = (qn[0] * qn[0] + qn[1] * qn[1] + qn[2] * qn[2]).sqrt().max(1.0);
                    let dn = ((pn[0] - qn[0]).powi(2) + (pn[1] - qn[1]).powi(2) + (pn[2] - qn[2]).powi(2)).sqrt() / len;
                    worst_n = worst_n.max(dn);
                    assert!(dn <= 1e-4, "{subject} {} normal {i} theta {th}: {:?} vs {:?}", case["package"], pn, qn);
                    n_nrm += 1;
                }
                n_pts += 1;
            }
        }
    }
    println!("{subject}: {n_pts} posed points within {:.4} mm (worst); {n_nrm} normals within {:.2e} (relative)", worst * 1e3, worst_n);
    assert!(n_pts > 1000 && n_nrm > 1000);
}

#[test]
fn pose_matches_python_female() {
    check("female_ref");
}

#[test]
fn pose_matches_python_male() {
    check("male_ref");
}

/// The viewer culls, picks and frames posed meshes by `seg_mask` + `posed_box` of their rest box: every posed sample of
/// a package must lie inside its box at every angle. Shown able to fail: the trunk-only box leaves posed limb points out.
#[test]
fn posed_boxes_hold_the_posed_points() {
    for subject in ["female_ref", "male_ref"] {
        let pose = BodyPose::parse(&std::fs::read_to_string(repo().join(format!("data/routes/motion/{subject}_pose.json"))).unwrap()).unwrap();
        let fx: Value = serde_json::from_str(&std::fs::read_to_string(repo().join(format!("engine/testdata/motion/{subject}_pose_parity.json"))).unwrap()).unwrap();
        let thetas: Vec<f64> = fx["thetas_deg"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
        let (mut checked, mut outside_trunk_only) = (0usize, 0usize);
        for case in fx["cases"].as_array().unwrap() {
            let mode = case["mode"].as_u64().unwrap() as u32;
            if mode == 0 {
                continue;
            }
            let rest: Vec<[f64; 3]> = case["rest"].as_array().unwrap().iter().map(p3).collect();
            let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
            for p in &rest {
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
            let mask = pose.seg_mask(mode, lo, hi);
            for th in &thetas {
                let (t, bike) = pose.rel(*th);
                let (a, b) = pose.posed_box(&t, &bike, mode, mask, lo, hi);
                if case["package"].as_str() == Some("skin") {
                    assert!(b[1] - a[1] < 2.9 && b[1] < 2.8, "{subject} skin posed_box blew up: {a:?}..{b:?}");
                }
                let (a1, b1) = body_core::pose::posed_box(&t, &bike, mode, 1, lo, hi);
                for p in &rest {
                    let (q, _) = pose.pose_point(*p, None, mode, *th);
                    let inside = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| q[k] >= a[k] - 1e-9 && q[k] <= b[k] + 1e-9);
                    assert!(inside(a, b), "{subject} {} mode {mode} theta {th}: {:?} outside {:?}..{:?}", case["package"], q, a, b);
                    if mode != 13 && !inside(a1, b1) {
                        outside_trunk_only += 1;
                    }
                    checked += 1;
                }
            }
        }
        println!("{subject}: {checked} posed points inside their boxes; {outside_trunk_only} would fall outside a trunk-only box");
        assert!(checked > 1000 && outside_trunk_only > 100);
    }
}

#[test]
fn pose_modes_cover_both_legs_and_arms() {
    for subject in ["female_ref", "male_ref"] {
        let pose = BodyPose::parse(&std::fs::read_to_string(repo().join(format!("data/routes/motion/{subject}_pose.json"))).unwrap()).unwrap();
        for (pkg, mode) in [("femur_l", 1), ("femur_r", 2), ("tibia_l", 3), ("tibia_r", 4), ("calcaneus_l", 5), ("calcaneus_r", 6), ("humerus_l", 7), ("humerus_r", 8), ("radius_l", 9), ("radius_r", 10), ("skin", 12)] {
            assert_eq!(pose.mode_of(pkg), Some(mode), "{subject} {pkg}");
        }
        assert_eq!(pose.mode_of("heart"), None);
        // the left foot's spindle point lands on the crank circle at every angle (the legs follow the crank)
        let c = pose.crank.centre_world;
        let sp = pose.legs.l.spindle_rest;
        for k in 0..36 {
            let th = k as f64 * 10.0;
            let w = pose.world(th);
            let p = w[5].apply(sp);
            let r = ((p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2)).sqrt();
            assert!((r - pose.crank.length_m).abs() < 2e-3, "{subject} theta {th}: spindle {:.4} m from the crank centre", r);
        }
    }
}
