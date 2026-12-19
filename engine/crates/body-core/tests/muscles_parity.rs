//! Rust port (body_core::muscles) against Python master (tools/motion/muscles.py):
//! every sample point & normal across all 30 cycling muscles on both female_ref and male_ref at 9 crank angles
//! must match within 0.001 mm (position) and 1e-4 relative (normal).
use body_core::muscles::{deform_belly, BodyMuscles};
use serde_json::Value;
use std::path::PathBuf;

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../")
}

fn p3(v: &Value) -> [f64; 3] {
    [v[0].as_f64().unwrap(), v[1].as_f64().unwrap(), v[2].as_f64().unwrap()]
}

fn check(subject: &str) {
    let json = std::fs::read_to_string(repo().join(format!("data/routes/motion/{subject}_muscles.json"))).unwrap();
    let bm = BodyMuscles::parse(&json).unwrap();
    assert_eq!(bm.list.len(), 30, "{subject}: expected 30 cycling muscles");

    let fx: Value = serde_json::from_str(
        &std::fs::read_to_string(repo().join(format!("engine/testdata/motion/{subject}_muscles_parity.json"))).unwrap(),
    )
    .unwrap();
    let tol = fx["tolerance_m"].as_f64().unwrap();
    assert!(tol > 0. && tol <= 1e-6);
    assert_eq!(fx["subject"],subject);
    let ids = fx["cases"].as_array().unwrap().iter()
        .map(|c| c["package"].as_str().unwrap()).collect::<std::collections::HashSet<_>>();
    assert_eq!(ids.len(), bm.list.len(), "missing muscle coverage");
    assert!(bm.list.iter().all(|(id,_)| ids.contains(id.as_str())));
    let thetas: Vec<f64> = fx["thetas_deg"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();

    assert_eq!(thetas,[0.,60.,120.,180.,240.,300.,37.5,-1.25,361.75]);
    let (mut n_pts, mut worst_d, mut worst_n) = (0usize, 0.0f64, 0.0f64);
    for case in fx["cases"].as_array().unwrap() {
        let pkg = case["package"].as_str().unwrap();
        let slot = bm.slot_of(pkg).unwrap_or_else(|| panic!("{subject}: missing slot for {pkg}"));
        let rest = case["rest"].as_array().unwrap();
        assert_eq!(rest.len(),12);
        let normals = case["normals"].as_array().unwrap();
        for (ti, th) in thetas.iter().enumerate() {
            let sample = bm.sample_slot(slot, *th).unwrap();
            let fields = [sample.lam_long, sample.ls_um, sample.act, sample.lf_mm, sample.penn_deg];
            for (field, value) in fields.iter().enumerate() {
                let expected = case["samples"][ti][field].as_f64().unwrap();
                assert!((value - expected).abs() < 1e-10, "{subject} {pkg} theta {th} field {field}");
            }
            let posed = case["posed"][ti].as_array().unwrap();
            let posed_n = case["posed_normals"][ti].as_array().unwrap();
            for i in 0..rest.len() {
                let (p, pn) = bm.deform_slot(slot, p3(&rest[i]), Some(p3(&normals[i])), *th);
                let q = p3(&posed[i]);
                let d = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
                worst_d = worst_d.max(d);
                assert!(d <= tol, "{subject} {pkg} theta {th} pt {i}: {p:?} vs {q:?} ({:.4} mm)", d * 1e3);

                let pn = pn.unwrap();
                let qn = p3(&posed_n[i]);
                let len = (qn[0] * qn[0] + qn[1] * qn[1] + qn[2] * qn[2]).sqrt().max(1.0);
                let dn = ((pn[0] - qn[0]).powi(2) + (pn[1] - qn[1]).powi(2) + (pn[2] - qn[2]).powi(2)).sqrt() / len;
                worst_n = worst_n.max(dn);
                assert!(dn <= 1e-4, "{subject} {pkg} theta {th} nrm {i}: {pn:?} vs {qn:?} ({dn:.2e})");
                n_pts += 1;
            }
        }
    }
    println!("{subject}: {n_pts} muscle points within {:.5} mm (worst); normals within {:.2e} (relative)", worst_d * 1e3, worst_n);
    assert_eq!(n_pts, 30*12*9);
}

#[test]
fn muscles_match_python_female() {
    check("female_ref");
}

#[test]
fn muscles_match_python_male() {
    check("male_ref");
}

#[test]
fn gpu_rows_and_sarcomere_bounds_sane() {
    for subject in ["female_ref", "male_ref"] {
        let json = std::fs::read_to_string(repo().join(format!("data/routes/motion/{subject}_muscles.json"))).unwrap();
        let bm = BodyMuscles::parse(&json).unwrap();
        for step in 0..144 {
            let angle = step as f64 * 2.5;
            let rows = bm.gpu_rows(angle);
            for (slot, (pkg, entry)) in bm.list.iter().enumerate() {
                assert_eq!(entry.rows.len(), 72);
                let sample = bm.sample_pkg(pkg, angle).unwrap();
                let opposite = if entry.side == "l" { "r" } else { "l" };
                let other = bm.sample_pkg(&format!("{}_{opposite}", entry.base), angle + 180.0).unwrap();
                assert!((other.act - sample.act).abs() < 1e-10, "{subject} {pkg} phase at {angle}");
                assert!(entry.length_m > 0.0 && entry.length_m < 0.60);
                assert!(sample.ls_um > bm.thick_filament_um);
                if entry.base == "vastus_lateralis" {
                    assert!((2.2..=3.4).contains(&sample.ls_um), "{subject} {pkg} at {angle}");
                }
                assert!((sample.ls_um * sample.a_band_frac - bm.thick_filament_um).abs() < 1e-12);
                if step % 2 == 0 {
                    let reference = entry.lf0_mm * entry.alpha0_deg.to_radians().cos();
                    let projected = sample.lf_mm * sample.penn_deg.to_radians().cos();
                    assert!((sample.lam_long * reference - projected).abs() < 0.05, "{subject} {pkg} at {angle}");
                    assert!((sample.ls_um * entry.lf0_mm / bm.ls_opt_um - sample.lf_mm).abs() < 0.05);
                }
                let origin = entry.p0.map(|value| value as f32);
                let axis = entry.axis.map(|value| value as f32);
                assert_eq!(rows[2 * slot], [origin[0], origin[1], origin[2], entry.length_m as f32]);
                assert_eq!(rows[2 * slot + 1], [axis[0], axis[1], axis[2], sample.lam_long as f32]);
            }
            assert!(rows[2 * bm.list.len()..].iter().all(|row| *row == [0.0; 4]));
        }
        // Vastus lateralis left/right must be 180 deg out of phase and show real excursion
        let vl_l_60 = bm.sample_pkg("vastus_lateralis_l", 60.0).unwrap();
        let vl_l_240 = bm.sample_pkg("vastus_lateralis_l", 240.0).unwrap();
        let vl_r_60 = bm.sample_pkg("vastus_lateralis_r", 60.0).unwrap();
        assert!((vl_l_60.act - vl_l_240.act).abs() > 0.3, "VL activation should modulate across stroke");
        assert!((vl_l_60.act - vl_r_60.act).abs() > 0.3, "VL left/right should be out of phase");
        assert!(vl_l_60.ls_um > bm.thick_filament_um && vl_l_60.ls_um < 4.5);
    }
}

#[test]
fn reject_invalid_muscle_geometry() {
    let file = repo().join("data/routes/motion/female_ref_muscles.json");
    let original: Value = serde_json::from_str(&std::fs::read_to_string(file).unwrap()).unwrap();
    for (field, value) in [(0, 0.0), (0, 3.0), (1, 1.59), (3, -1.0)] {
        let mut invalid = original.clone();
        invalid["muscles"]["vastus_lateralis_r"]["rows"][71][field] = Value::from(value);
        let error = BodyMuscles::parse(&invalid.to_string()).unwrap_err();
        assert!(error.contains("vastus_lateralis_r") && error.contains("sample 71"));
    }
}

#[test]
fn belly_preserves_volume_and_transforms_surface_normals() {
    let axis = [0.0, 1.0, 0.0];
    let length = 0.2;
    let epsilon = 1e-7;
    for stretch in [0.55, 0.65, 0.85, 1.0, 1.35, 1.85] {
        let map = |point| deform_belly(point, [0.0; 3], axis, length, stretch, Some([1.0, 0.0, 0.0]));
        for step in 0..=100 {
            let point = [0.025, length * (step as f64 / 100.0), -0.01];
            let (position, normal) = map(point);
            let normal = normal.unwrap();
            if step == 0 || step == 100 {
                assert_eq!(position, point);
                assert_eq!(normal, [1.0, 0.0, 0.0]);
                continue;
            }
            let derivative = |index: usize| -> [f64; 3] {
                let mut plus = point;
                let mut minus = point;
                plus[index] += epsilon;
                minus[index] -= epsilon;
                let high = map(plus).0;
                let low = map(minus).0;
                std::array::from_fn(|dim| (high[dim] - low[dim]) / (2.0 * epsilon))
            };
            let axial = derivative(1);
            let determinant = derivative(0)[0] * axial[1] * derivative(2)[2];
            assert!((determinant - 1.0).abs() < 1e-8, "volume at {step}, stretch {stretch}");
            let dot: f64 = normal.iter().zip(axial).map(|(component, tangent)| component * tangent).sum();
            assert!(dot.abs() < 1e-8, "normal at {step}, stretch {stretch}");
            if step == 50 {
                assert!((axial[1] - stretch).abs() < 1e-8);
            }
        }
    }
}
