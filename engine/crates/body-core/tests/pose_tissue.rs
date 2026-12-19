//! A second point, away from the focus, catches matrix transposition and
//! stale poses that a comparison of two camera-centre values cannot.
use body_core::pose::BodyPose;
use std::{fs, path::Path};
#[test]
fn cells_follow_packages_on_both_sides() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../data/routes/motion");
    for subject in ["female_ref", "male_ref"] {
        let mut pose = BodyPose::parse(
            &fs::read_to_string(root.join(format!("{subject}_pose.json"))).unwrap(),
        )
        .unwrap();
        for f in 0..=16 {
            let a = (f as f64 * std::f64::consts::PI / 16.).sin();
            let mut q = [0.; 25];
            q[0] = 41. * a;
            q[1] = 11. * a;
            for i in [3, 14] {
                q[i] = 28. * a;
                q[i + 1] = 59. * a;
                q[i + 3] = 63. * a;
            }
            assert!(pose.set_angles(&q));
            for (i, side) in ["l", "r"].iter().enumerate() {
                let arm = if i == 0 { &pose.arms.l } else { &pose.arms.r };
                let cfg = pose.articulation.as_ref().unwrap();
                let mid = |x: [f64; 3], y: [f64; 3]| std::array::from_fn(|j| (x[j] + y[j]) * 0.5);
                for (kind, point) in [
                    ("long_head_of_biceps_brachii", mid(arm.shoulder, arm.elbow)),
                    ("sternocleidomastoid", mid(cfg.lower, cfg.atlas)),
                    (
                        "masseter",
                        [
                            cfg.atlas[0] + [0.05, -0.05][i],
                            cfg.atlas[1] + 0.03,
                            cfg.atlas[2] + 0.04,
                        ],
                    ),
                ] {
                    let mode = pose.mode_of(&format!("{kind}_{side}")).unwrap();
                    let frame = pose.material_at(point, mode).unwrap();
                    let rows = frame.tissue_rows([0., 1., 0.]);
                    assert!(rows[0][3].is_finite() && rows[0][3] > 0.);
                    let centre = pose.warp(point, mode).apply(point);
                    assert_eq!(centre, frame.display_focus(point, 3e-5));
                    let offset = [2e-6, -3e-6, 5e-6];
                    let sample = std::array::from_fn(|j| point[j] + offset[j]);
                    let y = pose.warp(sample, mode).apply(sample);
                    for j in 0..3 {
                        let v: f64 = (0..3).map(|k| offset[k] * rows[k][j] as f64).sum();
                        assert!(
                            (y[j] - centre[j] - v).abs() < 1e-8,
                            "{subject} {kind} {side} {f}"
                        );
                    }
                }
            }
        }
    }
}
