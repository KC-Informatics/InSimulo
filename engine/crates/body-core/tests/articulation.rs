use body_core::pose::{BodyPose, MODE_BLEND, P3};
use std::{fs, path::Path};
#[test]
fn both_references_and_material_differentials() {
    let engine = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    for s in ["female_ref", "male_ref"] {
        let mut p = BodyPose::parse(
            &fs::read_to_string(engine.join(format!("../data/routes/motion/{s}_pose.json")))
                .unwrap(),
        )
        .unwrap();
        let v: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(engine.join(format!("testdata/motion/{s}_articulation.json")))
                .unwrap(),
        )
        .unwrap();
        let rest: Vec<P3> = serde_json::from_value(v["rest"].clone()).unwrap();
        assert_eq!(v["cases"].as_array().unwrap().len(), 6);
        let mut worst = 0.0_f64;
        for case in v["cases"].as_array().unwrap() {
            let q: Vec<f64> = serde_json::from_value(case["values"].clone()).unwrap();
            assert!(p.set_angles(&q));
            assert_eq!(p.mode_of("mandible"), Some(11));
            let reference: Vec<[[f64; 4]; 3]> =
                serde_json::from_value(case["frames"].clone()).unwrap();
            for (a, b) in p.live.as_ref().unwrap().frames.iter().zip(reference) {
                for i in 0..3 {
                    for j in 0..4 {
                        assert!(((if j == 3 { a.t[i] } else { a.r[i][j] }) - b[i][j]).abs() < 1e-5);
                    }
                }
            }
            let points: Vec<P3> = serde_json::from_value(case["points"].clone()).unwrap();
            for (&x, y) in rest.iter().zip(points) {
                let actual = p.pose_point(x, None, MODE_BLEND, 0.).0;
                let err = (0..3)
                    .map(|i| (actual[i] - y[i]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                worst = worst.max(err);
            }
            let head = p.articulation.as_ref().unwrap().atlas;
            for (m, x) in [
                (11, head),
                (7, p.arms.l.elbow),
                (8, p.arms.r.elbow),
                (1, p.legs.l.hip),
                (2, p.legs.r.hip),
                (12, p.arms.l.wrist),
                (12, p.arms.r.wrist),
            ] {
                let frame = p.material_at(x, m).unwrap();
                assert_eq!(frame.display_focus(x, 0.00015), frame.centre);
                for j in 0..3 {
                    let u = frame.rest_vector(frame.columns[j]);
                    assert!((u[j] - 1.).abs() < 1e-9);
                }
                let recovered = p.unpose(frame.centre, m).unwrap();
                for i in 0..3 {
                    assert!(
                        (recovered[i] - x[i]).abs() < 1e-5,
                        "{s} {m} {q:?} {x:?} -> {recovered:?}"
                    );
                }
            }
            assert_eq!(p.gpu_rows(0.)[92][3], 1.);
        }
        println!("{s} max {} mm", worst * 1000.);
        assert!(worst < 1e-5);
        assert!(!p.set_angles(&[f64::NAN; 25]));
        p.live = None;
        assert_eq!(p.gpu_rows(0.)[92][3], 0.);
    }
}

#[test]
fn articulated_pick_and_inverse_at_rotating_skin_vertices() {
    use body_core::{math::v3, meshproc::process, pose::pick::PosedMesh};
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
    for s in ["female_ref", "male_ref"] {
        let mut p = BodyPose::parse(
            &fs::read_to_string(root.join(format!("data/routes/motion/{s}_pose.json"))).unwrap(),
        )
        .unwrap();
        let atlas = p.articulation.as_ref().unwrap().atlas;
        let mid = |a: P3, b: P3| std::array::from_fn(|i| 0.5 * (a[i] + b[i]));
        let points = [
            mid(p.arms.l.shoulder, p.arms.l.elbow),
            mid(p.arms.r.shoulder, p.arms.r.elbow),
            [atlas[0], atlas[1] + 0.07, atlas[2] + 0.06],
            mid(p.legs.l.hip, p.legs.l.knee),
            mid(p.legs.r.hip, p.legs.r.knee),
        ];
        for j in 0..12 {
            let t = (j as f64 * std::f64::consts::PI / 6.).sin();
            let mut a = [0.; 25];
            a[0] = t * 48.;
            a[1] = t * 12.;
            a[2] = -t * 16.;
            for k in [3, 14] {
                a[k] = 42. + t * 20.;
                a[k + 1] = 24.;
                a[k + 3] = 65.;
                a[k + 4] = t * 45.;
                a[k + 6] = 35. + t * 14.;
                a[k + 9] = 42.;
            }
            assert!(p.set_angles(&a));
            for x in points {
                let mut vertices = vec![];
                for d in [[0., 0., 0.], [0.002, 0., 0.], [0., 0.002, 0.]] {
                    for i in 0..3 {
                        vertices.push((x[i] + d[i]) as f32);
                    }
                }
                let (src, _) = process(&vertices, &[0, 1, 2]).into_cpu();
                let mut pick = PosedMesh::new(&p, &src, MODE_BLEND);
                pick.pose(&p, &p.rel(0.).0, 0.);
                let frame = p.material_at(x, MODE_BLEND).unwrap();
                let [a, b, c] = frame.centre;
                let seed = pick.rest_seed(v3(a, b, c)).unwrap();
                let r = p.unpose_near(frame.centre, MODE_BLEND, seed).unwrap();
                for k in 0..3 {
                    assert!((r[k] - x[k]).abs() < 1e-7);
                }
                let actual = pick.cpu.origin
                    + v3(
                        pick.cpu.pos[0] as f64,
                        pick.cpu.pos[1] as f64,
                        pick.cpu.pos[2] as f64,
                    );
                assert!((actual - v3(a, b, c)).len() < 1e-6);
            }
        }
    }
}

/// The free wheel capture located a surface point 9.66 um outside the
/// sampled envelope. Verify the in-field anchor against real generated bone.
#[test]
#[ignore = "needs KC_BODY_PACKAGES on the machine holding both reference bodies"]
fn male_humerus_surface_recovery() {
    use body_core::{
        field::Field,
        gen::{registry, spec::GenSpec, FieldBody, GenInit},
    };
    use std::collections::HashMap;
    let root = std::env::var("KC_BODY_PACKAGES").unwrap();
    let dir = Path::new(&root).join("male_ref/skeletal/humerus_l/fields");
    let mut fields = HashMap::new();
    for name in ["signed_distance", "tissue_axis", "tissue_axis0"] {
        let path = dir.join(name);
        fields.insert(
            name.to_string(),
            Field::from_parts(
                &fs::read_to_string(path.with_extension("json")).unwrap(),
                &fs::read(path.with_extension("bin")).unwrap(),
            )
            .unwrap(),
        );
    }
    let body = FieldBody::new(&fields);
    let sd = &fields["signed_distance"];
    let surface: P3 = [
        0.21478655057572646,
        1.3829951799391282,
        -0.015993404893891006,
    ];
    // Same centred gradient and local quarter-grid correction as the viewer.
    let mut normal = [0.; 3];
    for i in 0..3 {
        let mut a = surface;
        let mut b = surface;
        a[i] += 0.5 * sd.spacing();
        b[i] -= 0.5 * sd.spacing();
        normal[i] = sd.sample1(a) - sd.sample1(b);
    }
    let len = normal.iter().map(|x| x * x).sum::<f64>().sqrt();
    let inside = std::array::from_fn(|i| surface[i] - 0.25 * sd.spacing() * normal[i] / len);
    assert!(sd.sample1(inside) < 0.);
    let spec_path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../generators/tissue.bone.l4/generator.json");
    let s = GenSpec::parse(&fs::read_to_string(spec_path).unwrap()).unwrap();
    let generator = registry(&s.id).unwrap()(&GenInit {
        spec: &s,
        structure_id: "humerus_l",
        templates: &HashMap::new(),
        shared: None,
    })
    .unwrap();
    let tile = inside.map(|v| (v / s.tile_edge_m).floor() as i64);
    let count: usize = generator
        .generate(&body, tile)
        .iter()
        .map(|b| b.count)
        .sum();
    println!(
        "signed distances {:?} -> {:?} um, {count} instances",
        sd.sample1(surface) * 1e6,
        sd.sample1(inside) * 1e6
    );
    assert!(count > 0);
}
