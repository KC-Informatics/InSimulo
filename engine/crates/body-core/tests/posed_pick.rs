use body_core::math::v3;
use body_core::meshproc::process;
use body_core::pose::{pick::PosedMesh, BodyPose, MODE_BLEND};
use serde_json::Value;
use std::path::PathBuf;

#[test]
fn broad_phase_retains_real_hits_across_the_crank_cycle() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..");
    for subject in ["female_ref", "male_ref"] {
        let read = |path| std::fs::read_to_string(root.join(path)).unwrap();
        let pose = BodyPose::parse(&read(format!("data/routes/motion/{subject}_pose.json"))).unwrap();
        let samples: Value = serde_json::from_str(&read(format!("engine/testdata/motion/{subject}_pose_parity.json"))).unwrap();
        for mode in [MODE_BLEND, 9, 10] {
            let mut positions = Vec::new();
            let mut indices = Vec::new();
            for case in samples["cases"].as_array().unwrap() {
                if case["mode"].as_u64() != Some(mode as u64) {
                    continue;
                }
                for point in case["rest"].as_array().unwrap() {
                    let coords = point.as_array().unwrap();
                    let base = (positions.len() / 3) as u32;
                    for axis in 0..3 {
                        for (component, coord) in coords.iter().enumerate() {
                            positions.push(coord.as_f64().unwrap() as f32 + if axis == component { 0.002 } else { 0.0 });
                        }
                    }
                    indices.extend([base, base + 1, base + 2]);
                }
            }
            assert!(!indices.is_empty(), "{subject} mode {mode} needs sample points");
            let (source, _) = process(&positions, &indices).into_cpu();
            let mut pick = PosedMesh::new(&pose, &source, mode);
            for step in 0..72 {
                let angle = step as f64 * 5.0 + 2.5;
                let (rel, _) = pose.rel(angle);
                pick.pose(&pose, &rel, angle);
                let geometry = &pick.cpu;
                let direction = v3(0.0, 0.0, -1.0);
                assert!(!pick.might_hit(&rel, v3(20.0, 20.0, 20.0), direction, 50.0));
                let mut hits = 0;
                for triangle in geometry.idx.chunks_exact(3).step_by(5) {
                    let mut centre = geometry.origin;
                    for &index in triangle {
                        let coords = &geometry.pos[index as usize * 3..];
                        centre = centre + v3(coords[0] as f64, coords[1] as f64, coords[2] as f64) * (1.0 / 3.0);
                    }
                    let origin = centre - direction * 0.2;
                    if let Some(distance) = geometry.ray(origin, direction, 0.3) {
                        assert!(pick.might_hit(&rel, origin, direction, distance), "{subject} mode {mode} at {angle}");
                        hits += 1;
                    }
                }
                assert!(hits > 0);
            }
        }
    }
}

/// Aim through Python's deformed surface samples from the outward side.
/// The same BVH must follow the twitch, the rigid pose and the phase wrap.
#[test]
fn contracting_thigh_picks_follow_python_points() {
    use body_core::muscles::BodyMuscles;
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..");
    for subject in ["female_ref", "male_ref"] {
        let read = |path| std::fs::read_to_string(root.join(path)).unwrap();
        let pose = BodyPose::parse(&read(format!("data/routes/motion/{subject}_pose.json"))).unwrap();
        let muscles = BodyMuscles::parse(&read(format!("data/routes/motion/{subject}_muscles.json"))).unwrap();
        let samples: Value = serde_json::from_str(&read(format!("engine/testdata/motion/{subject}_muscles_parity.json"))).unwrap();
        for id in ["vastus_lateralis_l", "vastus_lateralis_r"] {
            let case = samples["cases"].as_array().unwrap().iter().find(|v| v["package"] == id).unwrap();
            let mode = pose.mode_of(id).unwrap();
            let entry = &muscles.list[muscles.slot_of(id).unwrap()].1;
            let mut vertices = Vec::new();
            for point in case["rest"].as_array().unwrap() {
                for (dy,dz) in [(-1.,-1.), (1.,-1.), (0.,2.)] {
                    vertices.extend([point[0].as_f64().unwrap() as f32,
                        (point[1].as_f64().unwrap() + dy*0.00005) as f32,
                        (point[2].as_f64().unwrap() + dz*0.00005) as f32]);
                }
            }
            let idx: Vec<u32> = (0..vertices.len() as u32/3).collect();
            let (src, _) = process(&vertices,&idx).into_cpu();
            let mut bvh = PosedMesh::new(&pose,&src,mode);
            for (i, angle) in samples["thetas_deg"].as_array().unwrap().iter().enumerate() {
                let theta = angle.as_f64().unwrap();
                let (rel, _) = pose.rel(theta);
                let stretch = muscles.sample_pkg(id,theta).unwrap().lam_long;
                bvh.pose_with_muscle(&pose,&rel,theta,Some((entry,stretch)));
                for point in case["posed"][i].as_array().unwrap() {
                    let [x,y,z] = rel[mode as usize].apply(std::array::from_fn(|k| point[k].as_f64().unwrap()));
                    let dir = v3(if id.ends_with("_l") { -1. } else { 1. },0.,0.);
                    let distance = bvh.cpu.ray(v3(x,y,z) - dir*0.001,dir,0.002)
                        .unwrap_or_else(||panic!("{subject} {id} missed at {theta}"));
                    assert!((distance-0.001).abs()<1e-6, "{subject} {id} at {theta}: {distance}");
                }
            }
        }
    }
}
