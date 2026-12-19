use body_core::muscles::{BodyMuscles, MaterialFrame};
use body_core::pose::BodyPose;
use std::path::PathBuf;
use body_core::gen::plan::Block;
use body_core::gen::spec::GenSpec;

fn check_screen(frame: &MaterialFrame, centre: [f64;3], axes: [[f64;3];3], specs: &[GenSpec;2]) {
    // Screen corners plus centre, front and back limits of the visible slab.
    // Use the actual returned tile keys, including the request count cap.
    for (width, spec, aspect) in [(2.8e-4,&specs[1],1.6), (3.0e-3,&specs[0],1.6),
                                  (2.8e-4,&specs[1],0.5),(3.0e-3,&specs[0],0.5)] {
        let edge = spec.tile_edge_m;
        let d = width / (2.0 * (std::f64::consts::PI/8.).tan() * aspect);
        let view = Block::new(centre,axes[0],axes[1],axes[2],width,aspect,0.35);
        let tiles = frame.rest_block(view,d).grown(spec.overhang_m).tiles(edge,200);
        for z in [-0.174, 0., 0.174] {
            for x in [-0.499,0.,0.499] {
                for y in [-0.499,0.,0.499] {
                    let ray = std::array::from_fn(|i| width * (z*axes[2][i] +
                        (1.+z*width/d)*(x*axes[0][i]+y*axes[1][i]/aspect)));
                    let p = frame.rest_vector(ray);
                    let key = std::array::from_fn(|i| ((centre[i]+p[i])/edge).floor() as i64);
                    assert!(tiles.contains(&key), "missing {key:?} at {x} {y} {z} aspect {aspect}");
                }
            }
        }
    }
    for w in [0.02, 0.2, 0.3, 0.5, 0.8, 1.05, 1.1] {
        let v = [0.009,-0.003,0.015];
        let u = frame.cursor_vector(w,v);
        let a = MaterialFrame::follow_weight(w);
        for i in 0..3 {
            let moved: f64 = (0..3).map(|j| frame.columns[j][i]*u[j]).sum();
            assert!(((1.-a)*u[i]+a*moved-v[i]).abs() < 1e-10);
        }
    }
}

#[test]
fn cells_follow_both_thighs_without_drift_or_volume_loss() {
    let specs = [3,4].map(|level| {
        let file = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join(format!("../../../generators/tissue.skeletal_muscle.l{level}/generator.json"));
        GenSpec::parse(&std::fs::read_to_string(file).unwrap()).unwrap()
    });
    let routes = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../data/routes/motion");
    for subject in ["female_ref", "male_ref"] {
        let read = |tag| std::fs::read_to_string(routes.join(format!("{subject}_{tag}.json"))).unwrap();
        let pose = BodyPose::parse(&read("pose")).unwrap();
        let muscles = BodyMuscles::parse(&read("muscles")).unwrap();
        for (name, segment) in [("vastus_lateralis_l",1),("vastus_lateralis_r",2)] {
            let slot = muscles.slot_of(name).unwrap();
            let entry = &muscles.list[slot].1;
            assert_eq!(pose.mode_of(name), Some(segment as u32));
            let point = std::array::from_fn(|i| entry.p0[i]+0.5*entry.length_m*entry.axis[i]+if i==0 {0.004} else {0.});
            let mut travel = 0.0f64;
            let mut start = [0.;3];
            for tick in 0..=144 {
                let angle = tick as f64 * 2.5;
                let (rel, _) = pose.rel(angle);
                let sample = muscles.sample_slot(slot,angle).unwrap();
                let frame = MaterialFrame::at(entry,sample,&rel[segment],point).unwrap();
                let axes = [[0.,0.,1.],[0.,1.,0.],[-1.,0.,0.]];
                check_screen(&frame,point,axes.map(|a|rel[segment].rotate(a)),&specs);
                check_screen(&frame,point,axes,&specs);
                let centre = rel[segment].apply(muscles.deform_slot(slot,point,None,angle).0);
                assert_eq!(frame.centre,centre);
                assert_eq!(frame.display_focus(point, 0.00015), centre);
                assert_eq!(frame.display_focus(point, 3.0), point);
                assert_eq!(frame.display_focus(point, 0.003), centre);
                if tick == 0 { start = centre; }
                let distance = (0..3).map(|i| (start[i]-centre[i]).powi(2)).sum::<f64>().sqrt();
                travel = travel.max(distance);
                if tick == 144 { assert!(distance<1e-10); }
                let [a,b,c] = frame.columns;
                let det = a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);
                assert!((det-1.0).abs()<1e-6);
                for (axis,column) in frame.columns.iter().enumerate() {
                    let recovered = frame.rest_vector(*column);
                    for i in 0..3 {
                        assert!((recovered[i]-if i==axis {1.0} else {0.0}).abs()<1e-9);
                    }
                }
                let rows = frame.tissue_rows(entry.axis);
                // Independent interval length from two actual fibre landmarks.
                let end = |sign:f64| {
                    let q = std::array::from_fn(|i| point[i]+sign*entry.axis[i]*1.2e-6);
                    rel[segment].apply(muscles.deform_slot(slot,q,None,angle).0)
                };
                let (p,q) = (end(-1.),end(1.));
                let pitch = (0..3).map(|i|(p[i]-q[i]).powi(2)).sum::<f64>().sqrt()*1e6;
                assert!((rows[0][3] as f64 - pitch).abs()<1e-5);
                assert!((rows[1][3] as f64 - (1.6/pitch).min(1.)).abs()<1e-6);
                for width in [0.1,0.2,0.4,0.5,1.0] {
                    assert_eq!(MaterialFrame::follow_weight(width),1.);
                }
            }
            assert!(travel > 0.09, "{subject} {name} stationary");
            println!("{subject} {name}: max distance from first anchor {:.3} mm",travel*1000.);
        }
    }
}
