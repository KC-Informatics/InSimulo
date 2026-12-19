//! CPU reference regression. Set KC_BODY_PACKAGES to include the real fields.
use body_core::gen::{
    batch::{checksum, enforce_budget},
    registry,
    spec::GenSpec,
    BodyQuery, FieldBody, GenInit, TemplateData, TileGenerator,
};
use body_core::meshproc::decode_glb;
use serde_json::Value;
use std::{collections::HashMap, fs, path::Path};

struct Interior(bool);
impl BodyQuery for Interior {
    fn male(&self) -> Option<bool> {
        Some(self.0)
    }
    fn field(&self, name: &str, _: [f64; 3]) -> Option<[f64; 3]> {
        match name {
            "signed_distance" => Some([-0.004, 0., 0.]),
            "tissue_axis" | "tissue_axis0" => Some([0., 0., 1.]),
            _ => None,
        }
    }
    fn inside(&self, _: [f64; 3]) -> bool {
        true
    }
}
fn load(lv: u32, sid: &str) -> (GenSpec, HashMap<String, TemplateData>, Box<dyn TileGenerator>) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("../../../generators/tissue.retina.l{lv}"));
    let s = GenSpec::parse(&fs::read_to_string(path.join("generator.json")).unwrap()).unwrap();
    let templates = s
        .templates
        .iter()
        .map(|t| {
            let mesh = decode_glb(&fs::read(path.join(&t.file)).unwrap()).unwrap();
            (t.name.clone(), TemplateData { pos: mesh.pos, idx: mesh.idx })
        })
        .collect();
    let g = registry(&s.id).unwrap()(&GenInit { spec: &s, templates: &templates, structure_id: sid, shared: None })
        .unwrap();
    (s, templates, g)
}

#[test]
fn sparse_sections_match_python() {
    let records: Vec<Value> = serde_json::from_str(include_str!("retina_reference.json")).unwrap();
    assert_eq!(records.len(), 8);
    let original = records;
    let records: Vec<Value> = serde_json::from_str(include_str!("retina_flow_reference.json")).unwrap();
    assert_eq!(records.len(), original.len());
    for (v, old) in records.into_iter().zip(original) {
        for k in ["subject", "side", "level", "seed"] {
            assert_eq!(v[k], old[k]);
        }
        let sub = v["subject"].as_str().unwrap();
        let sid = format!("retina_{}", v["side"].as_str().unwrap());
        let lv = v["level"].as_u64().unwrap() as u32;
        let (s, _, mut g) = load(lv, &sid);
        use body_core::gen::recipe::RetinalFocus;
        let gate = RetinalFocus::new(&s, sub, &sid).unwrap();
        let p = gate.anchor();
        assert!(gate.contains(p));
        let opposite = if sub == "female_ref" { "male_ref" } else { "female_ref" };
        let target = RetinalFocus::new(&s, opposite, &sid).unwrap();
        assert!(gate.corresponding_point(&target, [0.; 3]).is_none());
        let info = gate.section(p).unwrap();
        let bounds = info["bounds_um"].as_array().unwrap();
        for band in 0..8 {
            let depth = (bounds[band].as_f64().unwrap()+bounds[band+1].as_f64().unwrap())*0.5;
            let from = std::array::from_fn(|i| info["center"][i].as_f64().unwrap()
                         + depth*1e-6*info["radial"][i].as_f64().unwrap());
            let to = gate.corresponding_point(&target, from).unwrap();
            let t = target.section(to).unwrap();
            let b = &t["bounds_um"];
            let mid = (b[band].as_f64().unwrap()+b[band+1].as_f64().unwrap())*0.5;
            assert!((t["offset_um"].as_f64().unwrap()-mid).abs() < 1e-6);
            let back = target.corresponding_point(&gate, to).unwrap();
            assert!((0..3).all(|i| (from[i]-back[i]).abs()<1e-10));
        }
        assert!(!gate.contains([0.; 3]));
        assert!(!gate.contains([p[0], p[1], p[2] + 0.001]));
        assert!(RetinalFocus::new(&s, sub, "optic_disc_l").is_none());
        assert!(RetinalFocus::new(&s, "unknown", &sid).is_none());
        let male = sub == "male_ref";
        g.set_global_seed(v["seed"].as_i64().unwrap());
        let mut fields = HashMap::new();
        if let Ok(root) = std::env::var("KC_BODY_PACKAGES") {
            let dir = Path::new(&root).join(sub).join("sensory").join(&sid).join("fields");
            let f = body_core::field::Field::from_parts(
                &fs::read_to_string(dir.join("signed_distance.json")).unwrap(),
                &fs::read(dir.join("signed_distance.bin")).unwrap(),
            )
            .unwrap();
            fields.insert(String::from("signed_distance"), f);
        }
        let field = FieldBody::new(&fields);
        let inner = Interior(male);
        let body: &dyn BodyQuery = if fields.is_empty() { &inner } else { &field };
        let expected = v["tiles"].as_array().unwrap();
        let previous = old["tiles"].as_array().unwrap();
        assert_eq!(expected.len(), previous.len());
        for (t, prior) in expected.iter().zip(previous).rev() {
            assert_eq!(prior["tile"], t["tile"]);
            let addr: [i64; 3] = std::array::from_fn(|i| t["tile"][i].as_i64().unwrap());
            let mut batches = g.generate(body, addr);
            assert!(!enforce_budget(&mut batches, s.budget.max_instances, s.budget.max_bytes));
            let mut flow_bytes = Vec::new();
            let mut static_batches = Vec::new();
            for b in &batches {
                if b.template.as_deref() == Some("rbc_retina") {
                    assert_eq!(lv, 4);
                    assert!(b.kind.as_ref().unwrap().ends_with("#erythrocyte"));
                    for f in b.transforms.iter().chain(&b.params) {
                        flow_bytes.extend_from_slice(&f.to_le_bytes());
                    }
                } else {
                    static_batches.push(b.clone());
                }
            }
            assert_eq!(
                body_core::sha256::sha256_hex(&flow_bytes),
                t["flow_sha256"].as_str().unwrap(),
                "{sub} {sid} {lv} {addr:?}"
            );
            assert_eq!(checksum(&static_batches, s.tile_edge_m), prior["checksum"].as_str().unwrap());
            assert_eq!(serde_json::json!(static_batches.iter().map(|b| b.count).collect::<Vec<_>>()), prior["counts"]);
            assert_eq!(
                static_batches.iter().map(|b| b.bytes()).sum::<usize>(),
                prior["bytes"].as_u64().unwrap() as usize
            );
            assert_eq!(
                serde_json::json!(static_batches
                    .iter()
                    .map(|b| b.kind.as_deref().unwrap_or("").split('#').next_back().unwrap())
                    .collect::<Vec<_>>()),
                prior["tags"]
            );
            let tags: Vec<_> =
                batches.iter().map(|b| b.kind.as_deref().unwrap_or("").split('#').last().unwrap()).collect();
            assert_eq!(serde_json::json!(tags), t["tags"]);
            let counts: Vec<_> = batches.iter().map(|b| b.count).collect();
            assert_eq!(serde_json::json!(counts), t["counts"], "{sub} {sid} {lv} {addr:?}");
            assert_eq!(batches.iter().map(|b| b.bytes()).sum::<usize>(), t["bytes"].as_u64().unwrap() as usize);
            assert_eq!(checksum(&batches, s.tile_edge_m), t["checksum"].as_str().unwrap(), "{sub} {sid} {lv} {addr:?}");
            assert!(g.generate(body, [0, 0, 0]).is_empty());
            assert_eq!(checksum(&g.generate(&inner, addr), s.tile_edge_m), checksum(&batches, s.tile_edge_m));
        }
    }
}

#[test]
fn l4_viewer_triangles_match_python() {
    use body_core::gen::geom::VSTRIDE;
    use body_core::gen::output::TileOut;
    let refs: Vec<Value> = serde_json::from_str(include_str!("retina_turns.json")).unwrap();
    for v in refs {
        let (spec, tm, mut g) = load(4, v["sid"].as_str().unwrap());
        g.set_global_seed(0);
        let tile = std::array::from_fn(|i| v["tile"][i].as_i64().unwrap());
        let batches = g.generate(&Interior(v["sub"] == "male_ref"), tile);
        let cap = batches.into_iter().find(|b| !b.tube_joints.is_empty()).unwrap();
        assert_eq!(cap.count as u64, v["sites"].as_u64().unwrap());
        let px = (spec.w_show_m * spec.w_hide_m).sqrt() / 1280.;
        let result = TileOut::from_batches_lod(0, tile, vec![cap], &tm, 0., 12, px, true);
        let p = &result.parts[0];
        let mut data = Vec::new();
        for &i in &p.idx {
            for x in &p.verts[i as usize * VSTRIDE..][..3] {
                data.extend_from_slice(&x.to_le_bytes());
            }
        }
        assert_eq!(p.idx.len() as u64, v["tri"].as_u64().unwrap() * 3);
        assert_eq!(body_core::sha256::sha256_hex(&data), v["sha256"].as_str().unwrap());
    }
}

#[test]
fn closed_stars_with_no_internal_disks() {
    use body_core::gen::batch::TubeJoint;
    use body_core::gen::geom::{expand_tubes_lod, VSTRIDE};
    use body_core::gen::kidney_tissue::{add, mul, norm, push_tube, tube_batch};
    let x = [1., 0., 0.];
    let y = [0., 1., 0.];
    let z = [0., 0., 1.];
    let c = [60e-6, 70e-6, 80e-6];
    for dirs in [
        vec![x],
        vec![x, y],
        vec![x, mul(x, -1.)],
        vec![x, y, mul(x, -1.)],
        vec![x, y, mul(x, -1.), mul(y, -1.)],
        vec![x, y, mul(x, -1.), mul(y, -1.), z],
        vec![x, y, mul(x, -1.), mul(y, -1.), z, mul(z, -1.)],
        vec![x, norm([0.4, 0.9, 0.001]), norm([-1., 0.1, -0.002]), norm([-0.1, -1., 0.])],
    ] {
        let mut batch = tube_batch("capillary", None);
        for &d in &dirs {
            let outer = add(c, mul(d, 40e-6));
            push_tube(&mut batch, &[c, outer], 3e-6, [0.; 3], [3., 0., 0., 0.], 0.5);
            let mut incident = vec![d];
            incident.extend(dirs.iter().copied().filter(|&v| v != d));
            batch
                .tube_joints
                .push([TubeJoint { center: c, dirs: incident }, TubeJoint { center: outer, dirs: vec![mul(d, -1.)] }]);
        }
        let (v, idx) = expand_tubes_lod(&batch, 12, (1.2e-5f64 * 6e-4).sqrt() / 1280., true);
        let mut edges = HashMap::new();
        for t in idx.chunks_exact(3) {
            for j in 0..3 {
                let (a, b) = (t[j], t[(j + 1) % 3]);
                assert_ne!(a, b);
                let (n, w) = edges.entry((a.min(b), a.max(b))).or_insert((0, 0));
                *n += 1;
                *w += if a < b { 1 } else { -1 };
            }
        }
        assert!(edges.values().all(|&e| e == (2, 0)), "{dirs:?}");
        assert_eq!(v.len() / VSTRIDE + idx.len() / 3, edges.len() + 2);
    }
}
