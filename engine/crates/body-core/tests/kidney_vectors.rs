//! The test vectors of the two kidney generators (generators/kidney.*/vectors/*.json) against the Rust ports.
//! Every vector (both kidneys of the female and male reference bodies, cortex and medulla, a synthetic far-away place
//! and an empty tile) must match exactly: counts, anchor positions, bytes and checksum. The vectors hold the batches of the
//! Python reference; batches added after the port (the level 4 peritubular capillaries and their red cells, appended
//! last, so the budget thins them first and the reference batches are unchanged) are checked by their own test below.
use body_core::field::Field;
use body_core::gen::batch::{checksum, enforce_budget, Batch, Prim};
use body_core::gen::spec::GenSpec;
use body_core::gen::{registry, BodyQuery, FieldBody, GenInit, TemplateData};
use body_core::meshproc::decode_glb;
use serde_json::Value;
use std::collections::HashMap;
use std::path::PathBuf;
use std::time::Instant;

#[test]
fn cortical_landmarks_match_python() {
    use body_core::gen::kidney_tissue::{KPar,Tissue,L4_ID};
    if packages().is_none() { eprintln!("SKIP real cortical landmarks, no packages"); return; }
    let root = repo().join("generators").join(L4_ID);
    let spec = GenSpec::parse(&std::fs::read_to_string(root.join("generator.json")).unwrap()).unwrap();
    let par = KPar::from_spec(&spec).unwrap();
    let cases: Vec<Value> = serde_json::from_str(include_str!("nephron_landmarks.json")).unwrap();
    let mut sides = std::collections::HashSet::new();
    let mut negative = 0;
    for c in cases {
        let subject = c["subject"].as_str().unwrap();
        let sid = c["sid"].as_str().unwrap();
        let fields = load_kidney(subject,sid).unwrap();
        let body = FieldBody::new(&fields);
        let tis = Tissue::new(&par,&body,0,sid);
        let query: [f64;3] = serde_json::from_value(c["query"].clone()).unwrap();
        let actual = tis.landmarks(query);
        let want = &c["expected"];
        if want.is_null() {
            assert!(actual.is_none());
            negative+=1;
            continue;
        }
        let got = actual.unwrap();
        assert_eq!(got["key"],want["key"]);
        for i in 0..3 {
            assert!((got["centre"][i].as_f64().unwrap()-want["centre"][i].as_f64().unwrap()).abs()<1e-12);
        }
        for part in ["pt","dct"] {
            for name in ["ring","rings","cells_per_ring","outer_um","wall_um"] {
                assert_eq!(got[part][name],want[part][name]);
            }
            for name in ["point","axis"] {
                for i in 0..3 {
                    let err=got[part][name][i].as_f64().unwrap()-want[part][name][i].as_f64().unwrap();
                    assert!(err.abs()<1e-10,"{subject} {sid} {part} {name} {err}");
                }
            }
        }
        assert!(tis.landmarks([f64::NAN,0.,0.]).is_none());
        sides.insert((subject.to_string(),sid.to_string()));
    }
    assert_eq!(sides.len(),4);
    assert!(negative>0);
}

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../")
}

fn packages() -> Option<PathBuf> {
    for p in ["./packages", "./packages", "./packages", "./packages"] {
        if PathBuf::from(p).exists() {
            return Some(PathBuf::from(p));
        }
    }
    None
}

/// As `kidney_tissue.SyntheticKidneyBody`: everything inside (signed_distance -1 m), cortico_medullary_depth = 0.2 + 10 z.
struct Synthetic;
impl BodyQuery for Synthetic {
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
        if name == "cortico_medullary_depth" {
            Some([0.2 + 10.0 * p[2], 0.0, 0.0])
        } else {
            Some([-1.0, 0.0, 0.0])
        }
    }
    fn inside(&self, _p: [f64; 3]) -> bool {
        true
    }
}

/// The two kidney fields of one kidney of one subject (package `urinary/<structure id>`, as the subject's index.json).
fn load_kidney(subject: &str, sid: &str) -> Option<HashMap<String, Field>> {
    let folder = packages()?.join(subject).join("urinary").join(sid).join("fields");
    let mut fields = HashMap::new();
    for n in ["signed_distance", "cortico_medullary_depth"] {
        let h = folder.join(format!("{n}.json"));
        if !h.exists() {
            return None;
        }
        let hs = std::fs::read_to_string(&h).unwrap();
        let hd: body_core::field::FieldHeader = serde_json::from_str(&hs).unwrap();
        let bytes = std::fs::read(folder.join(&hd.file)).unwrap();
        fields.insert(n.to_string(), Field::new(hd, &bytes).unwrap());
    }
    Some(fields)
}

fn anchors(b: &Batch, corner: [f64; 3]) -> Vec<[f64; 3]> {
    let mut o = vec![];
    for i in 0..b.count.min(3) {
        let q: [f32; 3] = match b.prim {
            Prim::Mesh | Prim::Spheres => [b.transforms[i * 12 + 3], b.transforms[i * 12 + 7], b.transforms[i * 12 + 11]],
            Prim::Tube => {
                let s = b.index[i] as usize;
                [b.points[s * 4], b.points[s * 4 + 1], b.points[s * 4 + 2]]
            }
            Prim::Sheet => {
                let s = b.params[i * 4 + 2] as usize;
                [b.points[s * 4], b.points[s * 4 + 1], b.points[s * 4 + 2]]
            }
        };
        o.push([(q[0] as f64 + corner[0]) - corner[0], (q[1] as f64 + corner[1]) - corner[1], (q[2] as f64 + corner[2]) - corner[2]]);
    }
    o
}

struct Outcome {
    name: String,
    counts_ok: bool,
    counts: Vec<(usize, usize)>,
    max_diff_rel: f64,
    checksum_ok: bool,
    bytes: (usize, usize),
    ms: f64,
}

fn load_templates(gdir: &std::path::Path, spec: &GenSpec) -> HashMap<String, TemplateData> {
    let mut templates = HashMap::new();
    for t in &spec.templates {
        let raw = decode_glb(&std::fs::read(gdir.join(&t.file)).unwrap()).unwrap();
        templates.insert(t.name.clone(), TemplateData { pos: raw.pos, idx: raw.idx });
    }
    templates
}

fn run_generator(folder: &str) -> Vec<Outcome> {
    let gdir = repo().join("generators").join(folder);
    let spec = GenSpec::parse(&std::fs::read_to_string(gdir.join("generator.json")).unwrap()).unwrap();
    let templates = load_templates(&gdir, &spec);
    let shared = spec.shared_id.as_ref().filter(|id| **id != spec.id).map(|id| {
        GenSpec::parse(&std::fs::read_to_string(repo().join("generators").join(id).join("generator.json")).unwrap()).unwrap()
    });
    let maker = registry(&spec.id).expect("registered");
    let mut files: Vec<_> = std::fs::read_dir(gdir.join("vectors")).unwrap().map(|e| e.unwrap().path()).collect();
    files.sort();
    let mut real: HashMap<(String, String), Option<HashMap<String, Field>>> = HashMap::new();
    let synth = Synthetic;
    let mut out = vec![];
    for f in files {
        let v: Value = serde_json::from_str(&std::fs::read_to_string(&f).unwrap()).unwrap();
        let subject = v["subject"].as_str().unwrap().to_string();
        let sid = v["place"]["structure_id"].as_str().unwrap().to_string();
        let tile: Vec<i64> = v["place"]["tile"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect();
        let tile = [tile[0], tile[1], tile[2]];
        let exp = &v["expected"];
        let fields = real.entry((subject.clone(), sid.clone())).or_insert_with(|| if subject == "synthetic" { None } else { load_kidney(&subject, &sid) });
        let fb;
        let body: &dyn BodyQuery = if subject == "synthetic" {
            &synth
        } else {
            match fields {
                Some(m) => {
                    fb = FieldBody::new(m);
                    &fb
                }
                None => {
                    eprintln!("SKIPPED {}: kidney fields of {subject} {sid} not found", f.display());
                    continue;
                }
            }
        };
        let mut gen = maker(&GenInit { spec: &spec, templates: &templates, structure_id: &sid, shared: shared.as_ref() }).unwrap();
        gen.set_global_seed(v["global_seed"].as_i64().unwrap_or(0));
        let t0 = Instant::now();
        let mut batches = gen.generate(body, tile);
        if spec.id == "kidney.l4.glomerulus_and_tubule_wall" {
            for b in &batches {
                if b.kind.as_deref().unwrap_or("").ends_with("glomerular_erythrocyte") && b.count > 0 {
                    check_glomerular_gpu(b, &templates, tile);
                }
            }
            for b in &batches {
                let name=b.kind.as_deref().unwrap_or("").rsplit('#').next().unwrap();
                match name {
                    "thin_descending_limb_cell" | "thick_ascending_limb_cell" |
                    "collecting_duct_principal_cell" | "descending_vasa_recta_endothelial_cell" |
                    "ascending_vasa_recta_endothelial_cell" => {
                        assert!(b.o2_coord.is_empty() && b.drug_xi.is_empty(),
                                "Cortical transport assigned to {name} at {tile:?}");
                    }
                    "podocyte" | "parietal_epithelial_cell" | "erythrocyte" => {
                        assert!(b.drug_xi.is_empty(), "Unsolved kidney part {name} has a drug estimate");
                    }
                    "glomerular_endothelial_cell" | "glomerular_arteriole" | "glomerular_erythrocyte" => {
                        assert_eq!(b.drug_xi.len(),b.count);
                        assert!(b.drug_xi.iter().all(|&f|f==0.));
                    }
                    _ => {}
                }
            }
            assert_eq!(batches[4].drug_xi,batches[5].drug_xi,"PT cell/brush coordinate mismatch");
            assert_eq!(gen.may_have_podocytes(body,tile),
                       batches.iter().any(|b| b.kind.as_deref().unwrap_or("").ends_with("podocyte") && b.count > 0),
                       "podocyte search disagrees with full generation at {tile:?}");
        }
        enforce_budget(&mut batches, spec.budget.max_instances, spec.budget.max_bytes);
        let ms = t0.elapsed().as_secs_f64() * 1000.0;
        let eb = exp["batches"].as_array().unwrap();
        let counts: Vec<(usize, usize)> = batches.iter().enumerate().map(|(i, b)| (b.count, eb.get(i).map(|x| x["count"].as_u64().unwrap() as usize).unwrap_or(usize::MAX))).collect();
        // the reference batches only (later additions come after them)
        let extra = batches.len().saturating_sub(eb.len());
        if extra > 0 {
            let names: Vec<String> = batches[eb.len()..].iter().map(|b| b.kind.clone().unwrap_or_default()).collect();
            assert!(names.iter().all(|n| n.ends_with("peritubular_capillary") || n.ends_with("erythrocyte") || n=="filtrate_trace"), "unexpected extra batches {names:?}");
            batches.truncate(eb.len());
        }
        let counts: Vec<(usize, usize)> = counts.into_iter().take(eb.len()).collect();
        let counts_ok = batches.len() == eb.len() && counts.iter().all(|c| c.0 == c.1);
        let edge = spec.tile_edge_m;
        let corner = [tile[0] as f64 * edge, tile[1] as f64 * edge, tile[2] as f64 * edge];
        let mut max_diff = 0.0f64;
        let samples = exp["first_anchor_positions_rel_to_tile_corner_m"].as_array().unwrap();
        for (i, b) in batches.iter().enumerate() {
            let mine = anchors(b, corner);
            if let Some(s) = samples.get(i).and_then(|x| x.as_array()) {
                for (a, e) in mine.iter().zip(s.iter()) {
                    let e = e.as_array().unwrap();
                    for c in 0..3 {
                        max_diff = max_diff.max((a[c] - e[c].as_f64().unwrap()).abs());
                    }
                }
            }
        }
        let cs = checksum(&batches, edge);
        let tb: usize = batches.iter().map(|b| b.bytes()).sum();
        out.push(Outcome {
            name: f.file_name().unwrap().to_string_lossy().to_string(),
            counts_ok,
            counts,
            max_diff_rel: max_diff / edge,
            checksum_ok: cs == exp["checksum_sha256"].as_str().unwrap(),
            bytes: (tb, exp["total_bytes"].as_u64().unwrap() as usize),
            ms,
        });
    }
    out
}

fn report(id: &str, o: &[Outcome]) {
    eprintln!("--- {id}");
    for x in o {
        eprintln!(
            "{:<44} counts {} {:?}  largest anchor diff {:.3e} x tile edge  bytes {}/{}  checksum {}  ({:.2} ms native)",
            x.name,
            if x.counts_ok { "EQUAL" } else { "DIFFER" },
            x.counts.iter().map(|c| c.0).collect::<Vec<_>>(),
            x.max_diff_rel,
            x.bytes.0,
            x.bytes.1,
            if x.checksum_ok { "EQUAL" } else { "differs" },
            x.ms
        );
    }
}

fn check_exact(id: &str, o: &[Outcome]) {
    for x in o {
        assert!(x.counts_ok && x.max_diff_rel <= 1e-6 && x.checksum_ok && x.bytes.0 == x.bytes.1, "{id} {}: vector must match exactly", x.name);
    }
}

#[test]
fn kidney_l3_vectors() {
    let o = run_generator("kidney.l3.nephrons_and_vessels");
    report("kidney.l3.nephrons_and_vessels", &o);
    assert!(o.len() >= 8, "kidney l3: expected at least 8 vectors, ran {}", o.len());
    check_exact("kidney l3", &o);
}

#[test]
fn kidney_l4_vectors() {
    let o = run_generator("kidney.l4.glomerulus_and_tubule_wall");
    report("kidney.l4.glomerulus_and_tubule_wall", &o);
    assert!(o.len() >= 8, "kidney l4: expected at least 8 vectors, ran {}", o.len());
    check_exact("kidney l4", &o);
}

/// A body of a given sex over another body.
struct Sexed<'a>(&'a dyn BodyQuery, bool);
impl BodyQuery for Sexed<'_> {
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
        self.0.field(name, p)
    }
    fn inside(&self, p: [f64; 3]) -> bool {
        self.0.inside(p)
    }
    fn male(&self) -> Option<bool> {
        Some(self.1)
    }
}

#[test]
fn kidney_l4_peritubular_capillaries_carry_red_cells_outside_the_tubules() {
    let gdir = repo().join("generators").join("kidney.l4.glomerulus_and_tubule_wall");
    let spec = GenSpec::parse(&std::fs::read_to_string(gdir.join("generator.json")).unwrap()).unwrap();
    let templates = load_templates(&gdir, &spec);
    let maker = registry(&spec.id).expect("registered");
    let gen = maker(&GenInit { spec: &spec, templates: &templates, structure_id: "kidney_capsule_l", shared: None }).unwrap();
    let edge = spec.tile_edge_m;
    let (mut caps, mut rbcs, mut tiles_with) = (0usize, 0usize, 0usize);
    let mut speed = [0.0f64; 2];
    let mut nsp = [0usize; 2];
    for (si, male) in [false, true].into_iter().enumerate() {
        let body = Sexed(&Synthetic, male);
        // cortex: cortico_medullary_depth = 0.2 + 10 z is below the cortex limit near z = 0
        for tx in 0..3 {
            for ty in 0..3 {
                let tile = [tx, ty, 0];
                let mut b = gen.generate(&body, tile);
                enforce_budget(&mut b, spec.budget.max_instances, spec.budget.max_bytes);
                let total: usize = b.iter().map(|x| x.count).sum();
                assert!(total <= spec.budget.max_instances, "over budget {total}");
                let cap = b.iter().find(|x| x.kind.as_deref().is_some_and(|k| k.ends_with("peritubular_capillary")));
                let rbc = b.iter().find(|x| x.kind.as_deref().is_some_and(|k| k.rsplit('#').next()==Some("erythrocyte")));
                let (Some(cap), Some(rbc)) = (cap, rbc) else { panic!("tile {tile:?}: no peritubular batches") };
                if cap.count > 0 {
                    tiles_with += 1;
                }
                caps += cap.count;
                rbcs += rbc.count;
                assert_eq!(rbc.template.as_deref(), Some("rbc"));
                for i in 0..rbc.count {
                    let (v, w) = (rbc.params[i * 4 + 2] as f64, rbc.params[i * 4 + 3] as f64);
                    assert!(v > 2e-4 && v < 1.2e-3 && w < -3e-6 && w > -1.5e-5, "red cell speed {v} spacing {w}");
                    // inside the tile (owned pieces start in it; a piece reaches at most its length beyond)
                    for d in 0..3 {
                        let x = rbc.transforms[i * 12 + 4 * d + 3] as f64;
                        assert!(x > -6e-5 && x < edge + 6e-5, "red cell far outside its tile: {x}");
                    }
                    speed[si] += v;
                    nsp[si] += 1;
                }
            }
        }
    }
    assert!(tiles_with >= 9, "peritubular capillaries in {tiles_with} of 18 cortex tiles");
    assert!(caps > 100 && rbcs > caps, "capillary pieces {caps}, red cells {rbcs}");
    let (vf, vm) = (speed[0] / nsp[0] as f64, speed[1] / nsp[1] as f64);
    assert!(vm > 1.08 * vf, "male cortical capillary flow is faster (higher perfusion per volume): {vm} vs {vf}");
}

#[test]
fn glomerular_motion_matches_python() {
    use body_core::gen::{kidney_l4::trajectory::{plan,STEPS},kidney_tissue::{KPar,Tissue,L4_ID}};
    if packages().is_none(){eprintln!("SKIP missing packages");return;}
    let root=repo().join("generators").join(L4_ID);
    let spec=GenSpec::parse(&std::fs::read_to_string(root.join("generator.json")).unwrap()).unwrap();
    let par=KPar::from_spec(&spec).unwrap();
    let cases:Vec<Value>=serde_json::from_str(include_str!("renal_motion.json")).unwrap();
    assert_eq!(cases.len(),4);
    for c in cases {
        let subject=c["subject"].as_str().unwrap();
        let sid=c["sid"].as_str().unwrap();
        let fields=load_kidney(subject,sid).unwrap();
        let body=FieldBody::new(&fields);
        let tis=Tissue::new(&par,&body,0,sid);
        let ijk:[i64;3]=serde_json::from_value(c["key"].clone()).unwrap();
        let n=tis.nephron(ijk[0],ijk[1],ijk[2]).unwrap();
        let origin=n.c;
        let mut raw=Vec::new();
        let mut clocks=Vec::new();
        let mut count=0usize;
        let loops=tis.loops(&n);
        let stems=tis.arterioles(&n);
        let schedule=plan(n.seed,&loops,&stems,7.5e-6).expect("complete tuft");
        assert_eq!(serde_json::json!(schedule.order),c["order"]);
        assert_eq!(serde_json::json!(schedule.gap),c["gap"]);
        let period=loops.len()*schedule.gap;
        let mut bins=vec![0;period];
        let mut ids=schedule.order.clone();
        ids.sort_unstable();
        assert_eq!(ids,(0..loops.len()).collect::<Vec<_>>());
        for (launch,&id) in schedule.order.iter().enumerate() {
            let route=&schedule.paths[id];
            let knots=&route.knots;
            assert_eq!(knots.len(),STEPS+1);
            for (a,b) in [(knots[0].p,stems[0].1.last().unwrap()),(knots[STEPS].p,stems[1].1.last().unwrap())] {
                for j in 0..3 { assert!((a[j]-b[j]).abs()<1e-12); }
            }
            for span in 0..STEPS {
                let [phase,speed,w]=schedule.params(launch,span).map(|x|x as f32);
                assert_eq!(phase.fract(),schedule.phase as f32);
                assert_eq!(phase as usize,(launch*schedule.gap+span)%period);
                assert_eq!(w,-(period as f32));
                assert!(speed>0.);
                bins[phase as usize]+=1;
                for x in [phase,speed,w]{clocks.extend(x.to_le_bytes());}
            }
            for pair in knots.windows(2) {
                for knot in pair {
                    for i in 0..3 {raw.extend(((knot.p[i]-origin[i]) as f32).to_le_bytes());}
                    for d in knot.tangent {raw.extend((d as f32).to_le_bytes());}
                }
                for k in pair {raw.extend((k.diameter as f32).to_le_bytes());}
                count+=1;
            }
        }
        assert!(bins.iter().all(|&n|n==STEPS/schedule.gap));
        // Check actual owner tiles after the viewer budget, not just the ideal plan.
        // Include both sides of tile crossings even when the ends are outside the tuft.
        let templates=load_templates(&root,&spec);
        let gen=registry(&spec.id).unwrap()(&GenInit{spec:&spec,templates:&templates,structure_id:sid,shared:None}).unwrap();
        let edge=spec.tile_edge_m;
        let mut expected=std::collections::BTreeMap::new();
        for (launch,&id) in schedule.order.iter().enumerate() {
            for (span,pair) in schedule.paths[id].knots.windows(2).enumerate() {
                let tile=pair[0].p.map(|x|(x/edge).floor() as i64);
                let rel=|p:[f64;3]| std::array::from_fn::<_,3,_>(|j|(p[j]-tile[j] as f64*edge) as f32);
                let prm=schedule.params(launch,span).map(|x|x as f32);
                expected.entry(tile).or_insert_with(Vec::new).push((rel(pair[0].p),rel(pair[1].p),prm));
            }
        }
        let mut hits=0;
        assert!(expected.len()>1);
        for (tile,want) in expected {
            let mut batches=gen.generate(&body,tile);
            enforce_budget(&mut batches,spec.budget.max_instances,spec.budget.max_bytes);
            let cells=batches.iter().find(|b|!b.rbc_path.is_empty()).unwrap();
            for (a,b,prm) in want {
                let matches=(0..cells.count).filter(|&i|{
                    let m=&cells.transforms[12*i..];
                    [m[3],m[7],m[11]]==a && cells.rbc_path[i][..3]==b && cells.params[4*i+1..4*i+4]==prm
                }).count();
                assert_eq!(matches,1,"{subject} {sid} lost or duplicated gate {prm:?} in {tile:?}");
                hits+=matches;
            }
        }
        assert_eq!(hits,count);
        assert_eq!(count,c["count"].as_u64().unwrap() as usize);
        assert_eq!(body_core::sha256::sha256_hex(&raw),c["sha256"].as_str().unwrap(),"{subject} {sid}");
        assert_eq!(body_core::sha256::sha256_hex(&clocks),c["clock_sha256"].as_str().unwrap(),"{subject} {sid} clocks");
    }
}

fn check_glomerular_gpu(b: &body_core::gen::batch::Batch, templates: &HashMap<String,TemplateData>, tile:[i64;3]) {
    use body_core::gen::output::{TileOut,INST_STRIDE};
    assert_eq!(b.count,b.rbc_path.len());
    let tile_out=TileOut::from_batches(0,tile,vec![b.clone()],templates,0.);
    let packed=&tile_out.parts[0].inst;
    assert_eq!(packed.len(),b.count*INST_STRIDE);
    let mut previous:Option<&[f32]>=None;
    let mut joins=0;
    for (i,row) in packed.chunks_exact(INST_STRIDE).enumerate() {
        assert!(row[14]>0. && row[15]<0.);
        assert_eq!(&row[16..18],&[0.04,0.]);
        assert!(row[18]<0. && row[19]<0.);
        for j in 0..3 {
            assert_eq!(row[4*j+3],b.transforms[i*12+4*j+3]);
            for k in 0..3 {assert_eq!(row[4*j+k],b.rbc_path[i][k*3+j]);}
        }
        if let Some(prev)=previous {
            if prev[14..16]==row[14..16] && (prev[13]+1.) % -prev[15] == row[13] {
                // Consecutive gates share one knot including period wrap.
                for j in 0..3 {
                    assert_eq!(prev[4*j],row[4*j+3],"position gap");
                    assert_eq!(prev[4*j+2],row[4*j+1],"direction jump");
                }
                assert_eq!(prev[19],row[18],"diameter jump");
                joins+=1;
            }
        }
        previous=Some(row);
    }
    assert!(joins>0);
    let selected=b.select(&(0..b.count).map(|i|i%2==0).collect::<Vec<_>>());
    assert!(selected.rbc_path.iter().eq(b.rbc_path.iter().step_by(2)));
    eprintln!("renal GPU {tile:?}: {} slots, {joins} shared knots",b.count);
}

#[test]
fn filtrate_paths_match_python() {
    use body_core::gen::{kidney_l4::filtrate,kidney_tissue::{KPar,Tissue,L4_ID}};
    if packages().is_none() { eprintln!("SKIP missing packages"); return; }
    let root=repo().join("generators").join(L4_ID);
    let spec=GenSpec::parse(&std::fs::read_to_string(root.join("generator.json")).unwrap()).unwrap();
    let par=KPar::from_spec(&spec).unwrap();
    let templates=load_templates(&root,&spec);
    let cases:Vec<Value>=serde_json::from_str(include_str!("renal_water.json")).unwrap();
    let mut sides=std::collections::HashSet::new();
    for c in &cases {
        let subject=c["subject"].as_str().unwrap();
        let sid=c["sid"].as_str().unwrap();
        let fields=load_kidney(subject,sid).unwrap();
        let body=FieldBody::new(&fields);
        let tis=Tissue::new(&par,&body,0,sid);
        let [i,j,k]:[i64;3]=serde_json::from_value(c["key"].clone()).unwrap();
        let n=tis.nephron(i,j,k).unwrap();
        let mut bytes=vec![];
        let mut owners=std::collections::BTreeMap::new();
        let edge=spec.tile_edge_m;
        filtrate::traces(&n,&par,|a,b,t,u,hz| {
            assert!(t<u && hz>0.);
            let tile=a.map(|x|(x/edge).floor() as i64);
            let local=|p:[f64;3]| std::array::from_fn::<_,3,_>(|d|(p[d]-tile[d] as f64*edge) as f32);
            owners.entry(tile).or_insert_with(Vec::new).push((local(a),local(b),t as f32,u as f32,hz as f32));
            for v in [a,b] {
                for j in 0..3 {bytes.extend(((v[j]-n.c[j]) as f32).to_le_bytes());}
            }
            for v in [t,u,hz]{bytes.extend((v as f32).to_le_bytes());}
        });
        let count=c["count"].as_u64().unwrap() as usize;
        assert_eq!(bytes.len(),count*36);
        assert_eq!(body_core::sha256::sha256_hex(&bytes),c["sha256"].as_str().unwrap(),"{subject} {sid}");
        let gen=registry(&spec.id).unwrap()(&GenInit{spec:&spec,templates:&templates,structure_id:sid,shared:None}).unwrap();
        let mut hits=0;
        for (tile,want) in owners {
            let mut batches=gen.generate(&body,tile);
            enforce_budget(&mut batches,spec.budget.max_instances,spec.budget.max_bytes);
            let b=batches.iter().find(|b|b.kind.as_deref()==Some("filtrate_trace")).unwrap();
            assert!(b.o2_coord.is_empty() && b.drug_xi.is_empty());
            for (a,end,start,stop,hz) in want {
                let found=(0..b.count).filter(|&i| b.points[8*i..8*i+3]==a &&
                    b.points[8*i+4..8*i+7]==end && b.params[4*i..4*i+4]==[-42.,start,stop,hz]).count();
                assert_eq!(found,1,"{subject} {sid} lost or duplicated water trace at {tile:?}");
                hits+=found;
            }
            let (verts,_)=body_core::gen::geom::expand_tubes(b);
            assert!(!verts.is_empty());
            let stride=verts.len()/b.count/2;
            for i in 0..b.count {
                for j in 0..2 {
                    let off=(2*i+j)*stride;
                    assert_eq!(&verts[off+6..off+10],&[-42.,-1.,b.params[4*i+1+j],b.params[4*i+3]]);
                }
            }
        }
        assert_eq!(hits,count);
        sides.insert((subject,sid));
    }
    assert_eq!(sides.len(),4);
}
