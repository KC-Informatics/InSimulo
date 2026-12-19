//! Set KC_BODY_PACKAGES to the packages directory and run this test with --ignored.
//! No camera cuts. Compare the actual ring vertices, not just the nominal recipe dimensions.
use body_core::{
    field::Field,
    gen::{batch::enforce_budget, geom, recipe, spec::GenSpec, BodyQuery, FieldBody, GenInit},
};
use std::{collections::HashMap, fs, path::Path};
type P = [f64; 3];
type Tile = [i64; 3];
fn dist(a: P, b: P) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}
fn cube(mid: Tile, n: i64) -> impl Iterator<Item = Tile> {
    (-n..=n).flat_map(move |x| (-n..=n).flat_map(move |y| (-n..=n).map(move |z| [mid[0] + x, mid[1] + y, mid[2] + z])))
}
struct Piece {
    start: P,
    end: P,
    first: Vec<P>,
    last: Vec<P>,
    xi: [f32; 2],
    radius: f32,
}
fn test_grid(root: &Path, subject: &str, id: &str, lvl: usize) {
    let packages = std::env::var_os("KC_BODY_PACKAGES").expect("set KC_BODY_PACKAGES");
    let dir = Path::new(&packages).join(subject).join("muscular").join(id).join("fields");
    let fields: HashMap<_, _> = ["signed_distance", "tissue_axis", "tissue_axis0"]
        .into_iter()
        .map(|name| {
            let f = Field::from_parts(
                &fs::read_to_string(dir.join(format!("{name}.json"))).unwrap(),
                &fs::read(dir.join(format!("{name}.bin"))).unwrap(),
            )
            .unwrap();
            (name, f)
        })
        .collect();
    let body = FieldBody::from_refs(fields.iter().map(|(&k, v)| (k, v)).collect(), None, subject == "male_ref");
    let axis = body.field("tissue_axis0", [0.; 3]).unwrap();
    let sdf = &fields["signed_distance"];
    let raw = fs::read_to_string(root.join(format!("generators/tissue.skeletal_muscle.l{lvl}/generator.json")))
        .unwrap();
    let s = GenSpec::parse(&raw).unwrap();
    let generator =
        recipe::make(&GenInit { spec: &s, templates: &HashMap::new(), structure_id: id, shared: None }).unwrap();
    let edge = s.tile_edge_m;
    let owner = |p: P| p.map(|x| (x / edge).floor() as i64);
    // Deepest finite node, first in grid order. One surrounding tile halo for outgoing pieces.
    let k = sdf.data.iter().enumerate().filter(|(_, d)| d.is_finite()).min_by(|a, b| a.1.total_cmp(b.1)).unwrap().0 as i64;
    let [_, ny, nz] = sdf.shape();
    let ijk = [k / (ny * nz), k / nz % ny, k % nz];
    let mid = owner(std::array::from_fn(|i| sdf.origin()[i] + sdf.spacing() * ijk[i] as f64));
    let core = if lvl == 3 { 1 } else { 2 };
    let np = if lvl == 3 { 6 } else { 12 };
    let px = (s.w_show_m * s.w_hide_m).sqrt() / 1280.;
    let mut tiles: HashMap<(Tile, String), Vec<Piece>> = HashMap::new();
    for tile in cube(mid, core + 1) {
        let mut batches = generator.generate(&body, tile);
        assert!(!enforce_budget(&mut batches, s.budget.max_instances, s.budget.max_bytes), "thinning {tile:?}");
        let world = |p: &[f32]| std::array::from_fn(|i| p[i] as f64 + tile[i] as f64 * edge);
        for b in batches.into_iter().filter(|b| b.count > 0) {
            let kind = b.kind.as_ref().unwrap().split('#').last().unwrap().to_string();
            if !matches!(kind.as_str(), "muscle_fascicle" | "skeletal_muscle_fibre") {
                continue;
            }
            assert_eq!(b.tube_caps.len(), b.count);
            let (v, _) = geom::expand_tubes_lod(&b, np, px, true);
            let mut offset = 0;
            for (i, &a) in b.index.iter().enumerate() {
                let a = a as usize;
                let stop = b.index.get(i + 1).map_or(b.points.len() / 4, |&x| x as usize);
                let radius = b.points[a * 4 + 3];
                let sides = geom::tube_sides_for(radius as f64, px, np);
                let free = b.tube_caps[i].count_ones() as usize;
                let stride = geom::VSTRIDE * sides;
                if free == 0 {
                    let ring = |at| v[at..at + stride].chunks_exact(geom::VSTRIDE).map(world).collect::<Vec<P>>();
                    let last = offset + stride * (stop - a - 1);
                    tiles.entry((tile, kind.clone())).or_default().push(Piece {
                        start: world(&b.points[a * 4..]),
                        end: world(&b.points[(stop - 1) * 4..]),
                        first: ring(offset),
                        last: ring(last),
                        xi: [v[offset + 7], v[last + 7]],
                        radius,
                    });
                } else {
                    assert!((0..3).any(|i| (tile[i] - mid[i]).abs() > core), "unexpected boundary in interior");
                }
                offset += stride * (stop - a + free * (sides / 6).max(2));
            }
            assert_eq!(offset, v.len());
        }
    }
    assert!(!tiles.is_empty(), "no fibre geometry: {subject} {id} L{lvl}");
    for m in s.recipe.as_ref().unwrap()["motifs"].as_array().unwrap() {
        if m["kind"] != "fibre" || !m["levels"].as_array().unwrap().contains(&serde_json::json!(lvl)) {
            continue;
        }
        let kind = m["cell_type"].as_str().unwrap().to_owned();
        if !matches!(kind.as_str(), "muscle_fascicle" | "skeletal_muscle_fibre") { continue; }
        let step = edge.min(m["seg_m"].as_f64().unwrap());
        let (mut same, mut cross, mut max_ctr, mut max_ring, mut max_xi, mut gaps) = (0, 0, 0f64, 0f64, 0f64, 0);
        for t in cube(mid, core) {
            for p in tiles.get(&(t, kind.clone())).into_iter().flatten() {
                let next: P = std::array::from_fn(|i| p.start[i] + axis[i] * step);
                let nt = owner(next);
                let mut matches =
                    tiles.get(&(nt, kind.clone())).into_iter().flatten().filter(|q| dist(next, q.start) < 1e-9);
                let q =
                    matches.next().unwrap_or_else(|| panic!("missing next {subject} {id} {kind} {t:?}->{nt:?}"));
                assert!(matches.next().is_none(), "duplicate start");
                if t == nt {
                    same += 1
                } else {
                    cross += 1
                }
                assert_eq!(p.radius, q.radius);
                assert_eq!(p.last.len(), q.first.len());
                let gap = dist(p.end, q.start);
                max_ctr = max_ctr.max(gap);
                let ring = p.last.iter().zip(&q.first).map(|(&a, &b)| dist(a, b)).fold(0., f64::max);
                max_ring = max_ring.max(ring);
                // In metres, 1 nm on the centreline, 10 nm for f32-expanded ring positions.
                if gap > 1e-9 || ring > 1e-8 {
                    gaps += 1
                }
                {
                    assert!(gap < 1e-9 && ring < 1e-8, "open {kind} gap {gap} ring {ring}");
                    if lvl == 4 {
                        assert!(p.xi[1] <= -2. && q.xi[0] <= -2.);
                        let d = (p.xi[1] - q.xi[0]) as f64;
                        let err = (d - 1024. * (d / 1024.).round()).abs();
                        assert!(err < 2e-4, "stripe phase {err}");
                        max_xi = max_xi.max(err);
                    }
                }
            }
        }
        println!(
            "GRID {subject} {id} {kind} {same} {cross} {gaps} {:.6} {:.6} {max_xi:.8} {mid:?}",
            max_ctr * 1e6,
            max_ring * 1e6
        );
        assert!(cross > 0, "empty sample {subject} {id} {kind}");
    }
}
#[test]
#[ignore = "needs both subjects' external field grids"]
fn joins() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
    for sub in ["female_ref", "male_ref"] {
        for id in ["vastus_lateralis_l", "vastus_lateralis_r", "gluteus_medius_l", "gluteus_medius_r"] {
            for lvl in [3, 4] {
                test_grid(&root, sub, id, lvl)
            }
        }
    }
}
