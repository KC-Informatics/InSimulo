//! Exact-port tests: Rust must reproduce the Python references bit for bit. Test data is written by
//! `engine/testdata/make_testdata.py` (hex bit patterns, so no float parsing is involved).
use body_core::field::Field;
use body_core::genseed;
use body_core::kcmath;
use serde_json::Value;
use std::path::PathBuf;

fn td() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../testdata")
}
fn load(name: &str) -> Value {
    serde_json::from_str(&std::fs::read_to_string(td().join(name)).unwrap()).unwrap()
}
fn u64h(v: &Value) -> u64 {
    u64::from_str_radix(v.as_str().unwrap().trim_start_matches("0x"), 16).unwrap()
}
fn f(v: &Value) -> f64 {
    f64::from_bits(u64h(v))
}
fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
}

#[test]
fn genseed_1000_random_cells() {
    let d = load("genseed_cells.json");
    assert_eq!(genseed::splitmix64(0), u64h(&d["splitmix64_0"]));
    assert_eq!(genseed::fnv1a64("heart"), u64h(&d["fnv1a64_heart"]));
    for p in d["fnv1a64"].as_array().unwrap() {
        assert_eq!(genseed::fnv1a64(p[0].as_str().unwrap()), u64h(&p[1]));
    }
    let cells = d["cells"].as_array().unwrap();
    assert_eq!(cells.len(), 1000);
    let mut neg = 0;
    let mut big = 0;
    for c in cells {
        let gs = c["global_seed"].as_i64().unwrap_or_else(|| c["global_seed"].as_u64().unwrap() as i64);
        let (i, j, k) = (c["i"].as_i64().unwrap(), c["j"].as_i64().unwrap(), c["k"].as_i64().unwrap());
        neg += (i < 0 || j < 0 || k < 0) as i32;
        big += (i.unsigned_abs() >= (1 << 40)) as i32;
        let seed = genseed::cell_seed(gs, c["generator_id"].as_str().unwrap(), c["structure_id"].as_str().unwrap(), c["lattice"].as_i64().unwrap(), i, j, k);
        assert_eq!(seed, u64h(&c["seed"]), "cell {c}");
        // the precomputed lattice seed must agree too
        let ls = genseed::LatticeSeed::new(gs, c["generator_id"].as_str().unwrap(), c["structure_id"].as_str().unwrap(), c["lattice"].as_i64().unwrap());
        assert_eq!(ls.cell(i, j, k), seed);
        for (m, e) in [0u64, 1, 2, 5, 1000].iter().zip(c["streams"].as_array().unwrap()) {
            assert_eq!(genseed::stream(seed, *m), u64h(e));
        }
        for (m, e) in [0u64, 3, 9].iter().zip(c["uniforms"].as_array().unwrap()) {
            assert!(same(genseed::uniform(seed, *m), f(e)));
        }
    }
    assert!(neg > 300 && big > 150, "test set must contain negative and 2^40 addresses ({neg}, {big})");
}

fn check<F: Fn(&[f64]) -> Vec<f64>>(d: &Value, key: &str, nin: usize, g: F) {
    let rows = d[key].as_array().unwrap();
    assert_eq!(rows.len(), 10000, "{key}");
    let mut bad = 0;
    for r in rows {
        let inp: Vec<f64> = r.as_array().unwrap()[..nin].iter().map(f).collect();
        let exp: Vec<f64> = r.as_array().unwrap()[nin..].iter().map(f).collect();
        let got = g(&inp);
        if got.len() != exp.len() || got.iter().zip(&exp).any(|(a, b)| !same(*a, *b)) {
            bad += 1;
            if bad < 4 {
                eprintln!("{key}: input {:?} got {:?} expected {:?}", inp, got, exp);
            }
        }
    }
    assert_eq!(bad, 0, "{key}: {bad} of 10000 differ");
}

#[test]
fn kcmath_constants_and_tables() {
    let d = load("kcmath_vectors.json");
    let c = &d["consts"];
    assert!(same(kcmath::PI, f(&c["PI"])) && same(kcmath::PI_2, f(&c["PI_2"])) && same(kcmath::PI_4, f(&c["PI_4"])));
    assert!(same(kcmath::TWO_OVER_PI, f(&c["TWO_OVER_PI"])) && same(kcmath::P1, f(&c["_P1"])) && same(kcmath::P2, f(&c["_P2"])) && same(kcmath::P3, f(&c["_P3"])));
    assert!(same(kcmath::LN2_HI, f(&c["LN2_HI"])) && same(kcmath::LN2_LO, f(&c["LN2_LO"])) && same(kcmath::LN2, f(&c["LN2"])));
    assert!(same(kcmath::INV_LN2, f(&c["INV_LN2"])) && same(kcmath::TAN_PI_8, f(&c["TAN_PI_8"])));
    let t = kcmath::tables();
    let tb = &d["tables"];
    for (name, mine) in [("_SIN", &t.sin[..]), ("_COS", &t.cos[..]), ("_EXP", &t.exp[..]), ("_ATAN", &t.atan[..]), ("_LOG", &t.log[..])] {
        let py = tb[name].as_array().unwrap();
        assert_eq!(py.len(), mine.len(), "{name}");
        for (a, b) in mine.iter().zip(py) {
            assert!(same(*a, f(b)), "table {name}: {:e} vs {:e}", a, f(b));
        }
    }
}

#[test]
fn kcmath_10000_inputs_per_function_bit_identical() {
    let d = load("kcmath_vectors.json");
    check(&d, "sin", 1, |v| vec![kcmath::sin(v[0])]);
    check(&d, "cos", 1, |v| vec![kcmath::cos(v[0])]);
    check(&d, "sincos", 1, |v| {
        let (s, c) = kcmath::sincos(v[0]);
        vec![s, c]
    });
    check(&d, "atan2", 2, |v| vec![kcmath::atan2(v[0], v[1])]);
    check(&d, "atan", 1, |v| vec![kcmath::atan(v[0])]);
    check(&d, "exp", 1, |v| vec![kcmath::exp(v[0])]);
    check(&d, "log", 1, |v| vec![kcmath::log(v[0])]);
    check(&d, "gauss_pair", 2, |v| {
        let (a, b) = kcmath::gauss_pair(v[0], v[1]);
        vec![a, b]
    });
}

fn field_check(folder: &std::path::Path, name: &str, pts: &[Value], expect: &[Value]) -> usize {
    let hdr = std::fs::read_to_string(folder.join(format!("{name}.json"))).unwrap();
    let file: Value = serde_json::from_str(&hdr).unwrap();
    let bytes = std::fs::read(folder.join(file["file"].as_str().unwrap())).unwrap();
    let fld = Field::from_parts(&hdr, &bytes).unwrap();
    let nc = fld.components();
    let mut nan = 0;
    for (p, e) in pts.iter().zip(expect) {
        let p = [f(&p[0]), f(&p[1]), f(&p[2])];
        let got = fld.sample(p);
        let e = e.as_array().unwrap();
        assert_eq!(e.len(), nc);
        for c in 0..nc {
            assert!(same(got[c], f(&e[c])), "{name} at {:?}: got {:e} expected {:e}", p, got[c], f(&e[c]));
        }
        nan += got[0].is_nan() as usize;
    }
    nan
}

#[test]
fn field_sampler_matches_python_small_fixture() {
    let d = load("field_samples.json");
    let s = &d["small"];
    let pts = s["points"].as_array().unwrap();
    assert_eq!(pts.len(), 2000);
    let folder = td().join(s["folder"].as_str().unwrap());
    let n1 = field_check(&folder, "wall_depth", pts, s["wall_depth"].as_array().unwrap());
    let n3 = field_check(&folder, "fibre_dir", pts, s["fibre_dir"].as_array().unwrap());
    assert!(n1 > 100 && n3 > 100, "fixture must exercise NaN / outside points ({n1}, {n3})");
    assert_eq!(n1 as i64, s["wall_depth_nan"].as_i64().unwrap());
}

#[test]
fn field_sampler_matches_python_real_female_ref() {
    let d = load("field_samples.json");
    let Some(s) = d.get("female_ref") else {
        eprintln!("SKIPPED: no female_ref entry in field_samples.json");
        return;
    };
    let folder = PathBuf::from("./packages").join(s["folder"].as_str().unwrap());
    let folder = if folder.exists() { folder } else { PathBuf::from("./packages").join(s["folder"].as_str().unwrap()) };
    if !folder.exists() {
        eprintln!("SKIPPED: packages folder not found: {}", folder.display());
        return;
    }
    let pts = s["points"].as_array().unwrap();
    assert_eq!(pts.len(), 2000);
    let n1 = field_check(&folder, "wall_depth", pts, s["wall_depth"].as_array().unwrap());
    let n3 = field_check(&folder, "fibre_dir", pts, s["fibre_dir"].as_array().unwrap());
    eprintln!("real female_ref fields: 2000 points bit-identical ({n1} NaN wall_depth, {n3} NaN fibre_dir)");
}
