//! Compile only the tissue parent keys. No runtime registry download or
//! embedding of the full recipes in the WASM. Fail on duplicate identities.
use std::{collections::BTreeMap, env, fs, path::PathBuf};

fn main() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../generators");
    println!("cargo:rerun-if-changed={}", root.display());
    let mut registry = BTreeMap::new();
    for entry in fs::read_dir(root).unwrap() {
        let file = entry.unwrap().path().join("generator.json");
        if !file.is_file() {
            continue;
        }
        let doc: serde_json::Value = serde_json::from_slice(&fs::read(&file).unwrap()).unwrap();
        if !matches!(doc["level"].as_u64(), Some(4 | 5)) {
            continue;
        }
        let id = doc["id"].as_str().unwrap().to_owned();
        let version = u32::try_from(doc["version"].as_u64().unwrap()).unwrap();
        let mut structures: Vec<String> =
            serde_json::from_value(doc["applies_to"]["structure_ids"].clone()).unwrap();
        structures.sort();
        structures.dedup();
        assert!(!structures.is_empty() && version > 0, "{id}");
        assert!(registry.insert(id, (version, structures)).is_none());
    }
    assert!(!registry.is_empty());
    let mut code = String::from("match generator {\n");
    for (id, (version, structures)) in registry {
        code.push_str(&format!("{id:?} => Some(({version}, &{structures:?})),\n"));
    }
    code.push_str("_ => None,\n}\n");
    fs::write(PathBuf::from(env::var_os("OUT_DIR").unwrap()).join("tissue_parents.rs"), code)
        .unwrap();
}
