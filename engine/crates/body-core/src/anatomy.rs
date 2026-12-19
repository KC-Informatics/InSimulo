//! The anatomy data model: `index.json` parsed into a flat, parents-first node list with layer, colour and search.

use crate::math::{v3, V3};
use serde::Deserialize;
use std::collections::HashMap;

#[derive(Deserialize, Clone, Debug)]
pub struct LodInfo {
    pub file: String,
    pub triangles: u64,
    pub max_error_m: f64,
    /// where this LOD lives in `lods.bin` (absent in packages without a lodpack: fall back to the .glb file)
    #[serde(default)]
    pub pack: Option<PackInfo>,
}

#[derive(Deserialize, Clone, Copy, Debug, PartialEq)]
pub struct PackInfo {
    pub offset: u64,
    pub vertices: u64,
    pub triangles: u64,
}

/// Top-level `lodpack` of index.json.
#[derive(Deserialize, Clone, Debug, PartialEq)]
pub struct LodPack {
    pub file: String,
    pub bytes: u64,
    #[serde(default)]
    pub part_b_offset: u64,
}

#[derive(Deserialize, Clone, Debug)]
pub struct BaseInfo {
    pub offset: u64,
    pub vertices: u64,
    pub triangles: u64,
    pub lod: usize,
}

#[derive(Deserialize, Clone, Debug, Default)]
pub struct Person {
    #[serde(default)]
    pub sex: Option<String>,
    #[serde(default)]
    pub height_m: Option<f64>,
    #[serde(default)]
    pub mass_kg: Option<f64>,
    #[serde(default)]
    pub age_years: Option<f64>,
}

#[derive(Deserialize, Clone, Debug)]
struct RawNode {
    id: String,
    #[serde(default)]
    name: String,
    #[serde(default)]
    parent: Option<String>,
    #[serde(default)]
    children: Vec<String>,
    #[serde(default)]
    system: Option<String>,
    #[serde(default)]
    side: Option<String>,
    #[serde(default)]
    ontology: HashMap<String, String>,
    #[serde(default)]
    tier: Option<String>,
    #[serde(default)]
    center: Option<[f64; 3]>,
    #[serde(default)]
    radius: Option<f64>,
    #[serde(default)]
    bbox: Option<[[f64; 3]; 2]>,
    #[serde(default)]
    pkg: Option<String>,
    #[serde(default)]
    lods: Vec<LodInfo>,
    #[serde(default)]
    open: Option<bool>,
    #[serde(default)]
    volume_m3: Option<f64>,
    #[serde(default)]
    base: Option<BaseInfo>,
}

#[derive(Deserialize, Debug)]
struct RawIndex {
    #[serde(default)]
    subject: String,
    #[serde(default)]
    body_box: Option<[[f64; 3]; 2]>,
    #[serde(default)]
    person: Person,
    #[serde(default)]
    lodpack: Option<LodPack>,
    nodes: Vec<RawNode>,
}

/// Body-system layer groups the UI toggles.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum Layer {
    Skin = 0,
    Muscles = 1,
    Skeleton = 2,
    Heart = 3,
    Lymph = 4,
    Nerves = 5,
    Organs = 6,
}
pub const LAYER_COUNT: usize = 7;
pub const LAYER_NAMES: [&str; LAYER_COUNT] = ["Skin", "Muscles", "Skeleton", "Heart & vessels", "Lymph", "Nerves & brain", "Organs"];
pub const LAYER_KEYS: [&str; LAYER_COUNT] = ["S", "M", "K", "V", "L", "N", "O"];

pub fn layer_of_system(s: &str) -> Layer {
    match s {
        "integumentary" | "body" | "skin" => Layer::Skin,
        "muscular" => Layer::Muscles,
        "skeletal" => Layer::Skeleton,
        "cardiovascular" => Layer::Heart,
        "lymphatic" | "immune" => Layer::Lymph,
        "nervous" => Layer::Nerves,
        _ => Layer::Organs,
    }
}

/// Base colour per system, sRGB 0..1. Atlas-style: soft, distinguishable, not garish.
pub fn system_colour(s: &str) -> [f32; 3] {
    let c = match s {
        "integumentary" | "body" | "skin" => (0.86, 0.69, 0.60),
        "muscular" => (0.72, 0.27, 0.25),
        "skeletal" => (0.92, 0.88, 0.76),
        "cardiovascular" => (0.80, 0.12, 0.18),
        "lymphatic" | "immune" => (0.55, 0.78, 0.44),
        "nervous" => (0.95, 0.80, 0.36),
        "respiratory" => (0.55, 0.72, 0.92),
        "digestive" => (0.86, 0.55, 0.32),
        "urinary" => (0.70, 0.55, 0.85),
        "reproductive" => (0.90, 0.52, 0.68),
        "endocrine" => (0.42, 0.80, 0.78),
        "sensory" => (0.60, 0.62, 0.90),
        _ => (0.72, 0.74, 0.78),
    };
    [c.0, c.1, c.2]
}

pub fn srgb_to_linear(c: f32) -> f32 {
    if c <= 0.04045 {
        c / 12.92
    } else {
        ((c + 0.055) / 1.055).powf(2.4)
    }
}

fn hash_str(s: &str) -> u32 {
    let mut h: u32 = 2166136261;
    for b in s.bytes() {
        h ^= b as u32;
        h = h.wrapping_mul(16777619);
    }
    h ^ (h >> 15)
}

/// Per-structure colour: the system colour with a deterministic ±8 % brightness and a small hue shift from the id.
pub fn node_colour(id: &str, system: &str) -> [f32; 3] {
    let b = system_colour(system);
    let h = hash_str(id);
    let u = ((h & 0xff) as f32 / 255.0) - 0.5;
    let w = (((h >> 8) & 0xff) as f32 / 255.0) - 0.5;
    let br = 1.0 + 0.16 * u;
    let mut c = [b[0] * br + 0.05 * w, b[1] * br, b[2] * br - 0.05 * w];
    for x in c.iter_mut() {
        *x = srgb_to_linear(x.clamp(0.02, 1.0));
    }
    c
}

pub const MAT_PLAIN: u8 = 0;
pub const MAT_SKIN: u8 = 1;
pub const MAT_AREOLA: u8 = 2;
pub const MAT_IRIS: u8 = 3;
pub const MAT_SCLERA: u8 = 4;
/// transparent eye media (cornea, aqueous, lens, vitreous, conjunctiva): drawn as faint glass so the iris and sclera show through
pub const MAT_CLEAR: u8 = 5;
pub const MAT_PUPIL: u8 = 6;
/// pigmented uvea behind the iris root (ciliary body, processes, muscle): dark brown, not black, so where the atlas
/// shows a sliver of it between the iris edge and the limbus it reads as the iris root in shadow
pub const MAT_UVEA: u8 = 7;
/// the limbus (corneo-scleral junction): sclera that thins into the clear cornea, a little greyer than the sclera
pub const MAT_LIMBUS: u8 = 8;

/// Which structures take their colour from the appearance choice (skin tone, iris colour) instead of the system colour.
/// MAT_SKIN is not decided here: the viewer gives it to the biggest skin-layer mesh.
pub fn material_of(id: &str) -> u8 {
    if id.starts_with("areola_l") || id.starts_with("areola_r") || id.starts_with("areolar_tubercles_") || id.starts_with("nipple_") {
        MAT_AREOLA
    } else if id == "iris_l" || id == "iris_r" {
        MAT_IRIS
    } else if id == "sclera_l" || id == "sclera_r" {
        MAT_SCLERA
    } else if id == "pupil_l" || id == "pupil_r" {
        MAT_PUPIL
    } else if id.starts_with("corneo_scleral_junction_") && (id.ends_with("_l") || id.ends_with("_r")) {
        MAT_LIMBUS
    } else if ["trabecular_meshwork_", "schlemms_canal_"].iter().any(|p| id.starts_with(p)) && (id.ends_with("_l") || id.ends_with("_r")) {
        MAT_SCLERA
    } else if ["ciliary_body_", "ciliary_processes_", "ciliary_muscle_"].iter().any(|p| id.starts_with(p)) && (id.ends_with("_l") || id.ends_with("_r")) {
        MAT_UVEA
    } else if ["cornea_", "aqueous_humor_", "lens_", "vitreous_humor_", "bulbar_conjunctiva_", "palpebral_conjunctiva_of_", "suspensory_ligament_of_lens_"].iter().any(|p| id.starts_with(p)) && (id.ends_with("_l") || id.ends_with("_r")) {
        MAT_CLEAR
    } else {
        MAT_PLAIN
    }
}

#[derive(Clone, Debug)]
pub struct Node {
    pub id: String,
    pub name: String,
    pub parent: Option<usize>,
    pub children: Vec<usize>,
    pub system: String,
    pub layer: Layer,
    pub side: Option<String>,
    pub ontology: Vec<(String, String)>,
    pub tier: Option<String>,
    pub center: V3,
    pub radius: f64,
    pub bmin: V3,
    pub bmax: V3,
    pub pkg: Option<String>,
    pub lods: Vec<LodInfo>,
    pub open: bool,
    pub volume_m3: Option<f64>,
    pub base: Option<BaseInfo>,
    pub colour: [f32; 3],
    /// appearance material (see `material_of`): 0 plain, 2 areola/nipple, 3 iris, 4 sclera, 5 clear eye media, 6 pupil,
    /// 7 uvea (ciliary body), 8 limbus (colour follows the chosen tone / iris where it applies)
    pub material: u8,
    pub depth: u32,
    /// a node with a mesh of its own
    pub is_mesh: bool,
    name_lc: String,
}

impl Node {
    pub fn extent(&self) -> V3 {
        self.bmax - self.bmin
    }
    pub fn diameter(&self) -> f64 {
        self.radius * 2.0
    }
    /// Smallest box dimension, a stand-in for "how thick" the structure is.
    pub fn min_dim(&self) -> f64 {
        let e = self.extent();
        e.x.min(e.y).min(e.z)
    }
    pub fn max_dim(&self) -> f64 {
        let e = self.extent();
        e.x.max(e.y).max(e.z)
    }
}

pub struct Anatomy {
    pub subject: String,
    pub nodes: Vec<Node>,
    pub by_id: HashMap<String, usize>,
    pub body_min: V3,
    pub body_max: V3,
    pub person: Person,
    pub roots: Vec<usize>,
    /// `lods.bin` description when the subject has one (E3 range streaming)
    pub lodpack: Option<LodPack>,
}

/// Unknown (NaN -> negative) LOD errors take the next coarser LOD's error (an over-estimate, so we never show a LOD that is
/// too coarse); for the coarsest, twice the next finer error, or 0.5 % of the node's size when that is 0.
pub fn repair_lod_errors(lods: &[LodInfo], size: V3) -> Vec<LodInfo> {
    let mut v: Vec<LodInfo> = lods.to_vec();
    let diag = (size.x * size.x + size.y * size.y + size.z * size.z).sqrt();
    for i in (0..v.len()).rev() {
        if !(v[i].max_error_m >= 0.0) {
            v[i].max_error_m = if i + 1 < v.len() {
                v[i + 1].max_error_m
            } else if i > 0 && v[i - 1].max_error_m > 0.0 {
                v[i - 1].max_error_m * 2.0
            } else {
                diag * 0.005
            };
        }
    }
    v
}

impl Anatomy {
    pub fn parse(json: &str) -> Result<Anatomy, String> {
        // Data quirk: the pipeline writes bare `NaN` for an unmeasured LOD error (not valid JSON). Read it as -1 and repair it
        // below so the screen-space-error rule stays conservative.
        let fixed;
        let json = if json.contains("NaN") {
            fixed = json.replace(":NaN", ":-1.0");
            fixed.as_str()
        } else {
            json
        };
        let raw: RawIndex = serde_json::from_str(json).map_err(|e| format!("index.json: {e}"))?;
        let mut by_id = HashMap::new();
        for (i, n) in raw.nodes.iter().enumerate() {
            by_id.insert(n.id.clone(), i);
        }
        let mut nodes: Vec<Node> = Vec::with_capacity(raw.nodes.len());
        let (mut bmin, mut bmax) = (v3(f64::MAX, f64::MAX, f64::MAX), v3(f64::MIN, f64::MIN, f64::MIN));
        for (i, n) in raw.nodes.iter().enumerate() {
            let parent = n.parent.as_ref().and_then(|p| by_id.get(p).copied()).filter(|&p| p != i);
            let (lo, hi) = match n.bbox {
                Some(b) => (v3(b[0][0], b[0][1], b[0][2]), v3(b[1][0], b[1][1], b[1][2])),
                None => (v3(0.0, 0.0, 0.0), v3(0.0, 0.0, 0.0)),
            };
            let center = n.center.map(|c| v3(c[0], c[1], c[2])).unwrap_or((lo + hi) * 0.5);
            let radius = n.radius.unwrap_or_else(|| (hi - lo).len() * 0.5);
            let system = n.system.clone().unwrap_or_else(|| "other".into());
            let name = if n.name.is_empty() { n.id.replace('_', " ") } else { n.name.clone() };
            let depth = parent.map(|p| nodes.get(p).map(|q| q.depth + 1).unwrap_or(1)).unwrap_or(0);
            if n.pkg.is_some() || n.bbox.is_some() {
                bmin = v3(bmin.x.min(lo.x), bmin.y.min(lo.y), bmin.z.min(lo.z));
                bmax = v3(bmax.x.max(hi.x), bmax.y.max(hi.y), bmax.z.max(hi.z));
            }
            nodes.push(Node {
                id: n.id.clone(),
                name_lc: name.to_lowercase(),
                name,
                parent,
                children: n.children.iter().filter_map(|c| by_id.get(c).copied()).collect(),
                layer: layer_of_system(&system),
                colour: node_colour(&n.id, &system),
                material: material_of(&n.id),
                system,
                side: n.side.clone(),
                ontology: {
                    let mut o: Vec<_> = n.ontology.iter().map(|(k, v)| (k.clone(), v.clone())).collect();
                    o.sort();
                    o
                },
                tier: n.tier.clone(),
                center,
                radius,
                bmin: lo,
                bmax: hi,
                is_mesh: n.pkg.is_some() && !n.lods.is_empty(),
                pkg: n.pkg.clone(),
                lods: repair_lod_errors(&n.lods, hi - lo),
                open: n.open.unwrap_or(true),
                volume_m3: n.volume_m3,
                base: n.base.clone(),
                depth,
            });
        }
        // children lists may be missing in sparse data: derive from parents
        for i in 0..nodes.len() {
            if let Some(p) = nodes[i].parent {
                if !nodes[p].children.contains(&i) {
                    nodes[p].children.push(i);
                }
            }
        }
        let roots: Vec<usize> = (0..nodes.len()).filter(|&i| nodes[i].parent.is_none()).collect();
        let (body_min, body_max) = match raw.body_box {
            Some(b) => (v3(b[0][0], b[0][1], b[0][2]), v3(b[1][0], b[1][1], b[1][2])),
            None => (bmin, bmax),
        };
        Ok(Anatomy { subject: raw.subject, nodes, by_id, body_min, body_max, person: raw.person, roots, lodpack: raw.lodpack })
    }

    pub fn body_height(&self) -> f64 {
        self.body_max.y - self.body_min.y
    }
    pub fn body_centre(&self) -> V3 {
        (self.body_min + self.body_max) * 0.5
    }

    /// Root-first chain of ancestors ending at `i`.
    pub fn path_to(&self, i: usize) -> Vec<usize> {
        let mut p = vec![i];
        let mut c = i;
        let mut guard = 0;
        while let Some(q) = self.nodes[c].parent {
            p.push(q);
            c = q;
            guard += 1;
            if guard > 64 {
                break;
            }
        }
        p.reverse();
        p
    }

    /// Is `a` an ancestor of `b` (or the same node)?
    pub fn is_ancestor_or_self(&self, a: usize, b: usize) -> bool {
        let mut c = Some(b);
        let mut guard = 0;
        while let Some(x) = c {
            if x == a {
                return true;
            }
            c = self.nodes[x].parent;
            guard += 1;
            if guard > 64 {
                break;
            }
        }
        false
    }

    /// Token-scored search over names (and ids, ontology ids). Best first.
    pub fn search(&self, q: &str, limit: usize) -> Vec<usize> {
        let q = q.trim().to_lowercase();
        if q.is_empty() {
            return vec![];
        }
        let toks: Vec<&str> = q.split_whitespace().collect();
        let mut sc: Vec<(i32, usize)> = vec![];
        'n: for (i, n) in self.nodes.iter().enumerate() {
            let mut s = 0i32;
            for t in &toks {
                let mut best = -1;
                if n.name_lc == *t {
                    best = 100;
                } else if n.name_lc.starts_with(t) {
                    best = 60;
                } else if let Some(p) = n.name_lc.find(t) {
                    let wb = p == 0 || n.name_lc.as_bytes()[p - 1] == b' ' || n.name_lc.as_bytes()[p - 1] == b'(';
                    best = if wb { 45 } else { 20 };
                } else if n.id.contains(t) {
                    best = 8;
                } else if n.ontology.iter().any(|(_, v)| v.to_lowercase().contains(t)) {
                    best = 6;
                }
                if best < 0 {
                    continue 'n;
                }
                s += best;
            }
            // prefer short names (the generic structure over a sub-part), then shallow, then bigger
            s -= (n.name_lc.len() as i32) / 4;
            s -= n.depth as i32;
            if n.is_mesh {
                s += 1;
            }
            if n.name_lc == q {
                s += 80;
            }
            sc.push((s, i));
        }
        sc.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
        sc.into_iter().take(limit).map(|x| x.1).collect()
    }

    /// Best match for a tour target, trying each query in turn.
    pub fn find(&self, queries: &[&str]) -> Option<usize> {
        for q in queries {
            if let Some(i) = self.find_phrase(q) {
                return Some(i);
            }
        }
        for q in queries {
            if let Some(&i) = self.search(q, 1).first() {
                return Some(i);
            }
        }
        None
    }

    /// Nodes whose name contains the words of `q` consecutively, each name word starting with the query word
    /// ("brain" matches "Brain" and "Fornix of brain" but not "Midbrain"). The shortest name wins, then the larger node.
    pub fn find_phrase(&self, q: &str) -> Option<usize> {
        let words = |s: &str| -> Vec<String> {
            s.to_lowercase().split(|c: char| !c.is_alphanumeric()).filter(|w| !w.is_empty()).map(|w| w.to_string()).collect()
        };
        let qw = words(q);
        if qw.is_empty() {
            return None;
        }
        let mut best: Option<(usize, f64, usize)> = None;
        for (i, n) in self.nodes.iter().enumerate() {
            let nw = words(&n.name);
            if nw.len() < qw.len() {
                continue;
            }
            let hit = (0..=nw.len() - qw.len()).any(|s| qw.iter().enumerate().all(|(k, w)| nw[s + k].starts_with(w.as_str())));
            if !hit {
                continue;
            }
            let r = (n.bmax - n.bmin).len() * 0.5;
            let key = (n.name.len(), -r, i);
            if best.map(|b| (key.0, key.1) < (b.0, -b.1)).unwrap_or(true) {
                best = Some((key.0, -key.1, i));
            }
        }
        best.map(|b| b.2)
    }

    /// Every mesh node.
    pub fn mesh_nodes(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.nodes.len()).filter(move |&i| self.nodes[i].is_mesh)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    pub const SAMPLE: &str = r#"{"subject":"t","body_box":[[-0.4,0,-0.2],[0.4,1.7,0.2]],"person":{"sex":"female","height_m":1.7},
    "nodes":[
     {"id":"body","name":"Body","parent":null,"children":["heart","skin"],"system":"body","center":[0,0.85,0],"radius":0.9,"bbox":[[-0.4,0,-0.2],[0.4,1.7,0.2]],"pkg":null,"lods":[]},
     {"id":"heart","name":"Heart","parent":"body","children":["left_ventricle"],"system":"cardiovascular","ontology":{"fma":"FMA:7088"},"tier":"measured","center":[0.05,1.25,0.03],"radius":0.07,"bbox":[[0,1.18,-0.02],[0.1,1.32,0.08]],"pkg":"cardiovascular/heart","lods":[{"file":"lod0.glb","triangles":1000,"max_error_m":0.0},{"file":"lod1.glb","triangles":100,"max_error_m":0.002}],"open":false,"volume_m3":0.0006,"base":{"offset":0,"vertices":50,"triangles":96,"lod":1}},
     {"id":"left_ventricle","name":"Left ventricle of heart","parent":"heart","children":[],"system":"cardiovascular","center":[0.06,1.24,0.03],"radius":0.03,"bbox":[[0.03,1.2,0],[0.09,1.28,0.06]],"pkg":"cardiovascular/left_ventricle","lods":[{"file":"lod0.glb","triangles":300,"max_error_m":0.0}],"open":true},
     {"id":"skin","name":"Skin","parent":"body","children":[],"system":"integumentary","center":[0,0.85,0],"radius":0.9,"bbox":[[-0.4,0,-0.2],[0.4,1.7,0.2]],"pkg":"integumentary/skin","lods":[{"file":"lod0.glb","triangles":5000,"max_error_m":0.0}],"open":true}
    ]}"#;

    #[test]
    fn parses_tree_and_layers() {
        let a = Anatomy::parse(SAMPLE).unwrap();
        assert_eq!(a.nodes.len(), 4);
        assert_eq!(a.roots, vec![0]);
        assert_eq!(a.nodes[1].layer, Layer::Heart);
        assert_eq!(a.nodes[3].layer, Layer::Skin);
        assert_eq!(a.nodes[2].depth, 2);
        assert!(a.nodes[1].is_mesh && !a.nodes[0].is_mesh);
        assert_eq!(a.nodes[1].base.as_ref().unwrap().lod, 1);
        assert_eq!(a.path_to(2), vec![0, 1, 2]);
        assert!(a.is_ancestor_or_self(1, 2) && !a.is_ancestor_or_self(2, 1) && a.is_ancestor_or_self(2, 2));
        assert!((a.body_height() - 1.7).abs() < 1e-12);
    }

    #[test]
    fn search_prefers_the_short_exact_name() {
        let a = Anatomy::parse(SAMPLE).unwrap();
        assert_eq!(a.search("heart", 3)[0], 1);
        assert_eq!(a.search("left vent", 3)[0], 2);
        assert_eq!(a.search("FMA:7088", 3)[0], 1);
        assert!(a.search("zzz", 3).is_empty());
        assert_eq!(a.find(&["nothing", "ventricle"]), Some(2));
    }

    #[test]
    fn colours_vary_per_structure_but_stay_in_system_family() {
        let c1 = node_colour("a", "muscular");
        let c2 = node_colour("b", "muscular");
        assert_ne!(c1, c2);
        let m = system_colour("muscular");
        let ml = srgb_to_linear(m[0]);
        assert!((c1[0] - ml).abs() < 0.12);
        assert!(c1.iter().all(|&v| v > 0.0 && v <= 1.0));
    }

    #[test]
    fn layer_mapping_covers_all_systems() {
        for s in ["respiratory", "digestive", "urinary", "reproductive", "endocrine", "sensory", "other"] {
            assert_eq!(layer_of_system(s), Layer::Organs);
        }
        assert_eq!(layer_of_system("nervous"), Layer::Nerves);
    }

    #[test]
    fn phrase_find_matches_word_starts_only() {
        let a = Anatomy::parse(SAMPLE).unwrap();
        assert_eq!(a.find_phrase("heart"), Some(1), "the short exact name beats 'Left ventricle of heart'");
        assert_eq!(a.find_phrase("left vent"), Some(2));
        assert_eq!(a.find_phrase("art"), None, "'art' is inside 'heart', not at a word start");
        assert_eq!(a.find(&["zzz", "ventricle"]), Some(2));
    }

    #[test]
    fn nan_lod_errors_are_repaired_conservatively() {
        let j = SAMPLE.replace("\"max_error_m\":0.002", "\"max_error_m\":NaN");
        assert!(j.contains("NaN"));
        let a = Anatomy::parse(&j).unwrap();
        let h = &a.nodes[1];
        assert!(h.lods.iter().all(|l| l.max_error_m >= 0.0 && l.max_error_m.is_finite()));
        assert!(h.lods[1].max_error_m > 0.0, "coarsest NaN gets a positive stand-in");
    }

    #[test]
    fn lodpack_and_pack_offsets_parse_and_are_optional() {
        let a = Anatomy::parse(SAMPLE).unwrap();
        assert!(a.lodpack.is_none() && a.nodes[1].lods[0].pack.is_none(), "no lodpack: the loader falls back to .glb");
        let j = r#"{"subject":"s","lodpack":{"file":"lods.bin","bytes":1000,"part_b_offset":400},"nodes":[
          {"id":"a","name":"A","parent":null,"children":[],"system":"skeletal","pkg":"skeletal/a","bbox":[[0,0,0],[1,1,1]],
           "lods":[{"file":"lod0.glb","triangles":4,"max_error_m":0.0,"pack":{"offset":400,"vertices":3,"triangles":4}},
                   {"file":"lod1.glb","triangles":1,"max_error_m":0.1,"pack":{"offset":0,"vertices":3,"triangles":1}}]}]}"#;
        let a = Anatomy::parse(j).unwrap();
        let lp = a.lodpack.clone().unwrap();
        assert_eq!((lp.file.as_str(), lp.bytes, lp.part_b_offset), ("lods.bin", 1000, 400));
        let p = a.nodes[0].lods[0].pack.unwrap();
        assert_eq!((p.offset, p.vertices, p.triangles), (400, 3, 4));
        assert_eq!(a.nodes[0].lods[1].pack.unwrap().offset, 0);
    }
}
