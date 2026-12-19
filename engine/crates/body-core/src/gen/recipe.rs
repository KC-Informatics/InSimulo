//! Generic tissue generator: one Rust module for every organ whose tissue is described by a RECIPE in its
//! generator.json (generators whose id starts with `tissue.`; built by tools/make_recipes.py from
//! data/routes/tissue/recipes.json). The L3 and L4 generators of an organ carry the SAME recipe; each draws the motifs
//! whose `levels` hold its level, so the villi drawn at L3 are the villi whose epithelium L4 covers with cells.
//!
//! Space is described by two fields of the structure's package (tools/tissue_fields.py):
//!   * `signed_distance` (m, negative inside): depth below the organ surface d = -signed_distance; its gradient is the
//!     outward normal n;
//!   * `tissue_axis` (unit vector, sign free): the local long axis of the structure (tube axis of a gut segment, long
//!     axis of a muscle or a long bone), smoothed PCA of the surface; `tissue_axis0`: the structure's single global axis
//!     (a 2x2x2 constant grid), used by fibre columns so that they run continuously through every tile.
//!
//! Motif kinds (all positions are pure functions of a seeded jittered lattice, so tiles agree at their borders: an
//! instance is emitted only by the tile that owns its anchor):
//!   * `sheet`: one cell per lattice cell whose anchor lies within half a pitch of the iso-depth `at_m`, projected onto
//!     it, z along the normal (`facing` in = towards greater depth, i.e. a lumen; out = towards the organ surface).
//!     Epithelia, mesothelium, endothelium, villi and crypts (`protrude`: the template stands on the surface).
//!   * `scatter`: anchors in the depth range `d_m` with probability `prob`, oriented along the axis, around it (`circ`,
//!     smooth muscle of the circular layer), along the normal or at random. Without a template: a straight tube.
//!   * `fibre`: columns parallel to the global axis on a jittered 2D lattice, cut into segments; kept where the depth is
//!     in range and (optionally) where the column lies inside a bundle of a coarser lattice (fascicles). Muscle fibres,
//!     osteons and Haversian canals, nerve fascicles.
//!   * `cover`: cells on the surface of every instance of another motif (`parent`): a finger (villus) or a ball
//!     (alveolus), `cell_m` apart, with a goblet / type II `mix`.
//! Colours: params[0] = 1000 + RGB565 of the motif's `rgb` (detail.wgsl decodes classes >= 1000).
use super::batch::{Batch, Prim, Tier};
use super::kidney_tissue::{add, cross, dot, kind_of, mul, norm, owned, push_mesh, push_tube, push_tube_var, sub, tile_box, u, V3};
use super::{BodyQuery, GenInit, TileGenerator};
use crate::genseed::{fnv1a64, mix, LatticeSeed};
use serde_json::Value;

mod islet;
mod relief;
mod septa;
mod plexus;
mod retina;
pub mod sections;
pub mod specialties;
pub use retina::RetinalFocus;
mod histology;
mod lobule;
mod plates;
mod lymphoid;
mod endocrine;
mod neuro_vasc;
mod musculoskeletal_exocrine;
mod neuron;

const TAU: f64 = std::f64::consts::TAU;
/// packed sheets: anchors within this many pitches of a tile are worked out (the Voronoi neighbours of its cells)
const PACK_REACH: f64 = 2.5;
/// packed sheets: a cell with no neighbour on a side (the edge of a sheet) reaches at most this many pitches out
const PACK_MAX_R: f64 = 1.1;
/// packed sheets: every cell outline has exactly this many corners (the viewer's sheet batches need the same number of
/// triangles per cell); a Voronoi cell with more loses its shortest edges, one with fewer repeats a corner
const PACK_K: usize = 8;

/// In-place Sutherland-Hodgman half-plane clip reusing a scratch buffer (zero heap allocations).
fn clip_half_into(poly: &mut Vec<[f64; 2]>, buf: &mut Vec<[f64; 2]>, n: [f64; 2], c: f64) {
    buf.clear();
    let len = poly.len();
    if len == 0 {
        return;
    }
    let d = |p: [f64; 2]| p[0] * n[0] + p[1] * n[1] - c;
    for i in 0..len {
        let (a, b) = (poly[i], poly[(i + 1) % len]);
        let (da, db) = (d(a), d(b));
        if da <= 0.0 {
            buf.push(a);
        }
        if (da <= 0.0) != (db <= 0.0) {
            let t = da / (da - db);
            buf.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
    }
    std::mem::swap(poly, buf);
}

/// Keep the part of a convex polygon where dot(p, n) <= c (Sutherland-Hodgman, one half-plane).
fn clip_half(poly: &[[f64; 2]], n: [f64; 2], c: f64) -> Vec<[f64; 2]> {
    let d = |p: [f64; 2]| p[0] * n[0] + p[1] * n[1] - c;
    let mut out = Vec::with_capacity(poly.len() + 1);
    for i in 0..poly.len() {
        let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
        let (da, db) = (d(a), d(b));
        if da <= 0.0 {
            out.push(a);
        }
        if (da <= 0.0) != (db <= 0.0) {
            let t = da / (da - db);
            out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
    }
    out
}

/// Make a polygon exactly `k` corners: merge the shortest edge while there are too many, repeat the last corner while
/// there are too few (a zero-length edge draws nothing).
fn fix_count(poly: &mut Vec<[f64; 2]>, k: usize) {
    while poly.len() > k {
        let n = poly.len();
        let (mut best, mut bl) = (0, f64::MAX);
        for i in 0..n {
            let (a, b) = (poly[i], poly[(i + 1) % n]);
            let l = (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2);
            if l < bl {
                bl = l;
                best = i;
            }
        }
        let j = (best + 1) % n;
        poly[best] = [0.5 * (poly[best][0] + poly[j][0]), 0.5 * (poly[best][1] + poly[j][1])];
        poly.remove(j);
    }
    while poly.len() < k {
        let l = *poly.last().unwrap();
        poly.push(l);
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Sheet,
    Scatter,
    Fibre,
    Cover,
    Network,
    /// hepatic lobules: plates, radial sinusoids, central veins, portal tracts (recipe/lobule.rs)
    Lobule,
    /// branching cortical / cerebellar neurons and glia (recipe/neuron.rs)
    Neuron,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Orient {
    Axis,
    Circ,
    Normal,
    Random,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Shape {
    Finger,
    Ball,
}

#[derive(Clone, Debug)]
struct Variant {
    template: Option<String>,
    frac: f64,
    class: f64,
    kind: String,
    size_mul: [f64; 3],
}

#[derive(Clone, Debug)]
struct Bundle {
    lattice: String,
    pitch: f64,
    radius: f64,
    jitter: f64,
}

#[derive(Clone, Debug)]
pub struct Motif {
    charts: Option<Box<std::collections::HashMap<String,std::collections::HashMap<String,relief::Chart>>>>,
    paths: Vec<relief::Path>,
    duct: f64,
    // Lobe encoded by the atlas builder in the +Z anterior body frame.
    pituitary: Option<([f64; 2], bool)>,
    weave: Option<(i64, f64)>,
    // Optional matched lumen boundary shared by all motifs of the wall.
    wall_depth: Option<f64>,
    islet: Option<Box<islet::Definition>>,
    plexus_normal: Option<V3>,
    name: String,
    kind: Kind,
    levels: Vec<u32>,
    lattice: String,
    pitch: f64,
    jitter: f64,
    prob: f64,
    d0: f64,
    d1: f64,
    at: f64,
    facing_in: bool,
    protrude: bool,
    size: [f64; 3],
    size_jit: f64,
    orient: Orient,
    tilt: f64,
    seg: f64,
    /// Adjacent pieces of a continuous fibre share their endpoint. Other straight motifs keep the legacy gap.
    continuous: bool,
    /// striated muscle fibres (`sarcomere_m`, fibre motif): the sarcomere length; each fibre point then carries its
    /// position along the fibre in sarcomeres (vertex `drug_xi` = -(2 + t), t mod 1024) and the viewer draws the
    /// cross-striation. 0 = not striated.
    sarc: f64,
    radius: f64,
    variants: Vec<Variant>,
    parent: Option<usize>,
    shape: Shape,
    cell: [f64; 3],
    bundle: Option<Bundle>,
    tier: Tier,
    /// sheet only: packed epithelium. Each cell is the Voronoi cell of its anchor among its neighbours in the tangent
    /// plane, extruded down from the apical face by the cell height: cells meet edge to edge, no gaps, no overlaps.
    pack: bool,
    /// packed: fraction of the cell outline pulled in towards its centre (the thin line between neighbours)
    gap: f64,
    /// packed: apical dome height as a fraction of the cell height (0 = flat top)
    dome: f64,
    nucleus: Option<Nucleus>,
    /// network: junction spacing along the lattice's third direction, in pitches (the axis in `orient: axis`)
    along: f64,
    /// network: probability that a link across the axis exists (`orient: axis`; links along it always exist)
    cross: f64,
    /// network: sideways bow of a link at its middle, as a fraction of its length
    bend: f64,
    /// lobule: the lobule parameters (recipe/lobule.rs)
    lob: Option<lobule::LobuleP>,
    /// network: red cells flowing in the vessels (template `rbc`)
    rbc: Option<RbcP>,
    /// packed sheet: a beating tuft of cilia on the first variant's cells (template `cilia_tuft`)
    cilia: Option<CiliaP>,
    /// smooth muscle that contracts rhythmically (gut peristalsis): [rhythm (Hz), peak shortening]; the viewer shortens the
    /// tile along the cells' mean long axis
    contract: Option<[f64; 2]>,
    /// neuron: cortical / cerebellar neuron and glia parameters (recipe/neuron.rs)
    neu: Option<neuron::NeuronP>,
    /// alveolar septa (`walls`: the name of a scatter of balls, the air sacs): the wall between two neighbouring sacs is
    /// the plane halfway between their centres. A ball cover's cells move out to that wall (polyhedral sacs with a
    /// two-sided septum, not overlapping spheres whose cells cut through the next sac's air); a network's vessels are
    /// laid onto the walls (links that would cross open air are left out); a scatter's cells are moved onto the nearest
    /// wall, on one side or the other, lying on it (z along the wall's normal, into the air) - alveolar macrophages
    walls: Option<usize>,
    septal_mesh: bool,
    /// air spaces seen from inside (`inside`: true; lung alveoli at L3): the viewer draws only each instance's far,
    /// inner wall, lit as a concave surface (params w = 40). Overlapping sacs then meet along their shared walls and the
    /// tissue reads as a foam of open air sacs, not a pile of solid balls
    inside: bool,
    /// scatter and network: keep out of other scatters' cells (`avoid`: {"motifs": [names], "margin_m"}): a cell whose centre lies
    /// inside one of their instances (its ellipsoid grown by the margin) is left out - marrow cells out of the fat cells
    /// and megakaryocytes. A nucleus motif with the same lattice and the same avoid drops the same sites
    avoid: Option<(Vec<usize>, f64)>,
    /// scatter only: the reverse of `avoid` (`inside_of`: {"motifs": [names], "inset_m"}): only the cells whose centre lies
    /// inside one of their instances, shrunk by the inset - osteocytes in the trabeculae of spongy bone
    within: Option<(Vec<usize>, f64)>,
    /// scatter only: each lattice site holds a small group of cells instead of one (`group`: {"n": [min, max], "step_m"}),
    /// stacked along the cell's long axis `step_m` apart - cartilage isogenous groups, the daughters of one chondrocyte
    /// sharing a lacuna. Motifs on the same lattice with the same group (cell and nucleus) place their members alike.
    group: Option<(u32, u32, f64)>,
    /// fibre only: crimp (`crimp`: {"wavelength_m", "amplitude_m"}) - the fibre waves sideways as a sine along its axis,
    /// in step with its neighbours (collagen in a relaxed heart valve, tendon, ligament). Continuous across segments.
    crimp: Option<(f64, f64)>,
    helical: bool,
    /// scatter only: cells in concentric rings around the columns of a fibre lattice (`around`: {"lattice", "pitch_m",
    /// "r0_m", "r1_m", "ring_m"}) - osteocytes in the lamellae of an osteon around its Haversian canal. A cell within
    /// r1 of its nearest column moves radially onto the nearest ring (r0 + k ring) and lies along the column, flat
    /// across the radius; farther out (interstitial bone) it stays where it is.
    around: Option<Around>,
}

#[derive(Clone, Debug)]
struct Around {
    // Retain points within a radial band instead of snapping to a bone ring.
    shell: Option<[f64; 2]>,
    lattice: String,
    pitch: f64,
    jitter: f64,
    r0: f64,
    r1: f64,
    ring: f64,
    /// only the cells that went onto a ring (a canal's lining); without it the others stay where they are (interstitial
    /// osteocytes between the osteons)
    only: bool,
}

/// How far `onto_ring` can move a point: out to r0 from inside the first ring, half a ring spacing between rings, and
/// from the last ring out to r1 (never more than r1, as both ends lie within r1 of the column). It is the margin the
/// lattice scan needs around a box. It was half a ring spacing, which for the single-ring cells of the bone canals
/// (ring spacing 1 mm, so one ring) scanned a 0.5 mm margin: ~460 000 lattice sites at 15 um pitch per 0.16 mm tile for
/// ~140 lining cells, 480 ms a tile in the browser; and for the osteocyte rings (9 um) it missed cells moved out to the
/// first ring (up to 32 um) across a tile face.
fn ring_reach(ar: &Around) -> f64 {
    if ar.shell.is_some() { return 0.0; }
    let kmax = ((ar.r1 - ar.r0) / ar.ring).floor().max(0.0);
    let last = ar.r0 + kmax * ar.ring;
    let between = if kmax >= 1.0 { 0.5 * ar.ring } else { 0.0 };
    ar.r0.max(between).max(ar.r1 - last).min(ar.r1.max(ar.r0))
}

/// Cilia on a packed sheet's cells: tuft length (m), beat frequency (Hz), metachronal wavelength (m), colour class.
#[derive(Clone, Debug)]
struct CiliaP {
    len: f64,
    freq: f64,
    wave: f64,
    class: f64,
}

/// Red cells in a network motif's vessels: disc diameter and thickness (m, the diameter capped to 85 % of the lumen),
/// volume (m^3), tube haematocrit, mean speed (m/s), colour class.
#[derive(Clone, Debug)]
struct RbcP {
    d: f64,
    t: f64,
    vol: f64,
    hct: f64,
    /// mean red cell speed (m/s) for [female, male] (the same when the recipe gives one number)
    v: [f64; 2],
    class: f64,
    /// share of the file's places taken by a white cell (template `ball`, squeezed by the capillary), and platelets per
    /// red cell (small discs in the plasma between two cells); 0: red cells only
    wbc: f64,
    plt: f64,
    wbc_class: f64,
    plt_class: f64,
}

/// The nucleus of a packed cell: a template (usually `ball`) of absolute size, at `pos` of the cell height
/// (0 = basal, 1 = apical).
#[derive(Clone, Debug)]
struct Nucleus {
    template: String,
    size: [f64; 3],
    pos: f64,
    class: f64,
}

fn rgb_class(v: Option<&Value>) -> f64 {
    let a: Vec<f64> = v.and_then(|x| x.as_array()).map(|a| a.iter().filter_map(|y| y.as_f64()).collect()).unwrap_or_default();
    if a.len() < 3 {
        return 1.0;
    }
    class_of([a[0], a[1], a[2]])
}

/// Class (1000 + RGB565) of a colour.
fn class_of(a: [f64; 3]) -> f64 {
    let q = |x: f64, m: f64| ((x.clamp(0.0, 1.0) * m).round()) as u32;
    let c = (q(a[0], 31.0) << 11) | (q(a[1], 63.0) << 5) | q(a[2], 31.0);
    1000.0 + c as f64
}

fn f(v: &Value, k: &str, d: f64) -> f64 {
    v.get(k).and_then(|x| x.as_f64()).unwrap_or(d)
}

/// A value that may differ by sex: a number, or {"female": x, "male": y}. Returns [female, male].
fn sexed(v: &Value, k: &str, d: f64) -> [f64; 2] {
    match v.get(k) {
        Some(Value::Object(o)) => {
            let g = |s: &str| o.get(s).and_then(|x| x.as_f64());
            let (fe, ma) = (g("female"), g("male"));
            [fe.or(ma).unwrap_or(d), ma.or(fe).unwrap_or(d)]
        }
        Some(x) => {
            let y = x.as_f64().unwrap_or(d);
            [y, y]
        }
        None => [d, d],
    }
}

/// Pick the [female, male] value for this body (the mean when the host did not say).
fn by_sex(v: [f64; 2], male: Option<bool>) -> f64 {
    match male {
        Some(true) => v[1],
        Some(false) => v[0],
        None => 0.5 * (v[0] + v[1]),
    }
}

fn v3(v: &Value, k: &str, d: [f64; 3]) -> [f64; 3] {
    match v.get(k).and_then(|x| x.as_array()) {
        Some(a) if a.len() >= 3 => [a[0].as_f64().unwrap_or(d[0]), a[1].as_f64().unwrap_or(d[1]), a[2].as_f64().unwrap_or(d[2])],
        Some(a) if a.len() == 1 => {
            let x = a[0].as_f64().unwrap_or(d[0]);
            [x, x, x]
        }
        _ => d,
    }
}

/// Parse the `recipe.motifs` array.
pub fn parse_motifs(recipe: &Value) -> Result<Vec<Motif>, String> {
    let arr = recipe.get("motifs").and_then(|m| m.as_array()).ok_or("recipe: motifs missing")?;
    let names: Vec<String> = arr.iter().map(|m| m.get("name").and_then(|x| x.as_str()).unwrap_or("").to_string()).collect();
    let mut out = vec![];
    for (mi, m) in arr.iter().enumerate() {
        let name = names[mi].clone();
        if name.is_empty() {
            return Err(format!("recipe: motif {mi} has no name"));
        }
        let kind = match m.get("kind").and_then(|x| x.as_str()).unwrap_or("") {
            "sheet" => Kind::Sheet,
            "scatter" => Kind::Scatter,
            "fibre" => Kind::Fibre,
            "cover" => Kind::Cover,
            "network" => Kind::Network,
            "lobule" => Kind::Lobule,
            "neuron" => Kind::Neuron,
            o => return Err(format!("recipe: motif {name}: unknown kind {o}")),
        };
        let shell = m.pointer("/around/shell_m").map(|value| {
            let [inner, outer]: [f64; 2] = serde_json::from_value(value.clone())
                .map_err(|_| format!("recipe: {name}: expected two shell radii"))?;
            if kind != Kind::Scatter || inner < 0.0 || inner >= outer || m.pointer("/around/only").and_then(Value::as_bool) != Some(true) {
                return Err(format!("recipe: {name}: invalid column shell"));
            }
            Ok([inner, outer])
        }).transpose()?;
        let levels: Vec<u32> = m.get("levels").and_then(|x| x.as_array()).map(|a| a.iter().filter_map(|y| y.as_u64().map(|z| z as u32)).collect()).unwrap_or_default();
        let d = m.get("d_m").and_then(|x| x.as_array()).map(|a| (a[0].as_f64().unwrap_or(0.0), a.get(1).and_then(|y| y.as_f64()).unwrap_or(1.0))).unwrap_or((0.0, 1.0));
        let size = v3(m, "size_m", [1e-5, 1e-5, 1e-5]);
        let class = rgb_class(m.get("rgb"));
        let kind_name = m.get("cell_type").and_then(|x| x.as_str()).unwrap_or(&name).to_string();
        let mut variants = vec![Variant { template: m.get("template").and_then(|x| x.as_str()).map(|s| s.to_string()), frac: 1.0, class, kind: kind_name, size_mul: [1.0; 3] }];
        if let Some(mix) = m.get("mix").and_then(|x| x.as_array()) {
            let mut rest = 1.0;
            for e in mix {
                let fr = f(e, "frac", 0.0);
                rest -= fr;
                variants.push(Variant {
                    template: e.get("template").and_then(|x| x.as_str()).map(|s| s.to_string()).or(variants[0].template.clone()),
                    frac: fr,
                    class: if e.get("rgb").is_some() { rgb_class(e.get("rgb")) } else { class },
                    kind: e.get("cell_type").and_then(|x| x.as_str()).unwrap_or(&name).to_string(),
                    size_mul: v3(e, "size_mul", [1.0, 1.0, 1.0]),
                });
            }
            variants[0].frac = rest.max(0.0);
        }
        let parent = match m.get("parent").and_then(|x| x.as_str()) {
            Some(p) => Some(names.iter().position(|n| n == p).ok_or_else(|| format!("recipe: motif {name}: parent {p} not found"))?),
            None => None,
        };
        let walls = match m.get("walls").and_then(|x| x.as_str()) {
            Some(p) => Some(names.iter().position(|n| n == p).ok_or_else(|| format!("recipe: motif {name}: walls {p} not found"))?),
            None => None,
        };
        let within = match m.get("inside_of") {
            Some(a) => {
                let mut v = vec![];
                for x in a.get("motifs").and_then(|x| x.as_array()).ok_or_else(|| format!("recipe: motif {name}: inside_of needs motifs"))? {
                    let p = x.as_str().unwrap_or("");
                    v.push(names.iter().position(|n| n == p).ok_or_else(|| format!("recipe: motif {name}: inside_of {p} not found"))?);
                }
                Some((v, f(a, "inset_m", 0.0)))
            }
            None => None,
        };
        let avoid = match m.get("avoid") {
            Some(a) => {
                let mut v = vec![];
                for x in a.get("motifs").and_then(|x| x.as_array()).ok_or_else(|| format!("recipe: motif {name}: avoid needs motifs"))? {
                    let p = x.as_str().unwrap_or("");
                    v.push(names.iter().position(|n| n == p).ok_or_else(|| format!("recipe: motif {name}: avoid {p} not found"))?);
                }
                Some((v, f(a, "margin_m", 0.0)))
            }
            None => None,
        };
        if kind == Kind::Cover && parent.is_none() {
            return Err(format!("recipe: cover motif {name} needs a parent"));
        }
        let pitch = f(m, "pitch_m", 0.0);
        if kind != Kind::Cover && !(pitch > 0.0) {
            return Err(format!("recipe: motif {name}: pitch_m must be > 0"));
        }
        out.push(Motif {
            charts: m.get("wall_charts").map(|v|serde_json::from_value(v.clone())
                .map_err(|e| format!("invalid wall chart: {e}"))).transpose()?,
            paths: m.get("core_paths").map(|v|serde_json::from_value(v.clone())
                .map_err(|e| format!("invalid villus core: {e}"))).transpose()?.unwrap_or_default(),
            duct: f(m,"duct_radius_m",0.),
            pituitary: m.get("pituitary").map(|v| {
                let plane = sexed(v, "plane_m", f64::NAN);
                let posterior = v.get("posterior").and_then(Value::as_bool);
                match posterior {
                    Some(back) if plane.iter().all(|x| x.is_finite()) => Ok((plane, back)),
                    _ => Err(format!("invalid pituitary partition for {name}")),
                }
            }).transpose()?,
            weave: m.get("weave").map(|v| {
                let angle = f(v, "angle_rad", 0.);
                match v.get("ply").and_then(Value::as_i64) {
                    Some(ply @ 0..=1) if angle > 0. && angle < 1.57 => Ok((ply, angle)),
                    _ => Err(format!("invalid lamellar weave for {name}")),
                }
            }).transpose()?,
            plexus_normal: None,
            wall_depth: recipe.get("wall_depth_m").and_then(Value::as_f64),
            islet: m.get("islet_cells").map(|v| serde_json::from_value(v.clone())
                .map_err(|e| format!("recipe: invalid islet cell geometry: {e}"))).transpose()?,
            lattice: m.get("lattice").and_then(|x| x.as_str()).unwrap_or(&name).to_string(),
            name,
            kind,
            levels,
            pitch,
            jitter: f(m, "jitter", 0.45),
            prob: f(m, "prob", 1.0),
            d0: d.0,
            d1: d.1,
            at: f(m, "at_m", 0.0),
            facing_in: m.get("facing").and_then(|x| x.as_str()).unwrap_or("in") != "out",
            protrude: m.get("protrude").and_then(|x| x.as_bool()).unwrap_or(false),
            size,
            size_jit: f(m, "size_jitter", 0.15),
            orient: match m.get("orient").and_then(|x| x.as_str()).unwrap_or("random") {
                "axis" => Orient::Axis,
                "circ" => Orient::Circ,
                "normal" => Orient::Normal,
                _ => Orient::Random,
            },
            tilt: f(m, "tilt", 0.15),
            group: m.get("group").filter(|_| kind == Kind::Scatter).map(|g| {
                let n = g.get("n").and_then(|x| x.as_array());
                let at = |i: usize, d: u64| n.and_then(|a| a.get(i)).and_then(|x| x.as_u64()).unwrap_or(d).max(1) as u32;
                let (n0, n1) = (at(0, 2), at(1, 4));
                (n0.min(n1), n0.max(n1), f(g, "step_m", size[0]))
            }),
            helical: m.get("helical").and_then(Value::as_bool).unwrap_or(false),
            crimp: m.get("crimp").filter(|_| kind == Kind::Fibre).map(|c| (f(c, "wavelength_m", 3e-5), f(c, "amplitude_m", 3e-6))).filter(|c| c.0 > 0.0),
            around: m.get("around").filter(|_| kind == Kind::Scatter).map(|a| Around {
                shell,
                lattice: a.get("lattice").and_then(|x| x.as_str()).unwrap_or("osteon").to_string(),
                pitch: f(a, "pitch_m", 4.7e-4),
                jitter: f(a, "jitter", 0.45),
                r0: f(a, "r0_m", 4e-5),
                r1: f(a, "r1_m", 1e-4),
                ring: f(a, "ring_m", 2.2e-5),
                only: a.get("only").and_then(|x| x.as_bool()).unwrap_or(false),
            }),
            seg: f(m, "seg_m", 1e-3),
            continuous: m.get("continuous").and_then(|x| x.as_bool()).unwrap_or(false),
            sarc: f(m, "sarcomere_m", 0.0),
            radius: f(m, "radius_m", size[1] * 0.5),
            variants,
            parent,
            shape: if m.get("shape").and_then(|x| x.as_str()) == Some("ball") { Shape::Ball } else { Shape::Finger },
            cell: v3(m, "cell_m", [8e-6, 8e-6, 20e-6]),
            bundle: m.get("within").map(|b| Bundle {
                lattice: b.get("lattice").and_then(|x| x.as_str()).unwrap_or("bundle").to_string(),
                pitch: f(b, "pitch_m", 1e-3),
                radius: f(b, "radius_m", 4e-4),
                jitter: f(b, "jitter", 0.3),
            }),
            tier: Tier::parse(m.get("tier").and_then(|x| x.as_str()).unwrap_or("illustrative")),
            pack: kind == Kind::Sheet && m.get("pack").and_then(|x| x.as_bool()).unwrap_or(false),
            gap: f(m, "gap", 0.04),
            dome: f(m, "dome", 0.12),
            nucleus: m.get("nucleus").map(|n| Nucleus {
                template: n.get("template").and_then(|x| x.as_str()).unwrap_or("ball").to_string(),
                size: v3(n, "size_m", [5e-6, 5e-6, 7e-6]),
                pos: f(n, "pos", 0.35),
                class: rgb_class(n.get("rgb").or(Some(&serde_json::json!([0.35, 0.25, 0.55])))),
            }),
            along: f(m, "along", 1.0),
            cross: f(m, "cross", 1.0),
            bend: f(m, "bend", 0.18),
            rbc: if kind == Kind::Network {
                m.get("rbc").map(|r| RbcP {
                    d: f(r, "d_m", 7.5e-6),
                    t: f(r, "t_m", 2.4e-6),
                    vol: f(r, "volume_um3", 90.0) * 1e-18,
                    hct: f(r, "tube_hct", 0.25),
                    v: sexed(r, "speed_m_s", 5e-4),
                    class: rgb_class(r.get("rgb").or(Some(&serde_json::json!([0.75, 0.10, 0.12])))),
                    wbc: f(r, "wbc_frac", 0.0),
                    plt: f(r, "platelet_frac", 0.0),
                    wbc_class: rgb_class(r.get("wbc_rgb").or(Some(&serde_json::json!([0.88, 0.86, 0.96])))),
                    plt_class: rgb_class(r.get("platelet_rgb").or(Some(&serde_json::json!([0.78, 0.60, 0.86])))),
                })
            } else {
                None
            },
            cilia: m.get("cilia").filter(|_| kind == Kind::Sheet).map(|c| CiliaP {
                len: f(c, "length_m", 6e-6),
                freq: f(c, "freq_hz", 12.0),
                wave: f(c, "wavelength_m", 2e-5),
                class: rgb_class(c.get("rgb").or(Some(&serde_json::json!([0.96, 0.90, 0.92])))),
            }),
            lob: if kind == Kind::Lobule { Some(lobule::parse(m).ok_or_else(|| format!("recipe: lobule motif {} needs a lobule object", names[mi]))?) } else { None },
            contract: m.get("contract").map(|c| [f(c, "hz", 0.05), f(c, "peak", 0.2)]),
            neu: if kind == Kind::Neuron { Some(neuron::parse(m).ok_or_else(|| format!("recipe: neuron motif {} needs a valid neuron object", names[mi]))?) } else { None },
            walls,
            septal_mesh: m.get("septal_mesh").and_then(|x| x.as_bool()).unwrap_or(false),
            inside: m.get("inside").and_then(|x| x.as_bool()).unwrap_or(false),
            avoid,
            within,
        });
    }
    // a cover's parent must be a sheet or a scatter (it has instances with a size)
    for m in &out {
        if let Some(p) = m.parent {
            if !matches!(out[p].kind, Kind::Sheet | Kind::Scatter) {
                return Err(format!("recipe: cover motif {}: parent must be a sheet or scatter motif", m.name));
            }
        }
        if let Some(w) = m.walls {
            if out[w].kind != Kind::Scatter {
                return Err(format!("recipe: motif {}: walls must name a scatter motif", m.name));
            }
        }
        if let Some((v, _)) = &m.within {
            if m.kind != Kind::Scatter || v.iter().any(|&a| out[a].kind != Kind::Scatter || out[a].name == m.name || out[a].within.is_some() || out[a].avoid.is_some()) {
                return Err(format!("recipe: motif {}: inside_of is for scatter motifs, naming plain scatter motifs", m.name));
            }
        }
        if let Some((v, _)) = &m.avoid {
            if !matches!(m.kind, Kind::Scatter | Kind::Network) {
                return Err(format!("recipe: motif {}: avoid is for scatter and network motifs", m.name));
            }
            // (one level: an avoided motif may itself avoid others, but not back - its own instances are needed whole)
            for &a in v {
                if out[a].kind != Kind::Scatter || out[a].name == m.name || out[a].avoid.as_ref().is_some_and(|(w, _)| w.iter().any(|&b| out[b].name == m.name)) {
                    return Err(format!("recipe: motif {}: avoid must name other scatter motifs that do not avoid it", m.name));
                }
            }
        }
    }
    Ok(out)
}

/// Distance from a sac centre `c` along the unit direction `nl` to its wall (the nearest plane halfway to a neighbouring
/// centre in front), capped at `rmax`, and that wall's normal (unit, pointing out of the sac; `nl` when capped).
fn wall_along(c: V3, nl: V3, others: &[V3], rmax: f64) -> (f64, V3) {
    let (mut t, mut n) = (rmax, nl);
    for &o in others {
        let d = sub(o, c);
        let dn = dot(nl, d);
        if dn > 1e-12 {
            let tt = dot(d, d) / (2.0 * dn);
            if tt < t {
                t = tt;
                n = norm(d);
            }
        }
    }
    (t, n)
}

/// The point `q` moved onto the wall between its nearest and second nearest sac centre (the plane halfway between them),
/// how far it moved, and which wall (the two centres' indices, smaller first); None with fewer than two centres.
fn onto_wall(q: V3, cs: &[V3]) -> Option<(V3, f64, (usize, usize))> {
    let (mut a, mut b) = (usize::MAX, usize::MAX);
    let (mut da, mut db) = (f64::MAX, f64::MAX);
    for (i, &c) in cs.iter().enumerate() {
        let e = sub(q, c);
        let d = dot(e, e);
        if d < da {
            (b, db) = (a, da);
            (a, da) = (i, d);
        } else if d < db {
            (b, db) = (i, d);
        }
    }
    if b == usize::MAX {
        return None;
    }
    let n = norm(sub(cs[b], cs[a]));
    let mid = mul(add(cs[a], cs[b]), 0.5);
    let h = dot(sub(q, mid), n);
    Some((sub(q, mul(n, h)), h.abs(), (a.min(b), a.max(b))))
}

/// Inside one of the obstacles (`Recipe::obstacles`: centre, unit axes, half sizes)?
fn in_obstacle(obst: &[(V3, [V3; 3], [f64; 3])], c: V3) -> bool {
    obst.iter().any(|(oc, ax, h)| {
        let d = sub(c, *oc);
        (0..3).map(|k| (dot(d, ax[k]) / h[k]).powi(2)).sum::<f64>() < 1.0
    })
}

/// A scatter cell laid on an alveolar septum (`walls`) has its base this far from the mid-plane: past the capillaries
/// (7 um across, in the middle) and the thin type I cells on them
const WALL_OFF: f64 = 4.5e-6;

/// One placed instance of a sheet / scatter motif (the frame columns are unit vectors; `s` the full sizes).
#[derive(Clone, Copy, Debug)]
struct Inst {
    c: V3,
    x: V3,
    y: V3,
    z: V3,
    s: [f64; 3],
    seed: u64,
    var: usize,
}

pub struct Recipe {
    id: String,
    level: u32,
    edge: f64,
    sid: String,
    motifs: Vec<Motif>,
    seed: i64,
    child: Option<String>,
    /// lattice seed key: the recipe's family (`tissue.<organ>`), so L3 and L4 place the same villi / fibres
    family: String,
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    let s = i.spec;
    let r = s.recipe.as_ref().ok_or_else(|| format!("generator {}: no recipe in generator.json", s.id))?;
    if let Some(cfg) = r.get("retina") {
        return retina::make(i, cfg);
    }
    let mut motifs = parse_motifs(r)?;
    if let Some(cfg) = r.get("plexus") {
        plexus::append(&mut motifs, cfg, i.structure_id)?;
    }
    let family = r.get("family").and_then(|x| x.as_str()).map(|x| x.to_string()).unwrap_or_else(|| s.id.rsplitn(2, '.').last().unwrap_or(&s.id).to_string());
    for m in &mut motifs {
        if let Some(def) = m.islet.as_mut().filter(|_| s.level == 4) {
            def.prepare(i)?;
            for t in def.shapes.iter().map(|x| x.template.as_str()).chain(["ball", islet::CORE]) {
                if !i.templates.contains_key(t) && !s.templates.iter().any(|x| x.name == t) {
                    return Err(format!("generator {}: missing islet cell template {t}", s.id));
                }
            }
        }
        if m.levels.contains(&s.level) && m.cilia.is_some() && !i.templates.contains_key("cilia_tuft") && !s.templates.iter().any(|x| x.name == "cilia_tuft") {
            return Err(format!("generator {}: motif {} has cilia but no cilia_tuft template", s.id, m.name));
        }
        if m.levels.contains(&s.level) && m.rbc.is_some() && !i.templates.contains_key("rbc") && !s.templates.iter().any(|x| x.name == "rbc") {
            return Err(format!("generator {}: network motif {} has red cells but no rbc template", s.id, m.name));
        }
        if m.levels.contains(&s.level) && m.rbc.as_ref().is_some_and(|r| r.wbc > 0.0 || r.plt > 0.0) && !i.templates.contains_key("ball") && !s.templates.iter().any(|x| x.name == "ball") {
            return Err(format!("generator {}: network motif {} has white cells or platelets but no ball template", s.id, m.name));
        }
        if m.levels.contains(&s.level) && m.kind == Kind::Lobule {
            for (_, tpl, _) in lobule::LOB_BATCHES.iter() {
                if let Some(t) = tpl {
                    if !i.templates.contains_key(*t) && !s.templates.iter().any(|x| x.name == *t) {
                        return Err(format!("generator {}: lobule motif {} needs template {t}", s.id, m.name));
                    }
                }
            }
        }
        if m.levels.contains(&s.level) {
            if let (Kind::Neuron, Some(np)) = (m.kind, m.neu.as_ref()) {
                for t in [np.soma_tpl.as_str(), "ball"] {
                    if !i.templates.contains_key(t) && !s.templates.iter().any(|x| x.name == t) {
                        return Err(format!("generator {}: neuron motif {} needs template {t}", s.id, m.name));
                    }
                }
            }
        }
        if m.levels.contains(&s.level) {
            for v in &m.variants {
                if let Some(t) = &v.template {
                    if !i.templates.contains_key(t) && !s.templates.iter().any(|x| &x.name == t) {
                        return Err(format!("generator {}: motif {} uses template {t} that is not listed", s.id, m.name));
                    }
                }
            }
        }
    }
    Ok(Box::new(Recipe { id: s.id.clone(), level: s.level, edge: s.tile_edge_m, sid: i.structure_id.to_string(), motifs, seed: 0, child: s.children.first().cloned(), family }))
}

/// Depth and outward normal at p (normal None where the distance field is flat, i.e. clamped deep inside).
struct Probe<'a> {
    body: &'a dyn BodyQuery,
    h: f64,
}

impl Probe<'_> {
    #[inline]
    fn sd(&self, p: V3) -> f64 {
        self.body.field("signed_distance", p).map(|v| v[0]).unwrap_or(f64::NAN)
    }
    fn depth(&self, p: V3) -> f64 {
        -self.sd(p)
    }
    fn normal(&self, p: V3) -> Option<V3> {
        let h = self.h;
        let g = [
            self.sd([p[0] + h, p[1], p[2]]) - self.sd([p[0] - h, p[1], p[2]]),
            self.sd([p[0], p[1] + h, p[2]]) - self.sd([p[0], p[1] - h, p[2]]),
            self.sd([p[0], p[1], p[2] + h]) - self.sd([p[0], p[1], p[2] - h]),
        ];
        let l = dot(g, g).sqrt();
        if !(l > 1e-3 * h) || !l.is_finite() {
            return None;
        }
        Some(mul(g, 1.0 / l))
    }
    fn axis(&self, p: V3) -> Option<V3> {
        let a = self.body.field("tissue_axis", p)?;
        if a.iter().all(|x| x.is_finite()) && dot(a, a) > 0.25 {
            Some(norm(a))
        } else {
            None
        }
    }
    fn axis0(&self) -> V3 {
        match self.body.field("tissue_axis0", [0.0, 0.0, 0.0]) {
            Some(a) if a.iter().all(|x| x.is_finite()) && dot(a, a) > 0.25 => norm(a),
            _ => [0.0, 0.0, 1.0],
        }
    }
}

/// Unit vector perpendicular to z (any).
fn perp(z: V3) -> V3 {
    let r = if z[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else if z[1].abs() < 0.6 { [0.0, 1.0, 0.0] } else { [0.0, 0.0, 1.0] };
    norm(cross(z, r))
}

/// The depth row is global, so the two plies alternate across tile seams.
fn fibre_frame(axis: V3, weave: Option<(i64, f64)>) -> (V3, V3, V3) {
    let across = perp(axis);
    let along = match weave {
        Some((ply, angle)) => rot_about(axis, across, if ply == 0 { angle } else { -angle }),
        None => axis,
    };
    (along, across, cross(along, across))
}

fn in_lobe(m: &Motif, body: &dyn BodyQuery, q: V3) -> bool {
    match m.pituitary {
        None => true,
        Some((plane, back)) => body.male().is_some_and(|male| (q[2] < plane[usize::from(male)]) == back),
    }
}

fn rot_about(v: V3, k: V3, a: f64) -> V3 {
    let (s, c) = a.sin_cos();
    add(add(mul(v, c), mul(cross(k, v), s)), mul(k, dot(k, v) * (1.0 - c)))
}

/// Seeded unit vector.
fn rand_dir(seed: u64, n: i64) -> V3 {
    let z = 2.0 * u(seed, n) - 1.0;
    let a = TAU * u(seed, n + 1);
    let r = (1.0 - z * z).max(0.0).sqrt();
    [r * a.cos(), r * a.sin(), z]
}

impl Recipe {
    fn lseed(&self, lattice: &str) -> LatticeSeed {
        LatticeSeed::new(self.seed, &self.family, &self.sid, (fnv1a64(lattice) & 0x7fff_ffff) as i64)
    }

    fn pick_variant(m: &Motif, r: f64) -> usize {
        let mut acc = 0.0;
        for (k, v) in m.variants.iter().enumerate().skip(1) {
            acc += v.frac;
            if r < acc {
                return k;
            }
        }
        0
    }

    /// Instances of a sheet / scatter motif whose anchors lie in [lo, hi] (no ownership test).
    fn instances(&self, m: &Motif, pr: &Probe, lo: V3, hi: V3) -> Vec<Inst> {
        if !m.paths.is_empty() {
            // A higher-priority neighbour can tilt in from outside the tile.
            // Apply the same finite-radius test to cores and epithelial covers.
            let pad=[m.size[2]+m.size[0]+5e-6;3];
            let all=self.candidates(m,pr,sub(lo,pad),add(hi,pad));
            return relief::spaced(all,lo,hi);
        }
        self.candidates(m,pr,lo,hi)
    }

    fn candidates(&self,m:&Motif,pr:&Probe,lo:V3,hi:V3)->Vec<Inst>{
        if m.islet.as_ref().is_some_and(|cfg| cfg.exclude_structures.contains(&self.sid)) {
            return Vec::new();
        }
        let ls = self.lseed(&m.lattice);
        let p = m.pitch;
        let mut out = vec![];
        // a sheet anchor may move by up to half a pitch when it is projected onto the iso-depth
        // a group member may sit up to half the group's length from its site
        let g = match (m.kind, m.group) {
            // A villus is owned at its centre, not its mucosal foot.
            // Include both projection steps and the 325 um offset, even
            // when the foot and the centre are several L4 tiles apart.
            (Kind::Sheet, _) if m.name == "villus" && m.protrude =>
                p + 0.5 * m.size[2] * (1.0 + 0.5 * m.size_jit),
            (Kind::Sheet, _) => 0.5 * p,
            (_, Some((_, n1, step))) => if n1 <= 5 { 1.0 * step } else { 0.5 * (n1 as f64 - 1.0) * step + 0.25 * step },
            _ => 0.0,
        };
        // a cell moved onto a ring moves by up to half a ring spacing
        let g = g + m.around.as_ref().map(|ar| ring_reach(ar) + 1e-9).unwrap_or(0.0);
        // onto a septum: a cell moves by up to a sac's radius (the sac centres come from a box a sac wider again)
        let sacs: Vec<V3> = match m.walls {
            Some(w) if matches!(m.kind, Kind::Scatter) => {
                let wm = &self.motifs[w];
                let r = wm.size[0].max(wm.size[1]).max(wm.size[2]) * (1.0 + wm.size_jit);
                let gw = g + 2.0 * r;
                self.instances(wm, pr, [lo[0] - gw, lo[1] - gw, lo[2] - gw], [hi[0] + gw, hi[1] + gw, hi[2] + gw]).iter().map(|q| q.c).collect()
            }
            _ => vec![],
        };
        let g = g + if sacs.is_empty() { 0.0 } else { let wm = &self.motifs[m.walls.unwrap()]; wm.size[0].max(wm.size[1]).max(wm.size[2]) * (1.0 + wm.size_jit) };
        // other scatters' cells to keep out of
        let obst = if matches!(m.kind, Kind::Scatter) { self.obstacles(m, pr, lo, hi, g) } else { vec![] };
        let inside_of = match (&m.within, m.kind) {
            (Some((v, inset)), Kind::Scatter) => Some(self.solids(v, -inset, pr, lo, hi, g)),
            _ => None,
        };
        let blocked = |c: V3| in_obstacle(&obst, c) || inside_of.as_ref().is_some_and(|w| !in_obstacle(w, c));
        let i0 = |a: usize| ((lo[a] - g) / p).floor() as i64;
        let i1 = |a: usize| ((hi[a] + g) / p).floor() as i64;
        for i in i0(0)..=i1(0) {
            for j in i0(1)..=i1(1) {
                for k in i0(2)..=i1(2) {
                    let sd = ls.cell(i, j, k);
                    if u(sd, 0) >= m.prob {
                        continue;
                    }
                    let q = [
                        (i as f64 + 0.5 + m.jitter * (u(sd, 1) - 0.5) * 2.0) * p,
                        (j as f64 + 0.5 + m.jitter * (u(sd, 2) - 0.5) * 2.0) * p,
                        (k as f64 + 0.5 + m.jitter * (u(sd, 3) - 0.5) * 2.0) * p,
                    ];
                    // around a column: onto its nearest ring (the radial unit vector kept to set the cell's frame)
                    let (q, radial) = match &m.around {
                        Some(ar) => self.onto_ring(ar, pr, q),
                        None => (q, None),
                    };
                    if radial.is_none() && m.around.as_ref().is_some_and(|ar| ar.only) {
                        continue;
                    }
                    // (only for ring cells: other callers - lung walls, covers - need the neighbours just outside)
                    if m.around.is_some() && !(q[0] >= lo[0] - g && q[0] < hi[0] + g && q[1] >= lo[1] - g && q[1] < hi[1] + g && q[2] >= lo[2] - g && q[2] < hi[2] + g) {
                        continue;
                    }
                    let d = pr.depth(q);
                    if !d.is_finite() || !in_lobe(m, pr.body, q) {
                        continue;
                    }
                    let js = 1.0 + m.size_jit * (2.0 * u(sd, 4) - 1.0);
                    let var = Self::pick_variant(m, u(sd, 5));
                    let sm = m.variants[var].size_mul;
                    let s = [m.size[0] * js * sm[0], m.size[1] * js * sm[1], m.size[2] * sm[2] * (1.0 + 0.5 * m.size_jit * (2.0 * u(sd, 6) - 1.0))];
                    match m.kind {
                        Kind::Sheet => {
                            if (d - m.at).abs() >= 0.5 * p {
                                continue;
                            }
                            let Some(n) = pr.normal(q) else { continue };
                            // move to the iso-depth: sd(q') = -at, sd grows along n
                            let ps = add(q, mul(n, d - m.at));
                            // one Newton refinement step (the field is not exactly a distance on curved walls)
                            let ps = add(ps, mul(n, (-m.at - pr.sd(ps)).clamp(-0.5 * p, 0.5 * p)));
                            if !ps.iter().all(|x| x.is_finite()) {
                                continue;
                            }
                            if !(ps[0] >= lo[0] - g && ps[0] < hi[0] + g && ps[1] >= lo[1] - g && ps[1] < hi[1] + g && ps[2] >= lo[2] - g && ps[2] < hi[2] + g) {
                                continue;
                            }
                            // Apply the same wall and clearance gate to the L3 villus,
                            // its L4 epithelial cover and the capillary within it.
                            if let Some(wall) = m.plexus_normal {
                                let tip = sub(ps, mul(n, s[2]));
                                if dot(n, wall) < 0.5 || !(pr.depth(tip) > m.at + 0.5 * s[2])
                                    || (pr.depth(ps) - m.at).abs() > 1.5e-5 {
                                    continue;
                                }
                            }
                            let z0 = if m.facing_in { mul(n, -1.0) } else { n };
                            // a little tilt so the sheet does not look machined
                            let z = norm(add(z0, mul(rand_dir(sd, 7), m.tilt * 0.5)));
                            let x0 = match pr.axis(ps) {
                                Some(a) if matches!(m.orient, Orient::Axis | Orient::Circ) => {
                                    let t = sub(a, mul(z, dot(a, z)));
                                    if dot(t, t) > 1e-6 {
                                        let t = norm(t);
                                        if m.orient == Orient::Circ { norm(cross(z, t)) } else { t }
                                    } else {
                                        perp(z)
                                    }
                                }
                                _ => rot_about(perp(z), z, TAU * u(sd, 9)),
                            };
                            let y = cross(z, x0);
                            let c = if m.protrude { add(ps, mul(z, 0.5 * s[2])) } else { add(ps, mul(z, -0.5 * s[2])) };
                            out.push(Inst { c, x: x0, y, z, s, seed: sd, var });
                        }
                        _ => {
                            if d < m.d0 || d > m.d1 {
                                continue;
                            }
                            let x = match m.orient {
                                Orient::Random => rand_dir(sd, 7),
                                Orient::Axis => pr.axis(q).unwrap_or_else(|| rand_dir(sd, 7)),
                                Orient::Normal => pr.normal(q).unwrap_or_else(|| rand_dir(sd, 7)),
                                Orient::Circ => match (pr.axis(q), pr.normal(q)) {
                                    (Some(a), Some(n)) => {
                                        let c = cross(n, a);
                                        if dot(c, c) > 1e-4 { norm(c) } else { rand_dir(sd, 7) }
                                    }
                                    _ => rand_dir(sd, 7),
                                },
                            };
                            let x = norm(add(x, mul(rand_dir(sd, 11), m.tilt)));
                            let y = rot_about(perp(x), x, TAU * u(sd, 9));
                            let z = cross(x, y);
                            // on a ring: long axis along the column, flat across the radius (z radial)
                            let (x, y, z) = match radial {
                                Some((ax, e)) => {
                                    let xr = norm(add(ax, mul(cross(ax, e), m.tilt * (2.0 * u(sd, 11) - 1.0))));
                                    let zr = norm(sub(e, mul(xr, dot(e, xr))));
                                    (xr, cross(zr, xr), zr)
                                }
                                None => (x, y, z),
                            };
                            // on a septum: lying on the wall between the two nearest sacs, on a random side, its base
                            // WALL_OFF off the mid-plane (clear of the capillaries and the thin type I cells)
                            let (q, x, y, z) = if m.walls.is_some() {
                                let Some((pw, _, (a, b))) = onto_wall(q, &sacs) else { continue };
                                let n = norm(sub(sacs[b], sacs[a]));
                                let z = if u(sd, 14) < 0.5 { n } else { mul(n, -1.0) };
                                let x = rot_about(perp(z), z, TAU * u(sd, 9));
                                let c = add(pw, mul(z, WALL_OFF + 0.5 * s[2]));
                                if !pr.depth(c).is_finite() {
                                    continue;
                                }
                                // clear of the sac's edges and corners: the cell's centre and the ends of its long axes
                                // all still face this wall (one near a corner would cut through the neighbouring wall)
                                let y = cross(z, x);
                                let same = |p: V3| onto_wall(p, &sacs).is_some_and(|w| w.2 == (a, b));
                                if !same(c) || ![(x, 0.5 * s[0]), (y, 0.5 * s[1])].iter().all(|&(e, h)| same(add(c, mul(e, h))) && same(add(c, mul(e, -h)))) {
                                    continue;
                                }
                                (c, x, y, z)
                            } else {
                                (q, x, y, z)
                            };
                            match m.group {
                                None => {
                                    if !blocked(q) {
                                        out.push(Inst { c: q, x, y, z, s, seed: sd, var });
                                    }
                                }
                                Some((n0, n1, step)) => {
                                    // a compact cluster - a pair, a triangle, a tetrad, a tetrad and one more on top (a
                                    // straight stack read as caterpillars, Neon) - members `step` apart across their flat
                                    // side (x), 1.25 step along y and 1.1 step along z (the cells' longer axes), each nudged a
                                    // little; past five two staggered rows along x. The group's size draw (u 13) and member seeds depend
                                    // only on the site, so a nucleus motif on the same lattice puts one nucleus in each
                                    let n = n0 + ((u(sd, 13) * (n1 - n0 + 1) as f64) as u32).min(n1 - n0);
                                    const CLUSTER: [&[[f64; 3]]; 5] = [
                                        &[[0.0, 0.0, 0.0]],
                                        &[[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]],
                                        &[[-0.5, -0.29, 0.0], [0.5, -0.29, 0.0], [0.0, 0.58, 0.0]],
                                        &[[-0.5, -0.5, 0.0], [0.5, -0.5, 0.0], [-0.5, 0.5, 0.0], [0.5, 0.5, 0.0]],
                                        &[[-0.5, -0.5, -0.4], [0.5, -0.5, -0.4], [-0.5, 0.5, -0.4], [0.5, 0.5, -0.4], [0.0, 0.0, 0.6]],
                                    ];
                                    for t in 0..n {
                                        let ms = mix(sd, 1000 + t as i64);
                                        let o = if n as usize <= CLUSTER.len() {
                                            CLUSTER[n as usize - 1][t as usize]
                                        } else {
                                            // two staggered rows along x (a single file of 6-8 osteoclast nuclei read as a
                                            // caterpillar, Neon)
                                            let (col, row) = ((t / 2) as f64, (t % 2) as f64);
                                            [col - 0.5 * ((n as f64 / 2.0).ceil() - 1.0) + 0.25 * row - 0.125, row - 0.5, 0.0]
                                        };
                                        let jx = 0.12 * (2.0 * u(ms, 1) - 1.0);
                                        let jy = 0.12 * (2.0 * u(ms, 2) - 1.0);
                                        let off = add(add(mul(x, o[0] * step), mul(y, (o[1] + jx) * 1.25 * step)), mul(z, (o[2] + jy) * 1.1 * step));
                                        let c = add(q, off);
                                        let dm = pr.depth(c);
                                        if !dm.is_finite() || dm < m.d0 || dm > m.d1 || blocked(c) {
                                            continue;
                                        }
                                        out.push(Inst { c, x, y, z, s, seed: ms, var });
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        out
    }

    /// `avoid`: the instances of the motifs `m` keeps out of, near the box `lo`-`hi` widened by `g` (centre, unit axes,
    /// half sizes grown by the margin)
    fn obstacles(&self, m: &Motif, pr: &Probe, lo: V3, hi: V3, g: f64) -> Vec<(V3, [V3; 3], [f64; 3])> {
        match &m.avoid {
            Some((v, margin)) => self.solids(v, *margin, pr, lo, hi, g),
            None => vec![],
        }
    }

    /// The instances of the scatter motifs `v` near the box `lo`-`hi` widened by `g`, as (centre, unit axes, half sizes
    /// grown by `margin`; a negative margin shrinks them)
    fn solids(&self, v: &[usize], margin: f64, pr: &Probe, lo: V3, hi: V3, g: f64) -> Vec<(V3, [V3; 3], [f64; 3])> {
        let margin = &margin;
        let mut o = vec![];
        for &a in v {
            let am = &self.motifs[a];
            let r = am.size[0].max(am.size[1]).max(am.size[2]) * (1.0 + am.size_jit) + am.group.map(|(_, n1, st)| n1 as f64 * st).unwrap_or(0.0) + margin.max(0.0) + g;
            for i in self.instances(am, pr, [lo[0] - r, lo[1] - r, lo[2] - r], [hi[0] + r, hi[1] + r, hi[2] + r]) {
                o.push((i.c, [i.x, i.y, i.z], [(0.5 * i.s[0] + margin).max(1e-9), (0.5 * i.s[1] + margin).max(1e-9), (0.5 * i.s[2] + margin).max(1e-9)]));
            }
        }
        o
    }

    /// `around`: the nearest column of the fibre lattice `ar.lattice` (columns along the global axis, laid out as in
    /// `fibres`), and `q` moved radially onto the nearest ring around it when within `r1`. Returns the point and, when
    /// on a ring, (column axis, radial unit vector).
    fn onto_ring(&self, ar: &Around, pr: &Probe, q: V3) -> (V3, Option<(V3, V3)>) {
        let a = pr.axis0();
        let (bb, cc, x, y, cb, cv) = self.nearest_column(ar, a, q);
        let r = ((x - cb).powi(2) + (y - cv).powi(2)).sqrt();
        if let Some([inner, outer]) = ar.shell {
            let frame = if r >= inner && r < outer && r > 1e-12 {
                Some((a, norm(add(mul(bb, x - cb), mul(cc, y - cv)))))
            } else { None };
            return (q, frame);
        }
        if r > ar.r1 || r < 1e-12 {
            return (q, None);
        }
        // the nearest ring, or the last one inside r1
        let k = ((r - ar.r0) / ar.ring).round().min(((ar.r1 - ar.r0) / ar.ring).floor()).max(0.0);
        let rr = ar.r0 + k * ar.ring;
        let e = norm(add(mul(bb, (x - cb) / r), mul(cc, (y - cv) / r)));
        (add(q, mul(e, rr - r)), Some((a, e)))
    }

    /// The column of the fibre lattice `ar.lattice` (columns along `a`, laid out as in `fibres`) nearest to `q`: the
    /// cross-section frame (bb, cc), q's coordinates in it (x, y) and the column's (cb, cv).
    fn nearest_column(&self, ar: &Around, a: V3, q: V3) -> (V3, V3, f64, f64, f64, f64) {
        let bb = perp(a);
        let cc = cross(a, bb);
        let ls = self.lseed(&ar.lattice);
        let (x, y) = (dot(q, bb), dot(q, cc));
        let (i0, j0) = ((x / ar.pitch).floor() as i64, (y / ar.pitch).floor() as i64);
        let mut best = (f64::MAX, x, y);
        for i in i0 - 1..=i0 + 1 {
            for j in j0 - 1..=j0 + 1 {
                let sd = ls.cell(i, j, 0);
                let cb = (i as f64 + 0.5 + ar.jitter * (2.0 * u(sd, 1) - 1.0)) * ar.pitch;
                let cv = (j as f64 + 0.5 + ar.jitter * (2.0 * u(sd, 2) - 1.0)) * ar.pitch;
                let r2 = (x - cb).powi(2) + (y - cv).powi(2);
                if r2 < best.0 {
                    best = (r2, cb, cv);
                }
            }
        }
        (bb, cc, x, y, best.1, best.2)
    }

    fn emit_inst(&self, m: &Motif, inst: &Inst, corner: V3, batches: &mut [Batch], base: usize, n_r: i64) {
        let b = &mut batches[base + inst.var];
        let v = &m.variants[inst.var];
        if b.prim == Prim::Tube {
            let h = mul(inst.x, 0.5 * inst.s[0]);
            push_tube(b, &[sub(inst.c, h), add(inst.c, h)], 0.5 * inst.s[1], corner, [v.class, 0.0, 0.0, 0.0], u(inst.seed, n_r));
            // a scattered piece (an arteriole, a trabecula): both ends free
            b.mark_tube_ends(3);
        } else {
            if self.level == 4 && v.template.as_deref() == Some("villus_profile") {
                // The cover still uses the intact envelope. Only the core recedes.
                let t = self.motifs.iter().find(|q| q.name == "villus_epithelium").map_or(0., |q| q.cell[2]);
                push_mesh(b, mul(inst.x, inst.s[0] - 2.*t), mul(inst.y, inst.s[1] - 2.*t),
                    mul(inst.z, inst.s[2] - t), sub(inst.c, mul(inst.z, 0.5*t)), corner,
                    // The exposed core must not acquire the solid-cell depth cap:
                    // its far wall sits behind the loop and lacteal in section.
                    [v.class, u(inst.seed, 12), 0., 40.], u(inst.seed, n_r));
                return;
            }
            let w = if m.inside { 40.0 } else { 0.0 };
            push_mesh(b, mul(inst.x, inst.s[0]), mul(inst.y, inst.s[1]), mul(inst.z, inst.s[2]), inst.c, corner, [v.class, u(inst.seed, 12), 0.0, w], u(inst.seed, n_r));
        }
    }

    fn fibres(&self, m: &Motif, pr: &Probe, tile: [i64; 3], b: &mut Batch, corner: V3) {
        let (lo, hi) = tile_box(tile, self.edge);
        let (a, bb, cc) = fibre_frame(pr.axis0(), m.weave);
        let ls = self.lseed(&m.lattice);
        let bls = m.bundle.as_ref().map(|bu| self.lseed(&bu.lattice));
        // projections of the tile box
        let mut rb = (f64::MAX, f64::MIN);
        let mut rc = rb;
        let mut ra = rb;
        for k in 0..8 {
            let q = [if k & 1 == 0 { lo[0] } else { hi[0] }, if k & 2 == 0 { lo[1] } else { hi[1] }, if k & 4 == 0 { lo[2] } else { hi[2] }];
            let (x, y, z) = (dot(q, bb), dot(q, cc), dot(q, a));
            rb = (rb.0.min(x), rb.1.max(x));
            rc = (rc.0.min(y), rc.1.max(y));
            ra = (ra.0.min(z), ra.1.max(z));
        }
        let p = m.pitch;
        // pieces no longer than a tile: a piece is emitted only by the tile holding its start, so a 3 mm osteon piece
        // at L4 (0.16 mm tiles) would vanish whenever that tile is not loaded
        let seg = m.seg.min(self.edge);
        let step = (seg / 6.0).min(self.edge / 3.0).max(1e-7);
        // a crimped fibre: eight points a wave (six read as zig-zags; ten cost a 15 fps dip on the valve), and pieces end
        // to end (the 1.5 % gap between pieces read as seams)
        let step = m.crimp.map(|c| step.min(c.0 / 8.0)).unwrap_or(step);
        let reach = if m.continuous || m.crimp.is_some() { 1.0 } else { 0.985 };
        for i in ((rb.0 / p).floor() as i64 - 1)..=((rb.1 / p).floor() as i64 + 1) {
            if m.weave.is_some_and(|(ply, _)| i.rem_euclid(2) != ply) {
                continue;
            }
            for j in ((rc.0 / p).floor() as i64 - 1)..=((rc.1 / p).floor() as i64 + 1) {
                let sd = ls.cell(i, j, 0);
                if u(sd, 0) >= m.prob {
                    continue;
                }
                let cb = (i as f64 + 0.5 + m.jitter * (2.0 * u(sd, 1) - 1.0)) * p;
                let ccv = (j as f64 + 0.5 + m.jitter * (2.0 * u(sd, 2) - 1.0)) * p;
                if let (Some(bu), Some(bl)) = (&m.bundle, &bls) {
                    // inside a bundle: within radius of the nearest bundle column centre
                    let (bi, bj) = ((cb / bu.pitch).floor() as i64, (ccv / bu.pitch).floor() as i64);
                    let mut inside = false;
                    'n: for di in -1..=1 {
                        for dj in -1..=1 {
                            let s2 = bl.cell(bi + di, bj + dj, 0);
                            let ob = ((bi + di) as f64 + 0.5 + bu.jitter * (2.0 * u(s2, 1) - 1.0)) * bu.pitch;
                            let oc = ((bj + dj) as f64 + 0.5 + bu.jitter * (2.0 * u(s2, 2) - 1.0)) * bu.pitch;
                            let rr = bu.radius * (0.8 + 0.4 * u(s2, 3));
                            if (cb - ob).powi(2) + (ccv - oc).powi(2) < rr * rr {
                                inside = true;
                                break 'n;
                            }
                        }
                    }
                    if !inside {
                        continue;
                    }
                }
                let off = u(sd, 3) * seg;
                let rad = m.radius * (1.0 + m.size_jit * (2.0 * u(sd, 4) - 1.0));
                let base = add(mul(bb, cb), mul(cc, ccv));
                for k in (((ra.0 - off) / seg).floor() as i64 - 1)..=(((ra.1 - off) / seg).floor() as i64) {
                    let a0 = k as f64 * seg + off;
                    let start = add(base, mul(a, a0));
                    if !owned(start, tile, self.edge) {
                        continue;
                    }
                    // sample along the segment, emit runs inside the depth range
                    let n = (seg / step).ceil() as usize;
                    let mut run: Vec<V3> = vec![];
                    let ss = crate::genseed::mix(sd, k);
                    // striation phase: each fibre its own (neighbouring fibres' sarcomeres are not in register)
                    let phase = u(sd, 6) * 1024.0;
                    // crimp: waving in a plane near a common one, near a common phase (the crimp bands of a bundle)
                    let wave = m.crimp.map(|(lam, amp)| (lam, amp, rot_about(bb, a, 0.35 * (2.0 * u(sd, 8) - 1.0)), 0.6 * (2.0 * u(sd, 9) - 1.0)));
                    // rounded ends only where the fibre leaves the tissue (b.tube_caps): a piece's ends at its joints
                    // with the pieces before and after stay open, as a rounded end there pokes into the next piece
                    let flush = |run: &mut Vec<V3>, b: &mut Batch, caps: u8| {
                        if run.len() >= 2 {
                            if m.continuous && matches!(self.family.as_str(),"tissue.white_matter"|"tissue.spinal_cord") {
                                specialties::tract(b, run, rad, corner, a, sd, u(ss, 5), self.level, caps);
                                run.clear();
                                return;
                            }
                            push_tube(b, run, rad, corner, [m.variants[0].class, 0.0, 0.0, 0.0], u(ss, 5));
                            b.mark_tube_ends(caps);
                            if m.sarc > 0.0 {
                                for q in run.iter() {
                                    let t = (dot(*q, a) / m.sarc + phase).rem_euclid(1024.0);
                                    b.drug_xi.push(-(2.0 + t) as f32);
                                }
                            }
                        }
                        run.clear();
                    };
                    let mut start_cap = 0u8;
                    for t in 0..=n {
                        let sl = seg * t as f64 / n as f64 * reach;
                        let mut q = add(start, mul(a, sl));
                        if let Some((lam, amp, dir, ph)) = wave {
                            let phase = TAU * (a0 + sl) / lam + ph;
                            q = add(q, wave_offset(a, dir, phase, amp, m.helical));
                        }
                        let d = pr.depth(q);
                        if d.is_finite() && d >= m.d0 && d <= m.d1 && in_lobe(m, pr.body, q) {
                            if run.is_empty() {
                                start_cap = (t > 0) as u8;
                            }
                            run.push(q);
                        } else {
                            flush(&mut run, b, start_cap | 2);
                        }
                    }
                    flush(&mut run, b, start_cap);
                }
            }
        }
    }

    /// A connected vessel network (capillary beds): junctions on a jittered lattice, each linked to its next neighbour in
    /// each of the three lattice directions by a gently bowed tube. `orient: axis` turns the lattice onto the structure's
    /// global axis (muscle: capillaries run along the fibres, `along` pitches between junctions, with cross links of
    /// probability `cross`); otherwise the lattice is the world grid and the bed is an even 3D mesh. A link is drawn by
    /// the tile owning its first junction and only where both junctions and its middle lie in the depth range, so the
    /// network continues from tile to tile. The same links are the graph a flow solver works on.
    fn network(&self, m: &Motif, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>, base: usize, rbc_b: Option<usize>, blood_b: Option<(usize, usize)>, corner: V3) {
        let (lo, hi) = tile_box(tile, self.edge);
        if let Some(parent) = m.parent.filter(|&p| self.motifs[p].plexus_normal.is_some()) {
            self.choroidal_loops(m, &self.motifs[parent], pr, tile, out, base, rbc_b, corner);
            return;
        }
        let whorls = endocrine::medullary_obstacles(self, pr, lo, hi);
        let mut bed = islet::Bed::new(self, pr, m, lo, hi);
        // A neighbouring owner can send a curved link into the cell tile.
        let mut cortex = endocrine::Clearance::new(self, m);
        let halo = cortex.as_ref().map_or_else(|| bed.as_ref().map_or(0., |b| b.halo),
            |c| c.reach() + 2. * m.pitch);
        let frame: [V3; 3] = if m.orient == Orient::Axis {
            let a = pr.axis0();
            let bb = perp(a);
            [bb, cross(a, bb), a]
        } else {
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        };
        let sp = [m.pitch, m.pitch, m.pitch * m.along];
        let ls = self.lseed(&m.lattice);
        let mut rng = [(f64::MAX, f64::MIN); 3];
        for k in 0..8 {
            let q = [if k & 1 == 0 { lo[0] } else { hi[0] }, if k & 2 == 0 { lo[1] } else { hi[1] }, if k & 4 == 0 { lo[2] } else { hi[2] }];
            for d in 0..3 {
                let x = dot(q, frame[d]);
                rng[d] = (rng[d].0.min(x), rng[d].1.max(x));
            }
        }
        let node = |i: i64, j: i64, k: i64| -> V3 {
            let sd = ls.cell(i, j, k);
            let c = [i, j, k];
            let mut p = [0.0; 3];
            for d in 0..3 {
                let t = (c[d] as f64 + 0.5 + m.jitter * (2.0 * u(sd, 1 + d as i64) - 1.0)) * sp[d];
                p = add(p, mul(frame[d], t));
            }
            p
        };
        let inr = |q: V3| {
            let d = pr.depth(q);
            d.is_finite() && d >= m.d0 && d <= m.d1
        };
        let class = m.variants[0].class;
        // Both geometries use exactly the same oxygen/drug and RBC slot convention.
        let mut emit = |pts: &[V3], e: V3, rad: f64, sd: u64, d: usize| {
            push_tube(&mut out[base], pts, rad, corner, [class, 0.0, 0.0, 0.0], u(sd, 50 + d as i64));
            if let (Some(rp), Some(ri)) = (m.rbc.as_ref(), rbc_b) {
                // Preserve very short junctions but do not squeeze an RBC onto one.
                if m.septal_mesh && dot(e,e) < rp.t*rp.t { return; }
                // A full six animation intervals on a short ring
                // would pack a cell into every ~2 µm. Two chords
                // follow its shallow bend without that crowding.
                let short;
                let pts = if d>=9 {
                    short = [pts[0], pts[3], pts[6]];
                    &short[..]
                } else { &pts[..] };
                // red cells single file along the link, downstream along the bed's flow direction (the
                // structure's axis for an axis bed, a fixed slant otherwise). Each of the link's straight
                // segments holds a whole number of cells; all share one period, so a cell leaving a segment
                // is the next segment's first cell (detail.wgsl: params z = speed, w = -spacing, y = phase)
                let flow = if m.orient == Orient::Axis { frame[2] } else { norm([1.0, 0.7, 0.4]) };
                let fwd = dot(e, flow) >= 0.0;
                let s0 = rp.vol / (rp.hct * std::f64::consts::PI * rad * rad);
                // the period comes from the link's mean cell spacing (length / whole cells), so the cells' mean
                // speed along the link is the target speed: a segment shorter than s0 still holds one cell, and
                // a period from s0 slowed short-segment beds (cortex drew 79 % of its speed)
                let (mut l_tot, mut n_tot) = (0.0f64, 0i64);
                for k in 0..pts.len() - 1 {
                    let sv = sub(pts[k + 1], pts[k]);
                    let sl = dot(sv, sv).sqrt();
                    if sl >= 1e-9 {
                        l_tot += sl;
                        n_tot += (sl / s0).round().max(1.0) as i64;
                    }
                }
                let s_mean = if n_tot > 0 { l_tot / n_tot as f64 } else { s0 };
                let period = s_mean / (by_sex(rp.v, pr.body.male()) * (0.7 + 0.6 * u(sd, 60 + d as i64)));
                let phase = u(sd, 61 + d as i64);
                let dd = rp.d.min(1.7 * rad);
                // the link's cell slots in flow order: (anchor, flow axis, side, up, spacing, seed, index)
                let mut slots: Vec<(V3, V3, V3, V3, f64, u64, i64)> = vec![];
                for k in 0..pts.len() - 1 {
                    let (a0, a1) = if fwd { (pts[k], pts[k + 1]) } else { (pts[pts.len() - 1 - k], pts[pts.len() - 2 - k]) };
                    let sv = sub(a1, a0);
                    let sl = dot(sv, sv).sqrt();
                    if sl < 1e-9 {
                        continue;
                    }
                    let dir = mul(sv, 1.0 / sl);
                    let n = (sl / s0).round().max(1.0) as i64;
                    let sp = sl / n as f64;
                    let side = perp(dir);
                    let up = cross(dir, side);
                    let cs = mix(sd, 70 + d as i64 * 64 + k as i64 * 8);
                    for i in 0..n {
                        slots.push((add(a0, mul(dir, i as f64 * sp)), dir, side, up, sp, cs, i));
                    }
                }
                let nn = slots.len();
                // white cells take red cells' places; platelets ride in the plasma half way to the next cell
                let wbc_at: Vec<usize> = match blood_b {
                    Some(_) => (0..nn).filter(|&j| u(slots[j].5, 1000 + slots[j].6) < rp.wbc).collect(),
                    None => vec![],
                };
                let plt_at: Vec<usize> = match blood_b {
                    Some(_) => (0..nn).filter(|&j| u(slots[j].5, 3000 + slots[j].6) < rp.plt).collect(),
                    None => vec![],
                };
                // a rare cell travels the whole link: the file moves one slot per period (detail.wgsl), so the
                // cell is drawn in every slot, each copy shown only in its turn (params y = phase + 1000 + gate,
                // gate = g + 64 N + 4096 inverted; shown when the period count mod N is g). The red cell of a
                // slot hides in the white cell's turn. One white cell per link at most (at 0.15 % of cells a
                // second one is very rare). A rare cell sliding one spacing and snapping back drew the same
                // cell again and again at a cut vessel (Neon). Links of more than 63 cells: not gated
                let gated = nn >= 2 && nn <= 63;
                let gate_y = |g: usize, inv: bool| phase + 1000.0 + g as f64 + 64.0 * nn as f64 + if inv { 4096.0 } else { 0.0 };
                let wbc0 = wbc_at.first().copied();
                let dw = (1.8 * rad).min(1.0e-5);
                for (j, sl) in slots.iter().enumerate() {
                    let &(q, dir, side, up, sp, cs, i) = sl;
                    let prm = |cls: f64, y: f64| [cls, y, sp / period, -sp];
                    match (blood_b, wbc0) {
                        (Some((wi, _)), Some(j0)) if gated => {
                            let g = (j + nn - j0) % nn;
                            push_mesh(&mut out[wi], mul(side, dw), mul(up, dw), mul(dir, 1.4 * dw), q, corner, prm(rp.wbc_class, gate_y(g, false)), u(cs, 2000 + i));
                            push_mesh(&mut out[ri], mul(side, dd), mul(up, dd), mul(dir, rp.t), q, corner, prm(rp.class, gate_y(g, true)), u(cs, i));
                        }
                        (Some((wi, _)), Some(j0)) if j == j0 => {
                            push_mesh(&mut out[wi], mul(side, dw), mul(up, dw), mul(dir, 1.4 * dw), q, corner, prm(rp.wbc_class, phase), u(cs, 2000 + i));
                        }
                        _ => push_mesh(&mut out[ri], mul(side, dd), mul(up, dd), mul(dir, rp.t), q, corner, prm(rp.class, phase), u(cs, i)),
                    }
                    // a platelet: a 2.5 x 0.8 um disc, its local +z the flow axis like the red cells' (detail.wgsl
                    // slides a flowing cell along its z): thin along `up` (with z across the vessel it slid out
                    // through the wall)
                    if let Some((_, pi)) = blood_b {
                        for &j0 in &plt_at {
                            if !gated && j != j0 {
                                continue;
                            }
                            let y = if gated { gate_y((j + nn - j0) % nn, false) } else { phase };
                            let c0 = slots[j0].5;
                            let i0 = slots[j0].6;
                            let ps = add(q, add(mul(dir, 0.5 * sp), mul(side, 0.25 * rad * (2.0 * u(c0, 4000 + i0) - 1.0))));
                            push_mesh(&mut out[pi], mul(side, 2.5e-6), mul(up, 0.8e-6), mul(dir, 2.5e-6), ps, corner, prm(rp.plt_class, y), u(c0, 5000 + i0));
                        }
                    }
                }
            }
        };
        if self.family == "tissue.thyroid" && self.level == 4 && m.name == "capillary" {
            endocrine::baskets(self, pr, tile, m.radius, emit);
            return;
        }
        if self.family=="tissue.salivary" && self.level==4 && m.name=="capillary" {
            musculoskeletal_exocrine::plexus(self, pr, tile, m.radius, emit);
            return;
        }
        if self.family == "tissue.stomach" && m.name == "capillary_3350um" {
            histology::mucosal_loops(self, pr, tile, m.radius, emit);
            return;
        }
        if let Some(w) = m.walls.filter(|_| m.septal_mesh) {
            let parent = &self.motifs[w];
            // Furthest a point can lie from the jittered seed in its own cube.
            let reach = 3f64.sqrt() * (0.5 + parent.jitter) * parent.pitch;
            let g = reach + 3. * m.pitch;
            let sites: Vec<_> = self.instances(parent, pr, sub(lo,[g;3]), add(hi,[g;3]))
                .into_iter().map(|s| (s.c,s.seed)).collect();
            // Several microscopic facets can quantise to one link.
            // Retain the first, in deterministic site order, including its RBC seed.
            let mut edges = std::collections::BTreeSet::new();
            septa::links(&sites, reach, m.pitch, m.jitter, self.lseed("septal_capillary"), lo, hi, |a,b,seed| {
                let mid = mul(add(a,b),0.5);
                let delta = sub(b,a);
                if owned(mid,tile,self.edge) && dot(delta,delta)>1e-20 && inr(a) && inr(b) && inr(mid) {
                    // Snap in body space before the tile-relative f32 conversion.
                    // Rounding after conversion can split one junction across tiles.
                    let snap = |p: V3| p.map(|v| (v*1e9).round() as i64);
                    let (u,v) = (snap(a),snap(b));
                    if u != v && edges.insert((u.min(v), u.max(v))) {
                        let metres = |p: [i64; 3]| p.map(|n| n as f64 * 1e-9);
                        let (a,b) = (metres(u),metres(v));
                        emit(&[a,b],sub(b,a),m.radius,seed,0);
                    }
                }
            });
            return;
        }
        // septa: the sac centres around the tile (vessels are laid onto the walls between them)
        let sacs: Vec<V3> = match m.walls {
            Some(w) => {
                let wm = &self.motifs[w];
                let g = 2.0 * wm.size[0].max(wm.size[1]).max(wm.size[2]) * (1.0 + wm.size_jit) + m.pitch;
                self.instances(wm, pr, [lo[0] - g, lo[1] - g, lo[2] - g], [hi[0] + g, hi[1] + g, hi[2] + g]).iter().map(|q| q.c).collect()
            }
            None => vec![],
        };
        // cells the vessels keep out of (`avoid`: marrow sinusoids run between the fat cells, not through them)
        let mut obst = self.obstacles(m, pr, lo, hi, 2.0 * sp[0].max(sp[1]).max(sp[2]));
        // The preview supplies a basal-surface exclusion. Continue each
        // link around the acinus before deriving blood and oxygen slots.
        let whorls = if self.family == "tissue.prostate_acini" && !obst.is_empty() {
            obst.drain(..).map(|(c,_,half)| (c,half[0])).collect()
        } else { whorls };
        let r0 = |d: usize| (((rng[d].0 - halo) / sp[d]).floor() as i64 - 1, ((rng[d].1 + halo) / sp[d]).floor() as i64 + 1);
        let (ri, rj, rk) = (r0(0), r0(1), r0(2));
        for i in ri.0..=ri.1 {
            for j in rj.0..=rj.1 {
                for k in rk.0..=rk.1 {
                    let grid = |a:i64,b:i64,c:i64| [(a as f64+0.5)*m.pitch,(b as f64+0.5)*m.pitch,(c as f64+0.5)*m.pitch];
                    let raw = node(i, j, k);
                    let origin = bed.as_ref().map_or(raw, |b| b.junction(grid(i,j,k), raw, m.pitch));
                    let hub = [(i+1) as f64*m.pitch, (j+1) as f64*m.pitch, (k+1) as f64*m.pitch];
                    let spokes = bed.as_ref().is_some_and(|b| b.inside(hub));
                    let ports = bed.as_ref().is_some_and(|b| b.inside(origin));
                    let sd = ls.cell(i, j, k);
                    if !ports && !spokes && halo == 0. && !owned(origin, tile, self.edge) { continue; }
                    for d in 0..if spokes { 27usize } else if ports { 21 } else { 3 } {
                        if (!spokes && (3..9).contains(&d)) || (!ports && (9..21).contains(&d)) {continue;}
                        // links across the axis are sparser in an axis-aligned bed
                        let pk = if m.orient == Orient::Axis && d < 2 { m.cross } else { m.prob };
                        if u(sd, 10 + d as i64) >= pk {
                            continue;
                        }
                        let mask = if d < 3 { 1 << d } else if d < 9 { d-2 } else { 0 };
                        let n1 = [i + (mask & 1) as i64, j + ((mask >> 1) & 1) as i64, k + ((mask >> 2) & 1) as i64];
                        let raw_end = if d<9 {node(n1[0], n1[1], n1[2])} else {origin};
                        let (p0,p1,bend) = if let Some(b) = bed.as_ref() {
                            let end = b.junction(grid(n1[0],n1[1],n1[2]),raw_end,m.pitch);
                            let Some(path) = b.route(origin,hub,end,m.pitch,d,m.bend) else {continue};
                            path
                        } else { (origin,raw_end,m.bend) };
                        let draw = owned(p0, tile, self.edge);
                        if (!draw && halo==0.) || !inr(p0) {continue;}
                        let e = sub(p1, p0);
                        let len = dot(e, e).sqrt();
                        if !draw {
                            // Reject only links that cannot constrain any cell in this tile.
                            let pad = m.bend * len + cortex.as_ref().map_or(0.5 * m.pitch, |c| c.reach());
                            if (0..3).any(|a| p0[a].min(p1[a]) > hi[a]+pad || p0[a].max(p1[a]) < lo[a]-pad) {
                                continue;
                            }
                        }
                        // bow the middle sideways (seeded per link), so the bed is not a machined grid
                        let side = {
                            let r = rand_dir(sd, 20 + d as i64);
                            let t = sub(r, mul(e, dot(r, e) / (len * len)));
                            if dot(t, t) > 1e-12 { norm(t) } else { perp(norm(e)) }
                        };
                        let mid = add(add(p0, mul(e, 0.5)), mul(side, bend * len * (2.0 * u(sd, 30 + d as i64) - 1.0)));
                        if !inr(p1) || !inr(mid) {
                            continue;
                        }
                        // quadratic Bezier through the bowed middle
                        let ctrl = sub(mul(mid, 2.0), mul(add(p0, p1), 0.5));
                        let mut pts: Vec<V3> = (0..=6)
                            .map(|s| {
                                let t = s as f64 / 6.0;
                                add(add(mul(p0, (1.0 - t) * (1.0 - t)), mul(ctrl, 2.0 * t * (1.0 - t))), mul(p1, t * t))
                            })
                            .collect();
                        if m.walls.is_some() {
                            // onto the walls: a link within a pitch of a wall is laid in it (twice: a point that lands
                            // near an edge settles on the right face); one further out, or one that would jump from wall
                            // to wall across the air, is left out
                            // every point on the same wall: a link bent from one wall onto the next across their edge
                            // crumpled into a twisted fan, and edges collected piles of them
                            let mut ok = sacs.len() >= 2;
                            let mut wall: Option<(usize, usize)> = None;
                            for q in pts.iter_mut() {
                                if !ok {
                                    break;
                                }
                                match onto_wall(*q, &sacs) {
                                    Some((q1, h, w)) if h <= m.pitch && wall.map_or(true, |w0| w0 == w) => {
                                        wall = Some(w);
                                        *q = q1;
                                    }
                                    _ => ok = false,
                                }
                            }
                            // a link that stood across the wall shrinks to a stub when laid in it: left out
                            let lw: f64 = pts.windows(2).map(|w| dot(sub(w[1], w[0]), sub(w[1], w[0])).sqrt()).sum();
                            ok = ok && lw >= 0.4 * len;
                            if !ok {
                                continue;
                            }
                        }
                        // a link through an avoided cell is left out
                        if !obst.is_empty() && pts.iter().any(|q| in_obstacle(&obst, *q)) {
                            continue;
                        }
                        let mut rad = m.radius * (1.0 + m.size_jit * (2.0 * u(sd, 40 + d as i64) - 1.0));
                        if let Some(local) = bed.as_mut() {
                            if d >= 3 || local.inside(mid) { rad = local.def.cap_radius_m; }
                            local.index(&pts, rad);
                            if !draw { continue; }
                        }
                        if self.family == "tissue.adrenal" && self.level == 4 && pr.depth(mid) >= 0.0016 {
                            rad *= 1.6; // wider medullary sinusoidal bed
                        }
                        if !whorls.is_empty() {
                            // Adjacent links have different realised radii. One bed-wide
                            // maximum keeps their shared junctions bit-identical.
                            endocrine::bypass(&mut pts, &whorls, m.radius * (1. + m.size_jit.abs()));
                        }
                        if let Some(c) = cortex.as_mut() {
                            c.add(&pts, rad, corner);
                            if !draw { continue; }
                        }
                        emit(&pts, e, rad, sd, d);
                    }
                }
            }
        }
        if let Some(local) = bed { local.emit(tile, out); }
        if let Some(c) = cortex { c.apply(out); }
    }

    fn cover(&self, m: &Motif, pr: &Probe, tile: [i64; 3], batches: &mut [Batch], base: usize, corner: V3) {
        let parent = &self.motifs[m.parent.unwrap()];
        let (lo, hi) = tile_box(tile, self.edge);
        let reach = parent.size[0].max(parent.size[1]).max(parent.size[2]) * (1.0 + parent.size_jit) + m.cell[2];
        // septa: a sac's cells reach out to its walls, up to 3 radii (wall_along's cap) from its centre
        let reach = if m.walls.is_some() { 1.5 * reach } else { reach };
        let glo = [lo[0] - reach, lo[1] - reach, lo[2] - reach];
        let ghi = [hi[0] + reach, hi[1] + reach, hi[2] + reach];
        let cw = m.cell[0];
        // septa: every sac's neighbours (a wider box, so the tile's sacs see the ones beyond it)
        let others: Vec<V3> = if m.walls.is_some() {
            let g2 = 2.0 * reach;
            self.instances(parent, pr, [lo[0] - g2, lo[1] - g2, lo[2] - g2], [hi[0] + g2, hi[1] + g2, hi[2] + g2]).iter().map(|q| q.c).collect()
        } else {
            vec![]
        };
        for pi in self.instances(parent, pr, glo, ghi) {
            // bounding sphere test
            let r = if m.walls.is_some() { 1.5 } else { 0.5 } * pi.s[0].max(pi.s[1]).max(pi.s[2]) + m.cell[2];
            let mut d2 = 0.0;
            for a in 0..3 {
                let e = (lo[a] - pi.c[a]).max(0.0).max(pi.c[a] - hi[a]);
                d2 += e * e;
            }
            if d2 > r * r {
                continue;
            }
            // this sac's neighbours (not itself), near enough to share a wall with it
            let nb: Vec<V3> = others
                .iter()
                .copied()
                .filter(|o| {
                    let e = sub(*o, pi.c);
                    let d2 = dot(e, e);
                    d2 > 1e-18 && d2 < (2.8 * reach) * (2.8 * reach)
                })
                .collect();
            let mut emit = |p: V3, nrm: V3, tang: V3, idx: i64, grow: f64| {
                if !owned(p, tile, self.edge) {
                    return;
                }
                let s = crate::genseed::mix(pi.seed, idx);
                let var = Self::pick_variant(m, u(s, 1));
                let v = &m.variants[var];
                let z = if m.facing_in { mul(nrm, -1.0) } else { nrm };
                let x = norm(sub(tang, mul(z, dot(tang, z))));
                let y = cross(z, x);
                // A cuboidal type II cell sits on a continuous thin leaflet.
                // Do not stretch a type II body to the size of a septal gap.
                let type_ii = v.template.as_deref() == Some("pneumocyte_ii");
                let spread = if type_ii { 1.0 } else { grow };
                let sz = [m.cell[0] * v.size_mul[0] * spread, m.cell[1] * v.size_mul[1] * spread, m.cell[2] * v.size_mul[2]];
                // the cell stands on the parent's surface, apical face on the outside (or inside, facing in)
                let seat = if type_ii { 0.25 * m.cell[2] } else { 0. };
                let c = sub(p, mul(z, 0.5 * sz[2] + seat));
                if type_ii {
                    let leaf = &m.variants[0];
                    let t = seat;
                    push_mesh(&mut batches[base], mul(x, m.cell[0]*grow), mul(y, m.cell[1]*grow),
                        mul(z,t), sub(p,mul(z,0.5*t)), corner, [leaf.class, u(s, 2), 0., 0.], u(s, 4));
                }
                let mark = match v.template.as_deref() {
                    Some("absorptive") => 61.,
                    Some("pneumocyte_ii") => 62.,
                    Some("alveolar_leaflet") => 63.,
                    Some("wedge") if m.facing_in => 64.,
                    _ => 0.,
                };
                push_mesh(&mut batches[base + var], mul(x, sz[0]), mul(y, sz[1]), mul(z, sz[2]), c, corner, [v.class, u(s, 2), 0.0, mark], u(s, 3));
            };
            match m.shape {
                Shape::Ball => {
                    let rr = 0.5 * pi.s[0];
                    let n = ((4.0 * std::f64::consts::PI * rr * rr) / (cw * cw)).round().clamp(4.0, 20000.0) as i64;
                    let ga = 2.399963229728653;
                    for k in 0..n {
                        let zz = 1.0 - 2.0 * (k as f64 + 0.5) / n as f64;
                        let rxy = (1.0 - zz * zz).max(0.0).sqrt();
                        let ang = ga * k as f64;
                        let nl = add(add(mul(pi.x, rxy * ang.cos()), mul(pi.y, rxy * ang.sin())), mul(pi.z, zz));
                        if m.walls.is_some() {
                            // out to the septum: the cell's base 3 um short of the mid-plane (the capillaries run in the
                            // middle, 7 um across, and bulge into the air under the thin cells, as they do); a cell on an
                            // oblique or far face covers more of it (spread to keep the wall closed)
                            let (t, n) = wall_along(pi.c, nl, &nb, 3.0 * rr);   // sacs fill the space: walls closed even in a cell's far corners
                            let tw = (t - 3.0e-6).max(0.2 * rr);
                            let cs = dot(nl, n).max(0.3);
                            let grow = ((tw / rr) / cs.sqrt()).clamp(0.7, 2.2);
                            // each cell turned its own way in the wall (one tangent per face drew the cells as aligned tiles)
                            let a = TAU * u(crate::genseed::mix(pi.seed, k), 9);
                            let t1 = perp(n);
                            let tang = add(mul(t1, a.cos()), mul(cross(n, t1), a.sin()));
                            emit(add(pi.c, mul(nl, tw)), n, tang, k, grow);
                        } else {
                            // For a pancreatic rosette the apical surface is recessed.
                            let apical = if m.facing_in && m.variants[0].template.as_deref() == Some("wedge") {
                                rr - m.cell[2]
                            } else { rr };
                            let p = add(pi.c, mul(nl, apical));
                            // Leave an apical opening along the paired duct's axis.
                            if parent.duct>0. {
                                let side=if ((pi.c[0]/parent.pitch).floor() as i64).rem_euclid(2)==0 {1.} else {-1.};
                                if nl[0]*side>0.91 {continue;}
                            }
                            emit(p, nl, perp(nl), k, if parent.duct>0. {0.83} else {1.});
                        }
                    }
                }
                Shape::Finger => {
                    // cylinder of radius r along the parent's z from its base to h - r, a hemispherical cap above
                    let r = 0.5 * pi.s[0].min(pi.s[1]);
                    let h = pi.s[2];
                    let basep = add(pi.c, mul(pi.z, -0.5 * h));
                    let n_around = ((TAU * r) / cw).round().max(4.0) as i64;
                    let body = (h - r).max(0.0);
                    let n_ring = (body / m.cell[1]).floor().max(1.0) as i64;
                    let mut idx = 0i64;
                    for ring in 0..n_ring {
                        let zt = (ring as f64 + 0.5) * body / n_ring as f64;
                        for k in 0..n_around {
                            let ang = TAU * (k as f64 + 0.5 * (ring & 1) as f64) / n_around as f64;
                            let nl = add(mul(pi.x, ang.cos()), mul(pi.y, ang.sin()));
                            let p = add(add(basep, mul(pi.z, zt)), mul(nl, r));
                            emit(p, nl, pi.z, idx, 1.0);
                            idx += 1;
                        }
                    }
                    // the cap: rings of decreasing radius
                    let cap_c = add(basep, mul(pi.z, body));
                    let n_cap = ((0.5 * std::f64::consts::PI * r) / m.cell[1]).ceil().max(1.0) as i64;
                    for ring in 0..n_cap {
                        let th = (ring as f64 + 0.5) / n_cap as f64 * 0.5 * std::f64::consts::PI;
                        let na = ((TAU * r * th.cos()) / cw).round().max(1.0) as i64;
                        for k in 0..na {
                            let ang = TAU * k as f64 / na as f64;
                            let rad = add(mul(pi.x, ang.cos()), mul(pi.y, ang.sin()));
                            let nl = add(mul(rad, th.cos()), mul(pi.z, th.sin()));
                            let p = add(cap_c, mul(nl, r));
                            let tang = sub(pi.z, mul(nl, dot(pi.z, nl)));
                            let tang = if dot(tang, tang) > 1e-8 { tang } else { pi.x };
                            emit(p, nl, tang, idx, 1.0);
                            idx += 1;
                        }
                    }
                }
            }
        }
    }

    /// Packed epithelium (see `Motif::pack`). The anchors come from the same lattice as an unpacked sheet; anchors closer
    /// than 0.35 pitch to one with a smaller seed are dropped (no slivers). Every tile works out the anchors within
    /// PACK_REACH pitches of its box, so a cell owned by this tile sees the same neighbours as the tile next door and the
    /// shared walls agree.
    fn packed(&self, m: &Motif, pr: &Probe, tile: [i64; 3], out: &mut [Batch], base: usize, nuc: Option<usize>, corner: V3) {
        let (lo, hi) = tile_box(tile, self.edge);
        let reach = PACK_REACH * m.pitch;
        // packed cells stand straight on the surface (a per-cell tilt makes neighbouring walls disagree) and vary little in
        // height (their tops and bases form the apical and basal surfaces of the sheet)
        let mut m0 = m.clone();
        m0.tilt = 0.0;
        m0.size_jit = 0.3 * m.size_jit;
        let seeds = self.instances(&m0, pr, sub(lo, [reach; 3]), add(hi, [reach; 3]));
        if seeds.is_empty() {
            return;
        }
        // Derive the mouth relief from the parent crypt lattice, including
        // centres in neighbouring tiles. Do not add to measured cell counts.
        if self.family=="tissue.colon" && m.name=="colonocyte" {
            if let Some(parent)=self.motifs.iter().find(|x| x.name=="crypt") {
                let pad=[parent.size[2]+parent.pitch;3];
                let mouths:Vec<_>=self.instances(parent,pr,sub(lo,pad),add(hi,pad)).iter()
                    .map(|s| sub(add(s.c,mul(s.z,0.5*s.s[2])),corner)).collect();
                for b in &mut out[base..] {
                    if let Some(profile)=b.epithelium.as_mut(){profile.crypts=mouths.clone();}
                }
            }
        }
        // apical point of each cell: the centre of its top face
        let ap: Vec<V3> = seeds.iter().map(|s| add(s.c, mul(s.z, 0.5 * s.s[2]))).collect();
        let cs = reach;
        let key = |p: V3| [(p[0] / cs).floor() as i64, (p[1] / cs).floor() as i64, (p[2] / cs).floor() as i64];
        let mut grid: std::collections::HashMap<[i64; 3], Vec<usize>> = std::collections::HashMap::new();
        for (i, p) in ap.iter().enumerate() {
            grid.entry(key(*p)).or_default().push(i);
        }
        let near = |i: usize, r: f64| -> Vec<usize> {
            let k = key(ap[i]);
            let mut v = vec![];
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(l) = grid.get(&[k[0] + dx, k[1] + dy, k[2] + dz]) {
                            for &j in l {
                                if j != i {
                                    let d = sub(ap[j], ap[i]);
                                    if dot(d, d) < r * r {
                                        v.push(j);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            v
        };
        let min_d = 0.35 * m.pitch;
        let keep: Vec<bool> = (0..seeds.len()).map(|i| !near(i, min_d).iter().any(|&j| seeds[j].seed < seeds[i].seed)).collect();
        for i in 0..seeds.len() {
            let s = &seeds[i];
            if !keep[i] || !owned(s.c, tile, self.edge) {
                continue;
            }
            // Voronoi cell in the tangent plane (x, y) of the cell, clipped by the bisector of every kept neighbour
            let half = PACK_MAX_R * m.pitch;
            let mut poly: Vec<[f64; 2]> = vec![[-half, -half], [half, -half], [half, half], [-half, half]];
            for j in near(i, reach) {
                if !keep[j] {
                    continue;
                }
                let d = sub(ap[j], ap[i]);
                // a neighbour round a tight curve (far along the normal) is not a wall neighbour
                if dot(d, s.z).abs() > 0.75 * dot(d, d).sqrt() {
                    continue;
                }
                let q = [dot(d, s.x), dot(d, s.y)];
                poly = clip_half(&poly, q, 0.5 * (q[0] * q[0] + q[1] * q[1]));
                if poly.len() < 3 {
                    break;
                }
            }
            if poly.len() < 3 {
                continue;
            }
            let cen = poly.iter().fold([0.0, 0.0], |a, p| [a[0] + p[0] / poly.len() as f64, a[1] + p[1] / poly.len() as f64]);
            let mut poly: Vec<[f64; 2]> = poly.iter().map(|p| [cen[0] + (p[0] - cen[0]) * (1.0 - m.gap), cen[1] + (p[1] - cen[1]) * (1.0 - m.gap)]).collect();
            fix_count(&mut poly, PACK_K);
            let v = &m.variants[s.var];
            let h = s.s[2];
            let w = |p: [f64; 2], dz: f64| add(add(add(ap[i], mul(s.x, p[0])), mul(s.y, p[1])), mul(s.z, dz));
            if let Some(wall) = m.wall_depth {
                // Evaluate the actual prism centroid after Voronoi clipping.
                // Reject a misplaced prism together with its daughter nucleus.
                let mut sum = add(w(cen, m.dome * h), w(cen, -h));
                for &p in &poly { sum = add(sum, add(w(p, 0.0), w(p, -h))); }
                if pr.depth(mul(sum, 0.5 / (poly.len() + 1) as f64)) > wall { continue; }
            }
            let b = &mut out[base + s.var];
            let first = (b.points.len() / 4) as u32;
            let mut put = |q: V3| b.points.extend_from_slice(&[(q[0] - corner[0]) as f32, (q[1] - corner[1]) as f32, (q[2] - corner[2]) as f32, 0.0]);
            for p in &poly {
                put(w(*p, 0.0));
            }
            for p in &poly {
                put(w(*p, -h));
            }
            put(w(cen, m.dome * h));
            put(w(cen, -h));
            let k = PACK_K as u32;
            let (ac, bc) = (first + 2 * k, first + 2 * k + 1);
            for e in 0..k {
                let (a0, a1) = (first + e, first + (e + 1) % k);
                let (b0, b1) = (first + k + e, first + k + (e + 1) % k);
                b.index.extend_from_slice(&[ac, a0, a1, bc, b1, b0, a0, b0, a1, a1, b0, b1]);
            }
            b.params.extend_from_slice(&[v.class as f32, u(s.seed, 12) as f32, first as f32, (2 * k + 2) as f32]);
            b.rank.push(u(s.seed, 13));
            b.count += 1;
            if let (Some(ni), Some(n)) = (nuc, m.nucleus.as_ref()) {
                // centred over the cell's outline, at `pos` of its height; never wider than the cell
                let rr = poly.iter().map(|p| ((p[0] - cen[0]).powi(2) + (p[1] - cen[1]).powi(2)).sqrt()).fold(f64::MAX, f64::min);
                let sc = (1.6 * rr / n.size[0].max(n.size[1])).min(1.0);
                let ns = [n.size[0] * sc, n.size[1] * sc, n.size[2].min(0.8 * h)];
                // inside the cell: its top at least 5 % of a nucleus below the apical face, its bottom above the base
                let lo_z = -h + 0.55 * ns[2];
                let hi_z = -0.55 * ns[2];
                let dz = (-h * (1.0 - n.pos.clamp(0.0, 1.0))).clamp(lo_z.min(hi_z), hi_z.max(lo_z));
                let c = w(cen, dz);
                push_mesh(&mut out[ni], mul(s.x, ns[0]), mul(s.y, ns[1]), mul(s.z, ns[2]), c, corner, [n.class, u(s.seed, 14), 0.0, 0.0], u(s.seed, 13));
            }
        }
    }

    /// A beating tuft of cilia on every cell of the first variant that `packed` just emitted into `out[base]`: stands on
    /// the cell's apical centre along its apical normal, as wide as the cell's inscribed circle. Params: y = metachronal
    /// phase (the cell's position along the structure's axis / wavelength), z = beat frequency, w = 10 + phase flags the
    /// tuft for detail.wgsl, which bends it (fast effective stroke along the tuft's x, slow recovery).
    #[allow(clippy::too_many_arguments)]
    fn cilia(&self, m: &Motif, cp: &CiliaP, pr: &Probe, tile: [i64; 3], out: &mut [Batch], base: usize, ci: usize, corner: V3) {
        let _ = (m, tile);
        let k = PACK_K;
        let a0 = pr.axis0();
        let (src, dst) = if base < ci {
            let (l, r) = out.split_at_mut(ci);
            (&l[base], &mut r[0])
        } else {
            return;
        };
        for c in 0..src.count {
            let first = src.params[c * 4 + 2] as usize;
            let pt = |i: usize| -> V3 { [src.points[(first + i) * 4] as f64 + corner[0], src.points[(first + i) * 4 + 1] as f64 + corner[1], src.points[(first + i) * 4 + 2] as f64 + corner[2]] };
            let top = pt(2 * k);
            let bot = pt(2 * k + 1);
            let zv = sub(top, bot);
            let zl = dot(zv, zv).sqrt();
            if zl < 1e-9 {
                continue;
            }
            let z = mul(zv, 1.0 / zl);
            // inscribed radius of the apical outline
            let mut rin = f64::MAX;
            let mut ctr = [0.0; 3];
            for i in 0..k {
                ctr = add(ctr, mul(pt(i), 1.0 / k as f64));
            }
            for i in 0..k {
                let d = sub(pt(i), ctr);
                rin = rin.min(dot(d, d).sqrt());
            }
            if !(rin > 1e-7) || rin == f64::MAX {
                continue;
            }
            // stroke along the structure's axis in the apical plane (mucus moves along the airway)
            let t = sub(a0, mul(z, dot(a0, z)));
            let x = if dot(t, t) > 1e-6 { norm(t) } else { perp(z) };
            let y = cross(z, x);
            let phase = (dot(top, a0) / cp.wave).rem_euclid(1.0);
            let w = 1.7 * rin;
            // the tuft starts a little above the rim plane (the apical face domes up towards its centre)
            let dome = dot(sub(top, ctr), z).max(0.0);
            let cpos = add(ctr, mul(z, 0.5 * dome + 0.5 * cp.len));
            let seed = (src.rank.get(c).copied().unwrap_or(0.5) * 1e9) as u64;
            push_mesh(dst, mul(x, w), mul(y, w), mul(z, cp.len), cpos, corner, [cp.class, phase, cp.freq, 10.0 + phase], u(seed, 1));
        }
    }

    pub fn region(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let (lo, hi) = tile_box(tile, self.edge);
        let corner = lo;
        // A 250 um normal stencil can span BOTH walls of a drainage
        // channel. Stay inside the resolved wall on these fine grids.
        let h = match self.family.as_str() {
            "tissue.ocular_artery" | "tissue.ocular_vein" | "tissue.prostatic_duct" |
            "tissue.utricle" | "tissue.lymph_vessel" | "tissue.central_retina" | "tissue.ora" |
            "tissue.optic_disc" | "tissue.trabecular_meshwork" | "tissue.minor_papilla" => 2e-5,
            "tissue.peritoneal_fold" | "tissue.ligament" | "tissue.liver_surface" |
            "tissue.bare_area" | "tissue.patellar_cartilage" => 8e-5,
            "tissue.schlemms_canal" => 3e-5,
            "tissue.afferent_lymphatic" | "tissue.efferent_lymphatic" | "tissue.ampullary_sphincter" |
            "tissue.renal_pelvis" | "tissue.renal_calyx" | "tissue.biliary" | "tissue.ureter" => 5e-5,
            _ => 2.5e-4,
        };
        let pr = Probe { body, h };
        // quick reject: the tile is wholly outside the structure (or deep in a region no motif reaches)
        let c = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])];
        let dc = pr.depth(c);
        // A 2 mm L3 tile can straddle the entire narrow field even
        // when its centre misses the grid. Individual seeds still test it.
        if !dc.is_finite() && !(h < 2.5e-4 && self.level == 3) {
            return vec![];
        }
        // Resolve the normal on the thin aqueduct and central canal
        // without sampling through the opposite wall.
        let pr = if self.family == "tissue.csf" { Probe { body, h: 6e-5 } } else { pr };
        let half_diag = 0.5 * 3f64.sqrt() * self.edge;
        let maxreach = self.motifs.iter().map(|m| {
            let nr = m.neu.as_ref().map(|n| n.max_reach()).unwrap_or(0.0);
            nr.max(m.size[0].max(m.size[2]) + m.pitch)
        }).fold(0.0, f64::max);
        if dc < -(half_diag + maxreach) {
            return vec![];
        }
        let mut out: Vec<Batch> = vec![];
        let mut net_cap_batches: Vec<(usize, V3)> = vec![];
        let mut net_rbc_batches: Vec<usize> = vec![];
        for m in &self.motifs {
            if !m.levels.contains(&self.level) {
                continue;
            }
            if musculoskeletal_exocrine::special(self,m) { continue; }
            // Cellular layers and survey profiles share a continuous centreline.
            if (self.family == "tissue.testis" && !m.name.starts_with("outer_coat_"))
                || (self.family == "tissue.stomach" && matches!(m.name.as_str(),
                    "gastric_gland" | "mucosa" | "parietal_cell" | "chief_cell" |
                    "arteriole_3350um" | "venule_3350um")) {
                continue;
            }
            // At survey scale the legacy immune motifs scatter isolated
            // straight rods. Continue those same vessel types across tiles
            // using the existing seeded network and a sparser macro pitch.
            let endocrine = matches!(self.family.as_str(), "tissue.thyroid" | "tissue.adrenal" | "tissue.thymus"
                | "tissue.salivary" | "tissue.skeletal_muscle");
            if neuro_vasc::superseded(self, m) { continue; }
            let regional = neuro_vasc::motif(self, m);
            let m = regional.as_ref().unwrap_or(m);
            let context;
            let m = if endocrine && self.level == 3 && (m.name.starts_with("arteriole") || m.name.starts_with("venule")) {
                context = endocrine::profile(m);
                &context
            } else if self.level == 3 && matches!(self.family.as_str(), "tissue.stomach" | "tissue.ovary")
                && (m.name.starts_with("arteriole_") || m.name.starts_with("venule_")) {
                context = histology::survey_vessel(m);
                &context
            } else if self.level == 3 && matches!(self.family.as_str(), "tissue.spleen" | "tissue.lymphoid")
                && matches!(m.name.as_str(), "arteriole" | "venule" | "follicle") {
                context = lymphoid::overview(m);
                &context
            } else { m };
            let base = out.len();
            if let Some(pair)=m.charts.as_ref().and_then(|maps|maps.get(&self.sid)) {
                let subject=if body.male()==Some(true) {"male_ref"} else {"female_ref"};
                if let Some(chart)=pair.get(subject).or_else(||pair.values().next()){
                    chart.weave(self,m,&pr,tile,&mut out);
                    continue;
                }
            }
            if let (Kind::Lobule, Some(lp)) = (m.kind, m.lob.as_ref()) {
                for (k, (nm, tpl, prim)) in lobule::LOB_BATCHES.iter().enumerate() {
                    let mut b = Batch::new(*prim, *tpl, m.tier, "human", self.child.as_deref());
                    b.kind = Some(kind_of(if k == 0 { &m.variants[0].kind } else { nm }));
                    // hepatocytes and L3 lobules are both packed-cell prisms
                    b.sheet_prisms = *prim == Prim::Sheet;
                    out.push(b);
                }
                self.lobules(m, lp, &pr, tile, &mut out, base, corner);
                continue;
            }
            if let (Kind::Neuron, Some(np)) = (m.kind, m.neu.as_ref()) {
                let dend_kind = match np.form {
                    neuron::Form::Astrocyte => "astrocyte_process",
                    neuron::Form::Oligodendrocyte => "oligodendrocyte_process",
                    neuron::Form::Microglia => "microglial_process",
                    neuron::Form::Purkinje => "purkinje_dendrite",
                    _ => "dendrite",
                };
                let aux_kind = match np.form {
                    neuron::Form::Astrocyte => "astrocyte_endfoot",
                    _ => "axon",
                };
                let mut b0 = Batch::new(Prim::Mesh, Some(&np.soma_tpl), m.tier, "human", self.child.as_deref());
                b0.kind = Some(kind_of(&m.variants[0].kind));
                let mut b1 = Batch::new(Prim::Mesh, Some("ball"), m.tier, "human", self.child.as_deref());
                b1.kind = Some(kind_of("nucleus"));
                let mut b2 = Batch::new(Prim::Tube, None, m.tier, "human", self.child.as_deref());
                b2.kind = Some(kind_of(dend_kind));
                let mut b3 = Batch::new(Prim::Tube, None, m.tier, "human", self.child.as_deref());
                b3.kind = Some(kind_of(aux_kind));
                b3.pyramidal_axon = aux_kind=="axon" && m.variants[0].kind=="pyramidal_neuron";
                out.push(b0);
                out.push(b1);
                out.push(b2);
                out.push(b3);
                self.neurons(m, np, &pr, tile, &mut out, base, corner);
                continue;
            }
            for v in &m.variants {
                let mut b = match (&v.template, m.kind) {
                    _ if m.pack => {
                        let mut b = Batch::new(Prim::Sheet, None, m.tier, "human", self.child.as_deref());
                        b.sheet_prisms = true;
                        if self.level == 4 {
                            let material = match (self.family.as_str(),m.name.as_str()) {
                                ("tissue.oral_mucosa","superficial_squame") => 1,
                                ("tissue.oral_mucosa","intermediate_cell") => 2,
                                ("tissue.vaginal_wall","superficial_squame") => 3,
                                ("tissue.vaginal_wall",n) if n.starts_with("intermediate_") => 4,
                                ("tissue.vaginal_wall"|"tissue.oral_mucosa","basal_cell") => 5,
                                ("tissue.colon","colonocyte") if v.kind=="goblet_cell" => 7,
                                ("tissue.colon","colonocyte") => 6,
                                _ => 0,
                            };
                            if material != 0 {
                                b.epithelium=Some(super::geom::epithelium::Profile { material, crypts: vec![] });
                            }
                        }
                        b
                    }
                    (_, Kind::Fibre | Kind::Network) | (None, _) => Batch::new(Prim::Tube, None, m.tier, "human", self.child.as_deref()),
                    (Some(t), _) => Batch::new(Prim::Mesh, Some(t), m.tier, "human", self.child.as_deref()),
                };
                b.kind = Some(kind_of(&v.kind));
                out.push(b);
            }
            let nuc = m.nucleus.as_ref().filter(|_| m.pack).map(|n| {
                let mut b = Batch::new(Prim::Mesh, Some(&n.template), m.tier, "human", self.child.as_deref());
                b.kind = Some(kind_of("nucleus"));
                out.push(b);
                out.len() - 1
            });
            let rbc_b = m.rbc.as_ref().map(|_| {
                let mut b = Batch::new(Prim::Mesh, Some("rbc"), m.tier, "human", self.child.as_deref());
                b.kind = Some(kind_of("erythrocyte"));
                out.push(b);
                out.len() - 1
            });
            let blood_b = m.rbc.as_ref().filter(|r| r.wbc > 0.0 || r.plt > 0.0).map(|_| {
                let mut w = Batch::new(Prim::Mesh, Some("ball"), m.tier, "human", self.child.as_deref());
                w.kind = Some(kind_of("leukocyte"));
                out.push(w);
                let mut p = Batch::new(Prim::Mesh, Some("ball"), m.tier, "human", self.child.as_deref());
                p.kind = Some(kind_of("platelet"));
                out.push(p);
                (out.len() - 2, out.len() - 1)
            });
            let cil_b = m.cilia.as_ref().filter(|_| m.pack).map(|_| {
                let mut b = Batch::new(Prim::Mesh, Some("cilia_tuft"), m.tier, "human", self.child.as_deref());
                b.kind = Some(kind_of("cilium"));
                out.push(b);
                out.len() - 1
            });
            if self.family == "tissue.adrenal" && self.level == 3 && m.name == "fasciculata_cord" {
                out[base].tier = Tier::Illustrative;
                endocrine::radial(self, m, &pr, tile, &mut out[base]);
                continue;
            }
            if m.pack {
                self.packed(m, &pr, tile, &mut out, base, nuc, corner);
                if let (Some(ci), Some(cp)) = (cil_b, m.cilia.as_ref()) {
                    self.cilia(m, cp, &pr, tile, &mut out, base, ci, corner);
                }
                continue;
            }
            match m.kind {
                Kind::Fibre => {
                    self.fibres(m, &pr, tile, &mut out[base], corner);
                    out[base].fibre = Some(pr.axis0());
                    // heart muscle contracts with the heartbeat along its fibres (the viewer moves the tile)
                    if out[base].kind.as_deref().is_some_and(|k| k.ends_with("cardiomyocyte") || k.ends_with("myocardial_bundle")) {
                        out[base].axis = Some(pr.axis0());
                    }
                }
                Kind::Network => {
                    self.network(m, &pr, tile, &mut out, base, rbc_b, blood_b, corner);
                    let fdir = if m.orient == Orient::Axis { pr.axis0() } else { norm([1.0, 0.7, 0.4]) };
                    // Survey-scale feeding and draining vessels are not capillaries.
                    if !(self.level == 3 && (endocrine || regional.is_some() || matches!(self.family.as_str(), "tissue.spleen" | "tissue.lymphoid" | "tissue.stomach" | "tissue.ovary"))) {
                        net_cap_batches.push((base, fdir));
                    }
                    if let Some(ri) = rbc_b {
                        net_rbc_batches.push(ri);
                    }
                }
                Kind::Cover => {
                    self.cover(m, &pr, tile, &mut out, base, corner);
                    let parent=&self.motifs[m.parent.unwrap()];
                    if parent.duct>0. {relief::ducts(self,parent,&pr,tile,&mut out);}
                }
                Kind::Lobule | Kind::Neuron => {}
                Kind::Sheet | Kind::Scatter => {
                    let first=out.len();
                    if self.level==4 {out.extend(m.paths.iter().map(relief::path_batch));}
                    for inst in self.instances(m, &pr, lo, hi) {
                        if owned(inst.c, tile, self.edge) {
                            self.emit_inst(m, &inst, corner, &mut out, base, 13);
                            if self.level==4 && !m.paths.is_empty(){
                                relief::cores(m,&inst,corner,&mut out[first..]);
                            }
                        }
                    }
                }
            }
        }
        histology::decorate(self, &pr, tile, &mut out);
        // At voxel corners the signed distance gradient may be far from unit.
        // Recheck emitted geometry, not just the seed. Keep apical relief,
        // but no free cell centres or vessel control points in the lumen.
        if let Some(wall) = self.motifs.first().and_then(|m| m.wall_depth) {
            for b in &mut out {
                if b.count == 0 || b.prim == Prim::Sheet { continue; }
                let inside = |p: V3| pr.depth(add(corner, p)) <= wall;
                let keep: Vec<bool> = (0..b.count).map(|i| {
                    if b.prim == Prim::Tube {
                        let end = b.index.get(i+1).map(|x| *x as usize).unwrap_or(b.points.len()/4);
                        (b.index[i] as usize..end).all(|k| inside(std::array::from_fn(|j| b.points[4*k+j] as f64)))
                    } else {
                        inside(std::array::from_fn(|j| b.transforms[12*i+4*j+3] as f64))
                    }
                }).collect();
                if keep.contains(&false) { *b = b.select(&keep); }
            }
        }
        if matches!(self.family.as_str(), "tissue.spleen" | "tissue.lymphoid") {
            lymphoid::weave(self, &pr, corner, &mut out);
        }
        endocrine::decorate(self, &pr, tile, &mut out);
        neuro_vasc::decorate(self, &pr, tile, &mut out);
        musculoskeletal_exocrine::decorate(self, &pr, tile, &mut out);
        // Oxygen transport coordinates [axial_s, radial_rho] on all vascular recipe beds (brain cortex,
        // skeletal muscle, small intestine, lung, bone marrow, etc.), computed directly from the drawn capillaries.
        if !net_cap_batches.is_empty() {
            use super::oxygen::{
                collect_cap_segs, periodic_axial_s, tag_batch_from_index, tag_capillary_tube_periodic,
                CapSpatialIndex, OxygenOrgan,
            };
            let org = OxygenOrgan::from_generator_id(&self.id).unwrap_or(OxygenOrgan::GenericVascular);
            let (r_k_m, path_len_m) = org.geometry_m();
            let mut segs = Vec::new();
            let mut cap_mask = vec![false; out.len()];
            let mut rbc_mask = vec![false; out.len()];
            for &(ci, fdir) in &net_cap_batches {
                cap_mask[ci] = true;
                tag_capillary_tube_periodic(&mut out[ci], corner, fdir, path_len_m);
                collect_cap_segs(&out[ci], &mut segs);
            }
            for &ri in &net_rbc_batches {
                rbc_mask[ri] = true;
            }
            if !segs.is_empty() {
                let idx = CapSpatialIndex::build(segs, (r_k_m * 2.0) as f32);
                for (bi, b) in out.iter_mut().enumerate() {
                    if cap_mask[bi] || b.count == 0 {
                        continue;
                    }
                    tag_batch_from_index(b, &idx, r_k_m, rbc_mask[bi]);
                }
            } else {
                // Edge tile with tissue cells but no capillary segment in this exact cube: keep smooth field
                let fdir = net_cap_batches[0].1;
                for (bi, b) in out.iter_mut().enumerate() {
                    if cap_mask[bi] || b.count == 0 {
                        continue;
                    }
                    let rho = if rbc_mask[bi] { 0.0f32 } else { 1.0f32 };
                    match b.prim {
                        Prim::Mesh | Prim::Spheres => {
                            b.o2_coord.clear();
                            b.o2_coord.reserve(b.count);
                            for i in 0..b.count {
                                let wp = [
                                    corner[0] + b.transforms[i * 12 + 3] as f64,
                                    corner[1] + b.transforms[i * 12 + 7] as f64,
                                    corner[2] + b.transforms[i * 12 + 11] as f64,
                                ];
                                b.o2_coord.push([periodic_axial_s(wp, fdir, path_len_m), rho]);
                            }
                        }
                        Prim::Tube | Prim::Sheet => {
                            let npt = b.points.len() / 4;
                            b.o2_coord.clear();
                            b.o2_coord.reserve(npt);
                            for i in 0..npt {
                                let wp = [
                                    corner[0] + b.points[i * 4] as f64,
                                    corner[1] + b.points[i * 4 + 1] as f64,
                                    corner[2] + b.points[i * 4 + 2] as f64,
                                ];
                                b.o2_coord.push([periodic_axial_s(wp, fdir, path_len_m), rho]);
                            }
                        }
                    }
                }
            }
        }
        out.retain(|b| b.count > 0);
        // peristalsis: the whole wall (lining included) moves with its circular muscle, so every tile of a recipe with a
        // contracting muscle layer says so: the circumferential direction at the tile centre (normal x organ axis), else
        // the muscle cells' mean long axis
        if let Some(mc) = self.motifs.iter().find(|m| m.contract.is_some()) {
            let [hz, peak] = mc.contract.unwrap();
            let circ = match (pr.normal(c), pr.axis(c)) {
                (Some(n), Some(a)) => {
                    let x = cross(n, a);
                    (dot(x, x) > 1e-4).then(|| norm(x))
                }
                _ => None,
            };
            let ax = circ.or_else(|| out.iter().find_map(mean_long_axis));
            if let (Some(ax), Some(b)) = (ax, out.first_mut()) {
                b.axis = Some(ax);
                b.rhythm_hz = hz;
                b.peak = peak;
            }
        }
        let _ = &self.id;
        out
    }
}

/// Sign-aligned mean of the long (x) axes of a mesh batch's instances, unit; None when empty.
fn mean_long_axis(b: &Batch) -> Option<V3> {
    if b.prim != Prim::Mesh || b.count == 0 {
        return None;
    }
    let mut s = [0.0f64; 3];
    for i in 0..b.count {
        let t = &b.transforms[i * 12..i * 12 + 12];
        let x = [t[0] as f64, t[4] as f64, t[8] as f64];
        let sg = if dot(s, x) < 0.0 { -1.0 } else { 1.0 };
        s = add(s, mul(x, sg));
    }
    (dot(s, s) > 1e-30).then(|| norm(s))
}

impl TileGenerator for Recipe {
    fn preview(&self, body: &dyn BodyQuery, tile: [i64;3]) -> (Vec<Batch>, Option<String>) {
        let mut out = self.generate(body, tile);
        sections::draw(self, body, tile, &mut out);
        specialties::glia(self, tile, &mut out);
        (out, None)
    }

    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        self.region(body, tile)
    }
    fn set_global_seed(&mut self, seed: i64) {
        self.seed = seed;
    }
    fn canal_near(&self, body: &dyn BodyQuery, p: V3) -> Option<(V3, V3)> {
        let ar = self.motifs.iter().find_map(|m| m.around.as_ref().filter(|r| r.shell.is_none()))?;
        let pr = Probe { body, h: 2.5e-4 };
        let a = pr.axis0();
        let (bb, cc, x, y, cb, cv) = self.nearest_column(ar, a, p);
        let c = add(p, add(mul(bb, cb - x), mul(cc, cv - y)));
        // the canal's point at least 0.1 mm inside the tissue nearest to `p` along it: next to the surface the nearest
        // canal can lie outside the bone (the L3 guided zoom, aimed just under the periosteum, landed in the triceps);
        // none within 3 mm: `p` itself, still looking along the canals
        const IN: f64 = 1e-4;
        for k in 0..=60 {
            for sg in [1.0, -1.0] {
                let q = add(c, mul(a, sg * k as f64 * 5e-5));
                if pr.sd(q) < -IN {
                    return Some((q, a));
                }
                if k == 0 {
                    break;
                }
            }
        }
        Some((p, a))
    }
}

// Both transverse components use the same global axial coordinate, even at a tile boundary.
fn wave_offset(a: V3, dir: V3, phase: f64, amp: f64, helix: bool) -> V3 {
    let y = mul(dir, amp * phase.sin());
    if helix { add(y, mul(cross(dir, a), amp * phase.cos())) } else { y }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gen::spec::GenSpec;
    use std::collections::HashMap;

    /// A ball of radius R centred at the origin: signed distance |p| - R, axis z.
    struct Ball(f64);
    impl BodyQuery for Ball {
        fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
            match name {
                "signed_distance" => Some([dot(p, p).sqrt() - self.0, 0.0, 0.0]),
                "tissue_axis" | "tissue_axis0" => Some([0.0, 0.0, 1.0]),
                _ => None,
            }
        }
        fn inside(&self, p: [f64; 3]) -> bool {
            dot(p, p).sqrt() < self.0
        }
    }

    fn spec(level: u32, edge: f64) -> GenSpec {
        let j = format!(
            r#"{{"id":"tissue.test.l{level}","level":{level},"mode":"tile","tile_edge_m":{edge},
          "applies_to":{{"ontology":["KC:tissue.test"],"structure_ids":["x"]}},
          "budget":{{"max_instances":100000,"max_bytes":100000000}},
          "templates":{{"cell":{{"file":"templates/cell.glb"}},"villus":{{"file":"templates/villus.glb"}}}},
          "recipe":{{"family":"tissue.test","motifs":[
            {{"name":"epi","kind":"sheet","levels":[4],"at_m":0.002,"facing":"in","pitch_m":1e-5,"size_m":[9e-6,9e-6,2.5e-5],"template":"cell","rgb":[0.9,0.5,0.5],
              "mix":[{{"frac":0.2,"cell_type":"goblet_cell","rgb":[0.8,0.8,0.9]}}]}},
            {{"name":"villus","kind":"sheet","levels":[3],"at_m":0.002,"facing":"in","protrude":true,"pitch_m":2e-4,"size_m":[1e-4,1e-4,5e-4],"template":"villus","rgb":[0.9,0.6,0.6]}},
            {{"name":"villus_cells","kind":"cover","levels":[4],"parent":"villus","cell_m":[8e-6,8e-6,2.5e-5],"facing":"out","template":"cell","rgb":[0.9,0.5,0.5]}},
            {{"name":"smc","kind":"scatter","levels":[3,4],"d_m":[0.0005,0.0015],"pitch_m":6e-5,"orient":"circ","size_m":[1.5e-4,6e-6,6e-6],"template":"cell"}},
            {{"name":"fibre","kind":"fibre","levels":[4],"d_m":[0,0.0004],"pitch_m":5e-5,"radius_m":2e-5,"seg_m":1e-4,
              "within":{{"lattice":"fascicle","pitch_m":4e-4,"radius_m":1.5e-4}}}}
          ]}}}}"#
        );
        GenSpec::parse(&j).unwrap()
    }

    fn gen(level: u32, edge: f64) -> Recipe {
        let s = spec(level, edge);
        let t = HashMap::new();
        let i = GenInit { spec: &s, templates: &t, structure_id: "x", shared: None };
        let mut r = make(&i).unwrap();
        r.set_global_seed(0);
        let p = s.recipe.clone().unwrap();
        Recipe { id: s.id.clone(), level, edge, sid: "x".into(), motifs: parse_motifs(&p).unwrap(), seed: 0, child: None, family: "tissue.test".into() }
    }

    #[test]
    fn scleral_lamellae_share_depth_axis_but_cross_in_plane() {
        let axis = norm([0.92, -0.39, 0.003]);
        let (a, u, _) = fibre_frame(axis, Some((0, 0.59)));
        let (b, v, _) = fibre_frame(axis, Some((1, 0.59)));
        assert_eq!(u, v);
        assert!(dot(a,u).abs() < 1e-10 && dot(b,v).abs() < 1e-10);
        assert!((dot(a,b) - 1.18_f64.cos()).abs() < 1e-10);
        assert_eq!(fibre_frame(axis, None).0, axis);
    }

    #[test]
    fn pituitary_separates_endocrine_and_neural_material() {
        struct Subject(bool);
        impl BodyQuery for Subject {
            fn male(&self) -> Option<bool> { Some(self.0) }
            fn field(&self, _: &str, _: V3) -> Option<V3> { None }
            fn inside(&self, _: V3) -> bool { true }
        }
        let spec = GenSpec::parse(include_str!("../../../../../generators/tissue.pituitary.l4/generator.json")).unwrap();
        let motifs = parse_motifs(&spec.recipe.unwrap()).unwrap();
        for (male, plane) in [(false, -0.038), (true, 0.030)] {
            for (name, back) in [("somatotroph",false), ("neural_axon",true), ("pituicyte",true)] {
                let motif = motifs.iter().find(|m| m.name == name).unwrap();
                for dz in [-0.0001,0.,0.0001] {
                    assert_eq!(in_lobe(motif,&Subject(male),[0.,0.,plane+dz]),(dz < 0.) == back);
                }
                assert!(!in_lobe(motif,&Ball(0.1),[0.;3]));
            }
        }
    }

    #[test]
    fn pelvic_python_vectors() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let vectors: Value = serde_json::from_str(include_str!("../../../../../tools/pelvic_vectors.json")).unwrap();
        let motif = |v: &Value| {
            let path = root.join(format!("generators/tissue.{}.l4/generator.json", v["group"].as_str().unwrap()));
            let j: Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
            parse_motifs(&j["recipe"]).unwrap().into_iter().find(|m| m.name == v["name"].as_str().unwrap()).unwrap()
        };
        let rec = gen(4, 1.6e-4);
        let pr = Probe { body: &Ball(0.01), h: 2.5e-4 };
        let shells = vectors["shells"].as_array().unwrap();
        assert_eq!(shells.len(), 8);
        for v in shells {
            let ar = motif(v).around.unwrap();
            assert!(ar.shell.is_some() && ar.only);
            let (b, c, _, _, x, y) = rec.nearest_column(&ar, pr.axis0(), [0.0; 3]);
            for sample in v["samples"].as_array().unwrap() {
                let p = add(mul(b, x + sample[0].as_f64().unwrap()), mul(c, y));
                let (q, frame) = rec.onto_ring(&ar, &pr, p);
                assert_eq!(p, q);
                assert_eq!(frame.is_some(), sample[1].as_bool().unwrap(), "{v} {sample}");
            }
        }
        let helices = vectors["helices"].as_array().unwrap();
        assert_eq!(helices.len(), 14);
        for v in helices {
            let m = motif(v);
            let (lam, amp) = m.crimp.unwrap();
            let p: V3 = serde_json::from_value(v["point"].clone()).unwrap();
            let a = [0., 0., 1.];
            let phase = TAU * p[2] / lam + v["phase"].as_f64().unwrap();
            let q = add(mul(a, p[2]), wave_offset(a, [0., 1., 0.], phase, amp, m.helical));
            assert!(p.iter().zip(q).all(|(x,y)| (x-y).abs()<1e-14));
        }
        assert!(parse_motifs(&serde_json::json!({"motifs":[{"name":"bad","kind":"scatter",
            "around":{"only":true,"shell_m":[0.001,0.0001]}}]})).is_err());
    }

    #[test]
    fn rgb565_class() {
        assert_eq!(rgb_class(Some(&serde_json::json!([1.0, 1.0, 1.0]))), 1000.0 + 65535.0);
        assert_eq!(rgb_class(Some(&serde_json::json!([0.0, 0.0, 0.0]))), 1000.0);
    }

    #[test]
    fn sheet_cells_sit_on_the_iso_depth_and_tiles_agree() {
        let r = gen(4, 1.6e-4);
        let body = Ball(0.01);

        let t = [(0.00805f64 / 1.6e-4).floor() as i64, 0, 0]; // x from 8.0 to 8.16 mm: the cells just above the 2 mm iso-depth
        let b = r.region(&body, t);
        let epi: Vec<&Batch> = b.iter().filter(|x| x.kind.as_deref().map(|k| k.ends_with("#epi") || k.ends_with("#goblet_cell")).unwrap_or(false)).collect();
        assert!(!epi.is_empty(), "epithelium drawn");
        let n: usize = epi.iter().map(|x| x.count).sum();
        // ~ (160 um / 10 um)^2 cells on the sheet in the tile
        assert!(n > 100 && n < 600, "cells {n}");
        let corner = tile_box(t, 1.6e-4).0;
        for x in &epi {
            for k in 0..x.count {
                let c = [x.transforms[k * 12 + 3] as f64 + corner[0], x.transforms[k * 12 + 7] as f64 + corner[1], x.transforms[k * 12 + 11] as f64 + corner[2]];
                let depth = 0.01 - dot(c, c).sqrt();
                // centre lies half a cell height (12.5 um) on the shallow side of the 2 mm iso-depth (tilt aside)
                assert!((depth - (0.002 - 1.25e-5)).abs() < 4e-6, "depth {depth}");
            }
        }
        // the same generator twice gives the same output
        let b2 = r.region(&body, t);
        assert_eq!(b.iter().map(|x| x.count).sum::<usize>(), b2.iter().map(|x| x.count).sum::<usize>());
        // goblet share near 20 %
        let g: usize = epi.iter().filter(|x| x.kind.as_deref().unwrap().ends_with("#goblet_cell")).map(|x| x.count).sum();
        let fr = g as f64 / n as f64;
        assert!(fr > 0.08 && fr < 0.35, "goblet share {fr}");
    }

    #[test]
    fn packed_sheet_tiles_the_surface_without_gaps_or_overlaps() {
        // a packed columnar sheet 2 mm under the surface of a 10 mm ball, with nuclei
        let j = serde_json::json!({"motifs":[{"name":"epi","kind":"sheet","levels":[4],"at_m":0.002,"facing":"in","pitch_m":1e-5,
            "size_m":[1e-5,1e-5,2.5e-5],"template":"cell","rgb":[0.9,0.5,0.5],"pack":true,"gap":0.04,
            "nucleus":{"template":"ball","size_m":[5e-6,5e-6,8e-6],"pos":0.3}}]});
        let edge = 1.6e-4;
        let r = Recipe { id: "tissue.test.l4".into(), level: 4, edge, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let body = Ball(0.01);
        let k = PACK_K;
        let (mut area, mut cells, mut nuclei) = (0.0, 0usize, 0usize);
        let mut centres: Vec<V3> = vec![];
        for tx in 49..=50 {
            for ty in -1..=0 {
                for tz in -1..=0 {
                    let t = [tx, ty, tz];
                    let corner = tile_box(t, edge).0;
                    let out = r.region(&body, t);
                    // deterministic
                    let again = r.region(&body, t);
                    assert_eq!(out.iter().map(|b| b.count).sum::<usize>(), again.iter().map(|b| b.count).sum::<usize>());
                    for b in &out {
                        if b.prim == Prim::Mesh {
                            nuclei += b.count;
                            continue;
                        }
                        assert_eq!(b.prim, Prim::Sheet);
                        assert!(b.sheet_prisms, "packed cells are shaded as prisms (geom::expand_sheets)");
                        assert_eq!(b.index.len(), b.count * 12 * k, "same triangles per cell");
                        for c in 0..b.count {
                            let first = b.params[c * 4 + 2] as usize;
                            assert_eq!(b.params[c * 4 + 3] as usize, 2 * k + 2);
                            let pt = |v: usize| [b.points[v * 4] as f64 + corner[0], b.points[v * 4 + 1] as f64 + corner[1], b.points[v * 4 + 2] as f64 + corner[2]];
                            // the apical ring sits on the 2 mm iso-depth (r = 8 mm), within the dome / curvature slack
                            let a0 = pt(first);
                            assert!((dot(a0, a0).sqrt() - 0.008).abs() < 2e-6, "apical radius {}", dot(a0, a0).sqrt());
                            let mut cen = [0.0; 3];
                            for v in 0..k {
                                cen = add(cen, mul(pt(first + v), 1.0 / k as f64));
                            }
                            if cen[1].abs() < 1.0e-4 && cen[2].abs() < 1.0e-4 {
                                for v in 0..k {
                                    let (p0, p1) = (pt(first + v), pt(first + (v + 1) % k));
                                    let cr = cross(sub(p0, cen), sub(p1, cen));
                                    area += 0.5 * dot(cr, cr).sqrt();
                                }
                                cells += 1;
                                centres.push(cen);
                            }
                        }
                    }
                }
            }
        }
        // the patch |y|, |z| < 100 um on the r = 8 mm sphere is about 200 x 200 um; outlines are pulled in by the 4 % gap
        // (area x 0.96^2 = 0.92), so the cells cover 0.92 of it: less means holes, more means overlaps
        let cover = area / (2e-4 * 2e-4);
        assert!(cover > 0.85 && cover < 0.97, "cover {cover} with {cells} cells");
        // ~ (200 / 10)^2 = 400 cells, every one drawn once (no two tiles emit the same cell)
        assert!(cells > 250 && cells < 550, "cells {cells}");
        for i in 0..centres.len() {
            for j in i + 1..centres.len() {
                let d = sub(centres[i], centres[j]);
                assert!(dot(d, d).sqrt() > 2e-6, "two cells at the same place");
            }
        }
        assert!(nuclei > 0, "nuclei drawn");
    }

    #[test]
    fn inside_scatter_marks_its_instances_for_the_inner_wall() {
        let j = serde_json::json!({"motifs":[
            {"name":"alveolus","kind":"scatter","levels":[3],"d_m":[0.0,0.05],"pitch_m":1.8e-4,"size_m":[2e-4,2e-4,2e-4],"template":"ball","inside":true},
            {"name":"gland","kind":"scatter","levels":[3],"d_m":[0.0,0.05],"pitch_m":4e-4,"size_m":[3.5e-4,3.5e-4,3.5e-4],"template":"ball","size_jitter":0.0}]});
        let r = Recipe { id: "tissue.test.l3".into(), level: 3, edge: 2e-3, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let bs = r.region(&Ball(0.01), [0, 0, 0]);
        let (mut n_in, mut n_out) = (0, 0);
        for b in &bs {
            for i in 0..b.count {
                let w = b.params[i * 4 + 3];
                // both motifs share the ball batch: the glands are the 350 um ones (sacs 200 um +- 20 %)
                let t = &b.transforms[i * 12..i * 12 + 12];
                let size = ((t[0] as f64).powi(2) + (t[4] as f64).powi(2) + (t[8] as f64).powi(2)).sqrt();
                if size < 3.0e-4 {
                    assert_eq!(w, 40.0);
                    n_in += 1;
                } else {
                    assert_eq!(w, 0.0);
                    n_out += 1;
                }
            }
        }
        assert!(n_in > 100 && n_out > 5, "{n_in} {n_out}");
    }

    #[test]
    fn crimped_fibres_wave_sideways_by_their_amplitude() {
        let j = serde_json::json!({"motifs":[{"name":"collagen","kind":"fibre","levels":[4],"d_m":[0,0.0004],"pitch_m":2e-5,
            "radius_m":3e-6,"seg_m":8e-4,"cell_type":"collagen_fibre_bundle","crimp":{"wavelength_m":3e-5,"amplitude_m":3e-6}}]});
        let r = Recipe { id: "tissue.test".into(), level: 4, edge: 1.6e-4, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let z = (0.0098f64 / 1.6e-4).floor() as i64;
        let mut runs = 0;
        for x in (0..3).flat_map(|tx| r.region(&Ball(0.01), [tx, 0, z])).filter(|x| x.prim == Prim::Tube) {
            for s in 0..x.count {
                let i0 = x.index[s] as usize;
                let i1 = if s + 1 < x.count { x.index[s + 1] as usize } else { x.points.len() / 4 };
                if i1 - i0 < 30 {
                    continue; // a short run cut by the depth range
                }
                // the fibre runs along z (the axis): its points' sideways spread is the crimp
                let pts: Vec<[f64; 2]> = (i0..i1).map(|i| [x.points[i * 4] as f64, x.points[i * 4 + 1] as f64]).collect();
                let m = [pts.iter().map(|p| p[0]).sum::<f64>() / pts.len() as f64, pts.iter().map(|p| p[1]).sum::<f64>() / pts.len() as f64];
                let spread = pts.iter().map(|p| ((p[0] - m[0]).powi(2) + (p[1] - m[1]).powi(2)).sqrt()).fold(0.0, f64::max);
                assert!(spread > 0.7 * 3e-6 && spread < 1.2 * 3e-6, "{spread}");
                runs += 1;
            }
        }
        assert!(runs > 5, "{runs}");
    }

    #[test]
    fn osteocytes_lie_on_rings_around_their_canal() {
        // canals: thin columns along z (the Ball's axis) on the `osteon` lattice; osteocytes around them snap to rings
        // r0 + k ring within r1 of the nearest canal, long axis along z
        let j = serde_json::json!({"motifs":[
            {"name":"canal","kind":"fibre","levels":[4],"d_m":[0,0.002],"pitch_m":4.7e-4,"radius_m":2e-6,"seg_m":3e-3,"lattice":"osteon","cell_type":"haversian_canal"},
            {"name":"osteocyte","kind":"scatter","levels":[4],"d_m":[0,0.002],"pitch_m":3.2e-5,"size_m":[2.2e-5,9e-6,5e-6],"template":"ball","size_jitter":0.0,
             "around":{"lattice":"osteon","pitch_m":4.7e-4,"r0_m":4e-5,"r1_m":1e-4,"ring_m":2.2e-5}}]});
        let edge = 1.6e-4;
        let r = Recipe { id: "tissue.test".into(), level: 4, edge, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let z = (0.0095f64 / edge).floor() as i64;
        let (mut cols, mut cells): (Vec<[f64; 2]>, Vec<([f64; 3], [f64; 3])>) = (vec![], vec![]);
        for tx in -4..4 {
            for ty in -4..4 {
                let corner = [tx as f64 * edge, ty as f64 * edge, z as f64 * edge];
                for b in r.region(&Ball(0.01), [tx, ty, z]) {
                    if b.prim == Prim::Tube {
                        for i in 0..b.points.len() / 4 {
                            cols.push([corner[0] + b.points[i * 4] as f64, corner[1] + b.points[i * 4 + 1] as f64]);
                        }
                    } else {
                        for i in 0..b.count {
                            let t = &b.transforms[i * 12..i * 12 + 12];
                            cells.push(([corner[0] + t[3] as f64, corner[1] + t[7] as f64, corner[2] + t[11] as f64], [t[0] as f64, t[4] as f64, t[8] as f64]));
                        }
                    }
                }
            }
        }
        assert!(!cols.is_empty() && cells.len() > 50, "{} {}", cols.len(), cells.len());
        let mut on_ring = 0;
        for (c, xa) in &cells {
            let r = cols.iter().map(|q| ((c[0] - q[0]).powi(2) + (c[1] - q[1]).powi(2)).sqrt()).fold(f64::MAX, f64::min);
            if r > 1e-4 + 1e-9 {
                continue; // interstitial: left where it was (a ring cell is never past r1)
            }
            let k = (r - 4e-5) / 2.2e-5;
            assert!((k - k.round()).abs() < 1e-3, "off ring: r {r}");
            // long axis (column x of the transform, length 22 um) mostly along z
            let len = (xa[0] * xa[0] + xa[1] * xa[1] + xa[2] * xa[2]).sqrt();
            assert!(xa[2].abs() / len > 0.9, "not along the canal");
            on_ring += 1;
        }
        assert!(on_ring > 20, "{on_ring}");
    }

    /// a flowing cell's gate (detail.wgsl): shown in period `c` of the file (period count from the cell's phase)
    fn shown_at(y: f64, c: i64) -> bool {
        if y < 1000.0 {
            return true;
        }
        let mut gate = y.floor() as i64 - 1000;
        let inv = gate >= 4096;
        if inv {
            gate -= 4096;
        }
        let (ns, g) = (gate / 64, gate % 64);
        (c.rem_euclid(ns) == g) != inv
    }

    #[test]
    fn capillary_blood_carries_white_cells_and_platelets_at_their_shares() {
        // the file of red cells: some places taken by white cells, platelets between cells, all flowing with the file
        // (params w = -spacing)
        let mk = |wbc: f64, plt: f64| {
            let j = serde_json::json!({"motifs":[{"name":"capillary","kind":"network","levels":[4],"d_m":[0,0.004],"pitch_m":5e-5,"radius_m":3.5e-6,
                "rgb":[0.8,0.3,0.3],"cell_type":"capillary",
                "rbc":{"template":"rbc","d_m":7.5e-6,"t_m":2.4e-6,"volume_um3":90.0,"tube_hct":0.25,"speed_m_s":5e-4,"wbc_frac":wbc,"platelet_frac":plt}}]});
            Recipe { id: "tissue.test".into(), level: 4, edge: 1.6e-4, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() }
        };
        let count = |r: &Recipe| {
            let (mut rbc, mut wbc, mut plt, mut moving) = (0usize, 0usize, 0usize, true);
            let (mut flow_dirs, mut other_z): (Vec<[f64; 3]>, Vec<[f64; 3]>) = (vec![], vec![]);
            for t in 0..4 {
                for b in r.region(&Ball(0.01), [t, 0, 61]) {
                    let k = b.kind.clone().unwrap_or_default();
                    let n = b.count;
                    if !(k.ends_with("erythrocyte") || k.ends_with("leukocyte") || k.ends_with("platelet")) {
                        continue;
                    }
                    for i in 0..n {
                        moving &= b.params[i * 4 + 3] < 0.0;
                        if !shown_at(b.params[i * 4 + 1] as f64, 0) {
                            continue;
                        }
                        match k.as_str() {
                            k if k.ends_with("erythrocyte") => rbc += 1,
                            k if k.ends_with("leukocyte") => wbc += 1,
                            _ => plt += 1,
                        }
                        // the transform's z column (rows 0-2, column 2): the axis the viewer slides the cell along
                        let t = &b.transforms[i * 12..i * 12 + 12];
                        let z = norm([t[2] as f64, t[6] as f64, t[10] as f64]);
                        if k.ends_with("erythrocyte") { flow_dirs.push(z) } else { other_z.push(z) }
                    }
                }
            }
            (rbc, wbc, plt, moving, flow_dirs, other_z)
        };
        let (r0, w0, p0, _, files, _) = count(&mk(0.0, 0.0));
        assert!(r0 > 200 && w0 == 0 && p0 == 0, "{r0} {w0} {p0}");
        let (r1, w1, p1, mv, _, others) = count(&mk(0.05, 0.3));
        assert!(mv, "a white cell or platelet does not flow");
        // and slides along a red cell file's axis (the same links as without them), not across the vessel
        for z in &others {
            assert!(files.iter().any(|f| dot(*f, *z).abs() > 0.999), "a white cell or platelet flows off the vessel axis: {z:?}");
        }
        let tot = (r1 + w1) as f64;
        assert!((r1 + w1) == r0, "the white cells take red cells' places: {r1} + {w1} vs {r0}");
        assert!((w1 as f64 / tot - 0.05).abs() < 0.03, "white share {}", w1 as f64 / tot);
        assert!((p1 as f64 / tot - 0.3).abs() < 0.08, "platelets per cell {}", p1 as f64 / tot);
    }

    #[test]
    fn a_white_cell_travels_its_whole_link_one_slot_per_period() {
        // a link carrying a white cell: every slot holds a gated white cell and a gated red cell. In each period exactly one
        // white copy shows, a red cell shows in every other slot (one cell per slot, none doubled), and over N periods the
        // white cell visits all N slots of the link in flow order, rather than sliding one spacing and snapping back
        let j = serde_json::json!({"motifs":[{"name":"capillary","kind":"network","levels":[4],"d_m":[0,0.004],"pitch_m":5e-5,"radius_m":3.5e-6,
            "rgb":[0.8,0.3,0.3],"cell_type":"capillary",
            "rbc":{"template":"rbc","d_m":7.5e-6,"t_m":2.4e-6,"volume_um3":90.0,"tube_hct":0.25,"speed_m_s":5e-4,"wbc_frac":0.05,"platelet_frac":0.0}}]});
        let r = Recipe { id: "tissue.test".into(), level: 4, edge: 1.6e-4, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        // per gated link (phase bits, N): (anchor, flow axis, params y) of its red and white copies
        let mut links: std::collections::HashMap<(u32, i64), (Vec<(V3, V3, f64)>, Vec<(V3, V3, f64)>)> = Default::default();
        let mut reds: Vec<(V3, V3, f64)> = vec![];
        for t in 0..4 {
            let corner = tile_box([t, 0, 61], 1.6e-4).0;
            for b in r.region(&Ball(0.01), [t, 0, 61]) {
                let k = b.kind.clone().unwrap_or_default();
                if b.prim != Prim::Mesh || !(k.ends_with("erythrocyte") || k.ends_with("leukocyte")) {
                    continue;
                }
                for i in 0..b.count {
                    let y = b.params[i * 4 + 1];
                    if y < 1000.0 {
                        continue;
                    }
                    let m = &b.transforms[i * 12..i * 12 + 12];
                    let e = ([corner[0] + m[3] as f64, corner[1] + m[7] as f64, corner[2] + m[11] as f64], norm([m[2] as f64, m[6] as f64, m[10] as f64]), y as f64);
                    let ns = ((y.floor() as i64 - 1000) % 4096) / 64;
                    if k.ends_with("leukocyte") {
                        links.entry((y.fract().to_bits(), ns)).or_default().1.push(e);
                    } else {
                        reds.push(e);
                    }
                }
            }
        }
        // a red copy belongs to the link whose white copy shares its slot and flow axis (links leaving one junction share
        // their first slot; the phases' fractions differ in the last bits: y is a float32 of a different size)
        for e in reds {
            for l in links.values_mut() {
                if l.1.iter().any(|w| { let d = sub(w.0, e.0); dot(d, d) < 1e-18 && dot(w.1, e.1) > 0.9999 && (w.2.floor() as i64 - 1000) / 64 % 64 == ((e.2.floor() as i64 - 1000) % 4096) / 64 }) {
                    l.0.push(e);
                    break;
                }
            }
        }
        let with_white: Vec<_> = links.iter().filter(|(_, l)| !l.1.is_empty()).collect();
        assert!(with_white.len() >= 5, "links with a white cell {}", with_white.len());
        let mut long = 0;
        for ((_, ns), (reds, whites)) in with_white {
            let ns = *ns;
            assert_eq!(reds.len() as i64, ns, "a red copy per slot");
            assert_eq!(whites.len() as i64, ns, "a white copy per slot");
            let mut visited: Vec<V3> = vec![];
            for c in 0..2 * ns {
                let w: Vec<_> = whites.iter().filter(|e| shown_at(e.2, c)).collect();
                assert_eq!(w.len(), 1, "one white cell shown in period {c}");
                let r: Vec<_> = reds.iter().filter(|e| shown_at(e.2, c)).collect();
                assert_eq!(r.len() as i64, ns - 1, "the other slots hold red cells");
                for e in &r {
                    let d = sub(e.0, w[0].0);
                    assert!(dot(d, d) > 1e-18, "a red cell shown in the white cell's slot");
                }
                if c < ns && !visited.iter().any(|v| { let d = sub(*v, w[0].0); dot(d, d) < 1e-18 }) {
                    visited.push(w[0].0);
                }
            }
            assert_eq!(visited.len() as i64, ns, "the white cell visits every slot");
            if ns >= 4 {
                long += 1;
            }
        }
        assert!(long >= 3, "white cells on links of 4 cells or more: {long}");
    }

    #[test]
    fn marrow_cells_keep_out_of_the_fat_cells_and_their_nuclei_follow() {
        // `avoid`: a dense scatter of marrow cells and a sparse one of big fat cells; no marrow cell's centre lies inside a
        // fat cell grown by the margin, and the nucleus motif (same lattice and avoid) keeps exactly the same sites
        let av = serde_json::json!({"motifs":["fat"],"margin_m":5e-6});
        let j = serde_json::json!({"motifs":[
            {"name":"fat","kind":"scatter","levels":[4],"d_m":[0,0.004],"pitch_m":7e-5,"prob":0.6,"size_m":[7e-5,7e-5,7e-5],"template":"ball","lattice":"fat","size_jitter":0.2},
            {"name":"cell","kind":"scatter","levels":[4],"d_m":[0,0.004],"pitch_m":1.6e-5,"prob":0.55,"size_m":[1e-5,1e-5,1e-5],"template":"ball","lattice":"mc","size_jitter":0.1,"avoid":av.clone()},
            {"name":"nuc","kind":"scatter","levels":[4],"d_m":[0,0.004],"pitch_m":1.6e-5,"prob":0.55,"size_m":[4e-6,4e-6,4e-6],"template":"ball","lattice":"mc","size_jitter":0.1,"avoid":av}]});
        let edge = 1.6e-4;
        let r = Recipe { id: "tissue.test".into(), level: 4, edge, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let (mut fat, mut cells, mut nucs): (Vec<[V3; 4]>, Vec<V3>, Vec<V3>) = (vec![], vec![], vec![]);
        for tx in 0..3 {
            for ty in 0..3 {
                let t = [tx, ty, 61];
                let corner = tile_box(t, edge).0;
                for b in r.region(&Ball(0.01), t) {
                    if b.prim != Prim::Mesh {
                        continue;
                    }
                    for i in 0..b.count {
                        let m = &b.transforms[i * 12..i * 12 + 12];
                        let f = |k: usize| [m[k] as f64, m[4 + k] as f64, m[8 + k] as f64];
                        let c = [corner[0] + m[3] as f64, corner[1] + m[7] as f64, corner[2] + m[11] as f64];
                        let size = dot(f(0), f(0)).sqrt();
                        if size > 4e-5 { fat.push([c, f(0), f(1), f(2)]) } else if size > 7e-6 { cells.push(c) } else { nucs.push(c) }
                    }
                }
            }
        }
        assert!(fat.len() >= 10 && cells.len() > 300, "fat {} cells {}", fat.len(), cells.len());
        for c in &cells {
            for e in &fat {
                let d = sub(*c, e[0]);
                let q: f64 = (1..4).map(|k| { let a = dot(e[k], e[k]).sqrt(); (dot(d, e[k]) / a / (0.5 * a + 5e-6)).powi(2) }).sum();
                assert!(q >= 1.0 - 1e-6, "a marrow cell inside a fat cell: {q}");
            }
        }
        assert_eq!(cells.len(), nucs.len(), "a nucleus per cell");
        for n in &nucs {
            assert!(cells.iter().any(|c| { let d = sub(*c, *n); dot(d, d) < 1e-18 }), "a nucleus without its cell");
        }
        // and without avoid the cells do overlap the fat (the check above means something)
        let j2 = serde_json::json!({"motifs":[
            {"name":"fat","kind":"scatter","levels":[4],"d_m":[0,0.004],"pitch_m":7e-5,"prob":0.6,"size_m":[7e-5,7e-5,7e-5],"template":"ball","lattice":"fat","size_jitter":0.2},
            {"name":"cell","kind":"scatter","levels":[4],"d_m":[0,0.004],"pitch_m":1.6e-5,"prob":0.55,"size_m":[1e-5,1e-5,1e-5],"template":"ball","lattice":"mc","size_jitter":0.1},
            {"name":"nuc","kind":"scatter","levels":[4],"d_m":[0,0.004],"pitch_m":1.6e-5,"prob":0.55,"size_m":[4e-6,4e-6,4e-6],"template":"ball","lattice":"mc","size_jitter":0.1}]});
        let r2 = Recipe { id: "tissue.test".into(), level: 4, edge, sid: "x".into(), motifs: parse_motifs(&j2).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let n2: usize = r2.region(&Ball(0.01), [1, 1, 61]).iter().filter(|b| b.prim == Prim::Mesh).map(|b| b.count).sum();
        let n1: usize = r.region(&Ball(0.01), [1, 1, 61]).iter().filter(|b| b.prim == Prim::Mesh).map(|b| b.count).sum();
        assert!(n2 > n1 + 50, "avoid dropped too few: {n1} vs {n2} (cells, nuclei and fat)");
    }

    #[test]
    fn marrow_vessels_run_between_the_fat_cells() {
        // a network with `avoid`: no vessel point inside a fat cell grown by the margin; without it many are
        let mk = |avoid: bool| {
            let mut net = serde_json::json!({"name":"cap","kind":"network","levels":[4],"d_m":[0,0.004],"pitch_m":5e-5,"radius_m":3.5e-6,"rgb":[0.8,0.2,0.2],"cell_type":"capillary"});
            if avoid {
                net["avoid"] = serde_json::json!({"motifs":["fat"],"margin_m":4e-6});
            }
            let j = serde_json::json!({"motifs":[
                {"name":"fat","kind":"scatter","levels":[4],"d_m":[0,0.004],"pitch_m":7e-5,"prob":0.6,"size_m":[7e-5,7e-5,7e-5],"template":"ball","lattice":"fat","size_jitter":0.2}, net]});
            Recipe { id: "tissue.test".into(), level: 4, edge: 1.6e-4, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() }
        };
        let run = |r: &Recipe| {
            let (mut fat, mut pts): (Vec<[V3; 4]>, Vec<V3>) = (vec![], vec![]);
            for tx in 0..3 {
                for ty in 0..3 {
                    let t = [tx, ty, 61];
                    let corner = tile_box(t, 1.6e-4).0;
                    for b in r.region(&Ball(0.01), t) {
                        if b.prim == Prim::Mesh {
                            for i in 0..b.count {
                                let m = &b.transforms[i * 12..i * 12 + 12];
                                let f = |k: usize| [m[k] as f64, m[4 + k] as f64, m[8 + k] as f64];
                                fat.push([[corner[0] + m[3] as f64, corner[1] + m[7] as f64, corner[2] + m[11] as f64], f(0), f(1), f(2)]);
                            }
                        } else if b.prim == Prim::Tube {
                            for v in 0..b.points.len() / 4 {
                                pts.push([b.points[v * 4] as f64 + corner[0], b.points[v * 4 + 1] as f64 + corner[1], b.points[v * 4 + 2] as f64 + corner[2]]);
                            }
                        }
                    }
                }
            }
            let inside = pts.iter().filter(|q| fat.iter().any(|e| {
                let d = sub(**q, e[0]);
                (1..4).map(|k| { let a = dot(e[k], e[k]).sqrt(); (dot(d, e[k]) / a / (0.5 * a)).powi(2) }).sum::<f64>() < 1.0
            })).count();
            (pts.len(), inside)
        };
        let (n0, in0) = run(&mk(false));
        let (n1, in1) = run(&mk(true));
        assert!(in0 > 50, "without avoid the vessels cross the fat: {in0} of {n0}");
        assert!(n1 > 100 && in1 == 0, "vessel points inside fat cells: {in1} of {n1}");
    }

    #[test]
    fn ring_cells_found_with_the_narrow_scan_margin() {
        // the ring cells a tile owns are the same whether the lattice is scanned with the ring reach or a 0.5 mm margin
        let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../../generators/tissue.bone.l4/generator.json")).unwrap();
        let s = GenSpec::parse(&txt).unwrap();
        let ms = parse_motifs(s.recipe.as_ref().unwrap()).unwrap();
        let r = Recipe { id: s.id.clone(), level: 4, edge: s.tile_edge_m, sid: "x".into(), motifs: ms.clone(), seed: 0, child: None, family: "tissue.bone".into() };
        let body = Ball(0.01);
        let pr = Probe { body: &body, h: 2.5e-4 };
        let k0 = ((0.01 - 0.003) / s.tile_edge_m) as i64;
        let mut n = [0usize; 2];
        for m in ms.iter().filter(|m| m.around.is_some() && m.levels.contains(&4)) {
            let ar = m.around.as_ref().unwrap();
            assert!(ring_reach(ar) <= ar.r1.max(ar.r0) + 1e-12);
            for t in [[0, 0, k0], [1, 0, k0], [0, 1, k0 + 3], [-1, -1, k0 + 6]] {
                let (lo, hi) = tile_box(t, s.tile_edge_m);
                let own = |v: Vec<Inst>| { let mut c: Vec<[i64; 3]> = v.iter().filter(|i| owned(i.c, t, s.tile_edge_m)).map(|i| [(i.c[0] * 1e9) as i64, (i.c[1] * 1e9) as i64, (i.c[2] * 1e9) as i64]).collect(); c.sort(); c };
                let narrow = own(r.instances(m, &pr, lo, hi));
                let w = 5e-4;
                let wide = own(r.instances(m, &pr, [lo[0] - w, lo[1] - w, lo[2] - w], [hi[0] + w, hi[1] + w, hi[2] + w]));
                assert_eq!(narrow, wide, "{}: cells lost with the narrow margin", m.name);
                n[if ar.only { 0 } else { 1 }] += narrow.len();
            }
        }
        assert!(n[0] >= 20 && n[1] >= 50, "checked {n:?}");
    }

    #[test]
    #[ignore]
    fn time_bone_l4_motifs() {
        let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../../generators/tissue.bone.l4/generator.json")).unwrap();
        let s = GenSpec::parse(&txt).unwrap();
        let base = parse_motifs(s.recipe.as_ref().unwrap()).unwrap();
        let edge = s.tile_edge_m;
        let mk = |ms: Vec<Motif>| Recipe { id: s.id.clone(), level: 4, edge, sid: "x".into(), motifs: ms, seed: 0, child: None, family: "tissue.bone".into() };
        // tiles 0.5-3 mm below the surface of a 1 cm ball
        let k0 = ((0.01 - 0.003) / edge) as i64;
        let tiles: Vec<[i64; 3]> = (0..8).map(|i| [i % 2, (i / 2) % 2, k0 + (i / 4) as i64 * ((0.002 / edge) as i64)]).collect();
        let run = |r: &Recipe| { let t = std::time::Instant::now(); let mut n = 0; for t in &tiles { for b in r.region(&Ball(0.01), *t) { n += b.count; } } (t.elapsed().as_secs_f64() * 1e3 / tiles.len() as f64, n) };
        let (all, n) = run(&mk(base.clone()));
        eprintln!("edge {edge} all {all:.1} ms/tile, {n} inst");
        for k in 0..base.len() {
            if !base[k].levels.contains(&4) { continue; }
            let mut ms = base.clone();
            ms[k].levels = vec![];
            let (t, n2) = run(&mk(ms));
            eprintln!("  without {:30} {:8.1} ms/tile (saves {:7.1})  inst {}", base[k].name, t, all - t, n - n2);
        }
    }

    #[test]
    fn osteocytes_within_the_trabeculae_only() {
        // `inside_of`: cells only where they lie inside another scatter's instances (shrunk by the inset)
        let j = serde_json::json!({"motifs":[
            {"name":"strut","kind":"scatter","levels":[4],"d_m":[0,0.004],"pitch_m":2e-4,"prob":0.7,"size_m":[3e-4,8e-5,8e-5],"template":"ball","lattice":"strut","size_jitter":0.1},
            {"name":"ocy","kind":"scatter","levels":[4],"d_m":[0,0.004],"pitch_m":3.2e-5,"size_m":[1.5e-5,6e-6,4e-6],"template":"ball","lattice":"ocy",
             "inside_of":{"motifs":["strut"],"inset_m":5e-6}}]});
        let r = Recipe { id: "tissue.test".into(), level: 4, edge: 1.6e-4, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let (mut struts, mut cells): (Vec<[V3; 4]>, Vec<V3>) = (vec![], vec![]);
        for tx in -1..4 {
            for ty in -1..4 {
                for tz in 60..63 {
                    let t = [tx, ty, tz];
                    let corner = tile_box(t, 1.6e-4).0;
                    for b in r.region(&Ball(0.01), t) {
                        if b.prim != Prim::Mesh {
                            continue;
                        }
                        for i in 0..b.count {
                            let m = &b.transforms[i * 12..i * 12 + 12];
                            let f = |k: usize| [m[k] as f64, m[4 + k] as f64, m[8 + k] as f64];
                            let c = [corner[0] + m[3] as f64, corner[1] + m[7] as f64, corner[2] + m[11] as f64];
                            if dot(f(0), f(0)).sqrt() > 1e-4 { struts.push([c, f(0), f(1), f(2)]) } else { cells.push(c) }
                        }
                    }
                }
            }
        }
        assert!(struts.len() >= 3 && cells.len() >= 20, "struts {} cells {}", struts.len(), cells.len());
        // the cells well inside the generated block: inside a strut shrunk by the inset
        let mid = |p: V3| p[0] > 0.0 && p[0] < 4.8e-4 && p[1] > 0.0 && p[1] < 4.8e-4 && p[2] > 60.5 * 1.6e-4 && p[2] < 62.5 * 1.6e-4;
        let mut n = 0;
        for c in cells.iter().filter(|c| mid(**c)) {
            n += 1;
            let ok = struts.iter().any(|e| {
                let d = sub(*c, e[0]);
                (1..4).map(|k| { let a = dot(e[k], e[k]).sqrt(); (dot(d, e[k]) / a / (0.5 * a - 5e-6)).powi(2) }).sum::<f64>() < 1.0 + 1e-6
            });
            assert!(ok, "an osteocyte outside the trabeculae");
        }
        assert!(n >= 5, "checked {n}");
    }

    #[test]
    fn a_canal_lining_has_only_cells_on_its_ring() {
        // `only`: the cells within r1 of a canal go onto the ring (inside the canal wall), the rest are dropped
        let j = serde_json::json!({"motifs":[
            {"name":"canal","kind":"fibre","levels":[4],"d_m":[0,0.002],"pitch_m":4.7e-4,"radius_m":2e-6,"seg_m":3e-3,"lattice":"osteon","cell_type":"haversian_canal"},
            {"name":"lining","kind":"scatter","levels":[4],"d_m":[0,0.002],"pitch_m":1.9e-5,"size_m":[2e-5,1e-5,2.5e-6],"template":"ball","size_jitter":0.0,
             "around":{"lattice":"osteon","pitch_m":4.7e-4,"r0_m":2e-5,"r1_m":3e-5,"ring_m":1e-3,"only":true}}]});
        let edge = 1.6e-4;
        let r = Recipe { id: "tissue.test".into(), level: 4, edge, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let z = (0.0095f64 / edge).floor() as i64;
        let (mut cols, mut cells): (Vec<[f64; 2]>, Vec<[f64; 3]>) = (vec![], vec![]);
        for tx in -4..4 {
            for ty in -4..4 {
                let corner = [tx as f64 * edge, ty as f64 * edge, z as f64 * edge];
                for b in r.region(&Ball(0.01), [tx, ty, z]) {
                    if b.prim == Prim::Tube {
                        for i in 0..b.points.len() / 4 {
                            cols.push([corner[0] + b.points[i * 4] as f64, corner[1] + b.points[i * 4 + 1] as f64]);
                        }
                    } else {
                        for i in 0..b.count {
                            let t = &b.transforms[i * 12..i * 12 + 12];
                            cells.push([corner[0] + t[3] as f64, corner[1] + t[7] as f64, corner[2] + t[11] as f64]);
                        }
                    }
                }
            }
        }
        assert!(cells.len() > 20, "{}", cells.len());
        for c in &cells {
            let r = cols.iter().map(|q| ((c[0] - q[0]).powi(2) + (c[1] - q[1]).powi(2)).sqrt()).fold(f64::MAX, f64::min);
            assert!((r - 2e-5).abs() < 1e-9, "off the lining: r {r}");
        }
    }

    #[test]
    fn osteoclast_nuclei_lie_inside_their_osteoclast() {
        // an osteoclast (one cell per site on the canal's ring) and its nucleus motif on the same lattice and ring with a
        // group of 3-8: every nucleus lies wholly inside its own cell (its extreme points inside the cell's ellipsoid),
        // and the cells hold several nuclei each
        let ring = serde_json::json!({"lattice":"osteon","pitch_m":4.7e-4,"r0_m":1.6e-5,"r1_m":3e-5,"ring_m":1e-3,"only":true});
        let j = serde_json::json!({"motifs":[
            {"name":"canal","kind":"fibre","levels":[4],"d_m":[0,0.002],"pitch_m":4.7e-4,"radius_m":2.25e-5,"seg_m":3e-3,"lattice":"osteon","cell_type":"haversian_canal"},
            {"name":"oc","kind":"scatter","levels":[4],"d_m":[0,0.002],"pitch_m":6e-5,"prob":0.5,"size_m":[4e-5,1.8e-5,1.2e-5],"template":"ball","orient":"axis","tilt":0.05,"size_jitter":0.1,"lattice":"oc","around":ring.clone()},
            {"name":"ocn","kind":"scatter","levels":[4],"d_m":[0,0.002],"pitch_m":6e-5,"prob":0.5,"size_m":[5e-6,4e-6,3e-6],"template":"ball","orient":"axis","tilt":0.05,"size_jitter":0.1,"lattice":"oc","around":ring,"group":{"n":[3,8],"step_m":4.5e-6}}]});
        let edge = 1.6e-4;
        let motifs = parse_motifs(&j).unwrap();
        let r = Recipe { id: "tissue.test".into(), level: 4, edge, sid: "x".into(), motifs, seed: 0, child: None, family: "tissue.test".into() };
        let z = (0.0095f64 / edge).floor() as i64;
        // (centre, axes scaled to the full size) per cell / nucleus, told apart by their size
        let (mut cells, mut nucs): (Vec<[V3; 4]>, Vec<[V3; 4]>) = (vec![], vec![]);
        for tx in -4..4 {
            for ty in -4..4 {
                for tz in z - 1..=z + 1 {
                    let corner = [tx as f64 * edge, ty as f64 * edge, tz as f64 * edge];
                    for b in r.region(&Ball(0.01), [tx, ty, tz]) {
                        if b.prim != Prim::Mesh {
                            continue;
                        }
                        for i in 0..b.count {
                            let t = &b.transforms[i * 12..i * 12 + 12];
                            let f = |k: usize| [t[k] as f64, t[4 + k] as f64, t[8 + k] as f64];
                            let e = [[corner[0] + t[3] as f64, corner[1] + t[7] as f64, corner[2] + t[11] as f64], f(0), f(1), f(2)];
                            if dot(e[1], e[1]).sqrt() > 2e-5 { cells.push(e) } else { nucs.push(e) }
                        }
                    }
                }
            }
        }
        assert!(cells.len() >= 5 && nucs.len() >= 3 * cells.len(), "cells {} nuclei {}", cells.len(), nucs.len());
        // the point's coordinates in a cell's frame, in half-sizes (inside the ellipsoid when the squares sum to <= 1)
        let inside = |c: &[V3; 4], p: V3| -> f64 { let d = sub(p, c[0]); (1..4).map(|k| (2.0 * dot(d, c[k]) / dot(c[k], c[k])).powi(2)).sum() };
        // (nuclei well inside the generated block: a cell near its border may belong to a tile not generated)
        let mid = |p: V3| p[0].abs() < 3.0 * edge && p[1].abs() < 3.0 * edge && (p[2] - (z as f64 + 0.5) * edge).abs() < edge;
        let mut checked = 0;
        for n in nucs.iter().filter(|n| mid(n[0])) {
            checked += 1;
            let home = cells.iter().min_by(|a, b| inside(a, n[0]).partial_cmp(&inside(b, n[0])).unwrap()).unwrap();
            for k in 1..4 {
                for sgn in [-0.5, 0.5] {
                    let p = add(n[0], mul(n[k], sgn));
                    assert!(inside(home, p) <= 1.0, "a nucleus pokes out of its osteoclast: {}", inside(home, p));
                }
            }
        }
        assert!(checked >= 20, "nuclei checked {checked}");
    }

    #[test]
    fn canal_near_is_the_middle_of_the_osteocyte_rings() {
        // the guided zoom into bone aims at canal_near: the canal (a tube of the canal motif) runs through that point along
        // the axis, and the osteocytes ring it
        let j = serde_json::json!({"motifs":[
            {"name":"canal","kind":"fibre","levels":[4],"d_m":[0,0.002],"pitch_m":4.7e-4,"radius_m":2e-6,"seg_m":3e-3,"lattice":"osteon","cell_type":"haversian_canal"},
            {"name":"osteocyte","kind":"scatter","levels":[4],"d_m":[0,0.002],"pitch_m":3.2e-5,"size_m":[2.2e-5,9e-6,5e-6],"template":"ball","size_jitter":0.0,
             "around":{"lattice":"osteon","pitch_m":4.7e-4,"r0_m":4e-5,"r1_m":1e-4,"ring_m":2.2e-5}}]});
        let edge = 1.6e-4;
        let r = Recipe { id: "tissue.test".into(), level: 4, edge, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let z = (0.0095f64 / edge).floor() as i64;
        let mut cols: Vec<[f64; 2]> = vec![];
        for tx in -4..4 {
            for ty in -4..4 {
                let corner = [tx as f64 * edge, ty as f64 * edge, z as f64 * edge];
                for b in r.region(&Ball(0.01), [tx, ty, z]) {
                    if b.prim == Prim::Tube {
                        for i in 0..b.points.len() / 4 {
                            cols.push([corner[0] + b.points[i * 4] as f64, corner[1] + b.points[i * 4 + 1] as f64]);
                        }
                    }
                }
            }
        }
        assert!(!cols.is_empty());
        for p in [[1.0e-4, -2.0e-4, 0.0094], [-3.1e-4, 0.5e-4, 0.0096], [0.0, 0.0, 0.0095]] {
            let (c, a) = r.canal_near(&Ball(0.01), p).expect("bone has canals");
            assert!((a[2].abs() - 1.0).abs() < 1e-9, "axis {a:?}");
            assert!((c[2] - p[2]).abs() < 1e-12, "moved along the axis");
            let d = cols.iter().map(|q| ((c[0] - q[0]).powi(2) + (c[1] - q[1]).powi(2)).sqrt()).fold(f64::MAX, f64::min);
            assert!(d < 1e-7, "no canal through {c:?}: nearest {d}");
            // and it is the nearest canal to p
            let dp = ((c[0] - p[0]).powi(2) + (c[1] - p[1]).powi(2)).sqrt();
            let best = cols.iter().map(|q| ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt()).fold(f64::MAX, f64::min);
            assert!(dp < best + 1e-7, "{dp} vs {best}");
        }
        // next to the surface: the nearest canal's point outside is moved along the canal to inside, or left at p
        let p = [2.0e-4, 1.0e-4, 0.00995];
        let (c, _) = r.canal_near(&Ball(0.01), p).unwrap();
        let rad = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        assert!(rad < 0.01 - 1e-4 || c == p, "outside: {c:?}");
        // other tissue: none
        let plain = Recipe { id: "tissue.test".into(), level: 4, edge, sid: "x".into(), motifs: parse_motifs(&serde_json::json!({"motifs":[j["motifs"][0].clone()]})).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        assert!(plain.canal_near(&Ball(0.01), [0.0, 0.0, 0.0095]).is_none());
    }

    #[test]
    fn grouped_scatter_places_isogenous_groups_with_one_nucleus_each() {
        // cartilage: 2-5 cells per lattice site stacked 14 um apart; the nucleus motif on the same lattice and group puts one
        // nucleus at the centre of every cell, also across tile borders
        let j = serde_json::json!({"motifs":[
            {"name":"chondrocyte","kind":"scatter","levels":[4],"d_m":[0.0,0.05],"pitch_m":7e-5,"size_m":[1.2e-5,1.7e-5,1.5e-5],"template":"ball","lattice":"chondro","group":{"n":[2,5],"step_m":1.4e-5}},
            {"name":"nucleus","kind":"scatter","levels":[4],"d_m":[0.0,0.05],"pitch_m":7e-5,"size_m":[6e-6,6e-6,6e-6],"template":"ball","lattice":"chondro","size_jitter":0.1,"group":{"n":[2,5],"step_m":1.4e-5}}]});
        let r = Recipe { id: "tissue.test".into(), level: 4, edge: 1.6e-4, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let z = (0.0098f64 / 1.6e-4).floor() as i64;
        let (mut cells, mut nuclei) = (vec![], vec![]);
        for tx in 0..3 {
            for ty in 0..3 {
                let tile = [tx, ty, z];
                let corner = [tx as f64 * 1.6e-4, ty as f64 * 1.6e-4, z as f64 * 1.6e-4];
                for b in r.region(&Ball(0.01), tile) {
                    for i in 0..b.count {
                        let t = &b.transforms[i * 12..i * 12 + 12];
                        let size = ((t[0] as f64).powi(2) + (t[4] as f64).powi(2) + (t[8] as f64).powi(2)).sqrt();
                        let c = [corner[0] + t[3] as f64, corner[1] + t[7] as f64, corner[2] + t[11] as f64];
                        if size > 9e-6 { cells.push(c) } else { nuclei.push(c) }
                    }
                }
            }
        }
        assert!(cells.len() > 20, "{}", cells.len());
        assert_eq!(cells.len(), nuclei.len());
        let d = |a: &[f64; 3], b: &[f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
        for n in &nuclei {
            assert!(cells.iter().any(|c| d(c, n) < 1e-7), "a nucleus outside every cell");
        }
        // every cell has a group mate close by (a cluster: neighbours 1 - 1.45 steps apart, nudged up to 12 %)
        // (cells of the middle tile, away from the edge of the tiles generated)
        let inner = |c: &[f64; 3]| (0..2).all(|a| c[a] > 1.6e-4 + 4e-5 && c[a] < 3.2e-4 - 4e-5);
        for (i, c) in cells.iter().enumerate().filter(|(_, c)| inner(c)) {
            let near = cells.iter().enumerate().filter(|(k, o)| *k != i && d(c, o) < 1.6 * 1.4e-5).count();
            assert!(near >= 1, "a lone cell");
        }
    }

    #[test]
    fn alveolar_cells_and_capillaries_lie_in_the_walls_between_sacs() {
        // lung: air sacs (balls at L3) whose walls are the planes halfway between neighbouring centres; the cover's cells
        // sit a few um off those planes and the capillaries lie in them, none crossing a sac's open air
        let j = serde_json::json!({"motifs":[
            {"name":"alveolus","kind":"scatter","levels":[3],"d_m":[0.0,0.05],"pitch_m":1.8e-4,"size_m":[2e-4,2e-4,2e-4],"template":"ball","lattice":"alveolus","size_jitter":0.2},
            {"name":"cell","kind":"cover","levels":[4],"parent":"alveolus","shape":"ball","cell_m":[3.5e-5,3.5e-5,2.5e-6],"facing":"out","template":"squame","walls":"alveolus"},
            {"name":"capillary","kind":"network","levels":[4],"d_m":[0.0,0.05],"pitch_m":2.5e-5,"radius_m":3.5e-6,"rgb":[0.8,0.2,0.2],"walls":"alveolus"}]});
        let body = Ball(0.01);
        let motifs = parse_motifs(&j).unwrap();
        let l3 = Recipe { id: "tissue.test.l3".into(), level: 3, edge: 2e-3, sid: "x".into(), motifs: motifs.clone(), seed: 0, child: None, family: "tissue.test".into() };
        let mut sacs: Vec<V3> = vec![];
        for b in l3.region(&body, [0, 0, 0]) {
            if b.prim == Prim::Mesh {
                for i in 0..b.count {
                    let t = &b.transforms[i * 12..i * 12 + 12];
                    sacs.push([t[3] as f64, t[7] as f64, t[11] as f64]);
                }
            }
        }
        assert!(sacs.len() > 200, "sacs {}", sacs.len());
        // distance of a point from the wall between its two nearest sacs
        let off_wall = |q: V3| onto_wall(q, &sacs).unwrap().1;
        let edge = 1.6e-4;
        let l4 = Recipe { id: "tissue.test.l4".into(), level: 4, edge, sid: "x".into(), motifs, seed: 0, child: None, family: "tissue.test".into() };
        let (mut cells, mut cells_in_wall, mut pts, mut pts_in_wall) = (0, 0, 0, 0);
        for t in [[5, 5, 5], [6, 5, 5], [5, 6, 6]] {
            let corner = tile_box(t, edge).0;
            for b in l4.region(&body, t) {
                if b.prim == Prim::Mesh {
                    for i in 0..b.count {
                        let m = &b.transforms[i * 12..i * 12 + 12];
                        let c = [m[3] as f64 + corner[0], m[7] as f64 + corner[1], m[11] as f64 + corner[2]];
                        cells += 1;
                        // base 3 um off the mid-plane, the centre half the cell's height further into the air (type II
                        // cells are cuboidal, 9 um)
                        let h = ((m[2] as f64).powi(2) + (m[6] as f64).powi(2) + (m[10] as f64).powi(2)).sqrt();
                        if off_wall(c) < 3e-6 + 0.5 * h + 1.5e-6 {
                            cells_in_wall += 1;
                        }
                    }
                } else if b.prim == Prim::Tube {
                    for v in 0..b.points.len() / 4 {
                        let q = [b.points[v * 4] as f64 + corner[0], b.points[v * 4 + 1] as f64 + corner[1], b.points[v * 4 + 2] as f64 + corner[2]];
                        pts += 1;
                        if off_wall(q) < 2e-7 {
                            pts_in_wall += 1;
                        }
                    }
                }
            }
        }
        assert!(cells > 100 && pts > 100, "cells {cells} vessel points {pts}");
        assert!(cells_in_wall as f64 > 0.8 * cells as f64, "cells in a wall {cells_in_wall} of {cells}");
        assert!(pts_in_wall as f64 > 0.95 * pts as f64, "vessel points in a wall {pts_in_wall} of {pts}");
    }

    #[test]
    fn alveolar_macrophages_lie_on_the_septa_facing_the_air() {
        // a sparse scatter with walls: each cell lies on the wall between its two nearest sacs (centre WALL_OFF + half its
        // height off the mid-plane, z along the wall's normal), on both sides of the walls, not floating in the air
        let j = serde_json::json!({"motifs":[
            {"name":"alveolus","kind":"scatter","levels":[3],"d_m":[0.0,0.05],"pitch_m":1.8e-4,"size_m":[2e-4,2e-4,2e-4],"template":"ball","lattice":"alveolus","size_jitter":0.2},
            {"name":"am","kind":"scatter","levels":[4],"d_m":[0.0,0.05],"pitch_m":6e-5,"prob":0.25,"size_m":[2e-5,1.8e-5,1e-5],"template":"ball","walls":"alveolus","size_jitter":0.15}]});
        let body = Ball(0.01);
        let motifs = parse_motifs(&j).unwrap();
        let l3 = Recipe { id: "tissue.test.l3".into(), level: 3, edge: 2e-3, sid: "x".into(), motifs: motifs.clone(), seed: 0, child: None, family: "tissue.test".into() };
        let mut sacs: Vec<V3> = vec![];
        for b in l3.region(&body, [0, 0, 0]) {
            if b.prim == Prim::Mesh {
                for i in 0..b.count {
                    let t = &b.transforms[i * 12..i * 12 + 12];
                    sacs.push([t[3] as f64, t[7] as f64, t[11] as f64]);
                }
            }
        }
        let edge = 1.6e-4;
        let l4 = Recipe { id: "tissue.test.l4".into(), level: 4, edge, sid: "x".into(), motifs, seed: 0, child: None, family: "tissue.test".into() };
        let (mut n, mut on_wall, mut flat, mut plus) = (0, 0, 0, 0);
        let mut seen: Vec<V3> = vec![];
        for tx in 4..=7 {
            for ty in 4..=6 {
                for tz in 4..=6 {
                    let t = [tx, ty, tz];
                    let corner = tile_box(t, edge).0;
                    for b in l4.region(&body, t) {
                        if b.prim != Prim::Mesh {
                            continue;
                        }
                        for i in 0..b.count {
                            let m = &b.transforms[i * 12..i * 12 + 12];
                            let c = [m[3] as f64 + corner[0], m[7] as f64 + corner[1], m[11] as f64 + corner[2]];
                            assert!(!seen.iter().any(|q| { let e = sub(*q, c); dot(e, e) < 1e-18 }), "a cell drawn by two tiles");
                            seen.push(c);
                            n += 1;
                            let zc = [m[2] as f64, m[6] as f64, m[10] as f64];
                            let h = dot(zc, zc).sqrt();
                            let (_, d, (a, bb)) = onto_wall(c, &sacs).unwrap();
                            if (d - (WALL_OFF + 0.5 * h)).abs() < 0.3e-6 {
                                on_wall += 1;
                            }
                            let wn = norm(sub(sacs[bb], sacs[a]));
                            let cz = dot(norm(zc), wn);
                            if cz.abs() > 0.999 {
                                flat += 1;
                            }
                            if cz > 0.0 {
                                plus += 1;
                            }
                        }
                    }
                }
            }
        }
        // 36 tiles of (160 um)^3 = 1.5e8 um3, one cell per (60 um)^3 / 0.25 = 8.6e5 um3: ~170
        assert!(n > 100 && n < 260, "macrophages {n}");
        assert!(on_wall as f64 > 0.97 * n as f64, "on a wall {on_wall} of {n}");
        assert!(flat as f64 > 0.97 * n as f64, "lying flat {flat} of {n}");
        assert!(plus > n / 4 && plus < 3 * n / 4, "both sides of the walls: {plus} of {n}");
    }

    #[test]
    fn capillary_network_is_connected_across_tiles() {
        // a capillary bed 0.5-1.5 mm under the surface of a 10 mm ball: links end on shared junctions, so walking the
        // links from one junction reaches almost every other one, also across tile borders
        let j = serde_json::json!({"motifs":[{"name":"capillary","kind":"network","levels":[4],"d_m":[0.0005,0.0015],
            "pitch_m":5e-5,"radius_m":3.5e-6,"rgb":[0.8,0.2,0.2]}]});
        let edge = 1.6e-4;
        let r = Recipe { id: "tissue.test.l4".into(), level: 4, edge, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let body = Ball(0.01);
        let mut ends: Vec<(V3, V3)> = vec![];
        for tx in 54..=55 {
            for ty in -1..=0 {
                for tz in -1..=0 {
                    let t = [tx, ty, tz];
                    let corner = tile_box(t, edge).0;
                    for b in r.region(&body, t) {
                        assert_eq!(b.prim, Prim::Tube);
                        let n = b.points.len() / 4;
                        let starts: Vec<usize> = b.index.iter().map(|v| *v as usize).collect();
                        for (pi, &s0) in starts.iter().enumerate() {
                            let e0 = if pi + 1 < starts.len() { starts[pi + 1] } else { n };
                            let pt = |v: usize| [b.points[v * 4] as f64 + corner[0], b.points[v * 4 + 1] as f64 + corner[1], b.points[v * 4 + 2] as f64 + corner[2]];
                            ends.push((pt(s0), pt(e0 - 1)));
                            // radius ~3.5 um
                            let rr = b.points[s0 * 4 + 3] as f64;
                            assert!(rr > 2e-6 && rr < 5e-6, "radius {rr}");
                        }
                    }
                }
            }
        }
        assert!(ends.len() > 100, "links {}", ends.len());
        // junctions: link ends that coincide (within 1e-9 m)
        let key = |p: V3| [(p[0] * 1e8).round() as i64, (p[1] * 1e8).round() as i64, (p[2] * 1e8).round() as i64];
        let mut id: std::collections::HashMap<[i64; 3], usize> = std::collections::HashMap::new();
        let mut edges = vec![];
        for (a, b) in &ends {
            let n = id.len();
            let ia = *id.entry(key(*a)).or_insert(n);
            let n = id.len();
            let ib = *id.entry(key(*b)).or_insert(n);
            edges.push((ia, ib));
        }
        // union-find: the biggest connected piece holds most junctions
        let mut par: Vec<usize> = (0..id.len()).collect();
        fn find(p: &mut Vec<usize>, x: usize) -> usize {
            let mut x = x;
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        }
        for (a, b) in edges {
            let (ra, rb) = (find(&mut par, a), find(&mut par, b));
            par[ra] = rb;
        }
        let mut size: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
        for x in 0..par.len() {
            let r0 = find(&mut par, x);
            *size.entry(r0).or_default() += 1;
        }
        let big = *size.values().max().unwrap();
        let frac = big as f64 / par.len() as f64;
        assert!(frac > 0.8, "largest connected piece {frac} of {} junctions", par.len());
    }

    #[test]
    fn villus_cover_matches_l3_villi() {
        let l3 = gen(3, 2e-3);
        let l4 = gen(4, 1.6e-4);
        let body = Ball(0.01);
        let pr = Probe { body: &body, h: 2.5e-4 };
        let vm = &l3.motifs[1];
        // villi whose centre is inside a 1 mm box at the +x side of the 2 mm iso-depth
        let lo = [0.0075, -0.0005, -0.0005];
        let hi = [0.0085, 0.0005, 0.0005];
        let v3s = l3.instances(vm, &pr, lo, hi);
        let v4s = l4.instances(&l4.motifs[1], &pr, lo, hi);
        assert!(!v3s.is_empty());
        assert_eq!(v3s.len(), v4s.len(), "both levels place the same villi");
        for (a, b) in v3s.iter().zip(v4s.iter()) {
            assert!(dot(sub(a.c, b.c), sub(a.c, b.c)) < 1e-18);
        }
        // villi protrude into the lumen: their centres lie deeper than 2 mm
        for v in &v3s {
            let d = 0.01 - dot(v.c, v.c).sqrt();
            assert!(d > 0.002, "villus centre depth {d}");
        }
        // L4 covers a villus with cells: pick the tile of the first villus centre
        let c = v3s[0].c;
        let t = [(c[0] / 1.6e-4).floor() as i64, (c[1] / 1.6e-4).floor() as i64, (c[2] / 1.6e-4).floor() as i64];
        let b = l4.region(&body, t);
        let cov: usize = b.iter().filter(|x| x.kind.as_deref().unwrap().ends_with("#villus_cells")).map(|x| x.count).sum();
        assert!(cov > 20, "cells on the villus in its tile: {cov}");
    }

    #[test]
    fn contracting_muscle_tiles_carry_their_axis_and_rhythm() {
        let body = Ball(0.01);
        let mk = |j: serde_json::Value, level: u32| Recipe { id: "tissue.test".into(), level, edge: 1.6e-4, sid: "x".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.test".into() };
        let z = (0.0098f64 / 1.6e-4).floor() as i64;
        // heart muscle bundles (L3) follow the heartbeat along the fibre axis (the ball's axis is z)
        let heart = mk(serde_json::json!({"motifs":[{"name":"fibre","kind":"fibre","levels":[3],"d_m":[0,0.0004],"pitch_m":5e-5,"radius_m":2e-5,
            "seg_m":1e-4,"cell_type":"myocardial_bundle","within":{"lattice":"fascicle","pitch_m":4e-4,"radius_m":1.5e-4}}]}), 3);
        let b: Vec<Batch> = (0..4).flat_map(|tx| heart.region(&body, [tx, 0, z])).collect();
        let ax = b.iter().find_map(|x| x.axis).unwrap_or_else(|| panic!("heart bundle tile has a contraction axis: {:?}", b.iter().map(|x| (x.kind.clone(), x.count)).collect::<Vec<_>>()));
        assert!(ax[2].abs() > 0.99, "along the fibres {ax:?}");
        assert!(b.iter().all(|x| x.rhythm_hz == 0.0), "heart muscle follows the heartbeat");
        // gut circular muscle: every tile of the wall (any motif) carries the rhythm, circumferential (normal x axis)
        let gut = mk(serde_json::json!({"motifs":[
            {"name":"lining","kind":"scatter","levels":[4],"d_m":[0.0,0.0004],"pitch_m":2e-5,"size_m":[1e-5,1e-5,1e-5],"template":"cell","cell_type":"enterocyte"},
            {"name":"circ","kind":"scatter","levels":[4],"d_m":[0.001,0.002],"pitch_m":2e-5,"orient":"circ","size_m":[1.8e-4,6.5e-6,6.5e-6],"template":"cell","cell_type":"smooth_muscle_cell","contract":{"hz":0.05,"peak":0.2}}]}), 4);
        let b = gut.region(&body, [0, 0, z]);
        assert!(!b.is_empty());
        let first = &b[0];
        let ax = first.axis.expect("lining tile carries the wall's contraction");
        assert!((first.rhythm_hz - 0.05).abs() < 1e-12 && (first.peak - 0.2).abs() < 1e-12);
        assert!(ax[2].abs() < 0.2, "circumferential, across the axis {ax:?}");
    }

    #[test]
    fn fibres_stay_in_bundles_and_continue_across_tiles() {
        let r = gen(4, 1.6e-4);
        let body = Ball(0.01);
        let mut total = 0;
        for tx in 0..4 {
            let t = [tx, 0, (0.0098f64 / 1.6e-4).floor() as i64];
            let b = r.region(&body, t);
            for x in b.iter().filter(|x| x.prim == Prim::Tube && x.kind.as_deref().unwrap().ends_with("#fibre")) {
                total += x.count;
                // every fibre runs along z (the axis)
                for s in 0..x.count {
                    let i0 = x.index[s] as usize;
                    let i1 = if s + 1 < x.count { x.index[s + 1] as usize } else { x.points.len() / 4 };
                    let p0 = &x.points[i0 * 4..i0 * 4 + 3];
                    let p1 = &x.points[(i1 - 1) * 4..(i1 - 1) * 4 + 3];
                    assert!((p0[0] - p1[0]).abs() < 1e-9 && (p0[1] - p1[1]).abs() < 1e-9);
                }
            }
        }
        assert!(total > 0, "fibres drawn near the surface");
    }

    #[test]
    fn fibre_pieces_round_only_where_they_leave_the_tissue() {
        // pieces laid end to end: their joints stay open (a rounded end there poked into the next piece and showed as a
        // disc wherever the view's cut plane passed near the joint); an end where the fibre leaves the depth range is rounded
        let body = Ball(0.01);
        let r = Recipe { id: "tissue.test".into(), level: 4, edge: 1.6e-4, sid: "x".into(), seed: 0, child: None, family: "tissue.test".into(),
            motifs: parse_motifs(&serde_json::json!({"motifs":[{"name":"fibre","kind":"fibre","levels":[4],"d_m":[0,0.0004],"pitch_m":5e-5,
                "radius_m":2e-5,"seg_m":1e-4,"cell_type":"skeletal_muscle_fibre"}]})).unwrap() };
        let z = (0.0098f64 / 1.6e-4).floor() as i64;
        let (mut joints, mut free) = (0, 0);
        for x in (0..4).flat_map(|tx| r.region(&body, [tx, 0, z])).filter(|x| x.prim == Prim::Tube) {
            assert_eq!(x.tube_caps.len(), x.count);
            for s in 0..x.count {
                let i0 = x.index[s] as usize;
                let i1 = if s + 1 < x.count { x.index[s + 1] as usize } else { x.points.len() / 4 };
                let len = (0..3).map(|k| (x.points[(i1 - 1) * 4 + k] - x.points[i0 * 4 + k]) as f64).map(|d| d * d).sum::<f64>().sqrt();
                let c = x.tube_caps[s];
                assert!(c <= 3);
                if c == 0 {
                    // both ends are joints: a whole piece
                    assert!((len - 0.985e-4).abs() < 1e-7, "whole piece {len}");
                    joints += 1;
                } else {
                    // cut by the depth range: shorter than a whole piece
                    assert!(len < 0.985e-4 + 1e-7, "{len}");
                    free += 1;
                }
            }
        }
        assert!(joints > 0 && free > 0, "{joints} whole pieces, {free} leaving the tissue");
    }

    #[test]
    fn striated_fibres_carry_their_sarcomere_position() {
        let body = Ball(0.01);
        let r = Recipe { id: "tissue.test".into(), level: 4, edge: 1.6e-4, sid: "x".into(), seed: 0, child: None, family: "tissue.test".into(),
            motifs: parse_motifs(&serde_json::json!({"motifs":[{"name":"fibre","kind":"fibre","levels":[4],"d_m":[0,0.0004],"pitch_m":5e-5,
                "radius_m":2e-5,"seg_m":1e-4,"sarcomere_m":2.4e-6,"cell_type":"skeletal_muscle_fibre"}]})).unwrap() };
        let z = (0.0098f64 / 1.6e-4).floor() as i64;
        let mut n = 0;
        for x in (0..4).flat_map(|tx| r.region(&body, [tx, 0, z])).filter(|x| x.prim == Prim::Tube) {
            // one value per fibre point, -(2 + t) with t the position along the fibre in sarcomeres (mod 1024)
            assert_eq!(x.drug_xi.len(), x.points.len() / 4);
            for (i, v) in x.drug_xi.iter().enumerate() {
                assert!(*v <= -2.0 && *v >= -1026.0, "{v}");
                // consecutive points of one fibre: their distance along z in sarcomeres (modulo the wrap)
                if i + 1 < x.drug_xi.len() && !x.index.contains(&((i + 1) as u32)) {
                    let dz = (x.points[(i + 1) * 4 + 2] - x.points[i * 4 + 2]) as f64 / 2.4e-6;
                    let dt = (x.drug_xi[i] - x.drug_xi[i + 1]) as f64;
                    // (the fibre axis may point either way along z)
                    let ok = |d: f64| d < 1e-2 || d > 1024.0 - 1e-2;
                    assert!(ok((dt - dz).rem_euclid(1024.0)) || ok((dt + dz).rem_euclid(1024.0)), "{dt} vs {dz}");
                }
                n += 1;
            }
        }
        assert!(n > 0);
        // not striated: no per-point values
        let plain = Recipe { id: "tissue.test".into(), level: 4, edge: 1.6e-4, sid: "x".into(), seed: 0, child: None, family: "tissue.test".into(),
            motifs: parse_motifs(&serde_json::json!({"motifs":[{"name":"fibre","kind":"fibre","levels":[4],"d_m":[0,0.0004],"pitch_m":5e-5,
                "radius_m":2e-5,"seg_m":1e-4,"cell_type":"collagen_fibre_bundle"}]})).unwrap() };
        assert!((0..4).flat_map(|tx| plain.region(&body, [tx, 0, z])).all(|x| x.drug_xi.is_empty()));
    }
}
