//! Optional anatomy in the WebGPU preview. Canonical tiles, transport and
//! cell inventories retain their calibrated generators. The field supplies a
//! regional frame, never histological boundaries. See tools/section_profiles.py.
use super::super::kidney_tissue::{mesh_batch, tube_batch};
use super::*;
use serde::Deserialize;
use std::{collections::BTreeMap, sync::OnceLock};
const U: f64 = 1e-6;
const NU: V3 = [0.21, 0.10, 0.34];
#[derive(Deserialize)]
struct Wall {
    depth: f64,
    layers: Vec<(String, f64, f64, f64, String)>,
}
#[derive(Deserialize)]
struct Valve {
    center: V3,
    axis: V3,
    view: V3,
    rim: Vec<V3>,
    #[serde(skip)]
    surface: OnceLock<Box<[[[V3; 7]; 25]; 2]>>,
}
#[derive(Deserialize)]
struct Eye {
    c: V3,
    disc: V3,
}
#[derive(Deserialize)]
struct Profiles {
    walls: BTreeMap<String, Wall>,
    sheets: BTreeMap<String, BTreeMap<String, [u32; 3]>>,
    valves: BTreeMap<String, Valve>,
    eyes: BTreeMap<String, Eye>,
}
fn profiles() -> &'static Profiles {
    static CONFIG: OnceLock<Profiles> = OnceLock::new();
    CONFIG.get_or_init(|| {
        serde_json::from_str(include_str!("sections.json")).expect("checked human section profiles")
    })
}

/// Registered section families share the same cutaway policy in the viewer.
pub fn is_section(family: &str) -> bool {
    matches!(
        family,
        "tissue.retina"
            | "tissue.bladder"
            | "tissue.esophagus"
            | "tissue.gallbladder"
            | "tissue.ureter"
            | "tissue.renal_pelvis"
            | "tissue.renal_calyx"
            | "tissue.biliary"
            | "tissue.ampullary_sphincter"
            | "tissue.prostatic_duct"
            | "tissue.prostate_acini"
            | "tissue.central_retina"
            | "tissue.trabecular_meshwork"
            | "tissue.optic_disc"
            | "tissue.ocular_artery"
            | "tissue.ocular_vein"
            | "tissue.schlemms_canal"
            | "tissue.lymph_vessel"
            | "tissue.afferent_lymphatic"
            | "tissue.efferent_lymphatic"
    )
}

pub fn prepare(spec: &mut crate::gen::spec::GenSpec) {
    let Some(root) = spec.recipe.as_mut() else {
        return;
    };
    let Some((family, _)) = spec.id.rsplit_once('.') else {
        return;
    };
    if family == "tissue.retina" {
        if let Some(rows) = root
            .pointer_mut("/retina/layers")
            .and_then(Value::as_array_mut)
        {
            for row in rows {
                if spec.level == 3 {
                    row["tag"] =
                        format!("retinal_lamina_{}", row["name"].as_str().unwrap_or("layer"))
                            .into();
                    continue;
                }
                let tag = match row["name"].as_str().unwrap_or_default() {
                    "pigment" => "retinal_pigment_epithelial_cell",
                    "inl1" => "bipolar_cell",
                    "bundle0" | "bundle1" | "bundle2" => "retinal_nerve_fibre_bundle",
                    _ => continue,
                };
                row["tag"] = tag.into();
            }
        }
        return;
    }
    if !is_section(family) {
        return;
    }
    let Some(ms) = root.get_mut("motifs").and_then(Value::as_array_mut) else {
        return;
    };
    if spec.level == 4 {
        if let Some(plan) = profiles().sheets.get(family) {
            // Anchor every tier in absolute tissue coordinates. A unique
            // lattice per tier prevents vertically cloned cell columns.
            let mut extra = Vec::new();
            for m in ms.iter_mut() {
                let key = m["name"].as_str().unwrap_or_default().to_string();
                let Some(&[top, height, count]) = plan.get(&key) else {
                    continue;
                };
                m["size_m"][2] = (height as f64 * U).into();
                m["at_m"] = (top as f64 * U).into();
                m["size_jitter"] = 0.0.into();
                for i in 1..count {
                    let mut tier = m.clone();
                    tier["lattice"] = format!("{key}_tier_{i}").into();
                    tier["at_m"] = ((top - i * height) as f64 * U).into();
                    extra.push(tier);
                }
            }
            ms.extend(extra);
        }
    }
    for m in ms {
        let name = m["name"].as_str().unwrap_or_default().to_string();
        // The surveyed lymphatic sheet must leave room for its valve
        // within the L3 tile budget. L4 remains at the original cell pitch.
        if family == "tissue.lymph_vessel" && name == "endothelium" {
            m["pitch_m"] = 0.000093.into();
            m["size_m"] = serde_json::json!([0.000098, 0.000098, 0.000003]);
        }
        if matches!(
            name.as_str(),
            "lymphatic_muscle_cell" | "lymphatic_muscle_nucleus"
        ) {
            // Sparse muscle, with cell and nucleus sharing the same
            // anchors. Avoid a full muscular artery coat on lymphatics.
            m["pitch_m"] = 0.000029.into();
            m["tilt"] = 0.10.into();
            m["d_m"] = serde_json::json!([0.000009, 0.000031]);
            if name.ends_with("_cell") {
                m["size_m"][0] = 0.000052.into();
            }
        }
        if matches!(
            name.as_str(),
            "arteriolar_muscle_cell" | "arteriolar_muscle_nucleus"
        ) {
            m["tilt"] = 0.08.into();
            m["d_m"] = serde_json::json!([0.000005, 0.000015]);
            if name.ends_with("_cell") {
                m["size_m"][0] = 0.000034.into();
            }
        }
        if spec.level == 3
            && m["kind"] == "sheet"
            && !matches!(
                family,
                "tissue.central_retina"
                    | "tissue.lymph_vessel"
                    | "tissue.prostatic_duct"
                    | "tissue.afferent_lymphatic"
                    | "tissue.efferent_lymphatic"
            )
        {
            m["pack"] = true.into();
            m["dome"] = 0.07.into();
        }
        if family == "tissue.prostatic_duct" && name == "mucosa" {
            m["pitch_m"] = 0.000082.into();
            m["size_m"] = serde_json::json!([0.000086, 0.000086, 0.000016]);
        }
        if family == "tissue.central_retina" && name == "outer_layer" {
            m["tilt"] = 0.0.into();
            m["rgb"] = serde_json::json!([0.83, 0.42, 0.13]);
        }
        match (family, name.as_str()) {
            ("tissue.trabecular_meshwork", _)
            | ("tissue.optic_disc", "bundle" | "axon" | "astrocyte")
            | (
                "tissue.central_retina",
                "outer_coat_fibroblast" | "outer_coat_fibroblast_nucleus",
            )
            | (
                "tissue.ureter" | "tissue.renal_pelvis" | "tissue.renal_calyx",
                "smooth_muscle_bundle" | "outer_coat_collagen",
            )
            | ("tissue.ampullary_sphincter", "circular_bundle")
            | ("tissue.prostate_acini", "fibromuscular_bundle") => {
                m["levels"] = serde_json::json!([])
            }
            ("tissue.prostate_acini", "capillary_120um") => {
                m["avoid"] = serde_json::json!({"motifs":["basal_surface"],"margin_m":0.000006})
            }
            ("tissue.bladder", "detrusor_bundle")
            | ("tissue.esophagus", "longitudinal_muscle_bundle" | "circular_muscle_bundle")
            | ("tissue.gallbladder", "smooth_muscle_bundle") => m["levels"] = serde_json::json!([]),
            ("tissue.esophagus", "superficial_squame") => {
                m["rgb"] = serde_json::json!([0.93, 0.63, 0.49]);
            }
            ("tissue.esophagus", "intermediate_cell") => {
                let f = ((m["at_m"].as_f64().unwrap_or(0.003) - 0.003) / 0.0005).clamp(0., 1.);
                m["rgb"] = serde_json::json!([0.59 + 0.29 * f, 0.28 + 0.23 * f, 0.43 + 0.04 * f]);
                m["pitch_m"] = ((17. + 8. * f) * U).into();
                m["dome"] = 0.02.into();
            }
            (_, "umbrella_cell") => {
                m["dome"] = 0.46.into();
                m["rgb"] = serde_json::json!([0.92, 0.49, 0.38]);
            }
            (_, "intermediate_cell") => m["rgb"] = serde_json::json!([0.74, 0.39, 0.38]),
            (_, "basal_cell") => m["rgb"] = serde_json::json!([0.48, 0.26, 0.37]),
            (_, "cholangiocyte" | "prostatic_secretory_cell") => {
                // Goblet cells inherited from the generic bowel sheet are not a normal duct population.
                m.as_object_mut().unwrap().remove("mix");
                m["nucleus"]["pos"] = 0.24.into();
                m["rgb"] = serde_json::json!([0.79, 0.45, 0.27]);
            }
            (_, "endothelial_cell" | "endothelium") => {
                let rgb = match family {
                    "tissue.ocular_artery" => [0.72, 0.24, 0.26],
                    "tissue.ocular_vein" => [0.41, 0.31, 0.62],
                    _ => [0.23, 0.59, 0.53],
                };
                m["rgb"] = serde_json::json!(rgb);
            }
            // Remove detached overview sticks. Keep the connected physiological network.
            (_, n) if n.starts_with("arteriole") || n.starts_with("venule") => {
                if m["kind"] == "scatter" {
                    m["levels"] = serde_json::json!([]);
                }
            }
            _ => (),
        }
    }
}
fn key(b: &Batch) -> &str {
    b.kind
        .as_deref()
        .unwrap_or("")
        .rsplit('#')
        .next()
        .unwrap_or("")
}
fn col(t: &[f32], i: usize) -> V3 {
    [t[i] as f64, t[i + 4] as f64, t[i + 8] as f64]
}
fn len(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn paint(rgb: V3, rank: f64) -> [f64; 4] {
    [class_of(rgb), rank, 0., 0.]
}
fn push(out: &mut Vec<Batch>, b: Batch) {
    if b.count > 0 {
        out.push(b);
    }
}
pub(super) fn prisms(kind: &str) -> Batch {
    let mut b = Batch::new(Prim::Sheet, None, Tier::Illustrative, "human", None);
    b.kind = Some(kind_of(kind));
    b.sheet_prisms = true;
    b
}
pub(super) fn prism(b: &mut Batch, a: &[V3], z: &[V3], lo: V3, rgb: V3, rank: f64) {
    let n = a.len() as u32;
    let base = (b.points.len() / 4) as u32;
    let mid = |q: &[V3]| mul(q.iter().copied().fold([0.; 3], add), 1. / n as f64);
    for p in a.iter().chain(z).copied().chain([mid(a), mid(z)]) {
        let p = sub(p, lo);
        b.points.extend([p[0] as f32, p[1] as f32, p[2] as f32, 0.]);
    }
    let ac = base + 2 * n;
    for i in 0..n {
        let (p, q) = (base + i, base + (i + 1) % n);
        b.index
            .extend([ac, p, q, ac + 1, q + n, p + n, p, p + n, q, q, p + n, q + n]);
    }
    b.params.extend([
        class_of(rgb) as f32,
        rank as f32,
        base as f32,
        (2 * n + 2) as f32,
    ]);
    b.rank.push(rank);
    b.count += 1;
}

// Contours on the actual fitted envelope. Neighbouring cubes share the
// same Freudenthal face diagonal and the same global phase at every vertex.
// Interlace stromal fascicles at fixed offsets from the registered lumen.
// These are display paths, never simulated vessels. Both levels sample the
// same wall coordinate. Coarse bundles stand in for groups of fine strands.
fn connective_layers(family: &str, coarse: bool) -> Vec<(String, f64, f64, f64, String)> {
    let mut rows = Vec::new();
    let mut weave = |name: &str, start: f64, end: f64, count: u32| {
        for i in 0..count {
            let u = i as f64 / (count - 1) as f64;
            let orientation = ["ring", "long", "bias"][(i % 3) as usize];
            let z = start + u * (end - start);
            let (radius, pitch) = if coarse {
                (
                    0.26 * ((end - start) / (count - 1) as f64).min(100.),
                    191. + 13. * (i % 3) as f64,
                )
            } else {
                (2.3 + 0.38 * (i % 4) as f64, 39. + 7. * (i % 4) as f64)
            };
            rows.push((name.into(), z, radius, pitch, orientation.into()));
        }
    };
    match family {
        "tissue.esophagus" => {
            weave("submucosa", 1750., 2650., if coarse { 10 } else { 26 });
            weave("lamina_propria", 2814., 2980., if coarse { 4 } else { 9 });
        }
        "tissue.bladder" => {
            weave("lamina_propria", 2070., 2820., if coarse { 9 } else { 20 });
            weave(
                "lamina_propria",
                2842.,
                if coarse { 2880. } else { 2933. },
                if coarse { 2 } else { 7 },
            );
        }
        "tissue.gallbladder" => {
            weave("lamina_propria", 875., 1300., if coarse { 6 } else { 15 });
            weave(
                "lamina_propria",
                1356.,
                if coarse { 1375. } else { 1460. },
                if coarse { 2 } else { 9 },
            );
        }
        _ => {}
    }
    rows
}

fn contours(w: &Wall, r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let coarse = r.level == 3;
    let corner = tile_box(tile, r.edge).0;
    let axis = pr.axis0();
    let x = perp(axis);
    let y = cross(axis, x);
    let n = if coarse { 20usize } else { 8 };
    let s = n + 1;
    let step = r.edge / n as f64;
    let max_depth = w.depth * U;
    let depth = pr.depth(add(corner, [r.edge * 0.5; 3]));
    if depth.is_finite() && (depth < -r.edge || depth > max_depth + r.edge) {
        return;
    }
    let mut grid = Vec::with_capacity(s * s * s);
    let (mut min_depth, mut max_sample) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..s {
        for j in 0..s {
            for k in 0..s {
                let p = std::array::from_fn(|a| {
                    (tile[a] * n as i64 + [i, j, k][a] as i64) as f64 * step
                });
                let d = pr.depth(p);
                min_depth = min_depth.min(d);
                max_sample = max_sample.max(d);
                grid.push((p, d));
            }
        }
    }
    let connective = connective_layers(&r.family, coarse);
    for (kind, z, rad, period, orient) in w.layers.iter().chain(&connective) {
        let cap = kind == "peribiliary_capillary";
        let muscle = matches!(
            kind.as_str(),
            "smooth_muscle_tissue" | "muscularis_externa" | "muscularis_mucosae"
        );
        if !coarse && !cap && r.family == "tissue.ampullary_sphincter" && muscle {
            continue;
        }
        let depth = z * U;
        // No simplex can cross a level outside the sampled depth interval.
        if depth < min_depth || depth > max_sample {
            continue;
        }
        let spacing = if coarse {
            (period * U).max(1.65 * step)
        } else {
            period * U
        };
        let mut links = neuro_vasc::Links::new();
        let samples: Vec<_> = grid
            .iter()
            .map(|&(p, d)| {
                let v = match orient.as_str() {
                    "long" => dot(p, x) + 0.41 * dot(p, y),
                    "bias" => dot(p, x) * 0.66 + 0.72 * dot(p, axis),
                    _ => dot(p, axis),
                };
                // Offset adjacent collagen layers and vary the crimp along
                // the wall. Global coordinates keep tile seams continuous.
                let twist = if !connective.is_empty() && !muscle {
                    z * 0.019 + 0.13 * (TAU * (dot(p, x) - dot(p, axis)) / (4.8 * spacing)).sin()
                } else {
                    0.
                };
                let phase = TAU
                    * (v / spacing * 0.5
                        + twist
                        + 0.049 * (TAU * dot(p, y) / (3.3 * spacing)).sin());
                // A contour exactly through a grid vertex can be classified
                // on opposite sides by adjacent tetrahedra. Break the tie
                // consistently before barycentric intersection, above the
                // 1 nm key precision and far below the finest fibre radius.
                let d = if !connective.is_empty() && (d - depth).abs() < 1e-12 {
                    depth + 1e-8
                } else {
                    d
                };
                (p, d, phase.sin())
            })
            .collect();
        let offsets = [s * s, s, 1];
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    let a = (i * s + j) * s + k;
                    let d = a + s * s + s + 1;
                    if (samples[a].1 - depth).abs() > 2. * step {
                        continue;
                    }
                    for first in offsets {
                        for last in offsets {
                            if first == last {
                                continue;
                            }
                            let q = [a, a + first, d - last, d].map(|id| samples[id]);
                            if q.iter().any(|v| !v.1.is_finite())
                                || q.iter().all(|v| v.1 < depth)
                                || q.iter().all(|v| v.1 > depth)
                                || q.iter()
                                    .all(|v| v.2.is_sign_positive() == q[0].2.is_sign_positive())
                            {
                                continue;
                            }
                            neuro_vasc::segment(&mut links, q, depth);
                        }
                    }
                }
            }
        }
        let mut b = tube_batch(kind, None);
        let colour = if cap {
            [0.62, 0.061, 0.08]
        } else if muscle {
            if orient == "ring" {
                [0.59, 0.18, 0.24]
            } else {
                [0.72, 0.31, 0.29]
            }
        } else {
            if !connective.is_empty() {
                if orient == "long" {
                    [0.83, 0.46, 0.49]
                } else if orient == "ring" {
                    [0.65, 0.31, 0.43]
                } else {
                    [0.87, 0.61, 0.52]
                }
            } else {
                [0.72, 0.52, 0.31]
            }
        };
        neuro_vasc::trace(&mut links, &mut b, corner, rad * U, colour);
        push(out, b)
    }
}

// Paired leaflets span a previously validated cross-section. Their free
// edges share only the two commissures. No inferred pressure or flow.
fn leaflet(v: &Valve, side: usize, j: usize, t: f64) -> V3 {
    let angle = (j as f64) * TAU / 48.;
    let (sn, cs) = angle.sin_cos();
    let rim = v.rim[if side == 0 { j } else { (48 - j) % 48 }];
    let chord = add(
        mul(v.rim[0], (1. + cs) * 0.5),
        mul(v.rim[24], (1. - cs) * 0.5),
    );
    let radius = v
        .rim
        .iter()
        .map(|&p| len(sub(p, v.center)))
        .fold(f64::INFINITY, f64::min);
    let a = if side == 0 { 1. } else { -1. };
    let free = add(
        chord,
        add(
            mul(cross(v.axis, v.view), a * sn * radius * 0.08),
            mul(v.axis, sn * sn * 0.68 * radius),
        ),
    );
    add(mul(rim, 1. - t), mul(free, t))
}
fn valve(v: &Valve, r: &Recipe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let lo = tile_box(tile, r.edge).0;
    let mid = add(lo, [0.5 * r.edge; 3]);
    if len(sub(mid, v.center)) > r.edge + 1.4e-3 {
        return;
    }
    // All tiles share the same fitted rim. Only the centroid ownership
    // test and local packing depend on the tile. Cache each vertex once.
    let surface = v.surface.get_or_init(|| {
        Box::new(std::array::from_fn(|side| {
            std::array::from_fn(|i| std::array::from_fn(|j| leaflet(v, side, i, j as f64 / 6.)))
        }))
    });
    let mut b = prisms("lymphatic_valve_leaflet");
    let mut nuclei = mesh_batch("ball", Some("lymphatic_endothelial_cell_nucleus"), None);
    for side in 0..2 {
        for i in 0..24 {
            for j in 0..6 {
                let pt = |x: usize, y: usize| surface[side][x][y];
                let face = [pt(i, j), pt(i + 1, j), pt(i + 1, j + 1), pt(i, j + 1)];
                let center = mul(face.iter().copied().fold([0.; 3], add), 0.25);
                if !owned(center, tile, r.edge) {
                    continue;
                }
                let n = mul(cross(v.axis, v.view), if side == 0 { 1. } else { -1. });
                let dz = mul(n, 1.2 * U);
                let front = face.map(|p| add(p, dz));
                let back = face.map(|p| sub(p, dz));
                prism(&mut b, &front, &back, lo, [0.68, 0.76, 0.51], 0.06);
                if r.level == 4 && i > 0 && i < 23 && (i + j) % 3 == 0 {
                    let t = norm(sub(face[1], face[0]));
                    let z = norm(cross(t, sub(face[3], face[0])));
                    push_mesh(
                        &mut nuclei,
                        mul(t, 6. * U),
                        mul(cross(z, t), 3. * U),
                        mul(z, 2.5 * U),
                        center,
                        lo,
                        paint(NU, 0.11),
                        0.11,
                    );
                }
            }
        }
    }
    push(out, b);
    push(out, nuclei);
}

fn atlas_eye<'a>(r: &Recipe, body: &dyn BodyQuery) -> Option<&'a Eye> {
    let sex = if body.male()? {
        "male_ref"
    } else {
        "female_ref"
    };
    let side = r.sid.chars().last()?;
    profiles().eyes.get(&format!("{sex}_{side}"))
}

// Interlocking trabecular beams or channels through the lamina cribrosa.
// Shared world knots, complete struts owned by midpoint and connecting
// pillars. Do not turn the optic disc into photoreceptor tissue.
fn beams(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let Some(eye) = atlas_eye(r, pr.body) else {
        return;
    };
    let disc = r.family == "tissue.optic_disc";
    let coarse = r.level == 3;
    let lo = tile_box(tile, r.edge).0;
    let (anchor, z) = if disc {
        (eye.disc, norm(sub(eye.disc, eye.c)))
    } else {
        (eye.c, [0., 0., 1.])
    };
    let x = perp(z);
    let y = cross(z, x);
    let pitch = if disc {
        if coarse {
            182. * U
        } else {
            91. * U
        }
    } else if coarse {
        86. * U
    } else {
        33. * U
    };
    let step = if disc {
        if coarse {
            154. * U
        } else {
            77. * U
        }
    } else {
        0.72 * pitch
    };
    let ctr = sub(add(lo, [0.5 * r.edge; 3]), anchor);
    let half = r.edge * 0.87;
    let span = |a: V3, h: f64| {
        (((dot(ctr, a) - half) / h).floor() as i64 - 1)..=((dot(ctr, a) + half) / h).ceil() as i64
    };
    let pos = |i: i64, j: i64, k: i64| {
        let sd = mix(mix(i as u64, j), k);
        let jitter = |a| (if disc { 0.27 } else { 0.66 }) * (u(sd, a) - 0.5);
        add(
            anchor,
            add(
                mul(z, step * (k as f64 + jitter(3))),
                add(
                    mul(x, pitch * (i as f64 + jitter(1))),
                    mul(y, pitch * (j as f64 + jitter(2))),
                ),
            ),
        )
    };
    let mut struts = tube_batch(
        if disc {
            "lamina_cribrosa"
        } else {
            "trabecular_beam"
        },
        None,
    );
    let mut nerves = tube_batch(if coarse { "axon_bundle" } else { "axon" }, None);
    let mut lining = mesh_batch("fibro", Some("trabecular_meshwork_cell"), None);
    let mut glia = mesh_batch("ball", Some("astrocyte"), None);
    let mut nuclei = mesh_batch("ball", Some("nucleus"), None);
    let mut processes = tube_batch("astrocyte_process", None);
    let radius = if disc {
        if coarse {
            12. * U
        } else {
            6.5 * U
        }
    } else {
        0.085 * pitch
    };
    for i in span(x, pitch) {
        for j in span(y, pitch) {
            for k in span(z, step) {
                let a = pos(i, j, k);
                if !(pr.depth(a) > radius) {
                    continue;
                }
                for (dir, b) in [pos(i + 1, j, k), pos(i, j + 1, k), pos(i, j, k + 1)]
                    .into_iter()
                    .enumerate()
                {
                    if dir == 2 && (i + j) % 3 != 0 {
                        continue;
                    }
                    let m = mul(add(a, b), 0.5);
                    if !owned(m, tile, r.edge) || !(pr.depth(b) > radius && pr.depth(m) > radius) {
                        continue;
                    }
                    let q = norm(sub(b, a));
                    let n = perp(q);
                    let rgb = if disc {
                        [0.52, 0.28, 0.21]
                    } else {
                        [0.58, 0.35, 0.20]
                    };
                    push_tube(&mut struts, &[a, b], radius, lo, paint(rgb, 0.3), 0.3);
                    struts.mark_tube_ends(3);
                    // Astrocyte cell bodies sit on the laminar support.
                    // Each visible process terminates on the same beam.
                    if disc && !coarse && dir != 2 {
                        for offset in [-0.24, 0.10, 0.34] {
                            let base = add(m, mul(sub(b, a), offset));
                            let normal = if offset < 0. { n } else { mul(n, -1.) };
                            let c = add(base, mul(normal, radius + 3. * U));
                            let axes = [q, cross(normal, q), normal];
                            if pr.depth(c) < 6. * U {
                                continue;
                            }
                            for (batch, size, rgb) in [
                                (&mut glia, [16., 10., 9.], [0.37, 0.34, 0.63]),
                                (&mut nuclei, [7., 6., 6.], NU),
                            ] {
                                push_mesh(
                                    batch,
                                    mul(axes[0], size[0] * U),
                                    mul(axes[1], size[1] * U),
                                    mul(axes[2], size[2] * U),
                                    c,
                                    lo,
                                    paint(rgb, 0.25),
                                    0.25,
                                );
                            }
                            for sign in [-1., 1.] {
                                let path = [
                                    c,
                                    add(add(base, mul(q, sign * 10. * U)), mul(normal, radius + U)),
                                    add(
                                        add(base, mul(q, sign * 14. * U)),
                                        mul(normal, radius * 0.94),
                                    ),
                                ];
                                push_tube(
                                    &mut processes,
                                    &path,
                                    1.05 * U,
                                    lo,
                                    paint([0.37, 0.34, 0.63], 0.28),
                                    0.28,
                                );
                            }
                        }
                    }
                    if !disc && !coarse {
                        push_mesh(
                            &mut lining,
                            mul(q, 17. * U),
                            mul(cross(n, q), 6. * U),
                            mul(n, 3. * U),
                            add(m, mul(n, radius)),
                            lo,
                            paint([0.23, 0.39, 0.42], 0.4),
                            0.4,
                        );
                    }
                }
                if disc {
                    let center = |l| {
                        mul(
                            add(
                                add(pos(i, j, l), pos(i + 1, j + 1, l)),
                                add(pos(i + 1, j, l), pos(i, j + 1, l)),
                            ),
                            0.25,
                        )
                    };
                    let count = if coarse { 1 } else { 25 };
                    for h in 0..count {
                        let rad = if coarse {
                            0.
                        } else {
                            20. * U * ((h as f64 + 0.5) / count as f64).sqrt()
                        };
                        let phase = h as f64 * 2.399963;
                        let off = add(mul(x, rad * phase.cos()), mul(y, rad * phase.sin()));
                        let (p, q) = (add(center(k), off), add(center(k + 1), off));
                        if owned(mul(add(p, q), 0.5), tile, r.edge)
                            && pr.depth(p) > 0.
                            && pr.depth(q) > 0.
                        {
                            push_tube(
                                &mut nerves,
                                &[p, q],
                                if coarse { 38. * U } else { 0.65 * U },
                                lo,
                                paint([0.86, 0.60, 0.28], 0.45),
                                0.45,
                            );
                            nerves.mark_tube_ends(0);
                        }
                    }
                }
            }
        }
    }
    push(out, struts);
    push(out, nerves);
    push(out, glia);
    push(out, nuclei);
    push(out, processes);
    push(out, lining)
}

fn central(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let Some(eye) = atlas_eye(r, pr.body) else {
        return;
    };
    let lo = tile_box(tile, r.edge).0;
    let mut soma = mesh_batch("ball", Some("cone_photoreceptor"), None);
    let mut os = mesh_batch("spindle", Some("cone_photoreceptor"), None);
    for b in out.iter_mut().filter(|b| key(b) == "cone_photoreceptor") {
        for (t, p) in b
            .transforms
            .chunks_exact_mut(12)
            .zip(b.params.chunks_exact_mut(4))
        {
            let c = add(lo, col(t, 3));
            let d = norm(sub(c, eye.c));
            let x = perp(d);
            let y = cross(d, x);
            for i in 0..3 {
                t[4 * i] = (x[i] * 4.6 * U) as f32;
                t[4 * i + 1] = (y[i] * 4.6 * U) as f32;
                t[4 * i + 2] = (d[i] * 24. * U) as f32;
            }
            p[0] = class_of([0.86, 0.44, 0.17]) as f32;
            let n = add(c, mul(d, -15. * U));
            if pr.depth(n) > 3.5 * U {
                push_mesh(
                    &mut soma,
                    mul(x, 5. * U),
                    mul(y, 5. * U),
                    mul(d, 7. * U),
                    n,
                    lo,
                    paint([0.5, 0.24, 0.44], 0.4),
                    0.4,
                );
            }
            let tip = add(c, mul(d, 18. * U));
            if pr.depth(tip) > 7. * U {
                push_mesh(
                    &mut os,
                    mul(x, 2.8 * U),
                    mul(y, 2.8 * U),
                    mul(d, 14. * U),
                    tip,
                    lo,
                    paint([0.66, 0.28, 0.11], 0.36),
                    0.36,
                );
            }
        }
    }
    push(out, soma);
    push(out, os);
}

// Transmit low-amplitude mucosal relief across every packed tier and its
// nucleus. Displace towards the supporting wall, not into the clear lumen.
fn relief(pr: &Probe, lo: V3, depth: f64, gall: bool, out: &mut [Batch]) {
    let axis = pr.axis0();
    let x = perp(axis);
    let y = cross(axis, x);
    let shift = |p: V3, collagen: bool| {
        let q = add(p, lo);
        let phase = if gall {
            // Tall branching-looking ridges with a second, oblique modulation.
            // Both overview and cellular views use the same world-space phase.
            TAU * (dot(q, x) + 0.48 * dot(q, y) + 0.25 * dot(q, axis)) / (300. * U)
                + 0.8 * (dot(q, y) / (91. * U)).sin()
        } else {
            TAU * (dot(q, x) + 0.63 * dot(q, y) + 0.08 * dot(q, axis)) / (324. * U)
        };
        let t = (0.5 + 0.5 * phase.sin()).powi(2);
        let d = pr.depth(q);
        if !d.is_finite() {
            return p;
        }
        // A shallow graded warp carries the supporting matrix with each
        // fold. The larger falloff distance than amplitude preserves order.
        let scale = if collagen {
            ((d - depth + 216. * U) / (128. * U)).clamp(0., 1.)
        } else if d < depth - 106. * U {
            0.
        } else {
            1.
        };
        if scale == 0. {
            return p;
        }
        let amp = if gall {
            63. * U * t
        } else {
            (0.07 * depth).min(21. * U) * t
        };
        add(p, mul(pr.normal(q).unwrap_or([0.; 3]), amp * scale))
    };
    for b in out {
        let collagen = key(b) == "lamina_propria";
        if b.sheet_prisms || collagen {
            for t in b.points.chunks_exact_mut(4) {
                let v = shift([t[0] as f64, t[1] as f64, t[2] as f64], collagen);
                for k in 0..3 {
                    t[k] = v[k] as f32;
                }
            }
        } else if matches!(key(b), "nucleus" | "urothelium") {
            for t in b.transforms.chunks_exact_mut(12) {
                let v = shift(col(t, 3), false);
                for k in 0..3 {
                    t[4 * k + 3] = v[k] as f32;
                }
            }
        }
    }
}

fn sheet_detail(family: &str, out: &mut Vec<Batch>) {
    let mut basal = mesh_batch("ball", Some("prostatic_basal_cell"), None);
    let mut bubbles = mesh_batch("ball", Some("endothelial_vacuole"), None);
    for b in out.iter().filter(|b| b.sheet_prisms) {
        for p in b.params.chunks_exact(4) {
            let rank = p[1] as f64;
            let end = (p[2] + p[3]) as usize;
            let pt = |i: usize| std::array::from_fn(|j| b.points[4 * i + j] as f64);
            let base = pt(end - 1);
            let top = pt(end - 2);
            if len(sub(top, base)) < U {
                continue;
            }
            let z = norm(sub(top, base));
            let x = perp(z);
            let y = cross(z, x);
            if family == "tissue.prostatic_duct" && rank < 0.62 {
                push_mesh(
                    &mut basal,
                    mul(x, 6. * U),
                    mul(y, 5.5 * U),
                    mul(z, 4. * U),
                    sub(base, mul(z, 1.8 * U)),
                    [0.; 3],
                    paint([0.37, 0.19, 0.44], rank),
                    rank,
                );
            }
            if family == "tissue.schlemms_canal" && rank < 0.31 {
                push_mesh(
                    &mut bubbles,
                    mul(x, 5. * U),
                    mul(y, 4. * U),
                    mul(z, 3.5 * U),
                    top,
                    [0.; 3],
                    paint([0.55, 0.86, 0.83], rank),
                    rank,
                );
            }
        }
    }
    push(out, basal);
    push(out, bubbles);
}

// Only the actual acinar zones receive intraluminal concretions. Central
// and peripheral duct labels retain an epithelial wall, never a ball of glands.
// Keep each spindle tangent to the nearest basal surface, including
// glands owned by neighbouring tiles. A centre-only exclusion can leave
// both ends of a 150 µm smooth muscle fibre crossing a secretory lumen.
fn turn_stroma(t: &mut [f32], lo: V3, sites: &[Inst]) {
    let c = add(lo, col(t, 3));
    let nearest = sites
        .iter()
        .map(|g| (sub(c, g.c), g.s[0] * 0.5))
        .filter(|&(d, r)| len(d) < r + 90. * U)
        .min_by(|(d, r), (e, s)| (len(*d) - r).total_cmp(&(len(*e) - s)));
    let Some((d, _)) = nearest else { return };
    if len(d) < U {
        return;
    }
    let n = norm(d);
    let axis = col(t, 0);
    let tangent = sub(axis, mul(n, dot(axis, n)));
    let x = if len(tangent) > 1e-10 {
        norm(tangent)
    } else {
        perp(n)
    };
    let y = cross(n, x);
    for (j, dir) in [x, y, n].iter().enumerate() {
        let scale = len(col(t, j));
        for k in 0..3 {
            t[4 * k + j] = (dir[k] * scale) as f32;
        }
    }
}
fn prostate(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    if pr.body.male() != Some(true) {
        return;
    }
    let (lo, hi) = tile_box(tile, r.edge);
    if let Some(m) = r.motifs.iter().find(|m| m.name == "basal_surface") {
        if r.level == 3 {
            // A sparse survey of bundles hugging the outside of each gland.
            let mut coat = mesh_batch("spindle", Some("smooth_muscle_tissue"), None);
            for g in r.instances(m, pr, lo, hi) {
                if !owned(g.c, tile, r.edge) {
                    continue;
                }
                for i in 0..7 {
                    let phi = TAU * (i as f64 + u(g.seed, 63)) / 7.;
                    let q = rot_about(g.x, g.z, phi);
                    let c = add(g.c, mul(q, g.s[0] * 0.57));
                    if pr.depth(c) < 14. * U {
                        continue;
                    }
                    let dir = norm(add(cross(g.z, q), mul(g.z, 0.36)));
                    push_mesh(
                        &mut coat,
                        mul(dir, g.s[0] * 0.65),
                        mul(cross(q, dir), 34. * U),
                        mul(q, 24. * U),
                        c,
                        lo,
                        paint([0.63, 0.21, 0.22], 0.65),
                        0.65,
                    );
                }
            }
            push(out, coat);
            return;
        }
        let pad = [250. * U; 3];
        let sites = r.instances(m, pr, sub(lo, pad), add(hi, pad));
        for b in out.iter_mut().filter(|b| {
            matches!(
                key(b),
                "smooth_muscle_cell"
                    | "smooth_muscle_cell_nucleus"
                    | "fibroblast"
                    | "fibroblast_nucleus"
            )
        }) {
            for t in b.transforms.chunks_exact_mut(12) {
                turn_stroma(t, lo, &sites)
            }
        }
    }
    let mut cores = mesh_batch("ball", Some("corpus_amylaceum"), None);
    let mut nuclei = mesh_batch("ball", Some("nucleus"), None);
    let mut rings = tube_batch("corpus_amylaceum_lamella", None);
    if let Some(m) = r.motifs.iter().find(|m| m.name == "acinus") {
        for s in r.instances(m, pr, lo, hi) {
            if !owned(s.c, tile, r.edge) || u(s.seed, 411) > 0.18 {
                continue;
            }
            let rad = s.s[0] * (0.068 + 0.062 * u(s.seed, 412));
            let c = add(s.c, mul(s.z, s.s[0] * 0.13));
            push_mesh(
                &mut cores,
                mul(s.x, rad * 2.),
                mul(s.y, rad * 2.),
                mul(s.z, rad * 2.),
                c,
                lo,
                paint([0.82, 0.51, 0.23], 0.03),
                0.03,
            );
            for i in -3..=3 {
                let h = i as f64 * 0.255;
                let path: Vec<_> = (0..=24)
                    .map(|j| {
                        let a = j as f64 * TAU / 24.;
                        add(
                            c,
                            add(
                                mul(s.z, h * rad),
                                mul(
                                    add(mul(s.x, a.sin()), mul(s.y, a.cos())),
                                    rad * (1. - h * h).sqrt(),
                                ),
                            ),
                        )
                    })
                    .collect();
                push_tube(
                    &mut rings,
                    &path,
                    0.043 * rad,
                    lo,
                    paint([0.5, 0.26, 0.12], 0.03),
                    0.03,
                );
            }
        }
    }
    for b in out.iter().filter(|b| key(b) == "prostatic_basal_cell") {
        for t in b.transforms.chunks_exact(12) {
            push_mesh(
                &mut nuclei,
                mul(col(t, 0), 0.38),
                mul(col(t, 1), 0.3),
                mul(col(t, 2), 0.68),
                col(t, 3),
                [0.; 3],
                paint(NU, 0.2),
                0.2,
            );
        }
    }
    push(out, cores);
    push(out, rings);
    push(out, nuclei)
}

pub(super) fn draw(r: &Recipe, body: &dyn BodyQuery, tile: [i64; 3], out: &mut Vec<Batch>) {
    let pr = Probe { body, h: 15. * U };
    match r.family.as_str() {
        "tissue.optic_disc" | "tissue.trabecular_meshwork" => beams(r, &pr, tile, out),
        "tissue.central_retina" if r.level == 4 => central(r, &pr, tile, out),
        "tissue.prostate_acini" => prostate(r, &pr, tile, out),
        family => {
            let Some(w) = profiles().walls.get(family) else {
                return;
            };
            let corner = tile_box(tile, r.edge).0;
            if matches!(
                family,
                "tissue.renal_pelvis"
                    | "tissue.renal_calyx"
                    | "tissue.ureter"
                    | "tissue.bladder"
                    | "tissue.gallbladder"
            ) {
                relief(
                    &pr,
                    corner,
                    w.depth * U,
                    family == "tissue.gallbladder",
                    out,
                );
            }
            if r.level == 4 && matches!(family, "tissue.prostatic_duct" | "tissue.schlemms_canal") {
                sheet_detail(family, out);
            }
            let start = out.len();
            contours(w, r, &pr, tile, out);
            if r.level == 4 && matches!(family, "tissue.bladder" | "tissue.gallbladder") {
                relief(
                    &pr,
                    corner,
                    w.depth * U,
                    family == "tissue.gallbladder",
                    &mut out[start..],
                );
            }
            if let Some(v) = profiles().valves.get(&r.sid) {
                if pr.depth(v.center) > w.depth * U {
                    valve(v, r, tile, out)
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn blank(family: &str, level: u32) -> Recipe {
        Recipe {
            family: format!("tissue.{family}"),
            id: format!("tissue.{family}.l{level}"),
            sid: "test".into(),
            level,
            seed: 0,
            edge: if level == 3 { 2e-3 } else { 160. * U },
            motifs: vec![],
            child: None,
        }
    }
    struct Tube;
    impl BodyQuery for Tube {
        fn inside(&self, p: V3) -> bool {
            p[0].hypot(p[1]) < 1.63e-3
        }
        fn field(&self, name: &str, p: V3) -> Option<V3> {
            if name == "signed_distance" {
                Some([p[0].hypot(p[1]) - 1.63e-3, 0., 0.])
            } else {
                Some([0., 0., 1.])
            }
        }
    }
    #[test]
    fn stromal_layers_remain_below_the_relief() {
        for (f, limit) in [
            ("esophagus", 3000.),
            ("bladder", 2945.),
            ("gallbladder", 1474.),
        ] {
            for coarse in [false, true] {
                let q = connective_layers(&format!("tissue.{f}"), coarse);
                assert!(q.len() >= 8);
                for (_, z, r, p, _) in q {
                    assert!(z + r < limit && r > 0. && r * 2. < p);
                }
            }
        }
        assert!(connective_layers("tissue.ureter", false).is_empty());
    }

    #[test]
    fn envelope_coats_have_no_free_interior_ends() {
        for family in [
            "bladder",
            "esophagus",
            "gallbladder",
            "renal_calyx",
            "renal_pelvis",
            "ureter",
            "biliary",
            "ampullary_sphincter",
            "ocular_vein",
            "ocular_artery",
            "lymph_vessel",
        ] {
            let r = blank(family, 3);
            let w = &profiles().walls[&r.family];
            let mut ends = BTreeMap::<[i64; 3], usize>::new();
            for i in -1..=0 {
                for j in -1..=0 {
                    let t = [i, j, 0];
                    let lo = tile_box(t, r.edge).0;
                    let mut batches = vec![];
                    draw(&r, &Tube, t, &mut batches);
                    for b in batches {
                        for (ix, &start) in b.index.iter().enumerate() {
                            let end = b
                                .index
                                .get(ix + 1)
                                .map_or(b.points.len() / 4, |v| *v as usize);
                            for i in [start as usize, end - 1] {
                                let p: V3 =
                                    std::array::from_fn(|k| lo[k] + b.points[4 * i + k] as f64);
                                let depth = 1.63e-3 - p[0].hypot(p[1]);
                                assert!(
                                    depth > 0. && depth < w.depth * U,
                                    "{family} depth {depth}"
                                );
                                if p[2] > 1e-8 && p[2] < r.edge - 1e-8 {
                                    *ends
                                        .entry(p.map(|v| (v * 1e8).round() as i64))
                                        .or_default() += 1;
                                }
                            }
                        }
                    }
                }
            }
            assert!(
                ends.len() > 8 && ends.values().all(|x| x % 2 == 0),
                "{family}: {ends:?}"
            );
        }
    }
    #[test]
    fn leaflet_pair_has_shared_commissures_an_open_gap_and_unique_tile_ownership() {
        assert_eq!(profiles().valves.len(), 6);
        for v in profiles().valves.values() {
            for i in 0..=24 {
                let gap = len(sub(leaflet(v, 0, i, 1.), leaflet(v, 1, i, 1.)));
                if i == 0 || i == 24 {
                    assert!(gap < 1e-10)
                } else {
                    assert!(gap > 0.)
                }
                assert!(len(sub(leaflet(v, 0, i, 0.), v.rim[i])) < 1e-12);
            }
            let r = blank("lymph_vessel", 4);
            let mut tiles = std::collections::BTreeSet::new();
            for side in 0..2 {
                for i in 0..24 {
                    for j in 0..6 {
                        let mut mid = [0.; 3];
                        for (p, q) in [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)] {
                            mid = add(mid, mul(leaflet(v, side, p, q as f64 / 6.), 0.25));
                        }
                        tiles.insert(mid.map(|v| (v / r.edge).floor() as i64));
                    }
                }
            }
            let mut sum = 0;
            for tile in tiles {
                let mut b = vec![];
                valve(v, &r, tile, &mut b);
                for q in b.iter().filter(|q| q.sheet_prisms) {
                    assert!(q.points.iter().all(|n| n.is_finite()));
                    assert!(q.index.iter().all(|j| (*j as usize) < q.points.len() / 4));
                    sum += q.count;
                }
            }
            assert_eq!(sum, 2 * 24 * 6)
        }
    }
    #[test]
    fn stromal_spindle_misses_the_acinar_lumen() {
        let g = Inst {
            c: [0.; 3],
            s: [240. * U; 3],
            x: [1., 0., 0.],
            y: [0., 1., 0.],
            z: [0., 0., 1.],
            var: 0,
            seed: 0,
        };
        let mut t = [150e-6, 0., 0., 140e-6, 0., 6e-6, 0., 0., 0., 0., 6e-6, 0.];
        assert!(len(sub(col(&t, 3), mul(col(&t, 0), 0.5))) < 100. * U);
        turn_stroma(&mut t, [0.; 3], &[g]);
        assert!(dot(col(&t, 0), col(&t, 3)).abs() < 1e-14);
        assert!(dot(cross(col(&t, 0), col(&t, 1)), col(&t, 2)) > 0.);
    }
    #[test]
    fn acinar_capillary_clearance_includes_whole_chords() {
        let mut p = vec![
            [-200. * U, 0., 0.],
            [-25. * U, 0., 0.],
            [32. * U, 0., 0.],
            [165. * U, 0., 0.],
        ];
        let center = [0.; 3];
        endocrine::bypass(&mut p, &[(center, 125. * U)], 4. * U);
        for pair in p.windows(2) {
            let a = pair[0];
            let d = sub(pair[1], a);
            let closest = add(a, mul(d, (-dot(a, d) / dot(d, d)).clamp(0., 1.)));
            assert!(len(closest) > 129. * U);
        }
    }
}
