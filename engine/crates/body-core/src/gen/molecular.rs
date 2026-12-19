//! Authenticated KCMA0001 reader and parent-local, ordered molecular cutaways.
//! No GPU, I/O, or viewer callbacks. The WASM probes use the same instance builder as Detail.
use super::{
    cell_l5_organelles::{Parent, X, Y, Z},
    cell_l6_molecular::sheet,
    skeletal_l5_sarcomere::Motion,
    spatial,
};
use crate::{
    genseed::uniform,
    math::{v3, V3},
    sha256::sha256_hex,
};
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::BTreeMap;

pub const MAX: usize = 24_000;
const DIGEST: &str = "afcc45edc5e6cb1e75609836155cdc2ee7e3bff027a4a504e02cef4a85b1f9d5";
const COLOURS: [[f32; 3]; 17] = [
    [0.40, 0.71, 0.94],
    [0.08, 0.72, 0.72],
    [1., 0.32, 0.10],
    [1., 0.61, 0.14],
    [0.90, 0.21, 0.48],
    [0.58, 0.30, 0.96],
    [0.90, 0.75, 0.32],
    [0.42, 0.87, 0.33],
    [1., 0.44, 0.60],
    [0.22, 0.52, 0.72],
    [0.42, 0.80, 0.81],
    [0.08, 0.18, 0.33],
    [0.97, 0.52, 0.16],
    [0.08, 0.75, 0.66],
    [0.39, 0.38, 0.92],
    [0.96, 0.44, 0.16],
    [1., 0.78, 0.30],
];

#[derive(Deserialize)]
struct Lod {
    offset: usize,
    count: usize,
    sha256: String,
}
#[derive(Deserialize)]
struct Spec {
    id: String,
    pdb_id: Option<String>,
    assembly_id: Option<String>,
    source_kind: String,
    species: Vec<String>,
    chains_kept: Vec<String>,
    tier: String,
    motion_basis: String,
    bytes: usize,
    sha256: String,
    lods: [Lod; 3],
    bounds_nm: [[f64; 3]; 2],
    min_whole_view_nm: f64,
}
struct Bead {
    at: V3,
    r: f64,
    class: usize,
}
struct Cloud([Vec<Bead>; 3]);
impl Spec {
    fn parse(&self, raw: &[u8]) -> Result<Cloud, String> {
        if raw.len() != self.bytes || !(32..100000).contains(&raw.len()) || &raw[..8] != b"KCMA0001"
        {
            return Err("KCMA header or length".into());
        }
        let mut cursor = 32;
        let mut parts: [Vec<Bead>; 3] = Default::default();
        for (i, lod) in self.lods.iter().enumerate() {
            let u = |k| u32::from_le_bytes(raw[k..k + 4].try_into().unwrap()) as usize;
            if u(8 + i * 8) != cursor
                || lod.offset != cursor
                || u(12 + i * 8) != lod.count
                || lod.count == 0
                || lod.count > [256, 1030, 3590][i]
            {
                return Err("KCMA LOD index".into());
            }
            let end = cursor + 20 * lod.count;
            let bytes = raw.get(cursor..end).ok_or("truncated KCMA LOD")?;
            for chunk in bytes.chunks_exact(20) {
                let [x, y, z, r, c] = std::array::from_fn(|k| {
                    f32::from_le_bytes(chunk[k * 4..k * 4 + 4].try_into().unwrap()) as f64
                });
                if ![x, y, z, r, c].iter().all(|a| a.is_finite())
                    || r <= 0.
                    || c.fract() != 0.
                    || !(0.0..=16.).contains(&c)
                    || [x, y, z].iter().enumerate().any(|(i, a)| {
                        a - r < self.bounds_nm[0][i] - 1e-5 || a + r > self.bounds_nm[1][i] + 1e-5
                    })
                {
                    return Err("invalid KCMA bead".into());
                }
                // Keep nm throughout the parent-local calculation. Parent::world alone converts to m.
                parts[i].push(Bead {
                    at: v3(x, y, z),
                    r,
                    class: c as usize,
                });
            }
            if sha256_hex(bytes) != lod.sha256 {
                return Err("KCMA LOD SHA-256".into());
            }
            cursor = end;
        }
        if cursor != raw.len() || sha256_hex(raw) != self.sha256 {
            return Err("KCMA SHA-256".into());
        }
        Ok(Cloud(parts))
    }
}

#[derive(Deserialize)]
struct Manifest {
    profiles_sha256: String,
    templates: Vec<Spec>,
}
#[derive(Deserialize)]
struct Profiles {
    routes: Vec<Route>,
    forbidden_compartments: Vec<String>,
}
#[derive(Deserialize)]
struct Route {
    progress_id: String,
    exclude: Vec<String>,
    cells: Vec<Cell>,
    view_budget: Budget,
}
#[derive(Deserialize)]
struct Cell {
    id: String,
    parent: String,
    subjects: Vec<String>,
    exclude: Vec<String>,
    rules: Vec<Rule>,
}
#[derive(Deserialize)]
struct Rule {
    templates: Vec<String>,
    compartment: String,
    orientation: String,
    retain_fraction: f64,
}
#[derive(Clone, Copy, Deserialize)]
struct Budget {
    max_projected_fraction: f64,
    max_spheres: usize,
    l6: Clip,
}
#[derive(Clone, Copy, Deserialize)]
struct Clip {
    slab_nm: f64,
    max_instances: usize,
}
pub struct Library {
    specs: BTreeMap<String, Spec>,
    profiles: Profiles,
    loaded: BTreeMap<String, Cloud>,
}
pub struct Plan {
    bindings: Vec<Binding>,
    budget: Budget,
    cell: String,
}
struct Binding {
    id: String,
    compartment: String,
    kind: String,
    keep: f64,
}
impl Plan {
    pub fn ids(&self) -> Vec<&str> {
        self.bindings.iter().map(|b| b.id.as_str()).collect()
    }
}
impl Library {
    pub fn open(manifest: &[u8], profiles: &[u8]) -> Result<Self, String> {
        if manifest.len() > 500000 || sha256_hex(manifest) != DIGEST {
            return Err("unknown KCMA manifest".into());
        }
        let m: Manifest = serde_json::from_slice(manifest).map_err(|e| e.to_string())?;
        if profiles.len() > 500000 || sha256_hex(profiles) != m.profiles_sha256 {
            return Err("KCMA profile SHA-256".into());
        }
        let profiles: Profiles = serde_json::from_slice(profiles).map_err(|e| e.to_string())?;
        Ok(Self {
            specs: m.templates.into_iter().map(|s| (s.id.clone(), s)).collect(),
            profiles,
            loaded: BTreeMap::new(),
        })
    }
    pub fn install(&mut self, id: &str, bytes: &[u8]) -> Result<[usize; 3], String> {
        let cloud = self.specs.get(id).ok_or("unknown template")?.parse(bytes)?;
        let sizes = std::array::from_fn(|i| cloud.0[i].len());
        self.loaded.insert(id.into(), cloud);
        Ok(sizes)
    }
    pub fn missing(&self, plan: &Plan) -> Vec<String> {
        plan.ids()
            .into_iter()
            .filter(|id| !self.loaded.contains_key(*id))
            .map(str::to_owned)
            .collect()
    }
    pub fn plan(&self, p: &Parent, crista: bool, requested: &str) -> Result<Plan, String> {
        let profile = p.profile;
        let route = self
            .profiles
            .routes
            .iter()
            .find(|x| x.progress_id == profile.row)
            .ok_or("no such group")?;
        // Aliases reconcile the generator's batch vocabulary with the typed atlas.
        // A named islet example is illustrative. A bulk acinus never acquires insulin.
        let kind = match profile.kind {
            "keratinocyte_basal" => "basal_keratinocyte",
            "sarcomere_prism" => "ventricular_cardiomyocyte",
            "ciliated_cell" => "respiratory_ciliated_cell",
            "enterocyte" => "small_intestinal_enterocyte",
            "goblet_cell" => "intestinal_goblet_cell",
            "smooth_muscle_cell" => "uterine_smooth_muscle_cell",
            "endothelial_cell" => "vascular_endothelial_cell",
            "type_ii_pneumocyte" => "alveolar_type_2_cell",
            "type_i_pneumocyte" => "alveolar_type_1_cell",
            "hepatic_sinusoid" => "liver_sinusoidal_endothelial_cell",
            "interlobular_bile_duct" => "cholangiocyte",
            "axon" => "cortical_pyramidal_neuron",
            "microglia" => "microglial_cell",
            "acinar_cell" => "pancreatic_acinar_cell",
            "pancreatic_islet_cell" => "pancreatic_beta_cell",
            id => id,
        };
        let cell = route
            .cells
            .iter()
            .find(|c| c.id == kind && c.subjects.contains(&p.handle.subject))
            .ok_or("unbound cell")?;
        if profile.generator != cell.parent
            && !matches!(
                (kind, profile.generator),
                (
                    "ventricular_cardiomyocyte",
                    "heart.l5.organelles_and_capillary_lumen"
                ) | (
                    "vascular_endothelial_cell",
                    "tissue.artery.l4" | "tissue.vein.l4"
                ) | ("prostatic_secretory_cell", "tissue.prostate_acini.l4")
                    | ("cardiomyocyte", "tissue.myocardium_chamber.l4")
            )
        {
            return Err("invalid cellular parent".into());
        }
        let default = match kind {
            "ventricular_cardiomyocyte" => "cardiac_actomyosin",
            "cardiomyocyte" => "cardiac_thin_apo",
            "skeletal_muscle_fibre" => "skeletal_actomyosin",
            "basal_keratinocyte" => "keratin_5_14",
            "keratinocyte_spinous" | "retinal_pigment_epithelial_cell" => "nak_atpase",
            "cone_photoreceptor" | "motor_neuron" | "respiratory_ciliated_cell" => "microtubule_pf",
            "rod_photoreceptor" => "rhodopsin",
            "myelinated_axon" => "nav17",
            "prostatic_secretory_cell" => "klk3",
            "chondrocyte" => "aggrecan_g1",
            "distal_convoluted_tubule_cell" | "thick_ascending_limb_cell" => "nak_atpase",
            "small_intestinal_enterocyte" => "sglt1_map17",
            "colonocyte" => "cftr",
            "thyroid_follicular_cell" => "thyroglobulin",
            "purkinje_cell" | "cortical_interneuron" => "ampa_glua2",
            "uterine_smooth_muscle_cell" | "osteocyte" | "podocyte" | "parietal_cell" => "f_actin",
            "hepatocyte" => "cyp3a4",
            "proximal_tubule_epithelial_cell" => "sglt2_map17",
            "alveolar_type_2_cell" => "surfactant_d",
            "cortical_pyramidal_neuron" => "snare_core",
            "pancreatic_beta_cell" => "insulin_t6",
            "erythrocyte" => "haemoglobin_oxy",
            "platelet" => "fibrinogen",
            "collecting_duct_principal_cell" => "aqp2",
            "microglial_cell" => "kv13",
            "osteoblast" => "collagen_i_segment",
            "plasma_cell" => "igg_b12",
            _ => "ribosome_80s",
        };
        let primary = if crista {
            "atp_synthase_monomer"
        } else if requested.is_empty() {
            default
        } else {
            requested
        };
        if (primary == "atp_synthase_monomer") != crista || primary == "bilayer" {
            return Err("need matching molecular site".into());
        }
        let mut plan = Plan {
            bindings: vec![],
            budget: route.view_budget,
            cell: kind.into(),
        };
        let lookup = |id: &str, comp: &str| {
            cell.rules
                .iter()
                .find(|r| {
                    r.templates.iter().any(|t| t == id)
                        && (comp.is_empty() || r.compartment == comp)
                        && !cell.exclude.contains(&r.compartment)
                        && !route.exclude.contains(&r.compartment)
                        && !self
                            .profiles
                            .forbidden_compartments
                            .contains(&r.compartment)
                })
                .map(|r| Binding {
                    id: id.into(),
                    compartment: r.compartment.clone(),
                    kind: r.orientation.clone(),
                    keep: r.retain_fraction,
                })
        };
        // Choose a real compartment, not the Cartesian product of template allow lists.
        let primary_rule = lookup(primary, "").ok_or("template outside cell rules")?;
        let comp = primary_rule.compartment.clone();
        let is_sheet = primary_rule.kind == "sheet";
        plan.bindings.push(primary_rule);
        let mut add = |id: &str, c: &str| {
            if id != primary {
                if let Some(rule) = lookup(id, c) {
                    plan.bindings.push(rule)
                }
            }
        };
        match primary {
            "cardiac_actomyosin" => {
                for id in [
                    "cardiac_s1_pre",
                    "cardiac_s1_rigor",
                    "cardiac_thin_ca",
                    "cardiac_thin_apo",
                ] {
                    add(id, "")
                }
            }
            "cardiac_thin_apo" if requested.is_empty() => add("cardiac_thin_ca", ""),
            "snare_core" => {
                add("f_actin", "synaptic_terminal");
                add("bilayer", "synaptic_membrane")
            }
            "sglt2_map17" => {
                add("aqp1", &comp);
                add("bilayer", &comp)
            }
            "aqp2" => {
                add("enac", &comp);
                add("bilayer", &comp)
            }
            "surfactant_d" => add("bilayer", "surfactant_lamellae"),
            "ribosome_80s" => add("proteasome_26s", "cytosol"),
            _ if is_sheet => add("bilayer", &comp),
            _ => {}
        }
        Ok(plan)
    }
}

// Named L5 landmarks come from the same parent-local slab as the overview.
// A free molecular patch is a local illustrative section, never a new world pose.
pub fn target(p: &Parent, requested: &str, crista: bool) -> Option<V3> {
    let key = if crista {
        "crista_ridge"
    } else if !requested.is_empty() {
        requested
    } else {
        match p.profile.kind {
            "hepatocyte" => "cyp3a4",
            "plasma_cell" => "igg_b12",
            "thyroid_follicular_cell" => "thyroglobulin",
            "type_ii_pneumocyte" => "surfactant_d",
            "prostatic_secretory_cell" => "klk3",
            "chondrocyte" => "aggrecan_g1",
            "astrocyte" | "kupffer_cell" | "type_i_pneumocyte" | "alveolar_macrophage"
            | "hepatic_sinusoid" | "interlobular_bile_duct" | "paneth_cell" => "ribosome_80s",
            "pancreatic_islet_cell" => "insulin_t6",
            "platelet" => "fibrinogen",
            "erythrocyte" => "haemoglobin_oxy",
            "ciliated_cell" => "microtubule_pf",
            "acinar_cell"
            | "goblet_cell"
            | "lymphocyte"
            | "endothelial_cell"
            | "umbrella_cell"

            | "endometrial_glandular_cell"
            | "pyramidal_neuron"
            | "chief_cell" => "ribosome_80s",
            _ => "surface",
        }
    };
    let (nc, nr) = p.nucleus();
    match key {
        "cyp3a4" if p.specialised => Some(p.site(6)),
        // Centre the field between two distinct compartments. SP-D is
        // carried in a secretory vesicle outside the stacked lipid sheets.
        "surfactant_d" if p.specialised => Some(p.site(6) + Y * 13.),
        "nuclear_pore" => Some(nc + v3(0.72, 0., 0.694) * nr),
        "sglt1_map17" | "sglt2_map17" | "aqp1" | "surface"
            if matches!(p.profile.surface, "microvilli" | "brush_border") =>
        {
            Some(Y * (p.radius + 850.))
        }
        "crista_ridge" | "cyp3a4" | "surfactant_d" | "igg_b12" | "thyroglobulin" | "insulin_t6"
        | "fibrinogen" | "aggrecan_g1" | "collagen_ii_segment" | "klk3" => {
            let mut scene = super::cell_l5_organelles::Scene::default();
            super::cell_l5_organelles::organelles(p, &mut scene);
            let name = match key {
                "crista_ridge" => "crista_ridge",
                "cyp3a4" => "smooth_er",
                "surfactant_d" | "igg_b12" | "thyroglobulin" => "transport_vesicle",
                _ => "secretory_granule",
            };
            scene.shapes.iter().find(|q| q.name == name).map(|q| {
                q.at + if name == "smooth_er" {
                    Y * q.radii.y
                } else {
                    V3::ZERO
                }
            })
        }
        "muscle_nachr" => Some(Y * p.radius),
        "haemoglobin_oxy" => Some(V3::ZERO),
        "ribosome_80s" | "proteasome_26s" => Some(Y * (p.radius * 0.85)),
        "microtubule_pf" if p.profile.surface == "ciliary_base" => Some(Y * (p.radius - 72.)),
        "clathrin_cage" => Some(Y * (p.radius - 50.)),
        _ => Some(p.site(6)),
    }
}

pub struct View {
    pub focus: V3,
    pub axes: [V3; 3],
    pub pose: Option<[[f64; 3]; 3]>,
    pub width: f64,
    pub aspect: f64,
}
impl View {
    fn project(&self, v: V3) -> V3 {
        super::cell_l5_organelles::vec(self.axes.map(|a| a.dot(v) / self.width))
    }
}
pub struct Frame {
    pub rows: Vec<[f32; 4]>,
    pub info: Value,
}
struct Stamp<'a> {
    binding: &'a Binding,
    at: V3,
    axes: [V3; 3],
    bend: bool,
}
fn sheet_axes(n: V3) -> [V3; 3] {
    let a = if n.x.abs() > 0.86 { Z } else { X };
    let u = (a - n * n.dot(a)).norm();
    [u, n.cross(u), n]
}

impl Plan {
    fn placements(&self, p: &Parent, m: Motion, width: f64) -> Vec<Stamp<'_>> {
        let first = &self.bindings[0];
        let id = first.id.as_str();
        let mut entries = Vec::new();
        let mut put = |name: &str, at: V3, axes: [V3; 3], bend| {
            if let Some(binding) = self.bindings.iter().find(|b| b.id == name) {
                entries.push(Stamp {
                    binding,
                    at,
                    axes,
                    bend,
                });
            }
        };
        let polymer = [-Y, -Z, X]; // z runs along filament, x faces thick axis
        if matches!(
            id,
            "cardiac_actomyosin"
                | "skeletal_actomyosin"
                | "cardiac_thin_apo"
                | "cardiac_thin_ca"
                | "cardiac_s1_pre"
                | "cardiac_s1_rigor"
        ) {
            let pitch = m.pitch.clamp(10., 20.);
            let crown = ((600. - m.bare) / pitch - 0.5).round();
            let half = m.period * 0.5;
            // The Z-disc carries the thin lattice even while every sampled
            // motor is detached. Wrap by exactly the spacing of emitted
            // copies, so a crossing only changes the repeat index.
            let register =
                |repeat: f64| (half - 600. + repeat * 0.5).rem_euclid(repeat) - repeat * 0.5;
            let slide = register(48.);
            let actin = register(3. * pitch);
            let ca = if m.duty > 0.05 {
                "cardiac_thin_ca"
            } else {
                "cardiac_thin_apo"
            };
            for k in [0, -1, 1, -2, 2] {
                let x = m.bare + (crown + 0.5 + 3. * k as f64) * pitch;
                let clock = (m.phase + uniform(p.seed, (crown as i64 + 3 * k + 24200) as u64))
                    .rem_euclid(1.);
                let bound = m.duty > 0. && clock < m.duty;
                let pull = if bound {
                    (0.5 - clock / m.duty) * m.stroke
                } else {
                    2.2
                };
                if x < m.bare || x > m.half || x < half - m.thin {
                    continue;
                }
                if id.starts_with("cardiac_thin") {
                    if k % 2 == 0 {
                        put(
                            if self.bindings.len() > 1 { ca } else { id },
                            v3(k as f64 * 24. + slide, 0., 0.),
                            polymer,
                            false,
                        )
                    }
                    continue;
                }
                let spacing = if id == "skeletal_actomyosin" {
                    21.5
                } else {
                    21.
                };
                // 8ZB7 and 5H53 both contain actin. A single S1 study
                // follows the crown instead, without a second actin offset.
                let centre = if matches!(id, "cardiac_actomyosin" | "skeletal_actomyosin") {
                    actin + 3. * pitch * k as f64
                } else {
                    x - 600. + pull
                };
                put(id, v3(centre, spacing, 0.), polymer, false);
                if id == "cardiac_actomyosin" {
                    // Motor-only states own a separate crown, never the embedded 8ZB7 motor.
                    let state = if bound {
                        "cardiac_s1_rigor"
                    } else {
                        "cardiac_s1_pre"
                    };
                    put(
                        state,
                        v3(x - 600. + pull, if bound { -10. } else { -7. }, 2.),
                        [Y, Z, X],
                        false,
                    );
                    if k % 2 == 0 {
                        put(ca, v3(k as f64 * 24. + slide, -20., 0.), [Y, Z, X], false)
                    }
                } else if id == "skeletal_actomyosin" {
                    put(id, v3(centre + pitch, -spacing, 0.), [Y, Z, X], false)
                }
            }
            return entries;
        }
        if id == "surfactant_d" && p.specialised {
            let carrier = Y * 17.;
            put(id, carrier, [X, Y, Z], false);
            for layer in 0..2 {
                for i in [0., -1., 1.] {
                    put(
                        "bilayer",
                        v3(i * 20., -13. - 6. * layer as f64, 0.),
                        sheet_axes(Y),
                        false,
                    )
                }
            }
            for i in [-1., 1.] {
                put(id, carrier + X * (i * 11.), [X, Y, Z], false)
            }
            return entries;
        }
        if id == "cx26_connexon" {
            put(id, V3::ZERO, sheet_axes(Y), false);
            put(id, Y * 10., sheet_axes(-Y), false);
            return entries;
        }
        if id == "snare_core" {
            put(id, -Y * 10., sheet_axes(Y), false);
            for x in [-20., 0., 20.] {
                put("f_actin", v3(x, -26., 0.), polymer, false)
            }
        } else if first.kind == "filament" {
            let d = match id {
                "collagen_i_segment" | "collagen_ii_segment" => 4.8,
                "keratin_5_14" => 15.8,
                _ => 19.,
            };
            let axes = if first.compartment == "axonemal_microtubule" {
                sheet_axes(v3(220., 4800., -125.).norm())
            } else {
                polymer
            };
            if id == "collagen_ii_segment" {
                // Three separate short triple-helical guests in a carrier.
                // No inference of a complete extracellular collagen fibril.
                for i in [0,-1,1] {
                    for j in [0,-1,1] {
                        put(id, axes[2]*(j as f64*d + i as f64*1.4)+Y*(i as f64*4.2),axes,false);
                    }
                }
                return entries;
            }
            for k in [0, -1, 1, -2, 2, -3, 3, -4, 4, -5, 5, -6, 6] {
                put(id, axes[2] * (k as f64 * d), axes, false);
            }
            return entries;
        } else if first.kind == "volume" {
            let step = match id {
                "haemoglobin_oxy" => 7.8,
                "insulin_t6" => 7.,
                "klk3" => 8.,
                "aggrecan_g1" => 15.,
                "surfactant_d" => 11.,
                "igg_b12" => 21.,
                "ribosome_80s" => 34.,
                _ => 0.,
            };
            put(id, V3::ZERO, [X, Y, Z], false);
            if id == "ribosome_80s" {
                put("proteasome_26s", -Y * 31., [X, Y, Z], false)
            }
            if step > 0. {
                // Stable ranked lattice inside a bounded volume. Never split a protein.
                let mut candidates = vec![];
                for i in -10..=10 {
                    for j in -10..=10 {
                        let x = i as f64 * step;
                        let y = j as f64 * step;
                        let dist = x * x + y * y;
                        let max_r = match id {
                            "surfactant_d" | "igg_b12" => (p.radius * 43. / 6900.).min(43.) - 10.,
                            "insulin_t6" | "klk3" | "aggrecan_g1" => (p.radius * 0.026).min(155.) - 9.,
                            _ => width * 0.48,
                        };
                        if i == 0 && j == 0
                            || max_r <= 0.
                            || dist > max_r * max_r
                            || (id == "ribosome_80s" && y < 0.)
                        {
                            continue;
                        }
                        let key = ((i + 10) * 21 + j + 10) as u64;
                        let rank = uniform(p.seed, key);
                        if rank < first.keep {
                            candidates.push((rank, v3(x, y, 0.)))
                        }
                    }
                }
                candidates.sort_by(|a, b| a.0.total_cmp(&b.0));
                for (_, q) in candidates {
                    put(id, q, [X, Y, Z], false)
                }
            }
            return entries;
        } else {
            let n = match id {
                "atp_synthase_monomer" => -Y,
                "nuclear_pore" => v3(0.72, 0., 0.694).norm(),
                _ => Y,
            };
            let support = match id {
                "cyp3a4" => 6.5,
                "enac_ectodomain" => 3.7,
                _ => 0.,
            };
            put(id, n * support, sheet_axes(n), false);
            if id == "rhodopsin" {
                for x in [-16.,16.] {
                    let (q,normal)=sheet(x,0.,p.radius);
                    put(id,q,sheet_axes(normal),false);
                }
            }
            if matches!(id, "sglt2_map17" | "aqp2") {
                let (q, n) = sheet(17., 0., p.radius);
                put(
                    if id == "aqp2" { "enac" } else { "aqp1" },
                    q,
                    sheet_axes(n),
                    false,
                )
            }
        }
        // Leave the central protein apertures open. Bilayer tiles curve, proteins stay rigid.
        for k in [0i32, -1, 1, -2, 2, -3, 3, -4, 4, -5, 5] {
            let x = k as f64 * 20.;
            if id == "nuclear_pore" {
                continue;
            }
            // Keep a continuous 100 nm strip. Removing a whole 20 nm
            // support tile leaves a protein floating between cut faces.
            if k.abs() > 2
                && (x.abs() > width * 0.5 || uniform(p.seed, (k + 9) as u64) >= first.keep)
            {
                continue;
            }
            let (q, n) = sheet(x, 0., p.radius);
            put(
                "bilayer",
                q,
                sheet_axes(if id == "atp_synthase_monomer" { -n } else { n }),
                true,
            )
        }
        entries
    }
}

// Conservative projected union, including bead radii. Charge every touched grid
// cell. Keep a pair of opposed connexons or reject the whole junction.
fn mark(mask: &mut [u128; 128], at: V3, ext: V3, aspect: f64) -> bool {
    let ix = |x: f64| ((x + 0.5) * 128.).floor().clamp(0., 127.) as usize;
    if at.x.abs() > 0.5 + ext.x || at.y.abs() > 0.5 / aspect + ext.y || at.z.abs() > 1.5 {
        return false;
    }
    let (left, right) = (ix(at.x - ext.x), ix(at.x + ext.x));
    let span = (!0u128 << left) & (!0u128 >> (127 - right));
    for row in &mut mask[ix((at.y - ext.y) * aspect)..=ix((at.y + ext.y) * aspect)] {
        *row |= span
    }
    true
}
impl Library {
    pub fn render(
        &self,
        plan: &Plan,
        p: &Parent,
        site: V3,
        m: Motion,
        view: &View,
    ) -> Option<Frame> {
        if !self.missing(plan).is_empty()
            || !(1.0..=300.00001).contains(&view.width)
            || !(0.01..=100.).contains(&view.aspect)
        {
            return None;
        }
        let b = plan.budget;
        let mut data = Vec::with_capacity(16000);
        let mut mask = [0u128; 128];
        let mut occupied = 0;
        let mut drawn = vec![];
        let mut first_sample = None;
        let level = if view.width <= 125. {
            2
        } else if view.width <= 210. {
            1
        } else {
            0
        };
        let proj = |v| view.project(spatial::transport(p.direction(v), view.pose));
        let [x, y, z] = [proj(X), proj(Y), proj(Z)];
        let ext = v3(
            v3(x.x, y.x, z.x).len(),
            v3(x.y, y.y, z.y).len(),
            v3(x.z, y.z, z.z).len(),
        );
        let row = |a: V3| [a.x as f32, a.y as f32, a.z as f32, 0.];
        for stamp in plan.placements(p, m, view.width) {
            if drawn.len() >= b.l6.max_instances {
                break;
            }
            let id = &stamp.binding.id;
            let spec = &self.specs[id];
            if stamp.at.z.abs() * 2. > b.l6.slab_nm || view.width + 1e-5 < spec.min_whole_view_nm {
                continue;
            }
            let beads = &self.loaded[id].0[level];
            let before = data.len();
            if before / 5 + beads.len() > MAX.min(b.max_spheres) {
                continue;
            }
            let mut next = mask;
            let mut sample = None;
            for bead in beads {
                let a = bead.at;
                // Preserve intact deposited protein beads. Excise lipid
                // columns only within the footprint of a spanning complex.
                if stamp.bend {
                    let x = stamp.at.x + a.x;
                    let d2 = |cx: f64| (x - cx).powi(2) + a.y * a.y;
                    let primary = plan.bindings[0].id.as_str();
                    let aperture: f64 = match primary {
                        "snare_core" | "cyp3a4" => 0.,
                        "ampa_glua2" | "kv13" | "muscle_nachr" => 5.3,
                        "nav17" | "atp_synthase_monomer" => 7.,
                        "rhodopsin" => 2.5,
                        "aqp2" | "aqp1" => 4.2,
                        "enac" => 4.8,
                        _ => 3.6,
                    };
                    // Remove the near leaflet columns in front of small
                    // receptors for a true cutaway, without scaling beads.
                    let facing = a.y < 0.;
                    let window = match primary {
                        "rhodopsin" => d2(16.).min(d2(-16.)).min(d2(0.)) < aperture*aperture
                            || (facing && [-16.,0.,16.].iter().any(|cx|(x-cx).abs()<3.)),
                        "muscle_nachr" | "nav17" => facing && x.abs()<aperture,
                        _ => false,
                    };
                    if window || d2(0.) < aperture * aperture
                        || (primary == "sglt2_map17" && d2(17.) < 4.2 * 4.2)
                        || (primary == "aqp2" && d2(17.) < 4.8 * 4.8)
                    {
                        continue;
                    }
                }
                let offset = if stamp.bend {
                    let (q, n) = sheet(stamp.at.x + a.x, -a.y, p.radius);
                    q + n * (if stamp.axes[2].y < 0. { -a.z } else { a.z })
                } else {
                    stamp.at + stamp.axes[0] * a.x + stamp.axes[1] * a.y + stamp.axes[2] * a.z
                };
                // Rotate both the PDB and supporting bilayer onto the very
                // same cytoplasmic face as the sectioned smooth ER tubule.
                let local = site
                    + if p.specialised && plan.bindings[0].id == "cyp3a4" {
                        let (u, n) = super::cell_l5_organelles::er_basis();
                        u * offset.x + n * offset.y + u.cross(n) * offset.z
                    } else {
                        offset
                    };
                let rel = spatial::relative(p, local, view.focus, view.pose);
                let at = view.project(rel);
                if !mark(&mut next, at, ext * bead.r, view.aspect) {
                    continue;
                }
                if first_sample.is_none() && sample.is_none() {
                    sample = Some((local, rel))
                }
                let color = COLOURS[bead.class];
                data.extend([
                    row(at),
                    row(x * bead.r),
                    row(y * bead.r),
                    row(z * bead.r),
                    [color[0], color[1], color[2], 1.],
                ]);
            }
            let n = next.iter().map(|r| r.count_ones()).sum::<u32>();
            if data.len() == before || n as f64 > 16384. * b.max_projected_fraction.min(0.45) {
                data.truncate(before);
                continue;
            }
            mask = next;
            occupied = n;
            first_sample = first_sample.or(sample);
            // Exact chain/operator names remain in the authenticated manifest
            // keyed by template. Never copy e.g. all 744 pore chains per draw.
            drawn.push(json!({
                "template":id,"pdb":spec.pdb_id,"assembly_id":spec.assembly_id,
                "source_kind":spec.source_kind,"source_species":spec.species,
                "chain_count":spec.chains_kept.len(),"tier":spec.tier,"motion_basis":spec.motion_basis,
                "compartment":stamp.binding.compartment,"at_nm":stamp.at.arr(),
                "beads":(data.len()-before)/5,"lod_beads":beads.len()
            }));
        }
        if plan.bindings[0].id == "cx26_connexon" && drawn.len() != 2 {
            return None;
        }
        let (local, relative) = first_sample?;
        let info = json!({"cell":plan.cell,"lod":level,"manifest_sha256":DIGEST,"templates":drawn,"spheres":data.len()/5,
    "units":"nm","world_units":"m","biological_abundance_fraction":Value::Null,
    "registration":"local generator anchor; patient-specific molecular positions unknown",
    "coverage":occupied as f64/16384.,"clear_fraction":1.-occupied as f64/16384.,
    "max_projected_fraction":b.max_projected_fraction,"instance_limit":b.l6.max_instances,
    "sample_local_nm":local.arr(),"sample_relative_nm":relative.arr(),"sample_world_m":p.world(local).arr()});
        Some(Frame { rows: data, info })
    }
}

// Probe uses the actual parser, pose and packing code. No synthetic renderer.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Probe {
    handle: super::cell_l5_organelles::Handle,
    origin_m: [f64; 3],
    axes: [[f64; 3]; 2],
    radius_nm: f64,
    width_m: f64,
    aspect: f64,
    pose: Option<[[f64; 3]; 3]>,
    #[serde(default)]
    crista: bool,
    #[serde(default)]
    phase: f64,
    #[serde(default)]
    strain: f64,
    #[serde(default)]
    template: String,
}
impl Library {
    pub fn probe(&self, input: &str) -> Result<Value, String> {
        use super::cell_l5_organelles::vec;
        let a: Probe = serde_json::from_str(input).map_err(|e| e.to_string())?;
        if !(0.0..=1.).contains(&a.phase)
            || !(0.0..=0.25).contains(&a.strain)
            || !(1e-7..=3e-7).contains(&a.width_m)
            || !(0.1..=5.).contains(&a.aspect)
        {
            return Err("invalid molecular view".into());
        }
        if let Some([x, y, z]) = a.pose.map(|cols| cols.map(vec)) {
            if !(0.001..=10.).contains(&x.cross(y).dot(z)) || x.len().max(y.len()).max(z.len()) > 5.
            {
                return Err("invalid pose".into());
            }
        }
        let mut p = Parent::new(
            a.handle,
            vec(a.origin_m),
            vec(a.axes[0]),
            vec(a.axes[1]),
            a.radius_nm,
        )
        .ok_or("invalid molecular parent")?;
        p.specialised = true;
        let plan = self.plan(&p, a.crista, &a.template)?;
        let site = target(&p, &a.template, a.crista).ok_or("no such compartment")?;
        let mut m = Motion::rest(p.profile);
        m.period *= 1. - a.strain;
        m.duty = a.strain * 1.6;
        m.phase = a.phase;
        let missing = self.missing(&plan);
        let view = View {
            width: a.width_m * 1e9,
            aspect: a.aspect,
            pose: a.pose,
            axes: p.axes,
            focus: p.world(site),
        };
        let frame = self.render(&plan, &p, site, m, &view);
        Ok(
            json!({"identity":p.seed.to_string(),"handle":p.handle,"row":p.profile.row,"focus_m":view.focus.arr(),
    "site_nm":site.arr(),"needed":plan.ids(),"missing":missing,"frame":frame.as_ref().map(|f|&f.info),
    "first_gpu_rows":frame.as_ref().map(|f|&f.rows[..5]),"packed_instances":frame.as_ref().map(|f|f.rows.len()/5)}),
        )
    }
}
