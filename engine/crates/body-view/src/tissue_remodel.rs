//! Local, illustrative tissue responses. The healthy tile cache and its
//! molecular channels remain read-only. Centres are fixed in material
//! coordinates on first inspection of the affected slot, not screen space.
use serde_json::{json, Value};
use std::collections::{BTreeMap, HashMap};

#[path = "tier_visuals.rs"]
pub(crate) mod tier;
type V = [f32; 3];
fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
fn mul(a: V, s: f32) -> V {
    a.map(|t| t * s)
}
fn norm(a: V) -> f32 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
fn unit(a: V) -> V {
    mul(a, norm(a).max(1e-12).recip())
}
fn cross([x, y, z]: V, [a, b, c]: V) -> V {
    [y * c - z * b, z * a - x * c, x * b - y * a]
}
fn basis(x: V) -> [V; 3] {
    let x = unit(x);
    let y = unit(cross(
        x,
        if x[2].abs() < 0.9 {
            [0., 0., 1.]
        } else {
            [0., 1., 0.]
        },
    ));
    [x, y, cross(x, y)]
}
fn along(b: [V; 3], p: V) -> V {
    add(mul(b[0], p[0]), add(mul(b[1], p[1]), mul(b[2], p[2])))
}

#[path="injury_geometry.rs"]
mod injury_geometry;

#[derive(Default, Clone, Copy, PartialEq)]
pub struct Response {
    injury: injury_geometry::Injury,
    pub(crate) injury_site: Option<[f64;3]>,
    pub(crate) injury_radius: f64,
    pub(crate) injury_structure: Option<&'static str>,
    ageing: Ageing,
    pub(crate) tier: tier::Indicators,
    pub scar: f32,
    pub cilia_loss: f32,
    pub damage: f32,
    neut: f32,
    mac: f32,
    pigment: f32,
    mucus: f32,
    caf: f32,
    stiff: f32,
    leak: f32,
    density: f32,
    cd8: f32,
    burden: f32,
    bm_loss: f32,
    ctc_flux: f32,
    event_phase: Option<f32>,
    resistant: f32,
    immune_escape: f32,
    emt: f32,
    diversity: f32,
    phase: f32,
    fat: f32,
    fibrosis: f32,
    interstitial: f32,
    pub sclerosis: f32,
    pub edema: f32,
    pub shunt: f32,
    pub plaque: f32,
    pub instability: f32,
    pub marrow: f32,
    wound: f32,
    fracture: f32,
    collapse: f32,
    // Only set for lesions registered to actual material landmarks.
    intimal_pool: bool,
    pub amyloid: f32,
    pub atrophy: f32,
    pub myelin: f32,
    pub z3: f32,
    pub neovasc: f32,
    pub dropout: f32,
    gliosis: f32,
    microglia: f32,
}
impl Response {
    fn active(&self) -> bool {
        self.ageing.fraction > 0.
            || self.tier.active()
            || self.scar
                + self.neut
                + self.mac
                + self.damage
                + self.pigment
                + self.mucus
                + self.cilia_loss
                + self.caf
                + self.burden
                + self.fat
                + self.fibrosis
                + self.interstitial
                + self.sclerosis
                + self.gliosis
                + self.microglia
                + self.edema
                + self.shunt
                + self.plaque
                + self.marrow
                + self.wound + self.injury.contusion + self.injury.open
                + self.fracture
                + self.collapse
                + self.amyloid
                + self.atrophy
                + self.myelin
                + self.z3
                + self.neovasc
                + self.dropout
                > 0.
    }
    pub(crate) fn open_width_um(self) -> f32 {
        34.*self.injury.gap.unwrap_or(1.)*self.wound.sqrt()
    }
    pub(crate) fn aperture(self) -> [f32;4] {
        if self.injury.open>0. {
            [0.,0.,0.,-58.*self.injury.open.sqrt()]
        } else {
            let axis=unit([0.82,0.45,0.07]);
            [axis[0],axis[1],axis[2],-self.open_width_um()]
        }
    }
    pub fn clearance(self) -> f32 {
        if self.intimal_pool {
            return 1.;
        }
        (self.scar.sqrt() * 0.79)
            .max(if self.burden > 0. { 1.26 } else { 0. })
            .max(self.collapse.sqrt() * 0.85)
    }
}
#[derive(Default, Clone, PartialEq)]
pub struct Profile(BTreeMap<String, Response>);
impl Profile {
    pub fn parse(raw: &str) -> Result<Self, String> {
        if raw.len() > 16384 {
            return Err("remodel spec too large".into());
        }
        let v: Value = serde_json::from_str(raw).map_err(|e| e.to_string())?;
        let mut out = Self::default();
        let root = v
            .get("organs")
            .unwrap_or(&v)
            .as_object()
            .ok_or("expected organ map")?;
        if root.contains_key("kidney") && root.contains_key("kidneys") {
            return Err("duplicate kidney profile".into());
        }
        for (organ, fields) in root {
            // Accept the solver's native organ_tile_remodeling envelope.
            // Vessel plaque uses the wall channel independently of transport.
            let native = fields.get("organ_id").is_some();
            if native && fields["organ_id"].as_str() != Some(organ.as_str()) {
                return Err("mismatched organ_id".into());
            }
            if !matches!(
                organ.as_str(),
                "heart"
                    | "kidneys"
                    | "arteries"
                    | "lymph"
                    | "lungs"
                    | "liver"
                    | "kidney"
                    | "adrenal"
                    | "colon"
                    | "brain"
                    | "vessels"
                    | "retina"
                    | "bone"
                    | "bone_marrow"
                    | "prostate"
                    | "skin"
            ) {
                return Err(format!("unsupported organ {organ}"));
            }
            let age_site = matches!(
                organ.as_str(),
                "liver" | "lungs" | "heart" | "kidney" | "kidneys" | "brain" | "skin" | "bone"
            );
            let mut r = Response::default();
            for (k, val) in fields.as_object().ok_or("expected organ parameters")? {
                if native && k == "organ_id" {
                    continue;
                }
                if native && k == "territory" && val.is_string() {
                    continue;
                }
                if organ == "bone" && k == "injury_structure" {
                    r.injury_structure = Some(match val.as_str() {
                        Some("tibia_l") => "tibia_l", Some("tibia_r") => "tibia_r",
                        Some("femur_l") => "femur_l", Some("femur_r") => "femur_r",
                        _ => return Err("invalid fracture structure".into()),
                    });
                    continue;
                }
                if organ=="skin" && k=="injury_site_m" {
                    let point:[f64;3]=serde_json::from_value(val.clone()).map_err(|_|"invalid skin anchor")?;
                    if point.iter().any(|v| !v.is_finite() || v.abs()>4.) {return Err("invalid skin anchor".into())}
                    r.injury_site=Some(point);
                    continue;
                }
                let x = val.as_f64().ok_or("expected numeric tissue input")?;
                if !(0.0..=1.).contains(&x) {
                    return Err(format!("{k} outside [0,1]"));
                }
                let x = x as f32;
                if r.tier.set(organ, k, x) {
                    continue;
                }
                if matches!(organ.as_str(), "arteries" | "lymph") {
                    return Err(format!("unsupported parameter {organ}.{k}"));
                }
                match k.as_str() {
                    "senescent_fraction_01" if age_site => r.ageing.fraction = x,
                    "sasp_intensity_01" if age_site => r.ageing.sasp = x,
                    "fracture_callus" if organ == "bone" => r.fracture = x,
                    "incision_wound" if organ == "skin" => r.wound = x,
                    "injury_radius_m" if organ=="skin" && x>0. && x<=0.25 => r.injury_radius=x as f64,
                    "contusion_01" if organ=="skin" => r.injury.contusion=x,
                    "extravascular_rbc_01" if organ=="skin" => r.injury.pool=x,
                    "haem_clearance_01" if organ=="skin" => r.injury.cleanup=x,
                    "open_defect_01" if organ=="skin" => r.injury.open=x,
                    "epithelial_gap_01" if organ=="skin" => r.injury.gap=Some(x),
                    "fracture_bridge_01" if organ=="bone" => r.injury.bridge=Some(x),
                    "malaligned_01" if organ=="bone" => r.injury.misaligned=x,
                    "haematoma_01" if organ=="bone" => r.injury.haematoma=x,
                    "soft_callus_01" if organ=="bone" => r.injury.soft=x,
                    "woven_callus_01" if organ=="bone" => r.injury.woven=x,
                    "inflammation_01" if organ=="bone" => r.injury.inflammation=x,
                    "pneumothorax_collapse" if organ == "lungs" => r.collapse = x,
                    "ards_shunt" if organ == "lungs" => r.shunt = x,
                    "alveolar_edema" if organ == "lungs" => r.edema = x,
                    "marrow_neutropenia" if organ == "bone_marrow" => r.marrow = x,
                    "athero_plaque_burden" if organ == "vessels" => r.plaque = x,
                    "plaque_instability" if organ == "vessels" => r.instability = x,
                    "endothelial_integrity" | "coronary_event_risk_index"
                        if native && organ == "vessels" =>
                    {
                        ()
                    }
                    "amyloid_plaque" if organ == "brain" => r.amyloid = x,
                    "hippocampal_atrophy" if organ == "brain" => r.atrophy = x,
                    "demyelination" if organ == "brain" => r.myelin = x,
                    "zone3_necrosis" if organ == "liver" => r.z3 = x,
                    "retinal_neovasc" if organ == "retina" => r.neovasc = x,
                    "pericyte_loss" if organ == "retina" => r.dropout = x,
                    "scar_fraction" if organ == "heart" => r.scar = x,
                    "fibrosis_scar" if organ == "liver" => r.fibrosis = x,
                    "steatosis_fraction" if organ == "liver" => r.fat = x,
                    "interstitial_fibrosis" if organ == "kidney" => r.interstitial = x,
                    "glomerulosclerosis" if organ == "kidney" => r.sclerosis = x,
                    "glial_scar" if organ == "brain" => r.gliosis = x,
                    "microglia_activation" if organ == "brain" => r.microglia = x,
                    "neutrophil_infiltrate" if organ == "lungs" => r.neut = x,
                    "bm_integrity" => r.bm_loss = 1. - x,
                    "ctc_flux"
                        if matches!(organ.as_str(), "lungs" | "liver" | "bone" | "brain") =>
                    {
                        r.ctc_flux = x
                    }
                    "extravasation_phase"
                        if matches!(
                            organ.as_str(),
                            "lungs" | "liver" | "bone" | "brain" | "heart" | "skin"
                        ) =>
                    {
                        r.event_phase = Some(x)
                    }
                    "viable_myocyte_fraction"
                    | "border_hypertrophy"
                    | "ventricular_dilation_index"
                    | "stellate_activation"
                    | "sinusoid_capillarization"
                    | "tubular_atrophy"
                    | "nephron_loss"
                    | "neuronal_loss"
                    | "bbb_leakiness"
                    | "airway_fibrosis"
                        if native =>
                    {
                        ()
                    }
                    "cilia_integrity" if organ == "lungs" => r.cilia_loss = 1. - x,
                    "alveolar_destruction" if organ == "lungs" => r.damage = x,
                    "macrophage_pigment_load" if organ == "lungs" => r.pigment = x,
                    "mucus_hyperplasia" if organ == "lungs" => r.mucus = x,
                    "acute_neutrophils" => r.neut = x,
                    "acute_macrophages" => r.mac = x,
                    "caf_activation" => r.caf = x,
                    "ecm_stiffness" => r.stiff = x,
                    "vascular_leakiness" => r.leak = x,
                    "vessel_density" => r.density = x,
                    "t_cell_infiltration" => r.cd8 = x,
                    "micro_colony_burden" => r.burden = x,
                    "resistant_fraction" => r.resistant = x,
                    "immune_escape_fraction" => r.immune_escape = x,
                    "emt_fraction" => r.emt = x,
                    "clonal_diversity_01" => r.diversity = x,
                    "mitotic_phase" => r.phase = x,
                    _ => return Err(format!("unsupported parameter {organ}.{k}")),
                }
            }
            if organ == "vessels" {
                // Generic stromal signals must not seed tumour colonies in an artery.
                r = Response {
                    tier: r.tier,
                    plaque: r.plaque,
                    instability: r.instability,
                    ..Default::default()
                };
            }
            if r.active() || r.ctc_flux > 0. {
                out.0.insert(
                    if organ == "kidneys" {
                        "kidney".to_owned()
                    } else {
                        organ.clone()
                    },
                    r,
                );
            }
        }
        Ok(out)
    }
    pub fn count(&self) -> usize {
        self.0.len()
    }
    pub fn get(&self, id: &str) -> Option<Response> {
        let organ = if id.starts_with("heart.l3.") || id.starts_with("heart.l4.") {
            "heart"
        } else if id == "kidney.l4.glomerulus_and_tubule_wall" {
            "kidney"
        } else if id.starts_with("skin.l3.") || id.starts_with("skin.l4.") {
            "skin"
        } else if id.starts_with("tissue.") && (id.ends_with(".l4") || id.ends_with(".l3")) {
            match id.split('.').nth(1)? {
                "lung" | "pulmonary_alveolus" | "airway" | "airway_small" => "lungs",
                "liver" | "liver_surface" => "liver",
                "colon" => "colon",
                "adrenal" => "adrenal",
                "cortex" | "white_matter" => "brain",
                "retina" if id == "tissue.retina.l4" => "retina",
                "bone" | "bone_shell" => "bone",
                "artery" if id == "tissue.artery.l4" => "vessels",
                "lymphoid" if id == "tissue.lymphoid.l4" => "lymph",
                "bone_spongy" => "bone_marrow",
                "prostate" | "prostate_acini" => "prostate",
                "myocardium_solid" | "myocardium_chamber" => "heart",
                _ => return None,
            }
        } else {
            return None;
        };
        let mut r = self.0.get(organ).copied().unwrap_or_default();
        if id == "tissue.bone_spongy.l4" && r.burden == 0. {
            if let Some(bone) = self
                .0
                .get("bone")
                .filter(|b| b.burden > 0. || b.ctc_flux > 0.)
            {
                let marrow = r.marrow;
                let tier = r.tier;
                r = *bone;
                r.tier = tier;
                r.marrow = marrow;
                r.fracture = 0.;
            }
        }
        if id == "tissue.artery.l4" {
            if let Some(a) = self.0.get("arteries") {
                r.tier = a.tier;
            }
        }
        if id == "tissue.bone_spongy.l4" || id == "tissue.lymphoid.l4" {
            for key in ["bone", "liver", "lungs", "skin"] {
                if let Some(a) = self.0.get(key) {
                    r.tier.inherit(a.tier, id);
                }
            }
        }
        if id == "tissue.bone_spongy.l4" {
            if let Some(bone) = self.0.get("bone") {
                r.ageing = bone.ageing;
            }
        }
        if !Ageing::supports(id) {
            r.ageing = Ageing::default();
        }
        r.tier = r.tier.scoped(id);
        if id != "tissue.liver.l4" {
            r.z3 = 0.;
            r.fat = 0.;
            r.fibrosis = 0.;
        }
        if id != "tissue.cortex.l4" {
            r.amyloid = 0.;
            r.atrophy = 0.;
            r.gliosis = 0.;
            r.microglia = 0.;
        }
        if id != "tissue.white_matter.l4" {
            r.myelin = 0.;
        }
        if id != "tissue.lung.l4" {
            r.edema = 0.;
            r.shunt = 0.;
        }
        if id != "tissue.bone_spongy.l4" {
            r.marrow = 0.;
        }
        if !matches!(id, "tissue.bone.l4" | "tissue.bone_shell.l4") {
            r.fracture = 0.;
        }
        if id != "skin.l4.epidermis_cells" {
            r.wound = 0.;
            r.injury.contusion=0.;
            r.injury.open=0.;
        }
        if id != "tissue.lung.l4" {
            r.collapse = 0.;
        }
        (r.active() || (r.ctc_flux > 0. && bed(id).is_some())).then_some(r)
    }
}

// fs_mesh tests a radius-0.5 sphere in template coordinates. Reuse
// its section, depth bias and occlusion rules, including for nuclei.
fn template() -> (Vec<[f32; 6]>, Vec<u32>) {
    let mut vertices = Vec::new();
    let mut indices = Vec::new();
    let (steps, sides) = (8, 12);
    for j in 0..=steps {
        let (s, c) = (std::f32::consts::PI * j as f32 / steps as f32).sin_cos();
        for k in 0..sides {
            let (a, t) = (std::f32::consts::TAU * k as f32 / sides as f32).sin_cos();
            vertices.push([c * 0.5, s * t * 0.5, s * a * 0.5, c, s * t, s * a]);
            if j > 0 {
                let x = (j - 1) * sides + k;
                let z = (j - 1) * sides + (k + 1) % sides;
                if j > 1 {
                    indices.extend([x, x + sides, z]);
                }
                if j < steps {
                    indices.extend([z, x + sides, z + sides]);
                }
            }
        }
    }
    (vertices, indices)
}

#[derive(Default)]
struct Mesh {
    instances: Vec<[f32; 20]>,
    counts: BTreeMap<&'static str, usize>,
}
impl Mesh {
    fn mark(&mut self, k: &'static str) {
        *self.counts.entry(k).or_default() += 1;
    }
    // Use the renderer's capped convex mesh path. One transform per
    // ellipsoid, with no proxy oxygen, drug or picking attributes.
    fn shape(&mut self, center: V, ax: V, rad: V, color: u32) {
        let b = basis(ax);
        let channel = |s, bits: f32| {
            (((color >> s) & 255u32) as f32 / 255.)
                .powf(2.2)
                .mul_add(bits, 0.5) as u32
        };
        let class = 1000 + ((channel(16, 31.) << 11) | (channel(8, 63.) << 5) | channel(0, 31.));
        let mut instance = [0.; 20];
        for row in 0..3 {
            for col in 0..3 {
                instance[4 * row + col] = b[col][row] * rad[col] * 2e-6;
            }
            instance[4 * row + 3] = center[row] * 1e-6;
        }
        instance[12] = class as f32;
        instance[16] = -1.;
        self.instances.push(instance);
    }
    fn rod(&mut self, a: V, b: V, r: f32, col: u32) {
        let v = sub(b, a);
        self.shape(mul(add(a, b), 0.5), v, [norm(v) * 0.57, r, r], col);
    }
    fn ball(&mut self, c: V, r: f32, col: u32) {
        self.shape(c, [1., 0., 0.], [r, r, r], col)
    }
    fn cell(&mut self, c: V, r: f32, col: u32, nucleus: u32) {
        self.ball(c, r, col);
        // A single eccentric nucleus, just proud of the opaque membrane
        // so it remains readable from the open side of a tissue section.
        self.ball(add(c, [0.13 * r, 0., r * 0.5]), r * 0.63, nucleus);
    }
}
fn noise(i: usize) -> f32 {
    let x = (i as u32).wrapping_mul(0x9e3779b9);
    let x = (x ^ (x >> 16)).wrapping_mul(0x7feb352d);
    (x ^ (x >> 15)) as f32 / u32::MAX as f32
}
fn sphere(i: usize, n: usize) -> V {
    let z = 2. * (i as f32 + 0.5) / n as f32 - 1.;
    let w = (1. - z * z).sqrt();
    let (s, c) = (2.399963 * i as f32).sin_cos();
    [w * c, w * s, z]
}
fn count(f: f32, n: f32) -> usize {
    (f * n).ceil() as usize
}
// Sites are local micrometres in the original material frame. Never project
// onto the camera or manufacture a glomerulus in a tubule-only field.
#[derive(Default)]
pub struct Sites {
    pub(crate) normal: Option<V>,
    pub(crate) depth_um:f32,
    pub(crate) local: tier::Local,
    intima: Vec<V>,
    pub lumen: Option<V>,
    septa: Vec<V>,
    pneumocytes_ii: Vec<V>,
    cardiac: Vec<V>,
    epithelial: Vec<V>,
    dermal: Vec<V>,
    oligodendrocytes: Vec<V>,
    bone_cells: Vec<V>,
    hepatocytes: Vec<V>,
    central: Vec<V>,
    capillaries: Vec<V>,
    plexus: Vec<(V, V)>,
    sinusoids: Vec<V>,
    glomerular: Vec<V>,
    podocytes: Vec<V>,
    tubules: Vec<V>,
    glia: Vec<V>,
    neural: Vec<V>,
}
impl Sites {
    pub fn push(&mut self, kind: &str, tpl: &str, p: V) {
        let list = match kind {
            "type_i_pneumocyte" => &mut self.septa,
            "type_ii_pneumocyte" => {
                self.pneumocytes_ii.push(p);
                &mut self.septa
            }
            // Native cardiac batches share a kind with their nucleus mesh.
            "ventricular_cardiomyocyte" | "cardiomyocyte" if !tpl.contains("nucleus") => {
                &mut self.cardiac
            }
            "oligodendrocyte" => &mut self.oligodendrocytes,
            // Skin workers emit batch names as well as ontology IDs.
            "keratinocyte_basal"
            | "keratinocyte_spinous"
            | "basal_keratinocyte"
            | "epidermal_keratinocyte" => &mut self.epithelial,
            // The basement sheet has no template and can share the dermal annotation.
            "dermal_fibroblast" if !tpl.is_empty() => &mut self.dermal,
            "osteocyte" | "osteoblast" | "bone_lining_cell" => &mut self.bone_cells,
            "endothelial_cell" => &mut self.intima,
            "hepatocyte" => &mut self.hepatocytes,
            "central_vein" => &mut self.central,
            "capillary" => &mut self.capillaries,
            "hepatic_sinusoid" => &mut self.sinusoids,
            "glomerular_endothelial_cell" => &mut self.glomerular,
            "podocyte" => &mut self.podocytes,
            "proximal_tubule_epithelial_cell" | "distal_convoluted_tubule_cell"
                if tpl == "tubule_cell" =>
            {
                &mut self.tubules
            }
            "astrocyte" => &mut self.glia,
            "astrocyte_endfoot"
            | "astrocyte_process"
            | "pyramidal_neuron"
            | "spiny_stellate_neuron"
            | "cortical_interneuron" => &mut self.neural,
            _ => return,
        };
        list.push(p);
    }
}
// Display markers on eligible material sites only. These are stylised
// histochemical cues, not inferred p16 status, true vesicle diameters,
// measured secretomes, or a pharmacodynamic response to a named drug.
#[derive(Clone, Copy, Default, PartialEq)]
struct Ageing {
    fraction: f32,
    sasp: f32,
}

impl Ageing {
    fn supports(id: &str) -> bool {
        matches!(
            id,
            "tissue.liver.l4"
                | "tissue.lung.l4"
                | "heart.l4.cardiomyocyte_and_capillary"
                | "tissue.myocardium_chamber.l4"
                | "tissue.myocardium_solid.l4"
                | "kidney.l4.glomerulus_and_tubule_wall"
                | "tissue.cortex.l4"
                | "tissue.white_matter.l4"
                | "skin.l4.epidermis_cells"
                | "tissue.bone.l4"
                | "tissue.bone_shell.l4"
                | "tissue.bone_spongy.l4"
        )
    }
}

// Key the sampling order to absolute material positions in quarter-microns.
// Replaying a field or changing SASP preserves site identity and orientation.
fn age_key(center: [f64; 3], p: V) -> u32 {
    let mut h = 0x811c9dc5u32;
    for i in 0..3 {
        let q = ((center[i] * 1e6 + p[i] as f64) * 4.).round() as i32;
        h = (h ^ q as u32).wrapping_mul(0x01000193);
    }
    h = (h ^ (h >> 16)).wrapping_mul(0x7feb352d);
    h ^ (h >> 15)
}

impl Mesh {
    fn senescence(
        &mut self,
        r: Response,
        id: &str,
        sites: &Sites,
        center: [f64; 3],
        axis: V,
    ) -> Option<V> {
        let a = r.ageing;
        if a.fraction == 0. {
            return None;
        }
        // Nominal cell-body half widths in micrometres. In the heart
        // mark the perinuclear domain, not a whole elongated myocyte.
        // Flattening is a visual convention, not a universal phenotype.
        let (pool, radius, kind) = match id {
            "tissue.liver.l4" => (&sites.hepatocytes, 11.0, "aged_hepatocyte"),
            "tissue.lung.l4" => (&sites.pneumocytes_ii, 5.45, "aged_pneumocyte_ii"),
            "heart.l4.cardiomyocyte_and_capillary"
            | "tissue.myocardium_chamber.l4"
            | "tissue.myocardium_solid.l4" => (&sites.cardiac, 8.5, "aged_cardiac_domain"),
            "kidney.l4.glomerulus_and_tubule_wall" => (&sites.tubules, 6.2, "aged_tubule_cell"),
            "skin.l4.epidermis_cells" if sites.epithelial.is_empty() => {
                (&sites.dermal, 7.2, "aged_dermal_fibroblast")
            }
            "skin.l4.epidermis_cells" => (&sites.epithelial, 5.8, "aged_keratinocyte"),
            "tissue.cortex.l4" => (&sites.glia, 5.0, "aged_astrocyte"),
            "tissue.white_matter.l4" => (&sites.oligodendrocytes, 4.5, "aged_oligodendrocyte"),
            "tissue.bone.l4" | "tissue.bone_shell.l4" | "tissue.bone_spongy.l4" => {
                (&sites.bone_cells, 7.5, "aged_bone_cell")
            }
            _ => return None,
        };
        // Use a small, reproducible section with minimum spacing between
        // spread cells. No synthesis in an empty lumen or unsupported tile.
        let mut sample = spaced(pool, 2.7 * radius, 96);
        sample.retain(|p| {
            norm(*p) < 150. && (r.burden == 0. || norm(*p) > 65. * r.burden.cbrt() + 1.35 * radius)
        });
        if sample.is_empty() {
            return None;
        }
        // Interleave distance strata to keep small fields representative.
        // Hash within each neighbourhood, then rank using golden-ratio
        // increments. Lower fractions retain a nested subset of sites.
        for trio in sample.chunks_mut(3) {
            trio.sort_by_key(|&p| age_key(center, p));
        }
        let n = (sample.len() as f32 * a.fraction).round() as usize;
        self.counts.insert("senescence_sample", sample.len());
        let mut order: Vec<_> = (0..sample.len()).collect();
        order.sort_unstable_by_key(|&i| (i as u32).wrapping_mul(0x9e3779b9));
        let selected = || order[..n].iter().map(|&i| sample[i]);
        let nearest = selected().min_by(|&p, &q| norm(p).total_cmp(&norm(q)));
        for p in selected() {
            let id = (age_key(center, p) >> 1) as usize;
            let orientation = sphere(id % 997, 997);
            let normal = if kind == "aged_cardiac_domain" {
                let across = cross(axis, orientation);
                if norm(across) > 0.01 {
                    unit(across)
                } else {
                    orientation
                }
            } else {
                orientation
            };
            let frame = basis(normal);
            let size = radius * (0.96 + 0.08 * noise(id));
            let radii = mul([1., 1.35, 1.31], size);
            let surface = |direction: V, scale: f32| {
                add(
                    p,
                    along(
                        frame,
                        std::array::from_fn(|i| direction[i] * radii[i] * scale),
                    ),
                )
            };
            // Darker blue-green lysosomal stain, pale nucleus and fine
            // granular accent, distinct from the cyan CD8 membrane.
            self.shape(p, normal, radii, tint(0x037e80, 0x12b8a1, noise(id + 53)));
            // Centre the pale envelope over the material nucleus. The native
            // nucleus stays intact and can still be seen at the cut plane.
            self.shape(p, normal, mul([0.59, 0.69, 0.63], size), 0xdbf3da);
            for k in 0..6 {
                let d = sphere(k, 6);
                self.ball(surface(d, 0.96), size * 0.095, 0x065664);
            }
            self.mark(kind);
            self.mark("senescent_cells");
        }
        // Geometry above is identical at every SASP setting. Place the
        // amber field separately, so no halo can persist after clearance.
        if a.sasp == 0. {
            return nearest;
        }
        for p in selected() {
            let id = (age_key(center, p) >> 1) as usize;
            let normal = sphere(id % 997, 997);
            let frame = basis(normal);
            let size = radius * (0.96 + 0.08 * noise(id));
            for k in 0..16 {
                let f = ramp(a.sasp * 16. - k as f32);
                if f <= 0. {
                    break;
                }
                let d = sphere((k * 7 + id % 16) % 16, 16);
                let dir = along(frame, d);
                let extent = 1.37 + 0.55 * a.sasp * noise(id + k + 98);
                self.ball(
                    add(p, mul(dir, extent * size)),
                    size * f.sqrt() * (0.055 + 0.098 * a.sasp),
                    tint(0xff9627, 0xffdd62, noise(id + k + 27)),
                );
                self.mark("sasp_particles");
            }
        }
        nearest
    }
}

// Distribute marks over nearby cells, independent of batch order.
fn spaced(points: &[V], gap: f32, max: usize) -> Vec<V> {
    let mut points = points.to_vec();
    points.sort_unstable_by(|a, b| {
        norm(*a)
            .total_cmp(&norm(*b))
            .then_with(|| a[0].total_cmp(&b[0]))
            .then_with(|| a[1].total_cmp(&b[1]))
    });
    let mut kept = Vec::new();
    for p in points {
        if kept.len() >= max {
            break;
        }
        if kept.iter().all(|&q| norm(sub(q, p)) >= gap) {
            kept.push(p)
        }
    }
    kept
}
// Illustrative segmental sclerosis. Same smooth material-coordinate
// field as renal_patch() in detail.wgsl; neither camera nor tile indices
// enter the expression. The nearest tuft is affected asymmetrically.
fn renal_patch(p: V) -> f32 {
    let z = 0.5 + 0.5 * (p[0] * 0.042 + p[1] * 0.023).cos() * (p[2] * 0.036 - p[1] * 0.017).cos();
    let x = ((z - 0.28) / 0.42).clamp(0., 1.);
    x * x * (3. - 2. * x)
}
impl Mesh {
    fn bridge(&mut self, starts: &[V], max_span: f32, f: f32, hepatic: bool) {
        if f <= 0. {
            return;
        }
        for (i, &p) in starts.iter().enumerate() {
            if i > 0 && noise(i + 91) > f.sqrt() {
                continue;
            }
            let Some(&q) = starts[..i]
                .iter()
                .min_by(|&&a, &&b| norm(sub(a, p)).total_cmp(&norm(sub(b, p))))
            else {
                continue;
            };
            let v = sub(q, p);
            if norm(v) > max_span {
                continue;
            }
            let b = basis(v);
            let center = add(mul(add(p, q), 0.5), mul(b[1], 3.5));
            for j in 0..count(f, 6.) {
                let offset = mul(b[2], (j as f32 - 2.) * 1.45);
                let mid = add(add(center, offset), mul(b[1], noise(i * 37 + j) * 2.2));
                let color = if j % 2 == 0 { 0xffedc7 } else { 0xe7dbc5 };
                let w = 0.64 + 0.88 * f;
                self.rod(add(p, offset), mid, w, color);
                self.rod(mid, add(q, offset), w, color);
            }
            self.mark(if hepatic {
                "bridging_septa"
            } else {
                "interstitial_collagen"
            });
            if hepatic {
                self.shape(center, b[0], [8.5, 3.2, 2.8], 0xcb8466);
                self.shape(add(center, mul(b[1], 1.4)), b[0], [4.6, 2.0, 1.8], 0x683057);
                for k in 0..4 {
                    self.rod(center, add(center, mul(sphere(k, 4), 9.)), 0.72, 0xe99e66);
                }
                self.mark("activated_stellate");
            }
        }
    }
    fn chronic(&mut self, r: Response, s: &Sites) {
        if r.burden > 0. {
            return;
        }
        if r.fat > 0. {
            // Deposits use the plate pick centres. Limit their size to the
            // scale of a single cell; no lipid is seeded from vessel picks.
            for (i, &p) in spaced(&s.hepatocytes, 14., 92).iter().enumerate() {
                if noise(i + 73) > r.fat {
                    continue;
                }
                let size = 2.2 + 3.3 * noise(i + 53) * r.fat.sqrt();
                self.ball(p, size, 0xffbf36);
                self.ball(add(p, mul(sphere(i, 92), size + 1.2)), 1.45, 0xffdc64);
                self.mark("lipid_droplets");
            }
        }
        if r.fibrosis > 0. {
            self.bridge(&spaced(&s.sinusoids, 27., 35), 68., r.fibrosis, true);
        }
        if r.interstitial > 0. {
            self.bridge(&spaced(&s.tubules, 18., 50), 36., r.interstitial, false);
        }
        if r.sclerosis > 0. {
            // Use the generated visceral epithelium's attachment sites.
            // Local hyaline deposits coalesce between adjacent injured
            // loops. They follow the same slice as the podocytes.
            let feet = spaced(&s.podocytes, 12., 240);
            for (i, &p) in feet.iter().enumerate() {
                let level = r.sclerosis * renal_patch(p);
                if level <= 0. || noise(i + 19) > level.sqrt() {
                    continue;
                }
                let Some(&q) = feet[..i]
                    .iter()
                    .filter(|&&q| norm(sub(p, q)) > 1. && renal_patch(q) > 0.2)
                    .min_by(|&&a, &&b| norm(sub(a, p)).total_cmp(&norm(sub(b, p))))
                else {
                    continue;
                };
                let v = sub(q, p);
                if norm(v) > 27. {
                    continue;
                }
                let half = norm(v) * 0.5;
                let center = add(p, mul(v, 0.5));
                let width = 2.0 + level * 5.1;
                self.shape(
                    center,
                    v,
                    [half + 2.0, width, width * 0.8],
                    if i % 2 == 0 { 0xffddaf } else { 0xf4c5a3 },
                );
                let lateral = basis(v)[1];
                for sign in [-1., 1.] {
                    self.shape(
                        add(center, mul(lateral, sign * width * 0.74)),
                        v,
                        [half * 1.12, 1.05, 1.25],
                        0xfff1cc,
                    );
                }
                self.mark("hyaline_bridges");
            }
            let tufts = spaced(&s.glomerular, 13., 60);
            for (i, &p) in tufts.iter().enumerate() {
                if noise(i + 35) > r.sclerosis * renal_patch(p) {
                    continue;
                }
                let Some(&q) = tufts
                    .iter()
                    .filter(|&&q| norm(sub(p, q)) > 1.)
                    .min_by(|&&a, &&b| norm(sub(a, p)).total_cmp(&norm(sub(b, p))))
                else {
                    continue;
                };
                if norm(sub(q, p)) > 28. {
                    continue;
                }
                // Expanded matrix between neighbouring loop samples.
                let mid = mul(add(p, q), 0.5);
                self.shape(
                    mid,
                    sub(q, p),
                    [7.1, 3.4 + 3.0 * r.sclerosis, 4.8],
                    0xffdbb0,
                );
                for j in 0..4 {
                    let off = mul(sphere(j, 4), 2.5);
                    self.rod(add(mid, off), add(mid, mul(off, 2.4)), 1.15, 0xffe2c5);
                }
                self.mark("mesangial_matrix");
            }
        }
        if r.gliosis + r.microglia <= 0. {
            return;
        }
        // A small patch may contain processes but no astrocyte soma.
        let mut seed = s.glia.clone();
        if seed.len() < 5 {
            seed.extend_from_slice(&s.neural)
        }
        let anchors = spaced(&seed, 23., 40);
        for (i, &p) in anchors.iter().enumerate() {
            if r.gliosis > 0. && noise(33 + i) <= r.gliosis.sqrt() {
                self.cell(p, 6.3, 0x56c4b0, 0x485494);
                let n = 6 + count(r.gliosis, 12.);
                for j in 0..n {
                    let d = sphere(j, n);
                    let knee = add(p, mul(d, 10. + 6. * noise(31 * i + j)));
                    self.rod(p, knee, 1.25 + r.gliosis, 0x57cdb8);
                    for sign in [-1., 1.] {
                        let tip = add(add(knee, mul(d, 9.)), mul(basis(d)[1], sign * 5.));
                        self.rod(knee, tip, 0.65 + r.gliosis, 0x94e6c7);
                    }
                }
                self.mark("reactive_astrocytes");
            }
            if i < count(r.microglia, 24.) {
                let center = add(p, mul(sphere(i, anchors.len()), 10.));
                self.cell(center, 3.5 + 3.0 * r.microglia, 0xf6a446, 0x733965);
                // Activation gives a larger body with retracted processes.
                for j in 0..6 {
                    let d = sphere(j, 6);
                    let q = add(center, mul(d, 14. - 6. * r.microglia));
                    self.rod(center, q, 0.95, 0xdb8939);
                    if r.microglia < 0.65 {
                        for sign in [-1., 1.] {
                            self.rod(
                                q,
                                add(add(q, mul(d, 5.)), mul(basis(d)[2], sign * 3.)),
                                0.5,
                                0xf9bf56,
                            );
                        }
                    }
                }
                self.mark("activated_microglia");
            }
        }
    }
}

// Fixed material sites, independent of camera, playback order or the number
// of active cells. A pair reserves two adjacent lattice sites for a lineage.
#[derive(Clone, Copy)]
struct Site {
    point: V,
    seed: usize,
    founder: usize,
}
impl Site {
    // A stable threshold, shared by mother and daughter, also gates CD8
    // contact. The realised proportion can vary in a finite section.
    fn escaped(self, r: Response) -> bool {
        r.immune_escape == 1. || noise(self.founder + 47623) < r.immune_escape
    }
}

// Favour a nearby sampled vessel outside the nest, within the outward
// cone of this cell. No vessel witness means radial movement only.
fn invasive_axis(p: V, beds: &[V], radius: f32, reach: f32) -> (V, bool) {
    let radial = unit(p);
    let mut best = None;
    let mut distance = f32::INFINITY;
    for &q in beds {
        let v = sub(q, p);
        let d2 = dot(v, v);
        let forward = dot(v, radial);
        if d2 < distance
            // Leave the leading tip short of the selected endothelial
            // landmark. This is movement towards a vessel, not entry.
            && d2 > (reach + 7.).powi(2)
            && dot(q, q) > radius * radius
            && forward > 0.
            && forward * forward > 0.32 * d2
        {
            distance = d2;
            best = Some(unit(v));
        }
    }
    (best.unwrap_or(radial), best.is_some())
}

// Spatially coherent display sectors. The simulator supplies a scalar
// diversity index, not a reconstruction of a measured lineage tree.
fn lineage(p: V) -> usize {
    let mut best = (f32::NEG_INFINITY, 0);
    for i in 0..6 {
        let d = dot(p, sphere(i, 6));
        if d > best.0 {
            best = (d, i);
        }
    }
    best.1
}
fn ramp(t: f32) -> f32 {
    let t = t.clamp(0., 1.);
    t * t * (3. - 2. * t)
}
fn tint(a: u32, b: u32, t: f32) -> u32 {
    let channel = |i: u32| {
        let u = ((a >> i) & 255) as f32;
        let v = ((b >> i) & 255) as f32;
        ((u + t * (v - u)).round() as u32) << i
    };
    channel(16) | channel(8) | channel(0)
}

const T_CELLS: usize = 22;
struct Colony {
    pairs: Vec<[Site; 2]>,
    targets: [Site; T_CELLS],
}
fn colony() -> &'static Colony {
    static SITES: std::sync::OnceLock<Colony> = std::sync::OnceLock::new();
    SITES.get_or_init(|| {
        let frame = basis([0.34, 0.65, 0.68]);
        let site = |x: i32, y: i32, z: i32| {
            let seed = ((x + 7) * 225 + (y + 7) * 15 + z + 7) as usize;
            let lattice = std::array::from_fn(|j| {
                [x, y, z][j] as f32 * 9.2 + (noise(3900 + seed * 7 + j) - 0.5) * 2.2
            });
            let mut p = along(frame, lattice);
            p[0] += 2.3 * (p[2] * 0.09 + p[1] * 0.03).sin();
            p[1] += 1.9 * (p[0] * 0.08 - p[2] * 0.05).sin();
            Site {
                point: p,
                seed,
                founder: seed,
            }
        };
        let mut pairs = Vec::new();
        for x in (-6..=6).step_by(2) {
            for y in -6..=6 {
                for z in -6..=6 {
                    if (y + z) & 1 != 0 {
                        continue;
                    }
                    let dy = if (x / 2 + z) & 1 == 0 { 1 } else { -1 };
                    let a = site(x, y, z);
                    let b = site(x + 1, y + dy, z);
                    let mut pair = if norm(a.point) < norm(b.point) {
                        [a, b]
                    } else {
                        [b, a]
                    };
                    if noise(1471 + pair[0].seed) < 0.90 {
                        pair[1].founder = pair[0].seed;
                    }
                    if norm(pair[0].point) < 60. {
                        pairs.push(pair);
                    }
                }
            }
        }
        // Reserve separate, reproducible contacts before varying any profile.
        let mut targets = [pairs[0][0]; T_CELLS];
        for i in 0..T_CELLS {
            let [x, y, z] = sphere(i * 13 % T_CELLS, T_CELLS);
            let desired = mul(unit([x, y, z * z.abs()]), 18. + 8. * noise(i + 221));
            let mut best = f32::INFINITY;
            for s in pairs.iter().flatten() {
                let d = norm(sub(desired, s.point));
                if d < best
                    && (14.0..=30.).contains(&norm(s.point))
                    && targets[..i]
                        .iter()
                        .all(|t| norm(sub(t.point, s.point)) > 12.)
                {
                    targets[i] = *s;
                    best = d;
                }
            }
        }
        Colony { pairs, targets }
    })
}

struct Contact {
    target: usize,
    maturity: f32,
    centre: V,
    radius: f32,
    attack: f32,
    shrink: f32,
}

impl Mesh {
    fn tumour(&mut self, r: Response, radius: f32, beds: &[V]) {
        if r.burden > 0. {
            let sites = colony();
            let front = 0.84 * radius;
            let access = r.cd8 * (1. - r.caf * r.stiff * (1. - r.cd8));
            let mut contacts = Vec::with_capacity(T_CELLS);
            let recruitment = r.burden.max(r.caf).sqrt() * T_CELLS as f32;
            for (i, target) in sites.targets.iter().enumerate() {
                let size = ramp(recruitment - i as f32);
                if size < 0.001 {
                    continue;
                }
                let p = target.point;
                let radial = unit(p);
                let tangent = basis(radial)[1];
                let t = 6.2831855 * (noise(i + 59) + r.phase + r.burden);
                let rim_dir = unit(add(radial, mul(tangent, 0.10 * t.sin())));
                let rim = mul(rim_dir, radius + 9.);
                let ready = ramp((front - norm(p) - 2.) / 6.);
                let entry = ramp((access - 0.15) / 0.56) * ready;
                // CD8 access is an illustrative gate. A contact is shown
                // only after docking to a mature target, never at a distance.
                let escaped = target.escaped(r);
                let opportunity = ramp((access - 0.71) / 0.12)
                    * ramp(2. * size - 1.)
                    * ramp((front - norm(p) - 8.) / 2.);
                let attack = if escaped { 0. } else { opportunity };
                let shrink = attack * (0.24 + 0.22 * ramp(r.phase + noise(735 + i) * 0.64));
                let tr = 7.15 * (1. - shrink);
                let cr = 6.1 * size;
                // Loss of recognition does not prevent entry. A passing
                // cell leaves a gap instead of docking or inducing blebs.
                let dock = if escaped {
                    if opportunity > 0. {
                        self.mark("cd8_bypasses");
                    }
                    add(
                        add(p, mul(radial, tr + cr + 3.)),
                        mul(tangent, 6. * t.sin()),
                    )
                } else {
                    add(p, mul(radial, tr + cr))
                };
                let c = add(rim, mul(sub(dock, rim), entry));
                self.ball(c, cr, 0x1cfaff);
                self.ball(add(c, mul(radial, cr * 0.34)), 0.62 * cr, 0x004982);
                self.mark(if norm(c) >= radius {
                    "cd8_outer"
                } else {
                    "cd8_inner"
                });
                if attack > 0. {
                    let patch = add(p, mul(radial, tr));
                    self.shape(
                        patch,
                        radial,
                        [1.2 * attack, 3.9 * attack, 3.9 * attack],
                        0xdeffff,
                    );
                    for k in -1..=1 {
                        let g = add(
                            add(patch, mul(radial, 1.9 * size)),
                            mul(tangent, k as f32 * 1.8 * size),
                        );
                        self.ball(g, 0.85 * attack, 0xfffe98);
                    }
                    self.mark("immune_synapses");
                }
                contacts.push(Contact {
                    target: target.seed,
                    maturity: ready * ramp((access - 0.28) / 0.38) * ramp(size * 2.),
                    centre: c,
                    radius: cr,
                    attack,
                    shrink,
                });
            }

            let hypoxia = ramp((r.burden - 0.52) / 0.36) * (1. - ramp((r.density - 0.16) / 0.54));
            for &[a, b] in &sites.pairs {
                let depth = front - norm(a.point);
                if depth < -2. {
                    continue;
                }
                let grow = |d: f32| ramp((d + 2.) / (0.22 * front + 2.));
                let a_scale = grow(depth);
                let depth_b = front - norm(b.point);
                // A possible future T-cell target can still divide. At high
                // access, let that lineage mature before physical docking.
                let pair = noise(1471 + a.seed) < 0.90;
                let split = if pair {
                    let lag = 0.15 * noise(a.seed + 17);
                    let division = ramp((depth_b + 3.) / 12. + 0.72 * r.phase - lag);
                    let mature = contacts
                        .iter()
                        .filter(|c| c.target == a.seed || c.target == b.seed)
                        .map(|c| c.maturity)
                        .fold(0f32, f32::max);
                    (division + (1. - division) * mature) * ramp((depth + 2.) / 6.)
                } else {
                    0.
                };
                let delta = sub(b.point, a.point);
                let axis = unit(delta);
                let drift = if pair { 0.18 * (1. - split) } else { 0. };
                let mother = add(a.point, mul(delta, drift));
                let lead = add(mother, mul(delta, split));
                let furrow = 4. * split * (1. - split);
                let daughter = ramp(split * 3.);
                // Partition the visible mass during cleavage. Afterwards
                // both daughters expand into their own lattice sites.
                let portion = (1. + daughter.powi(3)).cbrt().recip();
                let size = portion + (1. - portion) * ramp((split - 0.68) / 0.32);
                let mut sizes = [0.; 2];
                for (j, s) in [a, b].into_iter().enumerate() {
                    let p = if j == 0 {
                        mother
                    } else if pair {
                        lead
                    } else {
                        s.point
                    };
                    let mut scale = if j == 0 {
                        a_scale
                    } else if pair {
                        a_scale * daughter
                    } else {
                        grow(depth_b)
                    };
                    let mut shrink = 0.;
                    let mut death = 0.;
                    for c in &contacts {
                        if c.target == s.seed {
                            shrink = c.shrink;
                            death = c.attack;
                        } else {
                            let room = ramp((norm(sub(c.centre, p)) - c.radius - 1.4) / 5.);
                            scale *= 1. - ramp(c.radius / 3.) * (1. - room);
                        }
                    }
                    if scale < 0.001 {
                        continue;
                    }
                    let loss = hypoxia * ramp((0.62 - norm(p) / front) / 0.33);
                    let seed = s.founder;
                    let resistant = ramp((r.resistant * 1.07 - noise(9001 + seed)) / 0.07);
                    let pink = [0xec3972, 0xcb376f, 0xb52b76, 0xe13d8d][seed % 4];
                    let mut body = pink;
                    if r.diversity > 0. {
                        let k = lineage(if pair { a.point } else { s.point });
                        let family =
                            [0xff4068, 0xffaa34, 0x54c48c, 0x4777de, 0xfa6748, 0xdb46ae][k];
                        body = tint(pink, family, r.diversity);
                        self.mark(
                            [
                                "lineage_a",
                                "lineage_b",
                                "lineage_c",
                                "lineage_d",
                                "lineage_e",
                                "lineage_f",
                            ][k],
                        );
                    }
                    let escape = s.escaped(r);
                    let (cyto, nuclear) = if escape {
                        self.mark("escape_cells");
                        (tint(0xe3dff7, 0xa4a0bc, loss), 0x8074ab)
                    } else {
                        (
                            tint(tint(body, 0x7829cb, resistant), 0x58273d, loss),
                            tint(tint(0x510e46, 0x280948, resistant), 0x280f27, loss),
                        )
                    };
                    let rad = 7.15 * scale * size * (1. - shrink);
                    sizes[j] = rad;
                    // Only a developed cell at the invasive front can
                    // separate. Do not stretch cleavage bridges or move
                    // a target out from under a committed synapse.
                    let eligible = r.emt > 0.
                        && norm(p) > 0.73 * front
                        && rad > 3.
                        && (!pair || furrow <= 0.05)
                        && !contacts
                            .iter()
                            .any(|c| c.target == s.seed && c.maturity > 0.);
                    if eligible {
                        self.mark("invasive_front_candidates");
                    }
                    let spindle = eligible && (r.emt == 1. || noise(29013 + s.seed) < r.emt);
                    let mut cell_axis = axis;
                    let mut centre = p;
                    if spindle {
                        let elongation = 1.85 + 0.38 * noise(7100 + s.seed);
                        let width = rad / elongation.sqrt();
                        let separation = rad * (1.65 + noise(s.seed + 215));
                        let (dir, guided) =
                            invasive_axis(p, beds, radius, separation + rad * elongation);
                        cell_axis = dir;
                        centre = add(p, mul(dir, separation));
                        self.shape(
                            centre,
                            dir,
                            [rad * elongation, width, width],
                            tint(
                                cyto,
                                0xff883d,
                                if escape || resistant > 0.5 { 0. } else { 0.82 },
                            ),
                        );
                        if guided {
                            self.mark("emt_vessel_directed");
                        }
                        self.mark("emt_cells");
                    } else if pair {
                        let pinch = 1. - 0.12 * furrow;
                        self.shape(
                            p,
                            axis,
                            [rad * pinch, rad * (1. - 0.10 * furrow), rad],
                            cyto,
                        );
                    } else {
                        self.ball(p, rad, cyto);
                    }
                    let n = add(
                        centre,
                        mul(cell_axis, if j == 0 { -0.20 * rad } else { 0.2 * rad }),
                    );
                    let nr = if spindle {
                        [1.04 * rad, 0.4 * rad, 0.4 * rad]
                    } else {
                        [0.61 * rad, 0.67 * rad, 0.60 * rad]
                    };
                    self.shape(n, cell_axis, nr, nuclear);
                    self.ball(
                        add(n, mul(cell_axis, 0.27 * rad)),
                        rad * (0.16 + 0.17 * resistant),
                        tint(
                            if escape { 0xd3d1ff } else { 0xfd85ae },
                            0xffc330,
                            resistant,
                        ),
                    );
                    if resistant > 0.5 {
                        self.mark("resistant_cells");
                    }
                    if loss > 0.25 {
                        self.mark("poorly_supplied_core");
                    }
                    if death > 0. {
                        for k in 0..7 {
                            let d = sphere(k, 7);
                            if d[0] * p[0] + d[1] * p[1] + d[2] * p[2] <= 0. {
                                self.ball(add(p, mul(d, rad)), death * 1.65, cyto);
                            }
                        }
                        self.mark("apoptotic_targets");
                    }
                    self.mark("colony_cells");
                }
                if pair && sizes[0].min(sizes[1]) > 1. && furrow > 0.05 {
                    let mid = mul(add(mother, lead), 0.5);
                    let half = 0.5 * norm(delta) * split;
                    // Spindle midzone and the constricting bridge between
                    // segregating nuclei. Fade both ends of the event.
                    let strength = furrow * ramp(sizes[0].min(sizes[1]) / 3.);
                    self.shape(
                        mid,
                        axis,
                        [half * 0.80, 1.25 * strength, 1.25 * strength],
                        0xffdf97,
                    );
                    self.shape(
                        mid,
                        axis,
                        [0.78 * strength, 2.9 * strength, 2.9 * strength],
                        0xff8553,
                    );
                    self.mark("cytokinesis_pairs");
                }
            }
        }
        self.matrix(r, radius);
    }

    fn matrix(&mut self, r: Response, radius: f32) {
        // Stable attachment points. Each spindle deposits a bundle from
        // its centre. Fibre length, width and cross-links grow separately.
        const N: usize = 184;
        let activation = r.caf * r.stiff;
        let mut anchors = Vec::new();
        for i in 0..N {
            let growth = ramp((r.caf * N as f32 - i as f32) / 4.);
            if growth < 0.001 {
                break;
            }
            let normal = sphere(i * 71 % N, N);
            let b = basis(normal);
            let (sn, cs) = (noise(491 + i) * 6.2831855).sin_cos();
            let tangent = add(mul(b[1], sn), mul(b[2], cs));
            let distance = radius * (0.92 + 0.10 * noise(i + 801));
            let pt = |j: usize| {
                let t = (j as f32 - 2.) * (0.105 + 0.12 * r.caf) * growth;
                mul(
                    add(mul(normal, t.cos()), mul(tangent, t.sin())),
                    distance + (1. - r.stiff) * 2.2 * (6. * t + i as f32).sin(),
                )
            };
            let width = (0.64 + 1.24 * activation + 0.36 * r.caf) * growth;
            let col = if i % 3 == 0 { 0xe7d9ae } else { 0xffbf53 };
            for j in 0..4 {
                self.rod(pt(j), pt(j + 1), width, col);
                if j > 0 {
                    self.ball(pt(j), width * 0.91, col);
                }
            }
            self.mark("collagen_bundles");
            let anchor = pt(2);
            if i % 4 == 0 {
                self.shape(anchor, tangent, mul([15., 3.8, 3.4], growth), 0xea6939);
                self.shape(
                    add(anchor, mul(normal, growth)),
                    tangent,
                    mul([6., 2.2, 2.], growth),
                    0x742945,
                );
                self.mark("myofibroblasts");
            }
            let link = ramp((activation - noise(417 + i) * 0.85) / 0.14) * growth;
            if link > 0.01 {
                if let Some(&q) = anchors
                    .iter()
                    .min_by(|&&a, &&b| norm(sub(a, anchor)).total_cmp(&norm(sub(b, anchor))))
                {
                    if norm(sub(q, anchor)) < radius * 0.5 {
                        self.rod(anchor, q, 1.25 * link, 0xffefc2);
                        self.mark("matrix_crosslinks");
                    }
                }
            }
            anchors.push(anchor);
        }
    }

    fn injury(&mut self, r: Response, s: &Sites) {
        self.contusion(r,s);
        if r.fracture>0. && r.injury.bridge.is_some() {self.repair_section(r);}
        let severity = if r.injury.bridge.is_some() {0.} else {r.fracture.max(r.wound)};
        if severity > 0. {
            let bone = r.fracture > 0.;
            // Local schematic fracture/wound plane. Offset the bone
            // marker into the lamellae away from a central canal. Neither
            // marker cuts the source mesh or predicts mechanical failure.
            let frame = basis(if bone {
                [1., 0.14, 0.08]
            } else {
                [0.82, 0.45, 0.07]
            });
            let extent = if bone { 74. } else { 110. };
            let width = if bone {3.2*severity.sqrt()} else {r.open_width_um().max(0.65)};
            let line = |y: f32, z: f32, x: f32| {
                let shift = if bone {
                    46. + 5.2 * (y * 0.14 + z * 0.09).sin() + 2.6 * (y * 0.31 - z * 0.17).sin()
                } else {
                    2.8 * (y * 0.055 + z * 0.02).sin()
                };
                along(frame, [x + shift, y, z])
            };
            // Overlapping plates form the two-dimensional fissure in
            // material space. Fibres bridge its margins at oblique angles.
            for j in -9..=9 {
                for k in -9..=9 {
                    let pitch=if bone {8.} else {12.};
                    let (y,z)=(j as f32*pitch,k as f32*pitch);
                    let dist = (y * y + z * z).sqrt() / extent;
                    if dist > 1. {
                        continue;
                    }
                    let i = ((j + 9) * 19 + k + 9) as usize;
                    let w = width * (1. - 0.52 * dist.powi(4));
                    self.shape(
                        line(y, z, 0.),
                        frame[0],
                        [w, 10., 10.],
                        if bone { 0x53293a } else { 0x972341 },
                    );
                    self.mark(if bone {
                        "cortical_cleft"
                    } else {
                        "incision_bed"
                    });
                    for side in [-1., 1.] {
                        let seed = i * 31 + if side < 0. { 520 } else { 12 };
                        if noise(seed) > severity {
                            continue;
                        }
                        let x = side * (w + 1.8 + noise(seed + 1) * 10.);
                        let a = line(y, z, x);
                        let b = line(
                            y + 15. * (noise(seed + 2) - 0.5),
                            z + 14. * (noise(seed + 3) - 0.5),
                            side * (w + 3. + noise(seed + 4) * 9.),
                        );
                        if bone {
                            self.rod(
                                a,
                                b,
                                1.8 + noise(seed + 5),
                                if i % 2 == 0 { 0xffdc84 } else { 0xd99757 },
                            );
                            if noise(seed + 6) < 0.19 {
                                self.cell(a, 3.2, 0xe48d5b, 0x82455c);
                            }
                            self.mark("woven_callus");
                        } else {
                            self.rod(a, b, 1.4, 0xffab98);
                            if noise(seed + 6) < 0.32 {
                                self.cell(a, 4., 0xc5e3ef, 0x644298);
                            }
                            self.mark("repair_matrix");
                        }
                    }
                }
            }
        }
        if r.collapse > 0. && !s.septa.is_empty() {
            // Reconstruct an apposed local patch from the sampled septa.
            // Retain the middle-plane component, compress the independent
            // through-plane component progressively on either side.
            let normal = unit([0.35, 0.86, 0.23]);
            let scale = 1. - 0.89 * r.collapse;
            let compress = |p: V| {
                let q = p[0] * normal[0] + p[1] * normal[1] + p[2] * normal[2];
                add(p, mul(normal, (scale - 1.) * q))
            };
            for p in spaced(&s.septa, 13., 180) {
                if norm(p) > 119. {
                    continue;
                }
                let q = compress(p);
                let width = r.collapse.sqrt();
                self.shape(q, normal, [2.2 * width, 17. * width, 12. * width], 0xd2788a);
                self.mark("apposed_septum");
            }
            let capillaries = spaced(&s.capillaries, 12., 150);
            for (i, &p) in capillaries.iter().enumerate() {
                if norm(p) > 114. {
                    continue;
                }
                let q = compress(p);
                // Join nearby profiles within the folded patch only.
                // No new flow edge or simulated perfusion is implied.
                if let Some(&b) = capillaries[..i]
                    .iter()
                    .filter(|&&b| norm(b) <= 114. && norm(sub(p, b)) < 32.)
                    .min_by(|&&a, &&b| norm(sub(p, a)).total_cmp(&norm(sub(p, b))))
                {
                    self.rod(q, compress(b), 2.3, 0xc63647);
                }
                self.shape(q, normal, [1.6, 5.1, 3.3], 0xb32341);
                self.mark("compressed_capillary_profile");
            }
        }
    }
}

fn build(
    r: Response,
    axis: V,
    airway: bool,
    sites: &[V],
    vessel: Option<V>,
    beds: &[V],
    coarse: bool,
) -> (Mesh, f32) {
    let mut m = Mesh::default();
    let basis = basis(axis);
    let radius = if r.scar > 0. {
        (48. + 28. * r.scar) * if coarse { 2.55 } else { 1. }
    } else if r.burden > 0. {
        // Dimensionless burden supplies a relative volume, not a tumour measurement.
        65. * r.burden.cbrt()
    } else {
        31. + 34. * r.caf
    };
    let active = r.caf + r.burden > 0.;
    if r.scar > 0. {
        let n = count(r.scar, if coarse { 220. } else { 92. });
        for j in 0..n {
            let u = noise(23 + j);
            let angle = j as f32 * 2.399963;
            let (s, c) = angle.sin_cos();
            let d = radius * u.sqrt() * (0.77 + 0.18 * (angle * 3.).sin() + 0.12 * noise(j + 73));
            let center = along(basis, [(noise(41 + j) - 0.5) * radius, d * c, d * s]);
            let fibre = unit(add(axis, mul(basis[1], (u - 0.5) * 0.4)));
            let half = radius * (0.85 + 0.34 * noise(j + 58));
            let tint = if j % 2 == 0 { 0xffeacd } else { 0xecc8b2 };
            let mut prev = add(center, mul(fibre, -half));
            for k in 1..=5 {
                let wobble = (1. - 0.8 * r.stiff) * 1.8 * ((j + k) as f32 * 1.75).sin();
                let p = add(
                    add(center, mul(fibre, (k as f32 * 0.4 - 1.) * half)),
                    mul(basis[2], wobble),
                );
                m.rod(
                    prev,
                    p,
                    if coarse {
                        2.9 + 1.7 * u
                    } else {
                        1.3 + 0.85 * u
                    },
                    tint,
                );
                prev = p;
            }
            m.mark("collagen_bundles");
            if j % 5 == 0 {
                m.shape(center, fibre, [16., 3.8, 3.2], 0xd37090);
                m.shape(add(center, [0., 0., 1.9]), fibre, [6.5, 2.6, 2.2], 0x703569);
                m.mark("myofibroblasts");
            }
        }
    }
    if active {
        m.tumour(r, radius, beds);
        if let Some(origin) = vessel {
            for i in 0..count(r.density * r.leak, 6.) {
                let growth = ramp(6. * r.density * r.leak - i as f32);
                if growth < 0.00001 {
                    continue;
                }
                let to = mul(sphere(i, 6), radius * (0.72 - 0.42 * r.density));
                let mut prev = origin;
                for k in 1..=9 {
                    let u = growth * k as f32 / 9.;
                    let p = add(
                        add(mul(origin, 1. - u), mul(to, u)),
                        mul(basis[2], 5. * (u * 7. + i as f32).sin() * u),
                    );
                    m.rod(prev, p, growth * (4. - 1.9 * u), 0xcf243d);
                    if k == 6 {
                        let end = add(p, mul(sphere((i + 1) % 6, 6), growth * 11.));
                        m.rod(p, end, growth * 1.8, 0xee4454);
                        m.ball(end, growth * 2.1, 0xee4454);
                        m.ball(add(p, mul([4., -3., 1.], growth)), growth * 1.85, 0xfe9f84);
                    }
                    prev = p;
                }
                m.ball(prev, growth * 2.2, 0xec4056);
                m.mark("sprouts");
            }
        }
    }
    for i in 0..count(r.neut.max(0.45 * r.pigment), 20.) {
        let c = if r.pigment > 0. && !sites.is_empty() {
            sites[(i * 11 + 2) % sites.len()]
        } else {
            mul(sphere(i, 20), radius * 0.67)
        };
        m.ball(c, 5.3, 0xb0ebef);
        for j in 0..3 {
            m.ball(add(c, mul(sphere(j, 3), 3.)), 2.5, 0x613d92);
        }
        m.mark("neutrophils");
    }
    if !airway {
        for i in
            0..count(r.mac.max(r.pigment), 17.).min(if r.pigment > 0. { sites.len() } else { 17 })
        {
            let c = if r.pigment > 0. {
                sites[i]
            } else {
                mul(sphere(i, 17), radius * 0.54)
            };
            m.cell(
                c,
                9.,
                if r.pigment > 0. { 0x826351 } else { 0xe69963 },
                0x632f50,
            );
            for k in 0..count(r.pigment, 17.) {
                m.ball(add(c, mul(sphere(k, 17), 8.2)), 2., 0x191722);
            }
            m.mark("macrophages");
        }
    } else {
        for (i, &p) in sites.iter().take(count(r.mucus, 48.)).enumerate() {
            m.ball(
                p,
                2.1 + 2.3 * noise(i + 7),
                if i % 2 == 0 { 0xf7ac38 } else { 0xfed673 },
            );
            m.mark("mucus");
        }
    }
    (m, radius)
}

impl Sites {
    pub fn lumen_anchor(&self) -> Option<V> {
        self.intima
            .iter()
            .copied()
            .min_by(|a, b| norm(*a).total_cmp(&norm(*b)))
    }
}

impl Mesh {
    // Schematic subendothelial dome aligned to increasing wall depth. Core
    // size follows burden. Instability independently thins the overlying cap.
    fn plaque(&mut self, r: Response, s: &Sites) {
        let (Some(p), Some(n)) = (s.lumen_anchor(), s.lumen) else {
            return;
        };
        if r.plaque <= 0. {
            return;
        }
        let frame = basis(n);
        let reach = 80. * r.plaque.sqrt();
        let height = 60. * r.plaque.sqrt();
        let cap = (2.0 + 10. * (1. - r.instability)) * r.plaque.sqrt();
        let at = |x: f32, y: f32, z: f32| add(p, along(frame, [z, x, y]));
        // A single eccentric lens. Keep its deep pole just inside the
        // intima; the shoulders taper onto the undisturbed arterial wall.
        let c = at(0., 0., height * 0.38);
        self.shape(
            c,
            n,
            [height * 0.62 + cap, reach + cap, reach + cap],
            0xffebca,
        );
        self.shape(c, n, [height * 0.62, reach, reach], 0xd7953e);
        // Small lipid vacuoles, dark debris and pale cholesterol clefts.
        for i in 0..count(r.plaque, 226.) {
            let d = sphere(i, 226);
            let q = at(reach * d[0], reach * d[1], height * 0.62 * d[2]);
            let point = add(c, mul(sub(q, p), noise(250 + i).cbrt() * 0.92));
            if i % 4 == 0 {
                self.shape(point, sphere(i % 29, 29), [7.5, 0.72, 1.4], 0xffedac);
            } else {
                self.ball(
                    point,
                    1.5 + noise(i) * 3.,
                    if i % 3 == 0 { 0x8d4932 } else { 0xebc263 },
                );
            }
        }
        self.mark("lipid_core");
        // Shoulder macrophages with vacuolated cytoplasm.
        let cells = count(r.plaque, 58.);
        for i in 0..cells {
            let (a, b) = (i as f32 * 2.399963).sin_cos();
            let rr = 0.62 + noise(i + 17) * 0.37;
            let centre = at(
                reach * rr * a,
                reach * rr * b,
                height * (0.38 + 0.55 * (1. - rr * rr).sqrt() * (noise(i + 91) * 2. - 1.)),
            );
            let radius = reach.min(7.8);
            self.cell(centre, radius, 0xffc26a, 0x823359);
            for j in 0..9 {
                self.ball(
                    add(centre, mul(sphere(j, 9), radius * 0.88)),
                    radius * 0.28,
                    0xffecab,
                );
            }
            self.mark("foam_cells");
        }
        // Thin overlapping tangential lamellae on the luminal hemisphere.
        for j in -9..=9 {
            let y = j as f32 / 10.;
            let span = (1. - y * y).sqrt();
            let point = |i: usize| {
                let (a, b) = (i as f32 * std::f32::consts::PI / 16.).sin_cos();
                at(
                    (reach + cap * 0.5) * b * span,
                    (reach + cap * 0.5) * y,
                    height * 0.38 + (height * 0.62 + cap * 0.5) * a * span,
                )
            };
            for i in 0..16 {
                let u = point(i);
                let v = point(i + 1);
                self.rod(
                    u,
                    v,
                    cap * 0.55,
                    if j % 2 == 0 { 0xffe7ce } else { 0xebb8a0 },
                );
            }
            self.mark("cap_lamellae");
        }
    }

    fn ards(&mut self, r: Response, s: &Sites) {
        let drive = r.edema.max(r.shunt);
        if drive <= 0. || s.septa.is_empty() {
            return;
        }
        // Estimate inscribed air spaces from native leaflet and capillary
        // samples. Never remove septa or expand neighbouring sacs.
        let clearance = |p: V| {
            s.septa
                .iter()
                .chain(&s.capillaries)
                .fold(90_f32, |d, &q| d.min(norm(sub(p, q))))
        };
        let mut pockets: Vec<(V, f32)> = Vec::new();
        let mut candidates: Vec<_> = (0..96)
            .map(|i| {
                let p = mul(sphere(i, 96), 42. + (i % 3) as f32 * 27.);
                (p, clearance(p))
            })
            .collect();
        candidates.sort_by(|a, b| b.1.total_cmp(&a.1));
        for (p, d) in candidates {
            if d < 27. || pockets.len() >= 5 {
                break;
            }
            if pockets.iter().any(|&(q, a)| norm(sub(p, q)) < a + d) {
                continue;
            }
            pockets.push((p, d));
        }
        for (i, (p, d)) in pockets.iter().copied().enumerate() {
            if r.edema > 0. {
                self.ball(p, (d - 4.) * r.edema.sqrt(), 0xffc664);
                // Reserved overlay opacity marker. Interleaved-gradient
                // coverage shares the section's existing opaque depth pass.
                self.instances.last_mut().unwrap()[13] = -93.;
                self.mark("exudate");
            }
            let cells = count(drive, 9.);
            for j in 0..cells {
                let c = add(
                    p,
                    mul(sphere(j, cells), d * (0.44 + noise(i * 12 + j) * 0.26)),
                );
                self.ball(c, 5.8, 0xffefdb);
                for k in 0..3 {
                    self.ball(add(c, mul(sphere(k, 3), 2.6)), 2.35, 0x66326d);
                }
                self.mark("alveolar_neutrophils");
            }
        }
        // Adherent hyaline material follows local wall samples.
        for p in spaced(&s.septa, 15., count(drive, 95.)) {
            if let Some(&(q, _)) = pockets
                .iter()
                .min_by(|a, b| norm(sub(a.0, p)).total_cmp(&norm(sub(b.0, p))))
            {
                let n = unit(sub(q, p));
                self.shape(
                    add(p, mul(n, 2.)),
                    n,
                    [0.7 + 2. * drive, 11., 13.],
                    0xffb25b,
                );
                self.mark("hyaline_lining");
            }
        }
    }
}

// Centreline fitted only to sampled central-vein markers from this lobule.
// A single point is insufficient. Positions here and in Sites are µm.
fn central_line(s: &Sites) -> Option<(V, V)> {
    let p = *s
        .central
        .iter()
        .min_by(|a, b| norm(**a).total_cmp(&norm(**b)))?;
    let q = *s.central.iter().min_by(|&&a, &&b| {
        let score = |x| {
            let d = norm(sub(x, p));
            if d < 1. {
                f32::INFINITY
            } else {
                d
            }
        };
        score(a).total_cmp(&score(b))
    })?;
    let d = norm(sub(q, p));
    if !(1.0..=180.).contains(&d) {
        return None;
    }
    Some((p, unit(sub(q, p))))
}
fn to_axis(p: V, (c, axis): (V, V)) -> f32 {
    norm(cross(sub(p, c), axis))
}

impl Sites {
    // Project onto a local vascular lamina only when the existing registered
    // eye chart supports the vessel midpoint. Do not seed vertical links.
    pub fn retinal(&mut self, p: V, sec: &Value) {
        let Some(off) = sec["offset_um"].as_f64() else {
            return;
        };
        let delta = [1usize, 3, 4].map(|i| sec["bounds_um"][i].as_f64().unwrap_or(-999.) - off);
        // 36, 97 and 134 µm plexuses vs chart landmarks 36, 101 and 133.
        if delta[0].abs() > 2.5 && !(0.0..=6.0).contains(&delta[1]) && delta[2].abs() > 2.5 {
            return;
        }
        let n = std::array::from_fn(|i| sec["radial"][i].as_f64().unwrap_or(0.) as f32);
        if norm(n) > 0.99 {
            self.plexus.push((p, unit(n)))
        }
    }
}

impl Mesh {
    fn cortical(&mut self, r: Response, s: &Sites) {
        if r.amyloid <= 0. {
            return;
        }
        // Small dense cores with fibrillar halos in the neuropil. Reject
        // positions at soma or vessel sample centres; this is schematic.
        let mut occupied = Vec::new();
        for (i, p) in spaced(&s.neural, 19., 90).into_iter().enumerate() {
            if occupied.len() >= count(r.amyloid, 11.) {
                break;
            }
            let c = add(p, mul(sphere(i, 90), 21.));
            let size = 7. + (3. + noise(51 + i) * 6.) * r.amyloid.sqrt();
            if norm(c) > 123.
                || s.neural.iter().any(|&q| norm(sub(q, c)) < size + 4.)
                || s.capillaries.iter().any(|&q| norm(sub(q, c)) < size + 3.)
                || occupied.iter().any(|&q| norm(sub(q, c)) < size * 2.5)
            {
                continue;
            }
            occupied.push(c);
            self.ball(c, size * 0.62, 0x945023);
            for j in 0..32 {
                let dir = sphere(j, 32);
                let off = add(c, mul(dir, size * (0.4 + 0.22 * noise(i * 32 + j))));
                self.ball(
                    off,
                    size * (0.14 + 0.16 * noise(801 + j)),
                    if j % 2 == 1 { 0xd19236 } else { 0xb57029 },
                );
                let end = add(c, mul(dir, size * (0.88 + 0.48 * noise(801 + i * 32 + j))));
                self.rod(off, end, 0.65 + 0.55 * noise(8 + j), 0xf5be57);
                if j % 3 == 0 {
                    self.ball(end, 1.4, 0xffd985);
                }
            }
            self.mark("amyloid_plaques");
        }
    }
    fn cuff(&mut self, r: Response, s: &Sites) {
        if r.myelin <= 0. {
            return;
        }
        for (i, p) in spaced(&s.capillaries, 32., 22)
            .into_iter()
            .take(count(r.myelin, 15.))
            .enumerate()
        {
            // Recruitment around sampled capillaries, not free scatter.
            for j in 0..(2 + count(r.myelin, 4.)) {
                let o = sphere((j * 5 + i * 7) % 29, 29);
                self.cell(
                    add(p, mul(o, 9. + noise(i + j) * 3.)),
                    4.3,
                    0xbbd9f5,
                    0x433568,
                );
                self.mark("perivascular_leukocytes");
            }
        }
    }
    fn pericentral(&mut self, r: Response, s: &Sites) {
        if r.z3 <= 0. {
            return;
        }
        let Some(line) = central_line(s) else { return };
        for (i, p) in spaced(&s.hepatocytes, 11., 300).into_iter().enumerate() {
            let d = to_axis(p, line);
            if d > 157. || noise(57 + i) > r.z3 * (1. - ((d - 90.) / 67.).clamp(0., 1.)) {
                continue;
            }
            let u = sphere(i, 300);
            for j in 0..6 {
                let v = sphere(j, 6);
                self.shape(
                    add(p, mul(v, 3.5 + noise(j + i) * 3.)),
                    v,
                    [2.5, 1.6, 1.4],
                    if j % 4 == 0 { 0x854161 } else { 0xffcea5 },
                );
            }
            self.mark("necrotic_foci");
            if i % 3 == 0 {
                let c = add(p, mul(u, 5.2));
                self.ball(c, 4.8, 0xffeee4);
                for j in 0..3 {
                    self.ball(add(c, mul(sphere(j, 3), 2.8)), 2.3, 0x682a66)
                }
                self.mark("lobular_neutrophils");
            }
        }
    }
    fn retinopathy(&mut self, r: Response, s: &Sites) {
        if r.neovasc + r.dropout <= 0. {
            return;
        }
        let mut points = s.plexus.clone();
        points.sort_by(|a, b| norm(a.0).total_cmp(&norm(b.0)));
        for (i, (p, n)) in points.into_iter().take(56).enumerate() {
            let frame = basis(n);
            let phi = 6.2831855 * noise(i + 6);
            let (sn, cs) = phi.sin_cos();
            let dir = add(mul(frame[1], sn), mul(frame[2], cs));
            let side = cross(n, dir);
            // No pre-existing pericyte instances in the atlas. In disease
            // mode only, illustrate residual mural coverage at native
            // capillary samples and focal dilation at uncovered sites.
            if noise(37 + i) < r.dropout {
                let a = add(p, mul(n, -3.));
                let radius = 3.6 + 2.9 * r.dropout;
                self.ball(a, radius, 0xc13249);
                self.ball(add(a, mul(n, -radius * 0.65)), radius * 0.48, 0xff7355);
                self.mark("microaneurysms");
            } else {
                self.shape(add(p, mul(n, -3.)), dir, [4.9, 2.1, 1.9], 0x739f93);
                self.mark("residual_mural_cells");
            }
            if noise(131 + i) >= r.neovasc {
                continue;
            }
            let mut cur = p;
            let a = 2.1 + noise(11 + i) * 1.4;
            // All displacements tangent to this lamina. No random depth
            // terms or seed points in the photoreceptor layer.
            for j in 1..=13 {
                let next = add(
                    p,
                    add(
                        mul(dir, j as f32 * a),
                        mul(side, 5.0 * (j as f32 * 0.87).sin()),
                    ),
                );
                let w = 2.2 - 0.07 * j as f32;
                self.rod(cur, next, w, 0xc71d45);
                self.ball(next, w * 0.83, 0xdf2846);
                if j == 5 || j == 9 {
                    let mut q = next;
                    for k in 1..=5 {
                        let tip = add(
                            next,
                            add(
                                mul(side, k as f32 * if j == 5 { 2.3 } else { -2.3 }),
                                mul(dir, 2.0 * (k as f32).sin()),
                            ),
                        );
                        self.rod(q, tip, 1.35, 0xde2747);
                        self.ball(tip, 1., 0xe14253);
                        q = tip;
                    }
                }
                cur = next;
            }
            self.mark("retinal_sprouts");
        }
    }
}

#[derive(Default)]
pub struct Remodel {
    pub profile: Profile,
    pub layers: HashMap<usize, Layer>,
    pub visible: Vec<(usize, u32)>,
}
pub struct Layer {
    pub film_only: bool,
    pub(crate) section: Option<tier::Section>,
    pub provisional: bool,
    pub intima: Option<(V, V)>,
    pub vein: Option<(V, V)>,
    senescent_site_m: Option<[f64; 3]>,
    pub center: [f64; 3],
    pub radius: f32,
    pub response: Response,
    pub buffers: Option<(wgpu::Buffer, wgpu::Buffer, wgpu::Buffer, u32, u32)>,
    pub counts: BTreeMap<&'static str, usize>,
    pub name: String,
}
impl Layer {
    pub fn new(
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        r: Response,
        id: &str,
        center: [f64; 3],
        axis: V,
        sites: &[V],
        vessel: Option<V>,
        landmarks: &Sites,
    ) -> Self {
        let (mut mesh, radius) = build(
            r,
            axis,
            id.contains("airway"),
            sites,
            vessel,
            if landmarks.capillaries.is_empty() {
                &landmarks.sinusoids
            } else {
                &landmarks.capillaries
            },
            id.contains(".l3."),
        );
        mesh.injury(r, landmarks);
        mesh.chronic(r, landmarks);
        mesh.ards(r, landmarks);
        mesh.plaque(r, landmarks);
        mesh.cortical(r, landmarks);
        mesh.cuff(r, landmarks);
        mesh.pericentral(r, landmarks);
        mesh.retinopathy(r, landmarks);
        let senescent_site_m = mesh
            .senescence(r, id, landmarks, center, axis)
            .map(|p| std::array::from_fn(|i| center[i] + p[i] as f64 * 1e-6));
        let mut section = mesh.indicators(r, landmarks, id);
        let mut radius = if r.collapse > 0. && r.burden == 0. {
            110.
        } else {
            radius
        };
        let mut r = r;
        if landmarks.septa.is_empty() {
            r.collapse = 0.;
        }
        let mut center = center;
        let mut intima = landmarks.lumen_anchor().zip(landmarks.lumen);
        if let Some((p, n)) = intima.filter(|_| r.plaque > 0.) {
            // Centre the material clearance on the lipid pool rather than
            // the camera. Preserve the exact world-space lumen anchor and
            // all instance locations when rebasing the local patch.
            let offset = add(p, mul(n, 22.8 * r.plaque.sqrt()));
            for i in 0..3 {
                center[i] += offset[i] as f64 * 1e-6;
                for cell in &mut mesh.instances {
                    cell[4 * i + 3] -= offset[i] * 1e-6;
                }
            }
            intima = Some((sub(p, offset), n));
            if let Some(c) = &mut section {
                c.p = sub(c.p, offset);
            }
            radius = 77. * r.plaque.sqrt();
            r.intimal_pool = true;
        }
        let buffers = if mesh.instances.is_empty() {
            None
        } else {
            let make = |contents: &[u8], usage| {
                // Avoid large, synchronously mapped staging allocations on WebGPU.
                let b = device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("remodel-overlay"),
                    size: contents.len() as u64,
                    usage: usage | wgpu::BufferUsages::COPY_DST,
                    mapped_at_creation: false,
                });
                const CHUNK: usize = 65536;
                for (i, part) in contents.chunks(CHUNK).enumerate() {
                    queue.write_buffer(&b, (i * CHUNK) as u64, part);
                }
                b
            };
            let (vertices, indices) = template();
            Some((
                make(
                    bytemuck::cast_slice(&mesh.instances),
                    wgpu::BufferUsages::VERTEX,
                ),
                make(bytemuck::cast_slice(&vertices), wgpu::BufferUsages::VERTEX),
                make(bytemuck::cast_slice(&indices), wgpu::BufferUsages::INDEX),
                indices.len() as u32,
                mesh.instances.len() as u32,
            ))
        };
        Self {
            // Thin films and plugs take surface depth. Mixed profiles retain the capped path.
            film_only: r.tier.active()
                && mesh
                    .instances
                    .iter()
                    .all(|p| (-216. ..=-213.).contains(&p[13])),
            provisional: false,
            section,
            intima,
            senescent_site_m,
            vein: central_line(landmarks).filter(|_| r.z3 > 0.),
            center,
            radius: radius * 1e-6,
            response: r,
            buffers,
            counts: mesh.counts,
            name: id.to_owned(),
        }
    }
    pub fn uniforms(&self, focus: [f64; 3], d: f64) -> [f32; 4] {
        let mut pos = [0.; 4];
        for i in 0..3 {
            pos[i] = ((self.center[i] - focus[i]) / d) as f32;
        }
        pos[3] = self.radius / d as f32;
        pos
    }
}
impl Remodel {
    pub fn state(&self) -> Value {
        let mut counts = BTreeMap::new();
        let mut draws = 0;
        let mut slots = Vec::new();
        for (id, _) in &self.visible {
            let a = &self.layers[id];
            if a.buffers.is_some() {
                draws += 1
            }
            for (k, n) in &a.counts {
                *counts.entry(*k).or_insert(0usize) += n;
            }
            slots.push(
                json!({"generator":a.name,"center_m":a.center,"radius_m":a.radius,
         "glomerulosclerosis":a.response.sclerosis,
         "central_vein_um":a.vein, "amyloid":a.response.amyloid,"atrophy_proxy":a.response.atrophy,
         "demyelination":a.response.myelin, "zone3_necrosis":a.response.z3,
         "retinal_neovasc":a.response.neovasc,"pericyte_loss":a.response.dropout,
         "ards_shunt":a.response.shunt,"alveolar_edema":a.response.edema,
         "marrow_neutropenia":a.response.marrow,"athero_plaque_burden":a.response.plaque,"plaque_instability":a.response.instability,
         "incision_wound":a.response.wound,"fracture_callus":a.response.fracture,
         "contusion_01":a.response.injury.contusion, "extravascular_rbc_01":a.response.injury.pool,
         "open_defect_01":a.response.injury.open, "epithelial_half_gap_um":a.response.open_width_um(),
         "fracture_bridge_01":a.response.injury.bridge,"malaligned_01":a.response.injury.misaligned,
         "pneumothorax_collapse":a.response.collapse,"intimal_pool":a.response.intimal_pool,
         "scar":a.response.scar,"core_strain_scale":1.-a.response.scar,
         "cilia_scale":1.-a.response.cilia_loss,"alveolar_destruction":a.response.damage}),
            );
            if a.response.ageing.fraction > 0. {
                let slot = slots.last_mut().unwrap();
                slot["nearest_senescent_site_m"] = json!(a.senescent_site_m);
                slot["senescent_fraction_01"] = json!(a.response.ageing.fraction);
                slot["sasp_intensity_01"] = json!(a.response.ageing.sasp);
                slot["senescence_scope"]=json!("Illustrative morphology and stain on sampled L4 cells. Amber symbols encode SASP drive, not measured biomarkers, secretory vesicle sizes or drug efficacy.");
            }
            if a.response.tier.active() {
                let slot = slots.last_mut().unwrap();
                slot["indicator_scope"]=json!("Illustrative sectional indicators. Inferred canalicular, trabecular and immune sites.");
                if let Some(c) = a.section {
                    slot["feature_m"] =
                        json!([0, 1, 2].map(|k| a.center[k] + c.p[k] as f64 * 1e-6));
                    slot["axis"] = json!(c.dir);
                }
            }
        }
        let scope = if counts.contains_key("escape_cells")
            || counts.contains_key("emt_cells")
            || counts.contains_key("lineage_a")
        {
            "Illustrative subclones. Silver indicates loss of CD8 recognition, spindles indicate an invasive phenotype. Hues are schematic sectors, not inferred ancestry or measured cell fates."
        } else if counts.contains_key("colony_cells") {
            "Illustrative local colony. Colour codes resistance and vascular support. Mitosis, contact and blebbing are visual proxies, not measured cell fates, drug response or PO2."
        } else {
            "Illustrative focus-local pathology. Healthy pick identities and solver channels retained."
        };
        json!({"organs":self.profile.count(),"draw_calls":draws,"counts":counts,"slots":slots,"scope":scope})
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn neutral_clears_and_drives_are_bounded() {
        for raw in [
            "{}",
            r#"{"lungs":{"cilia_integrity":1},"heart":{"scar_fraction":0}}"#,
        ] {
            assert_eq!(Profile::parse(raw).unwrap().count(), 0);
        }
        for raw in [
            r#"{"lungs":{"cilia_integrity":-1}}"#,
            r#"{"heart":{"scar_fraction":1.1}}"#,
            r#"{"heart":{"cilia_integrity":0}}"#,
        ] {
            assert!(Profile::parse(raw).is_err());
        }
    }
    #[test]
    fn injury_profiles_and_recruitment() {
        let p=Profile::parse(r#"{"skin":{"incision_wound":0.8},"bone":{"fracture_callus":0.9},"lungs":{"pneumothorax_collapse":1}}"#).unwrap();
        let sites = Sites {
            septa: vec![[4., 34., 0.], [8., -34., -5.]],
            ..Default::default()
        };
        for (id, marker) in [
            ("skin.l4.epidermis_cells", "incision_bed"),
            ("tissue.bone.l4", "woven_callus"),
            ("tissue.lung.l4", "apposed_septum"),
        ] {
            let mut m = Mesh::default();
            m.injury(p.get(id).unwrap(), &sites);
            assert!(m.counts[marker] > 0);
            assert!(m.instances.iter().flatten().all(|q| q.is_finite()));
        }
        for id in [
            "skin.l3.layers_and_appendages",
            "tissue.bone.l3",
            "tissue.bone_spongy.l4",
            "tissue.lung.l3",
            "tissue.airway.l4",
        ] {
            assert!(p.get(id).is_none());
        }
        let mut m = Mesh::default();
        m.injury(Response::default(), &sites);
        assert!(m.instances.is_empty());
        let r = Response {
            burden: 0.95,
            caf: 0.71,
            stiff: 0.8,
            cd8: 0.28,
            ..Default::default()
        };
        m.tumour(r, 60., &[]);
        assert!(m.counts["colony_cells"] > 120);
        assert!(m.counts.get("cd8_inner").is_none());
        let mut unlocked = Mesh::default();
        unlocked.tumour(Response { cd8: 0.97, ..r }, 60., &[]);
        assert_eq!(unlocked.counts["cd8_inner"], m.counts["cd8_outer"]);
        assert!(unlocked.counts["colony_cells"] <= m.counts["colony_cells"]);
    }
    #[test]
    fn acute_domains_and_normal_controls() {
        let profiles=Profile::parse(r#"{"lungs":{"ards_shunt":0.4,"alveolar_edema":0.9},"vessels":{"organ_id":"vessels","athero_plaque_burden":0.7,"plaque_instability":0.9,"endothelial_integrity":0.3},"bone_marrow":{"marrow_neutropenia":0.8}}"#).unwrap();
        for id in [
            "tissue.airway.l4",
            "tissue.lung.l3",
            "tissue.vein.l4",
            "tissue.artery.l3",
            "tissue.bone_spongy.l3",
        ] {
            assert!(profiles.get(id).is_none())
        }
        let mut m = Mesh::default();
        let mut s = Sites::default();
        let a = profiles.get("tissue.artery.l4").unwrap();
        m.plaque(a, &s);
        assert!(m.instances.is_empty());
        s.intima.push([0.; 3]);
        s.lumen = Some([0., 0., 1.]);
        m.plaque(a, &s);
        assert_eq!(m.counts["lipid_core"], 1);
        assert!(m.instances.iter().all(|p| p.iter().all(|v| v.is_finite())));
        assert!(m.instances.iter().any(|p| p[11] > 50e-6));
        let l = profiles.get("tissue.lung.l4").unwrap();
        assert_eq!(l.damage, 0.);
        let mut m = Mesh::default();
        m.ards(l, &s);
        assert!(m.instances.is_empty());
        for i in 0..200 {
            s.septa.push(mul(sphere(i, 200), 92.));
        }
        m.ards(l, &s);
        for k in ["exudate", "hyaline_lining", "alveolar_neutrophils"] {
            assert!(m.counts[k] > 0);
        }
        assert!(m.instances.iter().any(|p| p[13] == -93.));
        assert_eq!(profiles.get("tissue.bone_spongy.l4").unwrap().marrow, 0.8);
    }
    #[test]
    fn selective_profiles_and_laminar_controls() {
        let raw = r#"{"retina":{"retinal_neovasc":1,"pericyte_loss":1},"brain":{"amyloid_plaque":1,"hippocampal_atrophy":0.3,"demyelination":0.7},"liver":{"zone3_necrosis":1}}"#;
        let p = Profile::parse(raw).unwrap();
        assert!(p.get("tissue.cortex.l3").is_none());
        assert!(p.get("tissue.optic_disc.l4").is_none());
        assert_eq!(p.get("tissue.white_matter.l4").unwrap().amyloid, 0.);
        assert_eq!(p.get("tissue.cortex.l4").unwrap().myelin, 0.);
        let mut s = Sites::default();
        let mut m = Mesh::default();
        let r = p.get("tissue.liver.l4").unwrap();
        s.hepatocytes = vec![[54., 0., 0.], [485., 0., 0.]];
        m.pericentral(r, &s);
        assert!(m.instances.is_empty());
        s.central = vec![[0., 0., 0.], [0., 0., 95.]];
        m.pericentral(r, &s);
        assert_eq!(m.counts["necrotic_foci"], 1);
        assert!(m.instances.iter().all(|a| a[3].abs() < 170e-6));
        let mut m = Mesh::default();
        let mut sec = json!({"offset_um":250.0,"radial":[0.,0.,1.],"bounds_um":[0.,36.,72.,101.,133.,159.,218.,282.,296.]});
        s.retinal([0.; 3], &sec);
        assert!(s.plexus.is_empty());
        sec["offset_um"] = json!(97.);
        s.retinal([0.; 3], &sec);
        m.retinopathy(p.get("tissue.retina.l4").unwrap(), &s);
        assert_eq!(m.counts["retinal_sprouts"], 1);
        assert!(m.instances.iter().all(|a| a[11].abs() < 9e-6));
    }
    #[test]
    fn renal_lesion_tracks_only_generated_tuft_sites() {
        let mut s = Sites::default();
        for i in -4..=4 {
            for j in -4..=4 {
                s.push("podocyte", "podocyte", [i as f32 * 13., j as f32 * 13., 0.]);
            }
        }
        let mut m = Mesh::default();
        m.chronic(Response::default(), &s);
        assert!(m.instances.is_empty());
        m.chronic(
            Response {
                sclerosis: 0.7,
                ..Default::default()
            },
            &s,
        );
        assert!(m.counts["hyaline_bridges"] > 0 && m.counts["hyaline_bridges"] < 81);
        assert_eq!(renal_patch([0.; 3]), 1.);
        assert_eq!(renal_patch([75., 0., 0.]), 0.);
        assert!(m.instances.iter().flatten().all(|x| x.is_finite()));
    }
    #[test]
    fn chronic_anchors_and_controls() {
        let mut s = Sites::default();
        for i in 0..16 {
            let p = [(i % 4) as f32 * 30., (i / 4) as f32 * 30., 0.];
            for k in [
                "hepatocyte",
                "hepatic_sinusoid",
                "astrocyte",
                "proximal_tubule_epithelial_cell",
                "glomerular_endothelial_cell",
            ] {
                s.push(
                    k,
                    "tubule_cell",
                    if k.starts_with("glomerular") {
                        mul(p, 0.5)
                    } else {
                        p
                    },
                );
            }
        }
        let r = Response {
            fat: 1.,
            fibrosis: 1.,
            interstitial: 1.,
            sclerosis: 1.,
            gliosis: 1.,
            microglia: 1.,
            ..Default::default()
        };
        let mut m = Mesh::default();
        m.chronic(r, &Sites::default());
        m.chronic(Response { burden: 0.2, ..r }, &s);
        m.chronic(Response::default(), &s);
        assert!(m.instances.is_empty());
        m.chronic(r, &s);
        for k in [
            "lipid_droplets",
            "bridging_septa",
            "activated_stellate",
            "interstitial_collagen",
            "mesangial_matrix",
            "reactive_astrocytes",
            "activated_microglia",
        ] {
            assert!(m.counts[k] > 0);
        }
        assert!(m.instances.iter().flatten().all(|x| x.is_finite()));
        let scar = Response {
            scar: 0.6,
            ..Default::default()
        };
        let axis = unit([0.3, -0.8, 0.1]);
        let (wide, radius) = build(scar, axis, false, &[], None, &[], true);
        assert!(radius > build(scar, axis, false, &[], None, &[], false).1);
        let first = wide.instances[0];
        let d = unit([first[0], first[4], first[8]]);
        assert!(norm(sub(axis, d)) < 0.25);
    }
    #[test]
    fn senescence_is_l4_only_and_sasp_never_creates_cells() {
        for (organ, id, cell, tpl) in [
            ("liver", "tissue.liver.l4", "hepatocyte", ""),
            (
                "lungs",
                "tissue.lung.l4",
                "type_ii_pneumocyte",
                "pneumocyte_ii",
            ),
            (
                "heart",
                "heart.l4.cardiomyocyte_and_capillary",
                "ventricular_cardiomyocyte",
                "",
            ),
            (
                "kidneys",
                "kidney.l4.glomerulus_and_tubule_wall",
                "proximal_tubule_epithelial_cell",
                "tubule_cell",
            ),
            ("brain", "tissue.cortex.l4", "astrocyte", "ball"),
            ("skin", "skin.l4.epidermis_cells", "basal_keratinocyte", ""),
            (
                "skin",
                "skin.l4.epidermis_cells",
                "keratinocyte_basal",
                "keratinocyte_cuboidal",
            ),
            (
                "skin",
                "skin.l4.epidermis_cells",
                "dermal_fibroblast",
                "melanocyte_dendritic",
            ),
            ("bone", "tissue.bone_spongy.l4", "osteocyte", "osteocyte"),
        ] {
            let profile = |fraction, sasp| {
                Profile::parse(
                    &json!({(organ):{"senescent_fraction_01":fraction,"sasp_intensity_01":sasp}})
                        .to_string(),
                )
                .unwrap()
            };
            assert_eq!(profile(0., 1.).count(), 0);
            let p = profile(1., 0.75);
            assert!(p.get(&id.replace(".l4", ".l3")).is_none());
            let mut s = Sites::default();
            let draw = |s: &Sites| {
                let mut m = Mesh::default();
                let _ = m.senescence(p.get(id).unwrap(), id, s, [0.; 3], [1., 0., 0.]);
                m
            };
            s.push("ventricular_cardiomyocyte", "nucleus_spheroid", [0.; 3]);
            s.push("dermal_fibroblast", "", [0.; 3]);
            s.push("erythrocyte", "ball", [0.; 3]);
            s.push("capillary", "tube", [0.; 3]);
            assert!(draw(&s).instances.is_empty());
            s.push(cell, tpl, [1., 0., 0.]);
            let m = draw(&s);
            assert_eq!(m.counts["senescent_cells"], 1);
            assert_eq!(m.counts["sasp_particles"], 12);
            assert!(m.instances.iter().flatten().all(|x| x.is_finite()));
            let body = m.instances[0];
            for k in [3, 7, 11] {
                assert_eq!(body[k], m.instances[1][k]);
            }
            let spread = norm([body[1], body[5], body[9]]);
            let thickness = norm([body[0], body[4], body[8]]);
            assert!((spread / thickness - 1.35).abs() < 1e-5);
        }
    }

    #[test]
    fn senescence_matched_material_dose_series() {
        let mut s = Sites::default();
        for i in -2..3 {
            for j in -2..2 {
                s.push("hepatocyte", "", [30. * i as f32, 30. * j as f32, 0.]);
            }
        }
        let draw = |fraction, sasp| {
            let mut m = Mesh::default();
            let r = Response {
                ageing: Ageing { fraction, sasp },
                ..Default::default()
            };
            let _ = m.senescence(r, "tissue.liver.l4", &s, [0.; 3], [1., 0., 0.]);
            m
        };
        let (a, b, c, d) = (
            draw(0.35, 0.),
            draw(0.35, 0.75),
            draw(0.35, 0.15),
            draw(0.08, 0.1),
        );
        assert!(draw(0., 1.).instances.is_empty());
        assert_eq!(a.counts["senescent_cells"], 7);
        assert!(!a.counts.contains_key("sasp_particles"));
        assert!(b.instances.starts_with(&a.instances) && c.instances.starts_with(&a.instances));
        assert!(b.counts["sasp_particles"] > c.counts["sasp_particles"]);
        assert_eq!(d.counts["senescent_cells"], 2);
        assert!(a.instances.starts_with(&draw(0.08, 0.).instances));
        assert_eq!(b.instances, draw(0.35, 0.75).instances);
    }

    #[test]
    fn subclone_contract_and_docking() {
        let make = |r| {
            let mut m = Mesh::default();
            m.tumour(r, 55., &[[90., 20., 0.], [-75., -25., 17.]]);
            m
        };
        let base=Profile::parse(r#"{"lungs":{"micro_colony_burden":0.6,"t_cell_infiltration":0.93,"mitotic_phase":0.64}}"#).unwrap().get("tissue.lung.l4").unwrap();
        let zero=Profile::parse(r#"{"lungs":{"micro_colony_burden":0.6,"t_cell_infiltration":0.93,"mitotic_phase":0.64,"immune_escape_fraction":0,"emt_fraction":0,"clonal_diversity_01":0}}"#).unwrap().get("tissue.lung.l4").unwrap();
        let hot = make(base);
        assert_eq!(hot.instances, make(zero).instances);
        assert_eq!(hot.counts, make(zero).counts);
        let mut before = usize::MAX;
        for f in [0., 0.25, 0.65, 1.] {
            let r = Response {
                immune_escape: f,
                ..base
            };
            let mesh = make(r);
            let n = |key| mesh.counts.get(key).copied().unwrap_or(0);
            assert!(n("immune_synapses") <= before);
            assert_eq!(n("immune_synapses"), n("apoptotic_targets"));
            assert_eq!(
                n("immune_synapses") + n("cd8_bypasses"),
                hot.counts["immune_synapses"]
            );
            before = n("immune_synapses");
            let count = n("escape_cells");
            if f == 1. {
                assert_eq!(count, n("colony_cells"));
                assert_eq!(before, 0);
            }
            if f == 0.65 {
                assert!(before > 0 && n("cd8_bypasses") > 0);
            }
            assert!(
                (count as f32 - f * n("colony_cells") as f32).abs()
                    <= 0.12 * n("colony_cells") as f32
            );
            for [a, b] in &colony().pairs {
                if noise(1471 + a.seed) < 0.9 {
                    assert_eq!(a.escaped(r), b.escaped(r));
                }
            }
            assert_eq!(mesh.instances, make(r).instances);
        }
    }

    #[test]
    fn invasive_front_and_lineage_colours() {
        let p = [34., 0., 0.];
        let (axis, found) = invasive_axis(
            p,
            &[[-90., 0., 0.], [40., 0., 0.], [85., 17., 0.]],
            55.,
            30.,
        );
        assert!(found && dot(axis, unit([51., 17., 0.])) > 0.999);
        assert!(!invasive_axis(p, &[], 55., 30.).1);
        assert!(!invasive_axis(p, &[[65., 0., 0.]], 55., 30.).1);
        let mut m = Mesh::default();
        m.tumour(
            Response {
                burden: 0.6,
                emt: 1.,
                resistant: 0.4,
                diversity: 0.85,
                phase: 0.6,
                ..Default::default()
            },
            55.,
            &[[85., 17., 0.]],
        );
        assert!(m.counts["emt_vessel_directed"] > 0);
        assert_eq!(m.counts["emt_cells"], m.counts["invasive_front_candidates"]);
        assert!(m.counts["emt_cells"] < m.counts["colony_cells"]);
        assert_eq!(
            m.counts
                .iter()
                .filter(|(k, _)| k.starts_with("lineage_"))
                .map(|(_, n)| n)
                .sum::<usize>(),
            m.counts["colony_cells"]
        );
        assert!(m.counts["resistant_cells"] > 0);
        assert!(m.instances.iter().flatten().all(|x| x.is_finite()));
    }

    #[test]
    fn living_colony_controls() {
        let r = Response {
            burden: 0.45,
            caf: 0.15,
            stiff: 0.22,
            cd8: 0.85,
            phase: 0.58,
            ..Default::default()
        };
        let make = |r| build(r, [1., 0., 0.], false, &[], Some([63., 0., 0.]), &[], false).0;
        let targets = &colony().targets;
        for (i, a) in targets.iter().enumerate() {
            assert!(targets[..i]
                .iter()
                .all(|b| norm(sub(a.point, b.point)) > 12.));
        }
        let hot = make(r);
        assert_eq!(
            hot.counts["immune_synapses"],
            hot.counts["apoptotic_targets"]
        );
        assert!(hot.counts["immune_synapses"] >= 6);
        let cold = make(Response {
            caf: 0.94,
            stiff: 0.96,
            cd8: 0.12,
            ..r
        });
        assert!(cold.counts.get("immune_synapses").is_none());
        assert!(cold.counts.get("cd8_inner").is_none());
        assert!(cold.counts["matrix_crosslinks"] > 20);
        assert!(cold.counts["collagen_bundles"] > hot.counts["collagen_bundles"]);
        let early = Response {
            burden: 0.12,
            phase: 0.55,
            ..Default::default()
        };
        assert!(make(early).counts["cytokinesis_pairs"] > 0);
        assert!(make(early).instances != make(Response { phase: 0., ..early }).instances);
        let late = Response {
            burden: 0.88,
            resistant: 0.65,
            leak: 0.9,
            ..early
        };
        let limited = make(late);
        assert!(limited.counts["poorly_supplied_core"] > 0);
        assert!(limited.counts["resistant_cells"] > 0);
        assert!(limited.counts["resistant_cells"] < limited.counts["colony_cells"]);
        let perfused = make(Response {
            density: 0.94,
            ..late
        });
        assert!(perfused.counts.get("poorly_supplied_core").is_none());
        assert!(perfused.counts["sprouts"] > 0);
        for i in 0..101 {
            let f = i as f32 * 0.01;
            let m = make(Response {
                phase: f,
                caf: f,
                burden: f,
                stiff: f,
                cd8: f,
                density: f,
                leak: f,
                ..late
            });
            assert!(m.instances.len() < 4500);
            assert!(m.instances.iter().flatten().all(|v| v.is_finite()));
            if i == 0 {
                assert!(m.instances.is_empty());
            }
        }
        assert_eq!(hot.instances, make(r).instances);
    }
    #[test]
    fn deterministic_geometry_and_exclusion() {
        let response = Response {
            caf: 0.8,
            burden: 1.,
            density: 0.5,
            leak: 0.8,
            ..Default::default()
        };
        let make = |r| build(r, [1., 0., 0.], false, &[], Some([48., 0., 0.]), &[], false).0;
        let m = make(response);
        assert_eq!(m.instances, make(response).instances);
        assert_eq!(m.counts["cd8_outer"], 22);
        assert_eq!(m.counts["sprouts"], 3);
        assert_eq!(
            make(Response {
                cd8: 1.,
                ..response
            })
            .counts["cd8_inner"],
            22
        );
        assert!(m.instances.iter().flatten().all(|v| v.is_finite()));
        assert!(m.instances.iter().all(|v| v[16..] == [-1., 0., 0., 0.]));
        let (vertices, indices) = template();
        assert!(indices.iter().all(|i| (*i as usize) < vertices.len()));
        assert!(vertices
            .iter()
            .all(|v| (norm([v[0], v[1], v[2]]) - 0.5).abs() < 1e-6));
        assert!(indices.chunks_exact(3).all(|t| {
            let [a, b, c] = std::array::from_fn(|k| {
                let v = vertices[t[k] as usize];
                [v[0], v[1], v[2]]
            });
            let n = cross(sub(b, a), sub(c, a));
            n[0] * a[0] + n[1] * a[1] + n[2] * a[2] > 0.
        }));
    }

    #[test]
    fn living_body_12_states_both_sexes_parse_directly_into_real_profile() {
        let g = include_str!("../../../../data/routes/research/research_graph.json");
        let c = include_str!("../../../../data/routes/research/signatures_and_drugs.json");
        let eng = body_core::research::ResearchEngine::from_json(g, c).unwrap();

        for subject in ["female_ref", "male_ref"] {
            let run_parse = |patch: serde_json::Value| -> (serde_json::Value, Profile) {
                let mut req = patch;
                req["subject"] = serde_json::json!(subject);
                let out = body_core::living_body::step_json(&eng, &req.to_string()).unwrap();
                let raw = serde_json::to_string(&out["organ_tile_remodeling"]).unwrap();
                let prof = Profile::parse(&raw)
                    .unwrap_or_else(|e| panic!("{subject} Profile::parse failed: {e}\nraw={raw}"));
                (out, prof)
            };

            // 1. Healthy baseline -> exact 0 damage, Profile::parse count == 0
            let (_, p_healthy) = run_parse(serde_json::json!({"horizon_days": 365}));
            assert_eq!(
                p_healthy.count(),
                0,
                "{subject} healthy baseline must have 0 active remodels"
            );

            // 2. Smoking 30 pack-years -> lungs active
            let (_, p_smk) = run_parse(
                serde_json::json!({"horizon_days": 1825, "exposures": {"smoking_pack_years": 30, "active_smoker": true}}),
            );
            let lung_r = p_smk
                .get("tissue.lung.l4")
                .expect("lungs remodel must be active");
            assert!(lung_r.damage > 0.2 && lung_r.cilia_loss > 0.2);

            // 3. Post-MI scar -> heart active
            let (_, p_mi) = run_parse(
                serde_json::json!({"horizon_days": 180, "mi_events": [{"day": 10, "territory": "lad_anterior", "occlusion_fraction": 1.0, "reperfusion_delay_hours": 10.0}]}),
            );
            let heart_r = p_mi
                .get("heart.l4.myocardium")
                .expect("heart remodel must be active");
            assert!(heart_r.scar > 0.35);

            // 4. MASLD + Cirrhosis -> liver active
            let (_, p_liv) = run_parse(
                serde_json::json!({"horizon_days": 3650, "exposures": {"alcohol_drinks_day": 10, "masld_metabolic_load": 0.9}}),
            );
            let liv_r = p_liv
                .get("tissue.liver.l4")
                .expect("liver remodel must be active");
            assert!(liv_r.fibrosis > 0.4 && liv_r.fat > 0.3);

            // 5. Diabetic CKD -> kidney active
            let (_, p_ckd) = run_parse(
                serde_json::json!({"horizon_days": 3650, "exposures": {"chronic_hypertension_mmhg": 190, "chronic_hyperglycemia_mmol_l": 15.0}}),
            );
            let kid_r = p_ckd
                .get("kidney.l4.glomerulus_and_tubule_wall")
                .expect("kidney remodel must be active");
            assert!(kid_r.interstitial > 0.3 && kid_r.sclerosis > 0.2);

            // 6. Ischaemic Stroke -> brain gliosis active
            let (_, p_str) = run_parse(
                serde_json::json!({"horizon_days": 180, "stroke_events": [{"day": 10, "territory": "mca_left", "occlusion_fraction": 1.0, "reperfusion_delay_hours": 10.0}]}),
            );
            let str_r = p_str
                .get("tissue.cortex.l4")
                .expect("stroke cortex remodel must be active");
            assert!(str_r.gliosis > 0.25);

            // 7. Cancer LUAD metastasis -> lungs + liver + brain + vascular_cell_transport routes
            let (out_luad, p_luad) =
                run_parse(serde_json::json!({"horizon_days": 1825, "signature": "cancer_luad"}));
            assert!(p_luad.get("tissue.lung.l4").unwrap().burden > 0.2);
            assert!(p_luad.get("tissue.liver.l4").is_some());
            assert!(p_luad.get("tissue.cortex.l4").is_some());
            assert!(!out_luad["vascular_cell_transport"]
                .as_array()
                .unwrap()
                .is_empty());

            // 8. Alzheimer's 10y -> brain.amyloid_plaque > 0.4, hippocampal_atrophy > 0.05 parsed verbatim!
            let (_, p_ad) = run_parse(
                serde_json::json!({"horizon_days": 3650, "neuro": {"preset": "alzheimers", "apoe4_copies": 2}}),
            );
            let ad_r = p_ad
                .get("tissue.cortex.l4")
                .expect("AD cortex remodel must be active");
            assert!(
                ad_r.amyloid > 0.4 && ad_r.atrophy > 0.05,
                "{subject} AD amyloid={} atrophy={}",
                ad_r.amyloid,
                ad_r.atrophy
            );

            // 9. Multiple Sclerosis -> brain.demyelination > 0.2 parsed verbatim!
            let (_, p_ms) = run_parse(
                serde_json::json!({"horizon_days": 1825, "neuro": {"preset": "multiple_sclerosis"}}),
            );
            let ms_r = p_ms
                .get("tissue.white_matter.l4")
                .expect("MS white_matter remodel must be active");
            assert!(ms_r.myelin > 0.2, "{subject} MS myelin={}", ms_r.myelin);

            // 10. Paracetamol 25g overdose -> liver.zone3_necrosis > 0.4 parsed verbatim!
            let (_, p_apap) = run_parse(
                serde_json::json!({"horizon_days": 2, "acute_clinical": {"acetaminophen_overdose_g": 25.0}}),
            );
            let apap_r = p_apap
                .get("tissue.liver.l4")
                .expect("APAP liver remodel must be active");
            assert!(apap_r.z3 > 0.4, "{subject} APAP z3={}", apap_r.z3);

            // 11. Diabetic Retinopathy -> retina.pericyte_loss > 0.4, retinal_neovasc > 0.3 parsed verbatim!
            let (_, p_dr) = run_parse(
                serde_json::json!({"horizon_days": 2555, "exposures": {"chronic_hyperglycemia_mmol_l": 14.0}, "systemic_clinical": {"retinopathy_enabled": true}}),
            );
            let dr_r = p_dr
                .get("tissue.retina.l4")
                .expect("DR retina remodel must be active");
            assert!(
                dr_r.dropout > 0.4 && dr_r.neovasc > 0.3,
                "{subject} DR dropout={} neovasc={}",
                dr_r.dropout,
                dr_r.neovasc
            );

            // 12. Penetrating trauma + combined ARDS -> parses with zero errors!
            let (_, _p_tr) = run_parse(
                serde_json::json!({"horizon_days": 2, "acute_clinical": {"viral_pneumonia_severity": 0.9, "fio2_fraction": 0.6}, "trauma": {"penetrating": {"site": "chest_pleura", "depth_mm": 40.0, "length_mm": 25.0, "elapsed_minutes": 45.0}}}),
            );
        }
    }
}

// The traffic cache is derived from the immutable render copies, not from
// bounding spheres. All local distances below are micrometres.
fn dot(a: V, b: V) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[derive(Clone, Copy, Debug)]
pub struct Link {
    pub a: V,
    pub b: V,
    r: f32,
    speed: f32,
}
pub fn bed(id: &str) -> Option<&'static str> {
    match id {
        "tissue.cortex.l4" => Some("brain"),
        "tissue.lung.l4" => Some("lungs"),
        "tissue.bone_spongy.l4" => Some("bone"),
        "tissue.liver.l4" => Some("liver"),
        "skin.l4.epidermis_cells" => Some("skin"),
        "heart.l4.cardiomyocyte_and_capillary" => Some("heart"),
        _ => None,
    }
}
pub fn wall(kind: &str) -> bool {
    matches!(
        kind,
        "capillary"
            | "hepatic_sinusoid"
            | "sinusoid"
            | "papillary_capillary"
            | "cardiac_endothelial_cell"
    )
}
pub fn blood(kind: &str) -> bool {
    matches!(
        kind,
        "erythrocyte" | "rbc_bullet" | "platelet" | "leukocyte"
    )
}
fn f32_at(data: &[u8], offset: usize) -> f32 {
    f32::from_le_bytes(data[offset..offset + 4].try_into().unwrap())
}
fn bin(p: V) -> [i32; 3] {
    p.map(|x| (x / 12.).floor() as i32)
}
pub fn links(verts: &[u8], indices: &[u8], cells: &[u8]) -> Vec<Link> {
    // Bin by slot midpoint. Only accept an axial witness on this same
    // segment. This rejects lateral sinusoidal connections without flow.
    let mut lanes: HashMap<_, Vec<_>> = HashMap::new();
    for row in cells.chunks_exact(80) {
        let x = |i: usize| f32_at(row, i * 4);
        let (col, pitch) = if x(15) < -5. {
            (0, -x(15) - 10.)
        } else {
            (2, -x(15))
        };
        if pitch <= 0. || x(14) <= 0. {
            continue;
        }
        let tangent = unit([x(col), x(col + 4), x(col + 8)]);
        let p = add(mul([x(3), x(7), x(11)], 1e6), mul(tangent, pitch * 5e5));
        lanes
            .entry(bin(p))
            .or_default()
            .push((p, tangent, x(14) * 1e6));
    }
    let ix = |i: usize| u32::from_le_bytes(indices[4 * i..4 * i + 4].try_into().unwrap()) as usize;
    let pos = |i: usize| std::array::from_fn(|k| f32_at(verts, 40 * i + 4 * k) * 1e6);
    let mut out = vec![];
    let mut q = 0;
    let mut rings = vec![];
    while q + 1 < indices.len() / 4 {
        let mut base = ix(q);
        let sides = ix(q + 1).saturating_sub(base);
        if !(6..=128).contains(&sides) || sides % 2 != 0 {
            break;
        }
        rings.clear();
        let mut max_r = 0.0_f32;
        loop {
            if base + sides > verts.len() / 40 {
                return out;
            }
            let (p, x) = (pos(base), pos(base + sides / 2));
            let r = norm(sub(p, x)) * 0.5;
            max_r = max_r.max(r);
            rings.push((mul(add(p, x), 0.5), r));
            if q + 1 >= indices.len() / 4 || ix(q) != base {
                break;
            }
            q += 6 * sides;
            base += sides;
        }
        for pair in rings.windows(2) {
            let [(a, r), (b, s)] = [pair[0], pair[1]];
            if r.min(s) < max_r * 0.999 || !(2.0..=8.0).contains(&r) {
                continue;
            }
            let t = unit(sub(b, a));
            let length = norm(sub(b, a));
            if length < 0.5 {
                continue;
            }
            let mid = mul(add(a, b), 0.5);
            let mut best = 1e9;
            let mut heading = None;
            let n = (length / 10.).ceil() as usize;
            for i in 0..n {
                let x = add(a, mul(t, length * (i as f32 + 0.5) / n as f32));
                if let Some(slots) = lanes.get(&bin(x)) {
                    for &(p, axis, speed) in slots {
                        let d = dot(sub(p, a), t);
                        let e = norm(sub(sub(p, a), mul(t, d)));
                        if d >= 0.
                            && d <= length
                            && e < 0.55
                            && dot(axis, t).abs() > 0.96
                            && norm(sub(p, mid)) < best
                        {
                            best = norm(sub(p, mid));
                            heading = Some((axis, speed));
                        }
                    }
                }
            }
            if let Some((axis, speed)) = heading {
                let (a, b) = if dot(t, axis) < 0. { (b, a) } else { (a, b) };
                out.push(Link {
                    a,
                    b,
                    r: r.min(s),
                    speed,
                });
            }
        }
    }
    out
}

#[derive(Clone, Copy, Debug)]
pub struct Drive {
    pub ctc: bool,
    pub flux: f32,
    cross: bool,
    proxy: bool,
    burden: f32,
    phase: Option<f32>,
}
impl Response {
    pub fn drive(self, id: &str, plan: &crate::flow::CellPlan) -> Option<Drive> {
        let organ = bed(id)?;
        let c = plan.incoming(organ, false).max(self.ctc_flux);
        if matches!(organ, "liver" | "brain" | "bone" | "lungs") && c > 0. {
            return Some(Drive {
                ctc: true,
                flux: c,
                cross: self.burden > 0. && (self.leak > 0. || self.bm_loss > 0.),
                proxy: false,
                burden: self.burden,
                phase: self.event_phase,
            });
        }
        if !matches!(organ, "skin" | "lungs" | "heart" | "liver") {
            return None;
        }
        let recruitment = plan.incoming(organ, true).max(self.neut);
        let local = self.edema.max(self.shunt).max(self.wound).max(self.z3);
        let flux = if recruitment > 0. { recruitment } else { local };
        (flux > 0.).then_some(Drive {
            ctc: false,
            flux,
            cross: true,
            proxy: recruitment == 0.,
            burden: 0.,
            phase: self.event_phase,
        })
    }
}
#[derive(Default)]
pub struct Traffic {
    pub slot: Option<usize>,
    pub uni: Option<u32>,
    pub event: Option<Event>,
    pub gpu: Option<(wgpu::Buffer, wgpu::Buffer, wgpu::Buffer, u32, u32)>,
    pub note: &'static str,
}
impl Traffic {
    pub fn state(&self) -> Value {
        let Some(e) = &self.event else {
            return json!({"active":false,"skipped_reason":self.note});
        };
        json!({"active":self.uni.is_some(),"generator":e.name,"tile":e.tile,"link":e.link,
        "centre_m":e.origin,"axis":e.axis,"outward":e.outward,"path_um":e.length,"links":e.links.len(),
        "stage":e.stage,"phase":e.phase,"speed_um_s":e.speed,"radius_um":e.radius,
        "diameter_um":2.*e.rest(),"display_flux":e.drive.flux,"allow_exit":e.drive.cross,
        "drive_source":if e.drive.proxy{"local_injury_proxy"}else if e.drive.ctc{"ctc"}else{"neutrophil"},
        "instances":self.gpu.as_ref().map_or(0,|b|b.4),"scope":"Illustrative local crossing on generated vessels; display time scaled"})
    }
    pub fn upload(&mut self, dev: &wgpu::Device, queue: &wgpu::Queue) {
        let e = self.event.as_ref().unwrap();
        let mesh = e.geometry();
        let n = mesh.instances.len();
        debug_assert!(n < 96);
        let (buf, _, _, _, count) = self.gpu.get_or_insert_with(|| {
            let (v, i) = template();
            let make = |size: usize, usage| {
                dev.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("Local trafficking"),
                    size: size as u64,
                    usage: usage | wgpu::BufferUsages::COPY_DST,
                    mapped_at_creation: false,
                })
            };
            let verts = make(v.len() * 24, wgpu::BufferUsages::VERTEX);
            let idx = make(i.len() * 4, wgpu::BufferUsages::INDEX);
            queue.write_buffer(&verts, 0, bytemuck::cast_slice(&v));
            queue.write_buffer(&idx, 0, bytemuck::cast_slice(&i));
            (
                make(96 * 80, wgpu::BufferUsages::VERTEX),
                verts,
                idx,
                i.len() as u32,
                0,
            )
        });
        *count = n as u32;
        if n > 0 {
            queue.write_buffer(buf, 0, bytemuck::cast_slice(&mesh.instances))
        }
    }
}

pub struct Event {
    pub origin: [f64; 3],
    pub tile: [i64; 3],
    pub owners: Vec<[i64; 3]>,
    pub link: usize,
    pub name: String,
    pub drive: Drive,
    links: Vec<Link>,
    length: f32,
    axis: V,
    outward: V,
    radius: f32,
    speed: f32,
    gate: f32,
    travel: f32,
    phase: f32,
    stage: &'static str,
    progress: f64,
}
fn coord(origin: [f64; 3], focus: [f64; 3]) -> V {
    std::array::from_fn(|k| ((origin[k] - focus[k]) * 1e6) as f32)
}
fn capsule_length(rest: f32, r: f32) -> f32 {
    4. * rest.powi(3) / (3. * r * r) + 2. * r / 3.
}
impl Event {
    fn rest(&self) -> f32 {
        if self.drive.ctc {
            7.5
        } else {
            3.8
        }
    }
    // Anchor one repeatable demonstration on a real directed polyline.
    // Join only co-located endpoints; do not bridge neighbouring capillaries.
    pub fn select(
        id: &str,
        drive: Drive,
        focus: [f64; 3],
        eye: V,
        links: &[([i64; 3], usize, Link)],
    ) -> Option<Self> {
        let rest = if drive.ctc { 7.5 } else { 3.8 };
        let mut candidates: Vec<_> = links
            .iter()
            .enumerate()
            .map(|(i, (_, _, l))| {
                let t = unit(sub(l.b, l.a));
                let p = add(l.a, mul(t, (-dot(l.a, t)).clamp(0., norm(sub(l.b, l.a)))));
                (
                    norm(p) + dot(p, eye).abs() * 2. + dot(t, eye).abs() * 18.,
                    i,
                )
            })
            .collect();
        let k = candidates.len().min(96);
        if k == 0 {
            return None;
        }
        if candidates.len() > k {
            candidates.select_nth_unstable_by(k, |a, b| a.0.total_cmp(&b.0));
            candidates.truncate(k)
        }
        candidates.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let cell = |p: V| p.map(|x| (x * 2.).floor() as i32);
        let mut ends: HashMap<_, Vec<_>> = HashMap::new();
        for (owner, _, other) in links {
            for v in [other.a, other.b] {
                ends.entry(cell(v)).or_default().push((*owner, *other));
            }
        }
        let mut winner = None;
        let mut best = 1e8;
        for (score, i) in candidates {
            if score * 0.2 >= best {
                break;
            }
            let (tile, link, l) = links[i];
            let t = unit(sub(l.b, l.a));
            let ll = norm(sub(l.b, l.a));
            let mut line = vec![l];
            let mut owners = vec![tile];
            let mut a = 0.;
            let mut b = ll;
            let mut r = l.r;
            for _ in 0..12 {
                if b - a
                    >= capsule_length(rest, (r * 0.91).min(rest)) + if drive.ctc { 12. } else { 8. }
                {
                    break;
                }
                let mut join = None;
                let mut alignment = -0.20;
                let neighbors = [line[0].a, line.last().unwrap().b]
                    .into_iter()
                    .flat_map(|p| {
                        let x = cell(p);
                        (0..27).map(move |i| {
                            [x[0] + i % 3 - 1, x[1] + (i / 3) % 3 - 1, x[2] + i / 9 - 1]
                        })
                    })
                    .filter_map(|k| ends.get(&k))
                    .flatten();
                for (owner, other) in neighbors {
                    let before = norm(sub(other.b, line[0].a)) < 0.04;
                    let tail = line.last().unwrap();
                    if !before && norm(sub(other.a, tail.b)) >= 0.04 {
                        continue;
                    }
                    if line.iter().any(|x| x.a == other.a) {
                        continue;
                    }
                    let near = if before { line[0] } else { *tail };
                    let dir = unit(sub(other.b, other.a));
                    let aligned = dot(dir, unit(sub(near.b, near.a)));
                    if aligned > alignment && dot(dir, t) > -0.4 && other.r > 0.80 * r {
                        join = Some((before, *other, *owner));
                        alignment = aligned;
                    }
                }
                let Some((before, other, owner)) = join else {
                    break;
                };
                if !owners.contains(&owner) {
                    owners.push(owner);
                }
                let d = norm(sub(other.b, other.a));
                r = r.min(other.r);
                if before {
                    line.insert(0, other);
                    a -= d
                } else {
                    line.push(other);
                    b += d
                }
            }
            let size = capsule_length(rest, (r * 0.91).min(rest));
            let len = b - a;
            if len < size + 2. {
                continue;
            }
            let travel = (len - size).min(if drive.ctc { 15. } else { 23. });
            // Roundoff may put the lower bound an ULP past the upper
            // bound for an exact-fit path. Enforce a nonnegative range.
            let end = len - size * 0.5;
            let gate = (-dot(l.a, t) - a).clamp((travel + size * 0.5).min(end), end);
            let mut arc = gate;
            let mut anchor = None;
            for q in &line {
                let length = norm(sub(q.b, q.a));
                if arc <= length + 0.01 {
                    let axis = unit(sub(q.b, q.a));
                    anchor = Some((add(q.a, mul(axis, arc)), axis, q.r));
                    break;
                }
                arc -= length;
            }
            let Some((p, axis, radius)) = anchor else {
                continue;
            };
            let cost = score * 0.2 + norm(p) + dot(p, eye).abs() * 3. + dot(axis, eye).abs() * 12.;
            if cost >= best {
                continue;
            }
            let outward = unit(cross(eye, axis));
            if norm(outward) < 0.9 {
                continue;
            }
            let origin = std::array::from_fn(|k| focus[k] + p[k] as f64 * 1e-6);
            for q in &mut line {
                q.a = sub(q.a, p);
                q.b = sub(q.b, p);
            }
            best = cost;
            winner = Some(Self {
                origin,
                tile,
                link,
                name: id.into(),
                drive,
                links: line,
                owners,
                length: len,
                axis,
                outward,
                radius,
                speed: l.speed,
                gate,
                travel,
                phase: 0.,
                stage: "entry",
                progress: 0.,
            });
        }
        winner
    }
    fn at(&self, offset: f32) -> V {
        let mut s = self.gate + offset;
        for l in &self.links {
            let d = norm(sub(l.b, l.a));
            if s <= d {
                return add(l.a, mul(sub(l.b, l.a), (s / d).max(0.)));
            }
            s -= d;
        }
        self.links.last().unwrap().b
    }
    pub fn retained(&self, r: Response) -> Option<Drive> {
        if self.drive.ctc && self.drive.cross && self.phase >= 0.80 && r.burden > 0. {
            Some(Drive {
                flux: 0.,
                phase: Some(1.),
                burden: r.burden,
                ..self.drive
            })
        } else {
            None
        }
    }
    pub fn advance(&mut self, drive: Drive, delta: f64) {
        self.drive = drive;
        let cycle = if drive.ctc { 12. } else { 10. };
        // dt already includes the selected playback and local flow scales.
        self.progress = (self.progress + delta / (0.1 * cycle)) % 1.;
        self.phase = drive.phase.unwrap_or(self.progress as f32);
        self.stage = match self.phase {
            p if p < 0.24 => "transit",
            p if p < 0.38 && !drive.ctc => "rolling",
            p if p < 0.48 => {
                if drive.ctc {
                    "arrest"
                } else {
                    "adhesion"
                }
            }
            _ if !drive.cross => "arrest",
            p if p < 0.80 => {
                if drive.ctc {
                    "extravasation"
                } else {
                    "diapedesis"
                }
            }
            _ => {
                if drive.ctc {
                    "founder"
                } else {
                    "migration"
                }
            }
        }
    }
    pub fn mask(&self, focus: [f64; 3], d: f64, mode: f32) -> [f32; 8] {
        let scale = 1e-6 / d as f32;
        let mut c = mul(coord(self.origin, focus), scale);
        let mut size = scale * if self.drive.ctc { 38. } else { 21. };
        if mode == 2. {
            let x = self.passage();
            let inside = self.rest() * (1. - x).cbrt();
            let r = self.links.iter().map(|s| s.r * 0.91).fold(inside, f32::min);
            size = scale
                * if r > 0.05 {
                    capsule_length(inside, r) * 0.5 + 3.0
                } else {
                    0.
                };
            c = add(c, mul(self.at(self.position()), scale));
        }
        [
            c[0],
            c[1],
            c[2],
            self.radius * scale,
            self.axis[0] * size,
            self.axis[1] * size,
            self.axis[2] * size,
            if size > 0. { mode } else { 0. },
        ]
    }

    fn position(&self) -> f32 {
        let p = self.phase;
        let u = if self.drive.ctc {
            ramp(p / 0.32)
        } else {
            0.85 * ramp(p / 0.26) + 0.15 * ramp((p - 0.26) / 0.13)
        };
        self.travel * (u - 1.)
    }
    fn passage(&self) -> f32 {
        if self.drive.cross {
            ramp((self.phase - 0.48) / 0.32)
        } else {
            0.
        }
    }
    // Put the tracked vessel at the growing edge rather than the middle
    // of the existing colony's parenchymal replacement mask.
    pub fn margin(&self, radius: f32) -> [f64; 3] {
        let dist = radius as f64 + (self.radius as f64 + 8.) * 1e-6;
        std::array::from_fn(|k| self.origin[k] + self.outward[k] as f64 * dist)
    }
    fn geometry(&self) -> Mesh {
        let mut m = Mesh::default();
        let p = self.phase;
        let ctc = self.drive.ctc;
        let rest = self.rest();
        let body = if ctc { 0xff249e } else { 0x4efbff };
        let nucleus = if ctc { 0x6e1c86 } else { 0x31439b };
        let x = self.passage();
        let drift = ramp((p - 0.8) / 0.2);
        let roll = if ctc { 0. } else { ramp((p - 0.21) / 0.17) };
        let pos = self.position();
        let radius = self.links.iter().map(|s| s.r).fold(self.radius, f32::min);
        let inside = rest * (1. - x).cbrt();
        let r = (radius * 0.91).min(inside);
        let h = if r > 0. {
            (capsule_length(inside, r) * 0.5 - r).max(0.)
        } else {
            0.
        };
        let shift = mul(
            self.outward,
            (radius - r - 0.10).max(0.) * (roll + x).min(1.),
        );
        let axial = |a: f32| add(self.at(pos + a), shift);
        let side = unit(cross(self.axis, self.outward));
        if r > 0.05 {
            // Rounded capsule swept along the connected vessel centreline.
            let n = ((5. * h / r.max(0.8)).ceil() as usize).clamp(1, 62);
            if h < 0.15 {
                m.ball(axial(0.), r, body);
            } else {
                for j in 0..=n {
                    let a = -h + 2. * h * j as f32 / n as f32;
                    let center = axial(a);
                    let t = unit(sub(axial(a + 0.3), axial(a - 0.3)));
                    m.shape(
                        center,
                        t,
                        [r * if j == 0 || j == n { 1. } else { 1.20 }, r, r],
                        body,
                    );
                }
            }
        }
        let gate = mul(self.outward, self.radius);
        let exit = rest * x.cbrt();
        let outside = add(
            gate,
            mul(self.outward, exit + drift * if ctc { 1.5 } else { 8. }),
        );
        if exit > 0.05 {
            m.ball(outside, exit, body);
        }
        // A single nucleus (or three staggered lobes) follows the neck.
        // Never put a second complete nucleus in the leading lobe.
        let count = if ctc { 1 } else { 3 };
        for j in 0..count {
            let z = j as f32 - (count - 1) as f32 * 0.5;
            let u = ramp((x - 0.30 - 0.18 * z) / 0.44);
            let tail = add(axial(z * 0.57 * (h + r)), mul(side, r * 0.65));
            let lead = add(
                outside,
                add(
                    mul(side, exit * if ctc { 0.51 } else { 0.73 }),
                    mul(self.axis, z * exit * 0.43),
                ),
            );
            let throat = add(gate, mul(side, 1.1));
            let blend = |a: V, b: V, q: f32| add(a, mul(sub(b, a), q));
            let (pos, rr) = if u < 0.5 {
                (
                    blend(tail, throat, u * 2.),
                    (1. - 2. * u) * r * if ctc { 0.67 } else { 0.39 } + 2. * u * 0.97,
                )
            } else {
                (
                    blend(throat, lead, u * 2. - 1.),
                    (2. - 2. * u) * 0.97 + (2. * u - 1.) * exit * if ctc { 0.64 } else { 0.316 },
                )
            };
            m.shape(
                pos,
                self.axis,
                [rr * (1. + 0.36 * (1. - u)), rr, rr],
                nucleus,
            );
            if ctc && u > 0.8 {
                m.ball(
                    add(pos, mul(side, rr * 0.92)),
                    rr * 0.2 * ramp((u - 0.8) * 5.),
                    0xffc369,
                );
            }
        }
        if x > 0. && x < 1. {
            let neck = if ctc { 2.2 } else { 1.48 } * (4. * x * (1. - x)).sqrt();
            m.rod(axial(0.), gate, neck, body);
            m.rod(gate, outside, neck, body);

            m.ball(gate, neck, body);
            // Short endothelial lips flank the crossing (no assumed
            // continuous basement membrane for the hepatic sinusoid).
            for sign in [-1., 1.] {
                let c = add(gate, mul(self.axis, sign * (neck + 0.58)));
                m.shape(c, side, [1.65, 0.48, 0.54], 0xfdd27a);
            }
        }
        if ctc && self.drive.cross && drift > 0. {
            // Small founder group, supported by the existing lesion only.
            for sign in [-1., 1.] {
                let r = rest * 0.57 * drift * self.drive.burden.cbrt();
                let p = add(outside, mul(self.axis, sign * (exit + 0.85 * r)));
                m.ball(p, r, body);
                m.ball(add(p, mul(side, 0.53 * r)), r * 0.63, nucleus);
            }
        }
        m
    }
}

#[cfg(test)]
mod trafficking_tests {
    use super::*;
    #[test]
    fn directional_beds_no_shortcuts() {
        let drive = Drive {
            ctc: true,
            flux: 0.5,
            cross: true,
            proxy: false,
            burden: 0.1,
            phase: None,
        };
        let link = |x: f32, y: f32| {
            (
                [0; 3],
                0,
                Link {
                    a: [x, 0., 0.],
                    b: [y, 0., 0.],
                    r: 3.5,
                    speed: 220.,
                },
            )
        };
        let select = |v: &[_]| Event::select("tissue.lung.l4", drive, [0.; 3], [0., 0., 1.], v);
        assert!(select(&[link(-40., -10.), link(-9., 20.)]).is_none());
        assert!(select(&[link(-40., 0.), link(40., 0.)]).is_none());
        let mut e = select(&[link(-40., 0.), link(0., 40.)]).unwrap();
        assert_eq!(e.links.len(), 2);
        let r = 0.91 * 3.5;
        let len = capsule_length(7.5, r);
        assert!(
            ((len - 2. * r) * r * r + 4. * r * r * r / 3. - 4. * 7.5f32.powi(3) / 3.).abs() < 0.001
        );
        for ctc in [true, false] {
            for phase in 0..=512 {
                let drive = Drive {
                    phase: Some(phase as f32 / 512.),
                    ctc,
                    ..drive
                };
                e.advance(drive, 0.);
                let m = e.geometry();
                assert!(!m.instances.is_empty() && m.instances.len() < 96);
                assert!(m.instances.iter().flatten().all(|v| v.is_finite()));
            }
        }
        e.advance(
            Drive {
                cross: false,
                phase: Some(0.69),
                ..drive
            },
            0.,
        );
        assert_eq!(e.stage, "arrest");
        e.advance(drive, 0.4);
        let a = e.phase;
        e.advance(drive, 0.);
        assert_eq!(a, e.phase);
    }
    #[test]
    fn local_recruitment_and_marrow_are_distinct() {
        let p=Profile::parse(r#"{"bone":{"micro_colony_burden":0.31,"vascular_leakiness":0.2},"bone_marrow":{"marrow_neutropenia":0.5},"skin":{"incision_wound":0.4},"lungs":{"macrophage_pigment_load":0.8}}"#).unwrap();
        let plan = crate::flow::CellPlan::default();
        let r = p.get("tissue.bone_spongy.l4").unwrap();
        assert_eq!((r.burden, r.marrow), (0.31, 0.5));
        assert!(r.drive("tissue.bone_spongy.l4", &plan).is_none());
        assert!(
            p.get("skin.l4.epidermis_cells")
                .unwrap()
                .drive("skin.l4.epidermis_cells", &plan)
                .unwrap()
                .proxy
        );
        assert!(p
            .get("tissue.lung.l4")
            .unwrap()
            .drive("tissue.lung.l4", &plan)
            .is_none());
        let overrides = Profile::parse(
            r#"{"bone":{"micro_colony_burden":0.4},"bone_marrow":{"micro_colony_burden":0.1}}"#,
        )
        .unwrap();
        assert_eq!(overrides.get("tissue.bone_spongy.l4").unwrap().burden, 0.1);
    }
}

impl Traffic {
    // The same unit ellipsoids as the overlay. A hit never inherits a
    // generator's HPA, oxygen or drug identifier.
    pub fn pick(&self, o: [f64; 3], dir: [f64; 3]) -> Option<(f64, String, String)> {
        self.uni?;
        let e = self.event.as_ref()?;
        let origin = coord(o, e.origin);
        let dir = dir.map(|x| x as f32);
        let mesh = e.geometry();
        let mut best = f32::MAX;
        for a in &mesh.instances {
            let center = mul([a[3], a[7], a[11]], 1e6);
            let mut ray = [0.; 3];
            let mut point = [0.; 3];
            for j in 0..3 {
                let axis = mul([a[j], a[j + 4], a[j + 8]], 0.5e6);
                let inverse = mul(axis, dot(axis, axis).max(1e-12).recip());
                ray[j] = dot(dir, inverse);
                point[j] = dot(sub(origin, center), inverse);
            }
            let len = dot(ray, ray);
            if len < 1e-12 {
                continue;
            }
            let u = -dot(ray, point) / len;
            let d = add(point, mul(ray, u));
            let r = 1. - dot(d, d);
            if r >= 0. && u > 0. {
                best = best.min((u - (r / len).sqrt()).max(0.));
            }
        }
        if best == f32::MAX {
            return None;
        }
        let kind = if e.drive.ctc {
            "Circulating tumour cell"
        } else {
            "Neutrophil"
        };
        let label = if e.drive.proxy {
            "local injury proxy"
        } else {
            "illustrative"
        };
        Some((
            best as f64 * 1e-6,
            format!("{kind} · {} · {label}", e.stage),
            "traffic|illustrative".into(),
        ))
    }
}
