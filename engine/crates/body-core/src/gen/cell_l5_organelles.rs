//! A deterministic cutaway in one generated parent, in nanometres until composition.
//! Counts are display quotas, never estimates of abundance. The reference window
//! shows one meridional slab (organelle centre depth ±0.2 R, central 20%
//! of diameter). Each rough cisterna has 11 ribosome packets and a terminal
//! shows 12 vesicles. See cell_l6_molecular for nested lipid thinning.
//! Numerical references: data/routes/cell_interior/records.json (org.npc,
//! mem.pm.bilayer_thickness, cyto.actin, cyto.microtubule). Shapes are
//! illustrative envelopes, not atom coordinates or source-specific structures.
use crate::{
    genseed::{cell_seed, uniform},
    kcmath::sincos,
    math::{v3, V3},
};
use serde::{Deserialize, Serialize};
use std::f64::consts::TAU;

pub const ID: &str = "cell.l5.organelles";
pub const VERSION: u32 = 1;
pub const LIMIT: usize = 8192;
pub const X: V3 = v3(1., 0., 0.);
pub const Y: V3 = v3(0., 1., 0.);
pub const Z: V3 = v3(0., 0., 1.);

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Profile {
    pub row: &'static str,
    pub generator: &'static str,
    pub kind: &'static str,
    pub mito: u8,
    pub rer: u8,
    pub granules: u8,
    pub surface: &'static str,
}
macro_rules! profile {
    ($r:literal,$g:literal,$k:literal,$m:literal,$e:literal,$s:literal,$p:literal) => {
        Profile {
            row: $r,
            generator: $g,
            kind: $k,
            mito: $m,
            rer: $e,
            granules: $s,
            surface: $p,
        }
    };
}
// The first 24 entries follow the served progress matrix. Alternative
// parents have their own gates, including two distinct nephron domains.
pub const PROFILES: &[Profile] = &[
    profile!(
        "skin",
        "skin.l4.epidermis_cells",
        "keratinocyte_spinous",
        3,
        5,
        6,
        "desmosome"
    ),
    profile!(
        "heart_lv",
        "heart.l4.cardiomyocyte_and_capillary",
        "ventricular_cardiomyocyte",
        8,
        2,
        0,
        "cardiac_myocyte"
    ),
    profile!(
        "heart_other",
        "tissue.myocardium_solid.l4",
        "cardiomyocyte",
        7,
        2,
        1,
        "cardiac_myocyte"
    ),
    profile!(
        "airway",
        "tissue.airway.l4",
        "ciliated_cell",
        6,
        4,
        3,
        "ciliary_base"
    ),
    profile!(
        "small_intestine",
        "tissue.small_intestine.l4",
        "enterocyte",
        6,
        4,
        3,
        "microvilli"
    ),
    profile!("colon", "tissue.colon.l4", "goblet_cell", 3, 7, 16, "mucin"),
    profile!(
        "bladder",
        "tissue.bladder.l4",
        "umbrella_cell",
        3,
        3,
        10,
        "uroplakin"
    ),
    profile!(
        "cartilage",
        "tissue.cartilage.l4",
        "chondrocyte",
        3,
        6,
        9,
        "matrix_export"
    ),
    profile!(
        "thyroid",
        "tissue.thyroid.l4",
        "thyroid_follicular_cell",
        4,
        7,
        10,
        "colloid"
    ),
    profile!(
        "lymphoid",
        "tissue.lymphoid.l4",
        "lymphocyte",
        2,
        2,
        2,
        "lymphocyte"
    ),
    profile!(
        "spinal_cord",
        "tissue.spinal_cord.l4",
        "motor_neuron",
        6,
        7,
        3,
        "neuronal"
    ),
    profile!(
        "cerebellum",
        "tissue.cerebellum.l4",
        "purkinje_cell",
        6,
        6,
        4,
        "neuronal"
    ),
    profile!(
        "uterus",
        "tissue.uterus.l4",
        "smooth_muscle_cell",
        4,
        3,
        2,
        "caveolae"
    ),
    profile!(
        "prostate",
        "tissue.prostate.l4",
        "prostatic_secretory_cell",
        4,
        7,
        12,
        "secretion"
    ),
    profile!(
        "muscle",
        "tissue.skeletal_muscle.l4",
        "skeletal_muscle_fibre",
        7,
        2,
        0,
        "skeletal_myocyte"
    ),
    profile!(
        "bone",
        "tissue.bone.l4",
        "osteocyte",
        3,
        3,
        3,
        "canalicular"
    ),
    profile!(
        "liver",
        "tissue.liver.l4",
        "hepatocyte",
        6,
        8,
        6,
        "hepatic_er"
    ),
    profile!(
        "kidney",
        "kidney.l4.glomerulus_and_tubule_wall",
        "proximal_tubule_epithelial_cell",
        8,
        4,
        7,
        "brush_border"
    ),
    profile!(
        "vessels",
        "tissue.aorta.l4",
        "endothelial_cell",
        2,
        4,
        6,
        "endothelial"
    ),
    profile!(
        "lung",
        "tissue.lung.l4",
        "type_ii_pneumocyte",
        4,
        6,
        9,
        "lamellar"
    ),
    profile!("brain", "tissue.cortex.l4", "axon", 1, 0, 12, "active_zone"),
    profile!(
        "gut",
        "tissue.stomach.l4",
        "parietal_cell",
        8,
        4,
        9,
        "canaliculus"
    ),
    profile!(
        "eye",
        "tissue.retina.l4",
        "retinal_pigment_epithelial_cell",
        5,
        5,
        9,
        "retinal"
    ),
    profile!(
        "other",
        "tissue.pancreas.l4",
        "acinar_cell",
        5,
        8,
        12,
        "zymogen"
    ),
    profile!(
        "kidney",
        "kidney.l4.glomerulus_and_tubule_wall",
        "podocyte",
        3,
        4,
        2,
        "slit_diaphragm"
    ),
    profile!(
        "heart_lv",
        "heart.l5.organelles_and_capillary_lumen",
        "sarcomere_prism",
        8,
        2,
        0,
        "cardiac_myocyte"
    ),
    profile!(
        "heart_other",
        "tissue.myocardium_chamber.l4",
        "cardiomyocyte",
        7,
        2,
        1,
        "cardiac_myocyte"
    ),
    profile!(
        "uterus",
        "tissue.uterine_wall.l4",
        "endometrial_glandular_cell",
        4,
        6,
        10,
        "secretion"
    ),
    profile!(
        "prostate",
        "tissue.prostate_acini.l4",
        "prostatic_secretory_cell",
        4,
        7,
        12,
        "secretion"
    ),
    profile!(
        "brain",
        "tissue.cortex.l4",
        "pyramidal_neuron",
        5,
        7,
        3,
        "neuronal"
    ),
    profile!(
        "vessels",
        "tissue.artery.l4",
        "endothelial_cell",
        2,
        4,
        6,
        "endothelial"
    ),
    profile!(
        "vessels",
        "tissue.vein.l4",
        "endothelial_cell",
        2,
        4,
        6,
        "endothelial"
    ),
    profile!(
        "gut",
        "tissue.stomach.l4",
        "chief_cell",
        4,
        7,
        12,
        "zymogen"
    ),
    profile!(
        "skin",
        "skin.l4.epidermis_cells",
        "keratinocyte_basal",
        4,
        4,
        3,
        "desmosome"
    ),
    profile!(
        "eye",
        "tissue.retina.l4",
        "cone_photoreceptor",
        6,
        3,
        6,
        "retinal"
    ),
    // These match resident batch kinds. Keep the original guide order above.
    profile!(
        "kidney",
        "tissue.renal_medulla.l4",
        "collecting_duct_principal_cell",
        6,
        3,
        4,
        "collecting_duct"
    ),
    profile!(
        "vessels",
        "tissue.aorta.l4",
        "erythrocyte",
        0,
        0,
        0,
        "red_cell"
    ),
    profile!(
        "vessels",
        "tissue.aorta.l4",
        "platelet",
        2,
        0,
        5,
        "platelet"
    ),
    profile!("bone", "tissue.bone.l4", "osteoblast", 4, 6, 7, "osteoid"),
    profile!(
        "other",
        "tissue.pancreas.l4",
        "pancreatic_islet_cell",
        5,
        6,
        10,
        "islet"
    ),
    profile!(
        "airway",
        "tissue.airway.l4",
        "plasma_cell",
        3,
        7,
        9,
        "antibody_export"
    ),
    profile!(
        "brain",
        "tissue.cortex.l4",
        "cortical_interneuron",
        5,
        4,
        4,
        "postsynaptic"
    ),
    profile!(
        "brain",
        "tissue.cortex.l4",
        "microglia",
        4,
        2,
        3,
        "microglia"
    ),
    profile!("colon", "tissue.colon.l4", "colonocyte", 4, 4, 2, "crypt"),
    // Resolve existing L4 tags. One selected parent at a time, no
    // additional L4 populations or overlapping fields on screen.
    profile!("eye","tissue.retina.l4","rod_photoreceptor",0,0,0,"rod_discs"),
    profile!("spinal_cord","tissue.spinal_cord.l4","myelinated_axon",0,0,0,"axon_shaft"),
    profile!("lung","tissue.lung.l4","type_i_pneumocyte",2,1,0,"gas_exchange"),
    profile!("lung","tissue.lung.l4","alveolar_macrophage",4,3,5,"phagocyte"),
    profile!("liver","tissue.liver.l4","kupffer_cell",4,4,6,"phagocyte"),
    profile!("liver","tissue.liver.l4","hepatic_sinusoid",2,2,0,"fenestrated"),
    profile!("liver","tissue.liver.l4","interlobular_bile_duct",5,4,3,"bile_duct"),
    profile!("kidney","kidney.l4.glomerulus_and_tubule_wall","thick_ascending_limb_cell",8,2,0,"salt_transport"),
    profile!("kidney","kidney.l4.glomerulus_and_tubule_wall","distal_convoluted_tubule_cell",7,3,0,"salt_transport"),
    profile!("brain","tissue.cortex.l4","astrocyte",4,2,0,"glial"),
    profile!("small_intestine","tissue.small_intestine.l4","goblet_cell",3,6,14,"mucin"),
    profile!("small_intestine","tissue.small_intestine.l4","paneth_cell",4,7,10,"secretion"),
];
impl Profile {
    pub fn muscle(self) -> bool {
        matches!(self.surface, "skeletal_myocyte" | "cardiac_myocyte")
    }
}
pub fn profile(generator: &str, kind: &str) -> Option<Profile> {
    PROFILES
        .iter()
        .copied()
        .find(|p| p.generator == generator && p.kind == kind)
}
#[derive(Deserialize, Serialize, Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
#[serde(deny_unknown_fields)]
pub struct Handle {
    pub subject: String,
    pub structure: String,
    pub generator: String,
    pub version: u32,
    pub tile: [i64; 3],
    pub batch: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub owner_seed: Option<String>,
    pub instance: u32,
    pub kind: String,
}
pub(super) fn parent_spec(generator: &str) -> Option<(u32, &'static [&'static str])> {
    include!(concat!(env!("OUT_DIR"), "/tissue_parents.rs"))
}

impl Handle {
    pub fn id(&self) -> String {
        serde_json::to_string(self).unwrap()
    }
    pub fn resolve(&self) -> Option<Profile> {
        if self
            .owner_seed
            .as_ref()
            .is_some_and(|s| s.parse::<u64>().is_err())
            || self.version == 0
            || self.structure.is_empty()
            || !matches!(self.subject.as_str(), "male_ref" | "female_ref")
        {
            return None;
        }
        let p = profile(&self.generator, &self.kind)?;
        let (version, structures) = parent_spec(&self.generator)?;
        if self.version != version || structures.binary_search(&self.structure.as_str()).is_err() {
            return None;
        }
        if matches!(
            (self.subject.as_str(), p.row),
            ("male_ref", "uterus") | ("female_ref", "prostate")
        ) {
            return None;
        }
        Some(p)
    }
}
#[derive(Clone, Debug)]
pub struct Parent {
    pub handle: Handle,
    pub profile: Profile,
    pub origin: V3,
    pub axes: [V3; 3],
    pub radius: f64,
    pub seed: u64,
    pub specialised: bool,
}
pub fn vec(a: [f64; 3]) -> V3 {
    v3(a[0], a[1], a[2])
}
impl Parent {
    pub fn new(handle: Handle, origin: V3, x: V3, y: V3, radius: f64) -> Option<Self> {
        let profile = handle.resolve()?;
        let x = x.norm();
        let z = x.cross(y.norm()).norm();
        if !origin.arr().iter().all(|v| v.is_finite() && v.abs() < 10.)
            || !(z.len() > 0.99)
            || !(100.0..=2e6).contains(&radius)
        {
            return None;
        }
        let seed = cell_seed(0, ID, &handle.id(), 0, 0, 0, 0);
        // Real membrane landmarks retain the parent half-axis. Restrict
        // display extents independently, without translating the membrane.
        let radius = if profile.surface == "active_zone" {
            radius.min(500.)
        } else {
            radius
        };
        Some(Self {
            handle,
            profile,
            origin,
            axes: [x, z.cross(x), z],
            radius,
            seed,
            specialised: false,
        })
    }
    pub fn direction(&self, p: V3) -> V3 {
        self.axes[0] * p.x + self.axes[1] * p.y + self.axes[2] * p.z
    }
    pub fn world(&self, p: V3) -> V3 {
        self.origin + self.direction(p) * 1e-9
    }
    pub fn local(&self, p: V3) -> V3 {
        let d = (p - self.origin) * 1e9;
        vec(self.axes.map(|a| a.dot(d)))
    }
    pub fn site(&self, level: u8) -> V3 {
        if self.profile.surface == "rod_discs" {
            return Y * (self.radius - if level == 6 { 6. } else { 170. });
        }
        if self.profile.muscle() {
            return X * 600.;
        }
        // Match the actual surviving target in the cutaway (the exclusion
        // pass can remove individual ER profiles). The specialised L6 plane
        // touches the surface of the very same L5 object.
        if self.specialised && matches!(self.profile.surface, "hepatic_er" | "lamellar") {
            let mut slab = Scene::default();
            organelles(self, &mut slab);
            let er = self.profile.surface == "hepatic_er";
            let desired = if er { "smooth_er" } else { "lamellar_body" };
            let candidates: Vec<_> = slab.shapes.iter().filter(|q| q.name == desired).collect();
            if let Some(t) = candidates.get(if er {
                candidates.len() / 2
            } else {
                (candidates.len() / 10) * 5
            }) {
                let normal = if er { er_basis().1 } else { Y };
                return t.at + normal * t.radii.y;
            }
        }
        if level == 6 {
            return Y * self.radius;
        }
        if self.profile.surface == "active_zone" {
            return Y * (self.radius * 0.64);
        }
        // Each flight ends on an actual specialised region of the parent.
        let r = self.radius;
        match self.profile.surface {
            // AT1 sheets span tens of microns. Their caveolae and
            // transport vesicles lie within ~340 nm of the surface
            // regardless of span, so a fractional depth misses both.
            "gas_exchange" => Y * (r - 170.),
            "fenestrated" | "glial" | "phagocyte" => Y * (r*0.88),
            "salt_transport" => -Y*(r*0.74),
            "brush_border" | "microvilli" | "slit_diaphragm" | "ciliary_base" => Y * (r + 140.),
            "lamellar" | "mucin" | "zymogen" | "secretion" => v3(-0.10, 0.82, 0.02) * r,
            "hepatic_er" => v3(0.23, 0.32, 0.) * r,
            "neuronal" | "canaliculus" | "retinal" => {
                self.mito_centre(self.profile.mito as u64 / 2)
            }
            "lymphocyte" => v3(0., 0.37, 0.17) * r,
            _ if self.specialised && self.profile.rer > 0 => {
                let (n, nr) = self.nucleus();
                n + v3(
                    -0.07 * r,
                    nr + (155. + 72. * self.profile.rer as f64) * (r / 6900.).min(1.),
                    0.,
                )
            }
            _ => v3(-0.15, 0.34, 0.) * r,
        }
    }
    fn mito_centre(&self, i: u64) -> V3 {
        let ring = if self.profile.row == "lymphoid" {
            0.84
        } else {
            0.72
        };
        let angle = 0.12 + 2.85 * (i as f64 + 0.5) / self.profile.mito as f64;
        let (si, co) = sincos(angle);
        v3(co * ring, si * ring, 0.10 * uniform(self.seed, i) - 0.05) * self.radius
    }
    pub fn nucleus(&self) -> (V3, f64) {
        (
            -Y * (self.radius * 0.21),
            self.radius
                * if self.profile.row == "lymphoid" {
                    0.56
                } else {
                    0.37
                },
        )
    }
}
#[derive(Clone, Debug)]
pub struct Shape {
    pub name: &'static str,
    pub compartment: &'static str,
    pub at: V3,
    pub radii: V3,
    pub axes: [V3; 3],
    pub rgb: [f32; 3],
}
#[derive(Default)]
pub struct Scene {
    pub shapes: Vec<Shape>,
    pub clipped: bool,
}
pub type Color = [f32; 3];
pub const GOLD: Color = [0.97, 0.56, 0.12];
pub const CORAL: Color = [0.81, 0.23, 0.14];
pub const TEAL: Color = [0.08, 0.57, 0.54];
pub const BLUE: Color = [0.16, 0.38, 0.63];
pub const INK: Color = [0.23, 0.14, 0.37];
pub const LILAC: Color = [0.54, 0.42, 0.77];
pub const CREAM: Color = [0.94, 0.77, 0.52];
pub const MINT: Color = [0.38, 0.83, 0.68];
impl Scene {
    pub fn shape(
        &mut self,
        name: &'static str,
        c: &'static str,
        at: V3,
        radii: V3,
        axes: [V3; 3],
        rgb: Color,
    ) {
        if self.shapes.len() >= LIMIT {
            self.clipped = true;
            return;
        }
        self.shapes.push(Shape {
            name,
            compartment: c,
            at,
            radii,
            axes,
            rgb,
        })
    }
    pub fn egg(&mut self, n: &'static str, c: &'static str, p: V3, r: V3, col: Color) {
        self.shape(n, c, p, r, [X, Y, Z], col)
    }
    pub fn ball(&mut self, n: &'static str, c: &'static str, p: V3, r: f64, col: Color) {
        self.egg(n, c, p, v3(r, r, r), col)
    }
    pub fn rod(&mut self, n: &'static str, c: &'static str, a: V3, b: V3, r: f64, col: Color) {
        let d = b - a;
        let u = d.norm();
        if d.len() < 1e-6 {
            return;
        }
        let v = u.cross(if u.z.abs() < 0.9 { Z } else { Y }).norm();
        self.shape(
            n,
            c,
            (a + b) * 0.5,
            v3(d.len() * 0.5 + r, r, r),
            [u, v, u.cross(v)],
            col,
        )
    }
    pub fn ring(
        &mut self,
        n: &'static str,
        c: &'static str,
        p: V3,
        r: f64,
        w: f64,
        count: usize,
        col: Color,
    ) {
        for j in 0..count {
            let (s, t) = sincos(TAU * j as f64 / count as f64);
            self.ball(n, c, p + v3(t * r, s * r, 0.), w, col)
        }
    }
}
pub fn mitochondrion(s: &mut Scene, p: V3, scale: f64, folds: usize) {
    let v = |x, y, z| p + v3(x, y, z) * scale;
    s.egg(
        "outer_membrane",
        "mitochondrion",
        p,
        v3(730., 286., 172.) * scale,
        CORAL,
    );
    s.egg(
        "matrix",
        "mitochondrion",
        v(0., 0., 96.),
        v3(681., 242., 100.) * scale,
        [0.33, 0.095, 0.067],
    );
    for j in 0..folds {
        let x = 980. * ((j as f64 + 0.5) / folds as f64 - 0.5);
        let f = if j % 2 == 0 { 1. } else { -1. };
        for dx in [-17., 17.] {
            s.rod(
                "crista",
                "mitochondrion",
                v(x + dx, (164. + 12. * sincos(j as f64).0) * f, 223.),
                v(x + dx + 24., -95. * f, 224.),
                13. * scale,
                CREAM,
            )
        }
        s.ball(
            "crista_ridge",
            "mitochondrion",
            v(x + 24., -95. * f, 224.),
            25. * scale,
            GOLD,
        );
    }
}

/// A single cytoplasmic slab. Allocate non-overlapping sectors before
/// laying down details; the nuclear envelope and its rings share one owner.
pub fn organelles(parent: &Parent, s: &mut Scene) {
    // Outer segment and axon shaft lack an independent nucleus.
    if matches!(parent.profile.surface, "rod_discs" | "axon_shaft") {
        let r=parent.radius;
        if parent.profile.surface=="rod_discs" {
            for i in 0..12 {
                let d=Y*(r-31.*i as f64);
                for sign in [-1.,1.] {
                    s.egg("disc_membrane","rod_disc_membrane",d+Y*(sign*6.),v3(r.min(730.),2.4,r.min(620.)),MINT);
                }
            }
        } else {
            for k in -3..=3 {
                s.rod("axonal_track","axon_core",X*(-880.)+Y*(k as f64*r/5.),
                    X*880.+Y*(k as f64*r/5.),12.5,BLUE);
            }
            for sign in [-1.,1.] {
                s.rod("axolemma","afferent_axolemma",X*(-880.)+Y*(sign*r),
                    X*880.+Y*(sign*r),3.,MINT);
            }
        }
        return;
    }
    // Blood-cell parents never inherit a generic nucleus, ER or Golgi.
    if matches!(parent.profile.surface, "red_cell" | "platelet") {
        let r = parent.radius;
        for i in 0..32 {
            let (a, b) = sincos(TAU * i as f64 / 32.);
            s.ball(
                "membrane_rim",
                "cell_surface",
                v3(a * r, b * r, 0.),
                r * 0.1,
                CORAL,
            );
        }
        if parent.profile.surface == "platelet" {
            for k in 0..5 {
                let (a, b) = sincos(TAU * k as f64 / 5.);
                s.ball(
                    "secretory_granule",
                    "platelet_alpha_granule",
                    v3(a, b, 0.) * r * 0.55,
                    r * 0.14,
                    GOLD,
                );
            }
        } else {
            s.egg(
                "haemoglobin_pool",
                "erythrocyte_cytosol",
                V3::ZERO,
                v3(0.88, 0.88, 0.22) * r,
                CORAL,
            )
        }
        return;
    }
    build_slab(parent, s);
    if parent.profile.muscle() || parent.profile.surface == "active_zone" {
        return;
    }
    // Distinct compartments in this cutaway. Reject the part of a long
    // filament that would pass through a solid organelle, even if its centre
    // lies outside. The envelope and cristae belong to their own container.
    let (nc, nr) = parent.nucleus();
    let mut barriers = vec![(nc, v3(nr, nr, nr))];
    barriers.extend(
        s.shapes
            .iter()
            .filter(|q| q.name == "outer_membrane")
            .map(|q| (q.at, q.radii)),
    );
    s.shapes.retain(|item| {
        if !matches!(
            item.compartment,
            "cytosol" | "golgi" | "er_surface" | "surfactant"
        ) {
            return true;
        }
        let length = item.radii.x;
        let thickness = item.radii.y.max(item.radii.z);
        let a = item.axes[0] * length;
        barriers.iter().all(|(c, r)| {
            let scaled = |d: V3| {
                v3(
                    d.x / (r.x + thickness),
                    d.y / (r.y + thickness),
                    d.z / (r.z + thickness),
                )
            };
            let x = scaled(item.at - *c);
            let u = scaled(a);
            let t = if u.len2() > 1e-16 {
                (-x.dot(u) / u.len2()).clamp(-1., 1.)
            } else {
                0.
            };
            (x + u * t).len2() > 1.
        })
    });
}
// Tangent and outward normal of the displayed smooth ER tubules.
pub fn er_basis() -> (V3, V3) {
    let u = v3(0.13, 0.21, 0.05).norm();
    (u, Z.cross(u).norm())
}
fn build_slab(parent: &Parent, s: &mut Scene) {
    let p = parent.profile;
    let r = parent.radius;
    if p.muscle() {
        super::skeletal_l5_sarcomere::organelles(parent, s);
        return;
    }
    // Parent membrane rim at the same analytic surface as L6. These
    // contiguous arcs give the flight a physical landmark before individual
    // leaflets are resolved. Positive Y is extracellular.
    let step = (r / 24.).min(110.);
    for i in -14..14 {
        let point = |k: i32| super::cell_l6_molecular::sheet(k as f64 * step, 0., r).0 + Y * r;
        s.rod(
            "membrane_rim",
            "plasma_membrane",
            point(i),
            point(i + 1),
            2.2,
            MINT,
        );
    }
    let rnd = |i| uniform(parent.seed, i);
    if p.surface == "active_zone" {
        // Only an actual free tip of an axonal polyline may own this bouton.
        for i in 0..p.granules as u64 {
            let theta = i as f64 * 2.399963;
            let (si, co) = sincos(theta);
            let pos = v3(si * 0.53, 0.15 + 0.63 * rnd(100 + i), co * 0.28) * r;
            s.ball("synaptic_vesicle", "bouton", pos, 20., GOLD);
            s.ball("vesicle_lumen", "bouton", pos + Z * 9., 13., INK);
        }
        s.egg(
            "active_zone",
            "bouton",
            Y * (r - 8.),
            v3(r * 0.38, 8., r * 0.20),
            TEAL,
        );
        return;
    }
    let (nc, nr) = parent.nucleus();
    s.ball("nucleus", "nucleus", nc, nr, INK);
    s.egg(
        "nucleolus",
        "nucleus",
        nc + v3(0.19, 0.1, 0.88) * nr,
        v3(0.17, 0.19, 0.12) * nr,
        LILAC,
    );
    for j in 0..16 {
        let (si, co) = sincos(j as f64 * TAU / 16.);
        let pos = nc + v3(0.72 * co, 0.72 * si, 0.694) * nr;
        let u = v3(-si, co, 0.);
        let v = (pos - nc).norm().cross(u);
        for k in 0..8 {
            let (a, b) = sincos(TAU * k as f64 / 8.);
            s.ball(
                "nuclear_pore",
                "nuclear_envelope",
                pos + (u * a + v * b) * 46.,
                16.,
                CREAM,
            )
        }
    }
    // Perinuclear compartments use reserved arcs. Fractional size keeps the
    // illustrated mitochondria inside small cells without crossing the nucleus.
    let scale = (r / 6900.).min(1.);
    for i in 0..p.mito as u64 {
        let centre = parent.mito_centre(i);
        mitochondrion(s, centre, scale, if p.mito >= 6 { 10 } else { 6 });
    }
    // A longitudinal brush-border cut shares a structural actin core.
    if p.surface == "ciliary_base" {
        for j in -4..=4 {
            let b = v3(205. * j as f64, r - 72., 0.);
            s.rod("basal_body", "apical", b - Y * 300., b, 70., GOLD);
            s.rod(
                "axoneme",
                "cilium",
                b,
                b + v3(220., 4800., -125.),
                86.,
                MINT,
            );
        }
    }
    let cyto = "cytosol";
    let front = nc + Y * nr;
    for j in 0..p.rer as u64 {
        let pos = front + v3(-0.18 * r, (155. + 145. * j as f64) * scale, 0.);
        s.egg(
            "rough_er",
            cyto,
            pos,
            v3(0.25 * r, 42. * scale, 110. * scale),
            BLUE,
        );
        for i in -5..=5 {
            s.ball(
                "bound_80S",
                "er_surface",
                pos + v3(i as f64 * 0.04 * r, 43. * scale, 40. * scale),
                12.,
                CREAM,
            );
        }
    }
    for i in 0..5 {
        let pos = front + v3(r * 0.28, scale * (240. + i as f64 * 110.), 0.);
        for k in -4..=4 {
            let t = k as f64;
            s.egg(
                "golgi_cisterna",
                "golgi",
                pos + v3(t * r * 0.026, 5. * scale * t * t, 0.),
                v3(r * 0.036, 40. * scale, r * 0.048),
                TEAL,
            )
        }
        s.ball(
            "transport_vesicle",
            cyto,
            pos + X * (r * 0.15),
            43. * scale,
            MINT,
        );
    }
    for i in 0..p.granules as u64 {
        let pos = v3(
            -0.37 + 0.74 * (i % 8) as f64 / 7.,
            0.88 - 0.06 * (i / 8) as f64,
            0.03,
        ) * r;
        let rad = if p.surface == "lamellar" {
            250.
        } else {
            (r * 0.026).min(155.)
        };
        if p.surface == "lamellar" {
            s.ball(
                "SP_D_carrier",
                "secretory_vesicle_lumen",
                pos + Y * (rad + 30.),
                23.,
                MINT,
            );
            for k in 0..5 {
                let a = rad * (1. - k as f64 * 0.18);
                s.egg(
                    "lamellar_body",
                    "surfactant",
                    pos + Z * (k as f64 * rad * 0.075),
                    v3(a, a, a * 0.25),
                    if k % 2 == 0 { GOLD } else { INK },
                );
            }
        } else {
            if p.surface == "phagocyte" {
                s.ball("phagosome", cyto, pos, rad, LILAC);
            } else {
                s.ball("secretory_granule", cyto, pos, rad, GOLD)
            }
        }
    }
    for i in 0..4 {
        let c = v3(0.55, 0.08 + i as f64 * 0.082, 0.06) * r;
        s.ball("lysosome", cyto, c, r * 0.037, LILAC);
        if p.row == "liver" {
            s.ball("peroxisome", cyto, c - X * (0.10 * r), r * 0.037, MINT)
        }
    }
    for i in 0..if p.row == "liver" { 9 } else { 4 } {
        let a = v3(-0.53 + i as f64 * 0.035, 0.31, -0.11) * r;
        s.rod(
            "smooth_er",
            cyto,
            a,
            a + v3(0.13, 0.21, 0.05) * r,
            36. * scale,
            TEAL,
        )
    }
    for i in -2..=2 {
        let k = i as f64;
        s.rod(
            "microtubule",
            cyto,
            v3(-0.65, 0.25 + 0.035 * k, -0.16) * r,
            v3(0.56, 0.54 + 0.024 * k, -0.18) * r,
            12.5,
            MINT,
        );
        s.rod(
            "cortical_actin",
            cyto,
            v3(-0.25, 0.94, 0.021 * k) * r,
            v3(0.25, 0.94, 0.021 * k) * r,
            3.5,
            CORAL,
        )
    }
    // A thin meridional section through a gas-exchange leaflet. Sparse
    // caveolae sit on its cytoplasmic face, without AT2 lamellar bodies.
    if p.surface == "gas_exchange" {
        for i in -5..=5 {
            let x=i as f64*155.;
            let q=super::cell_l6_molecular::sheet(x,0.,r).0 + Y*r;
            s.ball("caveola","submembrane",q-Y*47.,35.,TEAL);
            s.ball("caveola_lumen","submembrane",q-Y*47.+Z*16.,23.,INK);
        }
        for i in -3..=3 {
            s.egg("transport_vesicle","attenuated_cytoplasm",
                v3(i as f64*231.,r-190.-rnd((460+i) as u64)*150.,35.),v3(59.,45.,40.),GOLD);
        }
    }
    if p.surface == "glial" {
        // Local rosettes rather than a uniform cytoplasmic fog.
        for i in 0..8 {
            let q = v3((i as f64-3.5)*167.,0.86*r+145.*rnd(500+i),0.);
            for j in 0..6 {
                let (a,b)=sincos(TAU*j as f64/6.);
                s.ball("glycogen","glial_cytoplasm",q+v3(36.*a,36.*b,0.),14.,GOLD);
            }
        }
    }
    if p.surface == "phagocyte" {
        for i in 0..p.granules as u64 {
            let q=v3(-0.37+0.74*i as f64/7.,0.88,0.03)*r;
            let d=(r*0.026).min(155.);
            for j in 0..5 {
                let (a,b)=sincos(TAU*j as f64/5.);
                s.ball("phagosome_cargo","phagosome",q+v3(0.45*a,0.45*b,0.86)*d,d*0.21,GOLD);
            }
        }
    }
    if p.surface == "salt_transport" {
        for k in -5..=5 {
            let a = v3(0.095*k as f64,-0.79,0.)*r;
            s.rod("basal_infolding","basolateral_membrane",a,a+Y*(0.18*r),6.,MINT);
            if k%2==0 {
                let centre=a+v3(0.0475,0.07,0.)*r;
                let size=v3(0.031,0.093,0.028)*r;
                s.egg("basal_mitochondrion","cytosol",centre,size,CORAL);
                for j in -3..=3 {
                    s.egg("basal_crista","mitochondrion",
                        centre+v3(0.,j as f64*0.021,0.024)*r,v3(0.024,0.004,0.006)*r,GOLD);
                }
            }
        }
    }
    if p.surface == "fenestrated" {
        for k in -4..=4 {
            s.egg("fenestra","fenestrated_endothelium",Y*r+X*(k as f64*160.),v3(48.,12.,48.),INK);
        }
    }
    if p.surface == "slit_diaphragm" {
        for k in -2..=2 {
            s.egg(
                "foot_process",
                "podocyte",
                Y * r + X * (k as f64 * 245.),
                v3(101., 265., 125.),
                LILAC,
            );
            s.rod(
                "nephrin_slit",
                "extracellular",
                Y * (r + 150.) + X * (k as f64 * 245. - 118.),
                Y * (r + 150.) + X * (k as f64 * 245. + 118.),
                7.,
                MINT,
            )
        }
    } else if matches!(p.surface, "brush_border" | "microvilli") {
        for i in -7..=7 {
            let x = i as f64 * 148.;
            let h = 850. + 95. * sincos(i as f64 * 1.6).0;
            s.rod(
                "actin_bundle",
                "apical",
                v3(x, r - 170., 22.),
                v3(x, r + h - 25., 22.),
                17.,
                GOLD,
            );
            s.rod(
                "microvillus",
                "apical",
                v3(x, r, 0.),
                v3(x, r + h, 0.),
                49.,
                MINT,
            )
        }
    }
}
