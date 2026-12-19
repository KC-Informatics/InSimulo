//! E4: tile generator runtime. Pure Rust, native-tested. A generator is a folder (`generator.json` + templates) plus one
//! module here; the runtime reads every number from `generator.json`.
pub mod batch;
pub mod spatial;
pub mod molecular;
pub mod cell_l5_organelles;
pub mod cell_l6_molecular;
pub mod skeletal_l5_sarcomere;
pub mod drugflow;
pub mod geom;
pub mod heart_l3;
pub mod heart_l4;
pub mod heart_l5;
pub mod heart_tissue;
pub mod hair_l2;
pub mod kidney_l3;
pub mod kidney_l4;
pub mod kidney_ptc;
pub mod kidney_tissue;
pub mod microflow;
pub mod output;
pub mod oxygen;
pub mod plan;
pub mod recipe;
pub mod skin_l3;
pub mod skin_l4;
pub mod skin_tissue;
pub mod spec;

use batch::Batch;
use std::collections::HashMap;

/// What a generator may ask the body (contract section 4): fields and inside / outside.
pub trait BodyQuery {
    /// Sample a named field (trilinear, f64) at a world point; None when the field is not loaded. Components follow the
    /// field's header; unused ones are 0. NaN outside the structure.
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]>;
    /// Is the world point inside the structure the generator applies to (from `signed_distance` when the field exists)?
    fn inside(&self, p: [f64; 3]) -> bool;
    /// A distance r >= 0 such that every point within r of `p` is certainly inside (0 when unknown or `p` is outside).
    /// Lets a generator skip per-point inside tests along a long line that runs deep in the structure.
    fn inside_margin(&self, _p: [f64; 3]) -> f64 {
        0.0
    }
    /// The skin queries (signed distance, normal, site class) when this body carries the skin fields.
    fn skin(&self) -> Option<&dyn skin_tissue::SkinQuery> {
        None
    }
    /// The sex of the subject when the host told the generator (per-subject blood flow and oxygen); None when unknown.
    fn male(&self) -> Option<bool> {
        None
    }
}

/// A template mesh in its own units (what `.glb` templates hold).
#[derive(Clone, Debug, Default)]
pub struct TemplateData {
    pub pos: Vec<f32>,
    pub idx: Vec<u32>,
}

impl TemplateData {
    pub fn radius(&self) -> f64 {
        self.pos.chunks_exact(3).map(|p| ((p[0] as f64).powi(2) + (p[1] as f64).powi(2) + (p[2] as f64).powi(2)).sqrt()).fold(0.0, f64::max)
    }
    /// Signed volume of the closed mesh (as `templatelib.volume`).
    pub fn volume(&self) -> f64 {
        let p = |i: u32| {
            let i = i as usize * 3;
            [self.pos[i] as f64, self.pos[i + 1] as f64, self.pos[i + 2] as f64]
        };
        let mut s = 0.0;
        for t in self.idx.chunks_exact(3) {
            let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
            let cr = [b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2], b[0] * c[1] - b[1] * c[0]];
            s += a[0] * cr[0] + a[1] * cr[1] + a[2] * cr[2];
        }
        s / 6.0
    }
}

pub struct GenInit<'a> {
    pub spec: &'a spec::GenSpec,
    pub templates: &'a HashMap<String, TemplateData>,
    /// id of the structure this generator instance serves (it is part of every seed: `ventricle_l` / `heart_ventricle_l`)
    pub structure_id: &'a str,
    /// the spec of the generator named by `spec.shared_id` (L3 shares the tissue parameters of L4), when the host has it
    pub shared: Option<&'a spec::GenSpec>,
}

/// One generator: a pure function of (tile address, body queries, its own generator.json).
pub trait TileGenerator {
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch>;
    /// A viewer can show a partially constructed tile with a visible warning.
    /// Offline validation still calls generate and requires the full result.
    fn preview(&self, body: &dyn BodyQuery, tile: [i64;3]) -> (Vec<Batch>, Option<String>) {
        (self.generate(body,tile),None)
    }
    /// A search may skip a tile only when the generator can exclude the
    /// requested cell. Rendered tiles always go through generate().
    fn may_have_podocytes(&self, _body: &dyn BodyQuery, _tile: [i64; 3]) -> bool { true }
    /// The world seed (`global_seed` of the vectors); only the skin generators take one, the viewer uses 0.
    fn set_global_seed(&mut self, _seed: i64) {}
    /// Tissue with canals that its cells ring (compact bone: Haversian canals, osteocytes around them): the canal nearest to
    /// `p` as (the point of its axis nearest `p`, the axis direction, unit). None for every other tissue.
    fn canal_near(&self, _body: &dyn BodyQuery, _p: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
        None
    }
}


/// The body as a generator sees it, answered from the loaded field files of one generator. The three fields the
/// generators use most are kept as direct references (no string hashing per sample). Inside / outside is
/// `signed_distance < 0` when that field is loaded, otherwise (interim, until the package carries it) "wall_depth is
/// defined".
pub struct FieldBody<'a> {
    fields: HashMap<&'a str, &'a crate::field::Field>,
    wd: Option<&'a crate::field::Field>,
    fd: Option<&'a crate::field::Field>,
    sd: Option<&'a crate::field::Field>,
    cmd: Option<&'a crate::field::Field>,
    ta: Option<&'a crate::field::Field>,
    ta0: Option<&'a crate::field::Field>,
    skin: Option<skin_tissue::FieldSkin<'a>>,
    male: Option<bool>,
}

impl<'a> FieldBody<'a> {
    pub fn new(fields: &'a HashMap<String, crate::field::Field>) -> Self {
        let mut b = Self::from_refs(fields.iter().map(|(k, v)| (k.as_str(), v)).collect(), None, false);
        b.male = None;
        b
    }
    /// From borrowed fields (the host shares one copy of a big field between generators). `site` is the skin_site grid and
    /// `male` the sex of the subject (the skin model has sex dependent thicknesses); the skin queries exist when
    /// `signed_distance` and the site grid are both there.
    pub fn from_refs(fields: HashMap<&'a str, &'a crate::field::Field>, site: Option<&'a skin_tissue::SiteGrid>, male: bool) -> Self {
        let sd = fields.get("signed_distance").copied();
        let skin = match (sd, site) {
            (Some(a), Some(b)) => Some(skin_tissue::FieldSkin::new(a, b, male)),
            _ => None,
        };
        FieldBody {
            wd: fields.get("wall_depth").copied(),
            fd: fields.get("fibre_dir").copied(),
            sd,
            cmd: fields.get("cortico_medullary_depth").copied(),
            ta: fields.get("tissue_axis").copied(),
            ta0: fields.get("tissue_axis0").copied(),
            skin,
            fields,
            male: Some(male),
        }
    }
}

impl BodyQuery for FieldBody<'_> {
    fn skin(&self) -> Option<&dyn skin_tissue::SkinQuery> {
        self.skin.as_ref().map(|s| s as &dyn skin_tissue::SkinQuery)
    }
    fn male(&self) -> Option<bool> {
        self.male
    }
    #[inline]
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
        match name {
            "signed_distance" => self.sd.map(|f| f.sample(p)),
            "wall_depth" => self.wd.map(|f| f.sample(p)),
            "fibre_dir" => self.fd.map(|f| f.sample(p)),
            "cortico_medullary_depth" => self.cmd.map(|f| f.sample(p)),
            "tissue_axis" => self.ta.map(|f| f.sample(p)),
            "tissue_axis0" => self.ta0.map(|f| f.sample(p)),
            _ => self.fields.get(name).map(|f| f.sample(p)),
        }
    }
    fn inside_margin(&self, p: [f64; 3]) -> f64 {
        match self.sd {
            // signed distance is 1-Lipschitz up to the trilinear interpolation: half of the depth, less one grid step
            Some(sd) => {
                let v = sd.sample1(p);
                if v < 0.0 {
                    ((-v) - sd.spacing()).max(0.0) * 0.5
                } else {
                    0.0
                }
            }
            None => 0.0,
        }
    }
    #[inline]
    fn inside(&self, p: [f64; 3]) -> bool {
        if let Some(sd) = self.sd {
            return sd.sample1(p) < 0.0;
        }
        match self.wd {
            Some(w) => w.sample1(p).is_finite(),
            None => false,
        }
    }
}

pub type Maker = fn(&GenInit) -> Result<Box<dyn TileGenerator>, String>;

/// Registry: generator id -> its Rust module. A new tile generator = a folder + one line here.
pub fn registry(id: &str) -> Option<Maker> {
    match id {
        "demo.primitives" => Some(demo::make),
        "heart.l3.myocardial_architecture" => Some(heart_l3::make),
        "heart.l4.cardiomyocyte_and_capillary" => Some(heart_l4::make),
        "heart.l5.organelles_and_capillary_lumen" => Some(heart_l5::make),
        "hair.l2.shafts" => Some(hair_l2::make),
        "kidney.l3.nephrons_and_vessels" => Some(kidney_l3::make),
        "kidney.l4.glomerulus_and_tubule_wall" => Some(kidney_l4::make),
        "skin.l3.layers_and_appendages" => Some(skin_l3::make),
        "skin.l4.epidermis_cells" => Some(skin_l4::make),
        // every generator described by a tissue recipe (tools/make_recipes.py) runs the one generic module
        x if x.starts_with("tissue.") => Some(recipe::make),
        _ => None,
    }
}

pub mod demo;
