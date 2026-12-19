//! Generic appearance of a body: skin tone, per-site tint, hair colour, iris colour.
//!
//! Source: data/routes/skin/appearance.json (schema "kc-body-appearance v1"), served by engine/serve.py as
//! /data/routes/skin/appearance.json. `Appearance::builtin()` is a copy of that file (appearance_default.json) so the
//! viewer never depends on the fetch; `Appearance::parse` takes the served file and falls back to the built-in values
//! for any part that is missing or malformed (a half-written file must not break the viewer).
//!
//! Colour model (cheap, display only): the ten tones are a ladder of sRGB swatches keyed by `melanin_level`. A site
//! asks for the ladder at `melanin_level * site.melanin_scale` (palms and soles ~0.22: lighter; eyelid / genital
//! darker), linearly interpolated in linear RGB and clamped to the ends of the ladder; `redness` then pushes the colour
//! towards oxygenated blood (lips +0.72) or slightly away from it (negative). All results are LINEAR RGB for the shader.

use crate::anatomy::srgb_to_linear;
use serde::Deserialize;
use std::collections::HashMap;

/// Optical controls only. Inputs never modify physiology or anatomy.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BodyAgeAppearance {
    pub enabled: bool,
    pub skin_wrinkle_01: f64,
    pub forehead_wrinkle_01: f64,
    pub periorbital_wrinkle_01: f64,
    pub nasolabial_fold_01: f64,
    pub dermal_thinning_01: f64,
    pub lentigines_01: f64,
    pub hair_grey_01: f64,
    pub hair_density_scale: f64,
}

impl Default for BodyAgeAppearance {
    fn default() -> Self {
        Self {
            enabled: false,
            skin_wrinkle_01: 0.,
            forehead_wrinkle_01: 0.,
            periorbital_wrinkle_01: 0.,
            nasolabial_fold_01: 0.,
            dermal_thinning_01: 0.,
            lentigines_01: 0.,
            hair_grey_01: 0.,
            hair_density_scale: 1.,
        }
    }
}

impl BodyAgeAppearance {
    pub fn parse(json: &str) -> Result<Self, String> {
        // Deserialize directly, not via Value (which silently collapses duplicate keys).
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Off {
            enabled: bool,
        }
        if !json.trim_start().starts_with('{') {
            return Err("expected body ageing object".into());
        }
        let a: Self = match serde_json::from_str(json) {
            Ok(a) => a,
            Err(_) if matches!(serde_json::from_str(json), Ok(Off { enabled: false })) => {
                return Ok(Self::default());
            }
            Err(e) => return Err(e.to_string()),
        };
        if ![
            a.skin_wrinkle_01,
            a.forehead_wrinkle_01,
            a.periorbital_wrinkle_01,
            a.nasolabial_fold_01,
            a.dermal_thinning_01,
            a.lentigines_01,
            a.hair_grey_01,
        ]
        .iter()
        .all(|x| (0.0..=1.0).contains(x))
            || !(0.4..=1.0).contains(&a.hair_density_scale)
        {
            return Err("age appearance outside [0,1] or density outside [0.4,1]".into());
        }
        Ok(if a.enabled { a } else { Self::default() })
    }

    pub fn effective(self) -> bool {
        self.enabled && Self { enabled: false, ..self } != Self::default()
    }

    pub fn rows(self) -> [[f32; 4]; 2] {
        [
            [
                self.skin_wrinkle_01,
                self.forehead_wrinkle_01,
                self.periorbital_wrinkle_01,
                self.nasolabial_fold_01,
            ].map(|x| x as f32),
            [
                self.dermal_thinning_01,
                self.lentigines_01,
                self.hair_grey_01,
                self.hair_density_scale,
            ].map(|x| x as f32),
        ]
    }
}

#[test]
fn body_age_opt_in() {
    type Age = BodyAgeAppearance;
    let neutral = Age::default();
    let on = Age { enabled: true, ..neutral };
    assert!(!on.effective());
    assert_eq!(on.rows(), [[0.; 4], [0., 0., 0., 1.]]);
    assert_eq!(Age::parse(r#"{"enabled":false}"#).unwrap(), neutral);
    let mut v = serde_json::to_value(on).unwrap();
    for k in v.as_object().unwrap().keys().cloned().collect::<Vec<_>>() {
        let old = v[&k].clone();
        for bad in ["null", "-0.00001", "1.00000001", r#""0.4""#] {
            v[&k] = serde_json::from_str(bad).unwrap();
            assert!(Age::parse(&v.to_string()).is_err());
        }
        v.as_object_mut().unwrap().remove(&k);
        assert!(Age::parse(&v.to_string()).is_err());
        v[&k] = old;
    }
    for bad in [r#"{"enabled":true,"enabled":false}"#, "[]", r#"{"enabled":false,"extra":1}"#] {
        assert!(Age::parse(bad).is_err());
    }
    v["hair_density_scale"] = 0.4.into();
    assert!(Age::parse(&v.to_string()).unwrap().effective());
    v["hair_density_scale"] = 0.399999999.into();
    assert!(Age::parse(&v.to_string()).is_err());
    v["hair_density_scale"] = 0.5.into();
    v["enabled"] = false.into();
    assert_eq!(Age::parse(&v.to_string()).unwrap(), neutral);
}


/// site ids 0..=20 (0 = no site known for the vertex: uses the trunk-anterior tint)
pub const SITES: usize = 21;
const DEFAULT_JSON: &str = include_str!("appearance_default.json");

#[derive(Clone, Debug)]
pub struct Tone {
    pub id: String,
    pub name: String,
    pub melanin: f32,
    pub srgb: [f32; 3],
}
#[derive(Clone, Debug)]
pub struct SiteTint {
    pub name: String,
    pub melanin_scale: f32,
    pub redness: f32,
}
/// Surface relief and specular roughness of a body site (skin_surface block of appearance.json): spacing of the primary
/// furrow network (mm, 0 = no network drawn), furrow depth (um), Beckmann roughness m of the specular lobe
#[derive(Clone, Debug)]
pub struct SurfSite {
    pub spacing_mm: f32,
    pub depth_um: f32,
    pub rough_m: f32,
}
/// A region of the face whose colour differs from its site (face_zones in the skin_surface block of appearance.json):
/// CIELAB offset `d_lab` inside a sphere of `radius_mm` around the weighted mean of named face landmarks + `offset_m`
#[derive(Clone, Debug)]
pub struct FaceZone {
    pub name: String,
    pub at: Vec<(String, f32)>,
    pub offset_m: [f32; 3],
    pub radius_mm: f32,
    pub d_lab: [f32; 3],
}
/// most face zones the shader takes (Frame.zone in common.wgsl)
pub const MAX_FACE_ZONES: usize = 12;
#[derive(Clone, Debug)]
pub struct HairColour {
    pub id: String,
    pub name: String,
    pub eumelanin: f32,
    pub pheomelanin: f32,
    pub srgb: [f32; 3],
}
#[derive(Clone, Debug)]
pub struct IrisColour {
    pub id: String,
    pub name: String,
    pub srgb: [f32; 3],
}

#[derive(Clone, Debug)]
pub struct Appearance {
    pub tones: Vec<Tone>,
    pub default_tone: String,
    pub sites: Vec<SiteTint>,
    pub hair: Vec<HairColour>,
    pub default_hair_by_tone: HashMap<String, String>,
    pub iris: Vec<IrisColour>,
    pub default_iris_by_tone: HashMap<String, String>,
    /// per site 0..20: furrow network and specular roughness
    pub surf: Vec<SurfSite>,
    /// diffuse mean free path of light in the skin per colour channel r, g, b (mm)
    pub ld_mm: [f32; 3],
    /// colour regions of the face, mirrored ones already doubled (left then right)
    pub face_zones: Vec<FaceZone>,
    /// "builtin" or "file" (what the viewer reports)
    pub source: &'static str,
}

#[derive(Deserialize, Default)]
#[serde(default)]
struct RawTone {
    id: String,
    name: String,
    melanin_level: f32,
    srgb: Vec<f32>,
}
#[derive(Deserialize, Default)]
#[serde(default)]
struct RawSite {
    name: String,
    melanin_scale: Option<f32>,
    redness: Option<f32>,
}
#[derive(Deserialize, Default)]
#[serde(default)]
struct RawHair {
    id: String,
    name: String,
    eumelanin: f32,
    pheomelanin: f32,
    srgb: Vec<f32>,
}
#[derive(Deserialize, Default)]
#[serde(default)]
struct RawIris {
    id: String,
    name: String,
    srgb: Vec<f32>,
}
#[derive(Deserialize, Default)]
#[serde(default)]
struct RawSurfSite {
    relief_spacing_mm: Option<f32>,
    relief_depth_um: Option<f32>,
    roughness_m: Option<f32>,
}
#[derive(Deserialize, Default)]
#[serde(default)]
struct RawValue {
    value: Vec<f32>,
}
#[derive(Deserialize, Default)]
#[serde(default)]
struct RawZone {
    name: String,
    at: Vec<(String, f32)>,
    offset_m: [f32; 3],
    radius_mm: f32,
    d_lab: [f32; 3],
    mirror: bool,
}
#[derive(Deserialize, Default)]
#[serde(default)]
struct RawZones {
    zones: Vec<RawZone>,
}
#[derive(Deserialize, Default)]
#[serde(default)]
struct RawSurface {
    subsurface_ld_mm: RawValue,
    sites: HashMap<String, RawSurfSite>,
    face_zones: RawZones,
}
#[derive(Deserialize, Default)]
#[serde(default)]
struct Raw {
    skin_surface: RawSurface,
    schema: String,
    tones: Vec<RawTone>,
    default_tone: String,
    site_tint: HashMap<String, RawSite>,
    hair_colours: Vec<RawHair>,
    default_hair_colour_by_tone: HashMap<String, String>,
    iris_colours: Vec<RawIris>,
    default_iris_by_tone: HashMap<String, String>,
}

fn rgb8(v: &[f32]) -> Option<[f32; 3]> {
    if v.len() == 3 && v.iter().all(|x| x.is_finite() && *x >= 0.0 && *x <= 255.0) {
        Some([v[0] / 255.0, v[1] / 255.0, v[2] / 255.0])
    } else {
        None
    }
}
fn lin(c: [f32; 3]) -> [f32; 3] {
    [srgb_to_linear(c[0]), srgb_to_linear(c[1]), srgb_to_linear(c[2])]
}
fn titled(id: &str, name: &str) -> String {
    if name.is_empty() {
        id.replace('_', " ")
    } else {
        name.to_string()
    }
}

impl Appearance {
    pub fn builtin() -> Appearance {
        Appearance::parse_inner(DEFAULT_JSON, None).expect("built-in appearance.json must parse")
    }

    /// Parse the served file; any missing or bad part is taken from the built-in table. Errors only for text that is not
    /// JSON at all (the caller keeps the built-in table then).
    pub fn parse(json: &str) -> Result<Appearance, String> {
        let base = Appearance::builtin();
        let mut a = Appearance::parse_inner(json, Some(&base))?;
        a.source = "file";
        Ok(a)
    }

    fn parse_inner(json: &str, fallback: Option<&Appearance>) -> Result<Appearance, String> {
        let r: Raw = serde_json::from_str(json).map_err(|e| format!("appearance.json: {e}"))?;
        if !r.schema.is_empty() && !r.schema.starts_with("kc-body-appearance v1") {
            return Err(format!("appearance.json: unknown schema {:?}", r.schema));
        }
        let mut tones: Vec<Tone> = r
            .tones
            .iter()
            .filter_map(|t| rgb8(&t.srgb).map(|c| Tone { id: t.id.clone(), name: titled(&t.id, &t.name), melanin: t.melanin_level, srgb: c }))
            .filter(|t| !t.id.is_empty())
            .collect();
        tones.sort_by(|a, b| a.melanin.partial_cmp(&b.melanin).unwrap_or(std::cmp::Ordering::Equal));
        let hair: Vec<HairColour> = r
            .hair_colours
            .iter()
            .filter_map(|h| rgb8(&h.srgb).map(|c| HairColour { id: h.id.clone(), name: titled(&h.id, &h.name), eumelanin: h.eumelanin, pheomelanin: h.pheomelanin, srgb: c }))
            .filter(|h| !h.id.is_empty())
            .collect();
        let iris: Vec<IrisColour> = r
            .iris_colours
            .iter()
            .filter_map(|h| rgb8(&h.srgb).map(|c| IrisColour { id: h.id.clone(), name: titled(&h.id, &h.name), srgb: c }))
            .filter(|h| !h.id.is_empty())
            .collect();
        let mut sites: Vec<SiteTint> = (0..SITES).map(|i| SiteTint { name: if i == 0 { "unassigned".into() } else { format!("site {i}") }, melanin_scale: 1.0, redness: 0.0 }).collect();
        // site 0 (no label) behaves like the trunk
        for (k, v) in &r.site_tint {
            if let Ok(i) = k.parse::<usize>() {
                if (1..SITES).contains(&i) {
                    sites[i] = SiteTint { name: v.name.clone(), melanin_scale: v.melanin_scale.unwrap_or(1.0).clamp(0.0, 3.0), redness: v.redness.unwrap_or(0.0).clamp(-1.0, 1.0) };
                }
            }
        }
        sites[0] = SiteTint { name: "unassigned".into(), ..sites[9].clone() };
        let mut surf: Vec<SurfSite> = (0..SITES).map(|_| SurfSite { spacing_mm: 0.0, depth_um: 0.0, rough_m: 0.4 }).collect();
        for (k, v) in &r.skin_surface.sites {
            if let Ok(i) = k.parse::<usize>() {
                if (1..SITES).contains(&i) {
                    surf[i] = SurfSite {
                        spacing_mm: v.relief_spacing_mm.unwrap_or(0.0).clamp(0.0, 5.0),
                        depth_um: v.relief_depth_um.unwrap_or(0.0).clamp(0.0, 500.0),
                        rough_m: v.roughness_m.unwrap_or(0.4).clamp(0.05, 1.0),
                    };
                }
            }
        }
        surf[0] = surf[9].clone();
        let ldv = &r.skin_surface.subsurface_ld_mm.value;
        let ld_mm = if ldv.len() == 3 && ldv.iter().all(|x| x.is_finite() && *x > 0.0 && *x < 20.0) { [ldv[0], ldv[1], ldv[2]] } else { [0.0; 3] };
        let mut face_zones = Vec::new();
        for z in &r.skin_surface.face_zones.zones {
            let ok = !z.at.is_empty()
                && z.radius_mm > 0.0
                && z.radius_mm < 200.0
                && z.d_lab.iter().chain(z.offset_m.iter()).all(|x| x.is_finite() && x.abs() < 50.0);
            if !ok {
                continue;
            }
            let fz = FaceZone { name: z.name.clone(), at: z.at.clone(), offset_m: z.offset_m, radius_mm: z.radius_mm, d_lab: z.d_lab };
            if z.mirror {
                // left landmarks and +x offsets -> right side
                let sw = |n: &str| if let Some(b) = n.strip_suffix("_l") { format!("{b}_r") } else { n.replacen("_l_", "_r_", 1) };
                let r_ = FaceZone {
                    name: sw(&z.name),
                    at: z.at.iter().map(|(n, w)| (sw(n), *w)).collect(),
                    offset_m: [-z.offset_m[0], z.offset_m[1], z.offset_m[2]],
                    radius_mm: z.radius_mm,
                    d_lab: z.d_lab,
                };
                face_zones.push(fz);
                face_zones.push(r_);
            } else {
                face_zones.push(fz);
            }
        }
        face_zones.truncate(MAX_FACE_ZONES);
        let mut a = Appearance {
            face_zones,
            surf,
            ld_mm,
            tones,
            default_tone: r.default_tone,
            sites,
            hair,
            default_hair_by_tone: r.default_hair_colour_by_tone,
            iris,
            default_iris_by_tone: r.default_iris_by_tone,
            source: "builtin",
        };
        if let Some(b) = fallback {
            if a.tones.len() < 2 {
                a.tones = b.tones.clone();
                a.default_tone = b.default_tone.clone();
            }
            if r.site_tint.len() < 20 {
                for i in 1..SITES {
                    if !r.site_tint.contains_key(&i.to_string()) {
                        a.sites[i] = b.sites[i].clone();
                    }
                }
                a.sites[0] = SiteTint { name: "unassigned".into(), ..a.sites[9].clone() };
            }
            if a.hair.is_empty() {
                a.hair = b.hair.clone();
                a.default_hair_by_tone = b.default_hair_by_tone.clone();
            }
            if a.iris.is_empty() {
                a.iris = b.iris.clone();
                a.default_iris_by_tone = b.default_iris_by_tone.clone();
            }
            if r.skin_surface.sites.is_empty() {
                a.surf = b.surf.clone();
            }
            if a.ld_mm[0] <= 0.0 {
                a.ld_mm = b.ld_mm;
            }
            if r.skin_surface.face_zones.zones.is_empty() {
                a.face_zones = b.face_zones.clone();
            }
        } else if a.tones.len() < 2 {
            return Err("appearance: fewer than two tones".into());
        }
        if !a.tones.iter().any(|t| t.id == a.default_tone) {
            // the middle of the ladder
            a.default_tone = a.tones[a.tones.len() / 2 - (a.tones.len() % 2 == 0) as usize].id.clone();
        }
        Ok(a)
    }

    pub fn tone_index(&self, id: &str) -> Option<usize> {
        self.tones.iter().position(|t| t.id == id)
    }
    pub fn default_tone_index(&self) -> usize {
        self.tone_index(&self.default_tone).unwrap_or(0)
    }
    pub fn hair_index(&self, id: &str) -> Option<usize> {
        self.hair.iter().position(|t| t.id == id)
    }
    pub fn iris_index(&self, id: &str) -> Option<usize> {
        self.iris.iter().position(|t| t.id == id)
    }
    pub fn default_hair_index(&self, tone: usize) -> usize {
        let t = &self.tones[tone.min(self.tones.len() - 1)];
        self.default_hair_by_tone.get(&t.id).and_then(|h| self.hair_index(h)).unwrap_or(0)
    }
    pub fn default_iris_index(&self, tone: usize) -> usize {
        let t = &self.tones[tone.min(self.tones.len() - 1)];
        self.default_iris_by_tone.get(&t.id).and_then(|h| self.iris_index(h)).unwrap_or(0)
    }
    pub fn hair_linear(&self, i: usize) -> [f32; 3] {
        lin(self.hair[i.min(self.hair.len() - 1)].srgb)
    }
    pub fn iris_linear(&self, i: usize) -> [f32; 3] {
        lin(self.iris[i.min(self.iris.len() - 1)].srgb)
    }
    /// melanin level of the tone (the input of the skin generators)
    pub fn melanin(&self, tone: usize) -> f32 {
        self.tones[tone.min(self.tones.len() - 1)].melanin
    }

    /// The tone ladder at melanin level `m`, linear RGB (clamped to the ends).
    pub fn ladder(&self, m: f32) -> [f32; 3] {
        let t = &self.tones;
        if m <= t[0].melanin {
            return lin(t[0].srgb);
        }
        for w in t.windows(2) {
            if m <= w[1].melanin {
                let f = ((m - w[0].melanin) / (w[1].melanin - w[0].melanin).max(1e-6)).clamp(0.0, 1.0);
                let (a, b) = (lin(w[0].srgb), lin(w[1].srgb));
                return [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f];
            }
        }
        lin(t[t.len() - 1].srgb)
    }

    /// Skin colour (linear RGB) of `tone` with a melanin multiplier and a redness (blood) push.
    pub fn skin_with(&self, tone: usize, melanin_scale: f32, redness: f32) -> [f32; 3] {
        // sites lighter than the body (palms, lips...) are eased toward the body tone: a 5x lower melanocyte density does not
        // read as 5x lighter next to dark skin (stratum corneum thickness, blood colour); darker sites are used as given
        let eff = if melanin_scale < 1.0 { melanin_scale.powf(0.38) } else { melanin_scale };
        let m = self.melanin(tone) * eff;
        let c = self.ladder(m);
        let r = redness;
        let g = if r >= 0.0 { [1.0 + 0.55 * r, 1.0 - 0.30 * r, 1.0 - 0.36 * r] } else { [1.0 + 0.30 * r, 1.0 - 0.18 * r, 1.0 - 0.18 * r] };
        [c[0] * g[0], c[1] * g[1], c[2] * g[2]]
    }

    pub fn skin_linear(&self, tone: usize, site: usize) -> [f32; 3] {
        let s = &self.sites[site.min(SITES - 1)];
        // the anogenital class is a coarse illustrative box on the mesh; tinting it draws a dark rectangle, so the skin there
        // keeps the body tone (the pubic hair comes from the hair strands, not from a skin patch)
        if s.name == "anogenital" {
            return self.skin_with(tone, 1.0, 0.0);
        }
        // lips: the table's blood redness reads as lipstick on light and medium tones at body scale; shown at about 60 %.
        // Its low melanin made the lips paler than the face at every tone (real vermilion is a little darker and redder
        // than the skin round it), so the display takes the face's melanin for the lips (display rule)
        if s.name == "lip" {
            return self.skin_with(tone, 1.04, s.redness * 0.6);
        }
        self.skin_with(tone, s.melanin_scale, s.redness)
    }

    /// Areola / nipple: darker and a bit redder than the trunk around them (display rule, not from the file).
    pub fn areola_linear(&self, tone: usize) -> [f32; 3] {
        self.skin_with(tone, 1.55, 0.20)
    }

    /// Sclera: off-white with a hint of the skin's warmth, not tone dependent.
    pub fn sclera_linear(&self) -> [f32; 3] {
        lin([0.89, 0.86, 0.82])
    }
    /// the limbus ring where the sclera thins into the cornea: the sclera's own colour, only a shade greyer, so it
    /// shades into the white of the eye instead of standing out as a band (a lighter grey read as a contact lens edge)
    pub fn limbus_linear(&self) -> [f32; 3] {
        lin([0.87, 0.845, 0.81])
    }
    /// ciliary body, processes and muscle: pigmented, seen only where the atlas lets them peek out at the iris root,
    /// so a darker shade of the chosen iris (it reads as the dark limbal rim of the iris, not as black notches)
    pub fn uvea_linear(&self, iris: usize) -> [f32; 3] {
        let c = self.iris_linear(iris);
        [c[0] * 0.55, c[1] * 0.55, c[2] * 0.55]
    }

    /// Specular strength per site (lips and eyelids glossier, palms and soles matt, scalp matt).
    pub fn gloss(&self, site: usize) -> f32 {
        // specular scale rho_s relative to the cheeks (0.234), Weyrich et al. 2006 Fig. 15 (means over 149 faces):
        // forehead 0.272, nose 0.304, cheeks 0.234, chin 0.228, lips 0.288, eyelids 0.292. "face" = mean of forehead,
        // nose and cheeks; eyebrow = forehead. Ear, scalp, palm, sole and the body: no measurement, illustrative
        match self.sites[site.min(SITES - 1)].name.as_str() {
            "lip" => 1.23,
            "eyelid" => 1.25,
            "face" => 1.15,
            "eyebrow" => 1.16,
            "face_lower" => 0.97,
            "palm" | "sole" => 0.6,
            "scalp" => 0.8,
            _ => 1.0,
        }
    }

    /// Per site: furrow network spacing (mm), furrow depth (um), Beckmann roughness m, unused.
    pub fn surface_table(&self) -> [[f32; 4]; SITES] {
        let mut o = [[0.0f32; 4]; SITES];
        for (s, e) in o.iter_mut().enumerate() {
            let x = &self.surf[s.min(self.surf.len() - 1)];
            *e = [x.spacing_mm, x.depth_um, x.rough_m, 0.0];
        }
        o
    }

    /// Face colour zones placed on a subject's landmarks, for the shader: per zone (centre x y z in body space (m),
    /// radius (m)) and (dL, da, db, 0). Zones naming a landmark the subject lacks are left out; unused slots have radius 0.
    pub fn zone_table(&self, lm: &HashMap<String, [f64; 3]>) -> ([[f32; 4]; MAX_FACE_ZONES], [[f32; 4]; MAX_FACE_ZONES]) {
        let mut pos = [[0.0f32; 4]; MAX_FACE_ZONES];
        let mut lab = [[0.0f32; 4]; MAX_FACE_ZONES];
        let mut k = 0;
        for z in &self.face_zones {
            let mut c = [0.0f64; 3];
            let mut wsum = 0.0f64;
            let mut ok = true;
            for (n, w) in &z.at {
                match lm.get(n) {
                    Some(p) => {
                        for i in 0..3 {
                            c[i] += p[i] * *w as f64;
                        }
                        wsum += *w as f64;
                    }
                    None => ok = false,
                }
            }
            if !ok || wsum.abs() < 1e-9 || k >= MAX_FACE_ZONES {
                continue;
            }
            for i in 0..3 {
                pos[k][i] = (c[i] / wsum + z.offset_m[i] as f64) as f32;
            }
            pos[k][3] = z.radius_mm * 1e-3;
            lab[k] = [z.d_lab[0], z.d_lab[1], z.d_lab[2], 0.0];
            k += 1;
        }
        (pos, lab)
    }

    /// The table the shader indexes by the vertex's site: rgb = linear skin colour, w = gloss.
    pub fn site_table(&self, tone: usize) -> [[f32; 4]; SITES] {
        let mut o = [[0.0f32; 4]; SITES];
        for (s, e) in o.iter_mut().enumerate() {
            let c = self.skin_linear(tone, s);
            *e = [c[0], c[1], c[2], self.gloss(s)];
        }
        o
    }
}

/// Face landmarks of a subject (packages/<subject>/integumentary/skin/face_landmarks.json): name -> mean of its points
/// (body frame, m).
pub fn parse_face_landmarks(json: &str) -> Result<HashMap<String, [f64; 3]>, String> {
    #[derive(Deserialize, Default)]
    #[serde(default)]
    struct L {
        points: Vec<[f64; 3]>,
    }
    #[derive(Deserialize, Default)]
    #[serde(default)]
    struct F {
        landmarks: HashMap<String, L>,
    }
    let f: F = serde_json::from_str(json).map_err(|e| format!("face_landmarks.json: {e}"))?;
    let mut o = HashMap::new();
    for (k, v) in f.landmarks {
        if v.points.is_empty() || !v.points.iter().flatten().all(|x| x.is_finite()) {
            continue;
        }
        let n = v.points.len() as f64;
        let mut c = [0.0; 3];
        for p in &v.points {
            for i in 0..3 {
                c[i] += p[i] / n;
            }
        }
        o.insert(k, c);
    }
    Ok(o)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn face_zones_mirror_and_place() {
        let b = Appearance::builtin();
        let names: Vec<&str> = b.face_zones.iter().map(|z| z.name.as_str()).collect();
        assert_eq!(names, ["nose", "alar_crease_l", "alar_crease_r", "malar_l", "malar_r", "infraorbital_l", "infraorbital_r", "chin"]);
        let mr = &b.face_zones[4];
        assert_eq!(mr.at[0].0, "eye_r_outer_corner");
        assert_eq!(mr.at[1].0, "mouth_corner_r");
        assert!(mr.offset_m[0] < 0.0);
        let lm = parse_face_landmarks(r#"{"landmarks":{"nose_tip":{"points":[[0.0,1.5,0.07]]},"chin":{"points":[[0.0,1.45,0.06],[0.0,1.47,0.06]]}}}"#).unwrap();
        let (pos, lab) = b.zone_table(&lm);
        // only nose and chin have their landmarks here
        assert!((pos[0][1] - 1.504).abs() < 1e-6 && (pos[0][3] - 0.013).abs() < 1e-6);
        assert!((pos[1][1] - 1.46).abs() < 1e-6 && lab[1][0] == -4.0);
        assert_eq!(pos[2][3], 0.0);
    }

    #[test]
    fn builtin_parses_and_is_monotonic() {
        let a = Appearance::builtin();
        assert_eq!(a.tones.len(), 10);
        assert_eq!(a.default_tone, "tone_05");
        assert!(a.hair.len() >= 5 && a.iris.len() >= 5);
        assert_eq!(a.sites[15].name, "palm");
        // darker tones give a darker trunk
        let l = |i: usize| a.skin_linear(i, 9).iter().sum::<f32>();
        for i in 1..10 {
            assert!(l(i) < l(i - 1), "tone {i} not darker than {}", i - 1);
        }
        // palms lighter than forearm, lips redder (red / green ratio) than face
        for t in 3..10 {
            assert!(a.skin_linear(t, 15).iter().sum::<f32>() > a.skin_linear(t, 13).iter().sum::<f32>());
            let (lip, face) = (a.skin_linear(t, 6), a.skin_linear(t, 4));
            assert!(lip[0] / lip[1] > face[0] / face[1]);
        }
    }

    #[test]
    fn bad_parts_fall_back() {
        let a = Appearance::parse(r#"{"schema":"kc-body-appearance v1","tones":[{"id":"x","melanin_level":0.5,"srgb":[1,2,3]}]}"#).unwrap();
        assert_eq!(a.tones.len(), 10); // one tone is not a ladder: built-in ladder
        assert_eq!(a.source, "file");
        assert!(Appearance::parse("not json").is_err());
        assert!(Appearance::parse(r#"{"schema":"other v9"}"#).is_err());
    }

    #[test]
    fn served_file_matches_builtin_ids() {
        let b = Appearance::builtin();
        let f = Appearance::parse(DEFAULT_JSON).unwrap();
        assert_eq!(b.tones.iter().map(|t| &t.id).collect::<Vec<_>>(), f.tones.iter().map(|t| &t.id).collect::<Vec<_>>());
    }
}
