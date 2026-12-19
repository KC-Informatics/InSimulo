//! Port of `generators/skin_tissue.py`: the shared tissue model of the three skin and hair generators
//! (`hair.l2.shafts`, `skin.l3.layers_and_appendages`, `skin.l4.epidermis_cells`): the 20-site table, the variation state,
//! the follicle and papilla lattices that every level shares, and the field queries of the skin.
//! The Python reference works on arrays; here every element goes through the same operations in the same order, so the
//! results are bit identical (numpy and Rust both do plain IEEE f64 add/mul/div/sqrt, no fused multiply-add).
use super::heart_tissue::{cross3, V3};
use crate::field::Field;
use crate::genseed::{uniform, LatticeSeed};
use crate::kcmath::{gauss_pair, sincos, PI};
use serde_json::Value;

pub const FOLLICLE_GEN_ID: &str = "skin.l3.layers_and_appendages";
pub const FOLLICLE_LATTICE_ID: i64 = 1;
pub const FOLLICLE_SPACING_M: f64 = 0.001;
pub const FOLLICLE_CANDIDATES: usize = 3;
pub const PAPILLA_GEN_ID: &str = "skin.l4.epidermis_cells";
pub const PAPILLA_LATTICE_ID: i64 = 2;
pub const PAPILLA_SPACING_M: f64 = 0.0001;
pub const STRUCTURE_ID: &str = "skin";

const INV_SQRT3: f64 = 0.5773502691896257;
const TET_DIRS: [[f64; 3]; 4] = [
    [INV_SQRT3, INV_SQRT3, INV_SQRT3],
    [INV_SQRT3, -INV_SQRT3, -INV_SQRT3],
    [-INV_SQRT3, INV_SQRT3, -INV_SQRT3],
    [-INV_SQRT3, -INV_SQRT3, INV_SQRT3],
];

/// One row of the body-site table (`SITE_PARAMS` in skin_tissue.py; units in the field names).
#[derive(Clone, Copy, Debug)]
pub struct Site {
    pub epi_um: f64,
    pub sc_um: f64,
    pub sc_layers: f64,
    pub dermis_um: f64,
    pub subcutis_mm: f64,
    pub rete_um: f64,
    pub rete_sp_um: f64,
    pub fol_cm2: f64,
    pub term_f: f64,
    pub term_m: f64,
    pub diam_um: f64,
    pub len_f: f64,
    pub len_m: f64,
    pub bulb_mm: f64,
    pub tilt_deg: f64,
    pub curl: f64,
    pub ecc_cm2: f64,
    pub apocrine: f64,
    pub seb_scale: f64,
    pub cap_mm2: f64,
    pub mel_mm2: f64,
    pub lang_mm2: f64,
    pub mech_cm2: f64,
}

impl Site {
    pub const ZERO: Site = Site {
        epi_um: 0.0, sc_um: 0.0, sc_layers: 0.0, dermis_um: 0.0, subcutis_mm: 0.0, rete_um: 0.0, rete_sp_um: 0.0, fol_cm2: 0.0,
        term_f: 0.0, term_m: 0.0, diam_um: 0.0, len_f: 0.0, len_m: 0.0, bulb_mm: 0.0, tilt_deg: 0.0, curl: 0.0, ecc_cm2: 0.0,
        apocrine: 0.0, seb_scale: 0.0, cap_mm2: 0.0, mel_mm2: 0.0, lang_mm2: 0.0, mech_cm2: 0.0,
    };
}

pub const SITE_NAMES: [&str; 21] = [
    "outside", "scalp", "eyebrow", "eyelid", "face", "face_lower", "lip", "ear", "neck", "trunk_anterior", "trunk_posterior", "axilla",
    "upper_arm", "forearm", "hand_dorsum", "palm", "thigh", "lower_leg", "foot_dorsum", "sole", "anogenital",
];

pub static SITES: [Site; 21] = [
    // index 0 = outside / empty
    Site::ZERO,
    Site { epi_um: 75.0, sc_um: 15.0, sc_layers: 12.0, dermis_um: 2100.0, subcutis_mm: 3.5, rete_um: 55.0, rete_sp_um: 110.0, fol_cm2: 190.0, term_f: 0.85, term_m: 0.85, diam_um: 70.0, len_f: 110.0, len_m: 42.0, bulb_mm: 3.8, tilt_deg: 38.0, curl: 0.25, ecc_cm2: 155.0, apocrine: 0.0, seb_scale: 1.25, cap_mm2: 70.0, mel_mm2: 1100.0, lang_mm2: 489.0, mech_cm2: 4.0 }, // 1 scalp
    Site { epi_um: 65.0, sc_um: 12.0, sc_layers: 9.0, dermis_um: 1400.0, subcutis_mm: 2.5, rete_um: 40.0, rete_sp_um: 115.0, fol_cm2: 140.0, term_f: 0.9, term_m: 0.92, diam_um: 65.0, len_f: 8.5, len_m: 10.0, bulb_mm: 2.2, tilt_deg: 20.0, curl: 0.12, ecc_cm2: 155.0, apocrine: 0.0, seb_scale: 1.15, cap_mm2: 75.0, mel_mm2: 1400.0, lang_mm2: 489.0, mech_cm2: 6.0 }, // 2 eyebrow
    // eyelid: vellus only. The lashes grow in rows at the lid margin only (none on the lid skin, none medial to the
    // punctum) and hair.l1.groom draws them there (group 2), so a terminal share here put 9 mm lash-like hairs over
    // the whole lid site, down to the cheek and beside the nose. Same change in generators/skin_tissue.py.
    Site { epi_um: 45.0, sc_um: 10.0, sc_layers: 7.0, dermis_um: 759.0, subcutis_mm: 0.5, rete_um: 22.0, rete_sp_um: 130.0, fol_cm2: 32.0, term_f: 0.0, term_m: 0.0, diam_um: 62.0, len_f: 9.0, len_m: 9.0, bulb_mm: 1.8, tilt_deg: 45.0, curl: 0.35, ecc_cm2: 120.0, apocrine: 0.0, seb_scale: 0.6, cap_mm2: 70.0, mel_mm2: 1350.0, lang_mm2: 489.0, mech_cm2: 10.0 }, // 3 eyelid
    // face (cheeks, forehead, nose): no terminal hair on a woman. Facial follicles are "mostly fine vellus hairs except
    // male beard region" (records.json, Otberg 2004 facial follicle density); the 2 % share here had no source and drew
    // thick dark hairs over the female cheek. face_lower keeps 2 % (chin and upper lip). Same change in generators/skin_tissue.py.
    Site { epi_um: 62.6, sc_um: 11.0, sc_layers: 9.0, dermis_um: 1550.0, subcutis_mm: 3.0, rete_um: 38.0, rete_sp_um: 115.0, fol_cm2: 180.0, term_f: 0.0, term_m: 0.04, diam_um: 55.0, len_f: 2.0, len_m: 2.5, bulb_mm: 1.2, tilt_deg: 32.0, curl: 0.15, ecc_cm2: 155.0, apocrine: 0.0, seb_scale: 1.4, cap_mm2: 80.0, mel_mm2: 1500.0, lang_mm2: 489.0, mech_cm2: 12.0 }, // 4 face
    Site { epi_um: 65.0, sc_um: 11.5, sc_layers: 9.0, dermis_um: 1750.0, subcutis_mm: 3.5, rete_um: 42.0, rete_sp_um: 115.0, fol_cm2: 120.0, term_f: 0.02, term_m: 0.48, diam_um: 85.0, len_f: 2.0, len_m: 6.5, bulb_mm: 3.2, tilt_deg: 34.0, curl: 0.22, ecc_cm2: 155.0, apocrine: 0.0, seb_scale: 1.35, cap_mm2: 78.0, mel_mm2: 1450.0, lang_mm2: 489.0, mech_cm2: 12.0 }, // 5 face_lower
    Site { epi_um: 55.0, sc_um: 8.0, sc_layers: 6.0, dermis_um: 1100.0, subcutis_mm: 1.5, rete_um: 55.0, rete_sp_um: 95.0, fol_cm2: 0.0, term_f: 0.0, term_m: 0.0, diam_um: 0.0, len_f: 0.0, len_m: 0.0, bulb_mm: 0.0, tilt_deg: 35.0, curl: 0.0, ecc_cm2: 0.0, apocrine: 0.0, seb_scale: 0.0, cap_mm2: 95.0, mel_mm2: 900.0, lang_mm2: 420.0, mech_cm2: 28.0 }, // 6 lip
    Site { epi_um: 42.0, sc_um: 10.0, sc_layers: 8.0, dermis_um: 900.0, subcutis_mm: 0.8, rete_um: 28.0, rete_sp_um: 125.0, fol_cm2: 40.0, term_f: 0.03, term_m: 0.08, diam_um: 45.0, len_f: 2.0, len_m: 3.5, bulb_mm: 1.2, tilt_deg: 30.0, curl: 0.15, ecc_cm2: 110.0, apocrine: 0.0, seb_scale: 1.0, cap_mm2: 65.0, mel_mm2: 1200.0, lang_mm2: 489.0, mech_cm2: 6.0 }, // 7 ear
    Site { epi_um: 62.0, sc_um: 13.0, sc_layers: 11.0, dermis_um: 1450.0, subcutis_mm: 3.5, rete_um: 40.0, rete_sp_um: 115.0, fol_cm2: 35.0, term_f: 0.04, term_m: 0.22, diam_um: 65.0, len_f: 3.0, len_m: 6.0, bulb_mm: 2.2, tilt_deg: 32.0, curl: 0.2, ecc_cm2: 120.0, apocrine: 0.0, seb_scale: 0.95, cap_mm2: 68.0, mel_mm2: 1150.0, lang_mm2: 489.0, mech_cm2: 5.0 }, // 8 neck
    Site { epi_um: 77.0, sc_um: 16.0, sc_layers: 13.0, dermis_um: 1910.0, subcutis_mm: 11.5, rete_um: 50.0, rete_sp_um: 110.0, fol_cm2: 25.0, term_f: 0.08, term_m: 0.45, diam_um: 58.0, len_f: 4.5, len_m: 14.0, bulb_mm: 2.5, tilt_deg: 30.0, curl: 0.35, ecc_cm2: 100.0, apocrine: 0.0, seb_scale: 0.95, cap_mm2: 65.0, mel_mm2: 950.0, lang_mm2: 458.0, mech_cm2: 3.0 }, // 9 trunk_anterior
    Site { epi_um: 85.0, sc_um: 17.0, sc_layers: 13.0, dermis_um: 2450.0, subcutis_mm: 9.5, rete_um: 55.0, rete_sp_um: 110.0, fol_cm2: 22.0, term_f: 0.05, term_m: 0.3, diam_um: 55.0, len_f: 4.0, len_m: 10.0, bulb_mm: 2.5, tilt_deg: 30.0, curl: 0.3, ecc_cm2: 100.0, apocrine: 0.0, seb_scale: 1.1, cap_mm2: 62.0, mel_mm2: 950.0, lang_mm2: 458.0, mech_cm2: 3.0 }, // 10 trunk_posterior
    Site { epi_um: 60.0, sc_um: 13.0, sc_layers: 11.0, dermis_um: 1350.0, subcutis_mm: 5.0, rete_um: 42.0, rete_sp_um: 115.0, fol_cm2: 45.0, term_f: 0.8, term_m: 0.88, diam_um: 80.0, len_f: 22.0, len_m: 30.0, bulb_mm: 3.4, tilt_deg: 42.0, curl: 0.65, ecc_cm2: 140.0, apocrine: 1.0, seb_scale: 1.05, cap_mm2: 70.0, mel_mm2: 1200.0, lang_mm2: 458.0, mech_cm2: 4.0 }, // 11 axilla
    Site { epi_um: 75.0, sc_um: 17.0, sc_layers: 15.0, dermis_um: 1850.0, subcutis_mm: 8.5, rete_um: 50.0, rete_sp_um: 110.0, fol_cm2: 16.0, term_f: 0.15, term_m: 0.5, diam_um: 50.0, len_f: 5.0, len_m: 10.0, bulb_mm: 2.2, tilt_deg: 28.0, curl: 0.25, ecc_cm2: 104.0, apocrine: 0.0, seb_scale: 0.8, cap_mm2: 68.0, mel_mm2: 1050.0, lang_mm2: 458.0, mech_cm2: 4.0 }, // 12 upper_arm
    Site { epi_um: 74.9, sc_um: 18.3, sc_layers: 15.0, dermis_um: 1250.0, subcutis_mm: 5.0, rete_um: 50.0, rete_sp_um: 110.0, fol_cm2: 18.0, term_f: 0.25, term_m: 0.7, diam_um: 52.0, len_f: 6.0, len_m: 12.0, bulb_mm: 2.2, tilt_deg: 28.0, curl: 0.25, ecc_cm2: 104.0, apocrine: 0.0, seb_scale: 0.75, cap_mm2: 70.0, mel_mm2: 1100.0, lang_mm2: 458.0, mech_cm2: 5.0 }, // 13 forearm
    Site { epi_um: 82.0, sc_um: 20.0, sc_layers: 16.0, dermis_um: 1150.0, subcutis_mm: 2.0, rete_um: 52.0, rete_sp_um: 110.0, fol_cm2: 15.0, term_f: 0.2, term_m: 0.65, diam_um: 50.0, len_f: 5.0, len_m: 10.0, bulb_mm: 2.0, tilt_deg: 25.0, curl: 0.22, ecc_cm2: 150.0, apocrine: 0.0, seb_scale: 0.7, cap_mm2: 75.0, mel_mm2: 1150.0, lang_mm2: 458.0, mech_cm2: 8.0 }, // 14 hand_dorsum
    Site { epi_um: 480.0, sc_um: 280.0, sc_layers: 47.0, dermis_um: 1800.0, subcutis_mm: 3.5, rete_um: 95.0, rete_sp_um: 100.0, fol_cm2: 0.0, term_f: 0.0, term_m: 0.0, diam_um: 0.0, len_f: 0.0, len_m: 0.0, bulb_mm: 0.0, tilt_deg: 35.0, curl: 0.0, ecc_cm2: 380.0, apocrine: 0.0, seb_scale: 0.0, cap_mm2: 95.0, mel_mm2: 250.0, lang_mm2: 58.0, mech_cm2: 58.0 }, // 15 palm
    Site { epi_um: 78.0, sc_um: 17.0, sc_layers: 15.0, dermis_um: 1550.0, subcutis_mm: 11.0, rete_um: 52.0, rete_sp_um: 110.0, fol_cm2: 16.0, term_f: 0.22, term_m: 0.68, diam_um: 56.0, len_f: 6.5, len_m: 14.0, bulb_mm: 2.4, tilt_deg: 28.0, curl: 0.3, ecc_cm2: 63.0, apocrine: 0.0, seb_scale: 0.75, cap_mm2: 64.0, mel_mm2: 950.0, lang_mm2: 458.0, mech_cm2: 3.0 }, // 16 thigh
    Site { epi_um: 76.0, sc_um: 18.0, sc_layers: 15.0, dermis_um: 1350.0, subcutis_mm: 5.5, rete_um: 50.0, rete_sp_um: 110.0, fol_cm2: 14.0, term_f: 0.28, term_m: 0.78, diam_um: 60.0, len_f: 7.0, len_m: 15.0, bulb_mm: 2.5, tilt_deg: 28.0, curl: 0.32, ecc_cm2: 63.0, apocrine: 0.0, seb_scale: 0.7, cap_mm2: 64.0, mel_mm2: 950.0, lang_mm2: 458.0, mech_cm2: 3.0 }, // 17 lower_leg
    Site { epi_um: 85.0, sc_um: 22.0, sc_layers: 18.0, dermis_um: 1100.0, subcutis_mm: 2.0, rete_um: 55.0, rete_sp_um: 110.0, fol_cm2: 10.0, term_f: 0.18, term_m: 0.55, diam_um: 52.0, len_f: 5.0, len_m: 10.0, bulb_mm: 2.0, tilt_deg: 26.0, curl: 0.25, ecc_cm2: 90.0, apocrine: 0.0, seb_scale: 0.65, cap_mm2: 70.0, mel_mm2: 950.0, lang_mm2: 458.0, mech_cm2: 6.0 }, // 18 foot_dorsum
    Site { epi_um: 596.6, sc_um: 360.0, sc_layers: 47.0, dermis_um: 1850.0, subcutis_mm: 6.0, rete_um: 105.0, rete_sp_um: 100.0, fol_cm2: 0.0, term_f: 0.0, term_m: 0.0, diam_um: 0.0, len_f: 0.0, len_m: 0.0, bulb_mm: 0.0, tilt_deg: 35.0, curl: 0.0, ecc_cm2: 395.0, apocrine: 0.0, seb_scale: 0.0, cap_mm2: 95.0, mel_mm2: 250.0, lang_mm2: 58.0, mech_cm2: 30.0 }, // 19 sole
    Site { epi_um: 42.0, sc_um: 10.0, sc_layers: 8.0, dermis_um: 1150.0, subcutis_mm: 6.0, rete_um: 40.0, rete_sp_um: 115.0, fol_cm2: 45.0, term_f: 0.85, term_m: 0.9, diam_um: 85.0, len_f: 25.0, len_m: 30.0, bulb_mm: 3.5, tilt_deg: 42.0, curl: 0.75, ecc_cm2: 110.0, apocrine: 1.0, seb_scale: 1.0, cap_mm2: 72.0, mel_mm2: 1350.0, lang_mm2: 458.0, mech_cm2: 14.0 }, // 20 anogenital
];

// ---------------------------------------------------------------------------------------------------------------
// state and derived properties
// ---------------------------------------------------------------------------------------------------------------
#[inline]
fn clip(x: f64, lo: f64, hi: f64) -> f64 {
    // numpy clip = minimum(maximum(x, lo), hi)
    let m = if x > lo || x.is_nan() { x } else { lo };
    if m < hi || m.is_nan() { m } else { hi }
}

#[derive(Clone, Debug)]
pub struct SkinParams {
    pub male: bool,
    pub melanin_level: f64,
    pub epidermis_thickness_scale: f64,
    pub follicle_density_scale: f64,
    pub hair_diameter_um: f64,
    pub age_years: f64,
    pub hair_length_scale: f64,
    pub hair_curl: f64,
    pub haematocrit: f64,
}

impl SkinParams {
    /// `parse_skin_state(state, sex)`: plain biological inputs with measured defaults; the state may be nested under "skin".
    pub fn parse(state: Option<&Value>, male: bool) -> SkinParams {
        let empty = Value::Null;
        let st = state.unwrap_or(&empty);
        let raw = match st.get("skin") {
            Some(s) if s.is_object() => s,
            _ => st,
        };
        let f = |k: &str, d: f64| raw.get(k).and_then(|x| x.as_f64()).unwrap_or(d);
        let eff_male = match raw.get("sex").and_then(|x| x.as_str()).map(|s| s.to_lowercase()) {
            Some(s) if s == "male" => true,
            Some(s) if s == "female" => false,
            Some(_) => false,
            None => male,
        };
        let mut hair_diam = f("hair_diameter_um", 0.0);
        if hair_diam > 0.0 {
            hair_diam = clip(hair_diam, 12.0, 150.0);
        }
        let mut curl = f("hair_curl", -1.0);
        if curl >= 0.0 {
            curl = clip(curl, 0.0, 1.0);
        }
        SkinParams {
            male: eff_male,
            melanin_level: clip(f("melanin_level", 0.35), 0.0, 1.0),
            epidermis_thickness_scale: clip(f("epidermis_thickness_scale", 1.0), 0.4, 4.0),
            follicle_density_scale: clip(f("follicle_density_scale", 1.0), 0.0, 2.0),
            hair_diameter_um: hair_diam,
            age_years: clip(f("age_years", 35.0), 18.0, 95.0),
            hair_length_scale: clip(f("hair_length_scale", 1.0), 0.05, 5.0),
            hair_curl: curl,
            haematocrit: clip(f("haematocrit", if eff_male { 0.46 } else { 0.42 }), 0.15, 0.65),
        }
    }
}

/// (dermal thickness multiplier, rete amplitude multiplier, grey hair fraction)
pub fn age_factors(age: f64) -> (f64, f64, f64) {
    let decades = f64::max(0.0, (age - 20.0) / 10.0);
    let derm = f64::max(0.55, 1.0 - 0.06 * decades);
    let rete = f64::max(0.45, 1.0 - 0.45 * f64::min(1.0, f64::max(0.0, (age - 20.0) / 60.0)));
    let grey = clip((age - 45.0) / 35.0, 0.0, 0.85);
    (derm, rete, grey)
}

/// Effective tissue properties of one candidate (SI metres and SI densities), `site_props` of the reference.
#[derive(Clone, Copy, Debug, Default)]
pub struct Props {
    pub epi_m: f64,
    pub sc_m: f64,
    pub sc_layers: f64,
    pub dermis_m: f64,
    pub subcutis_m: f64,
    pub rete_amp_m: f64,
    pub rete_sp_m: f64,
    pub fol_cm2: f64,
    pub term_frac: f64,
    pub diam_m: f64,
    pub len_m: f64,
    pub bulb_m: f64,
    pub tilt_rad: f64,
    pub curl: f64,
    pub ecc_cm2: f64,
    pub apocrine: f64,
    pub seb_scale: f64,
    pub cap_mm2: f64,
    pub mel_mm2: f64,
    pub lang_mm2: f64,
    pub mech_cm2: f64,
}

pub fn site_props(site: i32, p: &SkinParams) -> Props {
    let s = site.clamp(0, 20) as usize;
    let lut = &SITES[s];
    let (derm_age, rete_age, _) = age_factors(p.age_years);
    let epi_scale = p.epidermis_thickness_scale;
    let derm_sex = if p.male { 1.08 } else { 0.96 };
    let sub_delta = if p.male { -0.0015 } else { 0.0020 };
    let special = s == 9 || s == 10 || s == 12 || s == 16;
    let epi_m = lut.epi_um * 1e-6 * epi_scale;
    let sc_m = lut.sc_um * 1e-6 * epi_scale;
    let dermis_m = lut.dermis_um * 1e-6 * derm_sex * derm_age;
    let mut subcutis_m = f64::max(0.0004, lut.subcutis_mm * 1e-3 + if special { sub_delta } else { 0.0 });
    if s == 0 {
        subcutis_m = 0.0;
    }
    let rete_amp_m = lut.rete_um * 1e-6 * rete_age;
    let rete_sp_m = if s > 0 { lut.rete_sp_um * 1e-6 } else { 110e-6 };
    let fol_cm2 = lut.fol_cm2 * p.follicle_density_scale;
    let term_frac = if p.male { lut.term_m } else { lut.term_f };
    let mut diam_um = lut.diam_um;
    if p.hair_diameter_um > 0.0 {
        diam_um = if fol_cm2 > 0.0 { p.hair_diameter_um } else { 0.0 };
    }
    let len_m = (if p.male { lut.len_m } else { lut.len_f }) * 1e-3 * p.hair_length_scale;
    let curl = if p.hair_curl >= 0.0 { p.hair_curl } else { lut.curl };
    Props {
        epi_m,
        sc_m,
        sc_layers: f64::max(1.0, (lut.sc_layers * epi_scale).round_ties_even()),
        dermis_m,
        subcutis_m,
        rete_amp_m,
        rete_sp_m,
        fol_cm2,
        term_frac,
        diam_m: diam_um * 1e-6,
        len_m,
        bulb_m: lut.bulb_mm * 1e-3,
        tilt_rad: lut.tilt_deg * (PI / 180.0),
        curl,
        ecc_cm2: lut.ecc_cm2,
        apocrine: lut.apocrine,
        seb_scale: lut.seb_scale,
        cap_mm2: lut.cap_mm2,
        mel_mm2: lut.mel_mm2,
        lang_mm2: lut.lang_mm2,
        mech_cm2: lut.mech_cm2,
    }
}

/// World-continuous DEJ undulation offset in metres (+ = papilla toward the surface, - = rete peg deeper).
pub fn dej_offset(p: V3, rete_amp_m: f64, rete_sp_m: f64) -> f64 {
    let k = (2.0 * PI) / rete_sp_m;
    let mut w = 0.0;
    for d in TET_DIRS.iter() {
        let phase = k * ((p[0] * d[0] + p[1] * d[1]) + p[2] * d[2]);
        let (_, c) = sincos(phase);
        w = w + c;
    }
    (0.125 * rete_amp_m) * w
}

#[inline]
pub fn norm_sq(a: V3) -> f64 {
    (a[0] * a[0] + a[1] * a[1]) + a[2] * a[2]
}

/// Deterministic orthonormal tangent basis (u, v) for the outward unit normal n.
pub fn tangent_frame(n: V3) -> (V3, V3) {
    let use_y = n[0].abs() > 0.8660254037844386;
    let r: V3 = if use_y { [0.0, 1.0, 0.0] } else { [1.0, 0.0, 0.0] };
    let dot = (r[0] * n[0] + r[1] * n[1]) + r[2] * n[2];
    let mut u = [r[0] - dot * n[0], r[1] - dot * n[1], r[2] - dot * n[2]];
    let un = norm_sq(u).sqrt();
    if un > 1e-12 {
        let d = f64::max(un, 1e-12);
        u = [u[0] / d, u[1] / d, u[2] / d];
    } else {
        u = [1.0, 0.0, 0.0];
    }
    (u, cross3(n, u))
}

/// Anatomical lie direction of hair in the tangent plane.
pub fn hair_flow_dir(p: V3, n: V3, site: i32) -> V3 {
    let mut pref: V3 = [0.0, -1.0, 0.0];
    if n[1].abs() > 0.92 {
        pref[0] = if p[0] >= 0.0 { 0.35 } else { -0.35 };
        pref[1] = 0.0;
        pref[2] = -0.9367497;
    }
    if site == 2 {
        pref[0] = if p[0] >= 0.0 { 0.94 } else { -0.94 };
        pref[1] = 0.25;
        pref[2] = -0.22;
    }
    if site == 3 {
        pref[0] = 0.0;
        pref[1] = 0.85;
        pref[2] = 0.5267827;
    }
    let dot = (pref[0] * n[0] + pref[1] * n[1]) + pref[2] * n[2];
    let t = [pref[0] - dot * n[0], pref[1] - dot * n[1], pref[2] - dot * n[2]];
    let tn = norm_sq(t).sqrt();
    if tn > 1e-9 {
        let d = f64::max(tn, 1e-9);
        [t[0] / d, t[1] / d, t[2] / d]
    } else {
        tangent_frame(n).0
    }
}

// ---------------------------------------------------------------------------------------------------------------
// the skin as a generator sees it
// ---------------------------------------------------------------------------------------------------------------
/// Field queries of the skin: signed distance (metres, NaN already mapped to +1 m), outward normal, site class.
pub trait SkinQuery {
    fn sd(&self, p: V3) -> f64;
    fn normal(&self, p: V3) -> V3;
    fn site(&self, p: V3) -> i32;
    /// grid spacing of the signed-distance field
    fn h(&self) -> f64;
    fn synthetic(&self) -> bool;
    fn male(&self) -> bool;
    fn may_have_skin(&self, lo: V3, hi: V3, max_depth: f64, max_out: f64) -> bool;
}

/// The `skin_site` field kept as one byte per node (categorical 1..20, 0 = none): a quarter of the memory of the f32
/// file, so that every worker can hold it. Lookup is the nearest node, as in `Field::nearest`.
pub struct SiteGrid {
    origin: [f64; 3],
    h: f64,
    shape: [i64; 3],
    data: Vec<u8>,
}

impl SiteGrid {
    fn enc(v: f32) -> u8 {
        if v.is_finite() {
            (v as f64).round_ties_even().clamp(0.0, 255.0) as u8
        } else {
            0
        }
    }
    /// From the header json and the little-endian f32 bytes of a one-component field.
    pub fn from_parts(header_json: &str, bytes: &[u8]) -> Result<SiteGrid, String> {
        let h: crate::field::FieldHeader = serde_json::from_str(header_json).map_err(|e| format!("skin_site header: {e}"))?;
        let [nx, ny, nz] = h.shape;
        if h.components != 1 || nx < 2 || ny < 2 || nz < 2 || bytes.len() != (nx * ny * nz) as usize * 4 {
            return Err(format!("skin_site: unsupported shape {:?} / {} bytes", h.shape, bytes.len()));
        }
        let data = bytes.chunks_exact(4).map(|c| Self::enc(f32::from_le_bytes([c[0], c[1], c[2], c[3]]))).collect();
        Ok(SiteGrid { origin: h.origin_m, h: h.spacing_m, shape: h.shape, data })
    }
    pub fn from_field(f: &Field) -> SiteGrid {
        SiteGrid { origin: f.origin(), h: f.spacing(), shape: f.shape(), data: f.data.iter().map(|&v| Self::enc(v)).collect() }
    }
    pub fn mem_bytes(&self) -> usize {
        self.data.len()
    }
    /// Nearest node: node `floor((p - origin) / h + 0.5)`; None outside the grid.
    pub fn nearest(&self, p: [f64; 3]) -> Option<i32> {
        let f = [(p[0] - self.origin[0]) / self.h + 0.5, (p[1] - self.origin[1]) / self.h + 0.5, (p[2] - self.origin[2]) / self.h + 0.5];
        if !(f[0].abs() < 4.0e18 && f[1].abs() < 4.0e18 && f[2].abs() < 4.0e18) {
            return None;
        }
        let fl = |x: f64| {
            let t = x as i64;
            if (t as f64) > x {
                t - 1
            } else {
                t
            }
        };
        let (i, j, k) = (fl(f[0]), fl(f[1]), fl(f[2]));
        let [nx, ny, nz] = self.shape;
        if i < 0 || j < 0 || k < 0 || i >= nx || j >= ny || k >= nz {
            return None;
        }
        Some(self.data[((i * ny + j) * nz + k) as usize] as i32)
    }
}

/// Staged or live subject: signed_distance (trilinear) + skin_site (nearest node).
pub struct FieldSkin<'a> {
    pub sd_field: &'a Field,
    pub site_field: &'a SiteGrid,
    pub male: bool,
    grad_h: f64,
}

impl<'a> FieldSkin<'a> {
    pub fn new(sd_field: &'a Field, site_field: &'a SiteGrid, male: bool) -> Self {
        FieldSkin { sd_field, site_field, male, grad_h: 0.5 * sd_field.spacing() }
    }
}

impl SkinQuery for FieldSkin<'_> {
    #[inline]
    fn sd(&self, p: V3) -> f64 {
        let v = self.sd_field.sample1(p);
        if v.is_finite() {
            v
        } else {
            1.0
        }
    }
    fn normal(&self, p: V3) -> V3 {
        let h = self.grad_h;
        let mut g = [0.0; 3];
        for ax in 0..3 {
            let mut a = p;
            let mut b = p;
            a[ax] += h;
            b[ax] -= h;
            g[ax] = (self.sd(a) - self.sd(b)) / (2.0 * h);
        }
        let gn = norm_sq(g).sqrt();
        if gn > 1e-12 {
            let d = f64::max(gn, 1e-12);
            [g[0] / d, g[1] / d, g[2] / d]
        } else {
            [0.0, 1.0, 0.0]
        }
    }
    #[inline]
    fn site(&self, p: V3) -> i32 {
        self.site_field.nearest(p).unwrap_or(0)
    }
    fn h(&self) -> f64 {
        self.sd_field.spacing()
    }
    fn synthetic(&self) -> bool {
        false
    }
    fn male(&self) -> bool {
        self.male
    }
    fn may_have_skin(&self, lo: V3, hi: V3, max_depth: f64, max_out: f64) -> bool {
        let cen = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])];
        let d = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
        let half_diag = 0.5 * ((d[0] * d[0] + d[1] * d[1]) + d[2] * d[2]).sqrt();
        let sd_c = self.sd(cen);
        if sd_c > max_out + half_diag + self.h() {
            return false;
        }
        if sd_c < -(max_depth + half_diag + self.h()) {
            return false;
        }
        true
    }
}

/// Flat skin at z = 0 (body interior z < 0, normal +Z), one site everywhere: the vectors "subject": "synthetic".
pub struct SyntheticSkin {
    pub site_id: i32,
    pub male: bool,
}

impl SkinQuery for SyntheticSkin {
    #[inline]
    fn sd(&self, p: V3) -> f64 {
        p[2]
    }
    fn normal(&self, _p: V3) -> V3 {
        [0.0, 0.0, 1.0]
    }
    fn site(&self, _p: V3) -> i32 {
        self.site_id
    }
    fn h(&self) -> f64 {
        0.001
    }
    fn synthetic(&self) -> bool {
        true
    }
    fn male(&self) -> bool {
        self.male
    }
    fn may_have_skin(&self, lo: V3, hi: V3, max_depth: f64, max_out: f64) -> bool {
        !(hi[2] < -max_depth - 0.004 || lo[2] > max_out + 0.004)
    }
}

// ---------------------------------------------------------------------------------------------------------------
// seamless surface lattice and the features every level shares
// ---------------------------------------------------------------------------------------------------------------
#[derive(Clone, Copy, Debug)]
pub struct Cand {
    pub pos: V3,
    pub nrm: V3,
    pub u: V3,
    pub v: V3,
    pub site: i32,
    pub seed: u64,
}

/// Jittered points on the outer surface from a world-fixed lattice of edge `spacing`; each cell whose centre has
/// `-spacing/2 <= sd < spacing/2` emits `n_per_cell` candidates; ownership is the half-open box [lo, hi).
pub fn surface_lattice_candidates(
    sk: &dyn SkinQuery,
    lo: V3,
    hi: V3,
    spacing: f64,
    seed_gen_id: &str,
    lattice_id: i64,
    global_seed: i64,
    n_per_cell: usize,
    pad_cells: i64,
) -> Vec<Cand> {
    let mut out = vec![];
    let mut i0 = [0i64; 3];
    let mut i1 = [0i64; 3];
    for a in 0..3 {
        i0[a] = (lo[a] / spacing).floor() as i64 - pad_cells;
        i1[a] = (hi[a] / spacing).floor() as i64 + pad_cells + 1;
        if i1[a] - i0[a] <= 0 {
            return out;
        }
    }
    let ls = LatticeSeed::new(global_seed, seed_gen_id, STRUCTURE_ID, lattice_id);
    let half_s = 0.5 * spacing;
    for i in i0[0]..i1[0] {
        let cx = (i as f64 + 0.5) * spacing;
        for j in i0[1]..i1[1] {
            let cy = (j as f64 + 0.5) * spacing;
            for k in i0[2]..i1[2] {
                let c = [cx, cy, (k as f64 + 0.5) * spacing];
                let sdc = sk.sd(c);
                if !(sdc >= -half_s && sdc < half_s) {
                    continue;
                }
                let base = ls.cell(i, j, k);
                for m in 0..n_per_cell {
                    let seed = if n_per_cell > 1 { crate::genseed::splitmix64(base ^ (m as u64)) } else { base };
                    let u0 = uniform(seed, 0) - 0.5;
                    let u1 = uniform(seed, 1) - 0.5;
                    let u2 = uniform(seed, 2) - 0.5;
                    let mut p = [c[0] + u0 * spacing, c[1] + u1 * spacing, c[2] + u2 * spacing];
                    for _ in 0..2 {
                        let sd_p = sk.sd(p);
                        let n_p = sk.normal(p);
                        p = [p[0] - sd_p * n_p[0], p[1] - sd_p * n_p[1], p[2] - sd_p * n_p[2]];
                    }
                    let sd_f = sk.sd(p);
                    let site = sk.site(p);
                    let keep = site > 0
                        && sd_f.abs() < 0.75 * spacing
                        && p[0] >= lo[0]
                        && p[0] < hi[0]
                        && p[1] >= lo[1]
                        && p[1] < hi[1]
                        && p[2] >= lo[2]
                        && p[2] < hi[2];
                    if !keep {
                        continue;
                    }
                    let n = sk.normal(p);
                    let (u, v) = tangent_frame(n);
                    out.push(Cand { pos: p, nrm: n, u, v, site, seed });
                }
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct Follicle {
    pub pos: V3,
    pub nrm: V3,
    pub u: V3,
    pub v: V3,
    pub site: i32,
    pub seed: u64,
    pub is_term: bool,
    pub is_anagen: bool,
    pub diam_m: f64,
    pub length_m: f64,
    pub bulb_m: f64,
    pub tilt_rad: f64,
    pub lie_dir: V3,
    pub exit_dir: V3,
    pub curl: f64,
    pub hair_melanin: f64,
    pub is_grey: bool,
    pub epi_m: f64,
    pub dermis_m: f64,
    pub seb_scale: f64,
    pub rank: f64,
}

/// The shared follicle generator of L2 and L3: bit-identical root, exit direction, diameter, bulb depth and length.
pub fn follicles_in_box(sk: &dyn SkinQuery, lo: V3, hi: V3, p: &SkinParams, global_seed: i64) -> Vec<Follicle> {
    let cands = surface_lattice_candidates(sk, lo, hi, FOLLICLE_SPACING_M, FOLLICLE_GEN_ID, FOLLICLE_LATTICE_ID, global_seed, FOLLICLE_CANDIDATES, 2);
    let cap_cm2 = FOLLICLE_CANDIDATES as f64 / ((FOLLICLE_SPACING_M * 100.0) * (FOLLICLE_SPACING_M * 100.0));
    let (_, _, grey_frac) = age_factors(p.age_years);
    let mut out = vec![];
    for c in cands {
        let sp = site_props(c.site, p);
        let p_exist = clip(sp.fol_cm2 / cap_cm2, 0.0, 1.0);
        if !(uniform(c.seed, 10) < p_exist) {
            continue;
        }
        let seed = c.seed;
        let site = c.site;
        let is_term = uniform(seed, 11) < sp.term_frac;
        let anagen_prob = if site == 1 || site == 2 || site == 3 { 0.85 } else { 0.55 };
        let is_anagen = uniform(seed, 12) < anagen_prob;
        let (g1, g2) = gauss_pair(uniform(seed, 13), uniform(seed, 14));
        let diam_term = sp.diam_m * clip(1.0 + 0.14 * g1, 0.65, 1.40);
        let diam_vell = 20e-6 * clip(1.0 + 0.18 * g1, 0.65, 1.35);
        let diam_m = if is_term { diam_term } else { diam_vell };
        let len_term = sp.len_m * clip(1.0 + 0.22 * g2, 0.35, 1.55) * if is_anagen { 1.0 } else { 0.55 };
        let len_vell = 0.0018 * clip(1.0 + 0.25 * g2, 0.45, 1.50);
        let length_m = if is_term { len_term } else { len_vell };
        let u_bulb = uniform(seed, 15);
        let bulb_term = sp.bulb_m * (0.85 + 0.30 * u_bulb) * if is_anagen { 1.0 } else { 0.45 };
        let bulb_vell = f64::min(sp.epi_m + 0.55 * sp.dermis_m, 0.00075 * (0.80 + 0.40 * u_bulb));
        let max_bulb = sp.epi_m + sp.dermis_m + 0.80 * sp.subcutis_m;
        let bulb_m = f64::min(if is_term { bulb_term } else { bulb_vell }, max_bulb);
        let (g3, g4) = gauss_pair(uniform(seed, 16), uniform(seed, 17));
        let tilt = clip(sp.tilt_rad + 0.10 * g3, 0.22, 1.38);
        let flow = hair_flow_dir(c.pos, c.nrm, site);
        let flow_side = cross3(c.nrm, flow);
        let az_jit = 0.22 * g4;
        let (sn_a, cs_a) = sincos(az_jit);
        let lie_dir = [cs_a * flow[0] + sn_a * flow_side[0], cs_a * flow[1] + sn_a * flow_side[1], cs_a * flow[2] + sn_a * flow_side[2]];
        let (sn_t, cs_t) = sincos(tilt);
        let exit_dir = [cs_t * lie_dir[0] + sn_t * c.nrm[0], cs_t * lie_dir[1] + sn_t * c.nrm[1], cs_t * lie_dir[2] + sn_t * c.nrm[2]];
        let is_grey = uniform(seed, 18) < grey_frac;
        let hair_melanin = if is_grey { 0.04 } else { clip(p.melanin_level + 0.08 * g1, 0.05, 0.98) };
        let curl = if is_term { sp.curl } else { 0.10 };
        out.push(Follicle {
            pos: c.pos,
            nrm: c.nrm,
            u: c.u,
            v: c.v,
            site,
            seed,
            is_term,
            is_anagen,
            diam_m,
            length_m,
            bulb_m,
            tilt_rad: tilt,
            lie_dir,
            exit_dir,
            curl,
            hair_melanin,
            is_grey,
            epi_m: sp.epi_m,
            dermis_m: sp.dermis_m,
            seb_scale: sp.seb_scale,
            rank: uniform(seed, 19),
        });
    }
    out
}

#[derive(Clone, Debug)]
pub struct Papilla {
    pub pos: V3,
    pub nrm: V3,
    pub u: V3,
    pub v: V3,
    pub site: i32,
    pub seed: u64,
    pub top_depth_m: f64,
    pub base_depth_m: f64,
    pub loop_rad_m: f64,
    pub rank: f64,
}

/// The shared dermal papilla / capillary loop generator of L3 and L4.
pub fn papillae_in_box(sk: &dyn SkinQuery, lo: V3, hi: V3, p: &SkinParams, global_seed: i64) -> Vec<Papilla> {
    let cands = surface_lattice_candidates(sk, lo, hi, PAPILLA_SPACING_M, PAPILLA_GEN_ID, PAPILLA_LATTICE_ID, global_seed, 1, 2);
    let cap_mm2 = 1.0 / ((PAPILLA_SPACING_M * 1000.0) * (PAPILLA_SPACING_M * 1000.0));
    let mut out = vec![];
    for c in cands {
        let sp = site_props(c.site, p);
        let p_exist = clip(sp.cap_mm2 / cap_mm2, 0.0, 1.0);
        if !(uniform(c.seed, 10) < p_exist) {
            continue;
        }
        let dej_off = dej_offset(c.pos, sp.rete_amp_m, sp.rete_sp_m);
        let dej_d = f64::max(sp.sc_m + 15e-6, sp.epi_m - dej_off);
        let top_d = dej_d + 12e-6 + 8e-6 * uniform(c.seed, 11);
        let base_d = f64::min(sp.epi_m + 0.45 * sp.dermis_m, top_d + 120e-6 + 60e-6 * uniform(c.seed, 12));
        let loop_rad_m = 3.0e-6 + 1.2e-6 * uniform(c.seed, 13);
        out.push(Papilla {
            pos: c.pos,
            nrm: c.nrm,
            u: c.u,
            v: c.v,
            site: c.site,
            seed: c.seed,
            top_depth_m: top_d,
            base_depth_m: base_d,
            loop_rad_m,
            rank: uniform(c.seed, 14),
        });
    }
    out
}

/// 3x4 row-major transform from local axes, scales and the translation relative to the tile corner.
pub fn make_transform_rows(pos_rel: V3, ex: V3, ey: V3, ez: V3, s: V3) -> [f64; 12] {
    [
        ex[0] * s[0], ey[0] * s[1], ez[0] * s[2], pos_rel[0],
        ex[1] * s[0], ey[1] * s[1], ez[1] * s[2], pos_rel[1],
        ex[2] * s[0], ey[2] * s[1], ez[2] * s[2], pos_rel[2],
    ]
}
