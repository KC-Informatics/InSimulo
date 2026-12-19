//! Curved, two-sided membrane in the parent's frame. See mem.pm.bilayer_thickness
//! and cyto.* in cell_interior/records.json. Headgroup separation 4.4 nm.
//! One illustrated lipid per 4 x 4 sites at 100 nm, one per 8 x 8 above
//! 160 nm and one per 16 x 16 above 320 nm. Stable subsets, no resampling.
//! Only the central 40% of viewport depth is sectioned. The front 20%
//! of that slab is open to expose the complexes. Quotas are display choices.
//! F1 heads and stalk envelopes follow PMC3161574. The two faces of the
//! inner mitochondrial membrane are matrix and intermembrane space.
use super::cell_l5_organelles::*;
use crate::{
    genseed::{cell_seed, uniform},
    kcmath::sincos,
    math::{v3, V3},
};
use std::f64::consts::TAU;
pub const ID: &str = "cell.l6.membrane_patch";
pub const EDGE: f64 = 96.;
pub const HALF: f64 = 2.2;

pub fn sheet(x: f64, z: f64, r: f64) -> (V3, V3) {
    let n = v3(x / r, 1., z / r).norm();
    (v3(x, -(x * x + z * z) / (2. * r), z), n)
}
fn basis(n: V3) -> (V3, V3) {
    let a = if n.x.abs() > 0.8660254037844386 { Y } else { X };
    let u = (a - n * n.dot(a)).norm();
    (u, n.cross(u))
}
pub fn owner(x: f64, z: f64) -> [i64; 2] {
    [
        (x / EDGE + 0.5).floor() as i64,
        (z / EDGE + 0.5).floor() as i64,
    ]
}
pub fn seed(parent: &Parent, i: i64, j: i64) -> u64 {
    cell_seed(parent.seed as i64, ID, parent.profile.surface, 1, i, 0, j)
}
pub fn lipid(parent: &Parent, i: i64, j: i64) -> V3 {
    let key = seed(parent, i, j);
    let x = i as f64 * 3. + (uniform(key, 0) - 0.5) * 0.52;
    let z = j as f64 * 3. + (uniform(key, 1) - 0.5) * 0.52;
    sheet(x, z, parent.radius).0
}
fn channel(s: &mut Scene, p: V3, n: V3, name: &'static str, colour: Color) {
    let (u, v) = basis(n);
    for k in 0..6 {
        let (a, b) = sincos(TAU * k as f64 / 6.);
        let d = u * a + v * b;
        s.rod(
            name,
            "plasma_membrane",
            p + d * 2.8 - n * 4.6,
            p + d * 3.2 + n * 4.4,
            1.52,
            colour,
        );
        s.ball(name, "extracellular", p + d * 3.3 + n * 5., 1.64, CREAM)
    }
}
fn pump(s: &mut Scene, p: V3, n: V3) {
    let (u, v) = basis(n);
    for k in 0..10 {
        let (a, b) = sincos(TAU * k as f64 / 10.);
        let q = p + u * (a * 2.7) + v * (b * 1.8);
        s.rod(
            "Na_K_ATPase",
            "plasma_membrane",
            q - n * 2.9,
            q + n * 2.9,
            0.84,
            TEAL,
        )
    }
    for (i, x) in [-1., 0., 1.].iter().enumerate() {
        s.ball(
            "ATPase_cytosolic_domain",
            "cytosol",
            p + u * (*x * 2.2) - n * (5. + (i % 2) as f64 * 2.4),
            2.35,
            MINT,
        )
    }
    s.ball(
        "ATPase_beta",
        "extracellular",
        p + n * 4.1 + u * 1.5,
        2.1,
        GOLD,
    )
}
fn enzyme(s: &mut Scene, p: V3, n: V3) {
    let (u, v) = basis(n);
    for i in 0..8 {
        let (a, b) = sincos(TAU * i as f64 / 8.);
        let c = p + u * (a * 2.2) + v * (b * 2.2);
        s.rod(
            "Fo",
            "inner_mitochondrial_membrane",
            c - n * 2.,
            c + n * 2.,
            0.98,
            TEAL,
        )
    }
    s.rod("rotor_stalk", "matrix", p - n * 2., p - n * 8., 1., CREAM);
    for i in 0..6 {
        let (a, b) = sincos(TAU * i as f64 / 6.);
        s.ball(
            "ATP_synthase_F1",
            "matrix",
            p - n * 11. + u * (a * 3.) + v * (b * 3.),
            2.14,
            if i % 2 == 0 { GOLD } else { CORAL },
        )
    }
    s.rod(
        "peripheral_stalk",
        "matrix",
        p + u * 3.,
        p + u * 5. - n * 11.,
        0.72,
        CREAM,
    )
}
pub fn ribosome(s: &mut Scene, p: V3) {
    s.egg("80S_60S", "cytosol", p, v3(11., 8., 9.), LILAC);
    s.egg(
        "80S_40S",
        "cytosol",
        p + Y * 8. + X * 2.,
        v3(9., 5.5, 6.5),
        BLUE,
    );
    s.ball("80S_head", "cytosol", p + v3(8., 7., 2.), 4., MINT)
}
pub fn proteasome(s: &mut Scene, p: V3) {
    for k in 0..4 {
        for j in 0..7 {
            let (a, b) = sincos(TAU * (j as f64 + 0.22 * (k % 2) as f64) / 7.);
            s.ball(
                "26S_core",
                "cytosol",
                p + v3(a * 4.4, 4. * k as f64 - 6., b * 4.4),
                2.15,
                if k == 0 || k == 3 { BLUE } else { TEAL },
            )
        }
    }
    for sign in [-1., 1.] {
        s.egg(
            "19S_cap",
            "cytosol",
            p + Y * (sign * 11.),
            v3(7., 4.5, 6.),
            GOLD,
        );
        s.ball("19S_lid", "cytosol", p + v3(2., sign * 15., 0.), 3.8, CREAM)
    }
}
pub fn actin(s: &mut Scene, origin: V3, lo: i32, hi: i32, muscle: bool) {
    for i in lo..=hi {
        let x = i as f64 * 2.75;
        let (a, b) = sincos(x * TAU / 72. + (i & 1) as f64 * TAU * 0.5);
        s.ball(
            "F_actin",
            if muscle { "thin_filament" } else { "cytosol" },
            origin + v3(x, 1.48 * a, 1.48 * b),
            2.36,
            if i & 1 == 0 { MINT } else { TEAL },
        )
    }
}
fn tubule(s: &mut Scene, p: V3) {
    for k in 0..13 {
        let (a, b) = sincos(TAU * k as f64 / 13.);
        for j in -8..=8 {
            s.ball(
                if j & 1 == 0 {
                    "alpha_tubulin"
                } else {
                    "beta_tubulin"
                },
                "cytosol",
                p + v3(4. * j as f64 + k as f64 * 0.31, 10.2 * a, 10.2 * b),
                2.36,
                if j & 1 == 0 { BLUE } else { LILAC },
            )
        }
    }
}
fn specialty(surface: &str) -> &'static str {
    match surface {
        "active_zone" => "presynaptic_CaV",
        "slit_diaphragm" => "nephrin",
        "brush_border" => "apical_cotransporter",
        "lamellar" => "surfactant_export",
        "ciliary_base" => "ciliary_channel",
        "uroplakin" => "uroplakin_plaque",
        "microvilli" => "brush_border_transporter",
        "endothelial" => "endothelial_channel",
        "desmosome" => "cadherin",
        "canaliculus" => "gastric_H_K_ATPase",
        "colloid" => "apical_iodide_transport",
        "neuronal" => "neuronal_channel",
        "retinal" => "retinal_transport",
        "caveolae" => "caveolar_domain",
        "lymphocyte" => "antigen_receptor",
        "hepatic_er" => "hepatocyte_transport",
        "canalicular" => "mechanosensitive_channel",
        _ => "secretory_docking_site",
    }
}
// A surface of a smooth ER tubule, or concentric surfactant sheets
// in a type II lamellar body. Only three depth rows of lipids are shown
// per sheet. Geometry is illustrative, not a measured molecular complex.
fn internal(parent: &Parent, s: &mut Scene, base: V3, half: i64, stride: i64) {
    let er = parent.profile.surface == "hepatic_er";
    let (u, n) = if er { er_basis() } else { (X, Y) };
    let z = u.cross(n);
    let radius = if er {
        36. * (parent.radius / 6900.).min(1.)
    } else {
        250.
    };
    for layer in 0..if er { 1 } else { 5 } {
        let r = radius - 6. * layer as f64;
        if r < 5. {
            break;
        }
        for i in -half..=half {
            for j in -2..=0 {
                let loc = lipid(parent, i * stride, j * stride);
                let (x, d) = (loc.x, loc.z);
                if !er && x.abs() > r * 1.26 {
                    continue;
                }
                if er
                    && [-30., -10., 10., 30.]
                        .iter()
                        .any(|a| (x - a).abs() < 1.8 && d.abs() < 2.)
                {
                    continue;
                }
                let (sn, cs) = sincos(if er { d / r } else { x / r });
                let normal = if er { n * cs + z * sn } else { n * cs + u * sn };
                let pos = base - n * radius + normal * r + if er { u * x } else { z * d };
                for side in [-1., 1.] {
                    let h = normal * side;
                    s.ball(
                        "headgroup",
                        if !er {
                            "surfactant"
                        } else if side < 0. {
                            "er_lumen"
                        } else {
                            "cytosol"
                        },
                        pos + h * HALF,
                        0.58,
                        if side < 0. { MINT } else { CREAM },
                    );
                    for sign in [-1., 1.] {
                        let lateral = if er { u } else { u * cs - n * sn } * (sign * 0.19);
                        s.rod(
                            "acyl_tail",
                            "lipid_core",
                            pos + h * 0.18 + lateral * 1.3,
                            pos + h * 1.82 + lateral,
                            0.20,
                            TEAL,
                        );
                    }
                }
            }
        }
    }
    if er {
        for k in 0..4 {
            let t = base + u * (-30. + 20. * k as f64);
            s.rod(
                "ER_anchor",
                "er_membrane",
                t - n * 3.,
                t + n * 4.,
                1.18,
                BLUE,
            );
            s.ball(
                "ER_enzyme",
                "cytosol",
                t + n * 5.4,
                3.3,
                if k % 2 == 0 { CORAL } else { LILAC },
            );
            s.ball(
                "ER_enzyme_lobe",
                "cytosol",
                t + n * 6.9 + u * 2.6,
                2.25,
                GOLD,
            );
            s.ball(
                "ER_enzyme_lobe",
                "cytosol",
                t + n * 4.8 - u * 2.5,
                1.9,
                CREAM,
            );
        }
    }
}
pub fn patch(parent: &Parent, s: &mut Scene, centre: V3, w: f64, crista: bool) {
    let base = if crista { centre } else { parent.site(6) };
    let width = w.clamp(80., 600.);
    let stride = if width <= 160. {
        1
    } else if width <= 320. {
        2
    } else {
        4
    };
    let half = (width * 0.65 / (3. * stride as f64)).ceil() as i64;
    let dz = (width * 0.20 / (3. * stride as f64)).ceil() as i64;
    let profile = parent.profile.surface;
    if !crista && parent.specialised && matches!(profile, "hepatic_er" | "lamellar") {
        return internal(parent, s, base, half, stride);
    }
    let is_apical = matches!(
        profile,
        "microvilli" | "brush_border" | "slit_diaphragm" | "canaliculus" | "colloid"
    );
    let (inner, outer) = if crista {
        ("matrix", "intermembrane_space")
    } else {
        ("cytosol", "extracellular")
    };
    let proteins = if crista {
        [-28., -9., 9., 28.]
    } else {
        [-30., -9., 11., 32.]
    };
    for (k, x) in proteins.iter().enumerate() {
        let (loc, n) = sheet(*x, 0., parent.radius);
        let p = base + loc;
        if crista {
            enzyme(s, p, n)
        } else if k == 0 && !is_apical {
            pump(s, p, n)
        } else if k == 2 {
            for side in [-1., 1.] {
                let d = side * 1.6;
                let branch = p + X * (d * 1.6) + n * 10.;
                let stem = branch + n * 3.5 + X * side;
                s.rod("glycan_stem", outer, branch, stem, 0.48, MINT);
                for dx in [-1., 1.] {
                    let tip = stem + X * (dx * 1.27) + n * 2.4;
                    s.rod("glycan_branch", outer, stem, tip, 0.49, MINT);
                    s.ball("glycan_tip", outer, tip, 0.78, GOLD);
                }
                s.rod(
                    "receptor",
                    "plasma_membrane",
                    p + X * d - n * 4.,
                    p + X * d + n * 6.,
                    1.2,
                    LILAC,
                );
                s.ball(
                    "receptor_ectodomain",
                    outer,
                    p + X * (d * 1.6) + n * 8.,
                    2.6,
                    CREAM,
                )
            }
        } else if k == 1 || k == 0 {
            channel(s, p, n, specialty(profile), CORAL)
        } else {
            channel(s, p, n, "ion_channel", BLUE)
        }
    }
    // Anti-overlap exclusion cylinders reserve the transmembrane footprints.
    for i in -half..=half {
        for j in -dz..=dz / 2 {
            let loc = lipid(parent, i * stride, j * stride);
            if proteins
                .iter()
                .any(|x| (loc.x - x).powi(2) + loc.z.powi(2) < 23.)
            {
                continue;
            }
            let (_, n) = sheet(loc.x, loc.z, parent.radius);
            for (side, comp, col) in [(1., outer, CREAM), (-1., inner, MINT)] {
                let p = base + loc;
                s.ball("headgroup", comp, p + n * (side * HALF), 0.52, col);
                for direction in [-1., 1.] {
                    let d = X * (direction * 0.19);
                    s.rod(
                        "acyl_tail",
                        "lipid_core",
                        p + n * (side * 0.18) + d * 1.3,
                        p + n * (side * 1.82) + d,
                        0.19,
                        TEAL,
                    )
                }
            }
        }
    }
    if crista {
        return;
    }
    if profile == "active_zone" {
        let c = base + v3(-9., -27., -3.);
        s.ring("docked_synaptic_vesicle", "bouton", c, 19., 2.1, 32, GOLD);
        s.rod(
            "docking_complex",
            "bouton",
            c + Y * 19.,
            c + Y * 24.,
            1.,
            CORAL,
        );
    } else {
        ribosome(s, base + v3(-28., -26., -5.));
        proteasome(s, base + v3(25., -26., -5.));
        actin(s, base + v3(0., -15., 8.), -5, 5, false);
        tubule(s, base + v3(0., -58., -4.));
    }
    if profile == "slit_diaphragm" {
        for k in -3..=3 {
            s.rod(
                "nephrin_bridge",
                outer,
                base + v3(12. * k as f64, 4., -1.),
                base + v3(12. * k as f64 + 5., 38., -1.),
                1.4,
                TEAL,
            )
        }
    }
}
