//! The same lattice equations with different motion drivers. The VL example
//! depicts a fast skeletal fibre, not a claim of sampled fibre type.
//! Crown pitch, bare zone and stroke are inherited from the contractile
//! section. Select one central lattice plane, one visible motor per crown
//! alternating faces. Every other row above 330 nm, every third above 800 nm.
use super::{cell_l5_organelles::*, cell_l6_molecular::actin};
use crate::{genseed::uniform, kcmath::sincos, math::v3};
use std::f64::consts::TAU;

pub const CARDIAC: &str = "heart.l6.actomyosin";
pub const SKELETAL: &str = "skeletal.l6.actomyosin";

pub fn isoform(p: Profile) -> Option<&'static str> {
    match p.surface {
        "cardiac_myocyte" => Some("cardiac MYH7 / TNNT2 / TNNI3"),
        "skeletal_myocyte" => Some("skeletal_myocyte MYH2 / TNNT3 / TNNI2 (fast example)"),
        _ => None,
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Motion {
    pub period: f64,
    pub phase: f64,
    pub duty: f64,
    pub stroke: f64,
    pub half: f64,
    pub bare: f64,
    pub pitch: f64,
    pub thin: f64,
}
impl Motion {
    pub fn rest(p: Profile) -> Self {
        Self {
            period: if p.surface == "cardiac_myocyte" {
                2200.
            } else {
                2400.
            },
            phase: 0.,
            duty: 0.,
            stroke: 6.,
            half: 800.,
            bare: 80.,
            pitch: 14.3,
            thin: 1000.,
        }
    }
}
pub fn organelles(p: &Parent, s: &mut Scene) {
    if !p.profile.muscle() {
        return;
    }
    for sign in [-1., 1.] {
        let y = sign * 690.;
        mitochondrion(
            s,
            v3(450., y, 0.),
            0.74,
            if p.profile.row == "muscle" { 7 } else { 10 },
        );
        for i in -4..5 {
            let x = i as f64 * 380.;
            s.rod(
                "sarcoplasmic_reticulum",
                "sarcoplasm",
                v3(x, sign * 396., -20.),
                v3(x + 380., sign * 350., -20.),
                24.,
                TEAL,
            )
        }
    }
}
pub fn filaments(p: &Parent, s: &mut Scene, w: f64, m: Motion) {
    if !p.profile.muscle() {
        return;
    }
    let cardiac = p.profile.surface == "cardiac_myocyte";
    let period = m.period.clamp(1450., 3300.);
    let ry = if cardiac { 42. } else { 43. };
    let c = 600.;
    let nrows = if w < 340. {
        (w * 0.52 / ry).ceil() as i32
    } else {
        7
    };
    let stride = if w > 800. {
        3
    } else if w > 330. {
        2
    } else {
        1
    };
    for row in -nrows..=nrows {
        if row % stride != 0 {
            continue;
        }
        let y = ry * row as f64;
        for unit in -1..=1 {
            let mid = period * unit as f64;
            if (mid - c).abs() > period * 0.5 + 0.71 * w {
                continue;
            }
            let lo = (c - 0.72 * w).max(mid - m.half);
            let hi = (c + 0.72 * w).min(mid + m.half);
            if hi > lo {
                let step = if w <= 330. { 3.5 } else { 32. };
                for k in (lo / step).floor() as i32..(hi / step).ceil() as i32 {
                    let x = k as f64 * step;
                    s.rod(
                        "thick_filament",
                        "myofibril",
                        v3(x.max(mid - m.half), y, 0.),
                        v3((x + step).min(mid + m.half), y, 0.),
                        7.5,
                        CORAL,
                    );
                }
            }
            if w > 500. {
                s.rod(
                    "M_line",
                    "myofibril",
                    v3(mid, y - 45., -12.),
                    v3(mid, y + 45., -12.),
                    7.,
                    CREAM,
                );
                s.rod(
                    "Z_disc",
                    "myofibril",
                    v3(mid + period * 0.5, y - 65., -18.),
                    v3(mid + period * 0.5, y + 65., -18.),
                    28.,
                    LILAC,
                );
            }
            for side in [-1., 1.] {
                let z = mid + side * period * 0.5;
                let a = z - side * m.thin;
                let left = a.min(z).max(c - 0.72 * w);
                let right = a.max(z).min(c + 0.72 * w);
                if right > left {
                    let yy = y + ry * 0.5;
                    if w <= 460. {
                        let org = v3(z, yy, 1.);
                        actin(
                            s,
                            org,
                            ((left - z) / 2.75).ceil() as i32,
                            ((right - z) / 2.75).floor() as i32,
                            true,
                        );
                        let strand = |x: f64| {
                            let (si, co) = sincos(x * TAU / 72. + row as f64);
                            org + v3(x, 3.1 * si, 3.1 * co)
                        };
                        for k in
                            ((left - z) / 5.5).floor() as i32..((right - z) / 5.5).ceil() as i32
                        {
                            let x = 5.5 * k as f64;
                            s.rod(
                                "tropomyosin",
                                "thin_filament",
                                strand(x),
                                strand(x + 5.5),
                                0.82,
                                CREAM,
                            );
                            if k % 7 == 0 {
                                s.ball(
                                    if cardiac {
                                        "cardiac_troponin"
                                    } else {
                                        "skeletal_troponin"
                                    },
                                    "thin_filament",
                                    strand(x),
                                    2.8,
                                    LILAC,
                                )
                            }
                        }
                    } else {
                        s.rod(
                            "thin_filament",
                            "myofibril",
                            v3(left, yy, 1.),
                            v3(right, yy, 1.),
                            3.6,
                            MINT,
                        )
                    }
                }
                if w > 1150. {
                    continue;
                }
                for k in 0..((m.half - m.bare) / m.pitch).floor() as i32 {
                    let dist = m.bare + (k as f64 + 0.5) * m.pitch;
                    let x = mid + side * dist;
                    if (x - c).abs() > w * 0.71 + 8. {
                        continue;
                    }
                    let face = if (k + row) & 1 == 0 { 1. } else { -1. };
                    let id = ((row + 24) * 1000 + (unit + 2) * 100 + k) as u64;
                    let clock = (m.phase + uniform(p.seed, id)).rem_euclid(1.);
                    let reach = dist >= period * 0.5 - m.thin && m.duty > 0.;
                    let bound = reach && clock < m.duty;
                    let pull = if bound {
                        (0.5 - clock / m.duty) * m.stroke
                    } else {
                        2.2
                    };
                    let tip = v3(
                        x + side * pull,
                        y + face * if bound { 16.8 } else { 12.8 },
                        3.,
                    );
                    let knee = v3(x + side * (pull * 0.43 - 1.8), y + face * 10., 2.);
                    s.rod(
                        "S2",
                        "thick_filament",
                        v3(x, y + face * 5., 0.),
                        knee,
                        1.1,
                        GOLD,
                    );
                    s.rod("lever_arm", "thick_filament", knee, tip, 1.05, GOLD);
                    s.egg(
                        "myosin_S1",
                        "thick_filament",
                        tip,
                        v3(3.35, 2.35, 2.2),
                        if bound { CREAM } else { GOLD },
                    );
                }
            }
        }
    }
}
