//! Scale levels L0-L8, the log ruler, and the round-number readout.
//!
//! `W` = screen width: metres of world across the viewport at the focus point.

/// Zoom limits. NAVIGATION.md says 3 m; at 16:9 a 3 m wide screen is only 1.69 m tall and cannot hold a 1.76 m body, so
/// the maximum is 4 m (spec gap reported in the engine README).
pub const W_MAX: f64 = 4.0;
/// 2 nm (E3; was 5 nm): a 1 nm feature then spans half the screen width.
pub const W_MIN: f64 = 2e-9;
/// Whole-body framing: body height 1.76 m plus 15 % margin must fit the screen height.
pub const BODY_FIT_HEIGHT: f64 = 2.05;

pub const LEVEL_NAMES: [&str; 9] = [
    "L0 Body",
    "L1 Organ",
    "L2 Organ part",
    "L3 Tissue",
    "L4 Cell",
    "L5 Organelle",
    "L6 Assembly",
    "L7 Protein",
    "L8 Atoms",
];

/// Screen width used when jumping to level n (keys 1..9). About 3x the level's typical size so a few structures of
/// that level fill the screen; L8 clamps to the minimum zoom.
pub fn level_width(level: usize) -> f64 {
    let w = match level.min(8) {
        0 => 3.6,
        1 => 0.3,
        2 => 0.03,
        3 => 3e-3,
        4 => 3e-5,
        5 => 3e-6,
        6 => 3e-7,
        7 => 3e-8,
        _ => W_MIN,
    };
    w.clamp(W_MIN, W_MAX)
}

/// Which level a screen width belongs to (nearest in log space to the jump widths).
pub fn level_of_width(w: f64) -> usize {
    let lw = w.max(1e-30).log10();
    let mut best = 0;
    let mut bd = f64::MAX;
    for l in 0..9 {
        let d = (level_width(l).log10() - lw).abs();
        if d < bd {
            bd = d;
            best = l;
        }
    }
    best
}

/// Position of the marker on the fixed log ruler, 0.0 at 1 m (top) .. 1.0 at 1 nm (bottom), clamped.
pub fn ruler_marker(w: f64) -> f64 {
    (-(w.max(1e-30)).log10() / 9.0).clamp(0.0, 1.0)
}

/// Tick positions of the ruler: (decade exponent, position). 1 m (0) .. 1 nm (-9).
pub fn ruler_ticks() -> Vec<(i32, f64)> {
    (0..=9).map(|i| (-i, i as f64 / 9.0)).collect()
}

/// Round to `sig` significant digits.
pub fn round_sig(x: f64, sig: i32) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    let mag = x.abs().log10().floor() as i32;
    let p = 10f64.powi(sig - 1 - mag);
    (x * p).round() / p
}

fn trim_num(v: f64) -> String {
    let s = format!("{:.2}", v);
    let s = s.trim_end_matches('0').trim_end_matches('.');
    s.to_string()
}

/// Round-number length with the correct unit: "3.6 m", "30 cm", "40 µm", "5 nm". Two significant digits.
/// Units: m (>= 1 m), cm (1 cm..1 m), mm (1..10 mm), µm (1 µm..1 mm), nm (below 1 µm).
pub fn format_length(w: f64) -> String {
    let r = round_sig(w, 2);
    let (val, unit) = if r >= 1.0 {
        (r, "m")
    } else if r >= 1e-2 {
        (r * 1e2, "cm")
    } else if r >= 1e-3 {
        (r * 1e3, "mm")
    } else if r >= 1e-6 {
        (r * 1e6, "µm")
    } else {
        (r * 1e9, "nm")
    };
    // guard against round-up artefacts like 0.9999 -> 1
    format!("{} {}", trim_num(round_sig(val, 2)), unit)
}

pub fn format_screen_readout(w: f64) -> String {
    format!("SCREEN {} WIDE", format_length(w))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn readout_units() {
        assert_eq!(format_length(3.6), "3.6 m");
        assert_eq!(format_length(1.0), "1 m");
        assert_eq!(format_length(0.3), "30 cm");
        assert_eq!(format_length(0.03), "3 cm");
        assert_eq!(format_length(0.0123), "1.2 cm");
        assert_eq!(format_length(0.004), "4 mm");
        assert_eq!(format_length(0.0004), "400 µm");
        assert_eq!(format_length(4e-5), "40 µm");
        assert_eq!(format_length(3e-6), "3 µm");
        assert_eq!(format_length(7.5e-7), "750 nm");
        assert_eq!(format_length(5e-9), "5 nm");
        assert_eq!(format_length(2e-9), "2 nm");
        assert_eq!(format_length(1.04e-8), "10 nm");
        assert_eq!(format_screen_readout(4e-5), "SCREEN 40 µm WIDE");
    }
    #[test]
    fn readout_value_matches_width_within_rounding() {
        // parse back and compare to within 5 % (two significant digits)
        let mut w = W_MIN;
        while w < W_MAX {
            let s = format_length(w);
            let mut it = s.split(' ');
            let v: f64 = it.next().unwrap().parse().unwrap();
            let u = it.next().unwrap();
            let f = match u {
                "m" => 1.0,
                "cm" => 1e-2,
                "mm" => 1e-3,
                "µm" => 1e-6,
                "nm" => 1e-9,
                _ => panic!("unit {u}"),
            };
            assert!((v * f / w - 1.0).abs() < 0.06, "{w} -> {s}");
            w *= 1.07;
        }
    }
    #[test]
    fn ruler_endpoints() {
        assert_eq!(ruler_marker(1.0), 0.0);
        assert!((ruler_marker(1e-9) - 1.0).abs() < 1e-12);
        assert!((ruler_marker(1e-4) - 4.0 / 9.0).abs() < 1e-12);
        assert_eq!(ruler_marker(3.0), 0.0);
        assert!(ruler_marker(5e-9) < 1.0);
        assert!(ruler_marker(W_MIN) < 1.0 && ruler_marker(W_MIN) > ruler_marker(5e-9), "2 nm sits between 5 nm and the 1 nm end of the ruler");
        let t = ruler_ticks();
        assert_eq!(t.len(), 10);
        assert_eq!(t[9].0, -9);
        // marker is monotonic in log width
        let mut prev = -1.0;
        let mut w = W_MAX;
        while w > W_MIN {
            let m = ruler_marker(w);
            assert!(m >= prev);
            prev = m;
            w *= 0.9;
        }
    }
    #[test]
    fn levels_ordered_and_in_range() {
        let mut prev = f64::MAX;
        for l in 0..9 {
            let w = level_width(l);
            assert!(w <= prev && (W_MIN..=W_MAX).contains(&w));
            prev = w;
            assert_eq!(level_of_width(w), l);
        }
        assert_eq!(level_width(8), W_MIN);
    }
}
