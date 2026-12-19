//! Normalised display cycles for the illustrative L5 sections.
//! Reference and nm units in tools/exchange_sections.py. No kinetic inference.
pub const ROUTES: &str = include_str!("../../../../data/routes/tissue/exchange_sections.json");

fn ease(t: f64, start: f64, stop: f64) -> f64 {
    let x = ((t - start) / (stop - start)).clamp(0., 1.);
    x * x * (3. - 2. * x)
}

pub fn frame(kind: &str, phase: f64) -> Vec<f64> {
    if !phase.is_finite() {
        return vec![];
    }
    let t = phase.rem_euclid(1.);
    match kind {
        "lung" => {
            let mut out = Vec::with_capacity(12);
            for i in 0..4 {
                let u = (t + i as f64 / 4.).fract();
                out.extend([
                    -240. + 930. * ease(u, 0., 0.78),
                    ease(u, 0.72, 0.79) - ease(u, 0.91, 1.),
                    ease(u, 0., 0.07) - ease(u, 0.75, 0.8),
                ]);
            }
            out
        }
        "cortex" => vec![
            ease(t, 0., 0.22) - ease(t, 0.8, 1.),
            20. * ease(t, 0.24, 0.49),
            ease(t, 0.24, 0.28) - ease(t, 0.51, 0.64),
            ease(t, 0.42, 0.50) - ease(t, 0.60, 0.72),
            ease(t, 0.45, 0.56) - ease(t, 0.76, 0.94),
        ],
        _ => vec![],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;

    #[test]
    fn exchange_parity() {
        let routes: Value = serde_json::from_str(ROUTES).unwrap();
        let cases: Vec<Value> =
            serde_json::from_str(include_str!("../../../testdata/exchange_sections.json")).unwrap();
        assert_eq!(cases.len(), 28);
        for row in cases {
            let name = row["kind"].as_str().unwrap();
            assert_eq!(routes[name]["parent"], format!("tissue.{name}.l4"));
            let got = frame(name, row["phase"].as_f64().unwrap());
            let expected = row["frame"].as_array().unwrap();
            assert_eq!(got.len(), expected.len());
            for (a, b) in got.iter().zip(expected) {
                assert!((a - b.as_f64().unwrap()).abs() < 1e-10);
            }
        }
        assert!(frame("unknown", 0.).is_empty());
        assert!(frame("lung", f64::NAN).is_empty());
    }
}
