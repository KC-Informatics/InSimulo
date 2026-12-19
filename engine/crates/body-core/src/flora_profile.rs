//! A deterministic display sample, never a cell census. The host generator
//! owns the attachment sites. Only the visual sample changes, not the solver.
use crate::microbiome::GUILD_IDS;
use serde_json::Value;

#[derive(Debug, Clone)]
pub struct FloraProfile {
    scales: [f64; 4],
    weights: [f64; 9],
}
pub const NICHES: [&str; 4] = ["colon", "oral", "skin", "vaginal"];
pub const COLOURS: [u32; 9] = [
    0x29c2ca, 0x73d584, 0xb291ed, 0xf3c44e, 0x59a7ff, 0xf34f45, 0x40c2c6, 0xf1ac40, 0x9d87f2,
];

pub fn niche(id: &str) -> Option<usize> {
    match id {
        "tissue.colon.l4" => Some(0),
        "tissue.oral_mucosa.l4" => Some(1),
        "skin.l4.epidermis_cells" => Some(2),
        "tissue.vaginal_wall.l4" => Some(3),
        _ => None,
    }
}
fn range(n: usize) -> std::ops::Range<usize> {
    if n == 0 {
        0..6
    } else {
        n + 5..n + 6
    }
}

impl FloraProfile {
    pub fn parse(raw: &str) -> Result<Self, String> {
        let val: Value = serde_json::from_str(raw).map_err(|e| e.to_string())?;
        let number = |x: &Value| {
            x.as_f64()
                .filter(|n| n.is_finite() && *n >= 0.)
                .ok_or_else(|| "Negative or invalid flora value".to_string())
        };
        let mut scales = [1.; 4];
        scales[0] = number(&val["biomass_scale"])?;
        let mut weights = [0.; 9];
        let w = val["guild_weights"]
            .as_object()
            .ok_or("Expected guild weights")?;
        for (key, v) in w {
            let i = GUILD_IDS
                .iter()
                .position(|x| x == key)
                .ok_or("Unknown guild")?;
            weights[i] = number(v)?;
        }
        for n in 0..4 {
            if let Some(x) = val["niche_dysbiosis"].get(NICHES[n]) {
                if n == 0 && number(x)? != scales[0] {
                    return Err("Conflicting colonic biomass ratios".into());
                }
                scales[n] = number(x)?;
            }
            let sum: f64 = range(n).map(|g| weights[g]).sum();
            if !sum.is_finite() {
                return Err("Non-finite guild sum".into());
            }
            if sum == 0. && n == 0 && scales[n] > 0. {
                return Err("Missing colonic composition".into());
            }
            if sum > 0. {
                for g in range(n) {
                    weights[g] /= sum;
                }
            } else if n != 0 {
                weights[n + 5] = 1.;
            }
        }
        Ok(Self { scales, weights })
    }

    /// Stable slot ordering and stratified guild assignment avoid random
    /// reshuffling on every redraw. Bound supernormal displays to three
    /// glyphs per anchor. The UI keeps the uncapped solver value.
    pub fn sample(&self, n: usize, count: usize, tile: [i64; 3]) -> Vec<(usize, usize, usize)> {
        let mut seed = 0x811c9dc5u32;
        for j in tile {
            seed = (seed ^ j as u32).wrapping_mul(16777619);
        }
        let mut rnd = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed as f64 / 4294967296.
        };
        let total = (count as f64 * self.scales[n].min(3.) + rnd()).floor() as usize;
        if total == 0 {
            return vec![];
        }
        let mut order: Vec<_> = (0..count).collect();
        for i in (1..count).rev() {
            order.swap(i, (rnd() * (i + 1) as f64) as usize);
        }
        let shift = rnd();
        (0..total)
            .map(|i| {
                let mut x = (i as f64 + shift) / total as f64;
                let g = range(n)
                    .find(|g| {
                        x -= self.weights[*g];
                        x < 0.
                    })
                    .unwrap_or(range(n).end - 1);
                (order[i % count], g, i / count)
            })
            .collect()
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn flora_sample_is_stable_local_and_bounded() {
        let p=FloraProfile::parse(r#"{"biomass_scale":0.15,"guild_weights":{"bacteroides":3,"enterobacteriaceae":1},"niche_dysbiosis":{"skin":0.5,"vaginal":0}}"#).unwrap();
        let a = p.sample(0, 800, [1, -3, 5]);
        assert_eq!(a, p.sample(0, 800, [1, -3, 5]));
        assert_eq!(a.len(), 120);
        assert_eq!(a.iter().filter(|x| x.1 == 5).count(), 30);
        assert_eq!(p.sample(2, 100, [0; 3]).len(), 50);
        assert!(p.sample(1, 8, [0; 3]).iter().all(|x| x.1 == 6));
        assert!(p.sample(3, 98, [0; 3]).is_empty());
        assert!(FloraProfile::parse(r#"{"biomass_scale":-1,"guild_weights":{}}"#).is_err());
        assert!(FloraProfile::parse(r#"{"biomass_scale":1,"guild_weights":{"alien":1}}"#).is_err());
    }
}
