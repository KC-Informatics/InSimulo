//! Exact port of `tools/genseed.py` (contract/GENERATORS.md section 3). All arithmetic wraps modulo 2^64.
//! Signed integers are folded in as their two's-complement bit pattern (`v & M` in Python).

pub const GOLDEN: u64 = 0x9E37_79B9_7F4A_7C15;

#[inline]
pub fn splitmix64(x: u64) -> u64 {
    let mut z = x.wrapping_add(GOLDEN);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

pub fn fnv1a64(text: &str) -> u64 {
    let mut h: u64 = 0xCBF2_9CE4_8422_2325;
    for b in text.as_bytes() {
        h = (h ^ (*b as u64)).wrapping_mul(0x0000_0100_0000_01B3);
    }
    h
}

#[inline]
pub fn mix(h: u64, v: i64) -> u64 {
    splitmix64(h ^ (v as u64))
}

pub fn cell_seed(global_seed: i64, generator_id: &str, structure_id: &str, lattice: i64, i: i64, j: i64, k: i64) -> u64 {
    LatticeSeed::new(global_seed, generator_id, structure_id, lattice).cell(i, j, k)
}

/// The part of `cell_seed` that does not depend on the cell: hash of global seed, ids and lattice number.
/// Computed once per (generator, structure, lattice) so the string hashes are not repeated per cell.
#[derive(Clone, Copy, Debug)]
pub struct LatticeSeed {
    h: u64,
}

impl LatticeSeed {
    pub fn new(global_seed: i64, generator_id: &str, structure_id: &str, lattice: i64) -> Self {
        let mut h = splitmix64(global_seed as u64);
        h = mix(h, fnv1a64(generator_id) as i64);
        h = mix(h, fnv1a64(structure_id) as i64);
        h = mix(h, lattice);
        LatticeSeed { h }
    }
    #[inline]
    pub fn cell(&self, i: i64, j: i64, k: i64) -> u64 {
        mix(mix(mix(self.h, i), j), k)
    }
    #[inline]
    pub fn cell_i(&self, i: i64) -> u64 {
        mix(self.h, i)
    }
    #[inline]
    pub fn cell_ij(hi: u64, j: i64) -> u64 {
        mix(hi, j)
    }
    #[inline]
    pub fn cell_k(hij: u64, k: i64) -> u64 {
        mix(hij, k)
    }
}

#[inline]
pub fn stream(seed: u64, n: u64) -> u64 {
    splitmix64(seed.wrapping_add(n.wrapping_mul(GOLDEN)))
}

#[inline]
pub fn uniform(seed: u64, n: u64) -> f64 {
    (stream(seed, n) >> 11) as f64 * (1.0 / 9007199254740992.0)
}

/// Sequential reader over a seed's stream (n = 0, 1, 2 ...).
#[derive(Clone, Copy, Debug)]
pub struct Stream {
    pub seed: u64,
    pub n: u64,
}
impl Stream {
    pub fn new(seed: u64) -> Self {
        Stream { seed, n: 0 }
    }
    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let v = stream(self.seed, self.n);
        self.n += 1;
        v
    }
    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        let v = uniform(self.seed, self.n);
        self.n += 1;
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contract_vectors() {
        assert_eq!(splitmix64(0), 0xe220a8397b1dcdaf);
        assert_eq!(fnv1a64("heart"), 0x8b07644672a64103);
        let a = cell_seed(0, "heart.l4.cardiomyocyte_and_capillary", "ventricle_l", 0, 12, -3, 700000);
        assert_eq!(a, 0x289867a94c687c5b);
        assert_eq!(stream(a, 0), 0x79b4242cabeabdf2);
        assert_eq!(stream(a, 5), 0x5fb53498e146df23);
        assert_eq!(uniform(a, 0), 0.4754049881993677);
        let b = cell_seed(42, "heart.l3.myocardial_architecture", "ventricle_l", 1, -1, 0, 1i64 << 40);
        assert_eq!(b, 0x545a96480b8edcd7);
        assert_eq!(uniform(b, 3), 0.21247135978997422);
    }
}
