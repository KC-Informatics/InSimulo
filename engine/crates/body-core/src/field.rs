//! Reader and sampler of the field files of heart-generators.md section 2 / `contract/fields.json`:
//! `<name>.json` header + `<name>.bin` little-endian f32, index `((i*ny+j)*nz+k)*nc + c`, node centred, trilinear.
//! `sample` reproduces `generators/kcgen.py` `Field.sample` bit for bit (same operation order, f64 accumulation,
//! NaN where outside the grid or where any of the 8 corners is NaN, 3-component fields renormalised).
use serde::Deserialize;

#[derive(Deserialize, Clone, Debug)]
pub struct FieldHeader {
    pub file: String,
    pub shape: [i64; 3],
    pub components: usize,
    pub origin_m: [f64; 3],
    pub spacing_m: f64,
    #[serde(default)]
    pub sha256: String,
    #[serde(default)]
    pub name: String,
    #[serde(default)]
    pub tier: String,
}

#[derive(Clone, Debug)]
pub struct Field {
    pub header: FieldHeader,
    pub data: Vec<f32>,
    nx: i64,
    ny: i64,
    nz: i64,
    nc: usize,
}

impl Field {
    pub fn from_parts(header_json: &str, bytes: &[u8]) -> Result<Field, String> {
        let header: FieldHeader = serde_json::from_str(header_json).map_err(|e| format!("field header: {e}"))?;
        Self::new(header, bytes)
    }

    pub fn new(header: FieldHeader, bytes: &[u8]) -> Result<Field, String> {
        let [nx, ny, nz] = header.shape;
        let nc = header.components;
        if nx < 2 || ny < 2 || nz < 2 || !(nc == 1 || nc == 3) {
            return Err(format!("field {}: unsupported shape {:?} / components {}", header.name, header.shape, nc));
        }
        let n = (nx * ny * nz) as usize * nc;
        if bytes.len() != n * 4 {
            return Err(format!("field {}: {} bytes, expected {}", header.name, bytes.len(), n * 4));
        }
        // This runs on the page's main thread for every field a zoom downloads (9-20 million values). The file is little-endian f32,
        // the same layout as the host's on wasm32 and x86, so it is one memory copy (a per-element push loop cost 30-45 ms in one
        // frame); other hosts decode value by value.
        #[cfg(target_endian = "little")]
        let data: Vec<f32> = {
            let mut v: Vec<f32> = Vec::with_capacity(n);
            // SAFETY: `bytes.len() == n * 4` was checked above, `v` has room for n f32 (4 bytes each, any bit pattern is a valid
            // f32) and the regions cannot overlap (`v` is freshly allocated); the length is set after the bytes are in.
            unsafe {
                std::ptr::copy_nonoverlapping(bytes.as_ptr(), v.as_mut_ptr() as *mut u8, n * 4);
                v.set_len(n);
            }
            v
        };
        #[cfg(not(target_endian = "little"))]
        let data: Vec<f32> = bytes.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect();
        Ok(Field { header, data, nx, ny, nz, nc })
    }

    pub fn components(&self) -> usize {
        self.nc
    }
    pub fn origin(&self) -> [f64; 3] {
        self.header.origin_m
    }
    pub fn spacing(&self) -> f64 {
        self.header.spacing_m
    }
    pub fn shape(&self) -> [i64; 3] {
        self.header.shape
    }
    /// Axis-aligned extent of the sampled grid (min, max) in metres.
    pub fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        let o = self.header.origin_m;
        let h = self.header.spacing_m;
        (o, [o[0] + h * (self.nx - 1) as f64, o[1] + h * (self.ny - 1) as f64, o[2] + h * (self.nz - 1) as f64])
    }
    pub fn mem_bytes(&self) -> usize {
        self.data.len() * 4
    }

    /// Trilinear sample; returns (values, ok). Values are NaN when not ok or when a corner is NaN. Only the first
    /// `components()` entries are meaningful.
    pub fn sample(&self, p: [f64; 3]) -> [f64; 3] {
        let o = self.header.origin_m;
        let h = self.header.spacing_m;
        let g = [(p[0] - o[0]) / h, (p[1] - o[1]) / h, (p[2] - o[2]) / h];
        // floor without a libm call on targets lacking a rounding instruction (exact for |x| < 2^62; NaN fails `ok`)
        #[inline(always)]
        fn fl1(x: f64) -> f64 {
            if !(x.abs() < 4.0e18) {
                return f64::NAN;
            }
            let t = x as i64 as f64;
            if t > x { t - 1.0 } else { t }
        }
        let fl = [fl1(g[0]), fl1(g[1]), fl1(g[2])];
        let ok = fl[0] >= 0.0
            && fl[1] >= 0.0
            && fl[2] >= 0.0
            && fl[0] + 1.0 < self.nx as f64
            && fl[1] + 1.0 < self.ny as f64
            && fl[2] + 1.0 < self.nz as f64;
        if !ok {
            return [f64::NAN; 3];
        }
        let i0 = [fl[0] as i64, fl[1] as i64, fl[2] as i64];
        let t = [g[0] - fl[0], g[1] - fl[1], g[2] - fl[2]];
        // Same weights and the same accumulation order (dx, dy, dz) as the reference, with the corner offsets worked
        // out once instead of per corner.
        let nc = self.nc as i64;
        let sz = nc;
        let sy = self.nz * nc;
        let sx = self.ny * sy;
        let base = (i0[0] * sx + i0[1] * sy + i0[2] * sz) as usize;
        let offs = [0usize, sz as usize, sy as usize, (sy + sz) as usize, sx as usize, (sx + sz) as usize, (sx + sy) as usize, (sx + sy + sz) as usize];
        let wx = [1.0 - t[0], t[0]];
        let wy = [1.0 - t[1], t[1]];
        let wz = [1.0 - t[2], t[2]];
        let d = &self.data[base..base + offs[7] + self.nc];
        // d.len() > offs[7] + nc - 1, so every index below is in range.
        let at = |k: usize| -> f64 { unsafe { *d.get_unchecked(k) as f64 } };
        // weights in the reference order: corner (dx, dy, dz) = wx[dx] * wy[dy] * wz[dz], accumulated dx, dy, dz
        let (x0, x1, y0, y1, z0, z1) = (wx[0], wx[1], wy[0], wy[1], wz[0], wz[1]);
        let (w00, w01, w10, w11) = (x0 * y0, x0 * y1, x1 * y0, x1 * y1);
        let ws = [w00 * z0, w00 * z1, w01 * z0, w01 * z1, w10 * z0, w10 * z1, w11 * z0, w11 * z1];
        if self.nc == 1 {
            let mut acc = 0.0f64;
            acc += ws[0] * at(offs[0]);
            acc += ws[1] * at(offs[1]);
            acc += ws[2] * at(offs[2]);
            acc += ws[3] * at(offs[3]);
            acc += ws[4] * at(offs[4]);
            acc += ws[5] * at(offs[5]);
            acc += ws[6] * at(offs[6]);
            acc += ws[7] * at(offs[7]);
            return [acc, 0.0, 0.0];
        }
        let mut out = [0.0f64; 3];
        for c in 0..8 {
            let o = offs[c];
            out[0] += ws[c] * at(o);
            out[1] += ws[c] * at(o + 1);
            out[2] += ws[c] * at(o + 2);
        }
        let n = ((out[0] * out[0] + out[1] * out[1]) + out[2] * out[2]).sqrt();
        [out[0] / n, out[1] / n, out[2] / n]
    }

    /// Nearest-node value of a scalar field (categorical fields such as `skin_site`): node `floor((p - origin) / h + 0.5)`;
    /// None outside the grid.
    pub fn nearest(&self, p: [f64; 3]) -> Option<f32> {
        let o = self.header.origin_m;
        let h = self.header.spacing_m;
        let f = [(p[0] - o[0]) / h + 0.5, (p[1] - o[1]) / h + 0.5, (p[2] - o[2]) / h + 0.5];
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
        if i < 0 || j < 0 || k < 0 || i >= self.nx || j >= self.ny || k >= self.nz {
            return None;
        }
        Some(self.data[((i * self.ny + j) * self.nz + k) as usize * self.nc])
    }

    /// Scalar fields (1 component).
    #[inline]
    pub fn sample1(&self, p: [f64; 3]) -> f64 {
        self.sample(p)[0]
    }
}
