//! Exact port of `generators/kcmath.py`: the fixed math of kc-body generators. Only + - * / sqrt and the exact
//! operations floor / frexp / ldexp are used; no libm sin/cos/exp/log/atan2. f64 throughout, same operation order
//! as the Python reference (Rust never fuses multiply-add on its own, so the results are bit-identical).
use std::sync::OnceLock;

pub const PI: f64 = 3.141592653589793;
pub const PI_2: f64 = 1.5707963267948966;
pub const PI_4: f64 = 0.7853981633974483;
pub const TWO_OVER_PI: f64 = 0.6366197723675814;
pub const P1: f64 = 1.5707963267341256e+00;
pub const P2: f64 = 6.077100506303966e-11;
pub const P3: f64 = 2.0222662487959506e-21;
pub const LN2_HI: f64 = 0.6931471805601177;
pub const LN2_LO: f64 = -1.7239444525614835e-13;
pub const LN2: f64 = 0.6931471805599453;
pub const INV_LN2: f64 = 1.4426950408889634;
pub const TAN_PI_8: f64 = 0.41421356237309503;

fn fact_inv(n: u32) -> f64 {
    // Python: integer factorial (exact, arbitrary precision) then one correctly rounded 1.0 / f. For n <= 28 the
    // factorial is below 2^98 and not exactly an f64 for n >= 23, so use u128 and convert with correct rounding.
    let mut f: u128 = 1;
    for i in 2..=n as u128 {
        f *= i;
    }
    1.0 / u128_to_f64(f)
}

/// Correctly rounded (ties to even) u128 -> f64 (Python's int -> float conversion in `1.0 / f`).
fn u128_to_f64(v: u128) -> f64 {
    if v < (1u128 << 64) {
        return v as u64 as f64; // Rust's u64 -> f64 rounds to nearest even
    }
    let shift = 128 - v.leading_zeros() - 64; // keep top 64 bits, fold the rest into a sticky bit
    let top = (v >> shift) as u64;
    let sticky = (v & ((1u128 << shift) - 1)) != 0;
    let top = top | (sticky as u64); // top has >= 1 spare bit below the 53-bit mantissa, so OR-ing keeps rounding exact
    (top as f64) * ldexp(1.0, shift as i32)
}

pub struct Tables {
    pub sin: [f64; 9],
    pub cos: [f64; 9],
    pub exp: [f64; 15],
    pub atan: [f64; 22],
    pub log: [f64; 14],
}

pub fn tables() -> &'static Tables {
    static T: OnceLock<Tables> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = Tables { sin: [0.0; 9], cos: [0.0; 9], exp: [0.0; 15], atan: [0.0; 22], log: [0.0; 14] };
        for n in 1..=9u32 {
            let sg = if n & 1 == 1 { -1.0 } else { 1.0 };
            t.sin[(n - 1) as usize] = sg * fact_inv(2 * n + 1);
            t.cos[(n - 1) as usize] = sg * fact_inv(2 * n);
        }
        for n in 0..15u32 {
            t.exp[n as usize] = fact_inv(n);
        }
        for n in 0..22u32 {
            let sg = if n & 1 == 1 { -1.0 } else { 1.0 };
            t.atan[n as usize] = sg / (2 * n + 1) as f64;
        }
        for n in 0..14u32 {
            t.log[n as usize] = 1.0 / (2 * n + 1) as f64;
        }
        t
    })
}

/// Exact x * 2^n (as Python's math.ldexp) for results that stay normal; the generators never leave that range.
#[inline]
pub fn ldexp(x: f64, n: i32) -> f64 {
    let mut x = x;
    let mut n = n;
    while n > 1023 {
        x *= f64::from_bits(0x7FE0_0000_0000_0000); // 2^1023
        n -= 1023;
    }
    while n < -1022 {
        x *= f64::from_bits(0x0010_0000_0000_0000); // 2^-1022
        n += 1022;
    }
    x * f64::from_bits(((n + 1023) as u64) << 52)
}

/// Exact (m, e) with x = m * 2^e, m in [0.5, 1) (as Python's math.frexp) for finite x.
pub fn frexp(x: f64) -> (f64, i32) {
    if x == 0.0 || !x.is_finite() {
        return (x, 0);
    }
    let mut x = x;
    let mut adj = 0;
    if (x.to_bits() >> 52) & 0x7FF == 0 {
        x *= f64::from_bits(0x4350_0000_0000_0000); // 2^54, exact
        adj = -54;
    }
    let b = x.to_bits();
    let e = ((b >> 52) & 0x7FF) as i32 - 1022;
    let m = f64::from_bits((b & !(0x7FFu64 << 52)) | (1022u64 << 52));
    (m, e + adj)
}

#[inline]
fn sin_poly(r: f64) -> f64 {
    let t = tables();
    let r2 = r * r;
    let mut p = 0.0;
    for c in t.sin.iter().rev() {
        p = *c + r2 * p;
    }
    r + r * r2 * p
}

#[inline]
fn cos_poly(r: f64) -> f64 {
    let t = tables();
    let r2 = r * r;
    let mut p = 0.0;
    for c in t.cos.iter().rev() {
        p = *c + r2 * p;
    }
    1.0 + r2 * p
}

#[inline]
fn reduce(x: f64) -> (i64, f64) {
    let k = (x * TWO_OVER_PI + 0.5).floor();
    let r = ((x - k * P1) - k * P2) - k * P3;
    ((k as i64) & 3, r)
}

#[inline]
pub fn sincos(x: f64) -> (f64, f64) {
    let (q, r) = reduce(x);
    let s = sin_poly(r);
    let c = cos_poly(r);
    match q {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}

#[inline]
pub fn sin(x: f64) -> f64 {
    sincos(x).0
}
#[inline]
pub fn cos(x: f64) -> f64 {
    sincos(x).1
}

pub fn atan(x: f64) -> f64 {
    let t_ = tables();
    let neg = x < 0.0;
    let mut t = if neg { -x } else { x };
    let inv = t > 1.0;
    if inv {
        t = 1.0 / t;
    }
    let mut off = 0.0;
    if t > TAN_PI_8 {
        t = (t - 1.0) / (t + 1.0);
        off = PI_4;
    }
    let t2 = t * t;
    let mut p = 0.0;
    for c in t_.atan.iter().rev() {
        p = *c + t2 * p;
    }
    let mut a = off + t * p;
    if inv {
        a = PI_2 - a;
    }
    if neg {
        -a
    } else {
        a
    }
}

pub fn atan2(y: f64, x: f64) -> f64 {
    if x == 0.0 {
        if y == 0.0 {
            return 0.0;
        }
        return if y > 0.0 { PI_2 } else { -PI_2 };
    }
    let a = atan(y / x);
    if x > 0.0 {
        return a;
    }
    if y >= 0.0 {
        a + PI
    } else {
        a - PI
    }
}

pub fn exp(x: f64) -> f64 {
    let t = tables();
    let k = (x * INV_LN2 + 0.5).floor();
    let r = (x - k * LN2_HI) - k * LN2_LO;
    let mut p = 0.0;
    for c in t.exp.iter().rev() {
        p = *c + r * p;
    }
    ldexp(p, k as i32)
}

pub fn log(x: f64) -> f64 {
    let t = tables();
    let (mut m, mut e) = frexp(x);
    if m < 0.7071067811865476 {
        m *= 2.0;
        e -= 1;
    }
    let s = (m - 1.0) / (m + 1.0);
    let s2 = s * s;
    let mut p = 0.0;
    for c in t.log.iter().rev() {
        p = *c + s2 * p;
    }
    let ef = e as f64;
    (ef * LN2_HI + 2.0 * s * p) + ef * LN2_LO
}

/// The first of `gauss_pair` (bit-identical), computing only the one polynomial that value needs.
pub fn gauss_first(u1: f64, u2: f64) -> f64 {
    let u1 = if u1 <= 0.0 { 1.1102230246251565e-16 } else { u1 };
    let rad = (-2.0 * log(u1)).sqrt();
    let (q, r) = reduce(6.283185307179586 * u2);
    let cs = match q {
        0 => cos_poly(r),
        1 => -sin_poly(r),
        2 => -cos_poly(r),
        _ => sin_poly(r),
    };
    rad * cs
}

/// Box-Muller: two standard normals from two uniforms in [0, 1).
pub fn gauss_pair(u1: f64, u2: f64) -> (f64, f64) {
    let u1 = if u1 <= 0.0 { 1.1102230246251565e-16 } else { u1 };
    let rad = (-2.0 * log(u1)).sqrt();
    let (sn, cs) = sincos(6.283185307179586 * u2);
    (rad * cs, rad * sn)
}
