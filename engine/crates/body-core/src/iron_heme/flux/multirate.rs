//! Exponential propagation of a smooth block of the conservative fine map.
//!
//! At the block anchor, write the Taylor map for deviations as z' = M z + d,
//! with M = I + h J, h = 1/32 day. Its n-tick propagator is the discrete
//! exponential M^n (not exp(n h J), which changes the reference Euler
//! dynamics). Squaring (M,d) -> (M²,d + M d) advances fast Tf and slow
//! stores on their own timescales without explicit coarse Euler instability.
//! Each map uses the exact current stocks and forcing. No transition or
//! endpoint is memoized by this solver.
use super::{Input, Reference, Stocks, CAP, DAY, RES, TICK};

const H: f64 = 1. / 32.;
pub(super) const MAX_DAYS: u64 = 128;

// Five fast/slow material stocks. Rows 5..7 are ledgers for external
// absorption, obligatory losses and bleeding. Rows 8 and 9 are exact
// exponential convolutions of post-tick iron deficiency, for the red-cell
// volume and FGF fragment pools. These rows cannot drive the material map.
type Column = [f64; 10];
type Row = [f64; 5];
#[inline(always)]
fn dot(a: Row, b: &Column) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] + a[4] * b[4]
}

#[derive(Clone, Copy)]
struct Map {
    a: [Row; 10],
    d: Column,
    decay: [f64; 2],
}
impl Map {
    #[inline]
    fn apply(&self, x: &Column) -> Column {
        let mut y = self.d;
        for (i, t) in y.iter_mut().enumerate() {
            *t += dot(self.a[i], x);
        }
        for i in 5..8 {
            y[i] += x[i];
        }
        y[8] += self.decay[0] * x[8];
        y[9] += self.decay[1] * x[9];
        y
    }
    fn square_linear(&mut self) {
        // Only the first five rows feed other rows. The ledgers and filters
        // need their own old row, but never another ledger's value.
        let [a, b, c, d, e, ..] = self.a;
        for (i, out) in self.a.iter_mut().enumerate() {
            let row = *out;
            for j in 0..5 {
                out[j] =
                    row[0] * a[j] + row[1] * b[j] + row[2] * c[j] + row[3] * d[j] + row[4] * e[j];
                if i >= 5 {
                    out[j] += row[j] * if i >= 8 { self.decay[i - 8] } else { 1. };
                }
            }
        }
        self.decay = self.decay.map(|d| d * d);
    }
    fn prefix(mut self, mut n: u64) -> Column {
        let mut x = [0.; 10];
        while n != 0 {
            if n & 1 != 0 {
                x = self.apply(&x);
            }
            n >>= 1;
            if n != 0 {
                self.d = self.apply(&self.d);
                self.square_linear();
            }
        }
        x
    }
}

#[derive(Clone, Copy)]
pub(super) struct Drive {
    pub diet: f64,
    pub iv: f64,
    pub bleed: f64,
}

fn rate(r: &Reference, f: &super::Flux, s: Stocks, p: Drive) -> [f64; 8] {
    let gut = p.diet * f.absorption;
    let obligatory = 1. - f.deficiency;
    let bleed = (r.menses + p.bleed) * s.rbc / r.rbc;
    [
        gut + p.iv + f.release + f.export - f.delivery - f.uptake - obligatory,
        f.recycle - f.release,
        f.uptake - f.export,
        f.delivery - f.maturation,
        f.maturation - f.recycle - bleed,
        gut,
        obligatory,
        bleed,
    ]
}

fn stocks(s: Stocks, x: &Column) -> Stocks {
    Stocks {
        tf: s.tf + x[0],
        res: s.res + x[1],
        liver: s.liver + x[2],
        marrow: s.marrow + x[3],
        rbc: s.rbc + x[4],
        ..s
    }
}

fn smooth(r: &Reference, s: Stocks) -> bool {
    s.ntbi == 0.
        && s.tf > 0.20
        && s.tf < 0.9999 * r.tsat * CAP
        && s.res > 0.01 * RES
        && s.marrow > 0.1
        && s.liver > 1e-4
        && s.rbc < r.rbc * 0.99999
        && s.rbc > r.rbc * 0.1
        && s.fgf.intact_pool() == 4.
}

// Resolve donor limiting on the original grid. Near depletion the
// unconstrained export law can exceed all available liver iron per tick.
fn free_donors(s: Stocks, f: &super::Flux) -> bool {
    H * f.export < 0.8 * s.liver
        && H * f.release < 0.8 * s.res
        && H * (f.uptake + f.delivery + 1. - f.deficiency) < 0.8 * s.tf
}

fn linearize(
    r: &Reference,
    u: &Input,
    s: Stocks,
    p: Drive,
    rates: &super::Flux,
    f: [f64; 8],
) -> Map {
    let mut a = [[0.; 5]; 10];
    let mut d = [0.; 10];
    for i in 0..8 {
        d[i] = H * f[i];
    }
    // Differentiate the paired fluxes on the unsaturated branch. Each
    // transfer appears with opposite signs, including the partials.
    let g = rates.fpn;
    let ratio = s.tf / (CAP * r.tsat);
    let root = (s.liver / r.liver).sqrt();
    let buffer = root.min(1.) + 0.15 * (root - 1.).max(0.);
    let bmp = 0.55 * buffer + 0.45 * ratio;
    let need = 2. * (1. - s.rbc / r.rbc);
    let k = (1. - r.loss) * (1. - 0.55 * r.haemolysis) / (1. + need);
    let relative = rates.hepcidin / r.hamp;
    let dg = if u.clamp_fpn_to_reference
        || u.clamp_hepcidin_to_reference
        || relative >= 14.
        || bmp >= 4.
    {
        0.
    } else {
        -2. * relative * g * g * k
    };
    let drain = 1. + 0.6 * r.haemolysis + need;
    let fpn = [
        dg * 0.45 / (CAP * r.tsat),
        0.,
        dg * 0.275 * root / s.liver * if root > 1. { 0.15 } else { 1. },
        0.,
        dg * bmp * 2. / (r.rbc * (1. + need)),
    ];
    for j in 0..5 {
        let dr = if j == 0 { 1. / (CAP * r.tsat) } else { 0. };
        let e = if j == 4 { 1. / r.rbc } else { 0. };
        let gut = p.diet
            * fpn[j]
            * if g > 0.5 {
                2. * (0.4 - (1. + r.menses) / 10.)
            } else {
                1.75 * rates.absorption / g
            };
        let release = rates.release
            * ((if j == 1 { 1. / s.res } else { 0. })
                + if g > 0.5 { 0. } else { 0.9 * fpn[j] / g });
        let delivery = rates.delivery * (dr / ratio - 2. * e / drain);
        let uptake = 4. * ratio.powi(2) * (3. * dr * (1. - g) - ratio * fpn[j]);
        let export = rates.export * (fpn[j] / g + if j == 2 { 0.3 / s.liver } else { 0. });
        let recycle = if j == 4 { rates.recycle / s.rbc } else { 0. };
        let maturation = if j == 3 { 0.2 } else { 0. };
        let bleed = (r.menses + p.bleed) * e;
        a[0][j] = H * (gut + release + export - delivery - uptake - dr);
        a[1][j] = H * (recycle - release);
        a[2][j] = H * (uptake - export);
        a[3][j] = H * (delivery - maturation);
        a[4][j] = H * (maturation - recycle - bleed);
        a[5][j] = H * gut;
        a[6][j] = H * dr;
        a[7][j] = H * bleed;
        a[j][j] += 1.;
    }
    let decay = [(-H / 45.).exp(), (-12. * H).exp()];
    let ref_tf = r.tsat * CAP;
    for i in 0..2 {
        let w = 1. - decay[i];
        d[8 + i] = w * (1. - (s.tf + d[0]) / ref_tf);
        a[8 + i] = a[0].map(|s| -w * s / ref_tf);
    }
    Map { a, d, decay }
}

fn finish(s: Stocks, x: &Column, dt: f64, p: Drive, r: &Reference) -> Stocks {
    let mut out = stocks(s, x);
    out.absorbed += x[5];
    out.obligatory += x[6];
    out.bleed += x[7];
    out.iv += dt * p.iv;
    out.microcytosis = s.microcytosis * (-dt / 45.).exp() + x[8];
    // Obligatory loss uses pre-step saturation. Move to post-step by
    // telescoping the first and last sample of this exact same sequence.
    let deficiency = dt - x[6] - H * x[0] / (r.tsat * CAP);
    out.fgf.integrate_fragments(dt, deficiency, x[9]);
    out
}

// Two-stage stiffly accurate collocation of the discrete 1/32-day map.
// Sum the interpolating rates at left ticks 0..k-1, not a continuous
// integral. This keeps the O(h) fine-grid lag even on a multi-day span.
fn weights(k: f64, n: f64) -> [f64; 2] {
    let b = 0.75 * (k - 1.) / n - 0.5;
    [H * k * (1. - b), H * k * b]
}

fn product(j: &[Row; 5], x: Row) -> Row {
    j.map(|row| row[0] * x[0] + row[1] * x[1] + row[2] * x[2] + row[3] * x[3] + row[4] * x[4])
}

struct Radau {
    j: [Row; 5],
    lu: [Row; 5],
    w: [[f64; 2]; 2],
}
impl Radau {
    fn new(base: &Map, n: f64) -> Option<Self> {
        let mut j = [[0.; 5]; 5];
        for (i, row) in j.iter_mut().enumerate() {
            *row = base.a[i];
            row[i] -= 1.;
            for a in row {
                *a /= H;
            }
        }
        let w = [weights(n / 3., n), weights(n, n)];
        // Eliminate both stages with a single 5x5 factorization of
        // I - tr(W) J + det(W) J². J is constant during simplified Newton.
        let [[a, b], [c, d]] = w;
        let mut lu = [[0.; 5]; 5];
        for i in 0..5 {
            for k in 0..5 {
                let mut jj = 0.;
                for l in 0..5 {
                    jj += j[i][l] * j[l][k];
                }
                lu[i][k] = (a * d - b * c) * jj - (a + d) * j[i][k];
            }
            lu[i][i] += 1.;
        }
        for k in 0..5 {
            if !lu[k][k].is_finite() || lu[k][k].abs() < f64::EPSILON {
                return None;
            }
            lu[k][k] = 1. / lu[k][k];
            for i in k + 1..5 {
                lu[i][k] *= lu[k][k];
                for z in k + 1..5 {
                    lu[i][z] -= lu[i][k] * lu[k][z];
                }
            }
        }
        Some(Self { j, lu, w })
    }
    fn solve(&self, mut x: Row) -> Row {
        for i in 0..5 {
            for k in 0..i {
                x[i] -= self.lu[i][k] * x[k];
            }
        }
        for i in (0..5).rev() {
            for k in i + 1..5 {
                x[i] -= self.lu[i][k] * x[k];
            }
            x[i] *= self.lu[i][i];
        }
        x
    }
    fn step(&self, x: &mut [Column; 2], rates: &[[f64; 8]; 2], scale: Row) -> f64 {
        let mut e = [[0.; 5]; 2];
        for i in 0..2 {
            for k in 0..5 {
                e[i][k] = self.w[i][0] * rates[0][k] + self.w[i][1] * rates[1][k] - x[i][k];
            }
        }
        let je = e.map(|v| product(&self.j, v));
        let mut err = 0_f64;
        for i in 0..2 {
            let mut b = e[i];
            for k in 0..5 {
                b[k] += self.w[i][1 - i] * je[1 - i][k] - self.w[1 - i][1 - i] * je[i][k];
            }
            let dx = self.solve(b);
            for k in 0..5 {
                x[i][k] += dx[k];
                err = err.max(dx[k].abs() / scale[k]);
            }
        }
        err
    }
}

// Exact geometric moments of the quadratic post-tick deficiency signal.
fn filtered(k: f64, lambda: f64, q0: f64, q1: f64, q2: f64) -> f64 {
    let d = 1. / (lambda * H).exp_m1();
    let a = -(-lambda * H * k).exp_m1();
    a * q0 + (k - d * a) * q1 + (k * (k - 1.) - 2. * d * (k - d * a)) * q2
}
fn collocate(
    r: &Reference,
    u: &Input,
    s: Stocks,
    p: Drive,
    base: &Map,
    scale: Row,
    days: u64,
    until: u64,
) -> Option<(Stocks, u64, bool)> {
    let n = (days * 32) as f64;
    let solve = Radau::new(base, n)?;
    let mut x = [[0.; 10]; 2];
    let mut f = [[0.; 8]; 2];
    for a in &mut f {
        for j in 0..8 {
            a[j] = base.d[j] / H;
        }
    }
    solve.step(&mut x, &f, scale);
    let mut done = false;
    let high = r.rates(u, s).fpn > 0.5;
    'newton: for _ in 0..10 {
        for j in 0..2 {
            let y = stocks(s, &x[j]);
            if !smooth(r, y) || (s.liver > r.liver) != (y.liver > r.liver) {
                return None;
            }
            let flux = r.rates(u, y);
            if !free_donors(y, &flux) || (flux.fpn > 0.5) != high {
                return None;
            }
            f[j] = rate(r, &flux, y, p);
        }
        if solve.step(&mut x, &f, scale) < 1e-8 {
            for i in 0..2 {
                for j in 0..5 {
                    let advance = solve.w[i][0] * f[0][j] + solve.w[i][1] * f[1][j];
                    if (advance - x[i][j]).abs() > 1e-7 * scale[j] {
                        continue 'newton;
                    }
                }
            }
            done = true;
            break;
        }
    }
    if !done {
        return None;
    }
    // Reject unsettled or rapidly curving intervals.
    for j in 0..8 {
        let initial = base.d[j] / H;
        let start = (3. * f[0][j] - f[1][j]) * 0.5;
        let norm = if j < 5 { scale[j] } else { 1. };
        // Bound interpolation curvature separately from the stage solve.
        // Small hepatic stores are sensitive to the fractional export law.
        let limit = if j == 2 { 0.0001 } else { 0.002 };
        if (initial - start).abs() * n * H > limit * norm {
            return None;
        }
    }
    let span = until.min(days * DAY);
    let ticks = (span / TICK) as f64;
    let [a, b] = weights(ticks, n);
    let mut y = [0.; 10];
    for j in 0..8 {
        y[j] = a * f[0][j] + b * f[1][j];
    }
    let tf = r.tsat * CAP;
    let q0 = 1. - s.tf / tf;
    let q1 = -H * (1.5 * f[0][0] - 0.5 * f[1][0]) / tf;
    let q2 = -H * 0.75 * (f[1][0] - f[0][0]) / (n * tf);
    y[8] = filtered(ticks, 1. / 45., q0, q1, q2);
    y[9] = filtered(ticks, 12., q0, q1, q2);
    let mut out = finish(s, &y, ticks * H, p, r);
    let rem = span % TICK;
    if rem > 0 {
        let dt = rem as f64 / DAY as f64;
        out.advance(r, r.rates(u, out), dt, p.diet, p.iv, p.bleed);
        let deficit = 1. - out.tf / tf;
        out.microcytosis += (deficit - out.microcytosis) * -(-dt / 45.).exp_m1();
        out.fgf.advance(dt, deficit, false, false, 1.);
    }
    Some((out, span, span == days * DAY))
}

pub(super) fn block(
    r: &Reference,
    u: &Input,
    s: Stocks,
    p: Drive,
    until: u64,
    max_days: u64,
) -> Option<(Stocks, u64, bool)> {
    if u.xlh || u.adhr || r.loss != 0. || !smooth(r, s) {
        return None;
    }
    let rates = r.rates(u, s);
    if !free_donors(s, &rates) {
        return None;
    }
    let f = rate(r, &rates, s, p);
    let scale = [s.tf, s.res, s.liver, s.marrow, s.rbc];
    let mut days = max_days;
    for j in 0..5 {
        if f[j].abs() * days as f64 > 0.11 * scale[j] {
            days = days.min((0.11 * scale[j] / f[j].abs()) as u64);
        }
    }
    if days == 0 {
        return None;
    }
    // Reserve Radau for unforced maintenance. Keep the more conservative
    // affine fallback for losses, changed supplies and non-reference stores.
    // Only the affine defect uses a 1 mg normalization floor.
    let ordinary = p.bleed == 0.
        && p.diet == 10.
        && r.haemolysis == 0.
        && p.iv == 0.
        && u.initial_store_fraction.is_none()
        && u.controller == super::Controller::Reference;
    let tolerance = if ordinary { 1e-5 } else { 1e-7 };
    let base = linearize(r, u, s, p, &rates, f);
    // Obligatory loss cannot exceed 1 mg/day. This provides a conservative
    // lower bound on elapsed redistribution time even after a restart.
    if ordinary && s.obligatory >= 45. && days >= 2 {
        // Limit the span further on the highly curved low-store branch.
        let cap = if s.liver < 0.06 * r.liver { 16 } else { 72 };
        let mut width = days.min(cap).min((s.obligatory / 13.) as u64);
        while width >= 2 {
            if let Some(out) = collocate(r, u, s, p, &base, scale, width, until) {
                return Some(out);
            }
            width /= 2;
        }
    }
    let mut m = base;
    // Only accept complete autonomous blocks. Error control is independent
    // of the observation time. A short query uses a dense prefix of the
    // same block, never the full endpoint or an extrapolated future dose.
    let mut n = 1u64;
    let mut best = None;
    while 2 * n <= days * 32 {
        // Only the doubled offset is needed for the nonlinear test.
        // Defer the matrix product until another doubling is necessary.
        m.d = m.apply(&m.d);
        n *= 2;
        if n < DAY / TICK {
            m.square_linear();
            continue;
        }
        let end = stocks(s, &m.d);
        if !smooth(r, end) {
            break;
        }
        let duration = n as f64 * H;
        let final_rates = r.rates(u, end);
        if !free_donors(end, &final_rates)
            || (end.liver > r.liver) != (s.liver > r.liver)
            || (final_rates.fpn > 0.5) != (rates.fpn > 0.5)
        {
            break;
        }
        let actual = rate(r, &final_rates, end, p);
        let mut linear = base.apply(&m.d);
        for j in 0..8 {
            linear[j] = (linear[j] - m.d[j]) / H;
        }
        // Defect of endpoint material and throughput rates against the
        // nonlinear controller; fall back before kinks or donor limits.
        let mut allowed = true;
        for j in 0..8 {
            let norm = if j < 5 { scale[j].max(1.) } else { 1. };
            if (linear[j] - actual[j]).abs() * duration > tolerance * norm {
                allowed = false;
                break;
            }
        }
        if !allowed {
            break;
        }
        best = Some((n, m.d));
        if 2 * n <= days * 32 {
            m.square_linear();
        }
    }
    let (size, complete) = best?;
    let ticks = size.min(until / TICK);
    let x = if ticks == size {
        complete
    } else {
        base.prefix(ticks)
    };
    let mut out = finish(s, &x, ticks as f64 * H, p, r);
    if ticks == size {
        return Some((out, size * TICK, true));
    }
    let rem = until % TICK;
    if rem > 0 {
        // Dense output within a tick uses that same affine donor flux,
        // then the exact filter response at the requested microsecond.
        let y = base.apply(&x);
        let mut partial = [0.; 10];
        for j in 0..8 {
            partial[j] = (y[j] - x[j]) * (rem as f64 / TICK as f64);
        }
        let dt = rem as f64 / DAY as f64;
        out = stocks(out, &partial);
        out.absorbed += partial[5];
        out.obligatory += partial[6];
        out.bleed += partial[7];
        out.iv += dt * p.iv;
        let deficit = 1. - out.tf / (r.tsat * CAP);
        out.microcytosis += (deficit - out.microcytosis) * -(-dt / 45.).exp_m1();
        out.fgf.advance(dt, deficit, false, false, 1.);
    }
    Some((out, until, false))
}
#[cfg(test)]
mod tests {
    use super::super::{integrate, Checkpoint, Controller, IronHemeContext, IronHemeInput};
    use super::*;

    fn compare(a: &serde_json::Value, b: &serde_json::Value) -> f64 {
        if let Some(v) = a.as_object() {
            return v
                .iter()
                .map(|(key, x)| compare(x, &b[key]))
                .fold(0., f64::max);
        }
        let x = a.as_f64().unwrap();
        let y = b.as_f64().unwrap();
        if y == 0. {
            assert_eq!(x, y);
            return 0.;
        }
        (x - y).abs() / y.abs()
    }

    #[test]
    fn resolution_and_replay_against_fine_fluxes() {
        let mut errors = [0_f64; 4];
        let mut accepted = 0;
        let mut long_prefix = [false; 2];
        for male in [false, true] {
            for case in [
                "baseline",
                "deficiency",
                "HFE",
                "HJV",
                "bleeding",
                "CKD",
                "slow_drive",
                "advanced_ckd",
                "donor_limited",
                "low_reserve",
                "depletion",
                "inflammation",
                "therapy",
                "ADHR",
            ] {
                let mut u = Input::default();
                let mut i = IronHemeInput::default();
                let mut gfr = 105.;
                let mut bleed = 0.;
                let mut therapy = 0;
                let mut diet = 10.;
                match case {
                    "deficiency" => {
                        u.initial_store_fraction = Some(0.10);
                        diet = 1.;
                    }
                    "HFE" => u.controller = Controller::Hfe,
                    "HJV" => u.controller = Controller::Hjv,
                    "bleeding" => bleed = 0.45 * 4.,
                    "depletion" => bleed = 0.45 * 80.,
                    "CKD" => gfr = 55.,
                    "slow_drive" => gfr = 64.95,
                    "advanced_ckd" => gfr = 27.254,
                    "donor_limited" => {
                        i.inflammation_il6_load = 0.18;
                        gfr = 38.;
                        diet = 4.;
                    }
                    "low_reserve" => {
                        gfr = 40.;
                        i.inflammation_il6_load = 0.2;
                        diet = 0.5;
                    }
                    "inflammation" => i.inflammation_il6_load = 0.025,
                    "therapy" => {
                        gfr = 48.;
                        therapy = 176 * DAY + 123456789;
                        u.oral_fe_mg_day = 3.;
                    }
                    "ADHR" => {
                        u.adhr = true;
                        diet = 1.;
                    }
                    _ => {}
                }
                let r = Reference::new(
                    &u,
                    &i,
                    IronHemeContext {
                        is_male: male,
                        horizon_days: 1.,
                        gfr_ml_min: gfr,
                        epo_mu_ml: 12.,
                        sepsis_severity: 0.,
                        cancer_burden: 0.,
                        il6_gene_l2: 0.,
                        chemo_myelosuppression: 0.,
                        trauma_blood_loss_ml: 0.,
                        trauma_fracture_hematoma_ml: 0.,
                    },
                    !male,
                );
                let s = r.initial(&u);
                let fresh = Checkpoint {
                    clock_us: 0,
                    anchor_us: 0,
                    anchor: s,
                    current: s,
                    start_mg: s.total(),
                    drivers: String::new(),
                    held_renal: None,
                };
                let solve = |cp: &mut Checkpoint, end, limit| {
                    let out = integrate(&r, &u, cp, end, therapy, diet, bleed, 1. - r.ckd, limit)
                        .unwrap();
                    assert!(out.valid(s.total()));
                    let f = r.rates(&u, out);
                    serde_json::json!({"stocks":out,"hepcidin":f.hepcidin,"fpn":f.fpn,"delivery":f.delivery,"release":f.release,"uptake":f.uptake,"export":f.export})
                };
                let mut resume = fresh.clone();
                for end in [
                    DAY / 100,
                    DAY / 24,
                    DAY,
                    4 * DAY,
                    4 * DAY + TICK,
                    7 * DAY,
                    15 * DAY + DAY / 7,
                    30 * DAY,
                    30 * DAY + 123456789,
                    128 * DAY + 1,
                    175 * DAY + DAY / 3,
                    365 * DAY,
                    365 * DAY + DAY / 1000,
                    1825 * DAY + DAY / 1000,
                    3650 * DAY,
                ] {
                    let fine = solve(&mut fresh.clone(), end, 0);
                    for (j, limit) in [2, 8, 32, MAX_DAYS].iter().enumerate() {
                        let y = solve(&mut fresh.clone(), end, *limit);
                        let err = compare(&y, &fine);
                        errors[j] = errors[j].max(err);
                        assert!(
                            err < 1e-4,
                            "{case},male={male},end={end},days={limit}: {err} {y} vs {fine}"
                        );
                        if *limit == MAX_DAYS {
                            let split = solve(&mut resume, end, *limit);
                            assert_eq!(split, y, "{case} {end} {male}");
                            if end - resume.anchor_us >= TICK {
                                accepted += 1;
                                long_prefix[male as usize] |= end - resume.anchor_us > 32 * DAY;
                            }
                        }
                    }
                }
            }
        }
        assert!(accepted > 0);
        assert_eq!(long_prefix, [true, true]);
        eprintln!("max relative errors (2/8/32/128d): {errors:?}, dense prefixes: {accepted}");
    }
}
