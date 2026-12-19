//! Muscle contraction and constant-volume belly deformation during seated cycling (MOTION.md step 4).
//! Exact port of tools/motion/muscles.py (the Python master), verified by tests/muscles_parity.rs (< 0.001 mm).
//!
//! Reads data/routes/motion/<subject>_muscles.json (`KCMUSCLE01`), assigns each of the <= 32 cycling leg muscles a
//! stable slot 0..MAX_MUSCLES, interpolates its Hill-type contraction state (lam_long, sarcomere length ls_um,
//! activation, fascicle length, pennation) at any left-crank angle theta_deg, deforms rest-frame points/normals
//! at constant volume, and packs 64 vec4<f32> rows for the GPU uniform buffer (common.wgsl).
use serde::Deserialize;
use std::collections::BTreeMap;

pub const MAX_MUSCLES: usize = 32;
pub const MUSCLE_GPU_ROWS: usize = MAX_MUSCLES * 2;
pub const THICK_FILAMENT_UM: f64 = 1.60;
pub const LS_OPT_UM: f64 = 2.64;

pub type P3 = [f64; 3];

#[derive(Deserialize, Clone, Debug)]
struct MuscleFile {
    format: String,
    #[serde(default = "default_ls_opt")]
    ls_opt_um: f64,
    #[serde(default = "default_thick")]
    thick_filament_um: f64,
    muscles: BTreeMap<String, MuscleEntry>,
}

fn default_ls_opt() -> f64 {
    LS_OPT_UM
}
fn default_thick() -> f64 {
    THICK_FILAMENT_UM
}

#[derive(Deserialize, Clone, Debug)]
pub struct MuscleEntry {
    pub base: String,
    pub side: String,
    pub p0: P3,
    pub axis: P3,
    pub length_m: f64,
    #[serde(rename = "Lf0_mm")]
    pub lf0_mm: f64,
    pub alpha0_deg: f64,
    /// 72 rows (5 deg steps, 0..355 left-crank): [lam_long, ls_um, act, lf_mm, penn_deg]
    pub rows: Vec<[f64; 5]>,
}

#[derive(Clone, Copy, Debug)]
pub struct MuscleSample {
    pub lam_long: f64,
    pub ls_um: f64,
    pub act: f64,
    pub lf_mm: f64,
    pub penn_deg: f64,
    /// A-band / sarcomere length (fixed 1.60 um thick filament / current sarcomere length)
    pub a_band_frac: f64,
    /// Rest-frame belly axis (unit vector) for L3/L4 fibre contraction
    pub axis: P3,
}

#[derive(Clone, Debug)]
pub struct BodyMuscles {
    pub ls_opt_um: f64,
    pub thick_filament_um: f64,
    /// Ordered list of (package_id, entry), max MAX_MUSCLES (32)
    pub list: Vec<(String, MuscleEntry)>,
    pub by_pkg: BTreeMap<String, usize>,
}

#[derive(Clone, Copy, Debug)]
pub struct MaterialFrame {
    pub centre: P3,
    pub columns: [P3; 3],
    pub inverse: [P3; 3],
    pub state: MuscleSample,
}

impl MaterialFrame {
    pub fn at(entry: &MuscleEntry, state: MuscleSample, segment: &crate::pose::Affine, point: P3) -> Option<Self> {
        let deform = |x| deform_belly(x, entry.p0, entry.axis, entry.length_m, state.lam_long, None).0;
        let centre = segment.apply(deform(point));
        let step = 1e-6;
        let columns: [P3; 3] = std::array::from_fn(|axis| {
            let mut delta = [0.; 3];
            delta[axis] = step;
            let tangent = scale(sub(deform(add(point, delta)), deform(sub(point, delta))), 0.5 / step);
            segment.rotate(tangent)
        });
        let cross = |a: P3, b: P3| [
            a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0],
        ];
        let cofactors = std::array::from_fn(|i| cross(columns[(i+1)%3], columns[(i+2)%3]));
        let det = dot(columns[0], cofactors[0]);
        if !det.is_finite() || det < 0.5 { return None; }
        Some(Self { centre, columns, inverse: cofactors.map(|row| scale(row, 1.0/det)), state })
    }

    pub fn rest_vector(&self, vector: P3) -> P3 {
        self.inverse.map(|row| dot(row, vector))
    }

    /// Cover the inverse image of the displayed slab, including its shear.
    /// Block's separating-axis test requires orthonormal axes. Bound the
    /// parallelepiped by projecting all three half-edges onto each new axis.
    pub fn rest_block(&self, mut block: crate::gen::plan::Block, distance: f64) -> crate::gen::plan::Block {
        let edges = block.axes.map(|axis| self.rest_vector(axis));
        let unit = |v| scale(v, 1.0 / dot(v, v).sqrt());
        let r = unit(edges[0]);
        let u = unit(sub(edges[1], scale(r, dot(edges[1], r))));
        let f = unit(sub(sub(edges[2], scale(r, dot(edges[2], r))), scale(u, dot(edges[2], u))));
        block.axes = [r, u, f];
        // At the back of the slab a perspective ray reaches beyond the focal rectangle.
        let spread = 1.0 + block.half[2] / distance;
        let half = [block.half[0] * spread, block.half[1] * spread, block.half[2]];
        block.half = block.axes.map(|axis| (0..3).map(|i| dot(axis, edges[i]).abs() * half[i]).sum());
        block
    }

    /// The visible focus blends from rest to posed as the viewer approaches the limb.
    pub fn follow_weight(width: f64) -> f64 {
        // At organ scale the anatomy is already fully posed. Varying its
        // translation under the cursor there shifts the anchor every notch.
        // Only blend on the whole-body approach to or return from the thigh.
        let u = ((2.0 - width) / 0.9).clamp(0.,1.);
        u * u * (3. - 2.*u)
    }

    /// At a full lock take the deformed point verbatim, including at
    /// submillimetre scales. Only the whole-body approach needs blending.
    pub fn display_focus(&self, rest: P3, width: f64) -> P3 {
        let w = Self::follow_weight(width);
        if w == 1.0 { return self.centre; }
        std::array::from_fn(|i| rest[i] + w * (self.centre[i] - rest[i]))
    }

    /// Invert the derivative of that same blend for cursor deltas.
    pub fn cursor_vector(&self, width: f64, v: P3) -> P3 {
        let a = Self::follow_weight(width);
        if a >= 1. { return self.rest_vector(v); }
        if a <= 0. { return v; }
        let mut cols = self.columns.map(|c| scale(c, a));
        for i in 0..3 { cols[i][i] += 1. - a; }
        let cross = |p: P3,q: P3| [p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0]];
        let rows: [P3;3] = std::array::from_fn(|i| cross(cols[(i+1)%3],cols[(i+2)%3]));
        let det = dot(cols[0],rows[0]);
        if det.abs() < 1e-8 { return self.rest_vector(v); }
        rows.map(|row| dot(row,v) / det)
    }

    /// The 2.4 um recipe interval transported by the same derivative as the
    /// mesh. The Hill estimate is a separate, muscle-wide model output.
    pub fn tissue_rows(&self, axis: P3) -> [[f32; 4]; 6] {
        let mut rows = [[0.; 4]; 6];
        for axis in 0..3 {
            for component in 0..3 {
                rows[axis][component] = self.columns[axis][component] as f32;
                rows[axis+3][component] = self.inverse[axis][component] as f32;
            }
        }
        let tangent = std::array::from_fn(|i| (0..3).map(|j| self.columns[j][i]*axis[j]).sum());
        let pitch = 2.4 * norm(tangent) / norm(axis);
        rows[0][3] = pitch as f32;
        rows[1][3] = (1.6 / pitch).min(1.) as f32;
        rows[2][3] = self.state.act as f32;
        rows
    }
}

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn scale(a: P3, s: f64) -> P3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: P3) -> f64 {
    dot(a, a).sqrt()
}

/// Exact port of tools/motion/muscles.py `deform_belly`:
/// Volume-preserving map between the estimated attachment planes, before skeletal posing.
pub fn deform_belly(v: P3, p0: P3, ax: P3, length: f64, lam_long: f64, normal: Option<P3>) -> (P3, Option<P3>) {
    let d = sub(v, p0);
    let u_raw = dot(d, ax) / length;
    if u_raw <= 0.0 || u_raw >= 1.0 || lam_long == 1.0 {
        return (v, normal);
    }
    let two_pi = std::f64::consts::TAU;
    let phase = two_pi * u_raw;
    let half_delta = 0.5 * (lam_long - 1.0);
    let (sin_phase, cos_phase) = phase.sin_cos();
    let (sin_double, cos_double) = (2.0 * phase).sin_cos();
    let u_new = u_raw + half_delta * (0.5 * sin_double - sin_phase) / two_pi;
    let s_loc = 1.0 + half_delta * (cos_double - cos_phase);
    let rad = 1.0 / s_loc.sqrt();
    let v_proj = add(p0, scale(ax, u_raw * length));
    let r_vec = sub(v, v_proj);
    let out_v = add(add(p0, scale(ax, u_new * length)), scale(r_vec, rad));
    let out_n = normal.map(|n| {
        let n_len = norm(n);
        let n_ax = dot(n, ax);
        let n_rad = sub(n, scale(ax, n_ax));
        let slope = half_delta * two_pi * (sin_phase - 2.0 * sin_double) / length;
        let axial = (n_ax + 0.5 * slope / s_loc * dot(n_rad, r_vec)) / s_loc;
        let n_def = add(scale(ax, axial), scale(n_rad, 1.0 / rad));
        scale(n_def, n_len / norm(n_def).max(1e-12))
    });
    (out_v, out_n)
}

impl BodyMuscles {
    pub fn parse(json: &str) -> Result<BodyMuscles, String> {
        let f: MuscleFile = serde_json::from_str(json).map_err(|e| format!("muscles json: {e}"))?;
        if f.format != "KCMUSCLE01" {
            return Err(format!("unexpected muscles format {}", f.format));
        }
        if f.thick_filament_um <= 0.0 || f.ls_opt_um <= f.thick_filament_um {
            return Err("invalid muscle filament lengths".into());
        }
        let mut list = Vec::new();
        let mut by_pkg = BTreeMap::new();
        for (pid, entry) in f.muscles {
            if list.len() >= MAX_MUSCLES {
                return Err("too many muscles for GPU slots".into());
            }
            if entry.rows.is_empty() || entry.length_m <= 0.0 {
                return Err(format!("{pid}: missing stroke or invalid belly length"));
            }
            for (index, row) in entry.rows.iter().enumerate() {
                if row[0] <= 0.0 || row[0] >= 25.0 / 9.0 || row[1] < f.thick_filament_um || row[3] <= 0.0 {
                    return Err(format!("{pid}: invalid muscle geometry at sample {index}"));
                }
            }
            let idx = list.len();
            by_pkg.insert(pid.clone(), idx);
            list.push((pid, entry));
        }
        Ok(BodyMuscles {
            ls_opt_um: f.ls_opt_um,
            thick_filament_um: f.thick_filament_um,
            list,
            by_pkg,
        })
    }

    pub fn slot_of(&self, pkg: &str) -> Option<usize> {
        self.by_pkg.get(pkg).copied()
    }

    pub fn sample_slot(&self, slot: usize, theta_deg: f64) -> Option<MuscleSample> {
        let (_, m) = self.list.get(slot)?;
        let n = m.rows.len();
        if n == 0 {
            return None;
        }
        let x = theta_deg.rem_euclid(360.0) / (360.0 / n as f64);
        let i = x.floor() as usize;
        let f = x - i as f64;
        let a = m.rows[i % n];
        let b = m.rows[(i + 1) % n];
        let lerp = |k: usize| a[k] * (1.0 - f) + b[k] * f;
        let lam_long = lerp(0);
        let ls_um = lerp(1);
        let act = lerp(2);
        let lf_mm = lerp(3);
        let penn_deg = lerp(4);
        let a_band_frac = self.thick_filament_um / ls_um;
        Some(MuscleSample {
            lam_long,
            ls_um,
            act,
            lf_mm,
            penn_deg,
            a_band_frac,
            axis: m.axis,
        })
    }

    pub fn sample_pkg(&self, pkg: &str, theta_deg: f64) -> Option<MuscleSample> {
        self.sample_slot(self.slot_of(pkg)?, theta_deg)
    }

    pub fn deform_slot(&self, slot: usize, v: P3, n: Option<P3>, theta_deg: f64) -> (P3, Option<P3>) {
        let Some((_, m)) = self.list.get(slot) else {
            return (v, n);
        };
        let Some(s) = self.sample_slot(slot, theta_deg) else {
            return (v, n);
        };
        deform_belly(v, m.p0, m.axis, m.length_m, s.lam_long, n)
    }

    /// Pack up to MAX_MUSCLES (32) muscles into 64 vec4<f32> rows for Frame.muscles in common.wgsl:
    ///   row 2*i     = [p0.x, p0.y, p0.z, length_m]
    ///   row 2*i + 1 = [axis.x, axis.y, axis.z, lam_long]
    pub fn gpu_rows(&self, theta_deg: f64) -> [[f32; 4]; MUSCLE_GPU_ROWS] {
        let mut rows = [[0.0f32; 4]; MUSCLE_GPU_ROWS];
        for i in 0..self.list.len().min(MAX_MUSCLES) {
            let (_, m) = &self.list[i];
            let lam = self.sample_slot(i, theta_deg).map(|s| s.lam_long).unwrap_or(1.0);
            rows[2 * i] = [m.p0[0] as f32, m.p0[1] as f32, m.p0[2] as f32, m.length_m as f32];
            rows[2 * i + 1] = [m.axis[0] as f32, m.axis[1] as f32, m.axis[2] as f32, lam as f32];
        }
        rows
    }
}
