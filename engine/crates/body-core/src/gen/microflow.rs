//! L4 microvascular blood flow and tissue oxygen transport (pure Rust, no viewer/WASM bindings).
//!
//! Solves steady-state Poiseuille blood flow on a procedural capillary bed graph (matching the
//! deterministic jittered-lattice `network()` motif of `recipe.rs`), including:
//!   * Fåhræus–Lindqvist apparent viscosity: Pries et al. (1994) in vivo (default, matching
//!     `sim/circulation/rheology.py`) or Pries et al. (1992) in vitro;
//!   * Fåhræus tube-to-discharge haematocrit effect (Pries et al. 1990) for RBC speed `v_rbc`;
//!   * Optional bifurcation RBC phase separation (Pries et al. 1990 / Pries & Secomb 2005);
//!   * Tile-consistent boundary conditions via exact ghost-node continuation on a global C-infinity
//!     harmonic background pressure field (hexagonal hepatic lobule Fourier Green's function for
//!     liver; linear/arteriole-to-venule gradient for kidney cortex);
//!   * Convective O2 loss along the directed flow DAG (Hill curve, Michaelis–Menten kinetics,
//!     exact local Krogh radial + intravascular mass-transfer resistance) and fast 3D spatial-grid
//!     Green's-function multi-capillary tissue PO2 evaluation at arbitrary cell centres.

use crate::genseed::{fnv1a64, uniform, LatticeSeed};
use serde_json::Value;
use std::collections::{HashMap, VecDeque};
use std::f64::consts::{PI, TAU};

pub const MMHG_TO_PA: f64 = 133.322_368_421_052_63;
pub const PA_TO_MMHG: f64 = 1.0 / MMHG_TO_PA;

/// One capillary segment connecting nodes `a` and `b` of arc length `len` (m) and lumen radius `r` (m).
#[derive(Clone, Copy, Debug)]
pub struct Seg {
    pub a: usize,
    pub b: usize,
    pub len: f64,
    pub r: f64,
}

/// Capillary network graph with Dirichlet pressure boundary nodes `(node_index, pressure_Pa)`.
#[derive(Clone, Debug)]
pub struct BedGraph {
    pub nodes: Vec<[f64; 3]>,
    pub segs: Vec<Seg>,
    pub fixed: Vec<(usize, f64)>,
}

/// Solved flow state of one capillary segment (positive `q_m3_s` and `v_rbc_m_s` point from `a` to `b`).
#[derive(Clone, Copy, Debug)]
pub struct SegFlow {
    pub q_m3_s: f64,
    pub v_rbc_m_s: f64,
    pub hd: f64,
}

/// Apparent blood viscosity model (relative to plasma viscosity).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ViscosityLaw {
    /// Pries, Secomb, Gessner, Sperandio, Gross, Gaehtgens (1994) Circ Res 75:904 (PMID 7923637).
    PriesInVivo1994,
    /// Pries, Neuhaus, Gaehtgens (1992) Am J Physiol 263:H1770 (glass-tube Fåhræus–Lindqvist).
    PriesInVitro1992,
}

/// Parameters controlling microvascular rheology, L1-coupled perfusion, and O2 transport.
#[derive(Clone, Debug)]
pub struct MicroParams {
    /// Systemic discharge haematocrit (0.43 male_ref, 0.38 female_ref; ICRP 89).
    pub hd_sys: f64,
    /// Plasma dynamic viscosity (Pa*s; 1.2e-3 at 37 C, Pries 1994 / Harkness 1971).
    pub eta_plasma_pa_s: f64,
    /// Viscosity law (in vivo default; in vitro optional).
    pub viscosity: ViscosityLaw,
    /// Enable Pries (1990) / Pries & Secomb (2005) bifurcation RBC phase separation.
    pub phase_separation: bool,
    /// Hill oxyhaemoglobin half-saturation PO2 (mmHg; 26.8, Severinghaus 1979).
    pub p50_mmhg: f64,
    /// Hill cooperativity exponent (2.7, Severinghaus 1979).
    pub hill_n: f64,
    /// O2 binding capacity per mL of pure RBCs (mL O2 / mL RBC; 0.46744 -> 20.1 mL/dL at Hd=0.43).
    pub o2_binding_per_rbc: f64,
    /// Dissolved O2 solubility in blood (mL O2 / mL blood / mmHg; 3e-5).
    pub o2_sol_blood: f64,
    /// Maximum tissue O2 consumption rate M0 (mL O2 / mL tissue / s = s^-1).
    pub vo2_per_vol: f64,
    /// Krogh O2 diffusion constant K = D * alpha in tissue (m^2 / (s * mmHg); 7.23e-14).
    pub krogh_k: f64,
    /// Intravascular particulate-RBC Nusselt number for capillary-wall transfer (1.8, Secomb 2004).
    pub intravascular_nu: f64,
    /// Michaelis–Menten half-maximal consumption PO2 Km (mmHg; 1.0, Secomb 2004).
    pub mm_km_mmhg: f64,
    /// Organ microvascular inlet blood PO2 (mmHg; liver portal+HA mix ~66-69, kidney arterial 95).
    pub inlet_po2_mmhg: f64,
    /// L1-derived specific perfusion Q_organ / V_organ (s^-1) at baseline (`flow_scale = 1.0`).
    pub bed_flow_per_vol: f64,
    /// Fractional inflow multiplier for ischaemia checks (1.0 baseline, 0.25, 0.10, ...).
    pub flow_scale: f64,
    /// Macro bed pressure at outlet (Pa; typically 0.0 relative gauge).
    pub p_out_pa: f64,
    /// Macro bed pressure at inlet (Pa; baseline delta_P_bed * flow_scale).
    pub p_in_pa: f64,
    /// True for radially converging hepatic lobule (cumulative tissue volume scales as 1 - (r/R)^2).
    pub radial_lobule_o2: bool,
    /// Ratio R_cv / R_lob for radial lobule volume mapping (0.08 = 40 um / 500 um).
    pub r_cv_over_r_lob: f64,
    /// Optional explicit capillary porosity V_cap / V_tis (<= 0 means estimate from bed geometry).
    pub capillary_porosity: f64,
    /// Optional explicit Krogh cylinder radius (m; <= 0 means estimate from 1 / sqrt(pi * L_V)).
    pub krogh_radius_m: f64,
    /// Cellular hypoxia threshold (mmHg; 10.0, Carreau 2011 / HIF-1alpha).
    pub hypoxia_threshold_mmhg: f64,
}

impl MicroParams {
    fn base(hd_sys: f64) -> Self {
        Self {
            hd_sys,
            eta_plasma_pa_s: 1.2e-3,
            viscosity: ViscosityLaw::PriesInVivo1994,
            phase_separation: true,
            p50_mmhg: 26.8,
            hill_n: 2.7,
            o2_binding_per_rbc: 0.467_441_86,
            o2_sol_blood: 3.0e-5,
            vo2_per_vol: 5.032e-4,
            krogh_k: 7.23e-14,
            intravascular_nu: 1.8,
            mm_km_mmhg: 1.0,
            inlet_po2_mmhg: 69.2,
            bed_flow_per_vol: 0.012_878,
            flow_scale: 1.0,
            p_out_pa: 0.0,
            p_in_pa: 3.397 * MMHG_TO_PA,
            radial_lobule_o2: true,
            r_cv_over_r_lob: 40.0 / 500.0,
            capillary_porosity: 0.0,
            krogh_radius_m: 0.0,
            hypoxia_threshold_mmhg: 10.0,
        }
    }

    pub fn liver_male() -> Self {
        Self::base(0.43)
    }

    pub fn liver_female() -> Self {
        let mut p = Self::base(0.38);
        p.inlet_po2_mmhg = 65.7;
        p.bed_flow_per_vol = 0.013_843;
        p.p_in_pa = 3.147 * MMHG_TO_PA;
        p
    }

    pub fn kidney_male() -> Self {
        let mut p = Self::base(0.43);
        p.vo2_per_vol = 1.344e-3;
        // Peritubular capillary inlet PO2 after pre-glomerular A-V O2 shunting
        // (Gardiner et al. 2012 PMID 22674022; Evans et al. 2008 PMID 18550645).
        p.inlet_po2_mmhg = 62.0;
        p.bed_flow_per_vol = 0.075_37;
        p.p_in_pa = 7.50 * MMHG_TO_PA;
        p.radial_lobule_o2 = false;
        p.capillary_porosity = 0.0;
        p
    }

    pub fn kidney_female() -> Self {
        let mut p = Self::kidney_male();
        p.hd_sys = 0.38;
        // GFR-coupled tubular Na+ transport O2 demand (80% transport + 20% basal; Evans 2008 PMID 18550645).
        p.vo2_per_vol = 1.1379e-3;
        p.bed_flow_per_vol = 0.060_92;
        p.p_in_pa = 5.34 * MMHG_TO_PA;
        p
    }

    /// Return a copy scaled to fractional inflow `scale` (e.g. 0.25 or 0.10 for ischaemia).
    pub fn with_flow_scale(&self, scale: f64) -> Self {
        let mut out = self.clone();
        let ratio = scale / self.flow_scale.max(1e-12);
        out.flow_scale = scale;
        out.p_in_pa = self.p_out_pa + (self.p_in_pa - self.p_out_pa) * ratio;
        out
    }

    /// Construct parameters directly from parsed `data/routes/tissue/microcirc.json`.
    pub fn from_microcirc_json(root: &Value, organ: &str, subject: &str) -> Result<Self, String> {
        let c = root.get("constants").ok_or("missing constants")?;
        let o = root.get("organs").and_then(|x| x.get(organ)).ok_or_else(|| format!("missing organ {organ}"))?;
        let s = o.get("per_subject").and_then(|x| x.get(subject)).ok_or_else(|| format!("missing subject {subject} in {organ}"))?;
        let num = |v: &Value, k: &str| -> Result<f64, String> {
            v.get(k)
                .and_then(|x| x.get("value").or(Some(x)))
                .and_then(|x| x.as_f64())
                .ok_or_else(|| format!("missing numeric field {k}"))
        };
        let is_lobule = o
            .get("background_field")
            .and_then(|b| b.get("kind"))
            .and_then(|k| k.as_str())
            == Some("hex_lobule");
        let r_cv_over_r_lob = if is_lobule {
            let bf = o.get("background_field").unwrap();
            let r_cv = num(bf, "central_vein_radius_m")?;
            let r_lob = bf
                .get("lobule_spacing_m")
                .and_then(|x| x.get("lobule_radius_m"))
                .and_then(|x| x.as_f64())
                .unwrap_or(5.0e-4);
            r_cv / r_lob
        } else {
            0.08
        };
        Ok(Self {
            hd_sys: num(s, "haematocrit")?,
            eta_plasma_pa_s: num(c, "plasma_viscosity_Pa_s")?,
            viscosity: ViscosityLaw::PriesInVivo1994,
            phase_separation: true,
            p50_mmhg: num(c, "hill_P50_mmHg")?,
            hill_n: num(c, "hill_n")?,
            o2_binding_per_rbc: num(c, "o2_binding_per_mL_rbc")?,
            o2_sol_blood: num(c, "o2_solubility_blood_mL_per_mL_mmHg")?,
            vo2_per_vol: num(s, "vo2_per_volume_s_inv").or_else(|_| num(o, "vo2_per_volume_s_inv"))?,
            krogh_k: num(c, "krogh_K_m2_per_s_mmHg")?,
            intravascular_nu: num(c, "intravascular_nusselt_nu")?,
            mm_km_mmhg: num(c, "michaelis_menten_Km_mmHg")?,
            inlet_po2_mmhg: num(s, "inlet_PO2_mmHg")?,
            bed_flow_per_vol: num(s, "bed_flow_per_volume_s_inv")?,
            flow_scale: 1.0,
            p_out_pa: 0.0,
            p_in_pa: num(s, "pressure_drop_mmHg")? * MMHG_TO_PA,
            radial_lobule_o2: is_lobule,
            r_cv_over_r_lob,
            capillary_porosity: 0.0, // auto-estimate from bed geometry
            krogh_radius_m: 0.0,
            hypoxia_threshold_mmhg: num(c, "hypoxia_threshold_mmHg")?,
        })
    }
}

/// Complete oxygen solution returned by `solve_oxygen`.
#[derive(Clone, Debug)]
pub struct OxygenState {
    pub node_po2: Vec<f64>,
    pub seg_po2_mid: Vec<f64>,
    pub seg_so2_out: Vec<f64>,
    pub tissue_po2: Vec<f64>,
}

// =================================================================================================
// Microvascular rheology: Pries viscosity, Fåhræus effect, phase separation, RBC spacing
// =================================================================================================

/// Relative apparent viscosity in vivo (Pries et al. 1994 Circ Res 75:904, PMID 7923637).
/// Exact match to `sim/circulation/rheology.py::eta_vivo`, guarded at `d_um >= 2.5`.
#[inline]
pub fn eta_rel_in_vivo(hd: f64, d_um: f64) -> f64 {
    let h = hd.clamp(0.0, 0.95);
    if d_um > 1000.0 {
        let c = -0.8;
        return 1.0 + 2.2 * ((1.0 - h).powf(c) - 1.0) / (0.55_f64.powf(c) - 1.0);
    }
    let d = d_um.max(2.5);
    let e45 = 6.0 * (-0.085 * d).exp() + 3.2 - 2.44 * (-0.06 * d.powf(0.645)).exp();
    let w = 1.0 / (1.0 + 1e-11 * d.powi(12));
    let c = (0.8 + (-0.075 * d).exp()) * (-1.0 + w) + w;
    let f = (d / (d - 1.1)).powi(2);
    (1.0 + (e45 - 1.0) * ((1.0 - h).powf(c) - 1.0) / (0.55_f64.powf(c) - 1.0) * f) * f
}

/// Relative apparent viscosity in vitro (Pries, Neuhaus & Gaehtgens 1992 Am J Physiol 263:H1770).
#[inline]
pub fn eta_rel_in_vitro(hd: f64, d_um: f64) -> f64 {
    let h = hd.clamp(0.0, 0.95);
    let d = d_um.clamp(2.5, 1000.0);
    let e45 = 220.0 * (-1.3 * d).exp() + 3.2 - 2.44 * (-0.06 * d.powf(0.645)).exp();
    let w = 1.0 / (1.0 + 1e-11 * d.powi(12));
    let c = (0.8 + (-0.075 * d).exp()) * (-1.0 + w) + w;
    1.0 + (e45 - 1.0) * ((1.0 - h).powf(c) - 1.0) / (0.55_f64.powf(c) - 1.0)
}

#[inline]
pub fn apparent_viscosity(hd: f64, d_um: f64, p: &MicroParams) -> f64 {
    let rel = match p.viscosity {
        ViscosityLaw::PriesInVivo1994 => eta_rel_in_vivo(hd, d_um),
        ViscosityLaw::PriesInVitro1992 => eta_rel_in_vitro(hd, d_um),
    };
    p.eta_plasma_pa_s * rel
}

/// Fåhræus tube-to-discharge haematocrit ratio `H_T / H_D` (Pries et al. 1990 Circ Res 67:826).
#[inline]
pub fn tube_hct_ratio(hd: f64, d_um: f64) -> f64 {
    let h = hd.clamp(0.0, 0.95);
    let d = d_um.max(2.5);
    let r = h + (1.0 - h) * (1.0 + 1.7 * (-0.415 * d).exp() - 0.6 * (-0.011 * d).exp());
    r.clamp(0.45, 1.0)
}

/// Single-file RBC centre-to-centre spacing (m) from lumen radius `r_m`, tube haematocrit `ht`,
/// and RBC volume `mcv_m3` (~90 fL = 9e-17 m^3). Matches the spacing concept of `heart_tissue.rs`.
#[inline]
pub fn rbc_spacing_m(r_m: f64, ht: f64, mcv_m3: f64) -> f64 {
    let area = PI * r_m * r_m;
    let denom = (area * ht.max(1e-4)).max(1e-24);
    (mcv_m3 / denom).max(7.5e-6)
}

/// Pries (1990) / Pries & Secomb (2005) diverging bifurcation RBC phase separation.
/// Returns fractional RBC flux `FQ_E` entering daughter branch 1 given blood flow fraction `fq_b`,
/// feeding vessel diameter `dp_um`, daughter diameters `d1_um`, `d2_um`, and mother Hct `hd_m`.
#[inline]
pub fn pries_phase_split(fq_b: f64, dp_um: f64, d1_um: f64, d2_um: f64, hd_m: f64) -> f64 {
    let dp = dp_um.max(3.0);
    let h = hd_m.clamp(0.0, 0.85);
    let fac = (1.0 - h) / dp;
    let x0 = (0.964 * fac).clamp(0.0, 0.45);
    if fq_b <= x0 {
        return 0.0;
    }
    if fq_b >= 1.0 - x0 {
        return 1.0;
    }
    let ratio_sq = (d1_um / d2_um.max(1.0)).powi(2);
    let a = -13.29 * ((ratio_sq - 1.0) / (ratio_sq + 1.0)) * fac;
    let b = 1.0 + 6.98 * fac;
    let x = ((fq_b - x0) / (1.0 - 2.0 * x0)).clamp(1e-9, 1.0 - 1e-9);
    let logit_x = (x / (1.0 - x)).ln();
    let y = (a + b * logit_x).clamp(-30.0, 30.0);
    1.0 / (1.0 + (-y).exp())
}

// =================================================================================================
// Global smooth background pressure fields & procedural lattice graph builder (matching recipe.rs)
// =================================================================================================

/// Smooth global deterministic pressure field driving tile-consistent boundary conditions.
#[derive(Clone, Debug)]
pub enum BackgroundField {
    /// Uniform harmonic gradient `P(x) = p_in - (p_in - p_out) * dot(x - origin, dir) / path_len_m`.
    LinearGradient {
        origin: [f64; 3],
        dir: [f64; 3],
        path_len_m: f64,
        p_in_pa: f64,
        p_out_pa: f64,
    },
    /// C-infinity periodic hexagonal hepatic lobule harmonic Green's function (Fourier cosine series):
    /// portal triads at hexagonal corners (`u = 1`, `P = p_pt_pa`) draining radially into central
    /// veins at triangular lattice centres (`u = 0`, `P = p_cv_pa`), extruded along `axis`.
    HexLobule {
        a_lob_m: f64,
        r_cv_m: f64,
        r_pt_m: f64,
        sigma_m: f64,
        p_pt_pa: f64,
        p_cv_pa: f64,
        axis: [f64; 3],
        /// Precomputed Fourier modes `(gx, gy, weight)` in the plane perpendicular to `axis`.
        modes: Vec<(f64, f64, f64)>,
        v_cv: f64,
        v_pt: f64,
        e1: [f64; 3],
        e2: [f64; 3],
    },
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm3(a: [f64; 3]) -> [f64; 3] {
    let l = dot3(a, a).sqrt().max(1e-30);
    [a[0] / l, a[1] / l, a[2] / l]
}
fn perp3(z: [f64; 3]) -> [f64; 3] {
    let r = if z[0].abs() < 0.6 {
        [1.0, 0.0, 0.0]
    } else if z[1].abs() < 0.6 {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    norm3(cross3(z, r))
}

impl BackgroundField {
    pub fn linear_kidney(p: &MicroParams, path_len_m: f64) -> Self {
        Self::LinearGradient {
            origin: [0.0, 0.0, 0.0],
            dir: [1.0, 0.0, 0.0],
            path_len_m,
            p_in_pa: p.p_in_pa,
            p_out_pa: p.p_out_pa,
        }
    }

    pub fn hex_lobule_liver(p: &MicroParams, a_lob_m: f64, r_cv_m: f64, r_pt_m: f64, sigma_m: f64, axis: [f64; 3]) -> Self {
        let ax = norm3(axis);
        // For axis = +z, use exact x/y plane basis so (x, y) coordinates match canonical 2D lobule
        let (e1, e2) = if (ax[2].abs() - 1.0).abs() < 1e-12 {
            ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
        } else {
            let b1 = perp3(ax);
            (b1, cross3(ax, b1))
        };
        let s3 = 3.0_f64.sqrt();
        let nmax: i32 = 5;
        let mut modes = Vec::with_capacity(48);
        for m in -nmax..=nmax {
            for n in -nmax..=nmax {
                if m < 0 || (m == 0 && n <= 0) || (m + n).rem_euclid(3) == 0 {
                    continue;
                }
                let gx = TAU / a_lob_m * (m as f64);
                let gy = TAU / (s3 * a_lob_m) * ((2 * n - m) as f64);
                let g2 = gx * gx + gy * gy;
                let w = (-0.5 * g2 * sigma_m * sigma_m).exp() / g2;
                if w > 1e-12 * a_lob_m * a_lob_m {
                    modes.push((gx, gy, w));
                }
            }
        }
        let v_cv: f64 = -modes.iter().map(|&(_, _, w)| w).sum::<f64>();
        let pt_x = 0.5 * a_lob_m;
        let pt_y = a_lob_m / (2.0 * s3);
        let v_pt: f64 = -modes.iter().map(|&(gx, gy, w)| w * (gx * pt_x + gy * pt_y).cos()).sum::<f64>();
        Self::HexLobule {
            a_lob_m,
            r_cv_m,
            r_pt_m,
            sigma_m,
            p_pt_pa: p.p_in_pa,
            p_cv_pa: p.p_out_pa,
            axis: ax,
            modes,
            v_cv,
            v_pt,
            e1,
            e2,
        }
    }

    /// Dimensionless pressure coordinate `u in [0, 1]` (`1` = inlet/portal, `0` = outlet/central vein).
    #[inline]
    pub fn u_coord(&self, pos: [f64; 3]) -> f64 {
        match self {
            BackgroundField::LinearGradient { origin, dir, path_len_m, .. } => {
                let d = [pos[0] - origin[0], pos[1] - origin[1], pos[2] - origin[2]];
                let s = dot3(d, *dir) / path_len_m.max(1e-12);
                1.0 - s
            }
            BackgroundField::HexLobule { modes, v_cv, v_pt, e1, e2, .. } => {
                let x = dot3(pos, *e1);
                let y = dot3(pos, *e2);
                let mut val = 0.0;
                for &(gx, gy, w) in modes {
                    val -= w * (gx * x + gy * y).cos();
                }
                ((val - *v_cv) / (*v_pt - *v_cv).max(1e-30)).clamp(0.0, 1.0)
            }
        }
    }

    /// Background pressure in Pa at world position `pos`.
    #[inline]
    pub fn pressure_pa(&self, pos: [f64; 3]) -> f64 {
        match self {
            BackgroundField::LinearGradient { p_in_pa, p_out_pa, .. } => {
                let u = self.u_coord(pos);
                p_out_pa + (p_in_pa - p_out_pa) * u
            }
            BackgroundField::HexLobule { p_pt_pa, p_cv_pa, .. } => {
                let u = self.u_coord(pos);
                p_cv_pa + (p_pt_pa - p_cv_pa) * u
            }
        }
    }

    /// True if `pos` lies inside a macro-vessel source/sink core (central vein or portal triad in
    /// `HexLobule`) whose pressure must be pinned in the discrete capillary Laplacian.
    #[inline]
    pub fn is_vessel_core(&self, pos: [f64; 3]) -> bool {
        match self {
            BackgroundField::LinearGradient { .. } => false,
            BackgroundField::HexLobule { a_lob_m, r_cv_m, r_pt_m, e1, e2, .. } => {
                let x = dot3(pos, *e1);
                let y = dot3(pos, *e2);
                let s3 = 3.0_f64.sqrt();
                let j0 = (y / (0.5 * s3 * a_lob_m)).round() as i64;
                let i0 = ((x - 0.5 * a_lob_m * (j0 as f64)) / a_lob_m).round() as i64;
                for di in -1..=1 {
                    for dj in -1..=1 {
                        let ii = (i0 + di) as f64;
                        let jj = (j0 + dj) as f64;
                        let cx = ii * a_lob_m + 0.5 * jj * a_lob_m;
                        let cy = 0.5 * s3 * jj * a_lob_m;
                        if (x - cx).hypot(y - cy) <= *r_cv_m {
                            return true;
                        }
                        for &(f1, f2) in &[(1.0 / 3.0, 1.0 / 3.0), (2.0 / 3.0, 2.0 / 3.0)] {
                            let px = cx + (f1 + 0.5 * f2) * a_lob_m;
                            let py = cy + 0.5 * s3 * f2 * a_lob_m;
                            if (x - px).hypot(y - py) <= *r_pt_m {
                                return true;
                            }
                        }
                    }
                }
                false
            }
        }
    }
}

/// Motif specification mirroring `recipe.rs`'s `network()` fields (without editing `recipe.rs`).
#[derive(Clone, Debug)]
pub struct NetworkSpec {
    pub pitch: f64,
    pub along: f64,
    pub radius: f64,
    pub prob: f64,
    pub cross: f64,
    pub bend: f64,
    pub jitter: f64,
    pub size_jit: f64,
    pub orient_axis: bool,
    pub axis: [f64; 3],
    pub global_seed: i64,
    pub family: String,
    pub structure_id: String,
    pub lattice: String,
}

impl NetworkSpec {
    pub fn liver_sinusoids() -> Self {
        Self {
            pitch: 3.6e-5,
            along: 1.0,
            radius: 4.40e-6,
            prob: 0.90,
            cross: 0.90,
            bend: 0.18,
            jitter: 0.35,
            size_jit: 0.15,
            orient_axis: false,
            axis: [0.0, 0.0, 1.0],
            global_seed: 0,
            family: "tissue.liver".into(),
            structure_id: "liver_capsule".into(),
            lattice: "sinusoid".into(),
        }
    }

    pub fn kidney_cortex() -> Self {
        Self {
            pitch: 3.2e-5,
            along: 1.0,
            radius: 4.0e-6,
            prob: 0.90,
            cross: 0.75,
            bend: 0.18,
            jitter: 0.35,
            size_jit: 0.15,
            orient_axis: true,
            axis: [1.0, 0.0, 0.0],
            global_seed: 0,
            family: "tissue.kidney".into(),
            structure_id: "kidney_capsule_l".into(),
            lattice: "peritubular".into(),
        }
    }
}

fn rand_dir(seed: u64, n: i64) -> [f64; 3] {
    let z = 2.0 * uniform(seed, n as u64) - 1.0;
    let a = TAU * uniform(seed, (n + 1) as u64);
    let r = (1.0 - z * z).max(0.0).sqrt();
    [r * a.cos(), r * a.sin(), z]
}

/// Build the exact `recipe.rs`-compatible capillary lattice graph inside `[lo, hi]` with
/// **ghost-node continuation** (every link crossing out of `[lo, hi]` connects via its exact
/// deterministic Poiseuille conductance to its outer lattice neighbour pinned at `field.pressure_pa`).
///
/// Ghost-node continuation eliminates hard boundary clamping artifacts and reduces adjacent-tile
/// shared-link discrepancy by ~10x compared to fixed-margin Dirichlet clamping.
pub fn build_network_box(spec: &NetworkSpec, lo: [f64; 3], hi: [f64; 3], field: &BackgroundField) -> BedGraph {
    let frame: [[f64; 3]; 3] = if spec.orient_axis {
        let a = norm3(spec.axis);
        let bb = perp3(a);
        [bb, cross3(a, bb), a]
    } else {
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    };
    let sp = [spec.pitch, spec.pitch, spec.pitch * spec.along];
    let ls = LatticeSeed::new(
        spec.global_seed,
        &spec.family,
        &spec.structure_id,
        (fnv1a64(&spec.lattice) & 0x7fff_ffff) as i64,
    );

    let mut rng = [(f64::MAX, f64::MIN); 3];
    for k in 0..8 {
        let q = [
            if k & 1 == 0 { lo[0] } else { hi[0] },
            if k & 2 == 0 { lo[1] } else { hi[1] },
            if k & 4 == 0 { lo[2] } else { hi[2] },
        ];
        for d in 0..3 {
            let x = dot3(q, frame[d]);
            rng[d] = (rng[d].0.min(x), rng[d].1.max(x));
        }
    }

    let node_pos = |i: i64, j: i64, k: i64| -> [f64; 3] {
        let sd = ls.cell(i, j, k);
        let c = [i, j, k];
        let mut p = [0.0; 3];
        for d in 0..3 {
            let t = (c[d] as f64 + 0.5 + spec.jitter * (2.0 * uniform(sd, 1 + d as u64) - 1.0)) * sp[d];
            p[0] += frame[d][0] * t;
            p[1] += frame[d][1] * t;
            p[2] += frame[d][2] * t;
        }
        p
    };

    let in_box = |p: [f64; 3]| -> bool {
        p[0] >= lo[0] && p[0] <= hi[0] && p[1] >= lo[1] && p[1] <= hi[1] && p[2] >= lo[2] && p[2] <= hi[2]
    };

    let r0 = |d: usize| ((rng[d].0 / sp[d]).floor() as i64 - 2, (rng[d].1 / sp[d]).floor() as i64 + 2);
    let (ri, rj, rk) = (r0(0), r0(1), r0(2));

    let mut id_map: HashMap<[i64; 3], usize> = HashMap::new();
    let mut nodes: Vec<[f64; 3]> = Vec::new();
    let mut is_fixed_node: Vec<bool> = Vec::new();
    let mut segs: Vec<Seg> = Vec::new();

    let mut get_id = |ijk: [i64; 3], pos: [f64; 3]| -> usize {
        if let Some(&id) = id_map.get(&ijk) {
            return id;
        }
        let id = nodes.len();
        id_map.insert(ijk, id);
        nodes.push(pos);
        is_fixed_node.push(!in_box(pos) || field.is_vessel_core(pos));
        id
    };

    for i in ri.0..=ri.1 {
        for j in rj.0..=rj.1 {
            for k in rk.0..=rk.1 {
                let p0 = node_pos(i, j, k);
                let in0 = in_box(p0);
                let sd = ls.cell(i, j, k);
                for d in 0..3usize {
                    let pk = if spec.orient_axis && d < 2 { spec.cross } else { spec.prob };
                    if uniform(sd, 10 + d as u64) >= pk {
                        continue;
                    }
                    let n1 = [i + (d == 0) as i64, j + (d == 1) as i64, k + (d == 2) as i64];
                    let p1 = node_pos(n1[0], n1[1], n1[2]);
                    let in1 = in_box(p1);
                    if !(in0 || in1) {
                        continue;
                    }
                    let ia = get_id([i, j, k], p0);
                    let ib = get_id(n1, p1);

                    // Exact quadratic Bezier arc length (6-subsegment polyline matching recipe.rs line 691)
                    let e = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                    let chord = dot3(e, e).sqrt().max(1e-12);
                    let side = {
                        let r = rand_dir(sd, 20 + d as i64);
                        let proj = dot3(r, e) / (chord * chord);
                        let t = [r[0] - e[0] * proj, r[1] - e[1] * proj, r[2] - e[2] * proj];
                        if dot3(t, t) > 1e-12 {
                            norm3(t)
                        } else {
                            perp3(norm3(e))
                        }
                    };
                    let bow = spec.bend * chord * (2.0 * uniform(sd, 30 + d as u64) - 1.0);
                    let mid = [
                        p0[0] + 0.5 * e[0] + side[0] * bow,
                        p0[1] + 0.5 * e[1] + side[1] * bow,
                        p0[2] + 0.5 * e[2] + side[2] * bow,
                    ];
                    let ctrl = [
                        2.0 * mid[0] - 0.5 * (p0[0] + p1[0]),
                        2.0 * mid[1] - 0.5 * (p0[1] + p1[1]),
                        2.0 * mid[2] - 0.5 * (p0[2] + p1[2]),
                    ];
                    let mut arc = 0.0;
                    let mut prev = p0;
                    for s in 1..=6 {
                        let t = s as f64 / 6.0;
                        let om = 1.0 - t;
                        let cur = [
                            om * om * p0[0] + 2.0 * t * om * ctrl[0] + t * t * p1[0],
                            om * om * p0[1] + 2.0 * t * om * ctrl[1] + t * t * p1[1],
                            om * om * p0[2] + 2.0 * t * om * ctrl[2] + t * t * p1[2],
                        ];
                        let dd = [cur[0] - prev[0], cur[1] - prev[1], cur[2] - prev[2]];
                        arc += dot3(dd, dd).sqrt();
                        prev = cur;
                    }
                    let rad = spec.radius * (1.0 + spec.size_jit * (2.0 * uniform(sd, 40 + d as u64) - 1.0));
                    segs.push(Seg { a: ia, b: ib, len: arc.max(1e-9), r: rad.max(1.25e-6) });
                }
            }
        }
    }

    let mut fixed = Vec::new();
    for (i, &is_f) in is_fixed_node.iter().enumerate() {
        if is_f {
            fixed.push((i, field.pressure_pa(nodes[i])));
        }
    }
    BedGraph { nodes, segs, fixed }
}

// =================================================================================================
// Sparse Poiseuille Flow Solver (Jacobi-PCG + optional Pries 1990/2005 Phase Separation)
// =================================================================================================

/// Solve Poiseuille blood flow on `g`, returning per-segment flow, RBC velocity, and discharge Hct.
pub fn solve_flow(g: &BedGraph, p: &MicroParams) -> Vec<SegFlow> {
    solve_flow_with_pressures(g, p).1
}

/// Solve Poiseuille blood flow on `g`, returning both nodal pressures (Pa) and per-segment flows.
pub fn solve_flow_with_pressures(g: &BedGraph, p: &MicroParams) -> (Vec<f64>, Vec<SegFlow>) {
    let n = g.nodes.len();
    let m = g.segs.len();
    if n == 0 || m == 0 {
        return (vec![0.0; n], Vec::new());
    }

    let mut is_fixed = vec![false; n];
    let mut fixed_val = vec![0.0; n];
    let mut p_sum = 0.0;
    for &(idx, val) in &g.fixed {
        if idx < n {
            is_fixed[idx] = true;
            fixed_val[idx] = val;
            p_sum += val;
        }
    }
    let p_mean = if g.fixed.is_empty() { 0.0 } else { p_sum / (g.fixed.len() as f64) };

    // Build static adjacency (node -> (neighbour, seg_index))
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (ei, s) in g.segs.iter().enumerate() {
        if s.a < n && s.b < n && s.a != s.b {
            adj[s.a].push((s.b, ei));
            adj[s.b].push((s.a, ei));
        }
    }

    // BFS from fixed nodes so disconnected islands without Dirichlet BCs are handled cleanly
    let mut reachable = vec![false; n];
    let mut queue = VecDeque::new();
    for i in 0..n {
        if is_fixed[i] {
            reachable[i] = true;
            queue.push_back(i);
        }
    }
    while let Some(u) = queue.pop_front() {
        for &(v, _) in &adj[u] {
            if !reachable[v] {
                reachable[v] = true;
                queue.push_back(v);
            }
        }
    }

    // Exact degree-2 series chain reduction (Schur complement):
    // Any unfixed reachable node with degree 2 lies on a 1D chain between two non-chain
    // endpoints (fixed or degree != 2). Collapsing series conductances (1/G_eff = sum(1/g_i))
    // shrinks the linear system by ~5-15x on capillary polylines and reconstructs exact
    // interior pressures to machine precision in O(N) without altering Kirchhoff's laws.
    let mut is_chain_node = vec![false; n];
    for i in 0..n {
        if reachable[i] && !is_fixed[i] && adj[i].len() == 2 && adj[i][0].1 != adj[i][1].1 {
            is_chain_node[i] = true;
        }
    }

    struct Chain {
        end_a: usize,
        end_b: usize,
        nodes: Vec<usize>,
        edges: Vec<usize>,
    }
    let mut edge_in_chain = vec![false; m];
    let mut chains: Vec<Chain> = Vec::new();
    for u in 0..n {
        if !reachable[u] || is_chain_node[u] {
            continue;
        }
        for &(v0, e0) in &adj[u] {
            if edge_in_chain[e0] || !is_chain_node[v0] {
                continue;
            }
            let mut nodes = Vec::new();
            let mut edges = vec![e0];
            edge_in_chain[e0] = true;
            let mut prev = u;
            let mut cur = v0;
            while is_chain_node[cur] {
                nodes.push(cur);
                let (n0, ne0) = adj[cur][0];
                let (n1, ne1) = adj[cur][1];
                let (next, ne) = if ne0 == *edges.last().unwrap() {
                    (n1, ne1)
                } else if ne1 == *edges.last().unwrap() {
                    (n0, ne0)
                } else if n0 != prev {
                    (n0, ne0)
                } else {
                    (n1, ne1)
                };
                edge_in_chain[ne] = true;
                edges.push(ne);
                prev = cur;
                cur = next;
                if cur == u {
                    break;
                }
            }
            chains.push(Chain { end_a: u, end_b: cur, nodes, edges });
        }
    }

    // Reduced graph: only reachable non-chain nodes; reduced edges are direct non-chain edges + chains
    let mut free_of = vec![usize::MAX; n];
    let mut node_of_free = Vec::with_capacity(n);
    for i in 0..n {
        if reachable[i] && !is_fixed[i] && !is_chain_node[i] && !adj[i].is_empty() {
            free_of[i] = node_of_free.len();
            node_of_free.push(i);
        }
    }
    let n_free = node_of_free.len();

    let mut red_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n_free];
    for (ei, s) in g.segs.iter().enumerate() {
        if edge_in_chain[ei] || s.a >= n || s.b >= n || s.a == s.b {
            continue;
        }
        if free_of[s.a] != usize::MAX {
            red_adj[free_of[s.a]].push((s.b, ei));
        }
        if free_of[s.b] != usize::MAX {
            red_adj[free_of[s.b]].push((s.a, ei));
        }
    }
    for (ci, ch) in chains.iter().enumerate() {
        if ch.end_a == ch.end_b {
            continue;
        }
        let re = m + ci;
        if free_of[ch.end_a] != usize::MAX {
            red_adj[free_of[ch.end_a]].push((ch.end_b, re));
        }
        if free_of[ch.end_b] != usize::MAX {
            red_adj[free_of[ch.end_b]].push((ch.end_a, re));
        }
    }

    let mut hd = vec![p.hd_sys; m];
    let mut cond = vec![0.0; m];
    let mut chain_rtot = vec![0.0; chains.len()];
    let mut chain_cond = vec![0.0; chains.len()];
    let mut pressures = vec![p_mean; n];
    for i in 0..n {
        if is_fixed[i] {
            pressures[i] = fixed_val[i];
        }
    }

    let mut row_ptr = vec![0usize; n_free + 1];
    let mut col_idx: Vec<usize> = Vec::new();
    let mut edge_ref: Vec<usize> = Vec::new();
    for fi in 0..n_free {
        row_ptr[fi] = col_idx.len();
        for &(v, re) in &red_adj[fi] {
            if free_of[v] != usize::MAX {
                col_idx.push(free_of[v]);
                edge_ref.push(re);
            }
        }
    }
    row_ptr[n_free] = col_idx.len();

    let mut diag = vec![0.0; n_free];
    let mut inv_diag = vec![0.0; n_free];
    let mut rhs = vec![0.0; n_free];
    let mut x = vec![p_mean; n_free];
    let mut r_vec = vec![0.0; n_free];
    let mut z_vec = vec![0.0; n_free];
    let mut p_vec = vec![0.0; n_free];
    let mut ap_vec = vec![0.0; n_free];
    let mut csr_val = vec![0.0; col_idx.len()];

    let max_outer = if p.phase_separation { 16 } else { 1 };
    let mut q_seg = vec![0.0; m];

    for outer in 0..max_outer {
        for (ei, s) in g.segs.iter().enumerate() {
            let d_um = 2.0 * s.r * 1e6;
            let mu = apparent_viscosity(hd[ei], d_um, p);
            cond[ei] = PI * s.r.powi(4) / (8.0 * mu * s.len.max(1e-9));
        }
        for (ci, ch) in chains.iter().enumerate() {
            let mut r_sum = 0.0;
            for &ei in &ch.edges {
                r_sum += 1.0 / cond[ei].max(1e-40);
            }
            chain_rtot[ci] = r_sum;
            chain_cond[ci] = if r_sum > 0.0 { 1.0 / r_sum } else { 0.0 };
        }

        if n_free > 0 {
            for fi in 0..n_free {
                let mut d_sum = 0.0;
                let mut b_sum = 0.0;
                for &(v, re) in &red_adj[fi] {
                    let g_e = if re < m { cond[re] } else { chain_cond[re - m] };
                    d_sum += g_e;
                    if is_fixed[v] {
                        b_sum += g_e * fixed_val[v];
                    }
                }
                diag[fi] = d_sum;
                inv_diag[fi] = 1.0 / d_sum.max(1e-30);
                rhs[fi] = b_sum;
            }
            for (idx, &re) in edge_ref.iter().enumerate() {
                csr_val[idx] = if re < m { cond[re] } else { chain_cond[re - m] };
            }

            let mut b_norm2 = 0.0;
            let mut r_norm2 = 0.0;
            let mut rz = 0.0;
            for fi in 0..n_free {
                let mut ax = diag[fi] * x[fi];
                for idx in row_ptr[fi]..row_ptr[fi + 1] {
                    ax -= csr_val[idx] * x[col_idx[idx]];
                }
                let rv = rhs[fi] - ax;
                r_vec[fi] = rv;
                b_norm2 += rhs[fi] * rhs[fi];
                r_norm2 += rv * rv;
                let zv = rv * inv_diag[fi];
                z_vec[fi] = zv;
                p_vec[fi] = zv;
                rz += rv * zv;
            }
            let rel_tol = if !p.phase_separation || outer + 1 == max_outer { 1e-10 } else { 1e-6 };
            let tol2 = (rel_tol * rel_tol) * b_norm2.max(1e-30);

            let max_cg = (n_free * 2).max(200).min(4000);
            for _ in 0..max_cg {
                if r_norm2 <= tol2 {
                    break;
                }
                let mut pap = 0.0;
                for fi in 0..n_free {
                    let mut ap = diag[fi] * p_vec[fi];
                    for idx in row_ptr[fi]..row_ptr[fi + 1] {
                        ap -= csr_val[idx] * p_vec[col_idx[idx]];
                    }
                    ap_vec[fi] = ap;
                    pap += p_vec[fi] * ap;
                }
                if pap <= 1e-40 {
                    break;
                }
                let alpha = rz / pap;
                let mut rz_new = 0.0;
                r_norm2 = 0.0;
                for fi in 0..n_free {
                    x[fi] += alpha * p_vec[fi];
                    let rv = r_vec[fi] - alpha * ap_vec[fi];
                    r_vec[fi] = rv;
                    r_norm2 += rv * rv;
                    let zv = rv * inv_diag[fi];
                    z_vec[fi] = zv;
                    rz_new += rv * zv;
                }
                let beta = rz_new / rz.max(1e-40);
                for fi in 0..n_free {
                    p_vec[fi] = z_vec[fi] + beta * p_vec[fi];
                }
                rz = rz_new;
            }

            for fi in 0..n_free {
                pressures[node_of_free[fi]] = x[fi];
            }
        }

        // Exact O(k) back-substitution along collapsed degree-2 chains
        for (ci, ch) in chains.iter().enumerate() {
            let pa = pressures[ch.end_a];
            let pb = pressures[ch.end_b];
            let r_tot = chain_rtot[ci];
            if ch.end_a == ch.end_b || !(r_tot > 0.0) {
                for &v in &ch.nodes {
                    pressures[v] = pa;
                }
            } else {
                let dp = pb - pa;
                let inv_r = 1.0 / r_tot;
                let mut r_acc = 0.0;
                for (k, &v) in ch.nodes.iter().enumerate() {
                    r_acc += 1.0 / cond[ch.edges[k]].max(1e-40);
                    pressures[v] = pa + dp * (r_acc * inv_r);
                }
            }
        }

        // 3. Segment flows
        for (ei, s) in g.segs.iter().enumerate() {
            q_seg[ei] = cond[ei] * (pressures[s.a] - pressures[s.b]);
        }

        if !p.phase_separation || outer + 1 == max_outer {
            break;
        }

        // 4. Phase separation update in exact descending-pressure topological order
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_unstable_by(|&i, &j| pressures[j].total_cmp(&pressures[i]));

        let mut hd_new = vec![p.hd_sys; m];
        let mut out_edges: Vec<(usize, f64, f64)> = Vec::with_capacity(8); // (ei, q_abs, d_um)

        for &u in &order {
            let mut q_in = 0.0;
            let mut q_rbc_in = 0.0;
            let mut parent_d2_sum = 0.0;
            out_edges.clear();

            for &(_v, ei) in &adj[u] {
                let s = &g.segs[ei];
                // Flow leaving u along ei
                let q_u_to_v = if s.a == u { q_seg[ei] } else { -q_seg[ei] };
                if q_u_to_v < -1e-24 {
                    let q_abs = -q_u_to_v;
                    q_in += q_abs;
                    q_rbc_in += q_abs * hd_new[ei];
                    let d_um = 2.0 * s.r * 1e6;
                    parent_d2_sum += d_um * d_um;
                } else if q_u_to_v > 1e-24 {
                    out_edges.push((ei, q_u_to_v, 2.0 * s.r * 1e6));
                }
            }

            if out_edges.is_empty() {
                continue;
            }
            let q_out_tot: f64 = out_edges.iter().map(|&(_, q, _)| q).sum();
            // At boundary inflow nodes, exterior inflow supplies systemic haematocrit hd_sys
            if is_fixed[u] && q_out_tot > q_in {
                let q_ext = q_out_tot - q_in;
                q_in += q_ext;
                q_rbc_in += q_ext * p.hd_sys;
            }
            if q_in <= 1e-24 {
                continue;
            }
            let hd_m = (q_rbc_in / q_in).clamp(0.0, 0.85);

            if out_edges.len() == 1 {
                hd_new[out_edges[0].0] = hd_m;
            } else {
                // Sort descending by flow; recursively apply binary Pries phase separation
                out_edges.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));
                let mut rem_q = q_out_tot;
                let mut rem_rbc = hd_m * q_out_tot;
                let dp_eff = if parent_d2_sum > 0.0 {
                    parent_d2_sum.sqrt()
                } else {
                    out_edges.iter().map(|&(_, _, d)| d * d).sum::<f64>().sqrt()
                };
                for idx in 0..out_edges.len() {
                    let (ei, qi, d1) = out_edges[idx];
                    if idx + 1 == out_edges.len() {
                        hd_new[ei] = (rem_rbc / qi.max(1e-30)).clamp(0.0, 0.85);
                    } else {
                        let q_rest = (rem_q - qi).max(1e-30);
                        let d2 = out_edges[(idx + 1)..]
                            .iter()
                            .map(|&(_, _, d)| d * d)
                            .sum::<f64>()
                            .sqrt();
                        let h_cur = (rem_rbc / rem_q.max(1e-30)).clamp(0.0, 0.85);
                        let fq_b = (qi / rem_q.max(1e-30)).clamp(0.0, 1.0);
                        let fq_e = pries_phase_split(fq_b, dp_eff, d1, d2, h_cur);
                        let rbc_i = (fq_e * rem_rbc).min(0.85 * qi);
                        hd_new[ei] = (rbc_i / qi).clamp(0.0, 0.85);
                        rem_rbc = (rem_rbc - hd_new[ei] * qi).max(0.0);
                        rem_q = q_rest;
                    }
                }
            }
        }

        // Under-relaxed Picard update
        let omega = 0.5;
        let mut max_diff = 0.0_f64;
        for ei in 0..m {
            let next = (1.0 - omega) * hd[ei] + omega * hd_new[ei];
            max_diff = max_diff.max((next - hd[ei]).abs());
            hd[ei] = next;
        }
        if max_diff < 1e-4 {
            // One final tight PCG polish if last solve used intermediate tolerance
            if outer + 1 < max_outer {
                for (ei, s) in g.segs.iter().enumerate() {
                    let d_um = 2.0 * s.r * 1e6;
                    let mu = apparent_viscosity(hd[ei], d_um, p);
                    cond[ei] = PI * s.r.powi(4) / (8.0 * mu * s.len.max(1e-9));
                }
                if n_free > 0 {
                    for fi in 0..n_free {
                        let u = node_of_free[fi];
                        let mut d_sum = 0.0;
                        let mut b_sum = 0.0;
                        for &(v, ei) in &adj[u] {
                            let g_e = cond[ei];
                            d_sum += g_e;
                            if is_fixed[v] {
                                b_sum += g_e * fixed_val[v];
                            }
                        }
                        diag[fi] = d_sum;
                        rhs[fi] = b_sum;
                    }
                    let mut b_norm2 = 0.0;
                    for fi in 0..n_free {
                        let mut ax = diag[fi] * x[fi];
                        for idx in row_ptr[fi]..row_ptr[fi + 1] {
                            ax -= cond[edge_ref[idx]] * x[col_idx[idx]];
                        }
                        r_vec[fi] = rhs[fi] - ax;
                        b_norm2 += rhs[fi] * rhs[fi];
                    }
                    let tol2 = 1e-20 * b_norm2.max(1e-30);
                    let mut rz = 0.0;
                    for fi in 0..n_free {
                        z_vec[fi] = r_vec[fi] / diag[fi].max(1e-30);
                        p_vec[fi] = z_vec[fi];
                        rz += r_vec[fi] * z_vec[fi];
                    }
                    for _ in 0..((n_free * 2).max(200).min(4000)) {
                        let r_norm2: f64 = r_vec.iter().map(|v| v * v).sum();
                        if r_norm2 <= tol2 {
                            break;
                        }
                        let mut pap = 0.0;
                        for fi in 0..n_free {
                            let mut ap = diag[fi] * p_vec[fi];
                            for idx in row_ptr[fi]..row_ptr[fi + 1] {
                                ap -= cond[edge_ref[idx]] * p_vec[col_idx[idx]];
                            }
                            ap_vec[fi] = ap;
                            pap += p_vec[fi] * ap;
                        }
                        if pap <= 1e-40 {
                            break;
                        }
                        let alpha = rz / pap;
                        let mut rz_new = 0.0;
                        for fi in 0..n_free {
                            x[fi] += alpha * p_vec[fi];
                            r_vec[fi] -= alpha * ap_vec[fi];
                            z_vec[fi] = r_vec[fi] / diag[fi].max(1e-30);
                            rz_new += r_vec[fi] * z_vec[fi];
                        }
                        let beta = rz_new / rz.max(1e-40);
                        for fi in 0..n_free {
                            p_vec[fi] = z_vec[fi] + beta * p_vec[fi];
                        }
                        rz = rz_new;
                    }
                    for fi in 0..n_free {
                        pressures[node_of_free[fi]] = x[fi];
                    }
                }
                for (ei, s) in g.segs.iter().enumerate() {
                    q_seg[ei] = cond[ei] * (pressures[s.a] - pressures[s.b]);
                }
            }
            break;
        }
    }

    let mut out = Vec::with_capacity(m);
    for (ei, s) in g.segs.iter().enumerate() {
        let q = q_seg[ei];
        let area = PI * s.r * s.r;
        let v_bulk = q / area;
        let d_um = 2.0 * s.r * 1e6;
        let v_rbc = v_bulk / tube_hct_ratio(hd[ei], d_um);
        out.push(SegFlow { q_m3_s: q, v_rbc_m_s: v_rbc, hd: hd[ei] });
    }
    (pressures, out)
}

// =================================================================================================
// Oxygen Dissociation, Convective Capillary Advection, and Fast 3D Tissue PO2
// =================================================================================================

/// Hill oxyhaemoglobin saturation `S(PO2) in [0, 1]`.
#[inline]
pub fn hill_so2(po2: f64, p50: f64, n: f64) -> f64 {
    if po2 <= 0.0 {
        return 0.0;
    }
    let x = (po2 / p50).powf(n);
    x / (1.0 + x)
}

/// Total blood O2 content (mL O2 / mL blood) = Hb-bound + dissolved.
#[inline]
pub fn o2_content(po2: f64, hd: f64, p: &MicroParams) -> f64 {
    let po2 = po2.max(0.0);
    hd.max(0.0) * p.o2_binding_per_rbc * hill_so2(po2, p.p50_mmhg, p.hill_n) + p.o2_sol_blood * po2
}

/// Invert `o2_content(po2, hd, p) = c` for `po2 >= 0` (mmHg) via safeguarded Newton-bisection.
#[inline]
pub fn po2_from_content(c: f64, hd: f64, p: &MicroParams) -> f64 {
    if c <= 0.0 {
        return 0.0;
    }
    let cap = hd.max(0.0) * p.o2_binding_per_rbc;
    if cap <= 1e-12 {
        return c / p.o2_sol_blood.max(1e-12);
    }
    let mut lo = 0.0_f64;
    let mut hi = (c / p.o2_sol_blood).max(150.0).min(800.0);
    while o2_content(hi, hd, p) < c && hi < 2000.0 {
        hi *= 2.0;
    }
    // Initial guess from Hill inverse ignoring dissolved O2
    let s0 = (c / cap).clamp(1e-5, 0.995);
    let mut po2 = (p.p50_mmhg * (s0 / (1.0 - s0)).powf(1.0 / p.hill_n)).clamp(lo + 1e-6, hi - 1e-6);

    for _ in 0..24 {
        let s = hill_so2(po2, p.p50_mmhg, p.hill_n);
        let f = cap * s + p.o2_sol_blood * po2 - c;
        if f.abs() < 1e-11 {
            return po2;
        }
        if f < 0.0 {
            lo = po2;
        } else {
            hi = po2;
        }
        let ds_dp = if po2 > 1e-9 { p.hill_n * s * (1.0 - s) / po2 } else { 0.0 };
        let df = cap * ds_dp + p.o2_sol_blood;
        let cand = po2 - f / df.max(1e-12);
        if cand > lo && cand < hi {
            po2 = cand;
        } else {
            po2 = 0.5 * (lo + hi);
        }
        if (hi - lo) < 1e-7 {
            break;
        }
    }
    po2
}

/// Exact Krogh radial + intravascular diffusion resistance `psi(d; r_c, r_k)` (s * mmHg).
/// Units: `M0 [1/s] * psi [s*mmHg] = delta_PO2 [mmHg]`.
#[inline]
fn krogh_psi(d: f64, r_c: f64, r_k: f64, krogh_k: f64, nu: f64) -> f64 {
    let rc = r_c.max(1e-6);
    let rk = r_k.max(rc * 1.15);
    let r = d.max(rc);
    // Intravascular (RBC-to-wall) resistance for cylinder territory pi*(rk^2 - rc^2):
    // q_O2_per_len = M * pi * (rk^2 - rc^2); dP_iv = q / (2*pi*K*Nu) = M * (rk^2 - rc^2) / (2*K*Nu)
    let psi_iv = (rk * rk - rc * rc).max(0.0) / (2.0 * krogh_k * nu.max(0.2));
    // Extravascular Krogh-Erlang radial drop:
    let rk_eff = rk.max(r);
    let psi_ext = (2.0 * rk_eff * rk_eff * (r / rc).ln() - (r * r - rc * rc)).max(0.0) / (4.0 * krogh_k);
    psi_iv + psi_ext
}

/// Volume-averaged Krogh + intravascular resistance over `[r_c, r_k]`.
#[inline]
fn krogh_psi_mean(r_c: f64, r_k: f64, krogh_k: f64, nu: f64) -> f64 {
    let rc = r_c.max(1e-6);
    let rk = r_k.max(rc * 1.15);
    let psi_iv = (rk * rk - rc * rc) / (2.0 * krogh_k * nu.max(0.2));
    let rr = rc / rk;
    let factor = (2.0 / (1.0 - rr * rr)) * (rk / rc).ln() - 1.5 + 0.5 * rr * rr;
    let psi_ext = (rk * rk / (4.0 * krogh_k)) * factor.max(0.0);
    psi_iv + psi_ext
}

/// Exact positive root of Michaelis–Menten + linear diffusion drop:
/// `P_tis = P_sup - M0 * psi * P_tis / (P_tis + Km)`.
#[inline]
fn mm_tissue_po2(p_sup: f64, m0_psi: f64, km: f64) -> f64 {
    if p_sup <= 0.0 {
        return 0.0;
    }
    let b = p_sup - km - m0_psi;
    0.5 * (b + (b * b + 4.0 * km * p_sup).sqrt())
}

/// Precompute 1D macro-scale O2 content profile `C_bg(f)` along cumulative tissue volume fraction
/// `f in [0, 1]` from inlet (`f = 0`) to outlet (`f = 1`), obeying exact Michaelis–Menten kinetics.
/// Used to initialise halo boundary inflow nodes consistently across tiles at any position in the organ.
fn build_macro_c_table(p: &MicroParams, r_c_mean: f64, r_k: f64) -> [f64; 65] {
    let mut tab = [0.0; 65];
    let c0 = o2_content(p.inlet_po2_mmhg, p.hd_sys, p);
    tab[0] = c0;
    let qv = (p.bed_flow_per_vol * p.flow_scale).max(1e-9);
    let psi_m = krogh_psi_mean(r_c_mean, r_k, p.krogh_k, p.intravascular_nu);
    let m0_psi = p.vo2_per_vol * psi_m;
    let df = 1.0 / 64.0;
    let rate = |c: f64| -> f64 {
        let pb = po2_from_content(c.max(0.0), p.hd_sys, p);
        let pt = mm_tissue_po2(pb, m0_psi, p.mm_km_mmhg);
        let m_eff = p.vo2_per_vol * pt / (pt + p.mm_km_mmhg);
        -m_eff / qv
    };
    let mut c = c0;
    for i in 0..64 {
        let k1 = rate(c);
        let k2 = rate((c + 0.5 * df * k1).max(0.0));
        let k3 = rate((c + 0.5 * df * k2).max(0.0));
        let k4 = rate((c + df * k3).max(0.0));
        c = (c + (df / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)).max(0.0);
        tab[i + 1] = c;
    }
    tab
}

#[inline]
fn lookup_macro_c(tab: &[f64; 65], u: f64, p: &MicroParams) -> f64 {
    let u = u.clamp(0.0, 1.0);
    let f = if p.radial_lobule_o2 {
        // Exact cumulative area fraction P(U >= u) of the canonical HexLobule harmonic potential
        // for u = 0.0, 0.1, ..., 1.0 (portal triad u=1 -> f=0, central vein u=0 -> f=1).
        const HEX_CDF: [f64; 11] = [1.000, 0.986, 0.970, 0.944, 0.906, 0.839, 0.727, 0.536, 0.191, 0.061, 0.000];
        let s = u * 10.0;
        let i = (s.floor() as usize).min(9);
        let t = s - (i as f64);
        HEX_CDF[i] * (1.0 - t) + HEX_CDF[i + 1] * t
    } else {
        1.0 - u
    };
    let pos = f * 64.0;
    let idx = (pos.floor() as usize).min(63);
    let frac = pos - (idx as f64);
    tab[idx] * (1.0 - frac) + tab[idx + 1] * frac
}

/// Solve capillary O2 transport and evaluate tissue PO2 (mmHg) at every point in `pts`.
pub fn tissue_po2(g: &BedGraph, flows: &[SegFlow], pts: &[[f64; 3]], p: &MicroParams) -> Vec<f64> {
    solve_oxygen(g, flows, pts, p).tissue_po2
}

/// Solve capillary O2 advection along the flow DAG and tissue PO2 at `pts` via fast 3D spatial grid.
pub fn solve_oxygen(g: &BedGraph, flows: &[SegFlow], pts: &[[f64; 3]], p: &MicroParams) -> OxygenState {
    let n = g.nodes.len();
    let m = g.segs.len();
    if n == 0 || m == 0 || flows.len() != m {
        return OxygenState {
            node_po2: vec![0.0; n],
            seg_po2_mid: vec![0.0; m],
            seg_so2_out: vec![0.0; m],
            tissue_po2: vec![0.0; pts.len()],
        };
    }

    // 1. Estimate bed interior bounding box (excluding protruding ghost boundary stubs), capillary
    // length density L_V, active convective porosity phi_cap, and Krogh radius R_K.
    let mut is_fixed_flag = vec![false; n];
    for &(idx, _) in &g.fixed {
        if idx < n {
            is_fixed_flag[idx] = true;
        }
    }
    let mut bmin = [f64::MAX; 3];
    let mut bmax = [f64::MIN; 3];
    let mut imin = [f64::MAX; 3];
    let mut imax = [f64::MIN; 3];
    let mut n_int = 0usize;
    for (i, &pos) in g.nodes.iter().enumerate() {
        for d in 0..3 {
            bmin[d] = bmin[d].min(pos[d]);
            bmax[d] = bmax[d].max(pos[d]);
            if !is_fixed_flag[i] {
                imin[d] = imin[d].min(pos[d]);
                imax[d] = imax[d].max(pos[d]);
            }
        }
        if !is_fixed_flag[i] {
            n_int += 1;
        }
    }
    // Exact box volume: ghost bbox spans (N+1)*p and interior-node bbox spans (N-1)*p,
    // so their midpoint 0.5*((bmax - bmin) + (imax - imin)) recovers N*p identically in every axis.
    let v_int = if n_int >= 8 {
        let lx = 0.5 * ((bmax[0] - bmin[0]) + (imax[0] - imin[0])).max(0.0);
        let ly = 0.5 * ((bmax[1] - bmin[1]) + (imax[1] - imin[1])).max(0.0);
        let lz = 0.5 * ((bmax[2] - bmin[2]) + (imax[2] - imin[2])).max(0.0);
        lx * ly * lz
    } else {
        0.0
    };
    let v_box = if v_int > 1e-18 {
        v_int
    } else {
        ((bmax[0] - bmin[0]).max(0.0)) * ((bmax[1] - bmin[1]).max(0.0)) * ((bmax[2] - bmin[2]).max(0.0))
    };

    let mut tot_len = 0.0;
    let mut int_len = 0.0;
    let mut r_mean = 0.0;
    let mut q_abs_sum = 0.0;
    for (ei, s) in g.segs.iter().enumerate() {
        tot_len += s.len;
        r_mean += s.r;
        q_abs_sum += flows[ei].q_m3_s.abs();
    }
    r_mean /= m as f64;
    let q_mean = (q_abs_sum / (m as f64)).max(1e-24);

    // Active convective capillary volume inside the interior volume (down-weights stagnant
    // transverse links and excludes protruding ghost stubs from the interior-volume denominator).
    let mut active_cap_vol = 0.0;
    for (ei, s) in g.segs.iter().enumerate() {
        let qa = flows[ei].q_m3_s.abs();
        let w = qa / (qa + 0.15 * q_mean);
        let in_share = if v_int > 1e-18 {
            let fa = !is_fixed_flag[s.a];
            let fb = !is_fixed_flag[s.b];
            match (fa, fb) {
                (true, true) => 1.0,
                (true, false) | (false, true) => 0.5,
                (false, false) => 0.0,
            }
        } else {
            1.0
        };
        int_len += s.len * in_share;
        active_cap_vol += PI * s.r * s.r * s.len * w * in_share;
    }

    let rk = if p.krogh_radius_m > 0.0 {
        p.krogh_radius_m
    } else if v_box > 1e-18 && int_len > 0.0 {
        let lv = int_len / v_box;
        (1.0 / (PI * lv).sqrt()).clamp(8.0e-6, 40.0e-6)
    } else if v_box > 1e-18 && tot_len > 0.0 {
        let lv = tot_len / v_box;
        (1.0 / (PI * lv).sqrt()).clamp(8.0e-6, 40.0e-6)
    } else {
        15.0e-6
    };

    let phi_cap = if p.capillary_porosity > 0.0 {
        p.capillary_porosity
    } else if v_box > 1e-18 && active_cap_vol > 0.0 {
        (active_cap_vol / v_box).clamp(0.02, 0.30)
    } else {
        (r_mean / rk).powi(2).clamp(0.02, 0.30)
    };

    // 2. Build macro O2 lookup table for tile-consistent boundary inflows
    let macro_tab = build_macro_c_table(p, r_mean, rk);
    let mut fixed_u: HashMap<usize, f64> = HashMap::with_capacity(g.fixed.len());
    let dp_span = p.p_in_pa - p.p_out_pa;
    for &(idx, pres) in &g.fixed {
        let u = if dp_span.abs() > 1e-12 {
            ((pres - p.p_out_pa) / dp_span).clamp(0.0, 1.0)
        } else {
            1.0
        };
        fixed_u.insert(idx, u);
    }

    // 3. Build directed flow DAG from signed `flows[e].q_m3_s` and compute Kahn topological order
    let mut in_deg = vec![0usize; n];
    let mut out_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n]; // u -> (v, ei)
    let mut in_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];  // v -> (u, ei)
    for (ei, s) in g.segs.iter().enumerate() {
        let q = flows[ei].q_m3_s;
        if q > 1e-24 {
            out_adj[s.a].push((s.b, ei));
            in_adj[s.b].push((s.a, ei));
            in_deg[s.b] += 1;
        } else if q < -1e-24 {
            out_adj[s.b].push((s.a, ei));
            in_adj[s.a].push((s.b, ei));
            in_deg[s.a] += 1;
        }
    }

    let mut queue = VecDeque::new();
    for i in 0..n {
        if in_deg[i] == 0 {
            queue.push_back(i);
        }
    }
    let mut topo = Vec::with_capacity(n);
    while let Some(u) = queue.pop_front() {
        topo.push(u);
        for &(v, _) in &out_adj[u] {
            in_deg[v] -= 1;
            if in_deg[v] == 0 {
                queue.push_back(v);
            }
        }
    }
    // Fallback for any numerical tie-cycle (should not occur for potential-driven flows)
    if topo.len() < n {
        let mut seen = vec![false; n];
        for &u in &topo {
            seen[u] = true;
        }
        for i in 0..n {
            if !seen[i] {
                topo.push(i);
            }
        }
    }

    // 4. March O2 conservation along topological order
    let mut node_c = vec![0.0; n];
    let mut node_hd = vec![p.hd_sys; n];
    let mut node_po2 = vec![0.0; n];
    let mut seg_c_out = vec![0.0; m];
    let mut seg_po2_in = vec![0.0; m];
    let mut seg_po2_out = vec![0.0; m];
    let mut seg_po2_mid = vec![0.0; m];
    let mut seg_so2_out = vec![0.0; m];

    for &u in &topo {
        let mut q_in = 0.0;
        let mut qc_in = 0.0;
        let mut qh_in = 0.0;
        for &(_, ei) in &in_adj[u] {
            let qa = flows[ei].q_m3_s.abs();
            q_in += qa;
            qc_in += qa * seg_c_out[ei];
            qh_in += qa * flows[ei].hd;
        }
        let q_out: f64 = out_adj[u].iter().map(|&(_, ei)| flows[ei].q_m3_s.abs()).sum();

        // Boundary inflow nodes receive macro background O2 content at their coordinate u
        if let Some(&u_coord) = fixed_u.get(&u) {
            if q_out > q_in || q_in <= 1e-24 {
                let q_ext = (q_out - q_in).max(if q_in <= 1e-24 { 1.0 } else { 0.0 });
                let c_bg = lookup_macro_c(&macro_tab, u_coord, p);
                q_in += q_ext;
                qc_in += q_ext * c_bg;
                qh_in += q_ext * p.hd_sys;
            }
        }

        if q_in > 1e-24 {
            node_c[u] = (qc_in / q_in).max(0.0);
            node_hd[u] = (qh_in / q_in).clamp(0.0, 0.85);
            node_po2[u] = po2_from_content(node_c[u], node_hd[u], p);
        } else {
            // Isolated/stagnant node: fallback to macro background if fixed, else 0
            node_po2[u] = 0.0;
            node_c[u] = 0.0;
        }

        // Integrate convective O2 loss along every outgoing segment from u
        for &(_, ei) in &out_adj[u] {
            let s = &g.segs[ei];
            let qa = flows[ei].q_m3_s.abs();
            let hd_e = flows[ei].hd;
            // Preserve node PO2 across local Hct split (O2 partial pressure is continuous across plasma skimming)
            let mut c = o2_content(node_po2[u], hd_e, p);
            let p_in_seg = node_po2[u];

            // Segment transit time dt_e = V_seg / |Q_e| weighted by convective participation w_e,
            // guaranteeing exact global conservation sum(|Q_e| * M / phi_cap * dt_e) = M * V_box.
            let w_act = qa / (qa + 0.15 * q_mean);
            let v_seg = PI * s.r * s.r * s.len * w_act;
            let dt_max = 4.0 * phi_cap / (p.bed_flow_per_vol * p.flow_scale).max(1e-6);
            let dt = (v_seg / qa.max(1e-30)).min(dt_max);

            let psi_m = krogh_psi_mean(s.r, rk, p.krogh_k, p.intravascular_nu);
            let m0_psi = p.vo2_per_vol * psi_m;
            let dc_est = (p.vo2_per_vol / phi_cap) * dt;
            let n_sub = ((dc_est / 0.015).ceil() as usize).clamp(2, 16);
            let h = dt / (n_sub as f64);

            let mut p_mid_acc = 0.0;
            for _ in 0..n_sub {
                let pb0 = po2_from_content(c, hd_e, p);
                let pt0 = mm_tissue_po2(pb0, m0_psi, p.mm_km_mmhg);
                let r0 = (p.vo2_per_vol / phi_cap) * pt0 / (pt0 + p.mm_km_mmhg);

                let c_half = (c - 0.5 * h * r0).max(0.0);
                let pb1 = po2_from_content(c_half, hd_e, p);
                let pt1 = mm_tissue_po2(pb1, m0_psi, p.mm_km_mmhg);
                let r1 = (p.vo2_per_vol / phi_cap) * pt1 / (pt1 + p.mm_km_mmhg);

                c = (c - h * r1).max(0.0);
                p_mid_acc += pb1;
            }
            let p_out_seg = po2_from_content(c, hd_e, p);
            seg_c_out[ei] = c;
            seg_po2_in[ei] = p_in_seg;
            seg_po2_out[ei] = p_out_seg;
            seg_po2_mid[ei] = p_mid_acc / (n_sub as f64);
            seg_so2_out[ei] = hill_so2(p_out_seg, p.p50_mmhg, p.hill_n);
        }
    }

    // Handle zero-flow segments cleanly
    for (ei, s) in g.segs.iter().enumerate() {
        if flows[ei].q_m3_s.abs() <= 1e-24 {
            let pm = 0.5 * (node_po2[s.a] + node_po2[s.b]);
            seg_po2_in[ei] = pm;
            seg_po2_out[ei] = pm;
            seg_po2_mid[ei] = pm;
            seg_so2_out[ei] = hill_so2(pm, p.p50_mmhg, p.hill_n);
        }
    }

    // 5. Fast cache-aligned midpoint CSR spatial grid (each segment stored ONCE -> zero duplicates, zero seen_stamp!)
    let r_cut = (2.4 * rk).max(3.2e-5);
    let r_cut_sq = r_cut * r_cut;
    let inv_r_cut = 1.0 / r_cut;

    let q_phys_floor = (0.005 * p.vo2_per_vol * (PI * rk * rk * 3.5e-5) / (p.hd_sys * p.o2_binding_per_rbc).max(0.05))
        .min(0.02 * q_mean);

    #[derive(Clone, Copy)]
    struct SegCache {
        pa: [f64; 3],
        ab: [f64; 3],
        mid: [f64; 3],
        bound_r2: f64,
        inv_ab2: f64,
        len: f64,
        r: f64,
        inv_rc: f64,
        perf: f64,
        po2_in: f64,
        po2_diff: f64,
        psi_iv: f64,
    }

    let inv_4k = 1.0 / (4.0 * p.krogh_k);
    let inv_2k_nu = 1.0 / (2.0 * p.krogh_k * p.intravascular_nu.max(0.2));

    let mut raw_cache: Vec<SegCache> = Vec::with_capacity(m);
    let mut max_half_chord = 0.0_f64;
    for (ei, s) in g.segs.iter().enumerate() {
        let qa = flows[ei].q_m3_s.abs();
        let perf = if qa > 1e-24 { qa / (qa + q_phys_floor) } else { 0.0 };
        if perf <= 1e-6 {
            continue;
        }
        let (pa, pb) = if flows[ei].q_m3_s >= 0.0 {
            (g.nodes[s.a], g.nodes[s.b])
        } else {
            (g.nodes[s.b], g.nodes[s.a])
        };
        let ab = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
        let ab2 = dot3(ab, ab).max(1e-24);
        let half_chord = 0.5 * ab2.sqrt();
        max_half_chord = max_half_chord.max(half_chord);
        let mid = [pa[0] + 0.5 * ab[0], pa[1] + 0.5 * ab[1], pa[2] + 0.5 * ab[2]];
        let rc = s.r.max(1e-6);
        let rk_e = rk.max(rc * 1.15);
        let br = r_cut + half_chord;
        raw_cache.push(SegCache {
            pa,
            ab,
            mid,
            bound_r2: br * br,
            inv_ab2: 1.0 / ab2,
            len: s.len,
            r: s.r,
            inv_rc: 1.0 / rc,
            perf,
            po2_in: seg_po2_in[ei],
            po2_diff: seg_po2_out[ei] - seg_po2_in[ei],
            psi_iv: (rk_e * rk_e - rc * rc).max(0.0) * inv_2k_nu,
        });
    }

    // Cell size >= r_cut + max_half_chord ensures a 3x3x3 neighbourhood around `pt` finds 100% of
    // segments within r_cut with each segment stored in ONE cell (zero duplicates!).
    let cell_h = r_cut + max_half_chord;
    let inv_h = 1.0 / cell_h.max(1e-9);
    let nx = (((bmax[0] - bmin[0]) * inv_h).floor() as usize + 1).clamp(1, 64);
    let ny = (((bmax[1] - bmin[1]) * inv_h).floor() as usize + 1).clamp(1, 64);
    let nz = (((bmax[2] - bmin[2]) * inv_h).floor() as usize + 1).clamp(1, 64);
    let n_cells = nx * ny * nz;
    let clamp_c = |v: f64, lo: f64, nmax: usize| -> usize {
        (((v - lo) * inv_h).floor() as isize).clamp(0, (nmax as isize) - 1) as usize
    };

    let mut counts = vec![0usize; n_cells];
    let mut seg_cell = Vec::with_capacity(raw_cache.len());
    for sc in &raw_cache {
        let gx = clamp_c(sc.mid[0], bmin[0], nx);
        let gy = clamp_c(sc.mid[1], bmin[1], ny);
        let gz = clamp_c(sc.mid[2], bmin[2], nz);
        let ci = (gx * ny + gy) * nz + gz;
        seg_cell.push(ci);
        counts[ci] += 1;
    }
    let mut offsets = vec![0usize; n_cells + 1];
    for c in 0..n_cells {
        offsets[c + 1] = offsets[c] + counts[c];
    }
    let dummy = SegCache {
        pa: [0.0; 3], ab: [0.0; 3], mid: [0.0; 3], bound_r2: 0.0, inv_ab2: 0.0,
        len: 0.0, r: 1e-6, inv_rc: 1e6, perf: 0.0, po2_in: 0.0, po2_diff: 0.0, psi_iv: 0.0,
    };
    let mut sorted_segs = vec![dummy; raw_cache.len()];
    let mut cursor = offsets[..n_cells].to_vec();
    for (idx, sc) in raw_cache.iter().enumerate() {
        let ci = seg_cell[idx];
        sorted_segs[cursor[ci]] = *sc;
        cursor[ci] += 1;
    }

    // 6. Evaluate tissue PO2 at every cell centre (sequential cache-hot scans, zero duplicates)
    let mut tis_po2 = Vec::with_capacity(pts.len());
    for &pt in pts {
        let cx = clamp_c(pt[0], bmin[0], nx);
        let cy = clamp_c(pt[1], bmin[1], ny);
        let cz = clamp_c(pt[2], bmin[2], nz);

        let x0 = cx.saturating_sub(1);
        let x1 = (cx + 1).min(nx - 1);
        let y0 = cy.saturating_sub(1);
        let y1 = (cy + 1).min(ny - 1);
        let z0 = cz.saturating_sub(1);
        let z1 = (cz + 1).min(nz - 1);

        let mut g_sum = 0.0;
        let mut gp_sum = 0.0;
        let mut cond_sum = 0.0;
        let mut psi_min = f64::MAX;
        let mut found = false;

        for gx in x0..=x1 {
            for gy in y0..=y1 {
                let base = (gx * ny + gy) * nz;
                for gz in z0..=z1 {
                    let ci = base + gz;
                    for sc in &sorted_segs[offsets[ci]..offsets[ci + 1]] {
                        // Fast bounding-sphere reject (6 flops, no sqrt)
                        let mdx = pt[0] - sc.mid[0];
                        let mdy = pt[1] - sc.mid[1];
                        let mdz = pt[2] - sc.mid[2];
                        if mdx * mdx + mdy * mdy + mdz * mdz > sc.bound_r2 {
                            continue;
                        }
                        let ap = [pt[0] - sc.pa[0], pt[1] - sc.pa[1], pt[2] - sc.pa[2]];
                        let t = (dot3(ap, sc.ab) * sc.inv_ab2).clamp(0.0, 1.0);
                        let dx = ap[0] - t * sc.ab[0];
                        let dy = ap[1] - t * sc.ab[1];
                        let dz = ap[2] - t * sc.ab[2];
                        let d_perp_sq = dx * dx + dy * dy + dz * dz;
                        if d_perp_sq > r_cut_sq {
                            continue;
                        }
                        found = true;
                        let d_perp = d_perp_sq.sqrt();
                        let q_win = 1.0 - d_perp * inv_r_cut;
                        let win = q_win * q_win * (3.0 - 2.0 * q_win);

                        let da = dot3(ap, ap).sqrt();
                        let bp = [ap[0] - sc.ab[0], ap[1] - sc.ab[1], ap[2] - sc.ab[2]];
                        let db = dot3(bp, bp).sqrt();
                        let num = (da + db + sc.len).max(2.0 * sc.r);
                        let den = (da + db - sc.len).max(2.0 * sc.r);
                        let g_line = (num / den).ln().max(1e-6) * sc.perf * win;

                        let pb_local = sc.po2_in + t * sc.po2_diff;
                        g_sum += g_line;
                        gp_sum += g_line * pb_local;

                        let rc = sc.r.max(1e-6);
                        let r = d_perp.max(rc);
                        let rk_eff = rk.max(r).max(rc * 1.15);
                        let psi_ext = (2.0 * rk_eff * rk_eff * (r * sc.inv_rc).ln() - (r * r - rc * rc)).max(0.0) * inv_4k;
                        let psi_e = sc.psi_iv + psi_ext;
                        psi_min = psi_min.min(psi_e);
                        cond_sum += (sc.perf * win) / psi_e.max(1e-6);
                    }
                }
            }
        }

        let pt_po2 = if found && g_sum > 1e-18 {
            let p_sup = gp_sum / g_sum;
            let psi_eff = (1.0 / cond_sum.max(1e-18)).max(0.5 * psi_min).min(psi_min);
            mm_tissue_po2(p_sup, p.vo2_per_vol * psi_eff, p.mm_km_mmhg)
        } else {
            let mut best_d2 = f64::MAX;
            let mut best_p = 0.0;
            let mut best_r = r_mean;
            for sc in &raw_cache {
                let ap = [pt[0] - sc.pa[0], pt[1] - sc.pa[1], pt[2] - sc.pa[2]];
                let t = (dot3(ap, sc.ab) * sc.inv_ab2).clamp(0.0, 1.0);
                let dx = ap[0] - t * sc.ab[0];
                let dy = ap[1] - t * sc.ab[1];
                let dz = ap[2] - t * sc.ab[2];
                let d2 = dx * dx + dy * dy + dz * dz;
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_p = sc.po2_in + t * sc.po2_diff;
                    best_r = sc.r;
                }
            }
            if best_d2 < f64::MAX {
                let best_d = best_d2.sqrt();
                let psi = krogh_psi(best_d, best_r, rk.max(best_d), p.krogh_k, p.intravascular_nu);
                mm_tissue_po2(best_p, p.vo2_per_vol * psi, p.mm_km_mmhg)
            } else {
                0.0
            }
        };
        tis_po2.push(pt_po2);
    }

    OxygenState { node_po2, seg_po2_mid, seg_so2_out, tissue_po2: tis_po2 }
}

/// Fraction of tissue cells below `threshold_mmhg` (e.g. `p.hypoxia_threshold_mmhg = 10.0`).
pub fn hypoxic_fraction(po2: &[f64], threshold_mmhg: f64) -> f64 {
    if po2.is_empty() {
        return 0.0;
    }
    let n_hyp = po2.iter().filter(|&&v| v < threshold_mmhg).count();
    (n_hyp as f64) / (po2.len() as f64)
}

// =================================================================================================
// Unit Tests & Benchmarks
// =================================================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::Instant;

    #[test]
    fn pries_viscosity_and_fahraeus_match_published() {
        // Check Pries 1994 in vivo vs sim/circulation/rheology.py values
        let e8 = eta_rel_in_vivo(0.45, 8.0);
        assert!((e8 - 7.31).abs() < 0.05, "eta_vivo(0.45, 8um) = {e8}");
        let e20 = eta_rel_in_vivo(0.45, 20.0);
        assert!((e20 - 3.23).abs() < 0.05, "eta_vivo(0.45, 20um) = {e20}");
        let e_bulk_m = eta_rel_in_vivo(0.43, 1e6);
        let e_bulk_f = eta_rel_in_vivo(0.38, 1e6);
        // female_ref_params.json reports eta(0.38)/eta(0.43) = 0.87953
        let ratio = e_bulk_f / e_bulk_m;
        assert!((ratio - 0.87953).abs() < 1e-4, "bulk viscosity ratio = {ratio}");

        // Check Pries 1992 in vitro: minimum around D ~ 6-8 um (~1.25-1.35)
        let ev8 = eta_rel_in_vitro(0.45, 8.0);
        assert!(ev8 > 1.15 && ev8 < 1.50, "eta_vitro(0.45, 8um) = {ev8}");
        assert!(ev8 < e8, "in vivo viscosity must exceed in vitro at 8 um");

        // Fåhræus effect: Ht/Hd ~ 0.71-0.75 at D = 8-10 um, Hd = 0.43
        let r_fah = tube_hct_ratio(0.43, 9.0);
        assert!(r_fah > 0.68 && r_fah < 0.76, "Ht/Hd(0.43, 9um) = {r_fah}");

        // Hill curve check: S(P50) = 0.5, S(95) ~ 0.968, exact round-trip
        let p = MicroParams::liver_male();
        assert!((hill_so2(26.8, p.p50_mmhg, p.hill_n) - 0.5).abs() < 1e-12);
        for &po2 in &[1.5, 10.0, 26.8, 40.0, 65.0, 95.0] {
            let c = o2_content(po2, p.hd_sys, &p);
            let p_back = po2_from_content(c, p.hd_sys, &p);
            assert!((p_back - po2).abs() < 1e-5, "roundtrip failed for {po2}: got {p_back}");
        }
    }

    #[test]
    fn poiseuille_single_tube_exact() {
        let p = MicroParams { phase_separation: false, ..MicroParams::kidney_male() };
        let r = 4.0e-6;
        let len = 1.0e-4;
        let dp = 100.0; // Pa
        let g = BedGraph {
            nodes: vec![[0.0, 0.0, 0.0], [len, 0.0, 0.0], [2.0 * len, 0.0, 0.0]],
            segs: vec![Seg { a: 0, b: 1, len, r }, Seg { a: 1, b: 2, len, r }],
            fixed: vec![(0, dp), (2, 0.0)],
        };
        let (pres, flows) = solve_flow_with_pressures(&g, &p);
        assert!((pres[1] - 0.5 * dp).abs() < 1e-9, "midpoint pressure {}", pres[1]);
        let mu = apparent_viscosity(p.hd_sys, 2.0 * r * 1e6, &p);
        let q_exact = PI * r.powi(4) * (0.5 * dp) / (8.0 * mu * len);
        assert!((flows[0].q_m3_s - q_exact).abs() / q_exact < 1e-10);
        assert!((flows[1].q_m3_s - q_exact).abs() / q_exact < 1e-10);
        let v_rbc_exact = (q_exact / (PI * r * r)) / tube_hct_ratio(p.hd_sys, 2.0 * r * 1e6);
        assert!((flows[0].v_rbc_m_s - v_rbc_exact).abs() / v_rbc_exact < 1e-10);
    }

    #[test]
    fn kirchhoff_and_rbc_conservation_with_phase_separation() {
        let p = MicroParams::kidney_male();
        let spec = NetworkSpec::kidney_cortex();
        let field = BackgroundField::linear_kidney(&p, 3.5e-4);
        let g = build_network_box(&spec, [0.0, 0.0, 0.0], [1.6e-4, 1.6e-4, 1.6e-4], &field);
        let flows = solve_flow(&g, &p);

        let fixed_set: std::collections::HashSet<usize> = g.fixed.iter().map(|&(i, _)| i).collect();
        let mut net_q = vec![0.0; g.nodes.len()];
        let mut net_rbc = vec![0.0; g.nodes.len()];
        let mut q_scale = 0.0_f64;
        for (ei, s) in g.segs.iter().enumerate() {
            let q = flows[ei].q_m3_s;
            let q_rbc = q * flows[ei].hd;
            net_q[s.a] -= q;
            net_q[s.b] += q;
            net_rbc[s.a] -= q_rbc;
            net_rbc[s.b] += q_rbc;
            q_scale = q_scale.max(q.abs());
        }
        let mut max_q_err = 0.0_f64;
        let mut max_rbc_err = 0.0_f64;
        for i in 0..g.nodes.len() {
            if !fixed_set.contains(&i) {
                max_q_err = max_q_err.max(net_q[i].abs());
                max_rbc_err = max_rbc_err.max(net_rbc[i].abs());
            }
        }
        assert!(max_q_err < 1e-7 * q_scale, "Kirchhoff Q residual {max_q_err} vs scale {q_scale}");
        assert!(max_rbc_err < 5e-3 * q_scale, "RBC flux residual {max_rbc_err} vs scale {q_scale}");
        // Phase separation must create real Hct heterogeneity across segments
        let h_min = flows.iter().map(|f| f.hd).fold(f64::MAX, f64::min);
        let h_max = flows.iter().map(|f| f.hd).fold(f64::MIN, f64::max);
        assert!(h_max - h_min > 0.02, "expected Hct spread from phase separation, got [{h_min}, {h_max}]");
    }

    #[test]
    fn tile_boundary_consistency_liver_and_kidney() {
        let edge = 1.6e-4;
        // 1) Kidney linear gradient, halo = 4 * pitch (anisotropic cross=0.55 has slightly longer axial reach)
        let pk = MicroParams::kidney_male();
        let sk = NetworkSpec::kidney_cortex();
        let fk = BackgroundField::linear_kidney(&pk, 3.5e-4);
        let hk = 4.0 * sk.pitch;
        let g_ka = build_network_box(&sk, [-hk, -hk, -hk], [edge + hk, edge + hk, edge + hk], &fk);
        let g_kb = build_network_box(&sk, [edge - hk, -hk, -hk], [2.0 * edge + hk, edge + hk, edge + hk], &fk);
        let fl_ka = solve_flow(&g_ka, &pk);
        let fl_kb = solve_flow(&g_kb, &pk);

        let check_shared = |ga: &BedGraph, fa: &[SegFlow], gb: &BedGraph, fb: &[SegFlow], y0: f64, pitch: f64| -> (usize, f64) {
            let key = |pa: [f64; 3], pb: [f64; 3]| -> ([i64; 3], [i64; 3]) {
                let ka = [(pa[0] * 1e9).round() as i64, (pa[1] * 1e9).round() as i64, (pa[2] * 1e9).round() as i64];
                let kb = [(pb[0] * 1e9).round() as i64, (pb[1] * 1e9).round() as i64, (pb[2] * 1e9).round() as i64];
                if ka < kb { (ka, kb) } else { (kb, ka) }
            };
            let mut map_a: HashMap<([i64; 3], [i64; 3]), f64> = HashMap::new();
            for (ei, s) in ga.segs.iter().enumerate() {
                let pa = ga.nodes[s.a];
                let pb = ga.nodes[s.b];
                let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0.5 * (pa[2] + pb[2])];
                if (mid[0] - edge).abs() < 0.75 * pitch && mid[1] >= y0 && mid[1] <= y0 + edge && mid[2] >= 0.0 && mid[2] <= edge {
                    map_a.insert(key(pa, pb), fa[ei].q_m3_s.abs());
                }
            }
            let q_rms = (fa.iter().map(|f| f.q_m3_s * f.q_m3_s).sum::<f64>() / (fa.len() as f64)).sqrt();
            let mut errs = Vec::new();
            for (ei, s) in gb.segs.iter().enumerate() {
                let k = key(gb.nodes[s.a], gb.nodes[s.b]);
                if let Some(&qa) = map_a.get(&k) {
                    let qb = fb[ei].q_m3_s.abs();
                    errs.push((qa - qb).abs() / q_rms.max(1e-30));
                }
            }
            errs.sort_by(|a, b| a.total_cmp(b));
            let med = if errs.is_empty() { 1.0 } else { errs[errs.len() / 2] };
            (errs.len(), med)
        };

        let (nk_shared, med_k) = check_shared(&g_ka, &fl_ka, &g_kb, &fl_kb, 0.0, sk.pitch);
        eprintln!("[tile_consistency] kidney shared={nk_shared} median_err/Q_rms={:.2}%", med_k * 100.0);
        assert!(nk_shared >= 30, "too few shared kidney border links: {nk_shared}");
        assert!(med_k < 0.05, "kidney shared-link median err/Q_rms too high: {:.2}%", med_k * 100.0);

        // 2) Liver HexLobule harmonic field, halo = 3 * pitch
        let pl = MicroParams::liver_male();
        let sl = NetworkSpec::liver_sinusoids();
        let fl_bg = BackgroundField::hex_lobule_liver(&pl, 8.66e-4, 4.0e-5, 3.0e-5, 4.5e-5, [0.0, 0.0, 1.0]);
        let hl = 3.0 * sl.pitch;
        let y0 = 1.0e-4;
        let g_la = build_network_box(&sl, [-hl, y0 - hl, -hl], [edge + hl, y0 + edge + hl, edge + hl], &fl_bg);
        let g_lb = build_network_box(&sl, [edge - hl, y0 - hl, -hl], [2.0 * edge + hl, y0 + edge + hl, edge + hl], &fl_bg);
        let fl_la = solve_flow(&g_la, &pl);
        let fl_lb = solve_flow(&g_lb, &pl);
        let (nl_shared, med_l) = check_shared(&g_la, &fl_la, &g_lb, &fl_lb, y0, sl.pitch);
        eprintln!("[tile_consistency] liver  shared={nl_shared} median_err/Q_rms={:.2}%", med_l * 100.0);
        assert!(nl_shared >= 30, "too few shared liver border links: {nl_shared}");
        assert!(med_l < 0.05, "liver shared-link median err/Q_rms too high: {:.2}%", med_l * 100.0);
    }

    #[test]
    fn liver_lobule_zonation_and_venous_so2() {
        let p = MicroParams::liver_male();
        let spec = NetworkSpec::liver_sinusoids();
        let field = BackgroundField::hex_lobule_liver(&p, 8.66e-4, 4.0e-5, 3.0e-5, 4.5e-5, [0.0, 0.0, 1.0]);
        // Cover one lobule radius from CV (0,0) to PT (433, 250) um
        let g = build_network_box(&spec, [-1.0e-4, -1.0e-4, 0.0], [5.0e-4, 3.5e-4, 1.44e-4], &field);
        let flows = solve_flow(&g, &p);

        // Sample true Zone 1 periportal cells (within 150 um of portal triad at (433, 250) um)
        // and Zone 3 pericentral cells (within 50-140 um of central vein at (0, 0))
        let pt_pos = [4.33e-4, 2.50e-4];
        let mut pts = Vec::new();
        let mut is_periportal = Vec::new();
        for ix in 0..20 {
            for iy in 0..16 {
                let x = 2.0e-5 + (ix as f64) * 2.4e-5;
                let y = 1.0e-5 + (iy as f64) * 2.2e-5;
                let r_cv = x.hypot(y);
                let r_pt = (x - pt_pos[0]).hypot(y - pt_pos[1]);
                let z = 7.2e-5;
                if r_pt >= 3.5e-5 && r_pt <= 1.5e-4 {
                    pts.push([x, y, z]);
                    is_periportal.push(true);
                } else if r_cv >= 5.0e-5 && r_cv <= 1.4e-4 {
                    pts.push([x, y, z]);
                    is_periportal.push(false);
                }
            }
        }
        let ox = solve_oxygen(&g, &flows, &pts, &p);
        let mut pp_sum = 0.0;
        let mut pp_n = 0;
        let mut pc_sum = 0.0;
        let mut pc_n = 0;
        for (i, &val) in ox.tissue_po2.iter().enumerate() {
            if is_periportal[i] {
                pp_sum += val;
                pp_n += 1;
            } else {
                pc_sum += val;
                pc_n += 1;
            }
        }
        let pp_mean = pp_sum / (pp_n as f64);
        let pc_mean = pc_sum / (pc_n as f64);
        eprintln!("[liver_zonation_smoke] periportal={pp_mean:.1} mmHg (n={pp_n}), pericentral={pc_mean:.1} mmHg (n={pc_n})");
        assert!(pp_mean > 54.0 && pp_mean < 68.0, "smoke periportal PO2 {pp_mean:.1} mmHg outside 54-68");
        assert!(pc_mean > 28.0 && pc_mean < 42.0, "smoke pericentral PO2 {pc_mean:.1} mmHg outside 28-42");
        assert!(pp_mean - pc_mean > 13.0, "expected strong lobular PO2 gradient, got PP={pp_mean:.1}, PC={pc_mean:.1}");
    }

    #[test]
    fn liver_full_lobule_zonation_both_sexes() {
        // Matches sim/micro/validate_micro.py frozen full hexagonal lobule geometry:
        // Zone 1 periportal <= 80 um from portal triads (55-68 mmHg),
        // Zone 3 pericentral <= 90 um from central vein (28-40 mmHg) on BOTH sexes at raw unfitted L1 HVPG.
        let spec = NetworkSpec::liver_sinusoids();
        let a_lob = 8.66e-4_f64;
        let s3 = 3.0_f64.sqrt();
        let pt_corners = [
            (0.5 * a_lob, a_lob / (2.0 * s3)),
            (0.0, a_lob / s3),
            (-0.5 * a_lob, a_lob / (2.0 * s3)),
            (-0.5 * a_lob, -a_lob / (2.0 * s3)),
            (0.0, -a_lob / s3),
            (0.5 * a_lob, -a_lob / (2.0 * s3)),
        ];
        let lo = [-5.2e-4, -5.2e-4, 0.0];
        let hi = [5.2e-4, 5.2e-4, 2.88e-4];
        let half_flat = 0.5 * a_lob;
        let z_mid = 0.5 * (lo[2] + hi[2]);
        let mut pts = Vec::new();
        let mut r_cv_list = Vec::new();
        let mut r_pt_list = Vec::new();
        for ix in 0..36 {
            let x = -4.8e-4 + (ix as f64) * (9.6e-4 / 35.0);
            for iy in 0..36 {
                let y = -5.0e-4 + (iy as f64) * (10.0e-4 / 35.0);
                if x.abs() > half_flat
                    || (0.5 * x + 0.5 * s3 * y).abs() > half_flat
                    || (0.5 * x - 0.5 * s3 * y).abs() > half_flat
                {
                    continue;
                }
                let rcv = x.hypot(y);
                if rcv < 4.5e-5 {
                    continue;
                }
                let rpt = pt_corners
                    .iter()
                    .map(|&(px, py)| (x - px).hypot(y - py))
                    .fold(f64::INFINITY, f64::min);
                if rpt < 3.5e-5 {
                    continue;
                }
                pts.push([x, y, z_mid]);
                r_cv_list.push(rcv);
                r_pt_list.push(rpt);
            }
        }
        let mut p_f_raw = MicroParams::liver_female();
        p_f_raw.p_in_pa = 3.024 * MMHG_TO_PA;
        let mut p_m_raw = MicroParams::liver_male();
        p_m_raw.p_in_pa = 2.981 * MMHG_TO_PA;
        for (label, p) in [
            ("female_ref", MicroParams::liver_female()),
            ("male_ref", MicroParams::liver_male()),
            ("female_ref_raw_hvpg", p_f_raw),
            ("male_ref_raw_hvpg", p_m_raw),
        ] {
            let field = BackgroundField::hex_lobule_liver(&p, a_lob, 4.0e-5, 3.0e-5, 4.5e-5, [0.0, 0.0, 1.0]);
            let g = build_network_box(&spec, lo, hi, &field);
            let flows = solve_flow(&g, &p);
            let ox = solve_oxygen(&g, &flows, &pts, &p);
            let (mut pp_s, mut pp_n, mut pc_s, mut pc_n) = (0.0, 0usize, 0.0, 0usize);
            for (i, &val) in ox.tissue_po2.iter().enumerate() {
                if r_pt_list[i] <= 8.0e-5 {
                    pp_s += val;
                    pp_n += 1;
                }
                if r_cv_list[i] <= 9.0e-5 {
                    pc_s += val;
                    pc_n += 1;
                }
            }
            let pp_tis = pp_s / (pp_n as f64);
            let pc_tis = pc_s / (pc_n as f64);
            // Sinusoidal blood PO2 in mid-slab outside vessel cores (matching Kietzmann 2017 p.623 blood compartment)
            let (z_lo, z_hi) = (0.25 * hi[2], 0.75 * hi[2]);
            let (mut pp_bs, mut pp_bn, mut pc_bs, mut pc_bn) = (0.0, 0usize, 0.0, 0usize);
            for s in &g.segs {
                let na = g.nodes[s.a];
                let nb = g.nodes[s.b];
                let mid = [0.5 * (na[0] + nb[0]), 0.5 * (na[1] + nb[1]), 0.5 * (na[2] + nb[2])];
                if mid[2] < z_lo || mid[2] > z_hi {
                    continue;
                }
                let rcv_s = mid[0].hypot(mid[1]);
                let rpt_s = pt_corners
                    .iter()
                    .map(|&(px, py)| (mid[0] - px).hypot(mid[1] - py))
                    .fold(f64::INFINITY, f64::min);
                if rcv_s <= 4.0e-5 || rpt_s <= 3.0e-5 {
                    continue;
                }
                let p_seg = 0.5 * (ox.node_po2[s.a] + ox.node_po2[s.b]);
                if rpt_s <= 8.0e-5 {
                    pp_bs += p_seg;
                    pp_bn += 1;
                }
                if rcv_s <= 9.0e-5 {
                    pc_bs += p_seg;
                    pc_bn += 1;
                }
            }
            let pp_bld = pp_bs / (pp_bn as f64);
            let pc_bld = pc_bs / (pc_bn as f64);
            eprintln!("[liver_full_lobule {label}] blood Z1={pp_bld:.3} (n={pp_bn}) Z3={pc_bld:.3} (n={pc_bn}) | tissue Z1={pp_tis:.3} (n={pp_n}) Z3={pc_tis:.3} (n={pc_n})");
            assert!(pp_bld >= 60.0 && pp_bld <= 65.5, "{label} Zone 1 blood PO2 {pp_bld:.3} outside 60-65.5");
            assert!(pc_bld >= 28.0 && pc_bld <= 40.0, "{label} Zone 3 blood PO2 {pc_bld:.3} outside 28-40");
            assert!(pp_tis < pp_bld && pc_tis < pc_bld, "{label} tissue PO2 must sit below sinusoidal blood PO2");
        }
    }

    #[test]
    fn ischaemia_increases_hypoxic_fraction_monotonically() {
        let p100 = MicroParams::liver_male();
        let spec = NetworkSpec::liver_sinusoids();
        let mut pts = Vec::new();
        for ix in 0..10 {
            for iy in 0..8 {
                for iz in 0..4 {
                    pts.push([6.0e-5 + ix as f64 * 4.0e-5, 2.0e-5 + iy as f64 * 3.5e-5, 2.0e-5 + iz as f64 * 3.0e-5]);
                }
            }
        }
        let mut fracs = Vec::new();
        let mut means = Vec::new();
        for &scale in &[1.0, 0.25, 0.10] {
            let ps = p100.with_flow_scale(scale);
            let field = BackgroundField::hex_lobule_liver(&ps, 8.66e-4, 4.0e-5, 3.0e-5, 4.5e-5, [0.0, 0.0, 1.0]);
            let g = build_network_box(&spec, [0.0, 0.0, 0.0], [4.6e-4, 3.0e-4, 1.44e-4], &field);
            let fl = solve_flow(&g, &ps);
            let po2 = tissue_po2(&g, &fl, &pts, &ps);
            means.push(po2.iter().sum::<f64>() / (po2.len() as f64));
            fracs.push(hypoxic_fraction(&po2, ps.hypoxia_threshold_mmhg));
        }
        eprintln!("[ischaemia liver_male] flow 100%/25%/10% -> mean_PO2={:?}, frac(<10mmHg)={:?}", means, fracs);
        assert!(fracs[0] < 0.05, "baseline liver should not be hypoxic: {:.3}", fracs[0]);
        assert!(means[1] < means[0] - 10.0, "25% flow must substantially lower tissue PO2: {:?}", means);
        assert!(fracs[2] >= fracs[1] && fracs[2] > 0.3, "10% flow should cause major hypoxia: {:?}", fracs);
    }

    #[test]
    fn microcirc_json_parses_all_organs_and_subjects() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../data/routes/tissue/microcirc.json");
        let txt = std::fs::read_to_string(&path).expect("read microcirc.json");
        let v: Value = serde_json::from_str(&txt).expect("parse microcirc.json");
        for organ in ["liver_sinusoids", "kidney_cortex"] {
            for subj in ["male_ref", "female_ref"] {
                let p = MicroParams::from_microcirc_json(&v, organ, subj).expect("load params");
                assert!(p.hd_sys > 0.3 && p.hd_sys < 0.5);
                assert!(p.p_in_pa > 0.0 && p.vo2_per_vol > 0.0 && p.bed_flow_per_vol > 0.0);
            }
        }
    }

    #[test]
    fn benchmark_2000_cells_500_segs() {
        let p = MicroParams::kidney_male();
        let spec = NetworkSpec::kidney_cortex();
        let field = BackgroundField::linear_kidney(&p, 3.5e-4);
        // Box sized to yield ~550 segments (typical L4 tile + halo) and 2,000 cells
        let g = build_network_box(&spec, [0.0, 0.0, 0.0], [2.0e-4, 2.0e-4, 1.6e-4], &field);
        let mut pts = Vec::with_capacity(2000);
        for ix in 0..16 {
            for iy in 0..16 {
                for iz in 0..8 {
                    if pts.len() < 2000 {
                        pts.push([1.0e-5 + ix as f64 * 1.1e-5, 1.0e-5 + iy as f64 * 1.1e-5, 1.0e-5 + iz as f64 * 1.8e-5]);
                    }
                }
            }
        }
        // Warm up once, then average over 5 runs for reliable timing
        let flows = solve_flow(&g, &p);
        let _ = tissue_po2(&g, &flows, &pts, &p);
        let reps = 5;
        let t0 = Instant::now();
        let mut fl_last = Vec::new();
        for _ in 0..reps {
            fl_last = solve_flow(&g, &p);
        }
        let t1 = Instant::now();
        let mut po2 = Vec::new();
        for _ in 0..reps {
            po2 = tissue_po2(&g, &fl_last, &pts, &p);
        }
        let t2 = Instant::now();
        assert_eq!(po2.len(), 2000);
        let flow_ms = (t1 - t0).as_secs_f64() * 1e3 / (reps as f64);
        let o2_ms = (t2 - t1).as_secs_f64() * 1e3 / (reps as f64);
        eprintln!(
            "[bench] nodes={} segs={} cells={} | solve_flow={:.2} ms | tissue_po2={:.2} ms | total={:.2} ms",
            g.nodes.len(),
            g.segs.len(),
            pts.len(),
            flow_ms,
            o2_ms,
            flow_ms + o2_ms
        );
    }
}
