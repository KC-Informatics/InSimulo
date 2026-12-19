//! L1-to-L4 tissue-scale microvascular drug transport (pure Rust, no viewer/WASM bindings).
//!
//! Reuses the procedural capillary bed graph [`BedGraph`] and solved segment flows [`SegFlow`]
//! from [`crate::gen::microflow`] to compute capillary plasma concentration, blood concentration,
//! and per-cell tissue concentration at any post-dose time `t_s`:
//!
//!   * Whole-body L1 PK inlet plasma driver [`PkInput`] (multi-exponential sum supporting
//!     1-compartment IV bolus, 2-compartment IV bolus, 1-compartment oral, and IV infusion);
//!   * Exact Renkin–Crone capillary-wall permeability-surface (`PS`) exchange coupled in series
//!     with intracellular metabolic (hepatic) or secretory (renal peritubular) clearance (`CLint`),
//!     differentiating discontinuous fenestrated liver sinusoids from diaphragmed fenestrated
//!     renal peritubular capillaries;
//!   * Plasma protein binding (`fu_p`), blood-to-plasma partitioning (`R_b`), fast vs slow RBC
//!     equilibration, upstream glomerular filtration fraction (`FF`), and tissue partition (`Kp`);
//!   * Kahn topological DAG advection along directed capillary flows with exact tile-consistent
//!     macro boundary attenuation (`HexLobule` cumulative area CDF / linear gradient);
//!   * Closed-form analytical exponential convolution for per-cell tissue concentration at any
//!     time `t_s` (zero time-stepping loop, `< 2 ms` native per tile, `< 0.1 ms` per time frame
//!     when using [`DrugTileCache`]).

use crate::gen::microflow::{apparent_viscosity, solve_flow, BedGraph, MicroParams, Seg, SegFlow};
use serde_json::Value;
use std::collections::{HashMap, VecDeque};
use std::f64::consts::PI;

/// One exponential term `amp_mg_l * exp(-rate_s_inv * t_s)` in a multi-exponential PK curve.
#[derive(Clone, Copy, Debug)]
pub struct ExpTerm {
    pub amp_mg_l: f64,
    pub rate_s_inv: f64,
}

/// Whole-body L1 plasma concentration time course `C_p,in(t) = sum_k A_k * exp(-lambda_k * t)` (mg/L).
#[derive(Clone, Debug)]
pub struct PkInput {
    pub terms: Vec<ExpTerm>,
}

impl PkInput {
    /// 1-compartment IV bolus: `C_p(t) = (D / V_d) * exp(-(CL_p / V_d) * t)`.
    /// Exact match to `sim/pk/models.py::one_compartment_iv_metrics`.
    pub fn iv_bolus_1comp(dose_mg: f64, vd_l: f64, cl_p_l_s: f64) -> Self {
        let vd = vd_l.max(1e-9);
        let ke = (cl_p_l_s / vd).max(0.0);
        Self {
            terms: vec![ExpTerm {
                amp_mg_l: dose_mg / vd,
                rate_s_inv: ke,
            }],
        }
    }

    /// 2-compartment IV bolus: `C_p(t) = A_alpha * exp(-alpha * t) + A_beta * exp(-beta * t)`.
    pub fn iv_bolus_2comp(a_alpha_mg_l: f64, alpha_s_inv: f64, a_beta_mg_l: f64, beta_s_inv: f64) -> Self {
        Self {
            terms: vec![
                ExpTerm { amp_mg_l: a_alpha_mg_l, rate_s_inv: alpha_s_inv.max(0.0) },
                ExpTerm { amp_mg_l: a_beta_mg_l, rate_s_inv: beta_s_inv.max(0.0) },
            ],
        }
    }

    /// 1-compartment oral Bateman function:
    /// `C_p(t) = (F * D * k_a / (V_d * (k_a - k_e))) * (exp(-k_e * t) - exp(-k_a * t))`.
    pub fn oral_1comp(dose_mg: f64, f_bioavail: f64, ka_s_inv: f64, vd_l: f64, cl_p_l_s: f64) -> Self {
        let vd = vd_l.max(1e-9);
        let ke = (cl_p_l_s / vd).max(1e-12);
        let ka = if (ka_s_inv - ke).abs() < 1e-9 {
            ke + 1e-6
        } else {
            ka_s_inv.max(1e-12)
        };
        let amp = (f_bioavail * dose_mg * ka) / (vd * (ka - ke));
        Self {
            terms: vec![
                ExpTerm { amp_mg_l: amp, rate_s_inv: ke },
                ExpTerm { amp_mg_l: -amp, rate_s_inv: ka },
            ],
        }
    }

    /// Constant-rate IV infusion (`rate_mg_s` mg/s) into 1-compartment body:
    /// `C_p(t) = (R_0 / CL_p) * (1 - exp(-k_e * t))`.
    pub fn iv_infusion_1comp(rate_mg_s: f64, vd_l: f64, cl_p_l_s: f64) -> Self {
        let cl = cl_p_l_s.max(1e-12);
        let ke = cl / vd_l.max(1e-9);
        let css = rate_mg_s / cl;
        Self {
            terms: vec![
                ExpTerm { amp_mg_l: css, rate_s_inv: 0.0 },
                ExpTerm { amp_mg_l: -css, rate_s_inv: ke },
            ],
        }
    }

    /// Plasma concentration `C_p,in(t)` (mg/L) at time `t_s >= 0`.
    #[inline]
    pub fn plasma_conc_at(&self, t_s: f64) -> f64 {
        if t_s < 0.0 {
            return 0.0;
        }
        let mut s = 0.0;
        for term in &self.terms {
            s += term.amp_mg_l * (-term.rate_s_inv * t_s).exp();
        }
        s.max(0.0)
    }

    /// Exact analytical convolution `integral_0^t exp(-k_tot * (t - tau)) * C_p,in(tau) dtau` (mg*s/L).
    #[inline]
    pub fn convolve_exp(&self, k_tot: f64, t_s: f64) -> f64 {
        if t_s <= 0.0 {
            return 0.0;
        }
        let mut acc = 0.0;
        for term in &self.terms {
            let lam = term.rate_s_inv;
            let diff = k_tot - lam;
            let phi = if diff.abs() > 1e-10 {
                ((-lam * t_s).exp() - (-k_tot * t_s).exp()) / diff
            } else {
                t_s * (-lam * t_s).exp()
            };
            acc += term.amp_mg_l * phi;
        }
        acc.max(0.0)
    }

    /// Analytical AUC from `0` to `infinity` (mg*s/L) when all terms have `rate_s_inv > 0`.
    pub fn auc_inf_mg_s_l(&self) -> f64 {
        self.terms
            .iter()
            .filter(|t| t.rate_s_inv > 0.0)
            .map(|t| t.amp_mg_l / t.rate_s_inv)
            .sum::<f64>()
            .max(0.0)
    }
}

/// Parameters governing microvascular drug transport, wall permeability, partitioning, and clearance.
#[derive(Clone, Debug)]
pub struct DrugParams {
    /// Unbound fraction in plasma `f_{u,p}` in `(0, 1]`.
    pub fu_p: f64,
    /// Blood-to-plasma concentration ratio `R_b = C_b / C_p`.
    pub r_b: f64,
    /// True if RBC-plasma equilibration is rapid within capillary transit (~1-3 s; e.g. propranolol);
    /// false if drug is plasma-restricted on the capillary transit timescale (e.g. metformin, iohexol).
    pub rbc_fast_equilibration: bool,
    /// Equilibrium tissue-to-plasma partition coefficient `K_p = C_{tis,eq} / C_p`.
    pub kp: f64,
    /// Capillary-to-tissue permeability-surface area product per unit tissue volume `PS_V` (s^-1, unbound).
    pub ps_per_vol: f64,
    /// Unbound intracellular metabolic (liver) or apical secretory (kidney) intrinsic clearance per
    /// unit tissue volume `CL_{int,V}` (s^-1).
    pub clint_per_vol: f64,
    /// Small-molecule effective diffusivity in tissue `D_eff` (m^2/s; ~2e-10).
    pub tissue_diffusivity: f64,
    /// Upstream glomerular filtration fraction `FF = GFR / Q_{R,p}` (`0.0` for liver; ~0.19-0.22 kidney).
    pub filtration_fraction: f64,
    /// True if compound undergoes glomerular filtration (used for whole-kidney extraction `E_R`).
    pub glomerular_filtration_active: bool,
    /// Fraction of renal blood flow perfusing the cortical peritubular bed (`1.0` liver, `0.90` kidney).
    pub cortex_flow_fraction: f64,
    /// Include early-time capacitive tissue-loading wall extraction `PS_V^2/(PS_V+CLint_V) * exp(-k_tot*t)`.
    pub transient_wall_loading: bool,
    /// Whole-body L1 plasma concentration curve at the organ capillary inlet.
    pub pk_input: PkInput,
}

impl DrugParams {
    /// Unbound fraction in whole blood `f_{u,b} = f_{u,p} / R_b`.
    #[inline]
    pub fn fu_b(&self) -> f64 {
        self.fu_p / self.r_b.max(1e-9)
    }

    /// Cellular influx rate constant `k_in = f_{u,p} * PS_V` (s^-1).
    #[inline]
    pub fn k_in(&self) -> f64 {
        self.fu_p * self.ps_per_vol
    }

    /// Cellular efflux + elimination rate constant `k_tot = f_{u,p} * (PS_V + CLint_V) / K_p` (s^-1).
    #[inline]
    pub fn k_tot(&self) -> f64 {
        self.fu_p * (self.ps_per_vol + self.clint_per_vol) / self.kp.max(1e-9)
    }

    /// Intracellular elimination rate constant `k_elim = f_{u,p} * CLint_V / K_p` (s^-1).
    #[inline]
    pub fn k_elim(&self) -> f64 {
        self.fu_p * self.clint_per_vol / self.kp.max(1e-9)
    }

    /// Steady-state extended-clearance effective unbound clearance per tissue volume (s^-1):
    /// `CL_{eff,u,V,ss} = (PS_V * CLint_V) / (PS_V + CLint_V)`.
    #[inline]
    pub fn cl_eff_u_ss(&self) -> f64 {
        let denom = self.ps_per_vol + self.clint_per_vol;
        if denom <= 1e-18 || self.ps_per_vol <= 0.0 || self.clint_per_vol <= 0.0 {
            return 0.0;
        }
        (self.ps_per_vol * self.clint_per_vol) / denom
    }

    /// Time-dependent effective unbound clearance per tissue volume `CL_{eff,u,V}(t)` (s^-1).
    /// Relaxes from `PS_V` at `t = 0` (empty tissue sink) to `CL_{eff,u,V,ss}` on timescale `1 / k_tot`.
    #[inline]
    pub fn cl_eff_u_at(&self, t_s: f64) -> f64 {
        let ss = self.cl_eff_u_ss();
        if !self.transient_wall_loading || self.ps_per_vol <= 0.0 {
            return ss;
        }
        let kt = self.k_tot();
        let decay = if t_s <= 0.0 {
            1.0
        } else if kt * t_s > 40.0 {
            0.0
        } else {
            (-kt * t_s).exp()
        };
        let denom = (self.ps_per_vol + self.clint_per_vol).max(1e-18);
        ss + (self.ps_per_vol * self.ps_per_vol / denom) * decay
    }

    /// Macro carrier perfusion per unit tissue volume `q_{car,V}` (s^-1).
    #[inline]
    pub fn macro_carrier_qv(&self, mp: &MicroParams) -> f64 {
        let qv = (mp.bed_flow_per_vol * mp.flow_scale).max(1e-12);
        if self.rbc_fast_equilibration {
            qv * self.r_b.max(1e-9)
        } else {
            qv * (1.0 - mp.hd_sys).max(0.05) * (1.0 - self.filtration_fraction).max(0.05)
        }
    }

    /// Theoretical parallel-tube steady-state capillary bed extraction `1 - exp(-fu_p * CL_eff_ss / q_car_V)`.
    pub fn parallel_tube_bed_extraction(&self, mp: &MicroParams) -> f64 {
        let rate = self.fu_p * self.cl_eff_u_ss();
        if rate <= 0.0 {
            return 0.0;
        }
        1.0 - (-rate / self.macro_carrier_qv(mp)).exp()
    }

    /// Theoretical well-stirred steady-state capillary bed extraction `(fu_p * CL_eff_ss) / (q_car_V + fu_p * CL_eff_ss)`.
    pub fn well_stirred_bed_extraction(&self, mp: &MicroParams) -> f64 {
        let rate = self.fu_p * self.cl_eff_u_ss();
        if rate <= 0.0 {
            return 0.0;
        }
        let q_car = self.macro_carrier_qv(mp);
        rate / (q_car + rate)
    }

    /// Whole-organ extraction ratio from capillary bed extraction:
    ///   * Liver: `E_H = E_bed`
    ///   * Kidney: `E_R = f_{u,p} * FF + (1 - FF) * cortex_flow_fraction * E_ptc`
    #[inline]
    pub fn organ_total_extraction(&self, bed_extraction: f64) -> f64 {
        let e_bed = bed_extraction.clamp(0.0, 1.0);
        if self.glomerular_filtration_active {
            let ff = self.filtration_fraction.clamp(0.0, 0.95);
            (self.fu_p * ff + (1.0 - ff) * self.cortex_flow_fraction * e_bed).clamp(0.0, 1.0)
        } else {
            e_bed
        }
    }

    /// Construct [`DrugParams`] from parsed `data/routes/pk/drug_transport.json`.
    ///
    /// * `compound`: `"propranolol"`, `"metformin"`, or `"iohexol"`
    /// * `organ`: `"liver_sinusoids"` (or `"liver"`) or `"kidney_cortex"` (or `"kidney"`)
    /// * `subject`: `"male_ref"` or `"female_ref"`
    /// * `use_ivive`: when `true` for propranolol, uses uncalibrated hepatocyte IVIVE `CLint,u`
    ///   instead of the Lombardo-derived in-vivo `CLint,u`.
    pub fn from_json(
        root: &Value,
        compound: &str,
        organ: &str,
        subject: &str,
        use_ivive: bool,
    ) -> Result<Self, String> {
        let s = root
            .get("subjects")
            .and_then(|x| x.get(subject))
            .ok_or_else(|| format!("missing subject {subject}"))?;
        let c = root
            .get("compounds")
            .and_then(|x| x.get(compound))
            .ok_or_else(|| format!("missing compound {compound}"))?;
        let org_key = match organ {
            "liver_sinusoids" | "liver" => "liver",
            "kidney_cortex" | "kidney" => "kidney",
            other => return Err(format!("unsupported organ {other}")),
        };
        let barrier_key = if org_key == "liver" {
            "liver_sinusoids"
        } else {
            "kidney_cortex"
        };
        let b = root
            .get("organ_barriers")
            .and_then(|x| x.get(barrier_key))
            .ok_or_else(|| format!("missing organ_barriers.{barrier_key}"))?;
        let co = c
            .get(org_key)
            .ok_or_else(|| format!("missing {compound}.{org_key}"))?;

        let num = |v: &Value, k: &str| -> Result<f64, String> {
            v.get(k)
                .and_then(|x| x.get("value").or(Some(x)))
                .and_then(|x| x.as_f64())
                .ok_or_else(|| format!("missing numeric field {k}"))
        };
        let flag = |v: &Value, k: &str| -> Result<bool, String> {
            v.get(k)
                .and_then(|x| x.get("value").or(Some(x)))
                .and_then(|x| x.as_bool())
                .ok_or_else(|| format!("missing bool field {k}"))
        };

        let bw_kg = num(s, "body_weight_kg")?;
        let hct = num(s, "haematocrit")?;
        let m_liv = num(s, "liver_mass_g")?;
        let v_liv = num(s, "liver_volume_mL")?;
        let qh_ml_min = num(s, "liver_blood_flow_mL_min")?;
        let m_kid = num(s, "kidney_mass_g")?;
        let v_ctx = num(s, "kidney_cortex_volume_mL")?;
        let qr_p_ml_min = num(s, "kidney_plasma_flow_mL_min")?;
        let ctx_frac = num(s, "kidney_cortex_flow_fraction")?;
        let gfr = num(s, "gfr_mL_min")?;
        let ff_kid = num(s, "filtration_fraction")?;

        let dose_mg = num(c, "reference_iv_dose_mg")?;
        let fu_p = num(c, "fu_p")?;
        let rbc_fast = flag(c, "rbc_fast_equilibration")?;
        let r_b = if compound == "iohexol" {
            1.0 - hct
        } else {
            num(c, "r_b")?
        };
        let vdss_l_kg = num(c, "vdss_L_kg")?;
        let vd_l = vdss_l_kg * bw_kg;

        // Whole-body clearance from BOTH organs (so PkInput matches whole-body L1 PK regardless of which organ tile we inspect!)
        let clint_liv_per_g = if use_ivive && c.get("clint_u_liver_ivive_mL_min_per_g").is_some() {
            num(c, "clint_u_liver_ivive_mL_min_per_g")?
        } else {
            num(c, "clint_u_liver_invivo_mL_min_per_g")?
        };
        let clint_liv_v = (clint_liv_per_g * m_liv / 60.0) / v_liv;
        let ps_liv_v = num(c.get("liver").ok_or("missing liver")?, "ps_per_vol_s_inv")?;
        let cl_eff_liv_v = if clint_liv_v > 0.0 && ps_liv_v > 0.0 {
            (ps_liv_v * clint_liv_v) / (ps_liv_v + clint_liv_v)
        } else {
            0.0
        };
        let qv_liv = num(s, "liver_bed_flow_per_vol_s_inv")?;
        let q_car_liv = if rbc_fast { qv_liv * r_b } else { qv_liv * (1.0 - hct) };
        let e_h = if cl_eff_liv_v > 0.0 {
            1.0 - (-fu_p * cl_eff_liv_v / q_car_liv).exp()
        } else {
            0.0
        };
        let cl_h_p_ml_min = if rbc_fast {
            qh_ml_min * e_h * r_b
        } else {
            qh_ml_min * (1.0 - hct) * e_h
        };

        let c_kid = c.get("kidney").ok_or("missing kidney")?;
        let clint_sec_per_g = num(c_kid, "clint_sec_u_mL_min_per_g_kidney")?;
        let clint_kid_v = (clint_sec_per_g * m_kid / 60.0) / v_ctx;
        let ps_kid_v = num(c_kid, "ps_per_vol_s_inv")?;
        let cl_eff_kid_v = if clint_kid_v > 0.0 && ps_kid_v > 0.0 {
            (ps_kid_v * clint_kid_v) / (ps_kid_v + clint_kid_v)
        } else {
            0.0
        };
        let qv_kid = num(s, "kidney_cortex_bed_flow_per_vol_s_inv")?;
        let q_car_kid = if rbc_fast {
            qv_kid * r_b
        } else {
            qv_kid * (1.0 - hct) * (1.0 - ff_kid)
        };
        let e_ptc = if cl_eff_kid_v > 0.0 {
            1.0 - (-fu_p * cl_eff_kid_v / q_car_kid).exp()
        } else {
            0.0
        };
        let gfr_active = flag(c_kid, "glomerular_filtration_active")?;
        let q_ptc_p_ctx = ctx_frac * (qr_p_ml_min - gfr).max(0.0);
        let cl_r_p_ml_min = (if gfr_active { fu_p * gfr } else { 0.0 }) + q_ptc_p_ctx * e_ptc;

        let cl_tot_p_l_s = (cl_h_p_ml_min + cl_r_p_ml_min) / 60_000.0;
        let pk_input = PkInput::iv_bolus_1comp(dose_mg, vd_l, cl_tot_p_l_s);

        let (clint_v, ff, gf_act, c_frac) = if org_key == "liver" {
            (clint_liv_v, 0.0, false, 1.0)
        } else {
            (clint_kid_v, ff_kid, gfr_active, ctx_frac)
        };

        Ok(Self {
            fu_p,
            r_b,
            rbc_fast_equilibration: rbc_fast,
            kp: num(co, "kp")?,
            ps_per_vol: num(co, "ps_per_vol_s_inv")?,
            clint_per_vol: clint_v,
            tissue_diffusivity: num(b, "tissue_diffusivity_m2_s")?,
            filtration_fraction: ff,
            glomerular_filtration_active: gf_act,
            cortex_flow_fraction: c_frac,
            transient_wall_loading: true,
            pk_input,
        })
    }

    /// Built-in preset: Propranolol (clinical in-vivo CLint,u), liver sinusoids, male_ref (10 mg IV bolus).
    pub fn propranolol_liver_male() -> Self {
        let clint_v: f64 = (7.0613 * 1800.0 / 60.0) / (1800.0 / 1.05);
        let ps_v: f64 = 2.0;
        let cl_eff: f64 = (ps_v * clint_v) / (ps_v + clint_v);
        let e_h = 1.0 - (-(0.13_f64 / 0.867) * cl_eff / 0.012878).exp();
        let cl_p_l_s = (1324.56 * e_h * 0.867) / 60_000.0;
        Self {
            fu_p: 0.13,
            r_b: 0.867,
            rbc_fast_equilibration: true,
            kp: 8.5,
            ps_per_vol: ps_v,
            clint_per_vol: clint_v,
            tissue_diffusivity: 2.0e-10,
            filtration_fraction: 0.0,
            glomerular_filtration_active: false,
            cortex_flow_fraction: 1.0,
            transient_wall_loading: true,
            pk_input: PkInput::iv_bolus_1comp(10.0, 3.1 * 73.0, cl_p_l_s),
        }
    }

    /// Built-in preset: Propranolol (clinical in-vivo CLint,u), liver sinusoids, female_ref (10 mg IV bolus).
    pub fn propranolol_liver_female() -> Self {
        let clint_v: f64 = (7.0613 * 1400.0 / 60.0) / (1400.0 / 1.05);
        let ps_v: f64 = 2.0;
        let cl_eff: f64 = (ps_v * clint_v) / (ps_v + clint_v);
        let e_h = 1.0 - (-(0.13_f64 / 0.867) * cl_eff / 0.013843).exp();
        let cl_p_l_s = (1107.48 * e_h * 0.867) / 60_000.0;
        Self {
            fu_p: 0.13,
            r_b: 0.867,
            rbc_fast_equilibration: true,
            kp: 8.5,
            ps_per_vol: ps_v,
            clint_per_vol: clint_v,
            tissue_diffusivity: 2.0e-10,
            filtration_fraction: 0.0,
            glomerular_filtration_active: false,
            cortex_flow_fraction: 1.0,
            transient_wall_loading: true,
            pk_input: PkInput::iv_bolus_1comp(10.0, 3.1 * 60.0, cl_p_l_s),
        }
    }

    /// Built-in preset: Metformin, kidney cortex peritubular capillaries, male_ref (500 mg IV bolus).
    pub fn metformin_kidney_male() -> Self {
        let clint_v: f64 = (2.4875 * 310.0 / 60.0) / (0.70 * 310.0 / 1.05);
        let ps_v: f64 = 0.18;
        let cl_eff: f64 = (ps_v * clint_v) / (ps_v + clint_v);
        let ff: f64 = 115.0 / 591.90;
        let q_car: f64 = 0.07537 * (1.0 - 0.43) * (1.0 - ff);
        let e_ptc = 1.0 - (-cl_eff / q_car).exp();
        let cl_r_l_s = (115.0 + 0.90 * (591.90 - 115.0) * e_ptc) / 60_000.0;
        Self {
            fu_p: 1.0,
            r_b: 1.04,
            rbc_fast_equilibration: false,
            kp: 4.5,
            ps_per_vol: ps_v,
            clint_per_vol: clint_v,
            tissue_diffusivity: 2.0e-10,
            filtration_fraction: ff,
            glomerular_filtration_active: true,
            cortex_flow_fraction: 0.90,
            transient_wall_loading: true,
            pk_input: PkInput::iv_bolus_1comp(500.0, 0.64 * 73.0, cl_r_l_s),
        }
    }

    /// Built-in preset: Metformin, kidney cortex peritubular capillaries, female_ref (500 mg IV bolus).
    pub fn metformin_kidney_female() -> Self {
        let clint_v: f64 = (2.4875 * 275.0 / 60.0) / (0.70 * 275.0 / 1.05);
        let ps_v: f64 = 0.18;
        let cl_eff: f64 = (ps_v * clint_v) / (ps_v + clint_v);
        let gfr: f64 = 115.0 * 275.0 / 310.0;
        let ff: f64 = gfr / 461.65;
        let q_car: f64 = 0.06092 * (1.0 - 0.38) * (1.0 - ff);
        let e_ptc = 1.0 - (-cl_eff / q_car).exp();
        let cl_r_l_s = (gfr + 0.90 * (461.65 - gfr) * e_ptc) / 60_000.0;
        Self {
            fu_p: 1.0,
            r_b: 1.04,
            rbc_fast_equilibration: false,
            kp: 4.5,
            ps_per_vol: ps_v,
            clint_per_vol: clint_v,
            tissue_diffusivity: 2.0e-10,
            filtration_fraction: ff,
            glomerular_filtration_active: true,
            cortex_flow_fraction: 0.90,
            transient_wall_loading: true,
            pk_input: PkInput::iv_bolus_1comp(500.0, 0.64 * 60.0, cl_r_l_s),
        }
    }
}

/// Drug concentration state across a capillary bed and its surrounding tissue cells at time `t_s`.
#[derive(Clone, Debug)]
pub struct DrugState {
    pub time_s: f64,
    /// Systemic / organ-inlet plasma concentration `C_{p,in}(t)` (mg/L).
    pub inlet_c_plasma: f64,
    /// Per-node capillary plasma concentration (mg/L).
    pub node_c_plasma: Vec<f64>,
    /// Per-segment logarithmic-mean capillary plasma concentration (mg/L).
    pub seg_c_plasma: Vec<f64>,
    /// Per-segment outlet capillary plasma concentration (mg/L).
    pub seg_c_plasma_out: Vec<f64>,
    /// Per-segment whole-blood drug concentration (mg/L).
    pub seg_c_blood: Vec<f64>,
    /// Per-cell total tissue drug concentration at each point in `pts` (mg/L tissue).
    pub cell_c_tissue: Vec<f64>,
    /// Solved L4 capillary bed extraction `1 - alpha_out_mean / alpha_in_mean` in `[0, 1]`.
    pub bed_extraction: f64,
    /// Whole-organ extraction ratio (equals `bed_extraction` for liver; includes upstream GFR for kidney).
    pub organ_extraction: f64,
}

// =================================================================================================
// Precomputed Tile Cache for Ultra-Fast (< 0.1 ms) Viewer Time-Scrubbing
// =================================================================================================

/// Precomputed spatial topology & steady-state attenuation for one `(BedGraph, flows, pts)` tile.
///
/// Build once per tile with [`prepare_drug_tile`], then call [`DrugTileCache::eval_at_time`]
/// for any post-dose time `t_s` during animation/scrubbing (`< 0.1 ms` per frame).
#[derive(Clone, Debug)]
pub struct DrugTileCache {
    n_nodes: usize,
    n_segs: usize,
    n_pts: usize,
    radial_lobule: bool,
    q_car_v_macro: f64,
    topo: Vec<usize>,
    in_adj: Vec<Vec<(usize, usize)>>,
    out_adj: Vec<Vec<(usize, usize)>>,
    fixed_u: HashMap<usize, f64>,
    seg_q_car: Vec<f64>,
    seg_v_tis_eff: Vec<f64>,
    seg_blood_factor: Vec<f64>,
    // Steady-state spatial attenuation factors (alpha_node, alpha_seg_mid, alpha_seg_out)
    node_alpha_ss: Vec<f64>,
    seg_alpha_mid_ss: Vec<f64>,
    seg_alpha_out_ss: Vec<f64>,
    bed_extraction_ss: f64,
    // Per-cell steady-state capillary supply attenuation * radial diffusion factor
    cell_alpha_rad: Vec<f64>,
}

/// Exact cumulative tissue volume fraction `f(u) in [0, 1]` from inlet (`u = 1 -> f = 0`) to
/// outlet (`u = 0 -> f = 1`), matching `microflow::lookup_macro_c` identically.
#[inline]
fn macro_vol_frac(u: f64, radial_lobule: bool) -> f64 {
    let u = u.clamp(0.0, 1.0);
    if radial_lobule {
        const HEX_CDF: [f64; 11] = [1.000, 0.986, 0.970, 0.944, 0.906, 0.839, 0.727, 0.536, 0.191, 0.061, 0.000];
        let s = u * 10.0;
        let i = (s.floor() as usize).min(9);
        let t = s - (i as f64);
        HEX_CDF[i] * (1.0 - t) + HEX_CDF[i + 1] * t
    } else {
        1.0 - u
    }
}

/// Exact log-mean factor `(1 - exp(-x)) / x` for Renkin–Crone exponential segment decay.
#[inline]
fn exp_log_mean_factor(x: f64) -> f64 {
    if x < 1e-5 {
        1.0 - 0.5 * x + (x * x) / 6.0 - (x * x * x) / 24.0
    } else {
        (1.0 - (-x).exp()) / x
    }
}

/// Run one Kahn DAG sweep for dimensionless capillary plasma attenuation `alpha(x) = C_p(x) / C_{p,in}`.
fn sweep_dag_alpha(
    n_nodes: usize,
    n_segs: usize,
    radial_lobule: bool,
    q_car_v_macro: f64,
    topo: &[usize],
    in_adj: &[Vec<(usize, usize)>],
    out_adj: &[Vec<(usize, usize)>],
    fixed_u: &HashMap<usize, f64>,
    seg_q_car: &[f64],
    seg_v_tis_eff: &[f64],
    fu_cl_eff_v: f64,
) -> (Vec<f64>, Vec<f64>, Vec<f64>, f64) {
    let mut node_alpha = vec![0.0; n_nodes];
    let mut seg_alpha_mid = vec![0.0; n_segs];
    let mut seg_alpha_out = vec![0.0; n_segs];

    let macro_rate = (fu_cl_eff_v / q_car_v_macro.max(1e-12)).max(0.0);

    let mut q_in_fixed_sum = 0.0;
    let mut q_in_fixed_alpha = 0.0;
    let mut q_out_fixed_sum = 0.0;
    let mut q_out_fixed_alpha = 0.0;
    let mut q_out_pole_sum = 0.0;
    let mut q_out_pole_alpha = 0.0;

    for &u in topo {
        let mut q_in = 0.0;
        let mut qa_in = 0.0;
        for &(_, ei) in &in_adj[u] {
            let qc = seg_q_car[ei];
            q_in += qc;
            qa_in += qc * seg_alpha_out[ei];
        }
        let q_out: f64 = out_adj[u].iter().map(|&(_, ei)| seg_q_car[ei]).sum();

        if let Some(&u_coord) = fixed_u.get(&u) {
            let f_vol = macro_vol_frac(u_coord, radial_lobule);
            let alpha_bg = (-macro_rate * f_vol).exp();
            if q_out > q_in || q_in <= 1e-24 {
                let q_ext = (q_out - q_in).max(0.0);
                if q_ext > 1e-24 {
                    q_in += q_ext;
                    qa_in += q_ext * alpha_bg;
                    q_in_fixed_sum += q_ext;
                    q_in_fixed_alpha += q_ext * alpha_bg;
                } else if q_in <= 1e-24 {
                    node_alpha[u] = alpha_bg;
                }
            }
            if q_in > q_out {
                let q_sink = q_in - q_out;
                if q_sink > 1e-24 && q_in > 1e-24 {
                    let a_sink = qa_in / q_in;
                    q_out_fixed_sum += q_sink;
                    q_out_fixed_alpha += q_sink * a_sink;
                    if u_coord <= 0.05 {
                        q_out_pole_sum += q_sink;
                        q_out_pole_alpha += q_sink * a_sink;
                    }
                }
            }
        }

        if q_in > 1e-24 {
            node_alpha[u] = (qa_in / q_in).clamp(0.0, 1.0);
        }

        let a_u = node_alpha[u];
        for &(_, ei) in &out_adj[u] {
            let qc = seg_q_car[ei];
            if qc <= 1e-30 {
                seg_alpha_mid[ei] = a_u;
                seg_alpha_out[ei] = a_u;
                continue;
            }
            let x = (fu_cl_eff_v * seg_v_tis_eff[ei] / qc).max(0.0);
            let gamma = (-x).exp();
            seg_alpha_out[ei] = a_u * gamma;
            seg_alpha_mid[ei] = a_u * exp_log_mean_factor(x);
        }
    }

    let bed_ext = if q_out_pole_sum > 1e-24 {
        // Bed reaches true organ outlet (central vein u<=0.05 or venule face u<=0.05):
        // every blood parcel entered at alpha = 1.0 (portal/arteriole) or upstream via alpha_bg(u).
        let a_pole = q_out_pole_alpha / q_out_pole_sum;
        (1.0 - a_pole).clamp(0.0, 1.0)
    } else if q_in_fixed_sum > 1e-24 && q_out_fixed_sum > 1e-24 {
        // Interior sub-tile not touching the true organ outlet: local tile fractional extraction.
        let a_in = q_in_fixed_alpha / q_in_fixed_sum;
        let a_out = q_out_fixed_alpha / q_out_fixed_sum;
        if a_in > 1e-12 {
            (1.0 - a_out / a_in).clamp(0.0, 1.0)
        } else {
            0.0
        }
    } else {
        0.0
    };

    (node_alpha, seg_alpha_mid, seg_alpha_out, bed_ext)
}

#[derive(Clone, Copy)]
struct SegGeom {
    ax: f64,
    ay: f64,
    az: f64,
    dx: f64,
    dy: f64,
    dz: f64,
    inv_len2: f64,
    len: f64,
    r2: f64,
    alpha_mid: f64,
}

#[inline]
fn dist_sq_seg(px: f64, py: f64, pz: f64, s: &SegGeom) -> f64 {
    let wx = px - s.ax;
    let wy = py - s.ay;
    let wz = pz - s.az;
    let t = ((wx * s.dx + wy * s.dy + wz * s.dz) * s.inv_len2).clamp(0.0, 1.0);
    let rx = wx - t * s.dx;
    let ry = wy - t * s.dy;
    let rz = wz - t * s.dz;
    rx * rx + ry * ry + rz * rz
}

/// Precompute spatial CSR mapping and steady-state capillary attenuation for one tile.
pub fn prepare_drug_tile(
    g: &BedGraph,
    flows: &[SegFlow],
    pts: &[[f64; 3]],
    mp: &MicroParams,
    dp: &DrugParams,
) -> DrugTileCache {
    let n = g.nodes.len();
    let m = g.segs.len();
    let q_car_v_macro = dp.macro_carrier_qv(mp);

    if n == 0 || m == 0 || flows.len() != m {
        return DrugTileCache {
            n_nodes: n,
            n_segs: m,
            n_pts: pts.len(),
            radial_lobule: mp.radial_lobule_o2,
            q_car_v_macro,
            topo: Vec::new(),
            in_adj: Vec::new(),
            out_adj: Vec::new(),
            fixed_u: HashMap::new(),
            seg_q_car: Vec::new(),
            seg_v_tis_eff: Vec::new(),
            seg_blood_factor: Vec::new(),
            node_alpha_ss: vec![0.0; n],
            seg_alpha_mid_ss: vec![0.0; m],
            seg_alpha_out_ss: vec![0.0; m],
            bed_extraction_ss: 0.0,
            cell_alpha_rad: vec![0.0; pts.len()],
        };
    }

    // 1. Interior box volume, active capillary porosity phi_cap, and Krogh radius R_K (identical to microflow.rs)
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
        ((bmax[0] - bmin[0]).max(0.0))
            * ((bmax[1] - bmin[1]).max(0.0))
            * ((bmax[2] - bmin[2]).max(0.0))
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

    let rk = if mp.krogh_radius_m > 0.0 {
        mp.krogh_radius_m
    } else if v_box > 1e-18 && int_len > 0.0 {
        let lv = int_len / v_box;
        (1.0 / (PI * lv).sqrt()).clamp(8.0e-6, 40.0e-6)
    } else if v_box > 1e-18 && tot_len > 0.0 {
        let lv = tot_len / v_box;
        (1.0 / (PI * lv).sqrt()).clamp(8.0e-6, 40.0e-6)
    } else {
        15.0e-6
    };

    let phi_cap = if mp.capillary_porosity > 0.0 {
        mp.capillary_porosity
    } else if v_box > 1e-18 && active_cap_vol > 0.0 {
        (active_cap_vol / v_box).clamp(0.02, 0.30)
    } else {
        (r_mean / rk).powi(2).clamp(0.02, 0.30)
    };

    // 2. Boundary pressure coordinates u in [0, 1]
    let mut fixed_u: HashMap<usize, f64> = HashMap::with_capacity(g.fixed.len());
    let dp_span = mp.p_in_pa - mp.p_out_pa;
    for &(idx, pres) in &g.fixed {
        let u = if dp_span.abs() > 1e-12 {
            ((pres - mp.p_out_pa) / dp_span).clamp(0.0, 1.0)
        } else {
            1.0
        };
        fixed_u.insert(idx, u);
    }

    // 3. Directed flow DAG and Kahn topological sort
    let mut in_deg = vec![0usize; n];
    let mut out_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    let mut in_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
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

    // 4. Per-segment carrier flow Q_{car,e} and Renkin-Crone surface-flux convective tissue share V_{tis,e}.
    // Using w_e = |Q_e| * r_e * L_e avoids dead-end drug trapping in stagnant transverse cross-links
    // while preserving path-length dispersion, radius jitter, and Pries haematocrit heterogeneity.
    let mut seg_q_car = vec![0.0; m];
    let mut seg_w_raw = vec![0.0; m];
    let mut seg_share = vec![0.0; m];
    let mut seg_blood_factor = vec![0.0; m];
    let one_minus_ff = (1.0 - dp.filtration_fraction).max(0.05);
    let dp_abs = (mp.p_in_pa - mp.p_out_pa).abs();
    let mut w_int_sum = 0.0;
    let mut qdu_int_sum = 0.0;

    for (ei, s) in g.segs.iter().enumerate() {
        let qa = flows[ei].q_m3_s.abs();
        let hd_e = flows[ei].hd.clamp(0.0, 0.85);
        let car_fac = if dp.rbc_fast_equilibration {
            dp.r_b.max(1e-9)
        } else {
            (1.0 - hd_e).max(0.05) * one_minus_ff
        };
        seg_q_car[ei] = qa * car_fac;
        seg_blood_factor[ei] = if dp.rbc_fast_equilibration {
            dp.r_b
        } else if (dp.r_b - (1.0 - mp.hd_sys)).abs() < 0.03 {
            1.0 - hd_e
        } else {
            dp.r_b
        };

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
        seg_share[ei] = in_share;
        let w = qa * s.r * s.len;
        seg_w_raw[ei] = w;
        w_int_sum += w * in_share;

        if !mp.radial_lobule_o2 && dp_abs > 1e-12 && v_box > 1e-18 {
            let mu = apparent_viscosity(hd_e, 2.0 * s.r * 1e6, mp);
            let d_p_seg = qa * (8.0 * mu * s.len) / (PI * s.r.powi(4)).max(1e-36);
            let du = (d_p_seg / dp_abs).min(1.0);
            qdu_int_sum += seg_q_car[ei] * du * in_share;
        }
    }

    let mut seg_v_tis_eff = vec![0.0; m];
    if v_box > 1e-18 && w_int_sum > 1e-36 {
        // For linear beds, reconcile synthetic lattice Darcy conductance to exact L1 perfusion via
        // the divergence-theorem invariant q_{car,V,lat} = (1/V_box) * sum(Q_{car,e} * du_e * share_e).
        let l1_scale = if !mp.radial_lobule_o2 && qdu_int_sum > 1e-30 && q_car_v_macro > 1e-12 {
            ((qdu_int_sum / v_box) / q_car_v_macro).clamp(0.5, 2.0)
        } else {
            1.0
        };
        let v_eff_tot = v_box * l1_scale;
        for ei in 0..m {
            seg_v_tis_eff[ei] = v_eff_tot * (seg_w_raw[ei] / w_int_sum);
        }
    } else {
        // Degenerate 1D single-tube geometry: exact cylindrical tissue territory pi*r^2*L / phi_cap
        for (ei, s) in g.segs.iter().enumerate() {
            seg_v_tis_eff[ei] = (PI * s.r * s.r * s.len) / phi_cap.max(1e-6);
        }
    }

    // 5. Solve steady-state spatial attenuation along the DAG
    let fu_cl_eff_ss = dp.fu_p * dp.cl_eff_u_ss();
    let (node_alpha_ss, seg_alpha_mid_ss, seg_alpha_out_ss, bed_extraction_ss) = sweep_dag_alpha(
        n,
        m,
        mp.radial_lobule_o2,
        q_car_v_macro,
        &topo,
        &in_adj,
        &out_adj,
        &fixed_u,
        &seg_q_car,
        &seg_v_tis_eff,
        fu_cl_eff_ss,
    );

    // 6. Flat midpoint CSR 3D spatial grid for fast capillary-to-cell mapping (< 1 ms for 2,000 cells)
    let mut seg_geom = Vec::with_capacity(m);
    let mut cell_alpha_rad = vec![0.0; pts.len()];
    if !pts.is_empty() {
        let mut smin = [f64::MAX; 3];
        let mut smax = [f64::MIN; 3];
        let mut max_len = 0.0_f64;
        for (ei, s) in g.segs.iter().enumerate() {
            let a = g.nodes[s.a];
            let b = g.nodes[s.b];
            let dx = b[0] - a[0];
            let dy = b[1] - a[1];
            let dz = b[2] - a[2];
            let len2 = (dx * dx + dy * dy + dz * dz).max(1e-24);
            let mx = 0.5 * (a[0] + b[0]);
            let my = 0.5 * (a[1] + b[1]);
            let mz = 0.5 * (a[2] + b[2]);
            smin[0] = smin[0].min(mx);
            smin[1] = smin[1].min(my);
            smin[2] = smin[2].min(mz);
            smax[0] = smax[0].max(mx);
            smax[1] = smax[1].max(my);
            smax[2] = smax[2].max(mz);
            max_len = max_len.max(s.len);
            seg_geom.push(SegGeom {
                ax: a[0],
                ay: a[1],
                az: a[2],
                dx,
                dy,
                dz,
                inv_len2: 1.0 / len2,
                len: s.len,
                r2: s.r * s.r,
                alpha_mid: seg_alpha_mid_ss[ei],
            });
        }

        let search_r = (2.5 * rk).clamp(3.0e-5, 4.5e-5);
        let search_r2 = search_r * search_r;
        let cell_sz = (search_r + 0.5 * max_len).max(3.5e-5);
        let inv_cell = 1.0 / cell_sz;
        let nx = (((smax[0] - smin[0]) * inv_cell).floor() as usize + 1).max(1);
        let ny = (((smax[1] - smin[1]) * inv_cell).floor() as usize + 1).max(1);
        let nz = (((smax[2] - smin[2]) * inv_cell).floor() as usize + 1).max(1);
        let n_cells = nx * ny * nz;

        let mut counts = vec![0usize; n_cells];
        let mut seg_bucket = vec![0usize; m];
        for (ei, s) in seg_geom.iter().enumerate() {
            let mx = s.ax + 0.5 * s.dx;
            let my = s.ay + 0.5 * s.dy;
            let mz = s.az + 0.5 * s.dz;
            let ix = (((mx - smin[0]) * inv_cell).floor() as isize).clamp(0, (nx - 1) as isize) as usize;
            let iy = (((my - smin[1]) * inv_cell).floor() as isize).clamp(0, (ny - 1) as isize) as usize;
            let iz = (((mz - smin[2]) * inv_cell).floor() as isize).clamp(0, (nz - 1) as isize) as usize;
            let b = (ix * ny + iy) * nz + iz;
            seg_bucket[ei] = b;
            counts[b] += 1;
        }

        let mut offsets = vec![0usize; n_cells + 1];
        for b in 0..n_cells {
            offsets[b + 1] = offsets[b] + counts[b];
        }
        let mut cursor = offsets[..n_cells].to_vec();
        let mut flat_segs = vec![0usize; m];
        for (ei, &b) in seg_bucket.iter().enumerate() {
            flat_segs[cursor[b]] = ei;
            cursor[b] += 1;
        }

        let k_elim = dp.k_elim();
        let four_d = (4.0 * dp.tissue_diffusivity.max(1e-12)).max(1e-12);
        let mean_alpha = seg_alpha_mid_ss.iter().sum::<f64>() / (m as f64);

        for (pi, p) in pts.iter().enumerate() {
            let cx = ((p[0] - smin[0]) * inv_cell).floor() as isize;
            let cy = ((p[1] - smin[1]) * inv_cell).floor() as isize;
            let cz = ((p[2] - smin[2]) * inv_cell).floor() as isize;
            let x0 = (cx - 1).clamp(0, (nx - 1) as isize) as usize;
            let x1 = (cx + 1).clamp(0, (nx - 1) as isize) as usize;
            let y0 = (cy - 1).clamp(0, (ny - 1) as isize) as usize;
            let y1 = (cy + 1).clamp(0, (ny - 1) as isize) as usize;
            let z0 = (cz - 1).clamp(0, (nz - 1) as isize) as usize;
            let z1 = (cz + 1).clamp(0, (nz - 1) as isize) as usize;

            let mut w_sum = 0.0;
            let mut wa_sum = 0.0;
            let mut d2_min = f64::MAX;

            for ix in x0..=x1 {
                let bx = ix * ny;
                for iy in y0..=y1 {
                    let bxy = (bx + iy) * nz;
                    for iz in z0..=z1 {
                        let b = bxy + iz;
                        for &ei in &flat_segs[offsets[b]..offsets[b + 1]] {
                            let sg = &seg_geom[ei];
                            let d2 = dist_sq_seg(p[0], p[1], p[2], sg);
                            if d2 < d2_min {
                                d2_min = d2;
                            }
                            if d2 <= search_r2 {
                                let w = sg.len / (d2 + sg.r2);
                                w_sum += w;
                                wa_sum += w * sg.alpha_mid;
                            }
                        }
                    }
                }
            }

            let alpha_loc = if w_sum > 0.0 {
                wa_sum / w_sum
            } else {
                // Fallback if cell is outside search_r: nearest segment
                let mut best_d2 = f64::MAX;
                let mut best_a = mean_alpha;
                for sg in &seg_geom {
                    let d2 = dist_sq_seg(p[0], p[1], p[2], sg);
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best_a = sg.alpha_mid;
                    }
                }
                d2_min = best_d2;
                best_a
            };

            let rad_fac = 1.0 / (1.0 + (d2_min.min(search_r2) / four_d) * k_elim);
            cell_alpha_rad[pi] = alpha_loc * rad_fac;
        }
    }

    DrugTileCache {
        n_nodes: n,
        n_segs: m,
        n_pts: pts.len(),
        radial_lobule: mp.radial_lobule_o2,
        q_car_v_macro,
        topo,
        in_adj,
        out_adj,
        fixed_u,
        seg_q_car,
        seg_v_tis_eff,
        seg_blood_factor,
        node_alpha_ss,
        seg_alpha_mid_ss,
        seg_alpha_out_ss,
        bed_extraction_ss,
        cell_alpha_rad,
    }
}

impl DrugTileCache {
    /// Evaluate capillary plasma/blood and per-cell tissue drug concentrations at post-dose time `t_s` (s).
    /// Runs in `< 0.1 ms` per call for 550 segments & 2,000 cells.
    pub fn eval_at_time(&self, dp: &DrugParams, t_s: f64) -> DrugState {
        let c_in = dp.pk_input.plasma_conc_at(t_s);
        if self.n_nodes == 0 || self.n_segs == 0 {
            return DrugState {
                time_s: t_s,
                inlet_c_plasma: c_in,
                node_c_plasma: vec![0.0; self.n_nodes],
                seg_c_plasma: vec![0.0; self.n_segs],
                seg_c_plasma_out: vec![0.0; self.n_segs],
                seg_c_blood: vec![0.0; self.n_segs],
                cell_c_tissue: vec![0.0; self.n_pts],
                bed_extraction: 0.0,
                organ_extraction: dp.organ_total_extraction(0.0),
            };
        }

        let k_tot = dp.k_tot();
        let needs_transient_sweep = dp.transient_wall_loading && t_s >= 0.0 && (k_tot * t_s) < 12.0;

        let (node_c_plasma, seg_c_plasma, seg_c_plasma_out, seg_c_blood, bed_ext) = if needs_transient_sweep {
            let fu_cl_t = dp.fu_p * dp.cl_eff_u_at(t_s);
            let (na, sm, so, be) = sweep_dag_alpha(
                self.n_nodes,
                self.n_segs,
                self.radial_lobule,
                self.q_car_v_macro,
                &self.topo,
                &self.in_adj,
                &self.out_adj,
                &self.fixed_u,
                &self.seg_q_car,
                &self.seg_v_tis_eff,
                fu_cl_t,
            );
            let nc: Vec<f64> = na.iter().map(|&a| a * c_in).collect();
            let sc: Vec<f64> = sm.iter().map(|&a| a * c_in).collect();
            let sco: Vec<f64> = so.iter().map(|&a| a * c_in).collect();
            let sb: Vec<f64> = sc
                .iter()
                .zip(&self.seg_blood_factor)
                .map(|(&cp, &bf)| cp * bf)
                .collect();
            (nc, sc, sco, sb, be)
        } else {
            let nc: Vec<f64> = self.node_alpha_ss.iter().map(|&a| a * c_in).collect();
            let sc: Vec<f64> = self.seg_alpha_mid_ss.iter().map(|&a| a * c_in).collect();
            let sco: Vec<f64> = self.seg_alpha_out_ss.iter().map(|&a| a * c_in).collect();
            let sb: Vec<f64> = sc
                .iter()
                .zip(&self.seg_blood_factor)
                .map(|(&cp, &bf)| cp * bf)
                .collect();
            (nc, sc, sco, sb, self.bed_extraction_ss)
        };

        // Exact analytical cellular convolution at time `t_s`:
        // C_{tis,i}(t) = alpha_cell_rad[i] * k_in * integral_0^t exp(-k_tot*(t - tau)) * C_{p,in}(tau) dtau
        let conv_scalar = dp.k_in() * dp.pk_input.convolve_exp(k_tot, t_s);
        let cell_c_tissue: Vec<f64> = self.cell_alpha_rad.iter().map(|&a| a * conv_scalar).collect();

        DrugState {
            time_s: t_s,
            inlet_c_plasma: c_in,
            node_c_plasma,
            seg_c_plasma,
            seg_c_plasma_out,
            seg_c_blood,
            cell_c_tissue,
            bed_extraction: bed_ext,
            organ_extraction: dp.organ_total_extraction(bed_ext),
        }
    }
}

/// One-shot solver for capillary plasma/blood and per-cell tissue drug concentrations at time `t_s`.
///
/// For evaluating multiple timestamps on the same tile (e.g. animation/scrubbing), prefer
/// [`prepare_drug_tile`] followed by [`DrugTileCache::eval_at_time`].
pub fn solve_drug_at_time(
    g: &BedGraph,
    flows: &[SegFlow],
    pts: &[[f64; 3]],
    mp: &MicroParams,
    dp: &DrugParams,
    t_s: f64,
) -> DrugState {
    prepare_drug_tile(g, flows, pts, mp, dp).eval_at_time(dp, t_s)
}

// =================================================================================================
// Viewer Integration: Drawn-Geometry Graph Solver & Per-Frame Compound Evaluation
// =================================================================================================

/// Reference probe compounds selectable in the viewer's Drug layer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DrugCompound {
    Propranolol = 0,
    Metformin = 1,
    Iohexol = 2,
}

impl DrugCompound {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "propranolol" | "prop" => Some(Self::Propranolol),
            "metformin" | "metf" => Some(Self::Metformin),
            "iohexol" | "iohex" => Some(Self::Iohexol),
            _ => None,
        }
    }

    pub fn id(self) -> &'static str {
        match self {
            Self::Propranolol => "propranolol",
            Self::Metformin => "metformin",
            Self::Iohexol => "iohexol",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Propranolol => "Propranolol (10 mg IV)",
            Self::Metformin => "Metformin (500 mg IV)",
            Self::Iohexol => "Iohexol (3235 mg IV)",
        }
    }
}

/// Scalar time-point evaluation pushed to `DrawU.drug` in the viewer (< 0.01 ms per frame).
#[derive(Clone, Copy, Debug)]
pub struct ViewerDrugEval {
    /// Capillary inlet plasma concentration `C_{p,in}(t)` (mg/L).
    pub c_p_in_mg_l: f64,
    /// Hepatocyte (liver) or proximal tubule epithelial cell (kidney) concentration scale (mg/L).
    pub cell_scale_mg_l: f64,
    /// Non-OCT2 passive distal convoluted tubule cell concentration scale (mg/L, kidney).
    pub distal_scale_mg_l: f64,
    /// Apical proximal brush-border / luminal glomerular filtrate concentration scale (mg/L, kidney).
    pub lumen_scale_mg_l: f64,
    /// Dimensionless capillary attenuation rate `Lambda_cap(t) = f_{u,p} * CL_{eff,u,V}(t) / q_{car,V}`.
    pub lambda_cap: f64,
    /// Dimensionless steady-state cellular attenuation rate `Lambda_ss = f_{u,p} * CL_{eff,u,V,ss} / q_{car,V}`.
    pub lambda_cell: f64,
    /// Single shared plasma-peak reference concentration C_ref (mg/L) for unified log-scale rendering (0..6x C_ref).
    pub c_ref_mg_l: f64,
    /// Fixed legend ceiling for capillary plasma (mg/L).
    pub c_max_plasma_mg_l: f64,
    /// Fixed legend ceiling for parenchymal cells (mg/L).
    pub c_max_cell_mg_l: f64,
    /// Theoretical parallel-tube organ extraction ratio for legend readout (0..1).
    pub organ_extraction: f64,
    /// One-compartment systemic half-life (h).
    pub t_half_h: f64,
}

impl DrugParams {
    /// Construct subject-specific parameters matching `data/routes/pk/drug_transport.json` without
    /// runtime JSON I/O (used by the viewer and tile generators in WASM).
    pub fn for_viewer(compound: DrugCompound, is_liver: bool, male: bool) -> (MicroParams, Self) {
        let mp = match (is_liver, male) {
            (true, true) => MicroParams::liver_male(),
            (true, false) => MicroParams::liver_female(),
            (false, true) => MicroParams::kidney_male(),
            (false, false) => MicroParams::kidney_female(),
        };
        let (bw, hct, m_liv, v_liv, qh, m_kid, v_ctx, qr_p, gfr, qv_liv, qv_kid) = if male {
            (73.0_f64, 0.43_f64, 1800.0_f64, 1800.0 / 1.05, 1324.56_f64, 310.0_f64, 0.70 * 310.0 / 1.05, 591.90_f64, 115.0_f64, 0.012878_f64, 0.07537_f64)
        } else {
            (60.0_f64, 0.38_f64, 1400.0_f64, 1400.0 / 1.05, 1107.48_f64, 275.0_f64, 0.70 * 275.0 / 1.05, 461.65_f64, 115.0 * 275.0 / 310.0, 0.013843_f64, 0.06092_f64)
        };
        let ff_kid = gfr / qr_p;
        let ctx_f = 0.90_f64;

        let dp = match compound {
            DrugCompound::Propranolol => {
                let fu_p = 0.13_f64;
                let r_b = 0.867_f64;
                let clint_liv_v = (7.0613 * m_liv / 60.0) / v_liv;
                let ps_liv = 2.0_f64;
                let cl_eff_liv = (ps_liv * clint_liv_v) / (ps_liv + clint_liv_v);
                let e_h = 1.0 - (-(fu_p / r_b) * cl_eff_liv / qv_liv).exp();
                let cl_p_l_s = (qh * e_h * r_b) / 60_000.0;
                let pk_input = PkInput::iv_bolus_1comp(10.0, 3.1 * bw, cl_p_l_s);
                Self {
                    fu_p,
                    r_b,
                    rbc_fast_equilibration: true,
                    kp: if is_liver { 8.5 } else { 6.2 },
                    ps_per_vol: if is_liver { ps_liv } else { 0.60 },
                    clint_per_vol: if is_liver { clint_liv_v } else { 0.0 },
                    tissue_diffusivity: 2.0e-10,
                    filtration_fraction: if is_liver { 0.0 } else { ff_kid },
                    glomerular_filtration_active: false,
                    cortex_flow_fraction: if is_liver { 1.0 } else { ctx_f },
                    transient_wall_loading: true,
                    pk_input,
                }
            }
            DrugCompound::Metformin => {
                let fu_p = 1.0_f64;
                let r_b = 1.04_f64;
                let clint_kid_v = (2.4875 * m_kid / 60.0) / v_ctx;
                let ps_kid = 0.18_f64;
                let cl_eff_kid = (ps_kid * clint_kid_v) / (ps_kid + clint_kid_v);
                let q_car_kid = qv_kid * (1.0 - hct) * (1.0 - ff_kid);
                let e_ptc = 1.0 - (-cl_eff_kid / q_car_kid).exp();
                let cl_r_l_s = (gfr + ctx_f * (qr_p - gfr) * e_ptc) / 60_000.0;
                let pk_input = PkInput::iv_bolus_1comp(500.0, 0.64 * bw, cl_r_l_s);
                Self {
                    fu_p,
                    r_b,
                    rbc_fast_equilibration: false,
                    kp: if is_liver { 3.5 } else { 4.5 },
                    ps_per_vol: if is_liver { 0.018 } else { ps_kid },
                    clint_per_vol: if is_liver { 0.0 } else { clint_kid_v },
                    tissue_diffusivity: 2.0e-10,
                    filtration_fraction: if is_liver { 0.0 } else { ff_kid },
                    glomerular_filtration_active: !is_liver,
                    cortex_flow_fraction: if is_liver { 1.0 } else { ctx_f },
                    transient_wall_loading: true,
                    pk_input,
                }
            }
            DrugCompound::Iohexol => {
                let fu_p = 1.0_f64;
                let r_b = 1.0 - hct;
                let cl_r_l_s = gfr / 60_000.0;
                let pk_input = PkInput::iv_bolus_1comp(3235.0, 0.16 * bw, cl_r_l_s);
                Self {
                    fu_p,
                    r_b,
                    rbc_fast_equilibration: false,
                    kp: if is_liver { 0.18 } else { 0.25 },
                    ps_per_vol: if is_liver { 0.15 } else { 0.25 },
                    clint_per_vol: 0.0,
                    tissue_diffusivity: 2.0e-10,
                    filtration_fraction: if is_liver { 0.0 } else { ff_kid },
                    glomerular_filtration_active: !is_liver,
                    cortex_flow_fraction: if is_liver { 1.0 } else { ctx_f },
                    transient_wall_loading: true,
                    pk_input,
                }
            }
        };
        (mp, dp)
    }
}

/// Evaluate viewer uniform scalars and legend limits for `(compound, is_liver, male, t_s)`.
pub fn viewer_eval(compound: DrugCompound, is_liver: bool, male: bool, t_s: f64) -> ViewerDrugEval {
    let (mp, dp) = DrugParams::for_viewer(compound, is_liver, male);
    let c_p_in = dp.pk_input.plasma_conc_at(t_s);
    let k_tot = dp.k_tot();
    let cell_scale = dp.k_in() * dp.pk_input.convolve_exp(k_tot, t_s);
    let q_car = dp.macro_carrier_qv(&mp);
    let lambda_cap = (dp.fu_p * dp.cl_eff_u_at(t_s) / q_car).max(0.0);
    let lambda_cell = (dp.fu_p * dp.cl_eff_u_ss() / q_car).max(0.0);
    // Single shared plasma-peak reference concentration per compound (at t = 0 IV bolus) so
    // capillaries AND parenchymal cells share ONE honest colour scale (0 .. 6x C_ref, log-compressed):
    //   - 1x C_ref (peak plasma) -> emerald-teal (u ~ 0.47)
    //   - < 0.25x C_ref (extracellular exclusion / clearance) -> dark navy-blue (u < 0.19)
    //   - 4-6x C_ref (active uptake / hepatic extraction) -> bright yellow-lime (u ~ 0.87-1.0)
    let c_ref = dp.pk_input.plasma_conc_at(0.0).max(1e-6);
    let (cell_disp, distal_disp, lumen_disp) = match (compound, is_liver) {
        (DrugCompound::Propranolol, true) => (cell_scale, cell_scale, c_p_in),
        (DrugCompound::Propranolol, false) => (0.55 * c_p_in, 0.45 * c_p_in, 0.13 * c_p_in),
        (DrugCompound::Metformin, true) => ((cell_scale * 0.55).min(2.0 * c_p_in), cell_scale * 0.55, c_p_in),
        (DrugCompound::Metformin, false) => (
            (cell_scale * 1.35).max(0.0),
            0.35 * c_p_in,
            3.2 * c_p_in,
        ),
        (DrugCompound::Iohexol, true) => (cell_scale, cell_scale, c_p_in),
        (DrugCompound::Iohexol, false) => (
            (cell_scale * 0.70).min(0.20 * c_p_in),
            (cell_scale * 0.70).min(0.20 * c_p_in),
            2.2 * c_p_in,
        ),
    };
    let e_bed = dp.parallel_tube_bed_extraction(&mp);
    let e_org = dp.organ_total_extraction(e_bed);
    let ke = dp.pk_input.terms.first().map(|t| t.rate_s_inv).unwrap_or(1e-6).max(1e-12);
    let t_half_h = (std::f64::consts::LN_2 / ke) / 3600.0;
    ViewerDrugEval {
        c_p_in_mg_l: c_p_in,
        cell_scale_mg_l: cell_disp,
        distal_scale_mg_l: distal_disp,
        lumen_scale_mg_l: lumen_disp,
        lambda_cap,
        lambda_cell,
        c_ref_mg_l: c_ref,
        c_max_plasma_mg_l: 6.0 * c_ref,
        c_max_cell_mg_l: 6.0 * c_ref,
        organ_extraction: e_org,
        t_half_h,
    }
}

/// Build a `BedGraph` directly from a tile's **drawn** capillary polylines and solve the dimensionless
/// clearance coordinate `xi = -ln(alpha_ref)` at every drawn capillary control point and every drawn
/// parenchymal cell centre via `microflow::solve_flow` + flow-calibrated Kahn DAG advection.
///
/// Each polyline entry is `(pts, radius_m)` where each vertex is `(world_pos_m, p_norm, f_vol)`:
/// - `p_norm` in `[0, 1]` is the harmonic microvascular pressure coordinate (`1` at inlet, `0` at outlet;
///   for a 2D radial liver lobule, `ln(r / r_cv) / ln(r_out / r_cv)` so `v(r) ~ 1/r` obeys continuity).
/// - `f_vol` in `[0, 1]` is the cumulative perfused tissue volume fraction downstream of the inlet
///   (`0` at inlet, `1` at outlet; for a liver lobule, `(r_out^2 - r^2) / (r_out^2 - r_cv^2)`).
///
/// Because `tau_e = dr / v(r) ~ r dr ~ d(f_vol)` on a radial lobule (and `tau_e ~ ds ~ d(f_vol)` on
/// linear peritubular capillaries), calibrating the tile's mean transit time `tau_bar = sum(q*tau)/sum(q*df)`
/// makes interior Poiseuille/Pries DAG integration match the macro boundary condition `alpha_bg = exp(-f_vol)`
/// seamlessly across tile boundaries while preserving full capillary-to-capillary flow heterogeneity.
pub fn solve_drawn_bed_xi(
    polylines: &[(Vec<([f64; 3], f64, f64)>, f64)],
    cell_pts: &[[f64; 3]],
    mp_base: &MicroParams,
    merge_tol_m: f64,
) -> (Vec<Vec<f32>>, Vec<f32>) {
    if polylines.is_empty() {
        return (vec![], vec![0.0; cell_pts.len()]);
    }
    let mut mp = mp_base.clone();
    mp.radial_lobule_o2 = false;
    mp.phase_separation = false; // fast linear Poiseuille + Pries in-vivo viscosity (< 1 ms/tile in WASM)

    let inv_tol = 1.0 / merge_tol_m.max(1e-7);
    let mut node_map: HashMap<(i64, i64, i64), usize> = HashMap::new();
    let mut nodes: Vec<[f64; 3]> = Vec::new();
    let mut node_p_sum: Vec<f64> = Vec::new();
    let mut node_f_sum: Vec<f64> = Vec::new();
    let mut node_cnt: Vec<u32> = Vec::new();
    let mut poly_nodes: Vec<Vec<usize>> = Vec::with_capacity(polylines.len());
    let mut segs: Vec<Seg> = Vec::new();
    let mut deg: Vec<u32> = Vec::new();

    for (pts_pf, rad) in polylines {
        let mut ids = Vec::with_capacity(pts_pf.len());
        for &(pos, p_val, f_val) in pts_pf {
            let key = (
                (pos[0] * inv_tol).round() as i64,
                (pos[1] * inv_tol).round() as i64,
                (pos[2] * inv_tol).round() as i64,
            );
            let idx = *node_map.entry(key).or_insert_with(|| {
                let id = nodes.len();
                nodes.push(pos);
                node_p_sum.push(0.0);
                node_f_sum.push(0.0);
                node_cnt.push(0);
                deg.push(0);
                id
            });
            node_p_sum[idx] += p_val.clamp(0.0, 1.0);
            node_f_sum[idx] += f_val.clamp(0.0, 1.0);
            node_cnt[idx] += 1;
            ids.push(idx);
        }
        let r_m = rad.max(1.0e-6);
        for w in ids.windows(2) {
            let (a, b) = (w[0], w[1]);
            if a == b {
                continue;
            }
            let pa = nodes[a];
            let pb = nodes[b];
            let len = ((pb[0] - pa[0]).powi(2) + (pb[1] - pa[1]).powi(2) + (pb[2] - pa[2]).powi(2))
                .sqrt()
                .max(1e-7);
            segs.push(Seg { a, b, len, r: r_m });
            deg[a] += 1;
            deg[b] += 1;
        }
        poly_nodes.push(ids);
    }

    if segs.is_empty() {
        let p_xi = polylines
            .iter()
            .map(|(pts_pf, _)| pts_pf.iter().map(|&(_, _, f)| f.clamp(0.0, 1.0) as f32).collect())
            .collect();
        return (p_xi, vec![0.0; cell_pts.len()]);
    }

    let n = nodes.len();
    let m = segs.len();
    let node_p: Vec<f64> = node_p_sum
        .iter()
        .zip(&node_cnt)
        .map(|(&s, &c)| if c > 0 { (s / c as f64).clamp(0.0, 1.0) } else { 0.5 })
        .collect();
    let node_f: Vec<f64> = node_f_sum
        .iter()
        .zip(&node_cnt)
        .map(|(&s, &c)| if c > 0 { (s / c as f64).clamp(0.0, 1.0) } else { 0.5 })
        .collect();

    // Pin degree-1 open boundary endpoints (and extreme poles) to the harmonic pressure field
    let dp_span = mp.p_in_pa - mp.p_out_pa;
    let mut fixed = Vec::new();
    let mut is_fixed = vec![false; n];
    for i in 0..n {
        if deg[i] == 1 || node_p[i] >= 0.98 || node_p[i] <= 0.02 {
            fixed.push((i, mp.p_out_pa + dp_span * node_p[i]));
            is_fixed[i] = true;
        }
    }
    if fixed.len() < 2 {
        for i in 0..n {
            if !is_fixed[i] {
                fixed.push((i, mp.p_out_pa + dp_span * node_p[i]));
                is_fixed[i] = true;
            }
        }
    }

    let g = BedGraph { nodes, segs, fixed };
    let flows = solve_flow(&g, &mp);

    // Build flow-directed DAG and calibrate organ-consistent mean transit time tau_bar
    let mut out_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    let mut in_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    let mut in_deg = vec![0usize; n];
    let mut seg_q = vec![0.0; m];
    let mut seg_tau = vec![0.0; m];
    let mut sum_q_tau = 0.0;
    let mut sum_q_df = 0.0;

    for (ei, s) in g.segs.iter().enumerate() {
        let q = flows[ei].q_m3_s;
        let qa = q.abs();
        seg_q[ei] = qa;
        let (u, v) = if q >= 0.0 { (s.a, s.b) } else { (s.b, s.a) };
        if qa > 1e-28 {
            out_adj[u].push((v, ei));
            in_adj[v].push((u, ei));
            in_deg[v] += 1;
            let tau = (PI * s.r * s.r * s.len) / qa;
            seg_tau[ei] = tau;
            let df = (node_f[v] - node_f[u]).max(0.0);
            if df > 1e-6 {
                sum_q_tau += qa * tau;
                sum_q_df += qa * df;
            }
        }
    }

    let phi_dflt = if mp.capillary_porosity > 1e-3 { mp.capillary_porosity } else { 0.10 };
    let tau_prior = (phi_dflt / mp.bed_flow_per_vol.max(1e-6)).max(0.5);
    let tau_bar = if sum_q_df > 1e-24 && sum_q_tau > 1e-24 {
        (sum_q_tau / sum_q_df).max(1e-6)
    } else {
        tau_prior
    };

    // Kahn topological order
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
    if topo.len() < n {
        let mut rem: Vec<usize> = (0..n).filter(|&i| in_deg[i] > 0).collect();
        rem.sort_by(|&a, &b| node_p[b].partial_cmp(&node_p[a]).unwrap_or(std::cmp::Ordering::Equal));
        topo.extend(rem);
    }

    // Flow-weighted DAG advection with seamless macro background alpha_bg = exp(-f_vol) on boundary inlets
    let mut node_alpha = vec![0.0; n];
    let mut seg_alpha_mid = vec![0.0; m];
    let mut seg_alpha_out = vec![0.0; m];
    for &u in &topo {
        let mut q_in = 0.0;
        let mut qa_in = 0.0;
        for &(_, ei) in &in_adj[u] {
            q_in += seg_q[ei];
            qa_in += seg_q[ei] * seg_alpha_out[ei];
        }
        let q_out: f64 = out_adj[u].iter().map(|&(_, ei)| seg_q[ei]).sum();
        let alpha_bg = (-node_f[u]).exp();
        if is_fixed[u] && (q_out > q_in || q_in <= 1e-28) {
            let q_ext = (q_out - q_in).max(0.0);
            if q_ext > 1e-28 {
                q_in += q_ext;
                qa_in += q_ext * alpha_bg;
            } else if q_in <= 1e-28 {
                node_alpha[u] = alpha_bg;
            }
        }
        if q_in > 1e-28 {
            node_alpha[u] = (qa_in / q_in).clamp(1e-4, 1.0);
        } else {
            node_alpha[u] = alpha_bg;
        }
        let a_u = node_alpha[u];
        for &(_, ei) in &out_adj[u] {
            let x = (seg_tau[ei] / tau_bar).clamp(0.0, 2.5);
            seg_alpha_out[ei] = a_u * (-x).exp();
            seg_alpha_mid[ei] = a_u * exp_log_mean_factor(x);
        }
    }

    // Spatial CSR grid projection from drawn capillary midpoints onto drawn parenchymal cell centres
    let mut r_mean = 0.0;
    let mut bmin = [f64::MAX; 3];
    let mut bmax = [f64::MIN; 3];
    for &p in &g.nodes {
        for d in 0..3 {
            bmin[d] = bmin[d].min(p[d]);
            bmax[d] = bmax[d].max(p[d]);
        }
    }
    let mut sgeoms = Vec::with_capacity(m);
    for (ei, s) in g.segs.iter().enumerate() {
        r_mean += s.r;
        let pa = g.nodes[s.a];
        let pb = g.nodes[s.b];
        let dx = pb[0] - pa[0];
        let dy = pb[1] - pa[1];
        let dz = pb[2] - pa[2];
        let l2 = (dx * dx + dy * dy + dz * dz).max(1e-20);
        let a_mid = if seg_q[ei] > 1e-28 {
            seg_alpha_mid[ei]
        } else {
            0.5 * (node_alpha[s.a] + node_alpha[s.b])
        };
        sgeoms.push(SegGeom {
            ax: pa[0],
            ay: pa[1],
            az: pa[2],
            dx,
            dy,
            dz,
            inv_len2: 1.0 / l2,
            len: s.len,
            r2: s.r * s.r,
            alpha_mid: a_mid,
        });
    }
    r_mean = (r_mean / m as f64).max(2.0e-6);
    let r_k = (r_mean / phi_dflt.sqrt()).clamp(1.2e-5, 3.5e-5);
    let cell_h = (2.5 * r_k).max(3.5e-5);
    let inv_h = 1.0 / cell_h;
    let nx = (((bmax[0] - bmin[0]) * inv_h).ceil() as usize).clamp(1, 48);
    let ny = (((bmax[1] - bmin[1]) * inv_h).ceil() as usize).clamp(1, 48);
    let nz = (((bmax[2] - bmin[2]) * inv_h).ceil() as usize).clamp(1, 48);
    let n_cells = nx * ny * nz;
    let mut cell_cnt = vec![0usize; n_cells + 1];
    let mut seg_cid = Vec::with_capacity(m);
    for s in &sgeoms {
        let mx = s.ax + 0.5 * s.dx;
        let my = s.ay + 0.5 * s.dy;
        let mz = s.az + 0.5 * s.dz;
        let ix = (((mx - bmin[0]) * inv_h).floor() as isize).clamp(0, nx as isize - 1) as usize;
        let iy = (((my - bmin[1]) * inv_h).floor() as isize).clamp(0, ny as isize - 1) as usize;
        let iz = (((mz - bmin[2]) * inv_h).floor() as isize).clamp(0, nz as isize - 1) as usize;
        let cid = (ix * ny + iy) * nz + iz;
        seg_cid.push(cid);
        cell_cnt[cid + 1] += 1;
    }
    for i in 1..=n_cells {
        cell_cnt[i] += cell_cnt[i - 1];
    }
    let mut csr_idx = vec![0usize; m];
    let mut cursor = cell_cnt[..n_cells].to_vec();
    for (ei, &cid) in seg_cid.iter().enumerate() {
        csr_idx[cursor[cid]] = ei;
        cursor[cid] += 1;
    }

    let r_soft2 = (0.75 * r_k) * (0.75 * r_k);
    let mut cell_xi = Vec::with_capacity(cell_pts.len());
    for &pt in cell_pts {
        let ix0 = (((pt[0] - bmin[0]) * inv_h).floor() as isize).clamp(0, nx as isize - 1);
        let iy0 = (((pt[1] - bmin[1]) * inv_h).floor() as isize).clamp(0, ny as isize - 1);
        let iz0 = (((pt[2] - bmin[2]) * inv_h).floor() as isize).clamp(0, nz as isize - 1);
        let mut w_sum = 0.0;
        let mut wa_sum = 0.0;
        for dx in -1..=1 {
            let ix = ix0 + dx;
            if ix < 0 || ix >= nx as isize {
                continue;
            }
            for dy in -1..=1 {
                let iy = iy0 + dy;
                if iy < 0 || iy >= ny as isize {
                    continue;
                }
                for dz in -1..=1 {
                    let iz = iz0 + dz;
                    if iz < 0 || iz >= nz as isize {
                        continue;
                    }
                    let cid = ((ix as usize) * ny + (iy as usize)) * nz + (iz as usize);
                    for &ei in &csr_idx[cell_cnt[cid]..cell_cnt[cid + 1]] {
                        let sg = &sgeoms[ei];
                        let d2 = dist_sq_seg(pt[0], pt[1], pt[2], sg);
                        let w = sg.len / (d2 + r_soft2);
                        w_sum += w;
                        wa_sum += w * sg.alpha_mid;
                    }
                }
            }
        }
        let a_cell = if w_sum > 1e-24 {
            (wa_sum / w_sum).clamp(1e-4, 1.0)
        } else {
            // Fallback to nearest segment if cell is beyond 1 grid bin
            let mut best_d2 = f64::MAX;
            let mut best_a = 0.5;
            for sg in &sgeoms {
                let d2 = dist_sq_seg(pt[0], pt[1], pt[2], sg);
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_a = sg.alpha_mid;
                }
            }
            best_a.clamp(1e-4, 1.0)
        };
        cell_xi.push((-a_cell.ln()).clamp(0.0, 2.5) as f32);
    }

    let poly_xi: Vec<Vec<f32>> = poly_nodes
        .iter()
        .enumerate()
        .map(|(pi, ids)| {
            ids.iter()
                .enumerate()
                .map(|(vi, &nid)| {
                    let a = node_alpha[nid];
                    if a > 1e-4 {
                        (-a.clamp(1e-4, 1.0).ln()).clamp(0.0, 2.5) as f32
                    } else {
                        polylines[pi].0[vi].2.clamp(0.0, 1.0) as f32
                    }
                })
                .collect()
        })
        .collect();

    (poly_xi, cell_xi)
}

// ================================================================================================
// Custom Compound & Patient PK Sandbox (1-to-1 port of sim/pk/sandbox.py::eval_viewer_sandbox)
// ================================================================================================

/// 10-point monotonic L1 arterial stenosis (% area reduction) -> organ flow fraction `f_Q = Q / Q_0`.
pub const STENOSIS_PCT_KNOTS: [f64; 10] = [0.0, 20.0, 40.0, 50.0, 60.0, 70.0, 75.0, 80.0, 85.0, 90.0];
pub const STENOSIS_FQ_KNOTS: [f64; 10] = [1.00, 0.99, 0.97, 0.94, 0.86, 0.72, 0.58, 0.42, 0.26, 0.14];

/// Piecewise-linear interpolation of L1 arterial stenosis (% area) -> organ blood-flow fraction `f_Q`.
pub fn stenosis_flow_fraction(stenosis_pct: f64) -> f64 {
    let s = if stenosis_pct.is_finite() { stenosis_pct.clamp(0.0, 90.0) } else { 0.0 };
    for i in 0..(STENOSIS_PCT_KNOTS.len() - 1) {
        let s0 = STENOSIS_PCT_KNOTS[i];
        let s1 = STENOSIS_PCT_KNOTS[i + 1];
        if s <= s1 {
            let u = (s - s0) / (s1 - s0).max(1e-12);
            return STENOSIS_FQ_KNOTS[i] + u * (STENOSIS_FQ_KNOTS[i + 1] - STENOSIS_FQ_KNOTS[i]);
        }
    }
    STENOSIS_FQ_KNOTS[STENOSIS_FQ_KNOTS.len() - 1]
}

/// Denic et al. (2017) N Engl J Med 376:2349-2357 (PMID 28614683) age-GFR bins from
/// `data/routes/kidney/records.json` (`l3.hemodynamics.gfr_and_sngfr_denic2017`), matching
/// `sim/pk/models.py::_denic_age_gfr_mL_min` normalized to age 30.0 yr.
pub fn denic2017_age_gfr_scale(age_years: f64) -> f64 {
    let interp = |a: f64| -> f64 {
        const A0: f64 = 23.5;
        const G0: f64 = 127.0;
        const A1: f64 = 44.5;
        const G1: f64 = 114.0;
        const A2: f64 = 72.5;
        const G2: f64 = 96.0;
        if a <= A0 {
            G0
        } else if a >= A2 {
            G2
        } else if a <= A1 {
            G0 + ((a - A0) / (A1 - A0)) * (G1 - G0)
        } else {
            G1 + ((a - A1) / (A2 - A1)) * (G2 - G1)
        }
    };
    interp(age_years) / interp(30.0)
}

/// Child-Pugh cirrhosis physiological multipliers (Johnson et al. 2010 Clin Pharmacokinet 49:189, PMID 20170207).
/// Returns `(clint_scale, q_h_scale, shunt_frac, fu_p_mult)`.
fn child_pugh_factors(key: &str) -> Option<(f64, f64, f64, f64)> {
    match key {
        "none" | "" => Some((1.00, 1.00, 0.00, 1.00)),
        "child_pugh_a" => Some((0.69, 0.85, 0.10, 1.08)),
        "child_pugh_b" => Some((0.38, 0.65, 0.25, 1.25)),
        "child_pugh_c" => Some((0.18, 0.50, 0.40, 1.50)),
        _ => None,
    }
}

/// Known built-in presets outside 2-fold of human clinical clearance (sim/pk/run_first.py & docs/SCORECARD.md).
fn known_mismatch_label(preset_source: &str) -> Option<&'static str> {
    match preset_source {
        "midazolam" => Some(
            "Known mismatch \u{2014} model CL ~58-91 mL/min (t\u{00bd} 12-15 h) vs human ~385 mL/min (t\u{00bd} 1.5-3.8 h, 0.19\u{00d7}); disease RATIOS are what the sandbox checks",
        ),
        "atenolol" => Some(
            "Known mismatch \u{2014} Wood 2017 hepatocyte CLint overpredicts hepatic CL (~292 vs ~18 mL/min); disease RATIOS are what the sandbox checks",
        ),
        "diclofenac" => Some(
            "Known mismatch \u{2014} bottom-up IVIVE underpredicts CYP2C9 CL (~58 vs ~253 mL/min, 0.23\u{00d7}); disease RATIOS are what the sandbox checks",
        ),
        "atorvastatin" => Some(
            "Known mismatch \u{2014} bottom-up IVIVE omits OATP1B1 active uptake (~81 vs ~625 mL/min, 0.13\u{00d7}); disease RATIOS are what the sandbox checks",
        ),
        _ => None,
    }
}

/// User-defined compound + patient specification for the interactive PK sandbox.
/// Mirrors `sim/pk/sandbox.py::eval_viewer_sandbox` with identical validation bounds.
#[allow(non_snake_case)]
#[derive(Clone, Debug, serde::Deserialize)]
#[serde(default)]
pub struct CustomDrugSpec {
    pub name: String,
    pub dose_mg: f64,
    pub route: String,
    pub fu_p: f64,
    pub r_b: f64,
    pub kp_liver: f64,
    pub kp_kidney: f64,
    pub clint_liver_mL_min_g: f64,
    pub clint_kidney_mL_min_g: f64,
    pub ps_liver: f64,
    pub ps_kidney: f64,
    pub f_reab: f64,
    pub vd_L_kg: f64,
    pub f_a: f64,
    pub f_g: f64,
    pub ka_h_inv: f64,
    pub weight_kg: f64,
    pub age_years: f64,
    pub egfr_mL_min: f64,
    pub hepatic_impairment: String,
    pub hct: f64,
    pub hepatic_stenosis_pct: f64,
    pub renal_stenosis_pct: f64,
    pub preset_source: String,
    pub user_edited: bool,
}

impl Default for CustomDrugSpec {
    fn default() -> Self {
        Self {
            name: "Custom compound".into(),
            dose_mg: 100.0,
            route: "iv".into(),
            fu_p: 0.20,
            r_b: 0.0,
            kp_liver: 4.0,
            kp_kidney: 3.0,
            clint_liver_mL_min_g: 0.0,
            clint_kidney_mL_min_g: 0.0,
            ps_liver: 2.0,
            ps_kidney: 0.18,
            f_reab: 0.0,
            vd_L_kg: 1.0,
            f_a: 1.0,
            f_g: 1.0,
            ka_h_inv: 1.5,
            weight_kg: 0.0,
            age_years: 30.0,
            egfr_mL_min: 0.0,
            hepatic_impairment: "none".into(),
            hct: 0.0,
            hepatic_stenosis_pct: 0.0,
            renal_stenosis_pct: 0.0,
            preset_source: String::new(),
            user_edited: true,
        }
    }
}

impl CustomDrugSpec {
    /// Reject impossible inputs (`Err(msg)`) and collect warnings for physiological extremes (`Ok(warnings)`).
    /// Accepted/rejected ranges match `sim/pk/sandbox.py::validate_inputs` identically.
    pub fn validate(&self) -> Result<Vec<String>, String> {
        if !(self.dose_mg.is_finite() && self.dose_mg > 0.0) {
            return Err(format!("dose_mg must be > 0, got {}", self.dose_mg));
        }
        if self.route != "iv" && self.route != "oral" {
            return Err(format!("route must be 'iv' or 'oral', got '{}'", self.route));
        }
        if !(self.fu_p.is_finite() && self.fu_p > 0.0 && self.fu_p <= 1.0) {
            return Err(format!("fu_p must be in (0, 1], got {}", self.fu_p));
        }
        if !self.r_b.is_finite() || self.r_b < 0.0 {
            return Err(format!("r_b must be >= 0 (0 = auto 1-Hct), got {}", self.r_b));
        }
        if !(self.kp_liver.is_finite() && self.kp_liver > 0.0 && self.kp_kidney.is_finite() && self.kp_kidney > 0.0) {
            return Err("kp_liver and kp_kidney must be > 0".into());
        }
        if !(self.clint_liver_mL_min_g.is_finite() && self.clint_liver_mL_min_g >= 0.0) {
            return Err("clint_liver_mL_min_g must be >= 0".into());
        }
        if !(self.clint_kidney_mL_min_g.is_finite() && self.clint_kidney_mL_min_g >= 0.0) {
            return Err("clint_kidney_mL_min_g must be >= 0".into());
        }
        if !(self.ps_liver.is_finite() && self.ps_liver > 0.0 && self.ps_kidney.is_finite() && self.ps_kidney > 0.0) {
            return Err("ps_liver and ps_kidney must be > 0".into());
        }
        if !(self.f_reab.is_finite() && (0.0..=1.0).contains(&self.f_reab)) {
            return Err("f_reab must be in [0, 1]".into());
        }
        if !(self.vd_L_kg.is_finite() && self.vd_L_kg > 0.0) {
            return Err("vd_L_kg must be > 0".into());
        }
        if !(self.f_a.is_finite() && self.f_a > 0.0 && self.f_a <= 1.0 && self.f_g.is_finite() && self.f_g > 0.0 && self.f_g <= 1.0 && self.ka_h_inv.is_finite() && self.ka_h_inv > 0.0) {
            return Err("f_a, f_g must be in (0, 1] and ka_h_inv > 0".into());
        }
        if !(self.weight_kg.is_finite() && (self.weight_kg == 0.0 || (20.0..=300.0).contains(&self.weight_kg))) {
            return Err(format!("weight_kg must be 0 (default) or in [20, 300], got {}", self.weight_kg));
        }
        if !(self.age_years.is_finite() && (1.0..=120.0).contains(&self.age_years)) {
            return Err(format!("age_years must be in [1, 120], got {}", self.age_years));
        }
        if !(self.egfr_mL_min.is_finite() && self.egfr_mL_min >= 0.0) {
            return Err(format!("egfr_mL_min must be >= 0 (0 = subject baseline), got {}", self.egfr_mL_min));
        }
        if child_pugh_factors(&self.hepatic_impairment).is_none() {
            return Err(format!("unknown hepatic_impairment '{}'", self.hepatic_impairment));
        }
        if !(self.hct.is_finite() && (self.hct == 0.0 || (0.10..=0.75).contains(&self.hct))) {
            return Err(format!("hct must be 0 (default) or in [0.10, 0.75], got {}", self.hct));
        }
        if !(self.hepatic_stenosis_pct.is_finite() && (0.0..=95.0).contains(&self.hepatic_stenosis_pct)) {
            return Err(format!("hepatic_stenosis_pct must be in [0, 95], got {}", self.hepatic_stenosis_pct));
        }
        if !(self.renal_stenosis_pct.is_finite() && (0.0..=95.0).contains(&self.renal_stenosis_pct)) {
            return Err(format!("renal_stenosis_pct must be in [0, 95], got {}", self.renal_stenosis_pct));
        }
        let mut w = Vec::new();
        if self.dose_mg < 0.1 || self.dose_mg > 5000.0 {
            w.push(format!("Dose {} mg outside 0.1-5000 mg typical range.", self.dose_mg));
        }
        if self.fu_p < 0.005 {
            w.push(format!("Very high protein binding (fu_p={:.4} < 0.005).", self.fu_p));
        }
        if self.r_b > 0.0 && (self.r_b < 0.45 || self.r_b > 3.0) {
            w.push(format!("Unusual blood-to-plasma ratio R_b={:.2}.", self.r_b));
        }
        if self.vd_L_kg < 0.08 || self.vd_L_kg > 30.0 {
            w.push(format!("Vd={:.2} L/kg outside typical 0.08-30 L/kg range.", self.vd_L_kg));
        }
        if self.kp_liver > 30.0 || self.kp_kidney > 30.0 {
            w.push("Kp > 30 is extreme.".into());
        }
        if self.weight_kg > 0.0 && (self.weight_kg < 35.0 || self.weight_kg > 180.0) {
            w.push(format!("Body weight {:.0} kg outside 35-180 kg adult range.", self.weight_kg));
        }
        if self.age_years < 18.0 || self.age_years > 95.0 {
            w.push(format!("Age {:.0} yr outside Denic 2017 adult calibration (18-95 yr).", self.age_years));
        }
        if self.egfr_mL_min > 0.0 && self.egfr_mL_min < 15.0 {
            w.push(format!(
                "eGFR={:.0} mL/min (<15, ESRD): linear intact-nephron scaling may overpredict OAT1/3 or P-gp secretion (Scotcher 2017; Hsueh 2018).",
                self.egfr_mL_min
            ));
        }
        if self.hct > 0.0 && (self.hct < 0.20 || self.hct > 0.65) {
            w.push(format!("Haematocrit {:.2} outside 0.20-0.65 range.", self.hct));
        }
        if self.hepatic_stenosis_pct > 85.0 || self.renal_stenosis_pct > 85.0 {
            w.push("Arterial stenosis > 85%: near-occlusive flow (L1 table capped at 90%).".into());
        }
        Ok(w)
    }

    pub fn validation_badge(&self) -> (&'static str, String) {
        if let Some(msg) = known_mismatch_label(&self.preset_source) {
            if self.user_edited {
                ("known_mismatch", format!("User-edited \u{00b7} {msg}"))
            } else {
                ("known_mismatch", msg.to_string())
            }
        } else {
            let healthy_base = self.hepatic_impairment == "none"
                && self.egfr_mL_min == 0.0
                && self.weight_kg == 0.0
                && (self.age_years - 30.0).abs() < 1e-6
                && self.hct == 0.0
                && self.hepatic_stenosis_pct == 0.0
                && self.renal_stenosis_pct == 0.0;
            if !self.preset_source.is_empty() && !self.user_edited && healthy_base && self.route == "iv" {
                ("matches_validated_preset", String::new())
            } else {
                (
                    "model_only",
                    "Model only \u{2014} not checked against people (disease ratios checked vs human studies)".into(),
                )
            }
        }
    }
}

/// Full sandbox evaluation result returned to the viewer (graphics uniforms + PK metrics + warnings).
#[allow(non_snake_case)]
#[derive(Clone, Debug)]
pub struct ViewerCustomEval {
    pub eval: ViewerDrugEval,
    pub cl_tot_mL_min: f64,
    pub cl_h_mL_min: f64,
    pub cl_r_mL_min: f64,
    pub f_oral: f64,
    pub cmax_mg_l: f64,
    pub tmax_h: f64,
    pub auc_inf_mg_h_l: f64,
    pub flow_scale: f64,
    pub flow_scale_hepatic: f64,
    pub flow_scale_renal: f64,
    pub gfr_mL_min: f64,
    pub validation_status: &'static str,
    pub validation_label: String,
    pub warnings: Vec<String>,
}

/// Exact 1-to-1 Rust port of `sim/pk/sandbox.py::eval_viewer_sandbox` (< 5 us per call, zero I/O).
/// Systemic PK (CL_tot, CL_H, CL_R, t1/2, Cp, Cmax, AUC, F_oral, GFR) is strictly independent of `is_liver`.
#[allow(non_snake_case)]
pub fn viewer_eval_custom(spec: &CustomDrugSpec, is_liver: bool, male: bool, t_s: f64) -> ViewerCustomEval {
    let (b_bw, b_hct, b_m_liv, b_qh, b_m_kid, b_qr_p, b_gfr, b_qv_liv, b_qv_kid) = if male {
        (73.0_f64, 0.43, 1800.0, 1324.56, 310.0, 591.90, 115.0, 0.012878, 0.07537)
    } else {
        (60.0_f64, 0.38, 1400.0, 1107.48, 275.0, 461.65, 115.0 * 275.0 / 310.0, 0.013843, 0.06092)
    };

    let dose_mg = spec.dose_mg;
    let oral = spec.route == "oral";
    let fu_p = spec.fu_p;
    let hct = if spec.hct > 0.0 { spec.hct } else { b_hct };
    let r_b = if spec.r_b > 0.0 { spec.r_b } else { (1.0 - hct).max(0.20) };
    let kp_liv = spec.kp_liver;
    let kp_kid = spec.kp_kidney;
    let clint_liv_g = spec.clint_liver_mL_min_g;
    let clint_kid_g = spec.clint_kidney_mL_min_g;
    let ps_liv = spec.ps_liver;
    let ps_kid = spec.ps_kidney;
    let f_reab = spec.f_reab;
    let vd_l_kg = spec.vd_L_kg;
    let f_a = spec.f_a;
    let f_g = spec.f_g;
    let ka_h = spec.ka_h_inv;

    let weight_kg = if spec.weight_kg > 0.0 { spec.weight_kg } else { b_bw };
    let age_yr = spec.age_years;
    let egfr_in = spec.egfr_mL_min;
    let (cp_clint, cp_qh, cp_shunt, cp_fu_mult) =
        child_pugh_factors(&spec.hepatic_impairment).unwrap_or((1.0, 1.0, 0.0, 1.0));
    let fq_hep = stenosis_flow_fraction(spec.hepatic_stenosis_pct);
    let fq_ren = stenosis_flow_fraction(spec.renal_stenosis_pct);

    let bw_scale = weight_kg / b_bw;
    let organ_scale = if (weight_kg - b_bw).abs() > 1e-6 { bw_scale.powf(0.75) } else { 1.0 };

    let fu_p_eff = (fu_p * cp_fu_mult).min(1.0);
    let m_liv = b_m_liv * organ_scale;
    let v_liv = m_liv / 1.05;
    let m_kid = b_m_kid * organ_scale;
    let v_ctx = 0.70 * m_kid / 1.05;

    // Hepatic flow & perfusion (always driven by hepatic_stenosis_pct)
    let qh_tot = b_qh * organ_scale * cp_qh * fq_hep;
    let qv_liv = b_qv_liv * cp_qh * (1.0 - cp_shunt) * fq_hep;

    // Renal flow, GFR, and intact-nephron secretion (always driven by renal_stenosis_pct; NO bw^1.5 double-scaling)
    let hct_p_scale = (1.0 - hct) / (1.0 - b_hct);
    let age_scale = denic2017_age_gfr_scale(age_yr);
    let (nephron_scale, qr_p, gfr, qv_kid) = if egfr_in > 0.0 {
        let gfr_expected = b_gfr * organ_scale;
        let ns = (egfr_in / gfr_expected.max(1e-6)).max(0.0);
        let qrp = b_qr_p * organ_scale * hct_p_scale * ns.clamp(0.02, 1.5) * fq_ren;
        let qvk = b_qv_kid * ns.clamp(0.02, 1.5) * fq_ren;
        (ns, qrp, egfr_in.min(0.60 * qrp), qvk)
    } else {
        let ns = age_scale;
        let qrp = b_qr_p * organ_scale * hct_p_scale * age_scale * fq_ren;
        let g = b_gfr * organ_scale * hct_p_scale * age_scale * fq_ren;
        let qvk = b_qv_kid * age_scale * fq_ren;
        (ns, qrp, g, qvk)
    };
    let ff_kid = gfr / qr_p.max(1e-6);
    let ctx_f = 0.90;

    // Hepatic parallel-tube extraction with Renkin-Crone PS barrier
    let clint_liv_v = (clint_liv_g * cp_clint * m_liv / 60.0) / v_liv.max(1e-6);
    let cl_eff_liv = if clint_liv_v > 0.0 { (ps_liv * clint_liv_v) / (ps_liv + clint_liv_v) } else { 0.0 };
    let e_h_func = if cl_eff_liv > 0.0 {
        1.0 - (-(fu_p_eff / r_b) * cl_eff_liv / qv_liv.max(1e-9)).exp()
    } else {
        0.0
    };
    let e_h = e_h_func * (1.0 - cp_shunt);
    let cl_h_p_mL_min = qh_tot * e_h * r_b;

    // Renal clearance: filtration * (1 - f_reab) + cortical post-glomerular parallel-tube secretion
    let cl_r_filt = fu_p_eff * gfr * (1.0 - f_reab);
    let clint_kid_v = (clint_kid_g * nephron_scale.max(0.0) * m_kid / 60.0) / v_ctx.max(1e-6);
    let cl_eff_kid = if clint_kid_v > 0.0 { (ps_kid * clint_kid_v) / (ps_kid + clint_kid_v) } else { 0.0 };
    let q_car_kid = qv_kid * (1.0 - hct) * (1.0 - ff_kid).max(0.05);
    let e_ptc = if cl_eff_kid > 0.0 {
        1.0 - (-fu_p_eff * cl_eff_kid / q_car_kid.max(1e-9)).exp()
    } else {
        0.0
    };
    let cl_r_sec = ctx_f * (qr_p - gfr).max(0.0) * e_ptc;
    let cl_r_p_mL_min = cl_r_filt + cl_r_sec;

    let cl_tot_mL_min = cl_h_p_mL_min + cl_r_p_mL_min;
    let vd_l = vd_l_kg * weight_kg;
    let ke = (cl_tot_mL_min / 60_000.0) / vd_l;
    let t_half_h = if ke > 1e-12 { 2.0_f64.ln() / ke / 3600.0 } else { 999.0 };
    let f_g_eff = 1.0 - (1.0 - f_g) * cp_clint;
    let f_oral = if oral { f_a * f_g_eff * (1.0 - e_h).max(0.0) } else { 1.0 };

    let (pk, c_ref, cmax, tmax_h) = if !oral {
        let c0 = dose_mg / vd_l;
        (PkInput { terms: vec![ExpTerm { amp_mg_l: c0, rate_s_inv: ke }] }, c0, c0, 0.0)
    } else {
        let mut ka_s = ka_h / 3600.0;
        if (ka_s - ke).abs() < 1e-9 {
            ka_s = ke * 1.001 + 1e-7;
        }
        let coef = (dose_mg * f_oral * ka_s) / (vd_l * (ka_s - ke));
        let pk_o = PkInput {
            terms: vec![
                ExpTerm { amp_mg_l: coef, rate_s_inv: ke },
                ExpTerm { amp_mg_l: -coef, rate_s_inv: ka_s },
            ],
        };
        let tmax_s = if ke > 1e-12 {
            (ka_s / ke).ln() / (ka_s - ke)
        } else {
            3600.0
        };
        let cm = pk_o.plasma_conc_at(tmax_s);
        (pk_o, cm.max(1e-6), cm, (tmax_s / 3600.0).max(0.0))
    };

    let auc_inf = if ke > 1e-12 {
        let s: f64 = pk.terms.iter().map(|tm| if tm.rate_s_inv > 1e-14 { tm.amp_mg_l / tm.rate_s_inv } else { 0.0 }).sum();
        (s / 3600.0).max(0.0)
    } else {
        99999.0
    };
    let c_p_in = pk.plasma_conc_at(t_s);
    let tp = t_s.max(0.0);

    let (cell_scale, distal_scale, lumen_scale, lambda_cap, lambda_cell, organ_ext, flow_scale) = if is_liver {
        let k_in = ps_liv * fu_p_eff;
        let k_tot = (ps_liv + clint_liv_v) * fu_p_eff / kp_liv;
        let cs = k_in * pk.convolve_exp(k_tot, tp);
        let cl_eff_t = if (ps_liv + clint_liv_v) > 0.0 {
            (ps_liv * clint_liv_v) / (ps_liv + clint_liv_v)
                + (ps_liv * ps_liv) / (ps_liv + clint_liv_v) * (-k_tot * tp).exp()
        } else {
            0.0
        };
        let lc = (fu_p_eff / r_b) * cl_eff_t / qv_liv.max(1e-9);
        let lcell = (fu_p_eff / r_b) * cl_eff_liv / qv_liv.max(1e-9);
        (cs, cs, c_p_in, lc, lcell, e_h, fq_hep)
    } else {
        let k_in = ps_kid * fu_p_eff;
        let k_tot = (ps_kid + clint_kid_v) * fu_p_eff / kp_kid;
        let cs = k_in * pk.convolve_exp(k_tot, tp);
        let cl_eff_t = if (ps_kid + clint_kid_v) > 0.0 {
            (ps_kid * clint_kid_v) / (ps_kid + clint_kid_v)
                + (ps_kid * ps_kid) / (ps_kid + clint_kid_v) * (-k_tot * tp).exp()
        } else {
            0.0
        };
        let lc = fu_p_eff * cl_eff_t / q_car_kid.max(1e-9);
        let lcell = fu_p_eff * cl_eff_kid / q_car_kid.max(1e-9);
        let ext = (cl_r_filt + cl_r_sec) / qr_p.max(1e-9);
        (cs, 0.40 * c_p_in, (2.5 * (1.0 - f_reab) + 0.25) * c_p_in, lc, lcell, ext, fq_ren)
    };

    let warnings = spec.validate().unwrap_or_default();
    let (validation_status, validation_label) = spec.validation_badge();
    let eval = ViewerDrugEval {
        c_p_in_mg_l: c_p_in,
        cell_scale_mg_l: cell_scale,
        distal_scale_mg_l: distal_scale,
        lumen_scale_mg_l: lumen_scale,
        lambda_cap,
        lambda_cell,
        c_ref_mg_l: c_ref,
        c_max_plasma_mg_l: 6.0 * c_ref,
        c_max_cell_mg_l: 6.0 * c_ref,
        organ_extraction: organ_ext,
        t_half_h,
    };
    ViewerCustomEval {
        eval,
        cl_tot_mL_min,
        cl_h_mL_min: cl_h_p_mL_min,
        cl_r_mL_min: cl_r_p_mL_min,
        f_oral,
        cmax_mg_l: cmax,
        tmax_h,
        auc_inf_mg_h_l: auc_inf,
        flow_scale,
        flow_scale_hepatic: fq_hep,
        flow_scale_renal: fq_ren,
        gfr_mL_min: gfr,
        validation_status,
        validation_label,
        warnings,
    }
}

/// Sample 25-point 0..12 h concentration-time sparkline curves `(t_h, plasma, liver_cell, kidney_cell)` (mg/L).
pub fn sample_custom_curves_12h(spec: &CustomDrugSpec, male: bool) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let mut t_h = Vec::with_capacity(25);
    let mut cp = Vec::with_capacity(25);
    let mut cliv = Vec::with_capacity(25);
    let mut ckid = Vec::with_capacity(25);
    for k in 0..=24 {
        let th = 0.5 * (k as f64);
        let ts = th * 3600.0;
        let ev_l = viewer_eval_custom(spec, true, male, ts);
        let ev_k = viewer_eval_custom(spec, false, male, ts);
        t_h.push(th);
        cp.push(ev_l.eval.c_p_in_mg_l);
        cliv.push(ev_l.eval.cell_scale_mg_l);
        ckid.push(ev_k.eval.cell_scale_mg_l);
    }
    (t_h, cp, cliv, ckid)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gen::microflow::{
        build_network_box, solve_flow, BackgroundField, NetworkSpec, Seg,
    };

    #[test]
    fn renkin_crone_single_tube_exact() {
        // Single straight capillary of length L = 200 um, radius r = 4 um, known flow Q
        let r = 4.0e-6;
        let len = 200.0e-6;
        let q = 2.0e-14; // m^3/s
        let phi = 0.10;
        let g = BedGraph {
            nodes: vec![[0.0, 0.0, 0.0], [len, 0.0, 0.0]],
            segs: vec![Seg { a: 0, b: 1, len, r }],
            fixed: vec![(0, 400.0), (1, 0.0)],
        };
        let flows = vec![SegFlow { q_m3_s: q, v_rbc_m_s: q / (PI * r * r), hd: 0.43 }];
        let mut mp = MicroParams::liver_male();
        mp.capillary_porosity = phi;
        mp.radial_lobule_o2 = false;
        mp.p_in_pa = 400.0;
        mp.p_out_pa = 0.0;
        mp.bed_flow_per_vol = 0.001; // large dt_max so no residence cap

        let mut dp = DrugParams::propranolol_liver_male();
        dp.transient_wall_loading = false;
        dp.pk_input = PkInput::iv_bolus_1comp(10.0, 200.0, 0.0); // constant C_p = 0.05 mg/L

        let pts = vec![[0.5 * len, 6.0e-6, 0.0]];
        let st = solve_drug_at_time(&g, &flows, &pts, &mp, &dp, 3600.0);

        // Analytical single-tube Renkin-Crone extended clearance:
        let v_tis = (PI * r * r * len) / phi;
        let x_exact = dp.fu_p * dp.cl_eff_u_ss() * v_tis / (q * dp.r_b);
        let e_exact = 1.0 - (-x_exact).exp();
        assert!((st.bed_extraction - e_exact).abs() < 1e-12, "bed_ext={} exact={}", st.bed_extraction, e_exact);
        assert!((st.seg_c_plasma_out[0] - 0.05 * (-x_exact).exp()).abs() < 1e-12);
        // Steady-state cell concentration -> alpha_mid * rad_fac * Kp * PS/(PS+CLint) * C_in
        let expected_ratio = dp.kp * dp.ps_per_vol / (dp.ps_per_vol + dp.clint_per_vol);
        let actual_ratio = st.cell_c_tissue[0] / st.seg_c_plasma[0];
        assert!((actual_ratio - expected_ratio).abs() / expected_ratio < 0.01, "ratio={} exp={}", actual_ratio, expected_ratio);
    }

    #[test]
    fn propranolol_liver_gradient_and_extraction_both_subjects() {
        for (subj, mp, dp) in [
            ("male_ref", MicroParams::liver_male(), DrugParams::propranolol_liver_male()),
            ("female_ref", MicroParams::liver_female(), DrugParams::propranolol_liver_female()),
        ] {
            let field = BackgroundField::hex_lobule_liver(&mp, 8.66e-4, 4.0e-5, 3.0e-5, 4.5e-5, [0.0, 0.0, 1.0]);
            let spec = NetworkSpec::liver_sinusoids();
            let lo = [-4.33e-4, -4.33e-4, 0.0];
            let hi = [4.33e-4, 4.33e-4, 1.44e-4];
            let g = build_network_box(&spec, lo, hi, &field);
            let flows = solve_flow(&g, &mp);

            // Sample periportal (near portal triads) and pericentral (near (0,0)) cells
            let a_lob = 8.66e-4;
            let s3 = 3.0_f64.sqrt();
            let pt_corners = [
                [0.5 * a_lob, a_lob / (2.0 * s3)],
                [0.0, a_lob / s3],
                [-0.5 * a_lob, a_lob / (2.0 * s3)],
                [-0.5 * a_lob, -a_lob / (2.0 * s3)],
                [0.0, -a_lob / s3],
                [0.5 * a_lob, -a_lob / (2.0 * s3)],
            ];
            let mut pts = Vec::new();
            let mut is_pp = Vec::new();
            let mut is_pc = Vec::new();
            for ix in 0..18 {
                for iy in 0..18 {
                    let x = -3.8e-4 + (ix as f64) * (7.6e-4 / 17.0);
                    let y = -3.8e-4 + (iy as f64) * (7.6e-4 / 17.0);
                    let rcv = x.hypot(y);
                    let rpt = pt_corners
                        .iter()
                        .map(|c| (x - c[0]).hypot(y - c[1]))
                        .fold(f64::MAX, f64::min);
                    if rcv < 5.0e-5 || rcv > 4.4e-4 || rpt < 3.5e-5 {
                        continue;
                    }
                    pts.push([x, y, 7.2e-5]);
                    is_pp.push(rpt < 1.5e-4);
                    is_pc.push(rcv < 1.4e-4);
                }
            }

            let st = solve_drug_at_time(&g, &flows, &pts, &mp, &dp, 1800.0); // 30 min post-dose
            let pp_mean: f64 = pts.iter().enumerate().filter(|&(i, _)| is_pp[i]).map(|(i, _)| st.cell_c_tissue[i]).sum::<f64>()
                / (is_pp.iter().filter(|&&b| b).count().max(1) as f64);
            let pc_mean: f64 = pts.iter().enumerate().filter(|&(i, _)| is_pc[i]).map(|(i, _)| st.cell_c_tissue[i]).sum::<f64>()
                / (is_pc.iter().filter(|&&b| b).count().max(1) as f64);

            assert!(pp_mean > pc_mean * 1.8, "{subj}: expected strong periportal>pericentral gradient, got pp={pp_mean:.4} pc={pc_mean:.4}");
            // Extraction should be high-extraction (~0.55 - 0.88)
            assert!(st.organ_extraction > 0.55 && st.organ_extraction < 0.88, "{subj}: E_H={:.3}", st.organ_extraction);
        }
    }

    #[test]
    fn metformin_kidney_peritubular_extraction_and_accumulation() {
        for (subj, mp, dp) in [
            ("male_ref", MicroParams::kidney_male(), DrugParams::metformin_kidney_male()),
            ("female_ref", MicroParams::kidney_female(), DrugParams::metformin_kidney_female()),
        ] {
            let field = BackgroundField::linear_kidney(&mp, 3.5e-4);
            let spec = NetworkSpec::kidney_cortex();
            let g = build_network_box(&spec, [0.0, 0.0, 0.0], [3.5e-4, 2.24e-4, 2.24e-4], &field);
            let flows = solve_flow(&g, &mp);
            let pts: Vec<[f64; 3]> = (0..10)
                .map(|i| [2.0e-5 + (i as f64) * 3.4e-5, 1.12e-4, 1.12e-4])
                .collect();

            let st = solve_drug_at_time(&g, &flows, &pts, &mp, &dp, 900.0); // 15 min post-dose
            // Peritubular gradient: arteriole end > venule end
            assert!(st.cell_c_tissue[0] > st.cell_c_tissue[9] * 2.0, "{subj}: expected arteriole>venule gradient");
            // Whole-kidney extraction ratio (GFR + peritubular OCT2/MATE) in [0.65, 0.90]
            assert!(st.organ_extraction > 0.65 && st.organ_extraction < 0.90, "{subj}: E_R={:.3}", st.organ_extraction);
            // Active OCT2 accumulation: proximal cortex tissue exceeds local arterial plasma
            assert!(st.cell_c_tissue[0] > 2.5 * st.inlet_c_plasma, "{subj}: expected OCT2 accumulation");
        }
    }

    #[test]
    fn tile_boundary_consistency_drug() {
        let key_of = |g: &BedGraph, s: &Seg| -> (i64, i64, i64) {
            let a = g.nodes[s.a];
            let b = g.nodes[s.b];
            let mx = ((0.5 * (a[0] + b[0])) * 1e9).round() as i64;
            let my = ((0.5 * (a[1] + b[1])) * 1e9).round() as i64;
            let mz = ((0.5 * (a[2] + b[2])) * 1e9).round() as i64;
            (mx, my, mz)
        };

        // 1) Kidney cortex metformin: two overlapping tiles inside [0, 350 um] meeting at x_mid = 175 um
        let mp_k = MicroParams::kidney_male();
        let dp_k = DrugParams::metformin_kidney_male();
        let field_k = BackgroundField::linear_kidney(&mp_k, 3.5e-4);
        let spec_k = NetworkSpec::kidney_cortex();
        let hk = 3.0 * spec_k.pitch; // 96 um halo
        let x_mid = 1.75e-4;
        let edge_k = 1.28e-4;
        let g_kl = build_network_box(&spec_k, [0.0, -hk, -hk], [x_mid + hk, edge_k + hk, edge_k + hk], &field_k);
        let g_kr = build_network_box(&spec_k, [x_mid - hk, -hk, -hk], [3.5e-4, edge_k + hk, edge_k + hk], &field_k);
        let fl_kl = solve_flow(&g_kl, &mp_k);
        let fl_kr = solve_flow(&g_kr, &mp_k);
        let st_kl = solve_drug_at_time(&g_kl, &fl_kl, &[], &mp_k, &dp_k, 1800.0);
        let st_kr = solve_drug_at_time(&g_kr, &fl_kr, &[], &mp_k, &dp_k, 1800.0);

        let mut right_k: HashMap<(i64, i64, i64), f64> = HashMap::new();
        for (ei, s) in g_kr.segs.iter().enumerate() {
            right_k.insert(key_of(&g_kr, s), st_kr.seg_c_plasma[ei]);
        }
        let mut errs_k = Vec::new();
        for (ei, s) in g_kl.segs.iter().enumerate() {
            let a = g_kl.nodes[s.a];
            let b = g_kl.nodes[s.b];
            let (mx, my, mz) = (0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2]));
            if (mx - x_mid).abs() <= spec_k.pitch && my >= 0.0 && my <= edge_k && mz >= 0.0 && mz <= edge_k {
                if let Some(&cr) = right_k.get(&key_of(&g_kl, s)) {
                    errs_k.push((st_kl.seg_c_plasma[ei] - cr).abs() / st_kl.inlet_c_plasma.max(1e-12));
                }
            }
        }
        assert!(errs_k.len() >= 20, "too few shared kidney border segments: {}", errs_k.len());
        errs_k.sort_by(|a, b| a.total_cmp(b));
        let med_k = errs_k[errs_k.len() / 2];
        let p90_k = errs_k[(errs_k.len() * 9) / 10];
        eprintln!("[drug tile_consistency] kidney shared={} med={:.2}% p90={:.2}%", errs_k.len(), med_k * 100.0, p90_k * 100.0);
        assert!(med_k < 0.04 && p90_k < 0.08, "kidney tile mismatch: med={med_k:.4} p90={p90_k:.4}");

        // 2) Liver sinusoids propranolol: two adjacent tiles across HexLobule with 3*pitch halo
        let mp_l = MicroParams::liver_male();
        let dp_l = DrugParams::propranolol_liver_male();
        let field_l = BackgroundField::hex_lobule_liver(&mp_l, 8.66e-4, 4.0e-5, 3.0e-5, 4.5e-5, [0.0, 0.0, 1.0]);
        let spec_l = NetworkSpec::liver_sinusoids();
        let hl = 3.0 * spec_l.pitch;
        let edge_l = 1.44e-4;
        let y0 = 1.0e-4;
        let g_ll = build_network_box(&spec_l, [-hl, y0 - hl, -hl], [edge_l + hl, y0 + edge_l + hl, edge_l + hl], &field_l);
        let g_lr = build_network_box(&spec_l, [edge_l - hl, y0 - hl, -hl], [2.0 * edge_l + hl, y0 + edge_l + hl, edge_l + hl], &field_l);
        let fl_ll = solve_flow(&g_ll, &mp_l);
        let fl_lr = solve_flow(&g_lr, &mp_l);
        let st_ll = solve_drug_at_time(&g_ll, &fl_ll, &[], &mp_l, &dp_l, 1800.0);
        let st_lr = solve_drug_at_time(&g_lr, &fl_lr, &[], &mp_l, &dp_l, 1800.0);

        let mut right_l: HashMap<(i64, i64, i64), f64> = HashMap::new();
        for (ei, s) in g_lr.segs.iter().enumerate() {
            right_l.insert(key_of(&g_lr, s), st_lr.seg_c_plasma[ei]);
        }
        let mut errs_l = Vec::new();
        for (ei, s) in g_ll.segs.iter().enumerate() {
            let a = g_ll.nodes[s.a];
            let b = g_ll.nodes[s.b];
            let (mx, my, mz) = (0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2]));
            if (mx - edge_l).abs() <= spec_l.pitch && my >= y0 && my <= y0 + edge_l && mz >= 0.0 && mz <= edge_l {
                if let Some(&cr) = right_l.get(&key_of(&g_ll, s)) {
                    errs_l.push((st_ll.seg_c_plasma[ei] - cr).abs() / st_ll.inlet_c_plasma.max(1e-12));
                }
            }
        }
        assert!(errs_l.len() >= 20, "too few shared liver border segments: {}", errs_l.len());
        errs_l.sort_by(|a, b| a.total_cmp(b));
        let med_l = errs_l[errs_l.len() / 2];
        let p90_l = errs_l[(errs_l.len() * 9) / 10];
        eprintln!("[drug tile_consistency] liver  shared={} med={:.2}% p90={:.2}%", errs_l.len(), med_l * 100.0, p90_l * 100.0);
        assert!(med_l < 0.05 && p90_l < 0.10, "liver tile mismatch: med={med_l:.4} p90={p90_l:.4}");
    }

    #[test]
    fn cache_matches_direct_solver_bit_for_bit() {
        let mp = MicroParams::liver_male();
        let dp = DrugParams::propranolol_liver_male();
        let field = BackgroundField::linear_kidney(&mp, 2.0e-4);
        let spec = NetworkSpec::liver_sinusoids();
        let g = build_network_box(&spec, [0.0, 0.0, 0.0], [1.8e-4, 1.44e-4, 1.44e-4], &field);
        let flows = solve_flow(&g, &mp);
        let pts = vec![[6.0e-5, 7.2e-5, 7.2e-5], [1.2e-4, 7.2e-5, 7.2e-5]];
        let cache = prepare_drug_tile(&g, &flows, &pts, &mp, &dp);

        for &t_s in &[10.0, 60.0, 3600.0] {
            let direct = solve_drug_at_time(&g, &flows, &pts, &mp, &dp, t_s);
            let cached = cache.eval_at_time(&dp, t_s);
            for (a, b) in direct.seg_c_plasma.iter().zip(&cached.seg_c_plasma) {
                assert!((a - b).abs() < 1e-13);
            }
            for (a, b) in direct.cell_c_tissue.iter().zip(&cached.cell_c_tissue) {
                assert!((a - b).abs() < 1e-13);
            }
        }
    }

    #[test]
    fn loads_drug_transport_json_all_combos() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../../data/routes/pk/drug_transport.json");
        let text = std::fs::read_to_string(&path).expect("read drug_transport.json");
        let root: Value = serde_json::from_str(&text).expect("parse drug_transport.json");
        for comp in ["propranolol", "metformin", "iohexol"] {
            for organ in ["liver_sinusoids", "kidney_cortex"] {
                for subj in ["male_ref", "female_ref"] {
                    let dp = DrugParams::from_json(&root, comp, organ, subj, false).expect("from_json");
                    assert!(dp.fu_p > 0.0 && dp.kp > 0.0 && dp.ps_per_vol > 0.0);
                    assert!(dp.pk_input.plasma_conc_at(0.0) > 0.0);
                    assert!(dp.pk_input.plasma_conc_at(3600.0) < dp.pk_input.plasma_conc_at(0.0));
                }
            }
        }
        // Check propranolol IVIVE mode loads cleanly and has lower CLint than in-vivo
        let p_inv = DrugParams::from_json(&root, "propranolol", "liver_sinusoids", "male_ref", false).unwrap();
        let p_iv = DrugParams::from_json(&root, "propranolol", "liver_sinusoids", "male_ref", true).unwrap();
        assert!(p_iv.clint_per_vol < p_inv.clint_per_vol);
    }

    #[test]
    fn iohexol_pure_filtration_control_and_time_course() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../../data/routes/pk/drug_transport.json");
        let root: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let mp = MicroParams::kidney_male();
        let dp = DrugParams::from_json(&root, "iohexol", "kidney_cortex", "male_ref", false).unwrap();
        let field = BackgroundField::linear_kidney(&mp, 3.5e-4);
        let spec = NetworkSpec::kidney_cortex();
        let g = build_network_box(&spec, [0.0, 0.0, 0.0], [3.5e-4, 1.92e-4, 1.92e-4], &field);
        let flows = solve_flow(&g, &mp);
        let pts = vec![[1.75e-4, 9.6e-5, 9.6e-5]];

        let st_early = solve_drug_at_time(&g, &flows, &pts, &mp, &dp, 1.0);
        let st_late = solve_drug_at_time(&g, &flows, &pts, &mp, &dp, 1800.0);
        // Zero peritubular clearance at steady state -> bed_extraction == 0, organ_extraction == FF
        assert!(st_late.bed_extraction < 1e-9, "iohexol bed_ext={}", st_late.bed_extraction);
        assert!((st_late.organ_extraction - dp.filtration_fraction).abs() < 1e-6);
        // Transient tissue uptake at t=1 s is below late equilibrium partition ratio Kp = 0.25
        let ratio_early = st_early.cell_c_tissue[0] / st_early.inlet_c_plasma;
        let ratio_late = st_late.cell_c_tissue[0] / st_late.inlet_c_plasma;
        assert!(ratio_early < dp.kp);
        assert!((ratio_late - dp.kp).abs() / dp.kp < 0.03, "ratio_late={} kp={}", ratio_late, dp.kp);
    }

    #[test]
    fn viewer_eval_and_drawn_bed_xi_match_physics() {
        // 1. Check all 3 compounds x 2 organs x 2 subjects at 5 min, 1 h, 6 h
        for comp in [DrugCompound::Propranolol, DrugCompound::Metformin, DrugCompound::Iohexol] {
            for is_liver in [true, false] {
                for male in [false, true] {
                    let e5 = viewer_eval(comp, is_liver, male, 300.0);
                    let e60 = viewer_eval(comp, is_liver, male, 3600.0);
                    let e360 = viewer_eval(comp, is_liver, male, 21_600.0);
                    assert!(e5.c_p_in_mg_l > e60.c_p_in_mg_l && e60.c_p_in_mg_l > e360.c_p_in_mg_l);
                    assert!(e5.c_max_plasma_mg_l > 0.0 && e5.c_max_cell_mg_l > 0.0);
                }
            }
        }
        // Female has smaller Vd (60 kg vs 73 kg) -> higher initial plasma concentration for the same IV dose
        let f_prop = viewer_eval(DrugCompound::Propranolol, true, false, 300.0);
        let m_prop = viewer_eval(DrugCompound::Propranolol, true, true, 300.0);
        assert!(f_prop.c_p_in_mg_l > m_prop.c_p_in_mg_l);
        assert!(m_prop.organ_extraction > f_prop.organ_extraction); // male E_H > female E_H

        // 2. Drawn-bed solver on 3 parallel capillaries running from inlet (p=1, f=0) to outlet (p=0, f=1)
        let mut polys = vec![];
        for iy in 0..3 {
            let y = iy as f64 * 25.0e-6;
            let pts: Vec<([f64; 3], f64, f64)> = (0..=8)
                .map(|ix| {
                    let frac = (ix as f64) / 8.0;
                    ([ix as f64 * 25.0e-6, y, 0.0], 1.0 - frac, frac)
                })
                .collect();
            polys.push((pts, 4.0e-6));
        }
        let cells = vec![[20.0e-6, 12.0e-6, 0.0], [100.0e-6, 12.0e-6, 0.0], [180.0e-6, 12.0e-6, 0.0]];
        let mp = MicroParams::liver_male();
        let (pxi, cxi) = solve_drawn_bed_xi(&polys, &cells, &mp, 1.0e-6);
        assert_eq!(pxi.len(), 3);
        assert_eq!(cxi.len(), 3);
        // xi must increase monotonically from inlet to outlet along capillaries AND cells
        assert!(pxi[0][0] < pxi[0][4] && pxi[0][4] < pxi[0][8], "cap xi: {:?}", pxi[0]);
        assert!(cxi[0] < cxi[1] && cxi[1] < cxi[2], "cell xi: {:?}", cxi);
        // Check radial lobule tile-boundary consistency: two overlapping radial tiles agree at shared radius
        let r_cv = 25.0e-6_f64;
        let r_out = 500.0e-6_f64;
        let ln_den = (r_out / r_cv).ln();
        let r2_den = r_out * r_out - r_cv * r_cv;
        let mk_radial_tile = |r_lo: f64, r_hi: f64| {
            let mut ps = vec![];
            for k in 0..6 {
                let th = (k as f64) * 0.08;
                let pts: Vec<([f64; 3], f64, f64)> = (0..=10)
                    .map(|i| {
                        let r = r_lo + (r_hi - r_lo) * (i as f64) / 10.0;
                        let pn = ((r / r_cv).ln() / ln_den).clamp(0.0, 1.0);
                        let fv = ((r_out * r_out - r * r) / r2_den).clamp(0.0, 1.0);
                        ([r * th.cos(), r * th.sin(), 0.0], pn, fv)
                    })
                    .collect();
                ps.push((pts, 4.5e-6));
            }
            ps
        };
        let probe = vec![[250.0e-6 * 0.2_f64.cos(), 250.0e-6 * 0.2_f64.sin(), 0.0]];
        let (_, c_inner) = solve_drawn_bed_xi(&mk_radial_tile(80.0e-6, 300.0e-6), &probe, &mp, 1.5e-6);
        let (_, c_outer) = solve_drawn_bed_xi(&mk_radial_tile(200.0e-6, 460.0e-6), &probe, &mp, 1.5e-6);
        assert!(
            (c_inner[0] - c_outer[0]).abs() < 0.04,
            "radial lobule tile boundary seam too large: inner={} outer={}",
            c_inner[0],
            c_outer[0]
        );
    }
    #[test]
    fn custom_sandbox_matches_python_parity_vectors() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../../data/routes/pk/sandbox_vectors.json");
        let txt = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()));
        let root: Value = serde_json::from_str(&txt).expect("valid json");
        let vecs = root["vectors"].as_array().expect("vectors array");
        assert!(vecs.len() >= 12, "expected >= 12 parity vectors");

        let check = |vid: &str, name: &str, got: f64, exp: f64| {
            let tol = 1e-4_f64.max(1e-4 * exp.abs());
            assert!(
                (got - exp).abs() <= tol,
                "sandbox parity mismatch {vid}.{name}: rust={got} python={exp} tol={tol}"
            );
        };

        for v in vecs {
            let vid = v["id"].as_str().unwrap();
            let is_liv = v["is_liver"].as_bool().unwrap();
            let male = v["male"].as_bool().unwrap();
            let t_s = v["t_s"].as_f64().unwrap();
            let spec: CustomDrugSpec = serde_json::from_value(v["spec"].clone())
                .unwrap_or_else(|e| panic!("{vid}: spec deserialize failed: {e}"));
            let _ = spec.validate().unwrap_or_else(|e| panic!("{vid}: validate failed: {e}"));
            let got = viewer_eval_custom(&spec, is_liv, male, t_s);
            let exp = &v["expected"];
            check(vid, "c_p_in_mg_l", got.eval.c_p_in_mg_l, exp["c_p_in_mg_l"].as_f64().unwrap());
            check(vid, "cell_scale_mg_l", got.eval.cell_scale_mg_l, exp["cell_scale_mg_l"].as_f64().unwrap());
            check(vid, "distal_scale_mg_l", got.eval.distal_scale_mg_l, exp["distal_scale_mg_l"].as_f64().unwrap());
            check(vid, "lumen_scale_mg_l", got.eval.lumen_scale_mg_l, exp["lumen_scale_mg_l"].as_f64().unwrap());
            check(vid, "lambda_cap", got.eval.lambda_cap, exp["lambda_cap"].as_f64().unwrap());
            check(vid, "lambda_cell", got.eval.lambda_cell, exp["lambda_cell"].as_f64().unwrap());
            check(vid, "c_ref_mg_l", got.eval.c_ref_mg_l, exp["c_ref_mg_l"].as_f64().unwrap());
            check(vid, "organ_extraction", got.eval.organ_extraction, exp["organ_extraction"].as_f64().unwrap());
            check(vid, "t_half_h", got.eval.t_half_h, exp["t_half_h"].as_f64().unwrap());
            check(vid, "cl_tot_mL_min", got.cl_tot_mL_min, exp["cl_tot_mL_min"].as_f64().unwrap());
            check(vid, "cl_h_mL_min", got.cl_h_mL_min, exp["cl_h_mL_min"].as_f64().unwrap());
            check(vid, "cl_r_mL_min", got.cl_r_mL_min, exp["cl_r_mL_min"].as_f64().unwrap());
            check(vid, "f_oral", got.f_oral, exp["f_oral"].as_f64().unwrap());
            check(vid, "cmax_mg_l", got.cmax_mg_l, exp["cmax_mg_l"].as_f64().unwrap());
            check(vid, "tmax_h", got.tmax_h, exp["tmax_h"].as_f64().unwrap());
            check(vid, "auc_inf_mg_h_l", got.auc_inf_mg_h_l, exp["auc_inf_mg_h_l"].as_f64().unwrap());
            check(vid, "flow_scale", got.flow_scale, exp["flow_scale"].as_f64().unwrap());
            check(vid, "flow_scale_hepatic", got.flow_scale_hepatic, exp["flow_scale_hepatic"].as_f64().unwrap());
            check(vid, "flow_scale_renal", got.flow_scale_renal, exp["flow_scale_renal"].as_f64().unwrap());
            check(vid, "gfr_mL_min", got.gfr_mL_min, exp["gfr_mL_min"].as_f64().unwrap());
        }

        // Fix #1: Same hepatic_stenosis_pct=80 patient gives IDENTICAL systemic PK regardless of organ in view
        let mut hs = CustomDrugSpec::default();
        hs.dose_mg = 10.0; hs.fu_p = 0.13; hs.r_b = 0.867; hs.clint_liver_mL_min_g = 7.0613; hs.f_reab = 1.0; hs.vd_L_kg = 3.1;
        hs.hepatic_stenosis_pct = 80.0;
        let ev_l = viewer_eval_custom(&hs, true, true, 1800.0);
        let ev_k = viewer_eval_custom(&hs, false, true, 1800.0);
        assert!((ev_l.cl_tot_mL_min - ev_k.cl_tot_mL_min).abs() < 1e-12);
        assert!((ev_l.eval.t_half_h - ev_k.eval.t_half_h).abs() < 1e-12);
        assert!((ev_l.eval.c_p_in_mg_l - ev_k.eval.c_p_in_mg_l).abs() < 1e-12);
        assert!((ev_l.flow_scale - 0.42).abs() < 1e-3);
        assert!((ev_k.flow_scale - 1.00).abs() < 1e-3);

        // Fix #2: 2x weight scales metformin renal clearance by 2^0.75 (not bw^1.5)
        let mut met = CustomDrugSpec::default();
        met.dose_mg = 500.0; met.fu_p = 1.0; met.r_b = 1.04; met.clint_kidney_mL_min_g = 2.4875; met.vd_L_kg = 0.64;
        let m1 = viewer_eval_custom(&met, false, true, 3600.0);
        met.weight_kg = 146.0;
        let m2 = viewer_eval_custom(&met, false, true, 3600.0);
        assert!(((m2.cl_r_mL_min / m1.cl_r_mL_min) - 2.0_f64.powf(0.75)).abs() < 1e-3);

        // Fix #3: Unified invalid rejections (age=0, weight<20, weight>300, hct<0.1, stenosis>95, NaN)
        for bad in [
            { let mut s = CustomDrugSpec::default(); s.dose_mg = -1.0; s },
            { let mut s = CustomDrugSpec::default(); s.dose_mg = f64::NAN; s },
            { let mut s = CustomDrugSpec::default(); s.fu_p = 1.5; s },
            { let mut s = CustomDrugSpec::default(); s.age_years = 0.0; s },
            { let mut s = CustomDrugSpec::default(); s.weight_kg = 10.0; s },
            { let mut s = CustomDrugSpec::default(); s.weight_kg = 400.0; s },
            { let mut s = CustomDrugSpec::default(); s.hct = 0.05; s },
            { let mut s = CustomDrugSpec::default(); s.hepatic_stenosis_pct = 98.0; s },
            { let mut s = CustomDrugSpec::default(); s.renal_stenosis_pct = -2.0; s },
            { let mut s = CustomDrugSpec::default(); s.hepatic_impairment = "child_pugh_d".into(); s },
        ] {
            assert!(bad.validate().is_err(), "expected Err for {:?}", bad);
        }

        // Fix #4: Known mismatch badge on midazolam preset
        let mut mid = CustomDrugSpec::default();
        mid.preset_source = "midazolam".into();
        mid.user_edited = false;
        let (st, lbl) = mid.validation_badge();
        assert_eq!(st, "known_mismatch");
        assert!(lbl.contains("Known mismatch") && lbl.contains("disease RATIOS"));
    }
}
