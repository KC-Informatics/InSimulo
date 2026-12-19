//! Tissue-scale capillary oxygen transport, Krogh-Erlang radial diffusion, and L4 viewer overlay.
//!
//! Shares the exact 1D Hill-curve axial advection + radial Krogh-Erlang diffusion + Michaelis-Menten
//! consumption physics of `sim/micro/oxygen_ischaemia.py` and `data/routes/tissue/oxygen_organs.json`.
//!
//! Hybrid viewer design (matching `drugflow.rs`):
//!   - **Tile worker (once per tile, < ~1.5 ms)**: computes each drawn capillary vertex's axial flow
//!     coordinate `s in [0, 1]` and each drawn cell/fibre vertex's `[s_nearest, d_cap / R_k]` from
//!     the tile's *actual drawn capillary polylines*. Stored in non-canonical `Batch.o2_coord` so
//!     all test-vector checksums (`kidney_vectors`, `heart_vectors`) stay bit-identical.
//!   - **Viewer (once per frame, ~3 us)**: solves the exact nonlinear 1D Hill + Krogh ODE for the
//!     active organ, subject (`female_ref` / `male_ref`), and flow scenario (`normal` / `reduced` /
//!     `severe`), passing 4 blood PO2 knots + radial Krogh constants in `DrawU` (`o2_blood`, `o2_rad`).
//!     Switching scenarios or toggling the layer is instantaneous at 60 fps with zero tile rebuild.

use super::batch::{Batch, Prim};

// ---------------------------------------------------------------------------
// Sourced physiological constants (matching microcirc.json & oxygen_organs.json)
// ---------------------------------------------------------------------------
/// Standard human haemoglobin P50 at pH 7.40, 37 C (Severinghaus 1979, PMID 35496).
pub const HILL_P50: f64 = 26.8;
/// Standard human haemoglobin Hill exponent (Severinghaus 1979; Dash & Bassingthwaighte 2010).
pub const HILL_N: f64 = 2.7;
/// Henry's law O2 solubility in blood at 37 C [mL O2 / (mL blood * mmHg)].
pub const ALPHA_B: f64 = 3.0e-5;
/// O2 binding capacity per mL of packed RBCs (15 g/dL Hb * 1.34 / 0.43 Hct; ICRP 89).
pub const O2_PER_ML_RBC: f64 = 0.46744186;
/// Krogh tissue diffusion constant K = D_O2 * alpha_t [m^2 / (s * mmHg)] (Bentley, Meng & Pittman 1993).
pub const KROGH_K: f64 = 7.23e-14;
/// Intravascular RBC-to-capillary-wall mass-transfer Nusselt number (Hellums 1977; Secomb et al. 2004).
pub const NU_IV: f64 = 1.8;
/// Mitochondrial apparent Michaelis-Menten Km [mmHg] (Secomb et al. 2004, PMID 15636112).
pub const KM_MITO: f64 = 1.0;
/// Cellular hypoxia / HIF-1alpha threshold [mmHg] (Carreau et al. 2011, PMID 21251211).
pub const P_HYPOXIA: f64 = 10.0;
/// Severe hypoxia / oxidative phosphorylation impairment threshold [mmHg] (Carreau et al. 2011).
pub const P_SEVERE: f64 = 5.0;
/// Half-maximal myocardial contractile PO2 [mmHg] (Rumsey et al. 1990; Wittenberg & Wittenberg 1989).
pub const P_CONTRACT_HALF: f64 = 4.0;
/// Standard soft-tissue density [g / mL] (ICRP 89).
pub const TISSUE_RHO: f64 = 1.05;
/// Myoglobin P50 at 37 C, pH 7.0 (Schenkman et al. 1997 J Appl Physiol 82:86, PMID 9029202;
/// human Mb Rossi-Fanelli & Antonini 1958; used in Richardson et al. 1995 J Clin Invest 96:1916).
pub const MB_P50: f64 = 2.39;
/// Myoglobin Kirchhoff facilitation pressure P_fac = D_Mb * C_Mb,cyt / K_O2 [mmHg] in human skeletal muscle:
/// 4.7 mg/g wet wt (Moller & Sylven 1981 PMID 7313529), D_Mb = 2.16e-11 m^2/s at 37 C (Papadopoulos 2001 PMID 11320218, rat soleus FRAP).
pub const MB_PFAC_SKELETAL: f64 = 2.5838;
/// Myoglobin Kirchhoff facilitation pressure [mmHg] in human LV myocardium:
/// ~40% of untrained skeletal muscle = 1.9 mg/g wet wt (Sylven, Jansson & Book 1984 PMID 6744365), D_Mb = 1.98e-11 m^2/s (Papadopoulos 2001, rat cardiomyocyte FRAP).
pub const MB_PFAC_HEART: f64 = 0.9575;
/// Human vastus lateralis anatomical Krogh radius (~400 cap/mm^2, Brodal et al. 1977 PMID 879309).
pub const SKELETAL_RK_ANAT_UM: f64 = 28.2;
/// Half-saturation (on flow_scale - 1) of the effective exchange-area shrink toward the anatomical Krogh radius.
/// MODEL CHOICE, not measured (see sim/micro/oxygen_ischaemia.py; rat data show most capillaries flow at rest).
pub const SKELETAL_RECRUIT_K: f64 = 2.0;
/// Effective capillary-to-sarcolemma transfer coefficient for skeletal muscle. FITTED to working-leg venous SO2
/// 20-30 % and Richardson 1995's 3-5 mmHg fibre PO2; not a published Nusselt number (those are several times larger).
pub const SKELETAL_NU_IV: f64 = 0.52;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OxygenOrgan {
    Liver,
    KidneyCortex,
    Heart,
    BrainCortex,
    SkeletalMuscle,
    SmallIntestine,
    Skin,
    GenericVascular,
}

impl OxygenOrgan {
    pub const COUNT: usize = 8;

    #[inline]
    pub fn index(self) -> usize {
        self as usize
    }

    pub fn from_generator_id(id: &str) -> Option<Self> {
        if id == "tissue.liver.l4" || id == "tissue.liver.l3" {
            Some(Self::Liver)
        } else if id == "kidney.l4.glomerulus_and_tubule_wall" {
            Some(Self::KidneyCortex)
        } else if id == "heart.l4.cardiomyocyte_and_capillary"
            || id.starts_with("tissue.myocardium_")
        {
            Some(Self::Heart)
        } else if id.starts_with("tissue.cortex.")
            || id.starts_with("tissue.cerebellum.")
            || id.starts_with("tissue.brain_nucleus.")
            || id.starts_with("tissue.white_matter.")
            || id.starts_with("tissue.spinal_cord.")
        {
            Some(Self::BrainCortex)
        } else if id.starts_with("tissue.skeletal_muscle.") {
            Some(Self::SkeletalMuscle)
        } else if id.starts_with("tissue.small_intestine.")
            || id.starts_with("tissue.colon.")
            || id.starts_with("tissue.stomach.")
            || id.starts_with("tissue.esophagus.")
            || id.starts_with("tissue.anal_canal.")
            || id.starts_with("tissue.gallbladder.")
        {
            Some(Self::SmallIntestine)
        } else if id == "skin.l4.epidermis_cells" || id.starts_with("tissue.nipple.") {
            Some(Self::Skin)
        } else if id.starts_with("tissue.") {
            Some(Self::GenericVascular)
        } else {
            None
        }
    }

    pub fn id(self) -> &'static str {
        match self {
            Self::Liver => "liver",
            Self::KidneyCortex => "kidney_cortex",
            Self::Heart => "heart",
            Self::BrainCortex => "brain_cortex",
            Self::SkeletalMuscle => "skeletal_muscle",
            Self::SmallIntestine => "small_intestine",
            Self::Skin => "skin",
            Self::GenericVascular => "generic_vascular",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Liver => "Liver (sinusoids & hepatocytes)",
            Self::KidneyCortex => "Kidney cortex (peritubular & tubules)",
            Self::Heart => "Heart LV (myocardial capillaries & myocytes)",
            Self::BrainCortex => "Brain cortex (capillaries & neurons)",
            Self::SkeletalMuscle => "Skeletal muscle (capillaries & fibres)",
            Self::SmallIntestine => "Small intestine (mucosal plexus & enterocytes)",
            Self::Skin => "Skin (papillary loops & epidermis)",
            Self::GenericVascular => "Vascular tissue (capillaries & parenchyma)",
        }
    }

    /// Reference capillary Krogh cylinder outer radius R_k [m] and functional arteriole-to-venule path length L_c [m].
    pub fn geometry_m(self) -> (f64, f64) {
        let p = self.params(true);
        (p.r_k_um * 1e-6, p.cap_path_um * 1e-6)
    }

    /// Sourced per-organ, per-subject L1-driven parameters (matching `data/routes/tissue/oxygen_organs.json`).
    pub fn params(self, male: bool) -> OrganO2Params {
        match (self, male) {
            (Self::Liver, false) => OrganO2Params {
                perfusion_ml_100g_min: 79.13,
                vo2_ml_100g_min: 2.90,
                r_c_um: 4.5,
                r_k_um: 14.0,
                r_k_anat_um: 14.0,
                inlet_po2_mmhg: 60.5,
                precap_o2_frac: 0.0,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 300.0,
            },
            (Self::Liver, true) => OrganO2Params {
                perfusion_ml_100g_min: 73.59,
                vo2_ml_100g_min: 2.90,
                r_c_um: 4.5,
                r_k_um: 14.0,
                r_k_anat_um: 14.0,
                inlet_po2_mmhg: 63.0,
                precap_o2_frac: 0.0,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 300.0,
            },
            (Self::KidneyCortex, false) => OrganO2Params {
                perfusion_ml_100g_min: 270.82,
                vo2_ml_100g_min: 6.33,
                r_c_um: 4.0,
                r_k_um: 24.0,
                r_k_anat_um: 24.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.0,
                av_shunt_po2_drop_mmhg: 37.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 350.0,
            },
            (Self::KidneyCortex, true) => OrganO2Params {
                perfusion_ml_100g_min: 334.97,
                vo2_ml_100g_min: 6.33,
                r_c_um: 4.0,
                r_k_um: 24.0,
                r_k_anat_um: 24.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.0,
                av_shunt_po2_drop_mmhg: 37.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 350.0,
            },
            (Self::Heart, false) => OrganO2Params {
                perfusion_ml_100g_min: 84.09,
                vo2_ml_100g_min: 9.80,
                r_c_um: 2.6,
                r_k_um: 12.5,
                r_k_anat_um: 12.5,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.06,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: MB_PFAC_HEART,
                nu_iv: NU_IV,
                cap_path_um: 600.0,
            },
            (Self::Heart, true) => OrganO2Params {
                perfusion_ml_100g_min: 72.74,
                vo2_ml_100g_min: 9.80,
                r_c_um: 2.6,
                r_k_um: 12.5,
                r_k_anat_um: 12.5,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.06,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: MB_PFAC_HEART,
                nu_iv: NU_IV,
                cap_path_um: 600.0,
            },
            (Self::BrainCortex, false) => OrganO2Params {
                perfusion_ml_100g_min: 57.32,
                vo2_ml_100g_min: 4.6575,
                r_c_um: 3.0,
                r_k_um: 25.0,
                r_k_anat_um: 25.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.50,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 350.0,
            },
            (Self::BrainCortex, true) => OrganO2Params {
                perfusion_ml_100g_min: 65.98,
                vo2_ml_100g_min: 4.6575,
                r_c_um: 3.0,
                r_k_um: 25.0,
                r_k_anat_um: 25.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.50,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 350.0,
            },
            (Self::SkeletalMuscle, false) => OrganO2Params {
                perfusion_ml_100g_min: 2.88,
                vo2_ml_100g_min: 0.28,
                r_c_um: 3.5,
                r_k_um: 55.0,
                r_k_anat_um: SKELETAL_RK_ANAT_UM,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.67,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: MB_PFAC_SKELETAL,
                nu_iv: SKELETAL_NU_IV,
                cap_path_um: 750.0,
            },
            (Self::SkeletalMuscle, true) => OrganO2Params {
                perfusion_ml_100g_min: 3.11,
                vo2_ml_100g_min: 0.28,
                r_c_um: 3.5,
                r_k_um: 55.0,
                r_k_anat_um: SKELETAL_RK_ANAT_UM,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.67,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: MB_PFAC_SKELETAL,
                nu_iv: SKELETAL_NU_IV,
                cap_path_um: 750.0,
            },
            (Self::SmallIntestine, false) => OrganO2Params {
                perfusion_ml_100g_min: 64.25,
                vo2_ml_100g_min: 1.60,
                r_c_um: 3.5,
                r_k_um: 28.0,
                r_k_anat_um: 28.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.10,
                av_shunt_po2_drop_mmhg: 14.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 350.0,
            },
            (Self::SmallIntestine, true) => OrganO2Params {
                perfusion_ml_100g_min: 69.05,
                vo2_ml_100g_min: 1.60,
                r_c_um: 3.5,
                r_k_um: 28.0,
                r_k_anat_um: 28.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.10,
                av_shunt_po2_drop_mmhg: 14.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 350.0,
            },
            (Self::Skin, false) => OrganO2Params {
                perfusion_ml_100g_min: 9.14,
                vo2_ml_100g_min: 0.25,
                r_c_um: 4.0,
                r_k_um: 45.0,
                r_k_anat_um: 45.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.0,
                av_shunt_po2_drop_mmhg: 55.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 300.0,
            },
            (Self::Skin, true) => OrganO2Params {
                perfusion_ml_100g_min: 8.04,
                vo2_ml_100g_min: 0.25,
                r_c_um: 4.0,
                r_k_um: 45.0,
                r_k_anat_um: 45.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.0,
                av_shunt_po2_drop_mmhg: 55.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 300.0,
            },
            (Self::GenericVascular, false) => OrganO2Params {
                perfusion_ml_100g_min: 15.0,
                vo2_ml_100g_min: 0.90,
                r_c_um: 3.5,
                r_k_um: 30.0,
                r_k_anat_um: 30.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.25,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 400.0,
            },
            (Self::GenericVascular, true) => OrganO2Params {
                perfusion_ml_100g_min: 16.0,
                vo2_ml_100g_min: 0.90,
                r_c_um: 3.5,
                r_k_um: 30.0,
                r_k_anat_um: 30.0,
                inlet_po2_mmhg: 95.0,
                precap_o2_frac: 0.25,
                av_shunt_po2_drop_mmhg: 0.0,
                mb_p_fac_mmhg: 0.0,
                nu_iv: NU_IV,
                cap_path_um: 400.0,
            },
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct OrganO2Params {
    pub perfusion_ml_100g_min: f64,
    pub vo2_ml_100g_min: f64,
    pub r_c_um: f64,
    pub r_k_um: f64,
    pub r_k_anat_um: f64,
    pub inlet_po2_mmhg: f64,
    pub precap_o2_frac: f64,
    pub av_shunt_po2_drop_mmhg: f64,
    pub cap_path_um: f64,
    pub mb_p_fac_mmhg: f64,
    pub nu_iv: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OxygenScenario {
    Normal,
    Reduced,
    Severe,
}

impl OxygenScenario {
    pub const ALL: [Self; 3] = [Self::Normal, Self::Reduced, Self::Severe];

    #[inline]
    pub fn index(self) -> usize {
        self as usize
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "normal" | "rest" | "100" | "baseline" => Some(Self::Normal),
            "reduced" | "stenosis" | "25" | "ischaemia" | "ischemia" => Some(Self::Reduced),
            "severe" | "occlusion" | "10" | "mi" => Some(Self::Severe),
            _ => None,
        }
    }

    pub fn id(self) -> &'static str {
        match self {
            Self::Normal => "normal",
            Self::Reduced => "reduced",
            Self::Severe => "severe",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Normal => "Normal (100% flow)",
            Self::Reduced => "Reduced flow (25%)",
            Self::Severe => "Severe ischaemia (10%)",
        }
    }

    pub fn flow_scale(self) -> f64 {
        match self {
            Self::Normal => 1.0,
            Self::Reduced => 0.25,
            Self::Severe => 0.10,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct ViewerO2Eval {
    pub organ: OxygenOrgan,
    pub scenario: OxygenScenario,
    pub male: bool,
    pub flow_scale: f64,
    /// O2 use as a multiple of rest actually used (the drive's, or the one matched to the L1 bed's extraction)
    pub demand_scale: f64,
    pub blood_knots_mmhg: [f32; 4],
    pub dp_wall_mmhg: f32,
    pub k_krogh_mmhg: f32,
    pub rc_over_rk: f32,
    pub p_max_mmhg: f32,
    pub p_cap_in_mmhg: f64,
    pub p_cap_out_mmhg: f64,
    pub so2_in_pct: f64,
    pub so2_venous_pct: f64,
    pub tissue_po2_mean_mmhg: f64,
    pub tissue_po2_inlet_mmhg: f64,
    pub tissue_po2_outlet_mmhg: f64,
    pub hypoxic_frac_10: f64,
    pub severe_frac_5: f64,
    pub aerobic_viable_frac: f64,
    pub mb_p_fac_mmhg: f32,
    pub mb_sat_mean_pct: f64,
}

#[inline]
pub fn hill_so2(po2: f64) -> f64 {
    if po2 <= 0.0 {
        return 0.0;
    }
    let pn = po2.powf(HILL_N);
    pn / (pn + HILL_P50.powf(HILL_N))
}

#[inline]
pub fn blood_o2_content(po2: f64, hct: f64) -> f64 {
    let p = po2.max(0.0);
    ALPHA_B * p + (hct * O2_PER_ML_RBC) * hill_so2(p)
}

pub fn po2_from_content(c_o2: f64, hct: f64) -> f64 {
    if c_o2 <= 0.0 {
        return 0.0;
    }
    let c_hb = hct * O2_PER_ML_RBC;
    let p50n = HILL_P50.powf(HILL_N);
    let mut p = if c_o2 >= c_hb {
        (c_o2 - c_hb) / ALPHA_B
    } else {
        let s = (c_o2 / c_hb.max(1e-12)).clamp(1e-6, 0.995);
        HILL_P50 * (s / (1.0 - s)).powf(1.0 / HILL_N)
    }
    .max(1e-6);
    let mut lo = 0.0f64;
    let mut hi = (c_o2 / ALPHA_B + 100.0).max(600.0);
    for _ in 0..18 {
        let pn = p.powf(HILL_N);
        let denom = pn + p50n;
        let f = ALPHA_B * p + c_hb * (pn / denom) - c_o2;
        if f.abs() < 1e-12 {
            return p;
        }
        if f < 0.0 {
            lo = p;
        } else {
            hi = p;
        }
        let ds_dp = HILL_N * p50n * p.powf(HILL_N - 1.0) / (denom * denom);
        let df = ALPHA_B + c_hb * ds_dp;
        let p_new = p - f / df.max(1e-15);
        p = if p_new > lo && p_new < hi { p_new } else { 0.5 * (lo + hi) };
    }
    // At the binding capacity the dissolved-only seed approaches zero.
    // Newton can oscillate for the entire iteration budget. The content
    // curve is increasing, so finish on the retained sign bracket.
    for _ in 0..80 {
        let mid = lo + (hi - lo) * 0.5;
        if mid == lo || mid == hi {
            return mid;
        }
        let value = blood_o2_content(mid, hct);
        if value == c_o2 {
            return mid;
        } else if value < c_o2 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo + (hi - lo) * 0.5
}

#[inline]
fn krogh_radial_geom(r: f64, r_c: f64, r_eff: f64) -> f64 {
    let rr = r.max(r_c);
    2.0 * r_eff * r_eff * (rr / r_c).ln() - (rr * rr - r_c * r_c)
}

#[inline]
pub fn mb_phi(p: f64, p_fac: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    if p_fac <= 0.0 {
        return p;
    }
    p + p_fac * (p / (p + MB_P50))
}

#[inline]
pub fn mb_inv_phi(psi: f64, p_fac: f64) -> f64 {
    if psi <= 0.0 {
        return 0.0;
    }
    if p_fac <= 0.0 {
        return psi;
    }
    let b = psi - MB_P50 - p_fac;
    0.5 * (b + (b * b + 4.0 * MB_P50 * psi).sqrt())
}

#[inline]
pub fn effective_r_k_um(r_k_rest_um: f64, r_k_anat_um: f64, flow_scale: f64) -> f64 {
    if flow_scale <= 1.0 || r_k_anat_um <= 0.0 || r_k_anat_um >= r_k_rest_um {
        return r_k_rest_um;
    }
    let f0 = (r_k_anat_um / r_k_rest_um).powi(2);
    let df = flow_scale - 1.0;
    let f_rec = f0 + (1.0 - f0) * (df / (df + SKELETAL_RECRUIT_K));
    r_k_rest_um * (f0 / f_rec).sqrt()
}

#[inline]
fn krogh_outer_oxygenated(p_blood: f64, r_eff: f64, r_c: f64, m0: f64, nu_iv: f64, mb_p_fac: f64) -> bool {
    if r_eff <= r_c || m0 <= 0.0 {
        return p_blood >= 0.0;
    }
    let dp_wall = m0 * (r_eff * r_eff - r_c * r_c) / (2.0 * KROGH_K * nu_iv);
    let p_wall = p_blood - dp_wall;
    if p_wall <= 0.0 {
        return false;
    }
    let dp_rad = (m0 / (4.0 * KROGH_K)) * krogh_radial_geom(r_eff, r_c, r_eff);
    dp_rad <= mb_phi(p_wall, mb_p_fac)
}

fn solve_anoxic_radius(p_blood: f64, r_c: f64, r_k: f64, m0: f64, nu_iv: f64, mb_p_fac: f64) -> f64 {
    if p_blood <= 0.0 {
        return r_c;
    }
    if m0 <= 0.0 || krogh_outer_oxygenated(p_blood, r_k, r_c, m0, nu_iv, mb_p_fac) {
        return r_k;
    }
    let (mut lo, mut hi) = (r_c, r_k);
    for _ in 0..24 {
        let mid = 0.5 * (lo + hi);
        if krogh_outer_oxygenated(p_blood, mid, r_c, m0, nu_iv, mb_p_fac) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

fn krogh_profile(p_blood: f64, r_c: f64, r_k: f64, m0: f64, nu_iv: f64, mb_p_fac: f64) -> (f64, f64, f64, f64, f64, f64) {
    if p_blood <= 1e-6 {
        return (0.0, 0.0, 1.0, 1.0, 0.0, 0.0);
    }
    const N_RAD: usize = 16;
    let r_eff = solve_anoxic_radius(p_blood, r_c, r_k, m0, nu_iv, mb_p_fac);
    let u0 = r_c * r_c;
    let u1 = r_k * r_k;
    let u_eff = r_eff * r_eff;
    if u_eff <= u0 + 1e-18 || u1 <= u0 + 1e-18 {
        return (0.0, 0.0, 1.0, 1.0, 0.0, 0.0);
    }
    let f_ox = ((u_eff - u0) / (u1 - u0)).clamp(0.0, 1.0);
    let dp_wall = m0 * (u_eff - u0) / (2.0 * KROGH_K * nu_iv);
    let p_wall = (p_blood - dp_wall).max(0.0);
    let psi_wall = mb_phi(p_wall, mb_p_fac);
    let du = (u_eff - u0) / N_RAD as f64;
    let (mut sum_m, mut sum_p, mut sum_h10, mut sum_h5, mut sum_con, mut sum_mb) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for j in 0..N_RAD {
        let u = u0 + (j as f64 + 0.5) * du;
        let r = u.sqrt();
        let dp_r = (m0 / (4.0 * KROGH_K)) * krogh_radial_geom(r, r_c, r_eff);
        let p = mb_inv_phi((psi_wall - dp_r).max(0.0), mb_p_fac);
        sum_p += p;
        if p > 0.0 {
            sum_m += p / (p + KM_MITO);
            let p2 = p * p;
            sum_con += p2 / (p2 + P_CONTRACT_HALF * P_CONTRACT_HALF);
            if mb_p_fac > 0.0 {
                sum_mb += p / (p + MB_P50);
            }
        }
        if p < P_HYPOXIA {
            sum_h10 += 1.0;
        }
        if p < P_SEVERE {
            sum_h5 += 1.0;
        }
    }
    let inv = f_ox / N_RAD as f64;
    (
        sum_m * inv,
        sum_p * inv,
        (1.0 - f_ox) + sum_h10 * inv,
        (1.0 - f_ox) + sum_h5 * inv,
        sum_con * inv,
        sum_mb * inv,
    )
}

/// What drives an organ's oxygen when a whole-body (L1) scenario plays: its blood flow and its oxygen use as multiples
/// of rest, and the blood's haematocrit (None: the subject's resting value).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct O2Drive {
    pub flow_scale: f64,
    pub demand_scale: f64,
    pub hct: Option<f64>,
    /// The L1 bed the organ sits in, when the scenario carries its oxygen use: then `demand_scale` is replaced by the
    /// bed's own change in O2 use, capped at the extraction limit (see `viewer_eval_o2_drive`).
    pub l1: Option<L1Bed>,
}

/// An L1 compartment at rest and now: blood flow (mL/min), O2 use (mL/min) and the L1 model's own haematocrit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct L1Bed {
    pub q0: f64,
    pub q: f64,
    pub vo2_0: f64,
    pub vo2: f64,
    pub hct0: f64,
    pub hct: f64,
}

/// Arterial PO2 used to turn an L1 bed's flow and O2 use into an extraction fraction (mmHg)
const L1_ART_PO2: f64 = 95.0;
/// Highest O2 extraction a tissue bed reaches: maximal working-leg extraction is 85-90 % (Knight et al. 1992, J Appl
/// Physiol 73:1114; Calbet et al. 2007, J Appl Physiol 103:969).
pub const E_MAX: f64 = 0.90;

impl L1Bed {
    /// O2 extraction fraction (O2 use / O2 delivered) at rest and now, with the L1 model's haematocrit
    pub fn extraction(&self) -> Option<(f64, f64)> {
        let ca0 = blood_o2_content(L1_ART_PO2, self.hct0);
        let ca = blood_o2_content(L1_ART_PO2, self.hct);
        let (e0, e1) = (self.vo2_0 / (self.q0 * ca0), self.vo2 / (self.q * ca));
        (e0.is_finite() && e1.is_finite() && e0 > 0.0 && e0 < 1.0 && e1 >= 0.0).then_some((e0, e1.min(0.99)))
    }
}

/// A capillary piece whose blood loses more than half its O2 is split this many ways, up to `SUB_DEPTH` levels
/// (as `SUB_SPLIT` / `SUB_DEPTH` in sim/micro/oxygen_ischaemia.py): scoring the piece at its mid content called the
/// tissue oxygenated over the whole piece when the O2 ran out in its first part, a floor of one piece's worth of
/// oxygenated tissue at any low flow (4.6 % of heart muscle contracting at 0.4 % flow with 16 pieces).
const SUB_SPLIT: usize = 8;
const SUB_DEPTH: u32 = 3;

struct CapStep {
    hct: f64,
    r_c: f64,
    r_k: f64,
    m_cap: f64,
    rate_scale: f64,
    nu_iv: f64,
    mb_p_fac: f64,
}

impl CapStep {
    fn step(&self, c_in: f64, h: f64) -> f64 {
        if c_in <= 1e-12 {
            return 0.0;
        }
        let (mut lo, mut hi) = (0.0, c_in);
        for _ in 0..18 {
            let mid = 0.5 * (lo + hi);
            let (m_mid, _, _, _, _, _) = krogh_profile(
                po2_from_content(mid, self.hct), self.r_c, self.r_k, self.m_cap, self.nu_iv, self.mb_p_fac
            );
            if mid + h * self.rate_scale * m_mid < c_in {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    fn segment(&self, c_in: f64, h: f64, depth: u32) -> (f64, [f64; 6], Option<[f64; 5]>) {
        let c_out = self.step(c_in, h);
        if depth < SUB_DEPTH && c_out < 0.5 * c_in {
            let mut sums = [0.0; 6];
            let mut c = c_in;
            for _ in 0..SUB_SPLIT {
                let (c2, sub, _) = self.segment(c, h / SUB_SPLIT as f64, depth + 1);
                c = c2;
                for (a, b) in sums.iter_mut().zip(sub) {
                    *a += b;
                }
            }
            return (c, sums, None);
        }
        let (_, t, h10, h5, con, mb) = krogh_profile(
            po2_from_content(0.5 * (c_in + c_out), self.hct), self.r_c, self.r_k, self.m_cap, self.nu_iv, self.mb_p_fac
        );
        (c_out, [h * t, h * h10, h * h5, h * con, h * mb, h], Some([t, h10, h5, con, mb]))
    }
}

/// Evaluate the coupled 1D Hill + radial Krogh-Erlang oxygen model for one organ, subject, and scenario.
/// Runs in ~5 us natively, suitable for per-frame uniform updates in the viewer.
pub fn viewer_eval_o2(organ: OxygenOrgan, male: bool, scenario: OxygenScenario) -> ViewerO2Eval {
    viewer_eval_o2_drive(organ, male, scenario, O2Drive { flow_scale: scenario.flow_scale(), demand_scale: 1.0, hct: None, l1: None })
}

/// The same model driven live by an L1 scenario (flow, oxygen use and haematocrit over time); `scenario` is only the
/// label kept in the result. With flow and demand 1 and no haematocrit it is `viewer_eval_o2(.., Normal)` bit for bit.
pub fn viewer_eval_o2_drive(organ: OxygenOrgan, male: bool, scenario: OxygenScenario, d: O2Drive) -> ViewerO2Eval {
    let sp = organ.params(male);
    let hct_rest = if male { 0.43 } else { 0.38 };
    let hct = d.hct.unwrap_or(hct_rest);
    let flow_scale = d.flow_scale.max(1e-4);
    // With the L1 bed's O2 use: the bed's own change in O2 use, unless that would take this organ past E_MAX. The cell
    // model and the L1 model rest at different extractions (muscle 37-46 % here, 28 % in L1), so at 150 W the legs'
    // O2 use x17 on flow x5.5 would ask the cell model for 117-145 %; there the extraction is held at E_MAX (the L1
    // legs, under-perfused, run at 88 %). Organs whose O2 use the L1 model keeps (kidney, liver, gut) keep it here.
    let demand_scale = match d.l1 {
        Some(b) if b.vo2_0 > 0.0 && b.vo2.is_finite() => {
            let ca_rest = blood_o2_content(sp.inlet_po2_mmhg, hct_rest);
            let ca_now = blood_o2_content(sp.inlet_po2_mmhg, hct);
            let e_rest = (sp.vo2_ml_100g_min / sp.perfusion_ml_100g_min / ca_rest).clamp(1e-4, 0.99);
            let cap = flow_scale * E_MAX.max(e_rest) / e_rest * ca_now / ca_rest;
            (b.vo2 / b.vo2_0).min(cap)
        }
        _ => d.demand_scale,
    };

    let q_eff = (sp.perfusion_ml_100g_min * flow_scale).max(1e-5);
    let m0 = sp.vo2_ml_100g_min * demand_scale.max(0.0) * TISSUE_RHO / 6000.0;
    let q_vol = q_eff * TISSUE_RHO / 6000.0;
    let r_c = sp.r_c_um * 1e-6;
    let r_k = effective_r_k_um(sp.r_k_um, sp.r_k_anat_um, flow_scale) * 1e-6;

    let c_art = blood_o2_content(sp.inlet_po2_mmhg, hct);
    let precap_eff = sp.precap_o2_frac / flow_scale.max(1.0).sqrt();
    let dc_total_ideal = m0 / q_vol;
    let dc_precap = precap_eff * dc_total_ideal;
    let dc_precap_eff = if dc_precap > 0.0 && c_art > 1e-9 {
        let c_floor = blood_o2_content(12.0, hct);
        let avail = (c_art - c_floor).max(0.0);
        avail * (1.0 - (-dc_precap / avail.max(1e-9)).exp())
    } else {
        0.0
    };
    let c_after_precap = (c_art - dc_precap_eff).max(0.0);
    let p_after_precap = po2_from_content(c_after_precap, hct);

    // Smooth, non-clamping A-V diffusive shunt fraction (Welch et al. 2001; Evans et al. 2008).
    // At flow_scale = 1.0, exact resting PO2 drop `av_shunt_po2_drop_mmhg` determines baseline
    // shunted content fraction `f_shunt_0`; under reduced flow, longer cortical transit time raises
    // `f_shunt` smoothly via a saturating Michaelis curve so peritubular inlet PO2 never clamps flat.
    let (p_cap_in, c_cap_in, c_shunted) = if sp.av_shunt_po2_drop_mmhg > 0.0 && c_after_precap > 1e-9 {
        let p_rest_post = (p_after_precap - sp.av_shunt_po2_drop_mmhg).max(5.0);
        let c_rest_post = blood_o2_content(p_rest_post, hct);
        let f_sh0 = ((c_after_precap - c_rest_post) / c_after_precap).clamp(0.0, 0.5);
        let f_sh = f_sh0 / (f_sh0 + (1.0 - f_sh0) * flow_scale.powf(0.45));
        let c_sh = c_after_precap * f_sh;
        let c_in = (c_after_precap - c_sh).max(0.0);
        (po2_from_content(c_in, hct), c_in, c_sh)
    } else {
        (p_after_precap, c_after_precap, 0.0)
    };

    let m_cap = m0 * (1.0 - precap_eff);
    let rate_scale = m_cap / q_vol;
    const N_AX: usize = 48;
    let ds = 1.0 / N_AX as f64;
    let mut c_cur = c_cap_in;
    let mut p_prof = [0.0f64; N_AX + 1];
    p_prof[0] = p_cap_in;

    let (mut sum_tpo2, mut sum_h10, mut sum_h5, mut sum_con, mut sum_mb) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut tpo2_inlet, mut tpo2_outlet) = (0.0, 0.0);
    let cap = CapStep { hct, r_c, r_k, m_cap, rate_scale, nu_iv: sp.nu_iv, mb_p_fac: sp.mb_p_fac_mmhg };
    for i in 0..N_AX {
        let (c_next, sums, leaf) = cap.segment(c_cur, ds, 0);
        let [tpo2_m, h10_m, h5_m, con_m, mb_m] = leaf.unwrap_or([
            sums[0] / sums[5], sums[1] / sums[5], sums[2] / sums[5], sums[3] / sums[5], sums[4] / sums[5]
        ]);
        c_cur = c_next;
        p_prof[i + 1] = po2_from_content(c_cur, hct);
        sum_tpo2 += tpo2_m;
        sum_h10 += h10_m;
        sum_h5 += h5_m;
        sum_con += con_m;
        sum_mb += mb_m;
        if i == 0 {
            tpo2_inlet = tpo2_m;
        }
        if i == N_AX - 1 {
            tpo2_outlet = tpo2_m;
        }
    }

    // For KidneyCortex, keep afferent arterioles & glomerular capillaries (`s in [0, 1/3)`) at true
    // pre-shunt arterial PO2 (95 mmHg at rest -> arterial crimson-gold) while peritubular capillaries
    // (`s in [1/3, 1.0]`) carry post-shunt efferent blood (`knots[1..=3]`).
    let is_kidney = organ == OxygenOrgan::KidneyCortex;
    let p_in_display = if is_kidney {
        (sp.inlet_po2_mmhg - 15.0 * (1.0 - flow_scale.min(1.0))).max(p_cap_in)
    } else {
        p_cap_in
    };
    let knots = if is_kidney {
        [
            p_in_display as f32,
            p_prof[0] as f32,
            p_prof[N_AX / 2] as f32,
            p_prof[N_AX] as f32,
        ]
    } else {
        [
            p_prof[0] as f32,
            p_prof[N_AX / 3] as f32,
            p_prof[(2 * N_AX) / 3] as f32,
            p_prof[N_AX] as f32,
        ]
    };
    // Under low flow, shunted venous blood also loses O2 to hypoxic cortical tissue so renal SvO2
    // drops smoothly and monotonically (exact Welch/ORGAN_O2 value at flow_scale = 1.0).
    let c_ven = c_cur + c_shunted * flow_scale.powf(0.40);
    let p_ven = po2_from_content(c_ven, hct);
    let dp_wall_full = m_cap * (r_k * r_k - r_c * r_c) / (2.0 * KROGH_K * sp.nu_iv);
    let k_krogh = m_cap * r_k * r_k / (4.0 * KROGH_K);

    ViewerO2Eval {
        organ,
        scenario,
        male,
        flow_scale,
        demand_scale,
        blood_knots_mmhg: knots,
        dp_wall_mmhg: dp_wall_full as f32,
        k_krogh_mmhg: k_krogh as f32,
        rc_over_rk: (r_c / r_k) as f32,
        p_max_mmhg: 100.0,
        p_cap_in_mmhg: p_in_display,
        p_cap_out_mmhg: p_prof[N_AX],
        so2_in_pct: hill_so2(p_in_display) * 100.0,
        so2_venous_pct: hill_so2(p_ven) * 100.0,
        tissue_po2_mean_mmhg: sum_tpo2 / N_AX as f64,
        tissue_po2_inlet_mmhg: tpo2_inlet,
        tissue_po2_outlet_mmhg: tpo2_outlet,
        hypoxic_frac_10: sum_h10 / N_AX as f64,
        severe_frac_5: sum_h5 / N_AX as f64,
        aerobic_viable_frac: sum_con / N_AX as f64,
        mb_p_fac_mmhg: sp.mb_p_fac_mmhg as f32,
        mb_sat_mean_pct: if sp.mb_p_fac_mmhg > 0.0 { (sum_mb / N_AX as f64) * 100.0 } else { 0.0 },
    }
}

// ---------------------------------------------------------------------------
// Drawn-geometry tile mapper: capillary segments -> per-vertex/cell [s, rho]
// ---------------------------------------------------------------------------
#[derive(Clone, Copy)]
pub struct CapSeg {
    pub a: [f32; 3],
    pub b: [f32; 3],
    pub sa: f32,
    pub sb: f32,
}

/// Smooth, tile-boundary-consistent axial coordinate `s in [0, 1]` along a periodic
/// arteriole-to-venule supply wave of half-period `path_len_m` along unit direction `flow_dir`.
#[inline]
pub fn periodic_axial_s(world_pos: [f64; 3], flow_dir: [f64; 3], path_len_m: f64) -> f32 {
    let proj = world_pos[0] * flow_dir[0] + world_pos[1] * flow_dir[1] + world_pos[2] * flow_dir[2];
    let phase = std::f64::consts::PI * proj / path_len_m.max(1e-5);
    (0.5 - 0.5 * phase.cos()).clamp(0.0, 1.0) as f32
}

/// Fast 3D spatial grid over drawn capillary segments for O(1) nearest-capillary queries.
pub struct CapSpatialIndex {
    segs: Vec<CapSeg>,
    origin: [f32; 3],
    inv_cell: f32,
    dims: [usize; 3],
    buckets: Vec<Vec<u32>>,
}

impl CapSpatialIndex {
    pub fn build(segs: Vec<CapSeg>, cell_size_m: f32) -> Self {
        if segs.is_empty() {
            return Self { segs, origin: [0.0; 3], inv_cell: 1.0, dims: [0; 3], buckets: vec![] };
        }
        let mut lo = [f32::MAX; 3];
        let mut hi = [f32::MIN; 3];
        for s in &segs {
            for d in 0..3 {
                lo[d] = lo[d].min(s.a[d]).min(s.b[d]);
                hi[d] = hi[d].max(s.a[d]).max(s.b[d]);
            }
        }
        // Adaptively refine cell size on dense capillary beds (e.g. liver sinusoids with 3000+ segs)
        // while capping dims at 24 per axis so spatial lookups stay O(1) with tiny buckets.
        let span = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(hi[2] - lo[2]).max(1e-5);
        let target_cs = if segs.len() > 256 {
            let vol = (hi[0] - lo[0]).max(1e-5) * (hi[1] - lo[1]).max(1e-5) * (hi[2] - lo[2]).max(1e-5);
            ((vol * 3.0 / segs.len() as f32).cbrt()).clamp(span / 22.0, cell_size_m)
        } else {
            cell_size_m
        };
        let cs = target_cs.max(8e-6);
        let inv = 1.0 / cs;
        let mut dims = [1usize; 3];
        for d in 0..3 {
            dims[d] = (((hi[d] - lo[d]) * inv).ceil() as usize + 1).clamp(1, 24);
        }
        let total = dims[0] * dims[1] * dims[2];
        let mut buckets: Vec<Vec<u32>> = vec![Vec::new(); total];
        for (idx, s) in segs.iter().enumerate() {
            let mut c0 = [0usize; 3];
            let mut c1 = [0usize; 3];
            for d in 0..3 {
                let mn = s.a[d].min(s.b[d]);
                let mx = s.a[d].max(s.b[d]);
                c0[d] = (((mn - lo[d]) * inv).floor().max(0.0) as usize).min(dims[d] - 1);
                c1[d] = (((mx - lo[d]) * inv).floor().max(0.0) as usize).min(dims[d] - 1);
            }
            for ix in c0[0]..=c1[0] {
                for iy in c0[1]..=c1[1] {
                    for iz in c0[2]..=c1[2] {
                        buckets[(ix * dims[1] + iy) * dims[2] + iz].push(idx as u32);
                    }
                }
            }
        }
        Self { segs, origin: lo, inv_cell: inv, dims, buckets }
    }

    #[inline]
    fn seg_dist2_s(s: &CapSeg, p: [f32; 3]) -> (f32, f32) {
        let ab = [s.b[0] - s.a[0], s.b[1] - s.a[1], s.b[2] - s.a[2]];
        let ap = [p[0] - s.a[0], p[1] - s.a[1], p[2] - s.a[2]];
        let ab2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
        let t = if ab2 > 1e-18 {
            ((ap[0] * ab[0] + ap[1] * ab[1] + ap[2] * ab[2]) / ab2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let dx = ap[0] - ab[0] * t;
        let dy = ap[1] - ab[1] * t;
        let dz = ap[2] - ab[2] * t;
        (dx * dx + dy * dy + dz * dz, s.sa + (s.sb - s.sa) * t)
    }

    /// Nearest drawn capillary `(axial_s, distance_m)` from tile-local point `p`.
    pub fn nearest(&self, p: [f32; 3]) -> Option<(f32, f32)> {
        if self.segs.is_empty() {
            return None;
        }
        if self.segs.len() <= 48 {
            let mut best_d2 = f32::MAX;
            let mut best_s = 0.5f32;
            for seg in &self.segs {
                let (d2, s) = Self::seg_dist2_s(seg, p);
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_s = s;
                }
            }
            return Some((best_s, best_d2.sqrt()));
        }
        let cell = 1.0 / self.inv_cell;
        let mut c = [0isize; 3];
        let mut d_face = f32::MAX;
        for d in 0..3 {
            let rel = (p[d] - self.origin[d]) * self.inv_cell;
            let ci = (rel.floor() as isize).clamp(0, self.dims[d] as isize - 1);
            c[d] = ci;
            let lo_d = self.origin[d] + (ci as f32) * cell;
            let hi_d = lo_d + cell;
            let df = (p[d] - lo_d).min(hi_d - p[d]).max(0.0);
            if df < d_face {
                d_face = df;
            }
        }
        let mut best_d2 = f32::MAX;
        let mut best_s = 0.5f32;
        // Expanding shell search with exact per-cell AABB lower-bound pruning:
        // any bucket whose AABB is >= best_d2 away is skipped without touching its segments.
        let max_rad = if self.dims[0].max(self.dims[1]).max(self.dims[2]) > 8 { 3 } else { 2 };
        let (ox, oy, oz) = (self.origin[0], self.origin[1], self.origin[2]);
        for rad in 0isize..=max_rad {
            let x0 = (c[0] - rad).max(0) as usize;
            let x1 = (c[0] + rad).min(self.dims[0] as isize - 1) as usize;
            let y0 = (c[1] - rad).max(0) as usize;
            let y1 = (c[1] + rad).min(self.dims[1] as isize - 1) as usize;
            let z0 = (c[2] - rad).max(0) as usize;
            let z1 = (c[2] + rad).min(self.dims[2] as isize - 1) as usize;
            for ix in x0..=x1 {
                let x_lo = ox + (ix as f32) * cell;
                let dx = (x_lo - p[0]).max(0.0).max(p[0] - (x_lo + cell));
                let dx2 = dx * dx;
                if dx2 >= best_d2 {
                    continue;
                }
                let dx_edge = (ix as isize - c[0]).abs() == rad;
                let row_x = ix * self.dims[1];
                for iy in y0..=y1 {
                    let y_lo = oy + (iy as f32) * cell;
                    let dy = (y_lo - p[1]).max(0.0).max(p[1] - (y_lo + cell));
                    let dxy2 = dx2 + dy * dy;
                    if dxy2 >= best_d2 {
                        continue;
                    }
                    let dxy_edge = dx_edge || (iy as isize - c[1]).abs() == rad;
                    let row_xy = (row_x + iy) * self.dims[2];
                    for iz in z0..=z1 {
                        if rad > 0 && !dxy_edge && (iz as isize - c[2]).abs() < rad {
                            continue;
                        }
                        let z_lo = oz + (iz as f32) * cell;
                        let dz = (z_lo - p[2]).max(0.0).max(p[2] - (z_lo + cell));
                        if dxy2 + dz * dz >= best_d2 {
                            continue;
                        }
                        for &si in &self.buckets[row_xy + iz] {
                            let (d2, s) = Self::seg_dist2_s(&self.segs[si as usize], p);
                            if d2 < best_d2 {
                                best_d2 = d2;
                                best_s = s;
                            }
                        }
                    }
                }
            }
            let min_bound = d_face + (rad as f32) * cell;
            if best_d2 <= min_bound * min_bound && best_d2 < f32::MAX {
                return Some((best_s, best_d2.sqrt()));
            }
        }
        if best_d2 < f32::MAX {
            return Some((best_s, best_d2.sqrt()));
        }
        // Fallback: full scan for far-away cells
        for seg in &self.segs {
            let (d2, s) = Self::seg_dist2_s(seg, p);
            if d2 < best_d2 {
                best_d2 = d2;
                best_s = s;
            }
        }
        Some((best_s, best_d2.sqrt()))
    }
}

/// Extract capillary segments from a `Prim::Tube` batch (using its `o2_coord` axial `s` values).
pub fn collect_cap_segs(b: &Batch, out: &mut Vec<CapSeg>) {
    if b.prim != Prim::Tube || b.points.len() < 8 {
        return;
    }
    let npt = b.points.len() / 4;
    let has_o2 = b.o2_coord.len() == npt;
    let starts = &b.index;
    for (pi, &s_u32) in starts.iter().enumerate() {
        let s = s_u32 as usize;
        let e = if pi + 1 < starts.len() { starts[pi + 1] as usize } else { npt };
        if e < s + 2 {
            continue;
        }
        for i in s..(e - 1) {
            let a = [b.points[i * 4], b.points[i * 4 + 1], b.points[i * 4 + 2]];
            let bb = [b.points[(i + 1) * 4], b.points[(i + 1) * 4 + 1], b.points[(i + 1) * 4 + 2]];
            let sa = if has_o2 { b.o2_coord[i][0] } else { 0.5 };
            let sb = if has_o2 { b.o2_coord[i + 1][0] } else { 0.5 };
            out.push(CapSeg { a, b: bb, sa, sb });
        }
    }
}

/// Tag a single tissue/cell/fibre/RBC batch using a built `CapSpatialIndex`.
///
/// - `is_lumen`: true for blood RBCs / capillary-wall Kupffer cells (`rho = 0.0`, blood PO2).
/// - `r_k_m`: organ Krogh radius (metres) used to normalise `rho = dist / r_k_m`.
pub fn tag_batch_from_index(b: &mut Batch, idx: &CapSpatialIndex, r_k_m: f64, is_lumen: bool) {
    if b.count == 0 || idx.segs.is_empty() {
        return;
    }
    let inv_rk = (1.0 / r_k_m.max(1e-6)) as f32;
    match b.prim {
        Prim::Mesh | Prim::Spheres => {
            b.o2_coord.clear();
            b.o2_coord.reserve(b.count);
            for i in 0..b.count {
                let p = [b.transforms[i * 12 + 3], b.transforms[i * 12 + 7], b.transforms[i * 12 + 11]];
                if let Some((s, d)) = idx.nearest(p) {
                    let rho = if is_lumen { 0.0 } else { (d * inv_rk).clamp(0.15, 2.2) };
                    b.o2_coord.push([s, rho]);
                } else {
                    b.o2_coord.push([-1.0, 0.0]);
                }
            }
        }
        Prim::Tube | Prim::Sheet => {
            let npt = b.points.len() / 4;
            b.o2_coord.clear();
            b.o2_coord.reserve(npt);
            for i in 0..npt {
                let p = [b.points[i * 4], b.points[i * 4 + 1], b.points[i * 4 + 2]];
                if let Some((s, d)) = idx.nearest(p) {
                    let rho = if is_lumen { 0.0 } else { (d * inv_rk).clamp(0.15, 2.2) };
                    b.o2_coord.push([s, rho]);
                } else {
                    b.o2_coord.push([-1.0, 0.0]);
                }
            }
        }
    }
}

/// Tag a cardiomyocyte `Prim::Mesh` batch with per-instance `[s_center, rho_rim]` in `o2_coord`
/// AND `[ds_dx, drho_core]` in `o2_grad` so `vs_mesh` evaluates an authentic per-vertex axial and
/// sarcolemma-to-core radial Krogh O2 gradient across each 100 um cardiomyocyte.
pub fn tag_myocyte_batch_with_grad(b: &mut Batch, idx: &CapSpatialIndex, r_k_m: f64) {
    if b.count == 0 || b.prim != Prim::Mesh || idx.segs.is_empty() {
        return;
    }
    let inv_rk = (1.0 / r_k_m.max(1e-6)) as f32;
    b.o2_coord.clear();
    b.o2_coord.reserve(b.count);
    b.o2_grad.clear();
    b.o2_grad.reserve(b.count);
    for i in 0..b.count {
        let t = &b.transforms[i * 12..i * 12 + 12];
        let c = [t[3], t[7], t[11]];
        let ax = [t[0], t[4], t[8]];
        let ay = [t[1], t[5], t[9]];
        let az = [t[2], t[6], t[10]];
        let Some((sc, dc)) = idx.nearest(c) else {
            b.o2_coord.push([-1.0, 0.0]);
            b.o2_grad.push([0.0, 0.0]);
            continue;
        };
        let p_pos = [c[0] + 0.45 * ax[0], c[1] + 0.45 * ax[1], c[2] + 0.45 * ax[2]];
        let p_neg = [c[0] - 0.45 * ax[0], c[1] - 0.45 * ax[1], c[2] - 0.45 * ax[2]];
        let s_pos = idx.nearest(p_pos).map(|v| v.0).unwrap_or(sc);
        let s_neg = idx.nearest(p_neg).map(|v| v.0).unwrap_or(sc);
        let mut d_rim = dc;
        for (v, sg) in [(ay, 0.48f32), (ay, -0.48f32), (az, 0.48f32), (az, -0.48f32)] {
            let pr = [c[0] + sg * v[0], c[1] + sg * v[1], c[2] + sg * v[2]];
            if let Some((_, dr)) = idx.nearest(pr) {
                d_rim = d_rim.min(dr);
            }
        }
        let rho_rim = (d_rim * inv_rk).clamp(0.15, 2.2);
        let rho_c = (dc * inv_rk).clamp(rho_rim, 2.4);
        let ds_dx = ((s_pos - s_neg) / 0.90).clamp(-0.6, 0.6);
        let r_cell_m = 0.5 * (ay[0] * ay[0] + ay[1] * ay[1] + ay[2] * ay[2]).sqrt().max((az[0] * az[0] + az[1] * az[1] + az[2] * az[2]).sqrt());
        let min_drho = ((r_cell_m * inv_rk) * 0.65).clamp(0.0, 0.9);
        let drho_core = (rho_c - rho_rim).max(min_drho).clamp(0.0, 1.5);
        b.o2_coord.push([sc, rho_rim]);
        b.o2_grad.push([ds_dx, drho_core]);
    }
}

/// Tag capillary tube control points with smooth periodic axial coordinate `s in [0, 1]` and `rho = 0.0`.
pub fn tag_capillary_tube_periodic(b: &mut Batch, corner: [f64; 3], flow_dir: [f64; 3], path_len_m: f64) {
    if b.prim != Prim::Tube || b.points.is_empty() {
        return;
    }
    let npt = b.points.len() / 4;
    b.o2_coord.clear();
    b.o2_coord.reserve(npt);
    for i in 0..npt {
        let wp = [
            corner[0] + b.points[i * 4] as f64,
            corner[1] + b.points[i * 4 + 1] as f64,
            corner[2] + b.points[i * 4 + 2] as f64,
        ];
        let s = periodic_axial_s(wp, flow_dir, path_len_m);
        b.o2_coord.push([s, 0.0]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oxygen_inverse_closes_at_the_binding_capacity() {
        for hct in [0., 0.01, 0.15, 0.4, 0.44, 0.6] {
            let cap = hct * O2_PER_ML_RBC;
            for c in [cap.next_down(), cap, cap.next_up(), cap + 1e-10, cap + 1e-7] {
                if c <= 0. { continue; }
                let p = po2_from_content(c, hct);
                assert!((blood_o2_content(p, hct) - c).abs() < 1e-12, "{hct} {c} {p}");
            }
            for expected in [0., 0.1, 15., 29.999, 30., 30.001, 75., 95., 115., 250., 500.] {
                let actual = po2_from_content(blood_o2_content(expected, hct), hct);
                assert!((actual - expected).abs() < 1e-12 / ALPHA_B);
            }
        }
    }

    #[test]
    fn baseline_organ_po2_and_svo2_match_published_ranges() {
        // Male baseline validation against published physiological ranges
        let liv = viewer_eval_o2(OxygenOrgan::Liver, true, OxygenScenario::Normal);
        assert!(liv.tissue_po2_inlet_mmhg > 55.0 && liv.tissue_po2_inlet_mmhg < 68.0, "liver periportal: {}", liv.tissue_po2_inlet_mmhg);
        assert!(liv.tissue_po2_outlet_mmhg > 30.0 && liv.tissue_po2_outlet_mmhg < 42.0, "liver pericentral: {}", liv.tissue_po2_outlet_mmhg);
        assert!(liv.so2_venous_pct > 68.0 && liv.so2_venous_pct < 78.0, "liver SvO2: {}", liv.so2_venous_pct);

        let kid = viewer_eval_o2(OxygenOrgan::KidneyCortex, true, OxygenScenario::Normal);
        assert!(kid.tissue_po2_mean_mmhg >= 39.0 && kid.tissue_po2_mean_mmhg <= 50.0, "kidney cortex PO2: {}", kid.tissue_po2_mean_mmhg);
        assert!(kid.so2_venous_pct >= 84.0 && kid.so2_venous_pct <= 92.0, "kidney SvO2: {}", kid.so2_venous_pct);

        let hrt = viewer_eval_o2(OxygenOrgan::Heart, true, OxygenScenario::Normal);
        assert!(hrt.tissue_po2_mean_mmhg >= 18.0 && hrt.tissue_po2_mean_mmhg <= 36.0, "heart PO2: {}", hrt.tissue_po2_mean_mmhg);
        assert!(hrt.so2_venous_pct >= 25.0 && hrt.so2_venous_pct <= 40.0, "heart SvO2: {}", hrt.so2_venous_pct);

        let brn = viewer_eval_o2(OxygenOrgan::BrainCortex, true, OxygenScenario::Normal);
        assert!(brn.tissue_po2_mean_mmhg >= 25.0 && brn.tissue_po2_mean_mmhg <= 41.0, "brain PO2: {}", brn.tissue_po2_mean_mmhg);

        let mus = viewer_eval_o2(OxygenOrgan::SkeletalMuscle, true, OxygenScenario::Normal);
        assert!(mus.tissue_po2_mean_mmhg >= 24.0 && mus.tissue_po2_mean_mmhg <= 44.0, "muscle PO2: {}", mus.tissue_po2_mean_mmhg);

        let gut = viewer_eval_o2(OxygenOrgan::SmallIntestine, true, OxygenScenario::Normal);
        assert!(gut.tissue_po2_mean_mmhg >= 34.0 && gut.tissue_po2_mean_mmhg <= 58.0, "gut PO2: {}", gut.tissue_po2_mean_mmhg);
    }

    #[test]
    fn live_drive_at_rest_is_the_normal_scenario_and_responds_the_right_way() {
        for &org in &[OxygenOrgan::Liver, OxygenOrgan::KidneyCortex, OxygenOrgan::Heart, OxygenOrgan::BrainCortex, OxygenOrgan::SkeletalMuscle, OxygenOrgan::SmallIntestine] {
            for &male in &[false, true] {
                let n = viewer_eval_o2(org, male, OxygenScenario::Normal);
                let d = |f: f64, m: f64, h: Option<f64>| viewer_eval_o2_drive(org, male, OxygenScenario::Normal, O2Drive { flow_scale: f, demand_scale: m, hct: h, l1: None });
                let r = d(1.0, 1.0, None);
                assert_eq!(r.tissue_po2_mean_mmhg.to_bits(), n.tissue_po2_mean_mmhg.to_bits(), "{org:?} rest drive differs");
                assert_eq!(r.so2_venous_pct.to_bits(), n.so2_venous_pct.to_bits());
                assert_eq!(r.blood_knots_mmhg, n.blood_knots_mmhg);
                // more flow at the same use: tissue better supplied; more use at the same flow: worse
                assert!(d(2.0, 1.0, None).tissue_po2_mean_mmhg > n.tissue_po2_mean_mmhg, "{org:?} more flow");
                assert!(d(1.0, 2.0, None).tissue_po2_mean_mmhg < n.tissue_po2_mean_mmhg, "{org:?} more use");
                // more red cells carry more oxygen at the same flow and use: venous saturation not lower
                let rest_hct = if male { 0.43 } else { 0.38 };
                assert!(d(1.0, 1.0, Some(rest_hct + 0.04)).so2_venous_pct >= n.so2_venous_pct - 1e-9, "{org:?} hct");
                // no inlet above the arterial PO2 when the flow goes up (kidney display term)
                assert!(d(3.0, 1.0, None).p_cap_in_mmhg <= organ_inlet(org, male) + 1e-9, "{org:?} inlet above arterial");
            }
        }
        // exercise: leg muscle flow x5.5 with use x8 (the Fick split of the 150 W ride) is less oxygenated than at rest
        let rest = viewer_eval_o2(OxygenOrgan::SkeletalMuscle, true, OxygenScenario::Normal);
        let ride = viewer_eval_o2_drive(OxygenOrgan::SkeletalMuscle, true, OxygenScenario::Normal, O2Drive { flow_scale: 5.5, demand_scale: 8.0, hct: Some(0.45), l1: None });
        assert!(ride.tissue_po2_mean_mmhg < rest.tissue_po2_mean_mmhg && ride.so2_venous_pct < rest.so2_venous_pct);
        // heart: coronary flow follows the heart's use, so its tissue PO2 stays near rest when both go up together
        let h0 = viewer_eval_o2(OxygenOrgan::Heart, true, OxygenScenario::Normal);
        let h1 = viewer_eval_o2_drive(OxygenOrgan::Heart, true, OxygenScenario::Normal, O2Drive { flow_scale: 1.57, demand_scale: 1.57, hct: None, l1: None });
        assert!((h1.tissue_po2_mean_mmhg - h0.tissue_po2_mean_mmhg).abs() < 4.0, "heart {} vs {}", h1.tissue_po2_mean_mmhg, h0.tissue_po2_mean_mmhg);
    }

    #[test]
    fn l1_leg_in_the_ride_is_held_at_the_extraction_limit() {
        // the 150 W ride's left leg (Genius's Fick table): 436 -> 2384 mL/min, 24.2 -> 413 mL/min O2, L1 hct 0.460 -> 0.462
        let leg = L1Bed { q0: 436.2, q: 2384.0, vo2_0: 24.18, vo2: 413.26, hct0: 0.4597, hct: 0.4619 };
        let (e0, e1) = leg.extraction().unwrap();
        // the engine's O2 content at hct 0.46 is ~7 % above the L1 model's (blood_gas.contents), so the extraction reads
        // a little lower here (0.26 -> 0.82 against L1's 0.28 -> 0.89). The L1 legs' O2 use x17 is more than this bed
        // can take from x5.5 flow, so the cell model is held at E_MAX instead (demand below x17).
        assert!(e0 > 0.24 && e0 < 0.30 && e1 > 0.78 && e1 < 0.92, "L1 leg extraction {e0} -> {e1}");
        for &male in &[false, true] {
            let at = |b: L1Bed| viewer_eval_o2_drive(OxygenOrgan::SkeletalMuscle, male, OxygenScenario::Normal,
                O2Drive { flow_scale: b.q / b.q0, demand_scale: 1.0, hct: None, l1: Some(b) });
            // the bed at rest: the cell model's own rest, bit for bit
            let rest = at(L1Bed { q: 436.2, vo2: 24.18, hct: 0.4597, ..leg });
            let n = viewer_eval_o2(OxygenOrgan::SkeletalMuscle, male, OxygenScenario::Normal);
            assert!((rest.demand_scale - 1.0).abs() < 1e-12 && (rest.tissue_po2_mean_mmhg - n.tissue_po2_mean_mmhg).abs() < 1e-9);
            // riding: more O2 used per mL of blood (venous saturation down), tissue still mostly oxygenated (not anoxic)
            let ride = at(leg);
            let sat_drop = n.so2_venous_pct - ride.so2_venous_pct;
            assert!(sat_drop > 15.0, "male={male} SvO2 {} -> {}", n.so2_venous_pct, ride.so2_venous_pct);
            // femoral venous saturation in moderate cycling is roughly 15-30 % in people
            assert!(ride.so2_venous_pct > 5.0 && ride.so2_venous_pct < 35.0, "male={male} ride SvO2 {}", ride.so2_venous_pct);
            assert!(ride.demand_scale > 8.0 && ride.demand_scale < leg.vo2 / leg.vo2_0, "male={male} demand {}", ride.demand_scale);
            // PO2 inside working fibres is ~3-5 mmHg (Richardson 1995, J Clin Invest 96:1916), so much of the tissue reads
            // below 10 mmHg while riding (44-56 % here). This Krogh model has no myoglobin-facilitated diffusion, so its
            // contraction factor reads that as partly hypoxic (0.80 female): a known limit, not asserted on.
            eprintln!("male={male} ride: SvO2 {:.1} %, tissue {:.1} mmHg, below 10 mmHg {:.2}, contraction factor {:.2}",
                ride.so2_venous_pct, ride.tissue_po2_mean_mmhg, ride.hypoxic_frac_10, ride.aerobic_viable_frac);
        }
    }

    #[test]
    fn contraction_falls_to_zero_with_flow_no_floor() {
        // the heart at 0.4 % flow (a blocked LAD) used to keep one capillary piece's worth of tissue oxygenated
        for &male in &[false, true] {
            let at = |f: f64| viewer_eval_o2_drive(OxygenOrgan::Heart, male, OxygenScenario::Normal,
                O2Drive { flow_scale: f, demand_scale: 1.0, hct: None, l1: None }).aerobic_viable_frac;
            let fl = [0.001, 0.004, 0.01, 0.03, 0.1, 0.25, 0.5, 1.0];
            let v: Vec<f64> = fl.iter().map(|&f| at(f)).collect();
            assert!(v[1] < 0.005, "male={male} contracting at 0.4 % flow: {}", v[1]);
            assert!(v.windows(2).all(|w| w[0] <= w[1] + 1e-9), "male={male} not monotonic in flow: {v:?}");
            eprintln!("male={male} contracting vs flow {fl:?}: {v:?}");
        }
    }

    #[test]
    fn l1_bed_o2_use_carries_over_where_feasible() {
        // kidney in the ride: flow x0.74, O2 use unchanged in L1 -> unchanged here
        let kid = L1Bed { q0: 1046.3, q: 771.6, vo2_0: 19.59, vo2: 19.57, hct0: 0.4597, hct: 0.4619 };
        for &male in &[false, true] {
            let ev = viewer_eval_o2_drive(OxygenOrgan::KidneyCortex, male, OxygenScenario::Normal,
                O2Drive { flow_scale: kid.q / kid.q0, demand_scale: 1.0, hct: None, l1: Some(kid) });
            assert!((ev.demand_scale - 19.57 / 19.59).abs() < 1e-12, "kidney demand {}", ev.demand_scale);
        }
        // heart: O2 use x1.59 (rate-pressure product) at coronary flow x1.57 -> x1.59
        let hrt = L1Bed { q0: 145.5, q: 228.3, vo2_0: 19.44, vo2: 30.83, hct0: 0.4597, hct: 0.4619 };
        let ev = viewer_eval_o2_drive(OxygenOrgan::Heart, true, OxygenScenario::Normal, O2Drive { flow_scale: hrt.q / hrt.q0, demand_scale: 1.0, hct: None, l1: Some(hrt) });
        assert!((ev.demand_scale - 30.83 / 19.44).abs() < 1e-9, "heart demand {}", ev.demand_scale);
    }

    fn organ_inlet(org: OxygenOrgan, male: bool) -> f64 {
        org.params(male).inlet_po2_mmhg
    }

    #[test]
    fn flow_reduction_increases_hypoxia_monotonically_both_sexes() {
        for &org in &[
            OxygenOrgan::Liver,
            OxygenOrgan::KidneyCortex,
            OxygenOrgan::Heart,
            OxygenOrgan::BrainCortex,
            OxygenOrgan::SkeletalMuscle,
            OxygenOrgan::SmallIntestine,
        ] {
            for &male in &[false, true] {
                let n = viewer_eval_o2(org, male, OxygenScenario::Normal);
                let r = viewer_eval_o2(org, male, OxygenScenario::Reduced);
                let s = viewer_eval_o2(org, male, OxygenScenario::Severe);
                assert!(n.hypoxic_frac_10 <= 0.02, "{:?} male={} baseline hypoxic {}", org, male, n.hypoxic_frac_10);
                assert!(r.tissue_po2_mean_mmhg < n.tissue_po2_mean_mmhg, "{:?} reduced must drop PO2", org);
                assert!(s.tissue_po2_mean_mmhg < r.tissue_po2_mean_mmhg, "{:?} severe must drop PO2 further", org);
                assert!(s.hypoxic_frac_10 >= r.hypoxic_frac_10 && s.hypoxic_frac_10 > 0.30,
                    "{:?} male={} severe hypoxia {} too low", org, male, s.hypoxic_frac_10);
                // Strictly monotonic blood outlet PO2, SvO2, and inlet PO2 (no coarse-bin / RK2 inversion)
                assert!(r.p_cap_in_mmhg <= n.p_cap_in_mmhg + 1e-6 && s.p_cap_in_mmhg <= r.p_cap_in_mmhg + 1e-6,
                    "{:?} male={} non-monotonic p_in: {} -> {} -> {}", org, male, n.p_cap_in_mmhg, r.p_cap_in_mmhg, s.p_cap_in_mmhg);
                assert!(r.p_cap_out_mmhg <= n.p_cap_out_mmhg + 1e-6 && s.p_cap_out_mmhg <= r.p_cap_out_mmhg + 1e-6,
                    "{:?} male={} non-monotonic p_out: {} -> {} -> {}", org, male, n.p_cap_out_mmhg, r.p_cap_out_mmhg, s.p_cap_out_mmhg);
                assert!(r.so2_venous_pct <= n.so2_venous_pct + 1e-6 && s.so2_venous_pct <= r.so2_venous_pct + 1e-6,
                    "{:?} male={} non-monotonic SvO2: {} -> {} -> {}", org, male, n.so2_venous_pct, r.so2_venous_pct, s.so2_venous_pct);
            }
        }
    }

    #[test]
    fn spatial_index_matches_brute_force_nearest() {
        let mut segs = Vec::new();
        for i in 0..80 {
            let x = (i % 10) as f32 * 20e-6;
            let y = (i / 10) as f32 * 20e-6;
            segs.push(CapSeg { a: [x, y, 0.0], b: [x, y, 100e-6], sa: 0.1, sb: 0.9 });
        }
        let idx = CapSpatialIndex::build(segs.clone(), 40e-6);
        let q = [33e-6, 47e-6, 50e-6];
        let (s, d) = idx.nearest(q).unwrap();
        let mut best_d = f32::MAX;
        for sg in &segs {
            let (d2, _) = CapSpatialIndex::seg_dist2_s(sg, q);
            best_d = best_d.min(d2.sqrt());
        }
        assert!((d - best_d).abs() < 1e-9, "d={} vs best_d={}", d, best_d);
        assert!((s - 0.5).abs() < 1e-5, "s={}", s);
    }

    #[test]
    fn myoglobin_enables_working_leg_extraction_and_matches_python_route() {
        // 1. Working leg at 150 W (fix/l1ex flows: q x9.84, vo2 x23.79): SvO2 must land in human 18-30% range
        let l1ex_leg = L1Bed { q0: 436.2, q: 4290.8, vo2_0: 24.19, vo2: 575.43, hct0: 0.4597, hct: 0.4619 };
        for &male in &[false, true] {
            let ev = viewer_eval_o2_drive(OxygenOrgan::SkeletalMuscle, male, OxygenScenario::Normal,
                O2Drive { flow_scale: l1ex_leg.q / l1ex_leg.q0, demand_scale: 1.0, hct: None, l1: Some(l1ex_leg) });
            assert!(ev.so2_venous_pct >= 18.0 && ev.so2_venous_pct <= 30.0,
                "male={male} l1ex working-leg SvO2={} out of 18-30%", ev.so2_venous_pct);
            assert!(ev.tissue_po2_outlet_mmhg >= 1.5 && ev.tissue_po2_outlet_mmhg <= 8.0,
                "male={male} l1ex working-leg venous-end tissue PO2={}", ev.tissue_po2_outlet_mmhg);
            assert!(ev.mb_sat_mean_pct >= 65.0 && ev.mb_sat_mean_pct <= 92.0,
                "male={male} l1ex MbO2={}", ev.mb_sat_mean_pct);
            assert!(ev.aerobic_viable_frac >= 0.70,
                "male={male} l1ex aerobic_viable_frac={} too low", ev.aerobic_viable_frac);
            eprintln!("male={male} l1ex 150W: SvO2 {:.1}%, TisPO2 {:.1} ({:.1}->{:.1}) mmHg, MbO2 {:.1}%, viable {:.2}",
                ev.so2_venous_pct, ev.tissue_po2_mean_mmhg, ev.tissue_po2_inlet_mmhg, ev.tissue_po2_outlet_mmhg, ev.mb_sat_mean_pct, ev.aerobic_viable_frac);
        }

        // 2. Exact parity against Python master output data/routes/tissue/oxygen_organs.json at EVERY organ x sex x flow
        let json_path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../data/routes/tissue/oxygen_organs.json");
        let raw = std::fs::read_to_string(&json_path).expect("read oxygen_organs.json");
        let v: serde_json::Value = serde_json::from_str(&raw).expect("parse oxygen_organs.json");
        let organs = [
            (OxygenOrgan::Liver, "liver"),
            (OxygenOrgan::KidneyCortex, "kidney_cortex"),
            (OxygenOrgan::Heart, "heart"),
            (OxygenOrgan::BrainCortex, "brain_cortex"),
            (OxygenOrgan::SkeletalMuscle, "skeletal_muscle"),
            (OxygenOrgan::SmallIntestine, "small_intestine"),
            (OxygenOrgan::Skin, "skin"),
            (OxygenOrgan::GenericVascular, "generic_vascular"),
        ];
        for (org, key) in organs {
            for (male, skey) in [(false, "female_ref"), (true, "male_ref")] {
                let sw = &v["ischaemia_sweep"][key][skey];
                for (fs, fkey) in [(1.0, "100pct"), (0.50, "50pct"), (0.25, "25pct"), (0.15, "15pct"), (0.10, "10pct")] {
                    let ev = viewer_eval_o2_drive(org, male, OxygenScenario::Normal,
                        O2Drive { flow_scale: fs, demand_scale: 1.0, hct: None, l1: None });
                    let py = &sw[fkey];
                    let py_t = py["tissue_po2_mean_mmhg"].as_f64().unwrap();
                    let py_s = py["so2_venous_pct"].as_f64().unwrap();
                    let py_h = py["hypoxic_frac_10"].as_f64().unwrap();
                    let py_c = py["aerobic_viable_frac"].as_f64().unwrap();
                    // Python route JSON rounds tissue PO2 to 2 decimals and SvO2 to 1 decimal (+/-0.05); both
                    // solvers use 16 radial x 48 axial steps, with small floating-point formulation differences.
                    assert!((ev.tissue_po2_mean_mmhg - py_t).abs() < 0.08,
                        "parity {key}/{skey}/{fkey} tissue_po2: rust={} py={}", ev.tissue_po2_mean_mmhg, py_t);
                    assert!((ev.so2_venous_pct - py_s).abs() < 0.15,
                        "parity {key}/{skey}/{fkey} SvO2: rust={} py={}", ev.so2_venous_pct, py_s);
                    assert!((ev.hypoxic_frac_10 - py_h).abs() < 0.005,
                        "parity {key}/{skey}/{fkey} hypoxic_10: rust={} py={}", ev.hypoxic_frac_10, py_h);
                    assert!((ev.aerobic_viable_frac - py_c).abs() < 0.005,
                        "parity {key}/{skey}/{fkey} viable: rust={} py={}", ev.aerobic_viable_frac, py_c);
                }
            }
        }
    }
}
