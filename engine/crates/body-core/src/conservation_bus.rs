//! Stage 0 shadow bus. No organ endpoint is copied back into Round 1.
//! Only the integrator can commit. Integrate proposals over the supplied
//! interval exactly once. Instantaneous concentrations are never transfers.
use serde::{Deserialize, Serialize};
use crate::bus_mineral_electrolytes as mineral;
#[path = "bus_stage1.rs"]
pub(crate) mod active;
#[path = "bus_albumin.rs"]
pub(crate) mod albumin;
#[path = "bus_fluid_vascular.rs"]
pub(crate) mod vascular;

const HOUR_US: u64 = 3_600_000_000;
const MAX_US: u64 = 50_000 * 24 * HOUR_US;
const TOL: f64 = 1e-12;

#[derive(Debug, Copy, Clone, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Subject {
    FemaleRef,
    MaleRef,
}
impl Subject {
    pub(crate) fn parse(id: &str) -> Result<Self, String> {
        match id {
            "female_ref" => Ok(Self::FemaleRef),
            "male_ref" => Ok(Self::MaleRef),
            _ => Err("conservation_bus requires a concrete reference body".into()),
        }
    }
    fn male(self) -> bool {
        self == Self::MaleRef
    }
}

/// One module per domain. A module can submit several distinct channels.
#[derive(Debug, Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OwnerDomain {
    MetabolismAcidbase,
    CardiorenalPk,
    LungCirculation,
    LiverCoagBrain,
}

#[derive(Debug, Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FluxChannel {
    Metabolism,
    AcidBase,
    Fluid,
    Renal,
    Pulmonary,
    Circulation,
    Hepatic,
    Haemostasis,
}
impl FluxChannel {
    pub fn owner(self) -> OwnerDomain {
        use OwnerDomain::*;
        match self {
            Self::Metabolism | Self::AcidBase => MetabolismAcidbase,
            Self::Fluid | Self::Renal => CardiorenalPk,
            Self::Pulmonary | Self::Circulation => LungCirculation,
            Self::Hepatic | Self::Haemostasis => LiverCoagBrain,
        }
    }
}

#[derive(Default, Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum FluxExecutionOrder {
    #[default]
    Canonical,
    Reversed,
    Shuffled(u64),
}

/// Explicit background renal replacement during a controlled collection.
/// The modes leave scheduled drinks and other sources untouched.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum MaintenanceIntake {
    #[default]
    Adaptive,
    NoWater,
    NoWaterOrSalts,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WaterAccess {
    #[default]
    FreeAccess,
    ScheduledOnly,
    Restricted,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FluidClosureOptions {
    pub enabled: bool,
    pub insensible_loss: bool,
    pub sweat_coupling: bool,
    pub water_access: WaterAccess,
    pub ambient_rh_01: f64,
    pub diet_na_mmol_day: f64,
    pub diet_k_mmol_day: f64,
    pub suppress_thirst_during_sleep: bool,
}

impl Default for FluidClosureOptions {
    fn default() -> Self {
        Self {
            enabled: true, insensible_loss: true, sweat_coupling: true,
            water_access: WaterAccess::FreeAccess, ambient_rh_01: 0.45,
            diet_na_mmol_day: 0., diet_k_mmol_day: 0.,
            suppress_thirst_during_sleep: true,
        }
    }
}

impl FluidClosureOptions {
    pub(crate) fn validate(self, maintenance: Option<MaintenanceIntake>) -> Result<(), String> {
        if !(0. ..=1.).contains(&self.ambient_rh_01) {
            return Err("fluid_closure ambient_rh_01 outside [0,1]".into());
        }
        if !(0. ..=600.).contains(&self.diet_na_mmol_day)
            || !(0. ..=300.).contains(&self.diet_k_mmol_day) {
            return Err("fluid_closure dietary salt outside allowed range".into());
        }
        if self.enabled && maintenance == Some(MaintenanceIntake::Adaptive) {
            return Err("fluid_closure forbids adaptive maintenance_intake".into());
        }
        if self.enabled && maintenance == Some(MaintenanceIntake::NoWater) {
            return Err("fluid_closure forbids adaptive salt replacement, specify fixed diet instead".into());
        }
        Ok(())
    }
}

#[derive(Debug, Default, Clone, Copy, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct BusOptions {
    pub fluid_closure: Option<FluidClosureOptions>,
    /// Nutrient supply only. The finite pools do not have an enable switch.
    pub finite_energy: Option<FiniteEnergyOptions>,
    /// Selecting a mode requests a shared renal ledger even in a resting
    /// reference body. Omitted preserves passive observations.
    pub maintenance_intake: Option<MaintenanceIntake>,
    pub order: FluxExecutionOrder,
    /// Synthetic non-clinical fixture only. Cannot be mixed with a passive save.
    pub probe: bool,
    #[serde(alias = "metabolic")]
    pub metabolism: crate::bus_metabolism_acidbase::MetabolicDrive,
    pub lung_circulation: crate::bus_lung_circulation::LungCirculationDrive,
    pub liver_coag_brain: crate::bus_liver_coag_brain::LiverCoagBrainDrive,
    /// Duration in hours of the GI bleed from onset at time zero.
    pub gi_bleed_duration_h: Option<f64>,
    pub cardiorenal: crate::bus_cardiorenal_pk::CardiorenalDrive,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FiniteEnergyOptions {
    /// Total absorbed protein rate, replacing balanced maintenance.
    pub diet_protein_g_day: Option<f64>,
    /// Net energy deposited as dietary fat, above maintenance.
    pub surplus_kcal_day: f64,
}
impl FiniteEnergyOptions {
    pub(crate) fn validate(self, fasting: bool) -> Result<(), String> {
        for v in [self.surplus_kcal_day, self.diet_protein_g_day.unwrap_or(0.)] {
            if !v.is_finite() || v < 0. || (fasting && v != 0.) {
                return Err("invalid nutrient supply or intake during fasting".into());
            }
        }
        Ok(())
    }
}

pub(crate) const PROTEIN_N: f64 = 11_423.;
pub(crate) const KG_PER_NEFA: f64 = 807.32e-6 / 3.;
// The same resting GFR (105 mL/min) on both references. Two N per
// molecule, L/h per mL/min, resting FE 0.5, concentration 5 mmol/L.
pub(crate) const FED_N_H: f64 = 2. * 105. * 0.06 * 0.5 * 5.;

/// Nominal owner cadence. Substeps are integer microseconds on the bus clock.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TimescaleTier {
    Fast,
    Medium,
    Slow,
}

// A serde struct also accepts positional arrays by default. Require a
// map at the public WASM request boundary, including on restored requests.
pub(crate) fn decode_options<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> Result<Option<BusOptions>, D::Error> {
    struct Options;
    impl<'de> serde::de::Visitor<'de> for Options {
        type Value = Option<BusOptions>;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("a conservation_bus object")
        }
        fn visit_map<M: serde::de::MapAccess<'de>>(self, m: M) -> Result<Self::Value, M::Error> {
            BusOptions::deserialize(serde::de::value::MapAccessDeserializer::new(m)).map(Some)
        }
    }
    d.deserialize_map(Options)
}

impl TimescaleTier {
    pub fn sync_interval_h(self) -> f64 {
        SyncSchedule::default().sync_interval_h(self)
    }
}

/// Nested synchronization grid, in microseconds, anchored at simulation zero.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct SyncSchedule {
    fast_us: u64,
    medium_us: u64,
    slow_us: u64,
}
impl Default for SyncSchedule {
    fn default() -> Self {
        Self {
            fast_us: 1_000_000,
            medium_us: 60_000_000,
            slow_us: HOUR_US,
        }
    }
}
impl SyncSchedule {
    pub fn new(fast_us: u64, medium_us: u64, slow_us: u64) -> Result<Self, String> {
        if fast_us == 0
            || medium_us == 0
            || slow_us == 0
            || slow_us > MAX_US
            || medium_us % fast_us != 0
            || slow_us % medium_us != 0
        {
            return Err(
                "sync periods must be positive, nested and within the simulation clock".into(),
            );
        }
        Ok(Self {
            fast_us,
            medium_us,
            slow_us,
        })
    }
    pub fn refined(self, divisor: u64) -> Result<Self, String> {
        if divisor == 0 || self.fast_us % divisor != 0 {
            return Err("refinement must preserve integer microseconds".into());
        }
        Self::new(
            self.fast_us / divisor,
            self.medium_us / divisor,
            self.slow_us / divisor,
        )
    }
    pub fn sync_interval_us(self, tier: TimescaleTier) -> u64 {
        match tier {
            TimescaleTier::Fast => self.fast_us,
            TimescaleTier::Medium => self.medium_us,
            TimescaleTier::Slow => self.slow_us,
        }
    }
    pub fn sync_interval_h(self, tier: TimescaleTier) -> f64 {
        self.sync_interval_us(tier) as f64 / HOUR_US as f64
    }
}

/// Algebraic coupling is independent of an owner's clock cadence.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum CoupledGroup {
    MetabAcidFluid,
    CardioRenalPk,
    LungCirculation,
    LiverCoagBrain,
}
impl OwnerDomain {
    pub fn coupled_group(self) -> CoupledGroup {
        match self {
            Self::MetabolismAcidbase => CoupledGroup::MetabAcidFluid,
            Self::CardiorenalPk => CoupledGroup::CardioRenalPk,
            Self::LungCirculation => CoupledGroup::LungCirculation,
            Self::LiverCoagBrain => CoupledGroup::LiverCoagBrain,
        }
    }
    pub fn timescale(self) -> TimescaleTier {
        match self {
            Self::LungCirculation => TimescaleTier::Fast,
            Self::MetabolismAcidbase | Self::CardiorenalPk => TimescaleTier::Medium,
            Self::LiverCoagBrain => TimescaleTier::Slow,
        }
    }
}

/// No mutable state and no trial endpoint passed to a proposer. Implementations
/// must be pure. The integrator authenticates both owner and channel.
pub trait FluxModule {
    fn owner(&self) -> OwnerDomain;
    /// Override for a subsystem that runs at a different natural rate.
    fn timescale(&self) -> TimescaleTier {
        self.owner().timescale()
    }
    fn propose(&self, snapshot: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String>;
}

// TwoSum, with decimal checkpoint carry. A zero increment leaves the
// previous correction unspent, including in a partial preview.
pub(crate) fn credited(x: f64, increment: f64, carry: f64) -> (f64, f64) {
    if increment == 0. {
        return (x, carry);
    }
    let y = increment + carry;
    let z = x + y;
    let b = z - x;
    (z, (x - (z - b)) + (y - b))
}

fn zero_delta(x: &f64) -> bool { *x == 0. }
fn missing_store() -> String { "0".into() }
fn omit_store(x: &str) -> bool { x == "0" || x == "-0" }
fn zero_text() -> String { "0".into() }
fn omit_zero_text(x: &str) -> bool { x == "0" || x == "-0" }
fn missing_tissue() -> String { String::new() }
fn omit_tissue(x: &str) -> bool { x.is_empty() }

// One declaration drives names, units, channel permissions, summation,
// application and exact decimal checkpoint storage. No dynamic field map.
macro_rules! stocks {
    ($($field:ident, $delta:ident, $unit:literal, [$($channel:ident),+]
        $(, $omit:literal, $default:literal, $omit_text:literal)?;)+) => {
        #[derive(Clone,Copy,Debug,PartialEq,Serialize)]
        pub struct CompartmentState {
            $(#[doc = $unit] $(#[serde(skip_serializing_if=$omit)])? pub $field:f64,)+
        }
        #[derive(Clone,Copy,Debug,Default,PartialEq,Serialize,Deserialize)]
        #[serde(default,deny_unknown_fields)]
        pub struct Transfers {
            $(#[doc = $unit] $(#[serde(skip_serializing_if=$omit)])? pub $delta:f64,)+
        }
        #[derive(Clone,Debug,Serialize,Deserialize)]
        #[serde(deny_unknown_fields)]
        struct ExactStocks { $($(#[serde(default=$default,skip_serializing_if=$omit_text)])? $field:String,)+ }
        impl ExactStocks {
            fn decode(self)->Result<CompartmentState,String>{
                Ok(CompartmentState {$($field:self.$field.parse::<f64>()
                    .map_err(|_|concat!("invalid bus stock ",stringify!($field)))?,)+})
            }
        }
        impl CompartmentState {
            fn encode(&self)->ExactStocks { ExactStocks {$($field:self.$field.to_string(),)+} }
            fn zeros()->Self {Self {$($field:0.,)+}}
            // Error-free TwoSum of each current stock with the compensated
            // increment. Preserve unspent low bits through partial saves.
            fn apply(self,d:&Transfers,mut carry:Self)->(Self,Self){
                let mut result=self;
                $(
                    (result.$field,carry.$field)=credited(self.$field,d.$delta,carry.$field);
                )+
                (result,carry)
            }
            fn valid_carry(&self,carry:&Self)->bool {
                carry.finite() $(&& carry.$field.abs()<=self.$field.abs()*f64::EPSILON)+
            }
            fn actual(&self,start:&Self, end_carry:&Self, start_carry:&Self)->Transfers {
                Transfers {$($delta:(self.$field-start.$field)+(end_carry.$field-start_carry.$field),)+}
            }
            fn displayed(&self,start:&Self)->Transfers {
                self.actual(start,&Self::zeros(),&Self::zeros())
            }
            fn finite(&self)->bool {true $(&& self.$field.is_finite())+}
        }
        impl Transfers {
            fn check(&self,ch:FluxChannel)->Result<(),String>{
                $(if !self.$delta.is_finite() || (self.$delta!=0. && !matches!(ch,$(FluxChannel::$channel)|+)) {
                    return Err(format!("invalid transfer {} for {ch:?}",stringify!($delta)));
                })+
                Ok(())
            }
            fn scale(&mut self,ratio:f64){$(self.$delta*=ratio;)+}
            fn add(&mut self,d:&Self){$(self.$delta+=d.$delta;)+}
        }
    }
}

stocks! {
    urea_tbw_delta_mmol,d_urea_mmol,"mmol urea relative to reference",[Hepatic,Renal],"zero_delta","missing_store","omit_store";
    amino_acid_ecf_delta_mmol,d_amino_acid_ecf_mmol,"mmol alpha-amino N relative to reference",[Metabolism,Hepatic],"zero_delta","missing_store","omit_store";
    muscle_protein_delta_kg,d_muscle_protein_kg,"kg dry protein relative to reference",[Metabolism],"zero_delta","missing_store","omit_store";
    adipose_tg_delta_kg,d_adipose_tg_kg,"kg anhydrous triglyceride relative to reference",[Metabolism],"zero_delta","missing_store","omit_store";
    po4_ecf_delta_mmol,d_po4_ecf_mmol,"mmol po4_ecf relative to reference",[AcidBase,Fluid,Renal],"zero_delta","zero_text","omit_zero_text";
    po4_icf_delta_mmol,d_po4_icf_mmol,"mmol po4_icf relative to reference",[AcidBase],"zero_delta","zero_text","omit_zero_text";
    mg_ecf_delta_mmol,d_mg_ecf_mmol,"mmol mg_ecf relative to reference",[AcidBase,Fluid,Renal],"zero_delta","zero_text","omit_zero_text";
    mg_icf_delta_mmol,d_mg_icf_mmol,"mmol mg_icf relative to reference",[AcidBase],"zero_delta","zero_text","omit_zero_text";
    ca_ecf_delta_mmol,d_ca_ecf_mmol,"mmol ca_ecf relative to reference",[Fluid,Renal],"zero_delta","zero_text","omit_zero_text";
    plasma_volume_l,d_water_plasma_l,"L of intravascular plasma",[Fluid,Renal,Pulmonary,Haemostasis];
    interstitial_volume_l,d_water_isf_l,"L of non-pulmonary interstitial fluid",[Fluid,Pulmonary];
    intracellular_volume_l,d_water_icf_l,"L of cellular water (excludes separately tracked erythrocytes)",[Fluid,Renal];
    rbc_volume_l,d_rbc_l,"L of packed erythrocytes",[Haemostasis];
    extravascular_lung_water_l,d_evlw_l,"L of lung water, excluded from the other ISF stock",[Fluid,Pulmonary];
    sodium_ecf_mmol,d_na_ecf_mmol,"mmol extracellular sodium",[Fluid,Renal,Haemostasis];
    potassium_ecf_mmol,d_k_ecf_mmol,"mmol extracellular potassium",[AcidBase,Fluid,Renal,Haemostasis];
    potassium_icf_mmol,d_k_icf_mmol,"mmol intracellular potassium",[AcidBase];
    chloride_ecf_mmol,d_cl_ecf_mmol,"mmol extracellular chloride",[Fluid,Renal,AcidBase,Haemostasis];
    albumin_plasma_g,d_albumin_g,"g plasma albumin",[Fluid,Renal,Hepatic,Haemostasis];
    albumin_isf_delta_g,d_albumin_isf_g,"g interstitial albumin relative to the reference inventory",[Fluid],"zero_delta","missing_tissue","omit_tissue";
    chylomicron_tg_plasma_delta_mmol,d_cm_tg_mmol,"mmol dietary chylomicron triglyceride in plasma",[Metabolism],"zero_delta","missing_tissue","omit_tissue";
    scfa_portal_delta_mmol,d_scfa_mmol,"mmol portal acetate, propionate and residual butyrate",[Metabolism,Hepatic],"zero_delta","missing_tissue","omit_tissue";
    glucose_ecf_mmol,d_glucose_mmol,"mmol extracellular glucose",[Metabolism,Renal,Hepatic];
    glucose_tissue_delta_mmol,d_glucose_tissue_mmol,"mmol slow tissue glucose relative to basal, separate from glycogen",[Metabolism],"zero_delta","missing_tissue","omit_tissue";
    liver_glycogen_mmol,d_liver_glycogen_mmol,"mmol glucose equivalents in liver",[Metabolism,Hepatic];
    muscle_glycogen_mmol,d_muscle_glycogen_mmol,"mmol glucose equivalents in muscle",[Metabolism];
    ketone_ecf_mmol,d_ketone_mmol,"mmol extracellular ketone equivalents",[Metabolism,Hepatic,Renal];
    lactate_ecf_mmol,d_lactate_mmol,"mmol extracellular lactate",[Metabolism,Hepatic];
    nefa_ecf_mmol,d_nefa_mmol,"mmol extracellular nonesterified fatty acids",[Metabolism,Hepatic];
    insulin_plasma_pmol,d_insulin_pmol,"pmol circulating insulin",[Metabolism];
    glucagon_plasma_pmol,d_glucagon_pmol,"pmol circulating glucagon",[Metabolism];
    hco3_ecf_mmol,d_hco3_ecf_mmol,"mmol extracellular bicarbonate",[AcidBase,Renal,Haemostasis];
    ammonia_plasma_umol,d_ammonia_umol,"umol plasma ammonia",[Hepatic,Renal];
    bilirubin_plasma_umol,d_bilirubin_umol,"umol plasma bilirubin",[Hepatic];
    clotting_factors_2_7_9_10_frac,d_clotting_factor_frac,"fraction of reference factor activity, not a mass",[Haemostasis];
    hepatic_synthetic_reserve,d_hepatic_reserve,"fraction of synthetic capacity, not a mass",[Hepatic];
    paco2_mmhg,d_paco2_mmhg,"mmHg respiratory boundary, not a conserved stock",[Pulmonary];
    pao2_mmhg,d_pao2_mmhg,"mmHg respiratory boundary, not a conserved stock",[Pulmonary];
    svr_log,svr_log_delta,"ln systemic resistance relative to reference",[Circulation,Fluid,Metabolism,Hepatic];
    pvr_log,pvr_log_delta,"ln pulmonary resistance relative to reference",[Pulmonary,Circulation];
    contractility_log,contractility_log_delta,"ln pump drive relative to reference",[Circulation,Metabolism];
    r_aff_log,r_aff_log_delta,"ln afferent resistance relative to reference",[Renal];
    r_eff_log,r_eff_log_delta,"ln efferent resistance relative to reference",[Renal];
}

pub(crate) struct Stores {
    pub fat: f64, pub protein: f64, pub aa: f64, pub urea: f64, pub tbw: f64,
    pub mass: f64, pub fixed: f64, pub bmr_ratio: f64,
}
impl CompartmentState {
    pub(crate) fn stores(&self, subject: Subject) -> Stores {
        let r = Self::reference(subject);
        let (kg, fat0, protein0) = if subject.male() { (73., 13.5, 10.5) } else { (60., 16.5, 6.2) };
        let tbw0 = r.ecf_l() + r.intracellular_volume_l;
        let tbw = self.ecf_l() + self.intracellular_volume_l;
        let fat = fat0 + self.adipose_tg_delta_kg;
        let protein = protein0 + self.muscle_protein_delta_kg;
        // The structural remainder is constant. Evaluate changes from the
        // exact reference, never count wet muscle on top of ICF.
        let fixed = kg - tbw0 - 1.09 * r.rbc_volume_l - fat0 - protein0
            - 0.00016214 * (r.liver_glycogen_mmol + r.muscle_glycogen_mmol);
        let mass = kg + (tbw - tbw0) + 1.09 * (self.rbc_volume_l - r.rbc_volume_l)
            + self.adipose_tg_delta_kg + self.muscle_protein_delta_kg
            + 0.00016214 * ((self.liver_glycogen_mmol - r.liver_glycogen_mmol)
                + (self.muscle_glycogen_mmol - r.muscle_glycogen_mmol));
        let bmr_ratio = (22. * (protein + fixed) + 4.5 * fat)
            / (22. * (protein0 + fixed) + 4.5 * fat0);
        // Reuse the assay's molecule / N convention for the reference only.
        // The live delta has a single owner and no second elimination clock.
        let urea0 = crate::biliary_and_hepatic_detox::urea::Pool::new(5., tbw0);
        Stores {
            fat, protein, mass, tbw, fixed, bmr_ratio,
            aa: 3.2 * r.ecf_l() + self.amino_acid_ecf_delta_mmol,
            urea: urea0.retained_n().val() / 2000. + self.urea_tbw_delta_mmol,
        }
    }
}
impl CompartmentState {
    /// Round 1 resting adapter. Compartment conventions and unobserved
    /// initialization assumptions are listed in R2_CONSERVATION_BUS_CONTRACT.
    pub fn reference(subject: Subject) -> Self {
        let (plasma, hct, ecf, icf, kg, evlw) = if subject.male() {
            (3.1, 0.44, 14., 28., 73., 0.51)
        } else {
            (2.6, 0.40, 11.2, 20.8, 60., 0.42)
        };
        Self {
            plasma_volume_l: plasma,
            interstitial_volume_l: ecf - plasma - evlw,
            intracellular_volume_l: icf,
            rbc_volume_l: plasma * hct / (1. - hct),
            extravascular_lung_water_l: evlw,
            sodium_ecf_mmol: 140. * ecf,
            potassium_ecf_mmol: 4.2 * ecf,
            potassium_icf_mmol: 140. * icf,
            chloride_ecf_mmol: 104. * ecf,
            albumin_plasma_g: 43. * plasma,
            albumin_isf_delta_g: 0.,
            po4_ecf_delta_mmol: 0.,
            po4_icf_delta_mmol: 0.,
            mg_ecf_delta_mmol: 0.,
            mg_icf_delta_mmol: 0.,
            ca_ecf_delta_mmol: 0.,
            glucose_ecf_mmol: 91.76 / 18.016 * ecf,
            adipose_tg_delta_kg: 0.,
            muscle_protein_delta_kg: 0.,
            amino_acid_ecf_delta_mmol: 0.,
            urea_tbw_delta_mmol: 0.,
            glucose_tissue_delta_mmol: 0.,
            chylomicron_tg_plasma_delta_mmol: 0.,
            scfa_portal_delta_mmol: 0.,
            liver_glycogen_mmol: 207. * 1.44,
            muscle_glycogen_mmol: 83.3 * 0.4 * kg,
            ketone_ecf_mmol: 0.1 * ecf,
            lactate_ecf_mmol: ecf,
            nefa_ecf_mmol: 0.51 * ecf,
            insulin_plasma_pmol: 25.49 * plasma,
            glucagon_plasma_pmol: 93. / 3.485 * plasma,
            hco3_ecf_mmol: 24. * ecf,
            ammonia_plasma_umol: 30. * plasma,
            bilirubin_plasma_umol: 4.205973936108868 * plasma,
            clotting_factors_2_7_9_10_frac: 1.,
            hepatic_synthetic_reserve: 1.,
            paco2_mmhg: 40.,
            pao2_mmhg: 95.,
            svr_log: 0.,
            pvr_log: 0.,
            contractility_log: 0.,
            r_aff_log: 0.,
            r_eff_log: 0.,
        }
    }
    fn winter_paco2(&self) -> f64 {
        let hco3 = self.hco3_ecf_mmol / self.ecf_l();
        if hco3 > 24. {
            return crate::bus_lung_circulation::metabolic_co2(hco3);
        }
        // Preserve the DKA calculation, including its order of operations.
        (8. + 1.5 * self.hco3_ecf_mmol / self.ecf_l()).min(40.)
    }
    pub fn ecf_l(&self) -> f64 {
        self.plasma_volume_l + self.interstitial_volume_l + self.extravascular_lung_water_l
    }
    fn validate(&self) -> Result<(), String> {
        let s = self;
        if !s.finite()
            || s.plasma_volume_l <= 0.
            || s.intracellular_volume_l <= 0.
            || s.paco2_mmhg <= 0.
            || s.hco3_ecf_mmol <= 0.
            || [
                s.interstitial_volume_l,
                s.rbc_volume_l,
                s.extravascular_lung_water_l,
                s.sodium_ecf_mmol,
                s.potassium_ecf_mmol,
                s.potassium_icf_mmol,
                s.chloride_ecf_mmol,
                s.albumin_plasma_g,
                s.glucose_ecf_mmol,
                s.liver_glycogen_mmol,
                s.muscle_glycogen_mmol,
                s.ketone_ecf_mmol,
                s.lactate_ecf_mmol,
                s.nefa_ecf_mmol,
                s.insulin_plasma_pmol,
                s.glucagon_plasma_pmol,
                s.ammonia_plasma_umol,
                s.bilirubin_plasma_umol,
                s.pao2_mmhg,
            ]
            .iter()
            .any(|&x| x < 0.)
            || !(0.0..=1.).contains(&s.hepatic_synthetic_reserve)
            || !(0.0..=1.).contains(&s.clotting_factors_2_7_9_10_frac)
        {
            return Err("invalid or depleted conservation reservoir".into());
        }
        Ok(())
    }
}

/// Signed entry from outside the represented stocks. Sinks are negative.
/// A module must declare imports and exports independently of its proposals.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Boundary {
    #[serde(skip_serializing_if = "zero_delta")]
    pub urea_mmol: f64,
    #[serde(skip_serializing_if = "zero_delta")]
    pub amino_acid_n_mmol: f64,
    #[serde(skip_serializing_if = "zero_delta")]
    pub muscle_protein_kg: f64,
    #[serde(skip_serializing_if = "zero_delta")]
    pub adipose_tg_kg: f64,
    #[serde(default, skip_serializing_if="zero_delta")]
    pub po4_mmol: f64,
    #[serde(default, skip_serializing_if="zero_delta")]
    pub mg_mmol: f64,
    #[serde(default, skip_serializing_if="zero_delta")]
    pub ca_mmol: f64,
    pub water_l: f64,
    pub rbc_l: f64,
    pub sodium_mmol: f64,
    pub potassium_mmol: f64,
    pub chloride_mmol: f64,
    pub bicarbonate_mmol: f64,
    pub albumin_g: f64,
    #[serde(skip_serializing_if="zero_delta")]
    pub cm_tg_mmol: f64,
    #[serde(skip_serializing_if="zero_delta")]
    pub scfa_mmol: f64,
    /// Net crossing of the glucose + glycogen subledger, including
    /// glycerol. Subtract the internal component for whole carbon.
    pub glucose_equiv_mmol: f64,
    #[serde(skip_serializing_if = "zero_delta")]
    pub internal_glycerol_c6_mmol: f64,
    pub ketone_mmol: f64,
    pub lactate_mmol: f64,
    pub nefa_mmol: f64,
    pub insulin_pmol: f64,
    pub glucagon_pmol: f64,
    pub ammonia_umol: f64,
    pub bilirubin_umol: f64,
}
impl Boundary {
    fn map_fields(
        &mut self,
        rhs: Self,
        carry: &mut Self,
        mut f: impl FnMut(&mut f64, f64, &mut f64),
    ) {
        macro_rules! visit { ($($field:ident),+) => {
            $(f(&mut self.$field,rhs.$field,&mut carry.$field);)+
        }; }
        visit!(
            po4_mmol, mg_mmol, ca_mmol,
            water_l,
            rbc_l,
            sodium_mmol,
            potassium_mmol,
            chloride_mmol,
            bicarbonate_mmol,
            albumin_g,
            cm_tg_mmol,
            scfa_mmol,
            glucose_equiv_mmol,
            internal_glycerol_c6_mmol,
            ketone_mmol,
            lactate_mmol,
            nefa_mmol,
            insulin_pmol,
            glucagon_pmol,
            ammonia_umol,
            adipose_tg_kg,
            muscle_protein_kg,
            amino_acid_n_mmol,
            urea_mmol,
            bilirubin_umol
        );
    }
    fn scale(&mut self, ratio: f64) {
        self.map_fields(Self::default(), &mut Self::default(), |x, _, _| *x *= ratio)
    }
    fn accumulate(&mut self, rhs: Self, carry: &mut Self) {
        self.map_fields(rhs, carry, |x, inc, rem| {
            (*x, *rem) = credited(*x, inc, *rem)
        })
    }
    fn measured(d: &Transfers) -> Self {
        Self {
            water_l: d.d_water_plasma_l + d.d_water_isf_l + d.d_water_icf_l + d.d_evlw_l,
            po4_mmol: d.d_po4_ecf_mmol + d.d_po4_icf_mmol,
            mg_mmol: d.d_mg_ecf_mmol + d.d_mg_icf_mmol,
            ca_mmol: d.d_ca_ecf_mmol,
            rbc_l: d.d_rbc_l,
            sodium_mmol: d.d_na_ecf_mmol,
            potassium_mmol: d.d_k_ecf_mmol + d.d_k_icf_mmol,
            chloride_mmol: d.d_cl_ecf_mmol,
            bicarbonate_mmol: d.d_hco3_ecf_mmol,
            albumin_g: d.d_albumin_g + d.d_albumin_isf_g,
            internal_glycerol_c6_mmol: 0.,
            cm_tg_mmol: d.d_cm_tg_mmol,
            scfa_mmol: d.d_scfa_mmol,
            glucose_equiv_mmol: d.d_glucose_mmol
                + d.d_glucose_tissue_mmol
                + d.d_liver_glycogen_mmol
                + d.d_muscle_glycogen_mmol,
            ketone_mmol: d.d_ketone_mmol,
            lactate_mmol: d.d_lactate_mmol,
            nefa_mmol: d.d_nefa_mmol,
            insulin_pmol: d.d_insulin_pmol,
            glucagon_pmol: d.d_glucagon_pmol,
            ammonia_umol: d.d_ammonia_umol,
            adipose_tg_kg: d.d_adipose_tg_kg,
            muscle_protein_kg: d.d_muscle_protein_kg,
            amino_acid_n_mmol: d.d_amino_acid_ecf_mmol,
            urea_mmol: d.d_urea_mmol,
            bilirubin_umol: d.d_bilirubin_umol,
        }
    }
    pub(crate) fn add(&mut self, b: Self) {
        self.map_fields(b, &mut Self::default(), |x, inc, _| *x += inc)
    }
    fn subtract(&mut self, b: Self) {
        self.map_fields(b, &mut Self::default(), |x, inc, _| *x -= inc)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct BalanceAudit {
    #[serde(skip)]
    pub max_n_residual_mmol: f64,
    #[serde(skip)]
    pub max_c6_residual_mmol: f64,
    pub boundary: Boundary,
    /// Largest absolute stock discrepancy in that stock's native units.
    pub max_mass_balance_residual: f64,
    /// Largest absolute discrepancy in water or erythrocytes, L.
    pub max_volume_balance_residual: f64,
    /// Largest absolute discrepancy across Na, K, Cl, HCO3, PO4, Mg and Ca, mmol.
    pub max_ion_balance_residual: f64,
    pub iterations: u8,
}
impl BalanceAudit {
    pub(crate) fn include_maxima(&mut self, other: &Self) {
        self.max_n_residual_mmol = self.max_n_residual_mmol.max(other.max_n_residual_mmol);
        self.max_c6_residual_mmol = self.max_c6_residual_mmol.max(other.max_c6_residual_mmol);
        self.iterations = self.iterations.max(other.iterations);
        self.max_volume_balance_residual = self
            .max_volume_balance_residual
            .max(other.max_volume_balance_residual);
        self.max_ion_balance_residual = self
            .max_ion_balance_residual
            .max(other.max_ion_balance_residual);
        self.max_mass_balance_residual = self
            .max_mass_balance_residual
            .max(other.max_mass_balance_residual);
    }
    fn check(d: &Transfers, b: Boundary, iterations: u8) -> Result<Self, String> {
        let a = Boundary::measured(d);
        let max_err = |errors: &[f64]| -> Result<f64, String> {
            if errors.iter().any(|v| !v.is_finite() || v.abs() >= TOL) {
                return Err(format!("unbalanced compartment transfer {errors:?}"));
            }
            Ok(errors.iter().map(|e| e.abs()).fold(0., f64::max))
        };
        // Internal TG hydrolysis contributes three C16 and one C3.
        // AA-N, dry protein, NH3 and urea are one elemental N ledger.
        let tg = (a.adipose_tg_kg - b.adipose_tg_kg) / KG_PER_NEFA;
        let c6 = a.glucose_equiv_mmol - b.glucose_equiv_mmol;
        let glycerol = b.internal_glycerol_c6_mmol + tg / 6.;
        let c16 = a.nefa_mmol - b.nefa_mmol + tg;
        let nitrogen = (a.muscle_protein_kg - b.muscle_protein_kg) * PROTEIN_N
            + (a.amino_acid_n_mmol - b.amino_acid_n_mmol)
            + 2. * (a.urea_mmol - b.urea_mmol)
            + (a.ammonia_umol - b.ammonia_umol) * 0.001;
        let finite = a.adipose_tg_kg != 0. || b.adipose_tg_kg != 0.
            || a.muscle_protein_kg != 0. || a.amino_acid_n_mmol != 0. || a.urea_mmol != 0.;
        let carbon = c6 + glycerol + (8. / 3.) * c16 + (a.lactate_mmol - b.lactate_mmol) * 0.5
            + (a.ketone_mmol - b.ketone_mmol) * (2. / 3.);
        Ok(Self {
            boundary: b,
            max_n_residual_mmol: nitrogen.abs(),
            max_c6_residual_mmol: carbon.abs(),
            iterations,
            max_volume_balance_residual: max_err(&[a.water_l - b.water_l, a.rbc_l - b.rbc_l])?,
            max_ion_balance_residual: max_err(&[
                a.po4_mmol - b.po4_mmol,
                a.mg_mmol - b.mg_mmol,
                a.ca_mmol - b.ca_mmol,
                a.sodium_mmol - b.sodium_mmol,
                a.potassium_mmol - b.potassium_mmol,
                a.chloride_mmol - b.chloride_mmol,
                a.bicarbonate_mmol - b.bicarbonate_mmol,
            ])?,
            max_mass_balance_residual: max_err(&[
                a.cm_tg_mmol - b.cm_tg_mmol,
                a.scfa_mmol - b.scfa_mmol,
                a.albumin_g - b.albumin_g,
                c6, glycerol, if finite { carbon } else { 0. },
                a.ketone_mmol - b.ketone_mmol,
                a.lactate_mmol - b.lactate_mmol,
                c16,
                a.insulin_pmol - b.insulin_pmol,
                a.glucagon_pmol - b.glucagon_pmol,
                if finite { nitrogen } else { a.ammonia_umol - b.ammonia_umol },
                a.bilirubin_umol - b.bilirubin_umol,
            ])?,
        })
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FluxProposal {
    // Endocrine response and integrated renal/dietary observations on the
    // renal proposal. A rejected transaction cannot advance them.
    #[serde(skip)]
    pub(crate) mineral_step: mineral::Increment,
    pub owner: OwnerDomain,
    pub channel: FluxChannel,
    pub delta: Transfers,
    pub boundary: Boundary,
    /// Optional transcapillary conductance in L/(h mmHg), Fluid channel only.
    #[serde(default)]
    pub starling_l_h_mmhg: f64,
    /// Optional cellular redistribution in mmol/(h pH unit), AcidBase only.
    #[serde(default)]
    pub k_shift_mmol_h_ph: f64,
}
impl FluxProposal {
    pub fn new(channel: FluxChannel, delta: Transfers, boundary: Boundary) -> Self {
        Self {
            mineral_step: [0.; 10],
            owner: channel.owner(),
            channel,
            delta,
            boundary,
            starling_l_h_mmhg: 0.,
            k_shift_mmol_h_ph: 0.,
        }
    }
    fn validate(&self, owner: OwnerDomain) -> Result<(), String> {
        if self.owner != owner || self.channel.owner() != owner {
            return Err("proposal owner mismatch".into());
        }
        self.delta.check(self.channel)?;
        for (gain, ch) in [
            (self.starling_l_h_mmhg, FluxChannel::Fluid),
            (self.k_shift_mmol_h_ph, FluxChannel::AcidBase),
        ] {
            if !gain.is_finite() || gain < 0. || (gain != 0. && ch != self.channel) {
                return Err("invalid coupled conductance".into());
            }
        }
        BalanceAudit::check(&self.delta, self.boundary, 0)?;
        Ok(())
    }
}

/// Source and Sink are external to the tracked inventory. Ecf is a
/// dissolved-solute pool, not a second water compartment.
#[derive(Debug, Clone, Copy, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Compartment {
    Source,
    Sink,
    Plasma,
    Interstitial,
    Intracellular,
    LungWater,
    RedCells,
    Ecf,
    LiverGlycogen,
    MuscleGlycogen,
}

/// The variant fixes the native unit for both legs, including the boundary.
#[derive(Debug, Clone, Copy, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Species {
    WaterL,
    RbcL,
    SodiumMmol,
    PotassiumMmol,
    ChlorideMmol,
    BicarbonateMmol,
    AlbuminG,
    GlucoseEquivMmol,
    KetoneMmol,
    LactateMmol,
    NefaMmol,
    InsulinPmol,
    GlucagonPmol,
    AmmoniaUmol,
    BilirubinUmol,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompartmentTransfer {
    pub from: Compartment,
    pub to: Compartment,
    pub species: Species,
    /// Nonnegative amount over snapshot.dt_h. Reverse the route for backflow.
    pub amount: f64,
}
impl CompartmentTransfer {
    fn exchange(
        d: &mut Transfers,
        from: Compartment,
        to: Compartment,
        species: Species,
        signed: f64,
    ) -> Result<(), String> {
        let (from, to) = if signed < 0. { (to, from) } else { (from, to) };
        Self {
            from,
            to,
            species,
            amount: signed.abs(),
        }
        .post(d, &mut Boundary::default())
    }
    fn post(&self, delta: &mut Transfers, boundary: &mut Boundary) -> Result<(), String> {
        use Compartment::*;
        use Species::*;
        if !self.amount.is_finite()
            || self.amount < 0.
            || self.from == self.to
            || self.to == Source
            || self.from == Sink
            || (self.from == Source && self.to == Sink)
        {
            return Err("invalid bus transfer direction or amount".into());
        }
        // Post only to private drafts. A bad second leg discards both.
        for (pool, value) in [(self.from, -self.amount), (self.to, self.amount)] {
            match (self.species, pool) {
                (species, Source | Sink) => {
                    let slot = match species {
                        WaterL => &mut boundary.water_l,
                        RbcL => &mut boundary.rbc_l,
                        SodiumMmol => &mut boundary.sodium_mmol,
                        PotassiumMmol => &mut boundary.potassium_mmol,
                        ChlorideMmol => &mut boundary.chloride_mmol,
                        BicarbonateMmol => &mut boundary.bicarbonate_mmol,
                        AlbuminG => &mut boundary.albumin_g,
                        GlucoseEquivMmol => &mut boundary.glucose_equiv_mmol,
                        KetoneMmol => &mut boundary.ketone_mmol,
                        LactateMmol => &mut boundary.lactate_mmol,
                        NefaMmol => &mut boundary.nefa_mmol,
                        InsulinPmol => &mut boundary.insulin_pmol,
                        GlucagonPmol => &mut boundary.glucagon_pmol,
                        AmmoniaUmol => &mut boundary.ammonia_umol,
                        BilirubinUmol => &mut boundary.bilirubin_umol,
                    };
                    *slot -= value;
                }
                (WaterL, Plasma) => delta.d_water_plasma_l += value,
                (WaterL, Interstitial) => delta.d_water_isf_l += value,
                (WaterL, Intracellular) => delta.d_water_icf_l += value,
                (WaterL, LungWater) => delta.d_evlw_l += value,
                (RbcL, RedCells) => delta.d_rbc_l += value,
                (SodiumMmol, Ecf) => delta.d_na_ecf_mmol += value,
                (PotassiumMmol, Ecf) => delta.d_k_ecf_mmol += value,
                (PotassiumMmol, Intracellular) => delta.d_k_icf_mmol += value,
                (ChlorideMmol, Ecf) => delta.d_cl_ecf_mmol += value,
                (BicarbonateMmol, Ecf) => delta.d_hco3_ecf_mmol += value,
                (AlbuminG, Plasma) => delta.d_albumin_g += value,
                (AlbuminG, Interstitial) => delta.d_albumin_isf_g += value,
                (GlucoseEquivMmol, Ecf) => delta.d_glucose_mmol += value,
                (GlucoseEquivMmol, LiverGlycogen) => delta.d_liver_glycogen_mmol += value,
                (GlucoseEquivMmol, MuscleGlycogen) => delta.d_muscle_glycogen_mmol += value,
                (KetoneMmol, Ecf) => delta.d_ketone_mmol += value,
                (LactateMmol, Ecf) => delta.d_lactate_mmol += value,
                (NefaMmol, Ecf) => delta.d_nefa_mmol += value,
                (InsulinPmol, Plasma) => delta.d_insulin_pmol += value,
                (GlucagonPmol, Plasma) => delta.d_glucagon_pmol += value,
                (AmmoniaUmol, Plasma) => delta.d_ammonia_umol += value,
                (BilirubinUmol, Plasma) => delta.d_bilirubin_umol += value,
                _ => return Err("species is not stored in that compartment".into()),
            }
        }
        Ok(())
    }
}
impl FluxProposal {
    /// A channel submits one net movement per species and directed route.
    /// Repeated doses on that route must be aggregated by the upstream owner.
    pub fn paired(channel: FluxChannel, entries: &[CompartmentTransfer]) -> Result<Self, String> {
        let mut proposal = Self::new(channel, Transfers::default(), Boundary::default());
        for (i, t) in entries.iter().enumerate() {
            if entries[..i]
                .iter()
                .any(|a| a.species == t.species && a.from == t.from && a.to == t.to)
            {
                return Err("duplicate paired transfer in one channel".into());
            }
            t.post(&mut proposal.delta, &mut proposal.boundary)?;
        }
        proposal.validate(channel.owner())?;
        Ok(proposal)
    }
}

/// Read-only observations. No proposal has a setter for these fields.
/// Concentration denominators are ECF (ions, glucose, lactate, ketones)
/// and plasma (albumin). Pressures are mmHg and resistance is mmHg min/L.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Intensives {
    #[serde(skip)]
    pub body_mass_kg: f64,
    #[serde(skip)]
    pub serum_urea_mmol_l: f64,
    #[serde(skip)]
    pub bun_mg_dl: f64,
    #[serde(skip)]
    pub effective_tonicity_mosm_kg: f64,
    #[serde(skip_serializing_if = "mineral::MineralSample::omit")]
    pub minerals: mineral::MineralSample,
    pub hematocrit_frac: f64,
    pub serum_na_mmol_l: f64,
    pub serum_k_mmol_l: f64,
    pub plasma_osmolality_mosm_kg: f64,
    pub plasma_albumin_g_dl: f64,
    /// Absolute non-pulmonary interstitial mass when redistribution is present.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub interstitial_albumin_g: Option<f64>,
    pub glucose_mg_dl: f64,
    pub ketone_mmol_l: f64,
    pub lactate_mmol_l: f64,
    pub strong_ion_diff_meq_l: f64,
    pub arterial_ph: f64,
    pub co_l_min: f64,
    pub map_mmhg: f64,
    pub cvp_mmhg: f64,
    pub la_pcwp_mmhg: f64,
    pub pa_mean_mmhg: f64,
    pub svr_mmhg_min_l: f64,
    pub pvr_mmhg_min_l: f64,
    pub hr_bpm: f64,
    pub renal_blood_flow_l_min: f64,
    pub hepatic_blood_flow_l_min: f64,
    /// Filtration rate in mL/min, read only.
    pub gfr_ml_min: f64,
    pub urine_flow_ml_min: f64,
}

/// PK sees a projection of the same commit. No additional scalar read from an organ.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct PkPhysiologyCoupling {
    /// Filtration rate in mL/min, read only.
    pub gfr_ml_min: f64,
    /// Relative to reference intrinsic clearance (dimensionless).
    pub cl_hepatic_scale: f64,
    /// Plasma albumin in g/dL.
    pub albumin_g_dl: f64,
    /// Total hepatic blood flow in L/min.
    pub q_hepatic_l_min: f64,
    /// Plasma, in L, excluding RBC volume.
    pub plasma_volume_l: f64,
}

/// Unique acid-base writer. SID is a reduced diagnostic. No second pH correction.
fn acid_base(s: &CompartmentState) -> (f64, f64) {
    crate::bus_metabolism_acidbase::acid_base(s)
}

// Frozen v1 observations predate ketoanion accounting. The legacy wire
// reports the visible (rounded stock) residual in addition to running the
// compensated engine checks. No active calculation uses this adapter.
pub(crate) fn probe_v1(mut snapshot: CompartmentSnapshot) -> CompartmentSnapshot {
    let s = snapshot.stocks;
    let ecf = s.ecf_l();
    let sid =
        (s.sodium_ecf_mmol + s.potassium_ecf_mmol - s.chloride_ecf_mmol - s.lactate_ecf_mmol) / ecf;
    snapshot.derived.minerals.legacy_probe = true;
    snapshot.derived.strong_ion_diff_meq_l = sid;
    // Stage 0 fixtures have neither a nitrogen source nor an assay.
    snapshot.derived.plasma_osmolality_mosm_kg = snapshot.derived.effective_tonicity_mosm_kg;
    snapshot
}

struct Flow {
    hr: f64,
    co0: f64,
    la: f64,
    urine0: f64,
    cvp: f64,
    svr: f64,
    pvr: f64,
    co: f64,
    renal_r: f64,
    conductance: f64,
}
fn circulation(subject: Subject, r: &CompartmentState, s: &CompartmentState) -> Flow {
    // Engineering closure for the reference fixture only. A shared
    // parallel renal bed and a series pulmonary load. Stage 1/2 owners
    // replace the constitutive laws, never this single assignment path.
    let (hr, co0, map0, cvp0, la0, pa0, urine0) = if subject.male() {
        (
            66.,
            5.016,
            93.38134,
            3.75637,
            8.41709,
            18.841544336573374,
            0.9675064961932629,
        )
    } else {
        (
            72.,
            4.608,
            90.6663,
            4.83225,
            10.16671,
            22.267299601361504,
            0.9651660593739659,
        )
    };
    let fill = (s.plasma_volume_l + s.rbc_volume_l) / (r.plasma_volume_l + r.rbc_volume_l);
    let cvp = cvp0 * fill;
    let la = la0 * fill;
    let svr0 = (map0 - cvp0) / co0;
    let pvr0 = (pa0 - la0) / co0;
    let renal_r = 0.5 * (s.r_aff_log.exp() + s.r_eff_log.exp());
    let conductance = 0.8 + 0.2 / renal_r;
    let svr = svr0 * s.svr_log.exp() / conductance;
    let pvr = pvr0 * s.pvr_log.exp();
    let co = co0 * fill * s.contractility_log.exp() * ((svr0 + pvr0) / (svr + pvr));
    Flow {
        hr,
        co0,
        la,
        urine0,
        cvp,
        svr,
        pvr,
        co,
        renal_r,
        conductance,
    }
}

impl Intensives {
    fn derive(subject: Subject, s: &CompartmentState) -> Result<Self, String> {
        s.validate()?;
        let r = CompartmentState::reference(subject);
        let ecf = s.ecf_l();
        let hct = s.rbc_volume_l / (s.plasma_volume_l + s.rbc_volume_l);
        let na = s.sodium_ecf_mmol / ecf;
        let k = s.potassium_ecf_mmol / ecf;
        let glucose = s.glucose_ecf_mmol / ecf;
        let (sid, ph) = acid_base(s);

        let Flow {
            hr,
            co0,
            la,
            urine0,
            cvp,
            svr,
            pvr,
            co,
            renal_r,
            conductance,
        } = circulation(subject, &r, s);
        let flow = co / co0 / conductance;
        let rbf = 0.2 * co0 * flow / renal_r;
        let gfr = 105.
            * (flow / renal_r)
            * ((1. - hct) / (1. - r.rbc_volume_l / (r.plasma_volume_l + r.rbc_volume_l)));
        let albumin = s.albumin_plasma_g / (10. * s.plasma_volume_l);
        let interstitial_albumin_g = if s.albumin_isf_delta_g == 0. {
            None
        } else {
            Some(albumin::inventory(&r, s)?)
        };
        let stores = s.stores(subject);
        if !(stores.fat >= 0.5 && stores.protein >= 1.5 && stores.aa >= 0.
            && stores.urea >= 0. && stores.mass.is_finite()) {
            return Err("depleted or invalid energy inventory".into());
        }
        let urea = stores.urea / stores.tbw;
        let tonic = 290. + 2. * (na - 140.) + (glucose - 91.76 / 18.016);
        let out = Self {
            body_mass_kg: stores.mass,
            serum_urea_mmol_l: urea,
            bun_mg_dl: 2.801 * urea,
            effective_tonicity_mosm_kg: tonic,
            minerals: mineral::MineralSample::derive(&r, s, albumin, ph)?,
            hematocrit_frac: hct,
            serum_na_mmol_l: na,
            serum_k_mmol_l: k,
            plasma_osmolality_mosm_kg: tonic + (urea - 5.),
            plasma_albumin_g_dl: albumin,
            interstitial_albumin_g,
            glucose_mg_dl: 18.016 * glucose,
            ketone_mmol_l: s.ketone_ecf_mmol / ecf,
            lactate_mmol_l: s.lactate_ecf_mmol / ecf,
            strong_ion_diff_meq_l: sid,
            arterial_ph: ph,
            co_l_min: co,
            map_mmhg: cvp + co * svr,
            cvp_mmhg: cvp,
            la_pcwp_mmhg: la,
            pa_mean_mmhg: la + co * pvr,
            svr_mmhg_min_l: svr,
            pvr_mmhg_min_l: pvr,
            hr_bpm: hr,
            renal_blood_flow_l_min: rbf,
            hepatic_blood_flow_l_min: 1.45 * flow,
            gfr_ml_min: gfr,
            urine_flow_ml_min: urine0 * (gfr / 105.),
        };
        if [
            ecf,
            hct,
            na,
            k,
            albumin,
            out.glucose_mg_dl,
            out.ketone_mmol_l,
            out.lactate_mmol_l,
            out.plasma_osmolality_mosm_kg,
            ph,
            out.map_mmhg,
            cvp,
            la,
            out.pa_mean_mmhg,
            svr,
            pvr,
            co,
            rbf,
            out.hepatic_blood_flow_l_min,
            gfr,
            out.urine_flow_ml_min,
            renal_r,
        ]
        .iter()
        .any(|x| !x.is_finite() || *x < 0.)
            || !sid.is_finite()
            || co <= 0.
            || svr <= 0.
            || pvr <= 0.
            || hct >= 1.
            || rbf + out.hepatic_blood_flow_l_min > co
            || gfr > rbf * (1. - hct) * 1000.
            || out.urine_flow_ml_min > gfr
        {
            return Err("invalid conservation intensive or perfusion budget".into());
        }
        Ok(out)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct CompartmentSnapshot {
    #[serde(skip)]
    pub(crate) calorimetry: Option<crate::bus_metabolism_acidbase::Calorimetry>,
    pub subject: Subject,
    // Upper bound for the experimental *increment* to oral water clearance.
    // This is solver history. The water itself is in the existing stocks.
    #[serde(skip)]
    oral_limit_ml: f64,
    // Fraction of recruitable distal dilution capacity, not a water stock.
    #[serde(skip)]
    oral_withdrawal: f64,
    #[serde(skip)]
    oral_duct: f64,
    /// Absolute left boundary in hours. dt_h is the proposed interval.
    pub time_h: f64,
    pub dt_h: f64,
    pub stocks: CompartmentState,
    pub derived: Intensives,
    pub pk: PkPhysiologyCoupling,
}
impl CompartmentSnapshot {
    pub fn pi_avail(&self) -> f64 { self.derived.minerals.pi_avail }
    fn new(
        subject: Subject,
        elapsed_us: u64,
        dt_us: u64,
        s: CompartmentState,
    ) -> Result<Self, String> {
        if s.chylomicron_tg_plasma_delta_mmol < 0. || s.scfa_portal_delta_mmol < 0. {
            return Err("negative meal stock".into());
        }
        if s.glucose_tissue_delta_mmol < -crate::bus_metabolism_acidbase::fed::basal_tissue(subject) {
            return Err("depleted tissue glucose".into());
        }
        let derived = Intensives::derive(subject, &s)?;
        let pk = PkPhysiologyCoupling {
            gfr_ml_min: derived.gfr_ml_min,
            cl_hepatic_scale: s.hepatic_synthetic_reserve,
            albumin_g_dl: derived.plasma_albumin_g_dl,
            q_hepatic_l_min: derived.hepatic_blood_flow_l_min,
            plasma_volume_l: s.plasma_volume_l,
        };
        Ok(Self {
            calorimetry: None,
            subject,
            oral_limit_ml: 0.,
            oral_withdrawal: 0.,
            oral_duct: 0.,
            time_h: elapsed_us as f64 / HOUR_US as f64,
            dt_h: dt_us as f64 / HOUR_US as f64,
            stocks: s,
            derived,
            pk,
        })
    }
}

/// The wire checkpoint stores exact decimal spellings, so JS number parsing
/// and the JSON fast float parser cannot perturb carry-over stocks.
/// Compensated cumulative nutrient receipts follow the physical state, including
/// the fractional preview and its replay anchor. No second solute stock.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub(crate) struct NitrogenLedger {
    pub elapsed_us: u64,
    pub fasting_us: u64,
    pub sums: [f64; 4], // diet N, urinary urea, bypass N (mmol), dietary TG (kg)
    carry: [f64; 4],
    pub calorimetry: Option<crate::bus_metabolism_acidbase::Calorimetry>,
}
impl NitrogenLedger {
    fn add(&mut self, us: u64, fasting: bool, values: [f64; 4]) {
        self.elapsed_us += us;
        self.fasting_us = if fasting { self.fasting_us + us } else { 0 };
        for (j, x) in values.into_iter().enumerate() {
            (self.sums[j], self.carry[j]) = credited(self.sums[j], x, self.carry[j]);
        }
    }

    fn encode(self) -> Option<SavedNitrogen> {
        (self.elapsed_us > 0).then(|| SavedNitrogen {
            version: 1, elapsed_us: self.elapsed_us, fasting_us: self.fasting_us,
            calorimetry: self.calorimetry.map(|v| v.encode()),
            totals: [self.sums, self.carry].map(|a| a.map(|v| v.to_string())),
        })
    }

    fn decode(value: Option<SavedNitrogen>, through: u64) -> Result<Self, String> {
        let mut a = Self::default();
        if let Some(saved) = value {
            if saved.version != 1 || saved.elapsed_us == 0 || saved.elapsed_us > through
                || saved.fasting_us > saved.elapsed_us {
                return Err("invalid nitrogen clock".into());
            }
            a.elapsed_us = saved.elapsed_us;
            a.fasting_us = saved.fasting_us;
            a.calorimetry = saved.calorimetry
                .map(crate::bus_metabolism_acidbase::Calorimetry::decode).transpose()?;
            let [sums, carry] = saved.totals;
            for j in 0..a.sums.len() {
                let parse = |s: &str| s.parse::<f64>().ok().filter(|x| x.is_finite())
                    .ok_or("invalid nitrogen ledger");
                a.sums[j] = parse(&sums[j])?;
                a.carry[j] = parse(&carry[j])?;
                if a.sums[j] < 0. || a.carry[j].abs() > f64::EPSILON * a.sums[j] {
                    return Err("invalid nitrogen carry".into());
                }
            }
        }
        Ok(a)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "SavedBus", into = "SavedBus")]
pub struct ConservationBusState {
    nitrogen: NitrogenLedger,
    mineral: mineral::Memory,
    subject: Subject,
    elapsed_us: u64,
    oral_limit_ml: f64,
    oral_withdrawal: f64,
    oral_duct: f64,
    fed: Option<crate::bus_metabolism_acidbase::fed::Signals>,
    stocks: CompartmentState,
    carry: CompartmentState,
    mito: Option<crate::molecular::bioenergetics::MitoState>,
}
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SavedNitrogen {
    version: u8,
    elapsed_us: u64,
    fasting_us: u64,
    totals: [[String; 4]; 2],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    calorimetry: Option<[String; 5]>,
}
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SavedBus {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    nitrogen: Option<SavedNitrogen>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mineral: Option<mineral::MineralSaved>,
    version: u8,
    subject: Subject,
    elapsed_us: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    oral_limit_ml: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    oral_withdrawal: Option<String>,
    // Dimensionless permeability memory, never an additional water stock.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    oral_duct: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    fed: Option<[String; 5]>,
    stocks: ExactStocks,
    carry: ExactStocks,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mito: Option<[String; 6]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mito_v2: Option<[String; 13]>,
    // Only during exposure/washout. The drug-free counterfactual is
    // necessary to subtract exercise even across a save boundary.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mito_control: Option<[String; 7]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mito_excess_export_mmol: Option<String>,
}
impl From<ConservationBusState> for SavedBus {
    fn from(s: ConservationBusState) -> Self {
        let mut stocks = s.stocks.encode();
        let mut carry = s.carry.encode();
        if s.stocks.chylomicron_tg_plasma_delta_mmol == 0. && s.carry.chylomicron_tg_plasma_delta_mmol == 0. {
            stocks.chylomicron_tg_plasma_delta_mmol.clear();
            carry.chylomicron_tg_plasma_delta_mmol.clear();
        }
        if s.stocks.scfa_portal_delta_mmol == 0. && s.carry.scfa_portal_delta_mmol == 0. {
            stocks.scfa_portal_delta_mmol.clear();
            carry.scfa_portal_delta_mmol.clear();
        }
        // Legacy hosts have no incremental tissue pool. An enrolled host
        // must write the signed amount AND its compensation even at zero.
        if s.fed.is_none() {
            stocks.glucose_tissue_delta_mmol.clear();
            carry.glucose_tissue_delta_mmol.clear();
        }
        // v1 and v2 have the reference tissue inventory and no carry.
        // v3 and v4 require both pieces of the redistributed amount.
        let redistributed = s.stocks.albumin_isf_delta_g != 0. || s.carry.albumin_isf_delta_g != 0.;
        if !redistributed {
            stocks.albumin_isf_delta_g.clear();
            carry.albumin_isf_delta_g.clear();
        }
        Self {
            nitrogen: s.nitrogen.encode(),
            mineral: mineral::MineralSaved::encode(s.mineral, s.subject, s.elapsed_us, &s.stocks, &s.carry),
            version: 1 + u8::from(s.fed.is_some()) + 2 * u8::from(redistributed),
            subject: s.subject,
            elapsed_us: s.elapsed_us,
            oral_duct: (s.oral_duct > 0.).then(|| s.oral_duct.to_string()),
            oral_withdrawal: (s.oral_withdrawal > 0.).then(|| s.oral_withdrawal.to_string()),
            oral_limit_ml: (s.oral_limit_ml > 0.).then(|| s.oral_limit_ml.to_string()),
            fed: s.fed.map(|x| x.encode()),
            stocks,
            carry,
            mito: s.mito.filter(|x| !x.live_mode).map(|x| x.encode()),
            mito_v2: s.mito.filter(|x| x.live_mode).map(|x| x.encode_live()),
            mito_control: s.mito.and_then(|x| x.encode_reference()),
            mito_excess_export_mmol: s.mito.and_then(|x| x.cumulative_excess_export_mmol)
                .map(|v| v.to_string()),
        }
    }
}
impl TryFrom<SavedBus> for ConservationBusState {
    type Error = String;
    fn try_from(mut s: SavedBus) -> Result<Self, String> {
        if !(1..=4).contains(&s.version) || s.elapsed_us > MAX_US {
            return Err("bus checkpoint version or clock".into());
        }
        if s.stocks.chylomicron_tg_plasma_delta_mmol.is_empty() != s.carry.chylomicron_tg_plasma_delta_mmol.is_empty() {
            return Err("incomplete dietary checkpoint".into());
        }
        if s.stocks.chylomicron_tg_plasma_delta_mmol.is_empty() {
            s.stocks.chylomicron_tg_plasma_delta_mmol = "0".into();
            s.carry.chylomicron_tg_plasma_delta_mmol = "0".into();
        }
        if s.stocks.scfa_portal_delta_mmol.is_empty() != s.carry.scfa_portal_delta_mmol.is_empty() {
            return Err("incomplete dietary checkpoint".into());
        }
        if s.stocks.scfa_portal_delta_mmol.is_empty() {
            s.stocks.scfa_portal_delta_mmol = "0".into();
            s.carry.scfa_portal_delta_mmol = "0".into();
        }
        let tissue_missing = s.stocks.albumin_isf_delta_g.is_empty();
        if tissue_missing != s.carry.albumin_isf_delta_g.is_empty() || tissue_missing != (s.version <= 2) {
            return Err("incomplete interstitial albumin checkpoint".into());
        }
        if tissue_missing {
            s.stocks.albumin_isf_delta_g = "0".into();
            s.carry.albumin_isf_delta_g = "0".into();
        }
        let missing = s.stocks.glucose_tissue_delta_mmol.is_empty();
        let no_carry = s.carry.glucose_tissue_delta_mmol.is_empty();
        if matches!(s.version, 2 | 4) && (s.fed.is_none() || missing || no_carry) {
            return Err("incomplete two_pool glucose checkpoint".into());
        }
        if s.version == 3 && s.fed.is_some() {
            return Err("inconsistent two_pool albumin checkpoint".into());
        }
        // Only the experimental v1 format omitted actual zero fields.
        if missing { s.stocks.glucose_tissue_delta_mmol = "0".into(); }
        if no_carry { s.carry.glucose_tissue_delta_mmol = "0".into(); }
        use crate::molecular::bioenergetics::MitoState;
        let mut mito = match (s.mito, s.mito_v2, s.mito_control) {
            (None, None, None) => None,
            (Some(old), None, None) => Some(MitoState::decode(old)?),
            (None, Some(bits), control) => Some(MitoState::decode_live(bits, control)?),
            _ => return Err("ambiguous mitochondrial checkpoint".into()),
        };
        if let Some(text) = s.mito_excess_export_mmol {
            let cell = mito.as_mut().ok_or("missing mitochondrial export owner")?;
            cell.cumulative_excess_export_mmol = Some(text.parse::<f64>().ok()
                .filter(|v| v.is_finite()).ok_or("invalid mitochondrial export integral")?);
        }
        let stocks = s.stocks.decode()?;
        let carry = s.carry.decode()?;
        let state = Self {
            mineral: mineral::MineralSaved::decode(s.mineral, s.subject, s.elapsed_us, &stocks, &carry)?,
            subject: s.subject,
            elapsed_us: s.elapsed_us,
            fed: s.fed.map(crate::bus_metabolism_acidbase::fed::Signals::decode).transpose()?,
            oral_duct: match s.oral_duct {
                None => 0.,
                Some(text) => text.parse::<f64>().ok()
                    .filter(|x| s.oral_limit_ml.is_some() && *x > 0. && *x <= 1.)
                    .ok_or("invalid oral duct memory")?,
            },
            oral_withdrawal: match s.oral_withdrawal {
                None => 0.,
                Some(text) => text.parse::<f64>().ok()
                    .filter(|x| s.oral_limit_ml.is_some() && *x > 0. && *x <= 1.)
                    .ok_or("invalid oral withdrawal memory")?,
            },
            oral_limit_ml: match s.oral_limit_ml {
                None => 0.,
                Some(text) => text.parse::<f64>().ok().filter(|x| x.is_finite() && *x > 0.)
                    .ok_or("invalid oral clearance limit")?,
            },
            nitrogen: NitrogenLedger::decode(s.nitrogen, s.elapsed_us)?,
            stocks,
            carry,
            mito,
        };
        if mito.is_some_and(|m| m.tagged_mmol > state.stocks.lactate_ecf_mmol) {
            return Err("mitochondrial tag exceeds shared lactate".into());
        }
        let x = state.stocks;
        if state.nitrogen.elapsed_us == 0 && (x.adipose_tg_delta_kg != 0.
            || x.muscle_protein_delta_kg != 0. || x.amino_acid_ecf_delta_mmol != 0.
            || x.urea_tbw_delta_mmol != 0.) {
            return Err("missing finite inventory ledger".into());
        }
        if state.fed.is_none() && state.stocks.glucose_tissue_delta_mmol != 0. {
            return Err("missing tissue glucose kinetics".into());
        }
        if !state.stocks.valid_carry(&state.carry) {
            return Err("invalid compensation in bus checkpoint".into());
        }
        let snapshot = state.snapshot(0)?;
        if missing && state.fed.is_some_and(|old| {
            old != crate::bus_metabolism_acidbase::fed::Signals::start(&snapshot)
        }) {
            return Err("missing tissue glucose in active legacy checkpoint".into());
        }
        Ok(state)
    }
}
#[test]
fn signed_tissue_and_filter_state_are_required_even_at_zero() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let mut host = ConservationBusState::reference(subject);
        let wire = serde_json::to_value(host).unwrap();
        assert_eq!(wire["version"], 1);
        assert!(wire["stocks"].get("glucose_tissue_delta_mmol").is_none());
        host.fed = Some(crate::bus_metabolism_acidbase::fed::Signals::start(&host.snapshot(0).unwrap()));
        for amount in [0., -1., 20.] {
            host.stocks.glucose_tissue_delta_mmol = amount;
            let wire = serde_json::to_value(host).unwrap();
            assert_eq!(wire["version"], 2);
            assert_eq!(serde_json::from_value::<ConservationBusState>(wire.clone()).unwrap(), host);
            for key in ["stocks", "carry"] {
                let mut bad = wire.clone();
                assert!(bad[key].as_object_mut().unwrap().remove("glucose_tissue_delta_mmol").is_some());
                assert!(serde_json::from_value::<ConservationBusState>(bad).is_err());
            }
            let mut bad = wire;
            bad.as_object_mut().unwrap().remove("fed").unwrap();
            assert!(serde_json::from_value::<ConservationBusState>(bad).is_err());
        }
    }
}

impl ConservationBusState {
    pub fn reference(subject: Subject) -> Self {
        Self {
            subject,
            elapsed_us: 0,
            oral_limit_ml: 0.,
            oral_withdrawal: 0.,
            oral_duct: 0.,
            nitrogen: NitrogenLedger::default(),
            stocks: CompartmentState::reference(subject),
            fed: None,
            carry: CompartmentState::zeros(),
            mineral: mineral::Memory::default(),
            mito: None,
        }
    }
    pub fn elapsed_us(&self) -> u64 {
        self.elapsed_us
    }
    pub fn snapshot(&self, dt_us: u64) -> Result<CompartmentSnapshot, String> {
        if self
            .elapsed_us
            .checked_add(dt_us)
            .is_none_or(|u| u > MAX_US)
        {
            return Err("invalid bus interval".into());
        }
        let mut snapshot = CompartmentSnapshot::new(self.subject, self.elapsed_us, dt_us, self.stocks)?;
        snapshot.calorimetry = self.nitrogen.calorimetry;
        snapshot.oral_limit_ml = self.oral_limit_ml;
        snapshot.oral_withdrawal = self.oral_withdrawal;
        snapshot.oral_duct = self.oral_duct;
        self.mineral.project(&mut snapshot.derived.minerals);
        Ok(snapshot)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Commit {
    /// Right endpoint. A read-only observation always has dt_h = 0.
    pub snapshot: CompartmentSnapshot,
    pub audit: BalanceAudit,
}

/// Only two Stage 0 groups have implicit edges. Respiratory and hepatic
/// signals are explicit boundary inputs, reduced exactly once. A future
/// owner adds its local closure here, never a call back into propose().
#[derive(Default)]
struct LocalFeedback {
    starling: f64,
    potassium: f64,
}
impl LocalFeedback {
    fn collect(&mut self, p: &FluxProposal) {
        match p.owner.coupled_group() {
            CoupledGroup::MetabAcidFluid => self.potassium += p.k_shift_mmol_h_ph,
            CoupledGroup::CardioRenalPk => self.starling += p.starling_l_h_mmhg,
            CoupledGroup::LungCirculation | CoupledGroup::LiverCoagBrain => {
                debug_assert_eq!((p.starling_l_h_mmhg, p.k_shift_mmol_h_ph), (0., 0.));
            }
        }
    }

    /// Implicit exchanges, expressed as signed plasma -> ISF litres
    /// and ICF -> ECF mmol K. Both residuals see the same trial. The
    /// Starling leg conserves ECF and therefore leaves [HCO3] unchanged.
    fn newton(
        self,
        start: &CompartmentSnapshot,
        carry: CompartmentState,
        net: &mut Transfers,
        live: Option<&active::Drive>,
    ) -> Result<u8, String> {
        let reference = CompartmentState::reference(start.subject);
        let x = start.stocks;
        let base = x.apply(net, carry).0;
        base.validate()?;
        // Use one pair of transfers before the water solve. Hepatic
        // turnover and shed plasma have already been booked by their owners.
        if live.is_some() && self.starling != 0. {
            let area = self.starling / crate::bus_cardiorenal_pk::STARLING_L_H_MMHG;
            let flow = crate::bus_cardiorenal_pk::relative_flow(start.subject, start.derived.co_l_min);
            albumin::exchange(&reference, &x, start.dt_h, area.min(flow), net)?;
        }
        // The lung owns respiratory compensation whenever it participates.
        if let Some(d) = live.filter(|d| d.ventilation && d.pulmonary.is_none()) {
            // The fasting branch uses the uninjured lung's continuous
            // small-deficit response. Preserve the established DKA path.
            let co2 = if d.metabolism.fasting && d.metabolism.insulin_deficiency == 0. {
                crate::bus_lung_circulation::metabolic_co2(base.hco3_ecf_mmol / base.ecf_l())
            } else { base.winter_paco2() };
            net.d_paco2_mmhg = co2 - x.paco2_mmhg;
        } else if let Some(d) = live.filter(|d| d.work_respiration && d.pulmonary.is_none()) {
            let dosed_hco3 = (d.metabolism.bicarbonate_mmol_h > 0.)
                .then(|| base.hco3_ecf_mmol / base.ecf_l());
            (net.d_paco2_mmhg, net.d_pao2_mmhg) =
                crate::bus_lung_circulation::exercise_gases(start, d.room_air_stimulus(), dosed_hco3);
        }
        let mixed = x.apply(net, carry).0;
        mixed.validate()?;
        let ph_delta = acid_base(&reference).1 - acid_base(&mixed).1;
        let k0 = reference.potassium_ecf_mmol / reference.ecf_l();
        // Freeze only the explicit vascular resistance and pump drive.
        // Hydrostatic pressure scales with blood volume. Recompute oncotic
        // pressure at each iterate, with the same committed albumin mass.
        let head = |s: &CompartmentState| {
            let f = circulation(start.subject, &reference, s);
            f.cvp + 0.2 * f.co * f.svr
        };
        let (slope, rest) = if let Some(d) = live {
            let h = d.pump.cvp + 0.2 * (d.pump.map - d.pump.cvp);
            (
                h / (reference.plasma_volume_l + reference.rbc_volume_l),
                h - 25.,
            )
        } else {
            (
                head(&mixed) / (mixed.plasma_volume_l + mixed.rbc_volume_l),
                head(&reference) - 25.,
            )
        };
        let albumin = 25. * mixed.albumin_plasma_g / 43.;
        // Oppose chronic loading of the fast intracellular buffer by
        // the metabolic Na/K pump with its own 0.40/h exchange rate.
        // The stand-alone kidney has no pump or direct access to ICF.
        // Freeze the loaded amount at the left edge; never debit it twice.
        let return_k = if live.is_some() {
            let extra = (start.stocks.potassium_icf_mmol - reference.potassium_icf_mmol).max(0.);
            extra * -(-0.40 * start.dt_h).exp_m1()
        } else {
            0.
        };
        let residual = |[water, k]: [f64; 2]| {
            let pv = mixed.plasma_volume_l - water;
            let pressure = slope * (pv + mixed.rbc_volume_l) - albumin / pv;
            let k_eq = k0 * ((mixed.potassium_icf_mmol - k) / reference.potassium_icf_mmol);
            let gradient = ph_delta - ((mixed.potassium_ecf_mmol + k) / mixed.ecf_l() - k_eq) / k0;
            [
                water - self.starling * start.dt_h * (pressure - rest),
                k - return_k - self.potassium * start.dt_h * gradient,
            ]
        };
        let norm = |r: [f64; 2]| r[0].abs().max(r[1].abs());
        let mut q = [0.; 2];
        let mut r = residual(q);
        for iteration in 1..=4 {
            if r[0].abs() < TOL && r[1].abs() < TOL {
                CompartmentTransfer::exchange(
                    net,
                    Compartment::Plasma,
                    Compartment::Interstitial,
                    Species::WaterL,
                    q[0],
                )?;
                CompartmentTransfer::exchange(
                    net,
                    Compartment::Intracellular,
                    Compartment::Ecf,
                    Species::PotassiumMmol,
                    q[1],
                )?;
                return Ok(iteration);
            }
            if iteration == 4 {
                break;
            }
            // Central differences in the native units of each exchange.
            // Keep the full matrix even when a cross derivative vanishes.
            let column = |j: usize| {
                let h = 6e-6 * q[j].abs().max(1.);
                let mut plus = q;
                let mut minus = q;
                plus[j] += h;
                minus[j] -= h;
                let a = residual(plus);
                let b = residual(minus);
                [(a[0] - b[0]) / (2. * h), (a[1] - b[1]) / (2. * h)]
            };
            let [a, c] = column(0);
            let [b, d] = column(1);
            let det = a * d - b * c;
            if !det.is_finite() || det.abs() < f64::EPSILON {
                break;
            }
            let dw = (d * r[0] - b * r[1]) / det;
            let dk = (a * r[1] - c * r[0]) / det;
            let mut damping = 1.;
            loop {
                let trial = [q[0] - damping * dw, q[1] - damping * dk];
                if trial[0] < mixed.plasma_volume_l
                    && trial[0] >= -mixed.interstitial_volume_l
                    && trial[1] <= mixed.potassium_icf_mmol
                    && trial[1] >= -mixed.potassium_ecf_mmol
                {
                    let next = residual(trial);
                    if norm(next) < norm(r) {
                        q = trial;
                        r = next;
                        break;
                    }
                }
                damping *= 0.5;
                if damping < 1. / 128. {
                    return Err("implicit exchange line search failed; subdivide".into());
                }
            }
        }
        Err("coupled exchange failed to converge; subdivide".into())
    }

    // Frozen Stage 0 observations and standalone non-renal proposals.
    fn solve(
        self,
        start: &CompartmentSnapshot,
        carry: CompartmentState,
        net: &mut Transfers,
    ) -> Result<u8, String> {
        if self.starling == 0. && self.potassium == 0. {
            return Ok(0);
        }
        let reference = CompartmentState::reference(start.subject);
        let base = start.stocks.apply(net, carry).0;
        base.validate()?;
        let mut iterations = 0;
        // CardioRenalPk: this edge only exchanges plasma with ISF.
        // It depends on the explicit lung load, but never on the K partition.
        if self.starling != 0. {
            let pressure = |s: &CompartmentState| {
                let f = circulation(start.subject, &reference, s);
                let map = f.cvp + f.co * f.svr;
                let albumin = s.albumin_plasma_g / (10. * s.plasma_volume_l);
                f.cvp + 0.2 * (map - f.cvp) - 25. * albumin / 4.3
            };
            let rest = pressure(&reference);
            let (water, n) = local_solve(base.plasma_volume_l, |plasma| {
                let amount = self.starling
                    * start.dt_h
                    * (pressure(&CompartmentState {
                        plasma_volume_l: plasma,
                        ..base
                    }) - rest);
                (
                    amount,
                    credited(
                        start.stocks.plasma_volume_l,
                        net.d_water_plasma_l - amount,
                        carry.plasma_volume_l,
                    )
                    .0,
                )
            })?;
            CompartmentTransfer::exchange(
                net,
                Compartment::Plasma,
                Compartment::Interstitial,
                Species::WaterL,
                water,
            )?;
            iterations = n;
        }
        // MetabAcidFluid: conserved ECF volume, fixed gas boundary. Compute
        // HH once. Only extracellular K participates in this local iteration.
        if self.potassium != 0. {
            let mixed = start.stocks.apply(net, carry).0;
            mixed.validate()?;
            let ph_delta = acid_base(&reference).1 - acid_base(&mixed).1;
            let k0 = reference.potassium_ecf_mmol / reference.ecf_l();
            // The feedback map is affine in extracellular K. Precondition
            // exactly if the fourth Picard defect |delta| * gain^3 would
            // exceed tolerance. Leave already contracting probes unchanged.
            let dt_gain = self.potassium * start.dt_h;
            let gain = dt_gain / (mixed.ecf_l() * k0) + dt_gain / reference.potassium_icf_mmol;
            let transfer_at = |amount: f64| {
                let moved = amount - mixed.potassium_ecf_mmol;
                let k_eq = k0 * ((mixed.potassium_icf_mmol - moved) / reference.potassium_icf_mmol);
                dt_gain * (ph_delta - (amount / mixed.ecf_l() - k_eq) / k0)
            };
            let delta = transfer_at(mixed.potassium_ecf_mmol);
            let mut guess = mixed.potassium_ecf_mmol;
            if delta.abs() * gain.powi(3) >= TOL * 0.5 {
                guess += delta / (1. + gain);
            }
            let (k, n) = local_solve(guess, |amount| {
                let transfer = transfer_at(amount);
                (
                    transfer,
                    credited(
                        start.stocks.potassium_ecf_mmol,
                        net.d_k_ecf_mmol + transfer,
                        carry.potassium_ecf_mmol,
                    )
                    .0,
                )
            })?;
            CompartmentTransfer::exchange(
                net,
                Compartment::Intracellular,
                Compartment::Ecf,
                Species::PotassiumMmol,
                k,
            )?;
            iterations = iterations.max(n);
        }
        Ok(iterations)
    }
}

/// Iterate one scalar closure, always relative to the immutable start.
/// The returned signed movement is posted only after convergence.
fn local_solve(mut x: f64, f: impl Fn(f64) -> (f64, f64)) -> Result<(f64, u8), String> {
    for n in 1..=4 {
        let (amount, next) = f(x);
        if !next.is_finite() || next < 0. {
            return Err("invalid coupled trial".into());
        }
        if (next - x).abs() < TOL {
            return Ok((amount, n));
        }
        x = next;
    }
    Err("bus coupling did not converge in four iterations; subdivide".into())
}

pub struct ConservationStepEngine<'a> {
    modules: [Option<&'a dyn FluxModule>; 4],
    count: usize,
    frozen_probe: bool,
}
impl<'a> ConservationStepEngine<'a> {
    /// Registration is independent of producer enumeration order.
    pub fn new(modules: &[&'a dyn FluxModule]) -> Result<Self, String> {
        // At most one writer per owner. Store the four module references
        // inline, compacted in owner order before applying any permutation.
        let mut slots = [None; 4];
        for &module in modules {
            let i = match module.owner() {
                OwnerDomain::MetabolismAcidbase => 0,
                OwnerDomain::CardiorenalPk => 1,
                OwnerDomain::LungCirculation => 2,
                OwnerDomain::LiverCoagBrain => 3,
            };
            if slots[i].replace(module).is_some() {
                return Err("duplicate owner domain".into());
            }
        }
        let mut registered = [None; 4];
        for (dst, module) in registered.iter_mut().zip(slots.into_iter().flatten()) {
            *dst = Some(module);
        }
        Ok(Self {
            modules: registered,
            count: modules.len(),
            frozen_probe: false,
        })
    }
    pub fn step(&self, state: &mut ConservationBusState, dt_us: u64) -> Result<Commit, String> {
        self.step_in_order(state, dt_us, FluxExecutionOrder::Canonical)
    }
    pub fn step_in_order(
        &self,
        state: &mut ConservationBusState,
        dt_us: u64,
        order: FluxExecutionOrder,
    ) -> Result<Commit, String> {
        // 1. Snapshot once. No treatment or flux executes at a zero horizon.
        let start = state.snapshot(dt_us)?;
        if dt_us == 0 || self.count == 0 {
            let audit = BalanceAudit::check(&Transfers::default(), Boundary::default(), 0)?;
            let snapshot = CompartmentSnapshot {
                time_h: (state.elapsed_us + dt_us) as f64 / HOUR_US as f64,
                dt_h: 0.,
                ..start
            };
            state.elapsed_us += dt_us;
            return Ok(Commit { snapshot, audit });
        }
        // 2. Permute actual evaluation, never the final reduction order.
        let modules = self.ordered(order);
        let mut proposals = Vec::new();
        for module in modules {
            for proposal in module.propose(&start)? {
                proposal.validate(module.owner())?;
                proposals.push(proposal);
            }
        }
        self.commit(state, dt_us, start, &mut proposals, None)
    }

    fn ordered(&self, order: FluxExecutionOrder) -> impl Iterator<Item = &'a dyn FluxModule> {
        let mut slots = self.modules;
        let modules = &mut slots[..self.count];
        match order {
            FluxExecutionOrder::Canonical => (),
            FluxExecutionOrder::Reversed => modules.reverse(),
            FluxExecutionOrder::Shuffled(mut seed) => {
                for i in (1..modules.len()).rev() {
                    seed = seed
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    modules.swap(i, ((seed >> 32) as usize) % (i + 1));
                }
            }
        }
        slots.into_iter().flatten()
    }

    /// Integrate one externally synchronized window. All modules see the
    /// same immutable start state. Slower owners supply a continuous flux
    /// integrated over their local span, apportioned over the active ticks.
    /// Split the window at every discontinuity (e.g. an instantaneous dose).
    /// A failed substep rolls back the entire external window.
    pub fn advance_multirate(
        &self,
        state: &mut ConservationBusState,
        dt_us: u64,
        schedule: SyncSchedule,
        order: FluxExecutionOrder,
    ) -> Result<Commit, String> {
        if dt_us == 0 || self.count == 0 {
            return self.step_in_order(state, dt_us, order);
        }
        state.snapshot(dt_us)?;
        let mut work = *state;
        let end = work.elapsed_us + dt_us;
        let mut held: Vec<_> = self
            .ordered(order)
            .into_iter()
            .map(|module| {
                (
                    module,
                    schedule.sync_interval_us(module.timescale()),
                    0u64,
                    Vec::<FluxProposal>::new(),
                )
            })
            .collect();
        // The shortest registered cadence divides every active cadence.
        let tick = held.iter().map(|h| h.1).min().unwrap();
        let mut pieces = Vec::with_capacity(8);
        let mut aggregate = BalanceAudit::check(&Transfers::default(), Boundary::default(), 0)?;
        let mut correction = Boundary::default();
        while work.elapsed_us < end {
            let now = work.elapsed_us;
            let width = (tick - now % tick).min(end - now);
            let start = work.snapshot(width)?;
            pieces.clear();
            for (module, period, span, proposals) in &mut held {
                if *span == 0 || now % *period == 0 {
                    *span = (*period - now % *period).min(end - now);
                    let local = CompartmentSnapshot {
                        dt_h: *span as f64 / HOUR_US as f64,
                        ..start
                    };
                    *proposals = module.propose(&local)?;
                    for p in proposals.iter() {
                        p.validate(module.owner())?;
                    }
                }
                let fraction = width as f64 / *span as f64;
                for p in proposals.iter() {
                    let mut piece = *p;
                    if width != *span {
                        piece.delta.scale(fraction);
                        piece.boundary.scale(fraction);
                        // Conductances are rates. The implicit solver applies
                        // them once over width, never over the owner period.
                    }
                    pieces.push(piece);
                }
            }
            let current = self
                .commit(&mut work, width, start, &mut pieces, None)?
                .audit;
            aggregate.include_maxima(&current);
            aggregate
                .boundary
                .accumulate(current.boundary, &mut correction);
        }
        let entire = BalanceAudit::check(
            &work.stocks.actual(&state.stocks, &work.carry, &state.carry),
            aggregate.boundary,
            aggregate.iterations,
        )?;
        aggregate.include_maxima(&entire);
        let snapshot = work.snapshot(0)?;
        *state = work;
        Ok(Commit {
            snapshot,
            audit: aggregate,
        })
    }

    fn commit(
        &self,
        state: &mut ConservationBusState,
        dt_us: u64,
        start: CompartmentSnapshot,
        proposals: &mut [FluxProposal],
        drive: Option<&active::Drive>,
    ) -> Result<Commit, String> {
        proposals.sort_unstable_by_key(|p| p.channel);
        if proposals.windows(2).any(|p| p[0].channel == p[1].channel) {
            return Err("duplicate flux channel".into());
        }
        debug_assert!(proposals.windows(2).all(|p| p[0].channel < p[1].channel));
        // 3. Always recompute trials from the original stocks. A feedback
        // solve must never book a dose, loss or exchange a second time.
        let mut net = Transfers::default();
        let mut boundary = Boundary::default();
        let coupled =
            !self.frozen_probe && proposals.iter().any(|p| p.channel == FluxChannel::Renal);
        let mut feedback = LocalFeedback::default();
        let mut mineral = state.mineral;
        for p in proposals {
            if p.channel == FluxChannel::Renal {
                mineral = mineral.apply(p.mineral_step);
                if !mineral.valid() { return Err("invalid committed mineral course".into()); }
            }
            net.add(&p.delta);
            boundary.add(p.boundary);
            feedback.collect(p);
        }
        let iterations = if coupled {
            feedback.newton(&start, state.carry, &mut net, drive)?
        } else {
            feedback.solve(&start, state.carry, &mut net)?
        };
        if drive.is_some() {
            // The tracked Cl compartment is extracellular. Book the
            // intracellular counterion accompanying net K redistribution at
            // that boundary, or prolonged K retention creates a spurious
            // extracellular negative anion gap. Total K remains unchanged.
            net.d_cl_ecf_mmol -= net.d_k_icf_mmol;
            boundary.chloride_mmol -= net.d_k_icf_mmol;
        }
        let (trial, carry) = start.stocks.apply(&net, state.carry);
        // 4. Audit the actual endpoint differences, not the requested deltas.
        // If a donor is depleted, reject the entire transaction. The owner
        // must limit both legs together or substep rather than clamp stocks.
        let candidate = ConservationBusState {
            mineral,
            subject: start.subject,
            elapsed_us: state.elapsed_us + dt_us,
            oral_limit_ml: state.oral_limit_ml,
            oral_withdrawal: state.oral_withdrawal,
            oral_duct: state.oral_duct,
            fed: state.fed,
            stocks: trial,
            carry,
            nitrogen: state.nitrogen,
            mito: state.mito,
        };
        let snapshot = candidate.snapshot(0)?;
        let audit = BalanceAudit::check(
            &trial.actual(&start.stocks, &carry, &state.carry),
            boundary,
            iterations,
        )?;
        *state = candidate;
        Ok(Commit { snapshot, audit })
    }
}

// Four named synthetic modules exercise the exact same engine as production.
// No untrusted JSON transfer list or direct intensive setter is exported to JS.
struct Fixture(OwnerDomain);
impl FluxModule for Fixture {
    fn owner(&self) -> OwnerDomain {
        self.0
    }
    fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
        use Compartment::*;
        use Species::*;
        let h = s.dt_h;
        let entry = |from, to, species, amount| CompartmentTransfer {
            from,
            to,
            species,
            amount,
        };
        Ok(match self.0 {
            OwnerDomain::MetabolismAcidbase => {
                let mut metabolism = FluxProposal::paired(
                    FluxChannel::Metabolism,
                    &[entry(
                        LiverGlycogen,
                        Ecf,
                        GlucoseEquivMmol,
                        0.002 * s.stocks.liver_glycogen_mmol * h,
                    )],
                )?;
                metabolism.delta.svr_log_delta = 0.001 * h;
                let mut acid = FluxProposal::paired(
                    FluxChannel::AcidBase,
                    &[entry(Ecf, Sink, BicarbonateMmol, 0.05 * h)],
                )?;
                acid.k_shift_mmol_h_ph = 0.002;
                vec![metabolism, acid]
            }
            OwnerDomain::CardiorenalPk => {
                let mut fluid = FluxProposal::paired(
                    FluxChannel::Fluid,
                    &[entry(Plasma, Interstitial, WaterL, 0.002 * h)],
                )?;
                fluid.starling_l_h_mmhg = 0.00002;
                let mut renal = FluxProposal::paired(
                    FluxChannel::Renal,
                    &[
                        entry(Plasma, Sink, WaterL, 0.001 * h),
                        entry(Ecf, Sink, SodiumMmol, 0.1 * h),
                    ],
                )?;
                renal.delta.r_aff_log_delta = 0.001 * h;
                vec![fluid, renal]
            }
            OwnerDomain::LungCirculation => {
                let mut pulmonary = FluxProposal::paired(
                    FluxChannel::Pulmonary,
                    &[entry(Plasma, LungWater, WaterL, 0.001 * h)],
                )?;
                pulmonary.delta.d_paco2_mmhg = 0.01 * h;
                pulmonary.delta.pvr_log_delta = 0.0005 * h;
                let mut pump = FluxProposal::paired(FluxChannel::Circulation, &[])?;
                pump.delta.contractility_log_delta = -0.0003 * h;
                pump.delta.svr_log_delta = -0.0004 * h;
                vec![pulmonary, pump]
            }
            OwnerDomain::LiverCoagBrain => {
                let mut liver = FluxProposal::paired(
                    FluxChannel::Hepatic,
                    &[
                        entry(Source, Plasma, AlbuminG, 0.02 * h),
                        entry(Plasma, Sink, AmmoniaUmol, 0.05 * h),
                    ],
                )?;
                liver.delta.d_hepatic_reserve = -0.001 * h;
                liver.delta.svr_log_delta = 0.0007 * h;
                let mut heme = FluxProposal::paired(FluxChannel::Haemostasis, &[])?;
                heme.delta.d_clotting_factor_frac = -0.001 * h;
                vec![liver, heme]
            }
        })
    }
}

const FIXTURES: [Fixture; 4] = [
    Fixture(OwnerDomain::MetabolismAcidbase),
    Fixture(OwnerDomain::CardiorenalPk),
    Fixture(OwnerDomain::LungCirculation),
    Fixture(OwnerDomain::LiverCoagBrain),
];

/// Frozen host adapter. A synthetic partial hour is a preview from its left
/// grid anchor. Save the anchor so a later continuation can replay just that
/// partial hour, rather than changing the integration grid at an observation.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct BusCheckpoint {
    probe: bool,
    elapsed_us: u64,
    anchor: ConservationBusState,
}
#[derive(Serialize)]
pub(crate) struct Summary {
    pub(crate) probe: bool,
    pub(crate) snapshot: CompartmentSnapshot,
    /// Worst residuals across substeps and the complete observation interval.
    audit: BalanceAudit,
}

pub(crate) fn run(
    subject: &str,
    start_us: u64,
    dt_us: u64,
    options: Option<&BusOptions>,
    saved: Option<&BusCheckpoint>,
) -> Result<(Summary, BusCheckpoint), String> {
    let subject = Subject::parse(subject)?;
    let probe = options.map_or_else(|| saved.is_some_and(|s| s.probe), |o| o.probe);
    let order = options.map_or(FluxExecutionOrder::Canonical, |o| o.order);
    let mut state = if let Some(cp) = saved {
        if cp.probe != probe
            || cp.anchor.subject != subject
            || cp.elapsed_us != start_us
            || cp.anchor.elapsed_us > start_us
            || (probe
                && (start_us - cp.anchor.elapsed_us >= HOUR_US
                    || cp.anchor.elapsed_us % HOUR_US != 0))
            || (!probe && cp.anchor.elapsed_us != start_us)
        {
            return Err("bus subject, mode or checkpoint clock mismatch".into());
        }
        cp.anchor
    } else {
        if probe && start_us != 0 {
            return Err("synthetic bus probe requires day-zero origin".into());
        }
        ConservationBusState {
            elapsed_us: start_us,
            ..ConservationBusState::reference(subject)
        }
    };
    let end = start_us
        .checked_add(dt_us)
        .filter(|u| *u <= MAX_US)
        .ok_or("bus clock overflow")?;
    if probe && end > 24 * HOUR_US {
        return Err("synthetic conservation probe is restricted to 24 h".into());
    }
    let modules = FIXTURES.each_ref().map(|f| f as &dyn FluxModule);
    // Only this fixture adapter opts into historical iteration rounding.
    let mut engine = ConservationStepEngine::new(if probe { &modules } else { &[] })?;
    engine.frozen_probe = probe;
    let mut audit = BalanceAudit::check(&Transfers::default(), Boundary::default(), 0)?;
    let mut anchor = state;
    let mut initial = state;
    // A previously observed partial hour is already accounted for.
    if state.elapsed_us < start_us {
        let partial = engine.step_in_order(&mut initial, start_us - state.elapsed_us, order)?;
        audit.boundary.subtract(partial.audit.boundary);
    }
    if dt_us == 0 {
        // A fractional anchor is replayed only to recover the observation,
        // never as part of the new zero-length interval.
        state = initial;
        audit = BalanceAudit::check(&Transfers::default(), Boundary::default(), 0)?;
    }
    while state.elapsed_us < end {
        let previous = state.stocks;
        let duration = if probe {
            HOUR_US.min(end - state.elapsed_us)
        } else {
            end - state.elapsed_us
        };
        let last = engine.step_in_order(&mut state, duration, order)?.audit;
        if !probe || duration == HOUR_US {
            anchor = state
        }
        let visible = BalanceAudit::check(
            &state.stocks.displayed(&previous),
            last.boundary,
            last.iterations,
        )?;
        audit.include_maxima(&visible);
        audit.boundary.add(last.boundary);
    }
    // A sequence of individually acceptable steps must also close
    // end-to-end against the amounts actually imported and exported.
    let interval = BalanceAudit::check(
        &state.stocks.displayed(&initial.stocks),
        audit.boundary,
        audit.iterations,
    )?;
    audit.include_maxima(&interval);
    Ok((
        Summary {
            probe,
            snapshot: if probe {
                probe_v1(state.snapshot(0)?)
            } else {
                state.snapshot(0)?
            },
            audit,
        },
        BusCheckpoint {
            probe,
            elapsed_us: end,
            anchor,
        },
    ))
}
#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{json, Value};
    const BOTH: [Subject; 2] = [Subject::FemaleRef, Subject::MaleRef];
    #[test]
    fn b124_metabolic_targets_preserve_acid_and_cap_excess() {
        use crate::bus_lung_circulation::metabolic_co2;
        for subject in BOTH {
            let mut s = CompartmentState::reference(subject);
            for i in 0..=2400 {
                let h = f64::from(i) / 100.;
                let old = (40. - 1.2 * (24. - h).max(0.)).min(1.5 * h + 8.);
                assert_eq!(metabolic_co2(h).to_bits(), old.to_bits());
                s.hco3_ecf_mmol = h * s.ecf_l();
                let winter = (8. + 1.5 * s.hco3_ecf_mmol / s.ecf_l()).min(40.);
                assert_eq!(s.winter_paco2().to_bits(), winter.to_bits());
            }
            for h in [24.01, 28., 30., 45., 46., 60.] {
                s.hco3_ecf_mmol = h * s.ecf_l();
                let expected = (40. + 0.7 * (h - 24.)).min(55.);
                assert_eq!(metabolic_co2(h), expected);
                assert!((s.winter_paco2() - expected).abs() < 1e-12);
            }
        }
    }

    fn engine() -> ConservationStepEngine<'static> {
        ConservationStepEngine::new(&FIXTURES.each_ref().map(|p| p as &dyn FluxModule)).unwrap()
    }
    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < TOL, "{a} != {b}")
    }
    fn check(a: BalanceAudit) {
        assert!(a.max_volume_balance_residual < TOL);
        assert!(a.max_mass_balance_residual < TOL);
        assert!(a.max_ion_balance_residual < TOL);
        assert!(a.iterations <= 4);
    }
    #[test]
    fn every_reservoir_rejects_undeclared_fluxes_and_handles_explicit_inputs() {
        let samples = [
            FluxProposal::new(
                FluxChannel::Pulmonary,
                Transfers {
                    d_evlw_l: 0.001,
                    d_water_plasma_l: -0.001,
                    ..Default::default()
                },
                Boundary::default(),
            ),
            FluxProposal::new(
                FluxChannel::Metabolism,
                Transfers {
                    d_nefa_mmol: 1.,
                    d_lactate_mmol: 1.,
                    d_ketone_mmol: 1.,
                    d_insulin_pmol: 1.,
                    d_glucagon_pmol: 1.,
                    d_muscle_glycogen_mmol: 0.5,
                    d_glucose_mmol: -0.5,
                    ..Default::default()
                },
                Boundary {
                    nefa_mmol: 1.,
                    lactate_mmol: 1.,
                    ketone_mmol: 1.,
                    insulin_pmol: 1.,
                    glucagon_pmol: 1.,
                    ..Default::default()
                },
            ),
            FluxProposal::new(
                FluxChannel::Renal,
                Transfers {
                    d_na_ecf_mmol: -1.,
                    d_cl_ecf_mmol: -1.,
                    d_hco3_ecf_mmol: -1.,
                    d_k_ecf_mmol: -0.5,
                    ..Default::default()
                },
                Boundary {
                    sodium_mmol: -1.,
                    chloride_mmol: -1.,
                    bicarbonate_mmol: -1.,
                    potassium_mmol: -0.5,
                    ..Default::default()
                },
            ),
            FluxProposal::new(
                FluxChannel::Hepatic,
                Transfers {
                    d_albumin_g: 1.,
                    d_bilirubin_umol: 1.,
                    d_ammonia_umol: 1.,
                    ..Default::default()
                },
                Boundary {
                    albumin_g: 1.,
                    bilirubin_umol: 1.,
                    ammonia_umol: 1.,
                    ..Default::default()
                },
            ),
            FluxProposal::new(
                FluxChannel::Haemostasis,
                Transfers {
                    d_rbc_l: -0.01,
                    d_water_plasma_l: -0.02,
                    ..Default::default()
                },
                Boundary {
                    rbc_l: -0.01,
                    water_l: -0.02,
                    ..Default::default()
                },
            ),
        ];
        for mut p in samples {
            p.validate(p.owner).unwrap();
            // Swapping equal units between species or losing just one leg
            // cannot pass the declared-source check.
            p.boundary.lactate_mmol += 1.;
            p.boundary.ketone_mmol -= 1.;
            assert!(p.validate(p.owner).is_err());
        }
    }
    #[test]
    fn baseline_and_committed_pk_share_one_source() {
        for subject in BOTH {
            let mut state = ConservationBusState::reference(subject);
            let x = state.snapshot(0).unwrap();
            close(x.derived.serum_na_mmol_l, 140.);
            close(x.derived.serum_k_mmol_l, 4.2);
            close(x.derived.glucose_mg_dl, 91.76);
            close(x.derived.arterial_ph, 6.1 + 20f64.log10());
            close(
                x.derived.hematocrit_frac,
                if subject.male() { 0.44 } else { 0.40 },
            );
            close(x.pk.albumin_g_dl, 4.3);
            close(x.pk.gfr_ml_min, 105.);
            let rest = ConservationStepEngine::new(&[])
                .unwrap()
                .step(&mut state, HOUR_US)
                .unwrap();
            assert_eq!(rest.snapshot.stocks, x.stocks);
            assert_eq!(rest.snapshot.derived, x.derived);
            let y = engine().step(&mut state, HOUR_US).unwrap().snapshot;
            assert_eq!(y, state.snapshot(0).unwrap());
            assert_eq!(y.pk.plasma_volume_l, y.stocks.plasma_volume_l);
            assert_eq!(y.pk.cl_hepatic_scale, y.stocks.hepatic_synthetic_reserve);
            assert_eq!(y.pk.gfr_ml_min, y.derived.gfr_ml_min);
            assert_eq!(y.pk.q_hepatic_l_min, y.derived.hepatic_blood_flow_l_min);
            assert_eq!(y.pk.albumin_g_dl, y.derived.plasma_albumin_g_dl);
            assert!(y.pk.gfr_ml_min < x.pk.gfr_ml_min);
            assert!(y.derived.arterial_ph < x.derived.arterial_ph);
            assert!(y.derived.serum_k_mmol_l > x.derived.serum_k_mmol_l);
            assert!(y.stocks.potassium_icf_mmol < x.stocks.potassium_icf_mmol);
            assert_ne!(
                y.stocks.interstitial_volume_l,
                x.stocks.interstitial_volume_l + 0.002
            );
        }
    }

    struct Bad(Vec<FluxProposal>);
    impl FluxModule for Bad {
        fn owner(&self) -> OwnerDomain {
            OwnerDomain::CardiorenalPk
        }
        fn propose(&self, _: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
            Ok(self.0.clone())
        }
    }
    #[test]
    fn duplicate_owner_channel_wrong_author_and_depletion_fail_atomically() {
        assert!(ConservationStepEngine::new(&[&FIXTURES[0], &FIXTURES[0]]).is_err());
        let p = FluxProposal::new(
            FluxChannel::Fluid,
            Transfers::default(),
            Boundary::default(),
        );
        let mut foreign = p;
        foreign.channel = FluxChannel::Metabolism;
        let mut wrong = p;
        wrong.owner = OwnerDomain::LungCirculation;
        let mut unauthorised = p;
        unauthorised.delta.d_paco2_mmhg = 7.;
        let mut unbalanced = p;
        unbalanced.delta.d_water_plasma_l = 0.001;
        let mut overdraw = p;
        overdraw.delta.d_water_plasma_l = -4.;
        overdraw.delta.d_water_isf_l = 4.;
        let mut divergent = p;
        divergent.delta.d_water_plasma_l = -0.01;
        divergent.delta.d_water_isf_l = 0.01;
        divergent.starling_l_h_mmhg = 0.05;
        let mut nan = p;
        nan.delta.d_water_plasma_l = f64::NAN;
        let mut inf = p;
        inf.boundary.potassium_mmol = f64::INFINITY;
        for subject in BOTH {
            let initial = ConservationBusState::reference(subject);
            for proposals in [
                vec![p, p],
                vec![foreign],
                vec![wrong],
                vec![unauthorised],
                vec![unbalanced],
                vec![overdraw],
                vec![nan],
                vec![inf],
                vec![divergent],
            ] {
                let mut trial = initial;
                let bad = Bad(proposals);
                let bus = ConservationStepEngine::new(&[&bad]).unwrap();
                assert!(bus.step(&mut trial, HOUR_US).is_err(), "{:?}", bad.0);
                assert_eq!(initial, trial);
                assert_eq!(
                    bus.step(&mut trial, 0).unwrap().snapshot,
                    initial.snapshot(0).unwrap()
                );
            }
        }
        for field in [
            "map_mmhg",
            "gfr_override_ml_min",
            "serum_k_mmol_l",
            "arterial_ph",
        ] {
            assert!(serde_json::from_value::<Transfers>(json!({field:1.})).is_err());
        }
    }
    #[test]
    fn canonical_reversed_and_shuffled_are_identical_and_balanced() {
        let bus = engine();
        for subject in BOTH {
            let mut canonical = ConservationBusState::reference(subject);
            let initial = canonical.stocks;
            let mut expected = Boundary::default();
            for _ in 0..24 {
                let prior = canonical;
                let commit = bus.step(&mut canonical, HOUR_US).unwrap();
                check(commit.audit);
                assert!((2..=4).contains(&commit.audit.iterations));
                expected.add(commit.audit.boundary);
                for order in std::iter::once(FluxExecutionOrder::Reversed)
                    .chain((0..32).map(FluxExecutionOrder::Shuffled))
                {
                    let mut replay = prior;
                    let again = bus.step_in_order(&mut replay, HOUR_US, order).unwrap();
                    assert_eq!(again, commit);
                    assert_eq!(replay, canonical);
                }
            }
            let final_stocks = canonical.stocks;
            check(BalanceAudit::check(&final_stocks.displayed(&initial), expected, 0).unwrap());
            close(final_stocks.sodium_ecf_mmol - initial.sodium_ecf_mmol, -2.4);
            close(expected.water_l, -0.024);
            close(expected.sodium_mmol, -2.4);
            close(expected.ammonia_umol, -1.2);
            close(expected.albumin_g, 0.48);
            close(final_stocks.ecf_l() - initial.ecf_l(), -0.024);
            close(
                (final_stocks.potassium_ecf_mmol - initial.potassium_ecf_mmol)
                    + (final_stocks.potassium_icf_mmol - initial.potassium_icf_mmol),
                0.,
            );
            close(
                final_stocks.liver_glycogen_mmol + final_stocks.glucose_ecf_mmol,
                initial.liver_glycogen_mmol + initial.glucose_ecf_mmol,
            );
        }
    }
    #[test]
    fn six_hour_budget_closes_after_360_substeps() {
        for subject in BOTH {
            let mut state = ConservationBusState::reference(subject);
            let first = state.stocks;
            let bus = engine();
            let mut expected = Boundary::default();
            for _ in 0..360 {
                expected.add(bus.step(&mut state, HOUR_US / 60).unwrap().audit.boundary);
            }
            check(BalanceAudit::check(&state.stocks.displayed(&first), expected, 0).unwrap());
        }
    }

    #[test]
    fn refinement_converges_to_closed_form_donor_decay() {
        for subject in BOTH {
            let run = |n: u64| {
                let mut state = ConservationBusState::reference(subject);
                let exact = state.stocks.liver_glycogen_mmol * (-0.002_f64 * 24.).exp();
                let bus = engine();
                for _ in 0..24 * n {
                    check(bus.step(&mut state, HOUR_US / n).unwrap().audit)
                }
                (state.stocks.liver_glycogen_mmol - exact).abs()
            };
            let (a, b, c) = (run(1), run(2), run(4));
            assert!(a > 1.99 * b && b > 1.99 * c && c > 0.);
        }
    }

    fn host(
        id: &str,
        start: u64,
        dt: u64,
        order: FluxExecutionOrder,
        prev: Option<&BusCheckpoint>,
    ) -> (Summary, BusCheckpoint) {
        run(
            id,
            start,
            dt,
            Some(&BusOptions {
                probe: true,
                order,
                ..Default::default()
            }),
            prev,
        )
        .unwrap()
    }
    #[test]
    fn exact_restart_and_partial_hour_replay() {
        for id in ["female_ref", "male_ref"] {
            let (direct, saved) = host(id, 0, 24 * HOUR_US, FluxExecutionOrder::Canonical, None);
            for ends in [
                [6 * HOUR_US, 12 * HOUR_US, 24 * HOUR_US],
                [13_217, 4_311_111_111, 24 * HOUR_US],
            ] {
                let mut prior = None;
                let mut t = 0;
                let mut total = Boundary::default();
                for end in ends {
                    let (out, cp) =
                        host(id, t, end - t, FluxExecutionOrder::Reversed, prior.as_ref());
                    total.add(out.audit.boundary);
                    let raw = serde_json::to_string(&cp).unwrap();
                    prior = Some(serde_json::from_str(&raw).unwrap());
                    if end == 24 * HOUR_US {
                        assert_eq!(direct.snapshot, out.snapshot);
                        assert_eq!(serde_json::to_string(&saved).unwrap(), raw);
                        close(total.water_l, direct.audit.boundary.water_l);
                        close(total.sodium_mmol, direct.audit.boundary.sodium_mmol);
                    }
                    t = end;
                }
            }
            assert!(run(id, 0, 1, None, Some(&saved)).is_err());
            assert!(run(
                id,
                24 * HOUR_US,
                0,
                Some(&BusOptions::default()),
                Some(&saved)
            )
            .is_err());
            let mut tampered = json!(saved);
            tampered["anchor"]["carry"]["glucose_ecf_mmol"] = json!("0.5");
            assert!(serde_json::from_value::<BusCheckpoint>(tampered).is_err());
            let mut bad = json!(saved);
            bad["anchor"]["stocks"]["potassium_ecf_mmol"] = json!("-1");
            assert!(serde_json::from_value::<BusCheckpoint>(bad).is_err());
        }
    }
    #[test]
    fn old_living_checkpoints_and_optional_wire_are_compatible() {
        use crate::living_body::{step_json, step_string, LivingCheckpoint};
        use crate::research::ResearchEngine;
        let eng = ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        )
        .unwrap();
        for subject in ["female_ref", "male_ref"] {
            // Construct the legacy passive episode explicitly. Ordinary
            // new days now own a live clock and circulating inventory.
            let mut req = json!({"emit_checkpoint":true,"subject":subject,
                "elapsed_seconds":1.117223,"daily_life":{"enabled":false}});
            let old = step_json(&eng, &req.to_string()).unwrap();
            assert!(old.get("conservation_bus").is_none());
            let cp = &old["life_checkpoint"];
            assert!(cp.get("conservation_bus").is_none());
            serde_json::from_value::<LivingCheckpoint>(cp.clone()).unwrap();
            req["conservation_bus"] = json!({});
            let mut new = step_json(&eng, &req.to_string()).unwrap();
            assert_eq!(
                step_string(&eng, &req.to_string()).unwrap(),
                new.to_string()
            );
            new.as_object_mut().unwrap().remove("conservation_bus");
            new["life_checkpoint"]
                .as_object_mut()
                .unwrap()
                .remove("conservation_bus");
            assert_eq!(old, new);
            let resumed = step_json(
                &eng,
                &json!({"subject":subject,"checkpoint":cp,
               "elapsed_seconds":0.882777,"conservation_bus":{}})
                .to_string(),
            )
            .unwrap();
            assert_eq!(
                resumed["life_checkpoint"]["conservation_bus"]["elapsed_us"],
                2_000_000
            );
        }
    }
    fn fixture() -> String {
        let mut cases = Vec::new();
        for id in ["female_ref", "male_ref"] {
            let start = probe_v1(
                ConservationBusState::reference(Subject::parse(id).unwrap())
                    .snapshot(HOUR_US)
                    .unwrap(),
            );
            let mut proposals = Vec::<Value>::new();
            for module in &FIXTURES {
                for p in module.propose(&start).unwrap() {
                    let mut row = json!(p);
                    for k in ["boundary", "delta"] {
                        row[k]
                            .as_object_mut()
                            .unwrap()
                            .retain(|_, v| v.as_f64() != Some(0.));
                    }
                    proposals.push(row);
                }
            }
            let endpoint = |dt| host(id, 0, dt, FluxExecutionOrder::Canonical, None).0;
            cases.push(
                json!({"subject":id,"initial":start,"hour_one_proposals":proposals,
                "after_1h":endpoint(HOUR_US),"after_24h":endpoint(24*HOUR_US)}),
            );
        }
        serde_json::to_string_pretty(
            &json!({"schema":"kc.conservation_bus.stage0.v1","synthetic":true,
           "orders":["canonical","reversed",{"shuffled":21},{"shuffled":77}],
           "split_hours":[6,6,12],"cases":cases}),
        )
        .unwrap()
            + "\n"
    }
    #[test]
    fn paired_legs_validate_routes_and_source_sink_signs() {
        use Compartment::*;
        use Species::*;
        let pair = |from, to, species, amount| CompartmentTransfer {
            from,
            to,
            species,
            amount,
        };
        let water = pair(Plasma, Interstitial, WaterL, 0.04);
        let dose = pair(Source, Ecf, SodiumMmol, 3.);
        let p = FluxProposal::paired(FluxChannel::Fluid, &[water, dose]).unwrap();
        assert_eq!(p.delta.d_water_plasma_l, -0.04);
        assert_eq!(p.delta.d_water_isf_l, 0.04);
        assert_eq!(p.delta.d_na_ecf_mmol, 3.);
        assert_eq!(p.boundary.water_l, 0.);
        assert_eq!(p.boundary.sodium_mmol, 3.);
        assert!(FluxProposal::paired(
            FluxChannel::Renal,
            &[pair(Intracellular, Ecf, PotassiumMmol, 0.5)]
        )
        .is_err());
        let k = FluxProposal::paired(
            FluxChannel::AcidBase,
            &[
                pair(Intracellular, Ecf, PotassiumMmol, 0.5),
                pair(Ecf, Sink, PotassiumMmol, 0.25),
            ],
        )
        .unwrap();
        assert_eq!(
            (
                k.delta.d_k_ecf_mmol,
                k.delta.d_k_icf_mmol,
                k.boundary.potassium_mmol
            ),
            (0.25, -0.5, -0.25)
        );
        for invalid in [
            water,
            pair(Plasma, Ecf, WaterL, 0.04),
            pair(Ecf, Source, SodiumMmol, 1.),
            pair(Sink, Ecf, SodiumMmol, 1.),
            pair(Source, Sink, WaterL, 1.),
            pair(Plasma, Plasma, WaterL, 1.),
            pair(Source, Plasma, WaterL, -1.),
            pair(Source, Plasma, WaterL, f64::NAN),
            pair(Source, Plasma, WaterL, f64::INFINITY),
            pair(Ecf, MuscleGlycogen, GlucoseEquivMmol, 1.),
        ] {
            assert!(FluxProposal::paired(FluxChannel::Fluid, &[water, invalid]).is_err());
        }
        let too_much = FluxProposal::paired(
            FluxChannel::Fluid,
            &[pair(Plasma, Interstitial, WaterL, 4.)],
        )
        .unwrap();
        let bad = Bad(vec![too_much]);
        let engine = ConservationStepEngine::new(&[&bad]).unwrap();
        for subject in BOTH {
            let mut state = ConservationBusState::reference(subject);
            let before = state;
            assert!(engine.step(&mut state, HOUR_US).is_err());
            assert_eq!(state, before);
        }
    }

    struct Counted(OwnerDomain, std::cell::Cell<usize>);
    impl FluxModule for Counted {
        fn owner(&self) -> OwnerDomain {
            self.0
        }
        fn propose(&self, s: &CompartmentSnapshot) -> Result<Vec<FluxProposal>, String> {
            self.1.set(self.1.get() + 1);
            Fixture(self.0).propose(s)
        }
    }
    #[test]
    fn one_clock_subcycles_without_replaying_unrelated_owners() {
        let grid = SyncSchedule::default();
        assert_eq!(TimescaleTier::Fast.sync_interval_h(), 1. / 3600.);
        assert_eq!(TimescaleTier::Medium.sync_interval_h(), 1. / 60.);
        assert_eq!(TimescaleTier::Slow.sync_interval_h(), 1.);
        for (a, b, c) in [(0, 1, 1), (2, 3, 6), (2, 4, 5), (2, 4, 0)] {
            assert!(SyncSchedule::new(a, b, c).is_err())
        }
        assert!(grid.refined(0).is_err());
        assert!(grid.refined(3).is_err());
        for subject in BOTH {
            let counted = FIXTURES
                .each_ref()
                .map(|m| Counted(m.owner(), Default::default()));
            let bus =
                ConservationStepEngine::new(&counted.each_ref().map(|m| m as &dyn FluxModule))
                    .unwrap();
            let mut state = ConservationBusState::reference(subject);
            let before = state;
            let result = bus
                .advance_multirate(&mut state, HOUR_US, grid, FluxExecutionOrder::Canonical)
                .unwrap();
            check(result.audit);
            assert!(result.audit.iterations > 1);
            assert_eq!(counted.each_ref().map(|m| m.1.get()), [60, 60, 3600, 1]);
            close(result.audit.boundary.sodium_mmol, -0.1);
            close(result.audit.boundary.water_l, -0.001);
            close(
                result.snapshot.stocks.albumin_plasma_g - before.stocks.albumin_plasma_g,
                0.02,
            );
            close(result.snapshot.stocks.hepatic_synthetic_reserve, 0.999);
            close(result.snapshot.stocks.paco2_mmhg, 40.01);
            close(result.snapshot.time_h, 1.);
            for order in [
                FluxExecutionOrder::Shuffled(123),
                FluxExecutionOrder::Reversed,
            ] {
                let mut other = before;
                let trial = bus
                    .advance_multirate(&mut other, HOUR_US, grid, order)
                    .unwrap();
                assert_eq!(trial, result);
                assert_eq!(state, other);
            }
        }
    }

    #[test]
    fn multirate_refinement_splits_and_failure_are_deterministic() {
        let grid = SyncSchedule::new(30_000_000, 600_000_000, HOUR_US).unwrap();
        let bus = engine();
        for subject in BOTH {
            let initial = ConservationBusState::reference(subject);
            let mut direct = initial;
            let solve = |state: &mut ConservationBusState, dt, divisor| {
                bus.advance_multirate(
                    state,
                    dt,
                    grid.refined(divisor).unwrap(),
                    FluxExecutionOrder::Canonical,
                )
                .unwrap()
            };
            check(solve(&mut direct, 24 * HOUR_US, 1).audit);
            let mut split = initial;
            for hours in [6, 6, 12] {
                check(solve(&mut split, hours * HOUR_US, 1).audit);
                split = serde_json::from_str(&serde_json::to_string(&split).unwrap()).unwrap();
            }
            assert_eq!(direct, split);
            let err = |divisor| {
                let mut trial = initial;
                let out = solve(&mut trial, HOUR_US, divisor);
                (out.snapshot.stocks.liver_glycogen_mmol
                    - initial.stocks.liver_glycogen_mmol * (-0.002f64).exp())
                .abs()
            };
            assert!(err(1) > 1.98 * err(2) && err(2) > 1.98 * err(4));
            let mut partial = initial;
            for dt in [1_234_567, 31_512_123, 66_678_912] {
                let result = solve(&mut partial, dt, 1);
                close(
                    result.audit.boundary.albumin_g,
                    0.02 * dt as f64 / HOUR_US as f64,
                );
                close(
                    result.audit.boundary.sodium_mmol,
                    -0.1 * dt as f64 / HOUR_US as f64,
                );
            }
            // Four consecutive 1 L external debits. First two succeed,
            // later depletion must leave even the clock unchanged.
            let drain = Bad(vec![FluxProposal::paired(
                FluxChannel::Fluid,
                &[CompartmentTransfer {
                    from: Compartment::Plasma,
                    to: Compartment::Sink,
                    species: Species::WaterL,
                    amount: 1.,
                }],
            )
            .unwrap()]);
            let mut failed = initial;
            assert!(ConservationStepEngine::new(&[&drain])
                .unwrap()
                .advance_multirate(
                    &mut failed,
                    4 * 600_000_000,
                    grid,
                    FluxExecutionOrder::Reversed
                )
                .is_err());
            assert_eq!(failed, initial);
        }
    }

    #[test]
    fn compensated_ion_audit_is_independent_of_stock_magnitude() {
        for subject in BOTH {
            let mut initial = ConservationBusState::reference(subject);
            initial.stocks.potassium_icf_mmol = 8192.;
            let mut s = initial;
            let mut sum = Boundary::default();
            let mut carry = Boundary::default();
            for _ in 0..24 {
                let a = engine().step(&mut s, HOUR_US).unwrap().audit;
                assert!(a.max_ion_balance_residual < 1e-15);
                sum.accumulate(a.boundary, &mut carry);
            }
            let delta = s.stocks.actual(&initial.stocks, &s.carry, &initial.carry);
            let a = BalanceAudit::check(&delta, sum, 0).unwrap();
            assert!(a.max_ion_balance_residual < 1e-15, "{a:?}");
        }
    }

    #[test]
    fn frozen_dual_sex_fixture() {
        let locked = include_str!("../../../../tools/fixtures/r2_conservation_bus_fixtures.json");
        assert_eq!(fixture(), locked);
    }
}

#[cfg(test)]
mod phase3a {
    use super::*;
    use crate::bus_cardiorenal_pk as renal;

    #[test]
    fn binding_casr_romk_and_mineral_save() {
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let base = ConservationBusState::reference(subject);
            let legacy = serde_json::to_string(&base).unwrap();
            for key in ["po4_", "mg_", "ca_ecf_", "mineral"] {
                assert!(!legacy.contains(key));
            }
            assert_eq!(serde_json::from_str::<ConservationBusState>(&legacy).unwrap(), base);
            let e = base.stocks.ecf_l();
            let drive = renal::CardiorenalDrive::default();
            let observe = |s: ConservationBusState| {
                let x = s.snapshot(HOUR_US).unwrap();
                let law = renal::evaluate_renal_hemodynamics(&x, &drive);
                let f = mineral::renal(&x, &law, &drive);
                let m = x.derived.minerals;
                (m.ionized_ca_mmol_l, m.pth_pg_ml + f.hormones[0], law.urine_k_mmol_min)
            };
            let mut s = base;
            let mut acid = base;
            let mut low = base;
            s.stocks.paco2_mmhg = 24. / (0.03 * 10f64.powf(7.62 - 6.1));
            acid.stocks.paco2_mmhg = 24. / (0.03 * 10f64.powf(7.10 - 6.1));
            low.stocks.albumin_plasma_g = 20. * low.stocks.plasma_volume_l;
            low.stocks.ca_ecf_delta_mmol = (1.91 - mineral::CA0) * e;
            let (alk, high, _) = observe(s);
            let (ac, sup, _) = observe(acid);
            let (free, pth, _) = observe(low);
            println!("BIND {subject:?} alk={alk} pth={high} acid={ac} pth={sup} lowAlb={free} pth={pth}");
            assert!((s.snapshot(0).unwrap().derived.arterial_ph - 7.62).abs() < 1e-12);
            assert!((1.07..1.11).contains(&alk) && high > 60.);
            assert!((1.34..1.41).contains(&ac) && sup < 22.);
            assert!((1.20..1.24).contains(&free) && (32. ..40.).contains(&pth));
            let sample = base.snapshot(HOUR_US).unwrap();
            let law = renal::evaluate_renal_hemodynamics(&sample, &drive);
            let basal = mineral::renal(&sample, &law, &drive);
            assert_eq!(sample.pi_avail(), 1.);
            assert!(mineral::shift(&sample).iter().all(|v| v.abs() < 1e-14));
            let mut stimulus = sample;
            stimulus.derived.minerals.pth_pg_ml *= 2.;
            let high_pth = mineral::renal(&stimulus, &law, &drive);
            assert!(high_pth.tmp_gfr < basal.tmp_gfr && high_pth.urine[2] < basal.urine[2]);
            stimulus = sample;
            stimulus.derived.minerals.fgf23_ru_ml *= 2.;
            let stimulated = mineral::renal(&stimulus, &law, &drive);
            let mut gated = drive;
            gated.mineral_signals.kl_loss = 1.;
            let off = mineral::renal(&stimulus, &law, &gated);
            assert!(stimulated.tmp_gfr < basal.tmp_gfr && stimulated.hormones[1] < 0.);
            assert_eq!(off.tmp_gfr, basal.tmp_gfr);
            assert_eq!(off.hormones[1], basal.hormones[1]);
            let mut k = base;
            k.stocks.potassium_ecf_mmol = 3. * e;
            k.stocks.ca_ecf_delta_mmol = -0.20 * e;
            k.stocks.mg_ecf_delta_mmol = (0.45 - mineral::MG0) * e;
            let (_, blunted, loss) = observe(k);
            k.stocks.mg_ecf_delta_mmol = 0.;
            let (_, restored, norm) = observe(k);
            k.stocks.mg_ecf_delta_mmol = (0.35 - mineral::MG0) * e;
            let (_, severe, _) = observe(k);
            println!("ROMK {subject:?} loss={loss} restored={norm} ratio={} PTH={severe}/{blunted}/{restored}",loss/norm);
            assert!((2.53..2.56).contains(&(loss/norm)) && severe < blunted && blunted < restored);
            assert_eq!(mineral::romk_unblock(0.85),1.);
            for supply in [0., 8.] {
                // Same initial hypokalaemia and basal salt replacement.
                // Restore Mg only, without changing the K input or flow.
                let mut q = base;
                q.stocks.potassium_ecf_mmol = 3. * e;
                q.stocks.mg_ecf_delta_mmol = (0.45 - mineral::MG0) * e;
                let mut matched = drive;
                matched.mineral_supply.mg_mmol_day = Some(supply);
                let kidney = renal::Module::new(matched).unwrap();
                let engine = ConservationStepEngine::new(&[&kidney]).unwrap();
                for _ in 0..288 {
                    let c = engine.step(&mut q, HOUR_US / 12).unwrap();
                    assert!(c.audit.max_ion_balance_residual < 1e-12);
                }
                let v = q.snapshot(0).unwrap().derived;
                println!("K24 {subject:?} supply={supply} Mg={} K={}", v.minerals.magnesium_mmol_l, v.serum_k_mmol_l);
                if supply == 0. {
                    assert!(v.minerals.magnesium_mmol_l < 0.5 && v.serum_k_mmol_l < 3.2);
                } else {
                    assert!(v.minerals.magnesium_mmol_l > 0.75 && v.serum_k_mmol_l > 3.8);
                }
            }
            let mut wire = serde_json::to_value(k).unwrap();
            assert_eq!(serde_json::from_value::<ConservationBusState>(wire.clone()).unwrap(), k);
            wire["mineral"]["values"][1] = serde_json::json!("3ff0000000000000");
            assert!(serde_json::from_value::<ConservationBusState>(wire.clone()).is_err());
            wire.as_object_mut().unwrap().remove("mineral");
            assert!(serde_json::from_value::<ConservationBusState>(wire).is_err());
        }
    }
}
