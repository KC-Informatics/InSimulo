//! Stateful "Save Person & Continue Life / Fork Branch" Checkpoint Engine (pure Rust).
//!
//! Supports BOTH:
//! - `schema_version == 1` (legacy disabled-ageing format, 100% bit-exact when ageing is off), and
//! - `schema_version == 2` (enabled whole-body ageing atlas continuity with exact unrounded `X`,
//!   telomeres, healthy & no-smoking reference shadows, structural hazard stocks, FMP, last host
//!   integrator state, and partial-day anchor so `180 + 185 d` and fractional resumes reproduce
//!   continuous runs cleanly!).

use serde::{Deserialize, Serialize};

pub const LIFE_CHECKPOINT_SCHEMA_VERSION: u32 = 1;
pub const LIFE_CHECKPOINT_SCHEMA_VERSION_V2: u32 = 2;
pub const LIFE_CHECKPOINT_SCHEMA_VERSION_V3: u32 = 3;

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SavedIrreversibleState {
    pub lv_scar_fraction: f64,
    pub alveolar_loss_fraction: f64,
    pub nephron_loss_fraction: f64,
    pub liver_fibrosis_f4: f64,
    pub brain_atrophy_fraction: f64,
    pub senescent_load: f64,
    pub telomere_kb: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SavedMetastaticSite {
    pub organ_id: String,
    pub organ_label: String,
    pub tropism_weight: f64,
    pub seeded: bool,
    pub seeded_day: Option<f64>,
    pub awakened: bool,
    pub awakened_day: Option<f64>,
    pub dormant: bool,
    pub colony_cells: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SavedCancerState {
    pub cancer_id: String,
    pub primary_organ: String,
    pub solid: bool,
    #[serde(default)]
    pub stage: Option<u8>,
    pub clones: [u64; 6],
    pub ever_emerged: [bool; 6],
    pub metastatic_sites: Vec<SavedMetastaticSite>,
    pub min_total_cells: f64,
    pub had_therapy_pressure: bool,
    pub had_response: bool,
    pub relapsed: bool,
    pub relapse_day: Option<f64>,
}

/// Anchor state at the last completed integer day (`elapsed_days.floor()`) when a run ended
/// mid-day, allowing seamless exact re-evaluation of the fractional step on resume.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PartialDayAnchor {
    pub anchor_elapsed_days: f64,
    pub x: f64,
    pub x_ref: f64,
    pub x_no_smoke: f64,
    pub telomere_kb: f64,
    pub h_wrinkle: f64,
    pub h_thin: f64,
    pub h_elast: f64,
    pub h_grey: f64,
    pub uv_y_integral: f64,
    pub y_integral: f64,
    pub lentigines_floor_01: f64,
    pub pack_years_cum: f64,
    #[serde(default)]
    pub interval_sig: [f64; 7],
}

/// Exact unrounded v2 whole-body ageing continuity payload (only present when `schema_version == 2`).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct AgeingCheckpointV2 {
    pub age_origin_years: f64,
    pub elapsed_days: f64,
    pub x: f64,
    pub x_ref: f64,
    pub x_no_smoke: f64,
    pub telomere_kb: f64,
    pub h_wrinkle: f64,
    pub h_thin: f64,
    pub h_elast: f64,
    pub h_grey: f64,
    pub uv_y_integral: f64,
    pub y_integral: f64,
    pub lentigines_floor_01: f64,
    pub pack_years_cum: f64,
    #[serde(default)]
    pub fmp_age_years: Option<f64>,
    #[serde(default)]
    pub adult_height_cm: Option<f64>,
    #[serde(default)]
    pub bsa_m2: Option<f64>,
    pub last_host_chemo: f64,
    pub last_host_infl: f64,
    pub last_host_organ_dmg: f64,
    #[serde(default)]
    pub partial_day_anchor: Option<Box<PartialDayAnchor>>,
}

impl AgeingCheckpointV2 {
    pub fn validate(&self) -> Result<(), String> {
        let check_fin = |v: f64, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(lo..=hi).contains(&v) {
                Err(format!(
                    "checkpoint.ageing_v2.{name} must be finite and within {lo}..={hi}"
                ))
            } else {
                Ok(())
            }
        };
        check_fin(self.age_origin_years, 18.0, 100.0, "age_origin_years")?;
        check_fin(self.elapsed_days, 0.0, 50_000.0, "elapsed_days")?;
        let cur_age = self.age_origin_years + self.elapsed_days / 365.25;
        if cur_age > 100.0 + 1e-6 {
            return Err("checkpoint.ageing_v2 exceeds maximum supported age 100.0".into());
        }
        check_fin(self.x, 0.0, 100.0, "x")?;
        check_fin(self.x_ref, 0.0, 100.0, "x_ref")?;
        check_fin(self.x_no_smoke, 0.0, 100.0, "x_no_smoke")?;
        check_fin(self.telomere_kb, 3.5, 15.0, "telomere_kb")?;
        check_fin(self.h_wrinkle, 0.0, 50.0, "h_wrinkle")?;
        check_fin(self.h_thin, 0.0, 50.0, "h_thin")?;
        check_fin(self.h_elast, 0.0, 50.0, "h_elast")?;
        check_fin(self.h_grey, 0.0, 50.0, "h_grey")?;
        check_fin(self.uv_y_integral, 0.0, 100.0, "uv_y_integral")?;
        check_fin(self.y_integral, 0.0, 100.0, "y_integral")?;
        check_fin(self.lentigines_floor_01, 0.0, 1.0, "lentigines_floor_01")?;
        check_fin(self.pack_years_cum, 0.0, 300.0, "pack_years_cum")?;
        if let Some(fmp) = self.fmp_age_years {
            check_fin(fmp, 40.0, 60.0, "fmp_age_years")?;
        }
        if let Some(h) = self.adult_height_cm {
            check_fin(h, 120.0, 230.0, "adult_height_cm")?;
        }
        if let Some(bsa) = self.bsa_m2 {
            check_fin(bsa, 1.0, 3.2, "bsa_m2")?;
        }
        check_fin(self.last_host_chemo, 0.0, 5.0, "last_host_chemo")?;
        check_fin(self.last_host_infl, 0.0, 1.0, "last_host_infl")?;
        check_fin(self.last_host_organ_dmg, 0.0, 1.0, "last_host_organ_dmg")?;
        if let Some(ref anc) = self.partial_day_anchor {
            check_fin(anc.anchor_elapsed_days, 0.0, self.elapsed_days, "partial_day_anchor.anchor_elapsed_days")?;
            check_fin(anc.x, 0.0, 100.0, "partial_day_anchor.x")?;
            check_fin(anc.x_ref, 0.0, 100.0, "partial_day_anchor.x_ref")?;
            check_fin(anc.x_no_smoke, 0.0, 100.0, "partial_day_anchor.x_no_smoke")?;
            check_fin(anc.telomere_kb, 3.5, 15.0, "partial_day_anchor.telomere_kb")?;
            check_fin(anc.h_wrinkle, 0.0, 50.0, "partial_day_anchor.h_wrinkle")?;
            check_fin(anc.h_thin, 0.0, 50.0, "partial_day_anchor.h_thin")?;
            check_fin(anc.h_elast, 0.0, 50.0, "partial_day_anchor.h_elast")?;
            check_fin(anc.h_grey, 0.0, 50.0, "partial_day_anchor.h_grey")?;
            check_fin(anc.uv_y_integral, 0.0, 100.0, "partial_day_anchor.uv_y_integral")?;
            check_fin(anc.y_integral, 0.0, 100.0, "partial_day_anchor.y_integral")?;
            check_fin(anc.lentigines_floor_01, 0.0, 1.0, "partial_day_anchor.lentigines_floor_01")?;
            check_fin(anc.pack_years_cum, 0.0, 300.0, "partial_day_anchor.pack_years_cum")?;
        }
        Ok(())
    }
}

/// Saved spontaneous de novo cancer onset record (persisted across v2 life checkpoints).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SavedSpontaneousCancer {
    pub onset_age_years: f64,
    pub onset_day: f64,
    pub cancer_id: String,
    pub cancer_label: String,
    pub primary_organ: String,
}

/// Saved chronological milestone event in a virtual person's life course.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SavedTimelineEvent {
    pub age_years: f64,
    pub day: f64,
    pub kind: String,
    pub summary: String,
}

/// Exact stateful life-course mortality & spontaneous cancer history persisted across v2 checkpoints.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SavedLifeCourseState {
    pub alive: bool,
    pub current_age_years: f64,
    #[serde(default)]
    pub death_age_years: Option<f64>,
    #[serde(default)]
    pub death_day: Option<f64>,
    #[serde(default)]
    pub cause_of_death: Option<String>,
    #[serde(default)]
    pub cause_category: Option<String>,
    #[serde(default)]
    pub spontaneous_cancer: Option<SavedSpontaneousCancer>,
    #[serde(default)]
    pub menopause_recorded: bool,
    #[serde(default)]
    pub timeline_events: Vec<SavedTimelineEvent>,
}

impl SavedLifeCourseState {
    pub fn validate(&self) -> Result<(), String> {
        if !self.current_age_years.is_finite() || !(18.0..=130.0).contains(&self.current_age_years)
        {
            return Err(
                "checkpoint.life_course_state.current_age_years must be finite and within 18..=130"
                    .into(),
            );
        }
        if let Some(da) = self.death_age_years {
            if !da.is_finite() || !(18.0..=130.0).contains(&da) {
                return Err(
                    "checkpoint.life_course_state.death_age_years must be finite and within 18..=130"
                        .into(),
                );
            }
        }
        if let Some(dd) = self.death_day {
            if !dd.is_finite() || !(0.0..=50_000.0).contains(&dd) {
                return Err(
                    "checkpoint.life_course_state.death_day must be finite and within 0..=50000"
                        .into(),
                );
            }
        }
        if !self.alive && self.death_age_years.is_none() {
            return Err("deceased checkpoint.life_course_state requires death_age_years".into());
        }
        if let Some(ref sc) = self.spontaneous_cancer {
            if !sc.onset_age_years.is_finite() || !(18.0..=130.0).contains(&sc.onset_age_years) {
                return Err("checkpoint.life_course_state.spontaneous_cancer.onset_age_years invalid".into());
            }
            if !sc.onset_day.is_finite() || !(0.0..=50_000.0).contains(&sc.onset_day) {
                return Err("checkpoint.life_course_state.spontaneous_cancer.onset_day invalid".into());
            }
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct LifeCheckpoint {
    pub schema_version: u32,
    pub subject: String,
    #[serde(default)]
    pub label: String,
    pub lived_days: f64,
    pub age_years: f64,
    pub biological_age_years: f64,
    #[serde(default)]
    pub stochastic_seed: Option<u64>,
    pub irreversible_state: SavedIrreversibleState,
    #[serde(default)]
    pub cancer_state: Option<SavedCancerState>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regulatory_memory: Option<crate::functional_regulation::Memory>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) regional_brain: Option<crate::brain_regional::Checkpoint>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) qt_adaptation: Option<crate::ecg_synthesis::Memory>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) liver_lobule: Option<crate::living_body::liver_lobule::Memory>,
    #[serde(default)]
    pub history_summary: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) nephron_balance: Option<crate::nephron_segments::Memory>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) nephron_recovery: Option<crate::nephron_segments::Recovery>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) fracture_history: Option<crate::trauma_biomech::FractureHistory>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ageing_v2: Option<AgeingCheckpointV2>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub life_course_state: Option<SavedLifeCourseState>,
}

impl LifeCheckpoint {
    pub fn validate(&self, requested_subject: &str) -> Result<(), String> {
        self.validate_with_cortical(requested_subject, None)
    }

    pub(crate) fn validate_with_cortical(
        &self, requested_subject: &str, cortical: Option<crate::genetic_profile::CorticalThreshold>,
    ) -> Result<(), String> {
        if let Some(state)=self.nephron_balance {state.validate()?;}
        if let Some(state) = self.nephron_recovery {
            state.validate()?;
        }
        if let Some(x) = self.qt_adaptation { x.validate()?; }
        if let Some(cp) = &self.regional_brain {
            cp.validate()?;
            if let Some(ag) = &self.ageing_v2 {
                // v1 lived_days is rounded on every save. Only v2 has a
                // second high-precision clock that can cross-check this.
                if (ag.elapsed_days*86_400_000_000. - cp.elapsed_us as f64).abs() > 4. {
                    return Err("regional and ageing clocks disagree".into());
                }
            }
        }
        match self.schema_version {
            LIFE_CHECKPOINT_SCHEMA_VERSION => {
                if self.ageing_v2.is_some() {
                    return Err("checkpoint.schema_version 1 must not include ageing_v2".into());
                }
                if self.life_course_state.is_some() {
                    return Err(
                        "checkpoint.schema_version 1 must not include life_course_state".into(),
                    );
                }
            }
            LIFE_CHECKPOINT_SCHEMA_VERSION_V2 => match self.ageing_v2 {
                Some(ref v2) => {
                    v2.validate()?;
                    if let Some(ref lc) = self.life_course_state {
                        lc.validate()?;
                    }
                }
                None => {
                    return Err("checkpoint.schema_version 2 requires ageing_v2 state".into());
                }
            },
            other => {
                return Err(format!(
                    "unsupported checkpoint.schema_version {other} (expected 1 or 2)"
                ));
            }
        }
        if !matches!(self.subject.as_str(), "female_ref" | "male_ref") {
            return Err(format!(
                "invalid checkpoint.subject '{}' (expected female_ref or male_ref)",
                self.subject
            ));
        }
        if requested_subject != "both" && self.subject != requested_subject {
            return Err(format!(
                "checkpoint.subject '{}' does not match requested subject '{}'",
                self.subject, requested_subject
            ));
        }
        if let Some(ref fh) = self.fracture_history {
            fh.validate(self.subject == "male_ref", cortical)?;
        }
        if !self.lived_days.is_finite() || !(0.0..=50_000.0).contains(&self.lived_days) {
            return Err("checkpoint.lived_days must be finite and within 0..=50000".into());
        }
        if !self.age_years.is_finite() || !(18.0..=130.0).contains(&self.age_years) {
            return Err("checkpoint.age_years must be finite and within 18..=130".into());
        }
        if !self.biological_age_years.is_finite()
            || !(18.0..=140.0).contains(&self.biological_age_years)
        {
            return Err(
                "checkpoint.biological_age_years must be finite and within 18..=140".into(),
            );
        }
        let s = &self.irreversible_state;
        let check01 = |v: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(0.0..=1.0).contains(&v) {
                Err(format!("checkpoint.irreversible_state.{name} must be within 0..=1"))
            } else {
                Ok(())
            }
        };
        check01(s.lv_scar_fraction, "lv_scar_fraction")?;
        check01(s.alveolar_loss_fraction, "alveolar_loss_fraction")?;
        check01(s.nephron_loss_fraction, "nephron_loss_fraction")?;
        check01(s.liver_fibrosis_f4, "liver_fibrosis_f4")?;
        check01(s.brain_atrophy_fraction, "brain_atrophy_fraction")?;
        if !s.senescent_load.is_finite() || !(0.0..=100.0).contains(&s.senescent_load) {
            return Err("checkpoint.irreversible_state.senescent_load must be within 0..=100".into());
        }
        if !s.telomere_kb.is_finite() || !(3.5..=15.0).contains(&s.telomere_kb) {
            return Err("checkpoint.irreversible_state.telomere_kb must be within 3.5..=15".into());
        }
        if let Some(memory) = &self.liver_lobule {
            memory.validate()?;
        }
        if let Some(memory) = &self.regulatory_memory {
            memory.validate()?;
            if let (Some(t), Some(c)) = (memory.primary, &self.cancer_state) {
                if crate::functional_regulation::Marker::for_cancer(&c.cancer_id)
                    != Some(t.assay.marker)
                {
                    return Err("saved tumour and regulatory tissue mismatch".into());
                }
            }
        }
        if let Some(ref cs) = self.cancer_state {
            if let Some(st) = cs.stage {
                if !(1..=4).contains(&st) {
                    return Err("checkpoint.cancer_state.stage must be within 1..=4".into());
                }
            }
            if !cs.min_total_cells.is_finite() || cs.min_total_cells < 0.0 {
                return Err("checkpoint.cancer_state.min_total_cells must be finite and >= 0".into());
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn valid_cp() -> LifeCheckpoint {
        LifeCheckpoint {
            schema_version: 1,
            subject: "female_ref".into(),
            label: "Day 180".into(),
            lived_days: 180.0,
            age_years: 40.5,
            biological_age_years: 43.2,
            stochastic_seed: Some(42),
            irreversible_state: SavedIrreversibleState {
                lv_scar_fraction: 0.12,
                alveolar_loss_fraction: 0.25,
                nephron_loss_fraction: 0.05,
                liver_fibrosis_f4: 0.0,
                brain_atrophy_fraction: 0.0,
                senescent_load: 6.5,
                telomere_kb: 7.9,
            },
            cancer_state: None,
            regulatory_memory: None,
            history_summary: vec!["Day 180: saved".into()],
            ageing_v2: None,
            life_course_state: None,
            regional_brain: None,
            nephron_balance: None,
            qt_adaptation: None,
            nephron_recovery: None,
            fracture_history: None,
            liver_lobule: None,
        }
    }

    #[test]
    fn fail_closed_validation_rejects_bad_version_subject_and_nan() {
        let ok = valid_cp();
        assert!(ok.validate("female_ref").is_ok());
        assert!(ok.validate("male_ref").is_err());

        let mut bad_ver = ok.clone();
        bad_ver.schema_version = 3;
        assert!(bad_ver.validate("female_ref").is_err());

        // v2 without ageing_v2 must fail closed
        let mut bad_v2 = ok.clone();
        bad_v2.schema_version = 2;
        assert!(bad_v2.validate("female_ref").is_err());

        let mut bad_nan = ok.clone();
        bad_nan.irreversible_state.lv_scar_fraction = f64::NAN;
        assert!(bad_nan.validate("female_ref").is_err());

        // Sex-specific fracture threshold and clock guards on saved fracture_history
        let mut fh_cp = ok.clone();
        let femur_330 = crate::trauma_biomech::BluntImpactInput {
            fracture_context: None,
            site: "femur".into(),
            energy_joules: 330.0,
            immobilized: true,
            intervention_delay_min: None,
            elapsed_minutes: None,
        };
        fh_cp.fracture_history = Some(crate::trauma_biomech::FractureHistory::new(
            &femur_330,
            14 * 86_400_000_000,
            false,
            0.0,
        ));
        assert!(fh_cp.validate("female_ref").is_ok());
        let mut male_sub = fh_cp.clone();
        male_sub.subject = "male_ref".into();
        assert!(male_sub.validate("male_ref").is_err());
        let mut bad_em = fh_cp.clone();
        bad_em.fracture_history.as_mut().unwrap().impact.elapsed_minutes = Some(60.0);
        assert!(bad_em.validate("female_ref").is_err());
    }
}
