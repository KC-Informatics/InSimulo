//! Illustrative secondary healing of an adult tibial/femoral shaft fracture.
//! Fractions describe progress, not probabilities of union or clinical release.
//! See docs/INJURY_REPAIR.md for source populations and modelling assumptions.
use super::{round4, smoothstep, BluntImpactInput};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FractureContext {
    /// Explicit communication with the outside. Never inferred from a bruise.
    pub open_fracture: bool,
    pub displaced: bool,
    pub reduced: bool,
    pub perfusion_impaired: bool,
    /// Separate from mechanical stabilization.
    pub prompt_wound_care: bool,
    /// Successful resolution in a hypothetical follow-up, not treatment advice.
    pub infection_control_day: Option<f64>,
    pub seed: u32,
    // Baseline exposures are owned by living_body. They cannot be forged here.
    #[serde(skip)]
    pub(crate) smoker_at_entry: bool,
    #[serde(skip)]
    pub(crate) glycaemic_burden: f64,
}
impl FractureContext {
    pub(crate) fn identity_eq(self, other: Self) -> bool {
        self.open_fracture == other.open_fracture
            && self.displaced == other.displaced
            && self.reduced == other.reduced
            && self.perfusion_impaired == other.perfusion_impaired
            && self.prompt_wound_care == other.prompt_wound_care
            && self.infection_control_day == other.infection_control_day
            && self.seed == other.seed
    }

    pub fn validate(self, site: &str) -> Result<(), String> {
        if !matches!(site, "femur" | "tibia") {
            return Err("fracture_context requires a supported shaft site".into());
        }
        if self.reduced && !self.displaced {
            return Err("reduction requires a displaced fracture".into());
        }
        if !self.open_fracture && (self.prompt_wound_care || self.infection_control_day.is_some()) {
            return Err("wound care context requires an explicit open fracture".into());
        }
        if self
            .infection_control_day
            .is_some_and(|d| !d.is_finite() || !(0.0..=3650.0).contains(&d))
        {
            return Err("invalid infection control day".into());
        }
        Ok(())
    }
}

fn draw(seed: u32, channel: u32) -> f64 {
    // Domain-separated fixed draws: frame count, time and care are never keys.
    let mut x = seed ^ channel;
    x = (x ^ (x >> 16)).wrapping_mul(0x7feb352d);
    x = (x ^ (x >> 15)).wrapping_mul(0x846ca68b);
    ((x ^ (x >> 16)) as f64 + 0.5) / 4294967296.0
}

pub(super) struct Repair {
    pub phase: &'static str,
    pub bridge: f64,
    pub stiffness: f64,
    pub restricted: bool,
    pub risk: f64,
    pub report: Value,
}

// Progress along an illustrative reference *bridging* trajectory. Late
// maturation takes months and persists after bridging has plateaued.
fn bridging(t: f64) -> f64 {
    if t < 7.0 {
        0.05 * t / 7.0
    } else if t < 21.0 {
        0.05 + 0.23 * ((t - 7.0) / 14.0)
    } else if t < 56.0 {
        0.28 + 0.52 * ((t - 21.0) / 35.0)
    } else {
        0.80 + 0.20 * (1.0 - (-(t - 56.0) / 49.0).exp())
    }
}

pub(super) fn evaluate(b: &BluntImpactInput, day: f64) -> Repair {
    let c = b.fracture_context.unwrap_or_default();
    let intervention = b.intervention_delay_min.unwrap_or_default() / 1440.0;
    let fixed = b.immobilized && day > intervention;
    let aligned = !c.displaced || (c.reduced && day > intervention);
    let mechanical_start = if b.immobilized {
        intervention
    } else {
        f64::INFINITY
    };
    let alignment_start = if c.displaced && c.reduced {
        intervention
    } else {
        f64::INFINITY
    };

    // A simulated early wound event, NOT a diagnosis of deep fracture-related
    // infection. No entry route from a closed bruise or from instability alone.
    let susceptibility = draw(c.seed, 0x2d675abd);
    let onset = 2.0 + 12.0 * draw(c.seed, 0x115b964d);
    let threshold = 0.12 * if c.prompt_wound_care { 0.43 } else { 1.0 };
    let infected_at = if c.open_fracture && susceptibility < threshold {
        onset
    } else {
        f64::INFINITY
    };
    let cleared_at = c
        .infection_control_day
        .filter(|t| *t > infected_at)
        .unwrap_or(f64::INFINITY);
    let occurred = day >= infected_at;
    let active = occurred && day < cleared_at;
    let infection_days = (day.min(cleared_at) - infected_at).max(0.0);
    let host = draw(c.seed, 0x5c68750b);
    // A mobility-sensitive subset loses useful contact without stabilization.
    // The displacement and loss of contact are different mechanisms.
    let gross_motion = host < 0.30;
    let drift = draw(c.seed, 0x1c84b926) < 0.55;
    let malaligned = !aligned || (drift && !fixed && day >= 14.0);
    let alignment_load = if malaligned {
        draw(c.seed, 0x43587cbf)
    } else {
        0.0
    };
    let host_factor =
        (if c.smoker_at_entry { 0.80 } else { 1.0 }) * (1.0 - 0.30 * c.glycaemic_burden);
    // Fixation restores mechanical contact, not the capacity to keep making
    // bone. In a susceptible subset, persistent ischaemic or metabolic stress
    // exhausts that capacity independently of motion and infection. These
    // scenario fractions and the 32-day decay time are illustrative, not
    // incidence estimates. Nonunion still requires observed failure to progress.
    let metabolic_impairment = host_factor < 0.65;
    let low_biology = c.perfusion_impaired || metabolic_impairment;
    let exhaustion_threshold = if c.perfusion_impaired { 0.25 } else { 0.0 }
        + if metabolic_impairment { 0.15 } else { 0.0 };
    let depleted = draw(c.seed, 0x52ccfba1) < exhaustion_threshold;
    let progress_at = |t: f64| {
        let mut cuts = [
            0.0,
            t,
            mechanical_start.min(t),
            alignment_start.min(t),
            infected_at.min(t),
            cleared_at.min(t),
        ];
        cuts.sort_by(f64::total_cmp);
        let mut progress = 0.0;
        for window in cuts.windows(2) {
            let (a, z) = (window[0], window[1]);
            if z <= a {
                continue;
            }
            let perfusion = if c.perfusion_impaired { 0.45 } else { 1.0 };
            let contact = if c.displaced && a < alignment_start {
                0.76
            } else {
                1.0
            };
            // Integrate the product of the time-varying responses exactly
            // between events. Splitting a visit must not change earlier healing.
            let (motion, mut decay) = if a >= mechanical_start {
                (1.0, 0.0)
            } else if gross_motion {
                (0.55 * (-a / 27.0).exp(), 1.0 / 27.0)
            } else {
                (0.5, 0.0)
            };
            // Evaluate at absolute time a, rather than restarting biological
            // repair at a support change, infection onset or resolution.
            let reserve = if depleted {
                decay += 1.0 / 32.0;
                0.5 * (-a / 32.0).exp()
            } else {
                1.0
            };
            let inflammation = if a >= infected_at && a < cleared_at {
                decay += 1.0 / 35.0;
                0.18 * (-(a - infected_at) / 35.0).exp()
            } else {
                1.0
            };
            let integral = if decay > 0.0 {
                -(-decay * (z - a)).exp_m1() / decay
            } else {
                z - a
            };
            progress +=
                integral * motion * perfusion * contact * inflammation * host_factor * reserve;
        }
        progress
    };
    let effective = progress_at(day);
    let bridge = bridging(effective);
    let mineral = smoothstep((effective - 14.0) / 112.0);
    let stiffness = (0.12 + 0.88 * mineral) * bridge;
    let function = stiffness
        * if malaligned {
            0.82 - 0.22 * alignment_load
        } else {
            1.0
        };
    let united = bridge >= 0.95;
    let gain = bridge - bridging(progress_at((day - 90.0).max(0.0)));
    let stalled = day >= 270.0 && !united && gain < 0.01;
    let outcome = if united && malaligned {
        "malunion"
    } else if united {
        "united"
    } else if stalled {
        "nonunion"
    } else if day >= 150.0 {
        "delayed_union"
    } else {
        "healing"
    };
    let phase = if effective < 7.0 {
        "phase_1_haematoma_inflammation"
    } else if effective < 21.0 {
        "phase_2_soft_fibrocartilage_callus"
    } else if effective < 56.0 {
        "phase_3_hard_woven_bone_callus"
    } else {
        "phase_4_cortical_remodeling"
    };
    let inflammation =
        (1.0 - (-infection_days / 3.0).exp()) * (-(day - cleared_at).max(0.0) / 10.0).exp();
    // Separate visible callus from useful bridging. Motion with preserved
    // biology can leave exuberant unbridged callus. Poor perfusion or
    // ongoing infection can produce scant callus. Morphology is illustrative.
    let phenotype = if !stalled {
        None
    } else if active || (occurred && fixed && !low_biology) {
        Some("infection_associated")
    } else if low_biology {
        Some("atrophic")
    } else {
        Some("hypertrophic")
    };
    let viability = (if low_biology { 0.24 } else { 1.0 }) * (1.0 - 0.86 * inflammation);
    let haematoma = (-day / 6.0).exp();
    let soft = smoothstep((effective - 2.0) / 15.0) * (-(effective - 20.0).max(0.0) / 23.0).exp();
    let woven =
        smoothstep((effective - 12.0) / 34.0) * (-(effective - 63.0).max(0.0) / 104.0).exp();
    let soft = (soft * if !fixed && gross_motion { 1.5 } else { 1.0 } * viability).min(1.0);
    let woven = woven * viability;
    let risk = if united {
        0.0
    } else {
        (0.05_f64
            + if fixed { 0.0 } else { 0.33 }
            + if c.perfusion_impaired { 0.20 } else { 0.0 }
            + if malaligned { 0.1 } else { 0.0 }
            + 0.35 * inflammation)
            .min(1.0)
    };
    Repair {
        phase,
        bridge,
        stiffness,
        restricted: bridge < 0.72 || !fixed && !united || malaligned || active,
        risk,
        report: json!({
            "outcome": outcome, "open_fracture": c.open_fracture,
            "stabilized": fixed, "malaligned": malaligned,
            "nonunion_pattern":phenotype,
            "illustrative_angulation_deg": if malaligned {round4(5.+15.*alignment_load)} else {0.},
            "illustrative_shortening_mm": if malaligned {round4(3.+12.*alignment_load)} else {0.},
            "illustrative_rotation_deg": if malaligned {round4(2.+10.*alignment_load)} else {0.},
            "mechanical_function_01":round4(function),
            "host_repair_factor":round4(host_factor),
            "biological_arrest":depleted && stalled,
            "deep_infection_status": if active && infection_days>=14. {"persistent_wound_requires_assessment"} else {"unconfirmed"},
            "systemic_complication_watch": active && infection_days>=7.,
            "perfusion_impaired":c.perfusion_impaired,
            "infection_state":if active {"active"} else if occurred {"resolved"} else {"none"},
            "infection_onset_day": if occurred {Some(round4(infected_at))} else {None},
            "inflammation_01": round4(inflammation),
            "haematoma_01": round4(haematoma), "soft_callus_01": round4(soft),
            "woven_callus_01": round4(woven), "mineral_maturity_01":round4(mineral),
            "bridge_gain_last_90_days":if day>=90.0 { Some(round4(gain)) } else { None },
            "scope":"Illustrative adult shaft repair. Wound infection scenario, not diagnosed deep FRI. Indices are not patient probabilities or clearance for activity."
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn case(seed: u32, open: bool, prompt: bool, fixed: bool) -> BluntImpactInput {
        BluntImpactInput {
            fracture_context: Some(FractureContext {
                open_fracture: open,
                prompt_wound_care: prompt,
                seed,
                ..Default::default()
            }),
            site: "tibia".into(),
            energy_joules: 300.,
            immobilized: fixed,
            elapsed_minutes: None,
            intervention_delay_min: None,
        }
    }
    #[test]
    fn fixed_low_supply_can_stall_without_motion_or_infection() {
        let mut count = 0;
        let mut no_gross_motion = false;
        for seed in 0..256 {
            let mut impaired = case(seed, false, false, true);
            impaired
                .fracture_context
                .as_mut()
                .unwrap()
                .perfusion_impaired = true;
            let y = evaluate(&impaired, 365.);
            let late = evaluate(&impaired, 730.);
            assert!(late.bridge >= y.bridge);
            assert_eq!(y.report["stabilized"], true);
            assert_eq!(y.report["infection_state"], "none");
            assert_eq!(evaluate(&impaired, 269.).report["biological_arrest"], false);
            if y.report["biological_arrest"] == true {
                count += 1;
                no_gross_motion |= draw(seed, 0x5c68750b) >= 0.30;
                assert_eq!(y.report["nonunion_pattern"], "atrophic");
                assert_eq!(late.report["nonunion_pattern"], "atrophic");
                assert!(late.bridge < 0.35);
                assert!(y.report["bridge_gain_last_90_days"].as_f64().unwrap() < 0.01);
            } else {
                assert_eq!(late.report["outcome"], "united");
            }
        }
        assert!(no_gross_motion && count > 0 && count < 256);
    }

    #[test]
    fn matched_courses_have_no_closed_infection_or_pre_onset_penalty() {
        let (mut late, mut early, mut nonunion, mut malunion) = (0, 0, 0, 0);
        for seed in 0..2048 {
            let closed = case(seed, false, false, true);
            let open = case(seed, true, false, true);
            let prompt = case(seed, true, true, true);
            let free = case(seed, false, false, false);
            let healed = evaluate(&closed, 365.);
            let without = evaluate(&open, 365.);
            let with = evaluate(&prompt, 365.);
            let loose = evaluate(&free, 365.);
            assert_eq!(healed.report["infection_state"], "none");
            assert_eq!(healed.report["outcome"], "united");
            assert_eq!(evaluate(&open, 1.).bridge, evaluate(&closed, 1.).bridge);
            assert!(with.bridge >= without.bridge && healed.bridge >= loose.bridge);
            if with.report["infection_state"] == "active" {
                assert_eq!(
                    without.report["infection_onset_day"],
                    with.report["infection_onset_day"]
                );
                early += 1;
            }
            if without.report["infection_state"] == "active" {
                late += 1;
            }
            if loose.report["outcome"] == "nonunion" {
                nonunion += 1;
            }
            if loose.report["outcome"] == "malunion" {
                malunion += 1;
            }
        }
        assert!(late > early && early > 0 && late < 2048);
        assert!(malunion > 0 && nonunion > 0 && nonunion + malunion < 2048);
        println!("2048 matched simulations, open infection {late} vs {early}, unstable nonunion {nonunion}, malunion {malunion}");
    }

    #[test]
    fn very_late_infection_control_never_flickers_hypertrophic() {
        let b = BluntImpactInput {
            fracture_context: Some(FractureContext {
                open_fracture: true,
                infection_control_day: Some(355.0),
                seed: 131,
                ..Default::default()
            }),
            site: "tibia".into(),
            energy_joules: 350.0,
            immobilized: true,
            elapsed_minutes: None,
            intervention_delay_min: None,
        };
        for day in [354.9, 355.0, 355.1, 355.5, 356.0] {
            let r = evaluate(&b, day);
            assert_ne!(
                r.report["nonunion_pattern"], "hypertrophic",
                "immobilized open fracture at day {day} must never flicker to hypertrophic"
            );
            if r.report["outcome"] == "nonunion" {
                assert_eq!(r.report["nonunion_pattern"], "infection_associated");
            }
        }
    }
}
