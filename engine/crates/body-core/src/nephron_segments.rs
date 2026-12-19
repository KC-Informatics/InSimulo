//! Adult whole-kidney, quasi-steady serial transport at the observation time.
//! Challenge-induced deviations from renal_v2 drive a systemic balance.
//! Reductions of Layton-type transport (PMID 34169242, 35153824), not a cell
//! voltage solver. All fluxes are per minute, summed over both kidneys.
use crate::living_body::{effective_drug_scale_at, LivingBodyRequest};
use serde::{Deserialize, Serialize};
use serde_json::Value;

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Injury {
    ShortIschaemia,
    IschaemicAtn,
    Nephrotoxic,
    ChronicCkd,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Insult {
    pub(crate) kind: Injury,
    severity: f64,
}

#[derive(Clone, Copy, Debug, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Challenge {
    // Fractional block at site of action, not an administered dose.
    pub(crate) sglt2_inhibitor: f64,
    pub(crate) furosemide: f64,
    thiazide: f64,
    pub(crate) amiloride: f64,
    pub(crate) injury: Option<Insult>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Recovery {
    pub(crate) insult: Insult,
    pub(crate) elapsed_us: u64,
}

const DAY_US: f64 = 86_400_000_000.;
impl Recovery {
    pub(crate) fn validate(&self) -> Result<(), String> {
        if !(0.0..=1.).contains(&self.insult.severity) || self.elapsed_us > 36525 * DAY_US as u64 {
            return Err("invalid nephron injury or clock".into());
        }
        Ok(())
    }
    // Analytic clocks. Severity scales the reversible insult, not chronic loss.
    // Only the short insult approximates reperfusion after brief ischaemia.
    pub(crate) fn deficits(self) -> (f64, f64) {
        let d = self.elapsed_us as f64 / DAY_US;
        let s = self.insult.severity;
        match self.insult.kind {
            Injury::ChronicCkd => (0.90 * s, 0.60 * s),
            // PMID 10069194: relative inulin clearance ~70% at hour 1,
            // near parity by hour 3. Mild tubular abnormalities fade by 24h.
            Injury::ShortIschaemia => (0.9 * s * (-26.4 * d).exp(), 0.12 * s * (-4. * d).exp()),
            // PMID 7331111: median functional recovery 12 d, creatinine
            // continues to decline for a month. 90% deficit clearance at
            // day 12 is a modelling convention, not dialysis independence.
            Injury::IschaemicAtn => (
                0.85 * s * 10f64.powf(-d / 12.),
                0.75 * s * 10f64.powf(-d / 16.),
            ),
            // Reversible single exposure only. Gamma-shaped proximal stress
            // peaks at day 3. Shape informed by urinary beta2M day 3/10
            // (PMID 28002630), not a direct calibration of transport capacity.
            Injury::Nephrotoxic => {
                let x = d / 3.;
                // Fit only the normalized excess, never absolute clearance.
                let tail = 10_f64 / 3.;
                let shape = ((188.1_f64 - 136.9) / (452.1 - 136.9)).ln() / (tail.ln() + 1. - tail);
                let stress = s * x.powf(shape) * (shape * (1. - x)).exp();
                (0.35 * stress, 0.65 * stress)
            }
        }
    }
}

impl Challenge {
    // All filtration and tubular deficits scale with the insult severity.
    // Preserve the other challenge fields, including any active blockade.
    pub(crate) fn discard_inert_onset(&mut self) {
        if self.injury.is_some_and(|i| i.severity == 0.) {
            self.injury = None;
        }
    }

    pub(crate) fn validate(&self) -> Result<(), String> {
        if [
            self.sglt2_inhibitor,
            self.furosemide,
            self.thiazide,
            self.amiloride,
        ]
        .iter()
        .any(|x| !(0.0..=1.).contains(x))
        {
            return Err("nephron block outside [0,1]".into());
        }
        if let Some(insult) = self.injury {
            Recovery {
                insult,
                elapsed_us: 0,
            }
            .validate()?;
        }
        Ok(())
    }
}

type Flux = [f64; 7];
const ORDER: [&str; 7] = [
    "water_ml",
    "na_mmol",
    "k_mmol",
    "cl_mmol",
    "hco3_mmol",
    "glucose_mmol",
    "urea_mmol",
];

/// Positive exchange is lumen -> blood. Include fixed charges outside the
/// seven-component panel explicitly. Neither K nor urea secretion is clipped.
fn charge(a: Flux) -> f64 {
    a[1] + a[2] - a[3] - a[4]
}

/// Integrated Michaelis-Menten plug flow. In units per L of filtrate
/// Vmax = x-y + Km*log(x/y). Solve for log(x/y) so untransported
/// glucose stays positive even in the dilute limit. PMID 20980548.
fn residual(x: f64, km: f64, vmax: f64) -> f64 {
    let mut a = (vmax - x).max(0.) / km;
    for _ in 0..7 {
        let y = x * (-a).exp();
        a += (vmax - x + y - km * a) / (km + y);
    }
    x * (-a).exp()
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub(crate) struct Memory {
    // Re-evaluate from the start of a constant intervention, rather
    // than recursively rounding instantaneous virtual patient outputs.
    block: [f64; 4],
    origin: [f64; 3],
    end: [f64; 3],
    elapsed_us: u64,
}
impl Memory {
    pub(crate) fn validate(&self) -> Result<(), String> {
        if self.elapsed_us > 36525 * DAY_US as u64
            || self.block.iter().any(|v| !(0.0..=1.).contains(v))
            || [self.origin, self.end].iter().any(|v| {
                !(0.0..=3000.).contains(&v[0])
                    || !(0.0..=400.).contains(&v[1])
                    || !(-120.0..=120.).contains(&v[2])
            })
        {
            return Err("invalid nephron balance".into());
        }
        Ok(())
    }
}
#[derive(Clone, Copy, Default, Debug)]
pub(crate) struct Feedback {
    pub memory: Option<Memory>,
    from_bus: bool,
    pub plasma_ml: f64,
    pub water_ml: f64,
    pub na_mmol: f64,
    pub delta_k: f64,
    pub delta_base: f64,
    pub urine_ml_min: f64,
    pub mean_ml_min: f64,
}
impl Feedback {
    pub fn active(&self) -> bool {
        self.memory.is_some() && !self.from_bus
    }
}

/// Reduced balance around the matched renal_v2 diet. Each regulator has
/// dD/dt = R*(1-D/C) - B*D/(2C), where D is depletion, R excess renal
/// loss, C recruitable reserve and B maintenance intake. For K retention
/// reverse the sign of the controller. This is solved continuously, even
/// through drug withdrawal. Capacities are illustrative extracellular
/// volume and exchangeable K priors, not patient-specific maxima.
fn regulate(
    req: &LivingBodyRequest,
    male: bool,
    block: [f64; 4],
    excess: [f64; 3],
    basal: [f64; 3],
) -> Result<(Feedback, [f64; 3]), String> {
    let old = req.checkpoint.as_ref().and_then(|v| v.nephron_balance);
    // An independently reduced K excretory capacity engages the same
    // balance even without a drug. Roundoff in the matched diet does not.
    if old.is_none() && block == [0.; 4] && excess[2].abs() <= 1e-12 {
        return Ok((Feedback::default(), excess));
    }
    let mut mem = old.filter(|m| m.block == block).unwrap_or_else(|| Memory {
        block,
        origin: old.map_or([0.; 3], |m| m.end),
        end: [0.; 3],
        elapsed_us: 0,
    });
    // Never backdate a newly introduced SGLT inhibitor to day zero.
    let start =
        if req.nephron_segments.sglt2_inhibitor == 0. && block[0] > 0. && block[1..] == [0.; 3] {
            req.drugs
                .iter()
                .filter(|d| d.id == "empagliflozin" && d.dose_scale > 0.)
                .map(|d| d.start_day)
                .reduce(f64::min)
                .unwrap_or(0.)
        } else {
            0.
        };
    let previous = req.checkpoint.as_ref().map_or(0., |c| {
        c.ageing_v2
            .as_ref()
            .map_or(c.lived_days, |a| a.elapsed_days)
    });
    let elapsed = ((req.horizon_days - (start - previous).max(0.)).max(0.) * DAY_US).round() as u64;
    mem.elapsed_us += elapsed;
    let minutes = mem.elapsed_us as f64 / 60_000_000.;
    let ecf = if male { 14. } else { 11.2 };
    let caps = [150. * ecf, 16. * ecf, 5. * ecf];
    let mut rate = [0.; 3];
    for i in 0..3 {
        let gain = (excess[i].abs() + 0.5 * basal[i]) / caps[i];
        let initial = excess[i] - gain * mem.origin[i];
        let remaining = (-gain * minutes).exp();
        mem.end[i] = mem.origin[i]
            + initial
                * if gain > 0. {
                    -(-gain * minutes).exp_m1() / gain
                } else {
                    minutes
                };
        rate[i] = initial * remaining;
    }
    mem.validate()?;
    let [water, na, k] = mem.end;
    // Isotonic loss contracts ECF. Only the extracellular fraction
    // of the free water loss contracts it further.
    let iso = na / 0.14;
    let contraction = (iso + 0.35 * (water - iso)) / 1000.;
    let delta_k = -k / (4. * ecf);
    let delta_base = 24. * contraction / (ecf - contraction) - delta_k;
    let mean_ml_min = basal[0]
        + if minutes > 0. {
            (water - mem.origin[0]) / minutes
        } else {
            rate[0]
        };
    Ok((
        Feedback {
            memory: Some(mem),
            from_bus: false,
            plasma_ml: contraction * 200.,
            water_ml: water,
            na_mmol: na,
            delta_k,
            delta_base,
            urine_ml_min: basal[0] + rate[0],
            mean_ml_min,
        },
        rate,
    ))
}

// Each NKCC2 cycle takes one Na and one K. After recycling, the net K
// load for n cycles is max(n - cap, min(k, 0.6, 0.6*n/tal0)). Existing
// chloride return requires n + net K <= available Cl + bicarbonate
// uptake. Invert both branches to limit the cycles themselves, preserving
// the Cl return law even when little filtered chloride remains.
fn chloride_limited_cycles(room: f64, k: f64, cap: f64, tal0: f64) -> f64 {
    let by_k = (room - k.min(0.6)).max(room / (1. + 0.6 / tal0));
    by_k.min(0.5 * (room + cap))
}

pub(crate) fn evaluate(
    req: &LivingBodyRequest,
    male: bool,
    renal: &Value,
    renal_flow_ratio: f64,
    live: Option<&crate::conservation_bus::active::Outcome>,
) -> Result<(Report, Option<Recovery>, Feedback), String> {
    let mut c = req.nephron_segments;
    if let Some(bus) = live {
        c.furosemide = c.furosemide.max(bus.block.furosemide);
        c.sglt2_inhibitor = c.sglt2_inhibitor.max(bus.block.empagliflozin);
    }
    let old = req.checkpoint.as_ref().and_then(|cp| cp.nephron_recovery);
    if old.is_some_and(|p| c.injury.is_some_and(|i| i != p.insult)) {
        return Err("nephron injury changed during recovery".into());
    }
    let mut state = old.or_else(|| {
        c.injury.map(|insult| Recovery {
            insult,
            elapsed_us: 0,
        })
    });
    if let Some(p) = &mut state {
        p.elapsed_us += (req.horizon_days * DAY_US).round() as u64;
        p.validate()?;
    }
    let (g_loss, t_loss) = state.map_or((0., 0.), Recovery::deficits);
    let mut sglt = c.sglt2_inhibitor;
    let at_day = req.horizon_days
        + req.checkpoint.as_ref().map_or(0., |p| {
            p.ageing_v2
                .as_ref()
                .map_or(p.lived_days, |a| a.elapsed_days)
        });
    for d in req.drugs.iter().filter(|d| d.id == "empagliflozin") {
        let dose = effective_drug_scale_at(d, at_day);
        sglt = sglt.max(dose / (dose + 1. / 9.));
    }
    let mut c = c;
    // MR antagonism attenuates aldosterone-supported ENaC activity.
    // Effective dose scale 1 is the illustrative half-response. Combine
    // unblocked fractions so two challenges cannot block the same channel twice.
    for d in req.drugs.iter().filter(|d| d.id == "spironolactone") {
        let exposure = effective_drug_scale_at(d, at_day);
        c.amiloride += (1. - c.amiloride) * exposure / (1. + exposure);
    }
    let base = renal["absolute_gfr_ml_min"]
        .as_f64()
        .ok_or("missing renal_v2 sample")?;
    // Clamp only the divisor when the filtration probe is zero.
    let scale = (base / 1000.).max(1e-12);
    let salt = &renal["salt"];
    let acid = &renal["acid"];
    let read = |v: &Value, k: &str| {
        v[k].as_f64()
            .ok_or_else(|| format!("missing renal_v2 field {k}"))
    };
    let cycle = |k| read(salt, k).map(|x| x / scale);
    // The live filtration rate and urine rates belong to the same circulation.
    // Take the upstream filtrate from that endpoint too. An acute K sample
    // or airway redistribution does not change the conserved renal boundary.
    // The isolated collection still supplies reference transporter capacities.
    let (na, k, cl, hc) = if let Some(bus) = live {
        let v = &bus.snapshot.derived;
        let x = &bus.snapshot.stocks;
        let ecf = x.ecf_l();
        (v.serum_na_mmol_l, v.serum_k_mmol_l, x.chloride_ecf_mmol / ecf, x.hco3_ecf_mmol / ecf)
    } else {
        let k = if req.acute_clinical.serum_potassium_mmol_l != 4.2 {
            req.acute_clinical.serum_potassium_mmol_l
        } else {
            read(salt, "serum_k_mmol_l")?
        };
        (read(acid, "serum_na_mmol_l")?, k, read(acid, "serum_cl_mmol_l")?,
            read(acid, "serum_hco3_mmol_l")?)
    };
    // In a shared run the outlet has already been committed. Reserve the
    // terminal Na and Cl load at each upstream step, in mmol/L filtrate.
    // This constrains the segment reconstruction only. The serial model
    // may not manufacture salt at the last segment to undo excess uptake.
    let (out_na, out_cl) = live.map_or((0., 0.), |b| {
        let f = (b.snapshot.pk.gfr_ml_min / 1000.).max(1e-12);
        (b.renal.urine_na_mmol_min / f, b.renal.urine_cl_mmol_min / f)
    });
    let available_na = |load: f64| (load - out_na).max(0.);
    let available_cl = |load: f64| (load - out_cl).max(0.);
    // A protocol with externally prescribed hyperglycaemia remains a
    // transport challenge. For endogenous glucose, use actual filtered
    // concentration and the same urinary escape as the bus.
    let coupled = live.filter(|_| {
        req.exposures.chronic_hyperglycemia_mmol_l == 5.
            || req.insulin_deficiency() > 0.
    });
    let gl = coupled.map_or(req.exposures.chronic_hyperglycemia_mmol_l, |q| {
        q.snapshot.derived.glucose_mg_dl / 18.016
    });

    // Serial segmental capacities per litre of filtrate. Shift reabsorptive
    // capacity downstream in the female phenotype (PMID 34169242).
    // Reduced hypotheses, not direct measurements in humans.
    let filtered = [1000., na, k, cl, hc, gl, 5.];
    let pt = 1. - t_loss;
    let loop_health = 1.
        - t_loss
            * if state.is_some_and(|x| x.insult.kind == Injury::Nephrotoxic) {
                0.15
            } else {
                0.65
            };
    let pt_target = if male { 98. } else { 84. };
    let na0 = 140. - pt_target;
    let distal = if male { 11. } else { 15. };
    let cd = if male { 4. } else { 5. };
    let tal0 = na0 - distal;
    let h_pt = 0.85 * hc * pt;
    let nhe3 = (h_pt + (50. - 0.85 * 24.) * pt) * if male { 1. } else { 0.84 };
    // Whole-kidney Tmax scale 317 mg/min (PMC3781504), partition
    // between S1/S2 and S3. Km is in luminal, not filtrate, mM.
    let vmax = 317. / (180.16 * 0.105);
    let transport = |glucose: f64, available: f64, block: f64| {
        let early = residual(glucose, 5. * 0.68, vmax * 0.82 * available * (1. - block));
        let late = residual(early, 2. * na0 / 140., vmax * 0.18 * available);
        (glucose - early, early - late, late)
    };
    let reference = transport(5., 1., 0.);
    let (s20, s10, g0) = reference;
    let (t2, t1, gluc) = if let Some(bus) = coupled.filter(|b| b.renal.gfr_ml_min > 0.) {
        let inv = 1000. / bus.renal.gfr_ml_min;
        (
            bus.renal.sglt2_mmol_min * inv,
            bus.renal.sglt1_mmol_min * inv,
            bus.renal.urine_glucose_mmol_min * inv,
        )
    } else if gl == 5. && pt == 1. && sglt == 0. {
        reference
    } else {
        transport(gl, pt, sglt)
    };
    let exchange0 = if male { 50. } else { 42. };
    // Extra luminal glucose retains water and limits passive Na uptake.
    let passive = (pt_target - exchange0 - s20 - 2. * s10) * pt;
    let leak = (gluc - g0).max(0.);
    let pt_na = (nhe3 + t2 + 2. * t1 + (passive - 4. * leak).max(0.))
        .min((na - 35.).max(0.)).min(available_na(na));
    let na_in = na - pt_na;
    let pt_water = if na > 0. { (1000. * pt_na / na).min(780.) } else { 0. };
    // Non-chloride counterions depend on substrate and PT health.
    // Moving NaCl transport downstream must move Cl along with Na,
    // or baseline NCC consumes chloride that should reach the CD.
    let other_pt = 0.15 * (98. - 0.85 * 24.) * pt;
    let after_pt = [
        1000. - pt_water,
        na_in,
        k * (1. - (3.2 / 4.2) * pt),
        cl - (pt_na - h_pt - other_pt).max(0.).min(available_cl(cl)),
        hc - h_pt,
        gluc,
        5. - 2.5 * pt,
    ];
    let nk0 = cycle("nkcc2_cycles_mmol_min")? * tal0 / 31.;
    let ncc0 = cycle("ncc_mmol_min")? * (distal - cd) / 7.;
    let cd0 = cycle("enac_na_mmol_min")? * (cd - 1.) / 3.;
    let adaptive = cycle("adaptive_na_mmol_min")?;
    let extra = (na_in - na0).max(0.);
    let tal = (nk0 + (if male { 0.55 } else { 0.82 }) * extra / (1. + extra / 12.) * nk0 / tal0)
        * (1. - c.furosemide)
        * loop_health;
    // The reference rate already includes ROMK activity. Recruit only
    // the available fraction of its extra capacity under a larger load.
    let romk = req.excretion.renal().map_or(1., |r| r.kcnj1_activity);
    let recycle_cap = cycle("romk_recycle_mmol_min")? * (tal0 - 0.60) / 30.4 + extra * romk;
    let a_h = (after_pt[4] - 0.1 * hc * loop_health).max(0.);
    let h_return = after_pt[4] - a_h;
    let cl_room = available_cl(after_pt[3]) + h_return;
    let nkcc = (tal * (na_in / na0).min(1.))
        .min(available_na(na_in))
        .min(after_pt[3])
        .min(chloride_limited_cycles(cl_room, after_pt[2], recycle_cap, tal0))
        .min(after_pt[2] + recycle_cap);
    let gradient = (nkcc / tal0).min(1.);
    let mut dl = after_pt;
    dl[0] *= 1. - 0.50 * (0.4 + 0.6 * gradient);
    dl[6] += gradient;
    // Gross NKCC2 K entry is already bounded by incoming K plus the
    // recycling capacity. At low luminal K, recycle enough to respect
    // that donor rather than hiding the overdraw in the outlet floor.
    let recycle = (nkcc - (0.6 * gradient).min(dl[2])).max(0.).min(recycle_cap);
    let tal_cl = (nkcc + (nkcc - recycle) - h_return).clamp(0., 2. * nkcc);
    let cl_return = 2. * nkcc - tal_cl;
    let bulk = adaptive.min(available_na(na_in - nkcc)).min(available_cl(dl[3] - tal_cl));
    let a_na = na_in - nkcc - bulk;
    let al = [
        dl[0],
        a_na,
        (dl[2] + recycle - nkcc).max(0.),
        (dl[3] - tal_cl - bulk).max(0.),
        a_h,
        gluc,
        dl[6],
    ];
    // Macula densa chloride sensing through NKCC2. Blockade suppresses
    // sensing even when downstream chloride delivery increases.
    let md = 1000. * al[3] / al[0];
    let md0 = (104. - (pt_target - 20.4 - 0.15 * (98. - 20.4)) - tal0 - 0.60 + 2.4) * 280. / na0;
    let sensed = md * (1. - c.furosemide);
    // A saturating chloride transducer avoids extrapolating linear
    // sensitivity into the high-delivery range. Half-saturation (35
    // mmol/L) and span are illustrative, shared across phenotypes.
    let occupancy = |cl: f64| cl / (35. + cl);
    let tgf = 1. - 0.25 * (occupancy(sensed) - occupancy(md0));
    let gfr = live.map_or(base * (1. - g_loss) * renal_flow_ratio * tgf, |bus| {
        bus.snapshot.pk.gfr_ml_min
    });
    let f = gfr / 1000.;
    let ncc = (ncc0
        * (1. + 0.35 * ((a_na - distal) / 10.).clamp(0., 1.))
        * (1. - c.thiazide)
        * loop_health)
        .min(ncc0 * a_na / distal)
        .min(available_na(a_na))
        .min(available_cl(al[3]));
    let dct = [
        al[0],
        a_na - ncc,
        al[2],
        al[3] - ncc,
        a_h * (1. - 0.6 * loop_health),
        gluc,
        al[6],
    ];
    let enac =
        (cd0 * (1. + 0.65 * ((dct[1] - cd) / 7.).clamp(0., 1.)) * (1. - c.amiloride) * loop_health)
            .min(cd0 * dct[1] / cd)
            .min(dct[1]);
    let una = dct[1] - enac;
    let uh = (read(acid, "bicarbonate_meq_min")? / scale + t_loss * dct[4]).min(dct[4]);
    let collection = &renal["collection"];
    let duration = read(collection, "end_min")?;
    let rate = |name: &str| {
        read(&collection["solute_mmol"][name], "generated")
            .map(|x| x / (duration * scale).max(1e-12))
    };
    let ref_h = read(acid, "bicarbonate_meq_min")? / scale;

    let ref_na = rate("na")?;
    let ref_k = rate("k")?;
    let water = &renal["water"];
    let osm = read(water, "end_uosm").unwrap_or(300.).max(1.);
    let water0 = read(water, "water_kg_min").unwrap_or(0.) * 1000. / scale;
    let osmotic = leak + 2. * (una - ref_na).max(0.);
    let aqp2 = (water0 + 1000. * osmotic / osm) / (1. - 0.4 * c.furosemide * nk0 / tal0).max(0.5);
    let uw = (aqp2 + t_loss * 0.2 * dct[0]).min(dct[0]);
    // Dietary K demand does not fall with acute GFR. With chronically
    // reduced filtration, single-nephron adaptation sustains excretion
    // until reserve is limited (PMID 36912858). The adult 60 mL/min/1.73 m²
    // boundary is illustrative, not a clinical hyperkalaemia threshold.
    // Explicit serum K already includes the baseline renal state. An
    // acute muscle K load and its AKI are owned by systemic_clinical.
    // Do not add a second chronic deficit to either reference state.
    let observed_k = req.acute_clinical.serum_potassium_mmol_l != 4.2;
    let chronic_deficit = if observed_k || renal["age_context"] != "adult_reference" {
        0.
    } else if let Some(g) = req.excretion.renal().and_then(|r| r.indexed_gfr) {
        // Compare indexed rates, then return the missing filtration to
        // absolute mL/min for the same body surface area as the K ledger.
        (60. - g.ml_min_per_1_73m2).max(0.) * (g.bsa_m2 / 1.73)
    } else {
        let acute_drop = crate::systemic_clinical::compute_systemic_physio_deltas(
            &req.systemic_clinical,
        ).egfr_drop_ml_min;
        (60. - base - acute_drop).max(0.)
    };
    let maintenance = ref_k * (scale + chronic_deficit / 1000.);
    let basal = [water0 * f, ref_na * f, maintenance];
    let secretion = cycle("total_k_secretion_mmol_min")?;
    // Separate unreabsorbed proximal K from electrogenic secretion.
    // The distal recovery flux returns passive spill to blood. Loop
    // blockade can still deliver the normally TAL-reabsorbed K load.
    // Only saluretic Na delivery recruits additional K secretion; injury
    // also compromises the functional principal cell population.
    let bypass = (ref_k - secretion).max(0.) + 0.60 * c.furosemide * loop_health;
    let delivered = dct[2].min(bypass);
    // Match the injured PT at the same filtered glucose. Intrinsic
    // glycosuria during toxic injury is not SGLT2 drug action.
    let drug_leak = if sglt > 0. {
        (gluc - transport(gl, pt, 0.).2).max(0.)
    } else {
        0.
    };
    let extra_na = (dct[1] - cd)
        .max(0.)
        .min(nk0 * c.furosemide + ncc0 * c.thiazide + 4. * drug_leak);
    let voltage = (enac - cd0).max(0.).min(cd0 * 0.65 * extra_na / 7.);
    let challenged = g_loss > 0. || t_loss > 0. || chronic_deficit > 0.
        || [sglt, c.furosemide, c.thiazide, c.amiloride] != [0.; 4];
    let uk = if challenged {
        delivered + 0.10 * voltage
            + (secretion + 0.025 * extra_na) * (1. - c.amiloride) * loop_health
    } else {
        // Preserve the original resting distal flux and its operation order.
        dct[2] + secretion + 0.10 * (enac - cd0).max(0.) + 0.025 * (dct[1] - cd).max(0.)
    };
    let raw_rates = [uw * f, una * f, uk * f];
    // Keep the unadapted flux in the report. A change in macula densa
    // tone alone does not change the K load presented to the regulator.
    let mut unadapted = raw_rates;
    if !challenged {
        unadapted[2] = basal[2];
    }
    let block = [sglt, c.furosemide, c.thiazide, c.amiloride];
    let (mut feedback, loss) = if let Some(bus) = live {
        let x = bus.snapshot.stocks;
        let reference = crate::conservation_bus::CompartmentState::reference(bus.snapshot.subject);
        (
            Feedback {
                // Keep a v1-compatible restart for legacy block challenges.
                // The live bus checkpoint is authoritative on resumption.
                from_bus: true,
                memory: (block != [0.; 4]).then(|| Memory {
                    block,
                    origin: [0.; 3],
                    elapsed_us: (bus.snapshot.time_h * 3.6e9).round() as u64,
                    end: [
                        (1000.
                            * (reference.ecf_l() + reference.intracellular_volume_l
                                - x.ecf_l()
                                - x.intracellular_volume_l))
                            .clamp(0., 3000.),
                        (reference.sodium_ecf_mmol - x.sodium_ecf_mmol).clamp(0., 400.),
                        (reference.potassium_ecf_mmol + reference.potassium_icf_mmol
                            - x.potassium_ecf_mmol
                            - x.potassium_icf_mmol)
                            .clamp(-120., 120.),
                    ],
                }),
                plasma_ml: -bus.pv_change_ml(),
                water_ml: 1000.
                    * (reference.ecf_l() + reference.intracellular_volume_l
                        - x.ecf_l()
                        - x.intracellular_volume_l),
                na_mmol: reference.sodium_ecf_mmol - x.sodium_ecf_mmol,
                // The sampled concentrations already contain the shared shift.
                delta_k: 0.,
                delta_base: 0.,
                urine_ml_min: bus.renal.urine_flow_ml_min,
                mean_ml_min: bus.mean_urine_ml_min,
            },
            [0.; 3],
        )
    } else {
        regulate(
            req,
            male,
            block,
            [
                (unadapted[0] - basal[0]).max(0.),
                (unadapted[1] - basal[1]).max(0.),
                unadapted[2] - basal[2],
            ],
            basal,
        )?
    };
    // Return unexcreted salt to blood via the lumped compensatory
    // pathway. Water and K respond to their own deficits. Clinical
    // urine production is an instantaneous rate, not a 24h integral.
    let divisor = f.max(1e-12);
    let una = if live.is_some() {
        out_na
    } else if feedback.active() {
        ((basal[1] + loss[1]) / divisor).clamp(0., dct[1])
    } else {
        una
    };
    let uk = if let Some(bus) = live {
        bus.renal.urine_k_mmol_min / divisor
    } else if feedback.active() {
        ((basal[2] + loss[2]) / divisor).max(0.)
    } else {
        uk
    };
    let uw = if let Some(bus) = live {
        bus.renal.urine_flow_ml_min / divisor
    } else if feedback.active() {
        (feedback.urine_ml_min / divisor).clamp(0., dct[0])
    } else {
        uw
    };
    feedback.urine_ml_min = uw * f;
    let ucl = if live.is_some() {
        out_cl
    } else {
        (rate("cl")? + una - ref_na + uk - ref_k + ref_h - uh).clamp(0., dct[3])
    };
    let urine = [
        uw,
        una,
        uk,
        ucl,
        uh,
        gluc,
        dct[6] * (1. - 0.45 * gradient * (1. - uw / dct[0])),
    ];
    // CNT owns the early ENaC share and flow-sensitive K secretion.
    // CD receives the remaining load, including AQP2-regulated water.
    let early_enac = 0.6 * enac.min((dct[1] - una).max(0.));
    let cnt = [
        dct[0],
        dct[1] - early_enac,
        dct[2] + 0.6 * (uk - dct[2]),
        dct[3] - early_enac.min((dct[3] - ucl).max(0.)),
        dct[4],
        gluc,
        dct[6],
    ];
    let per_min = |a: Flux| a.map(|x| x * f);
    let mut lumen = per_min(filtered);
    let mut sum = [0.; 7];
    let mut rows = Vec::with_capacity(6);
    for (id, next) in [
        ("PT", after_pt),
        ("descending", dl),
        ("TAL", al),
        ("DCT", dct),
        ("CNT", cnt),
        ("CD", urine),
    ] {
        let out = per_min(next);
        let uptake: Flux = std::array::from_fn(|j| lumen[j] - out[j]);
        for j in 0..7 {
            sum[j] += uptake[j];
        }
        rows.push(Segment {
            id,
            other_anion_meq: charge(uptake),
            out,
            to_blood: uptake,
        });
        lumen = out;
    }
    let error = (0..7)
        .map(|i| (filtered[i] * f - sum[i] - lumen[i]).abs())
        .fold(0., f64::max);
    let result = Report {
        aqp2_water_ml_min: (dct[0] - uw) * f,
        filtered: per_min(filtered),
        filtration_deficit: g_loss,
        gfr_ml_min: gfr,
        macula_densa_cl_mmol_l: md,
        max_balance_error: error,
        net_to_blood: sum,
        per_minute: ORDER,
        recovery: state,
        reference_gfr_ml_min: base,
        role: "illustrative_closed_loop_reduction",
        segments: rows,
        sensed_cl_mmol_l: sensed,
        systemic: Systemic {
            mean_urine_ml_min: (live.is_some() || feedback.active())
                .then_some(feedback.mean_ml_min),
            plasma_deficit_ml: feedback.plasma_ml,
            serum_hco3_mmol_l: hc + feedback.delta_base,
            serum_k_mmol_l: k + feedback.delta_k,
            before_redistribution_mmol_l: None,
            sodium_deficit_mmol: feedback.na_mmol,
            water_deficit_ml: feedback.water_ml,
        },
        tgf_ratio: tgf,
        transport_mmol_min: TransportMmolMin {
            adaptive_na: bulk * f,
            braking_na: (dct[1] - enac - una) * f,
            cnt_enac: early_enac * f,
            enac: enac * f,
            ncc: ncc * f,
            nhe3: nhe3 * f,
            nkcc2: nkcc * f,
            romk_recycle: recycle * f,
            sglt1: t1 * f,
            sglt2: t2 * f,
            tal_cl_return: cl_return * f,
        },
        tubular_deficit: t_loss,
        unadapted_water_na_k_per_min: raw_rates,
        urine: lumen,
    };
    Ok((result, state, feedback))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chloride_cycle_limit_matches_forward_transport() {
        for tal0 in [31., 41.] {
            for room in [0., 0.01, 1., 10., 31., 38., 55., 150.] {
                for k in [0., 0.1, 0.5, 0.6, 1., 4.] {
                    for cap in [0., 0.1, 2., 30.4, 48., 105.] {
                        let n = chloride_limited_cycles(room, k, cap, tal0);
                        let gradient = (n / tal0).min(1.);
                        let recycle = (n - (0.6 * gradient).min(k)).max(0.).min(cap);
                        assert!(n >= 0. && (n + (n - recycle) - room).abs() < 1e-12);
                    }
                }
            }
        }
    }

    #[test]
    fn distal_salt_and_potassium_respect_available_load() {
        use crate::{living_body::step_json, research::ResearchEngine};
        use serde_json::json;

        let eng = ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            for mut q in [
                json!({"elapsed_seconds":3600, "acute_clinical":{"serum_potassium_mmol_l":2.1}}),
                json!({"elapsed_seconds":86400, "systemic_clinical":{"t1d_insulin_deficiency":1.},
                       "drugs":[{"id":"sotalol"},{"id":"metformin"}]}),
                json!({"elapsed_seconds":172800, "systemic_clinical":{"t1d_insulin_deficiency":1.},
                       "drugs":[{"id":"sotalol"},{"id":"metformin"}]}),
                json!({"elapsed_seconds":259200, "conservation_bus":{"cardiorenal":{
                    "injury_severity":0.75,"spironolactone":0.75}}}),
                json!({"elapsed_seconds":259200, "conservation_bus":{"cardiorenal":{
                    "injury_severity":0.9}}}),
                json!({"elapsed_seconds":86400, "systemic_clinical":{"t1d_insulin_deficiency":1.},
                       "excretion":{"renal_v2":{"active":true,"kcnj1_activity":0.}}}),
                json!({"elapsed_seconds":86400, "systemic_clinical":{"t1d_insulin_deficiency":1.},
                       "excretion":{"renal_v2":{"active":true,"slc12a3_activity":0.}}}),
            ] {
                q["subject"] = json!(subject);
                let r = step_json(&eng, &q.to_string()).unwrap();
                let n = &r["nephron_segments"];
                let tr = &n["transport_mmol_min"];
                let tal = &n["segments"][2]["to_blood"];
                let nk = tr["nkcc2"].as_f64().unwrap();
                let romk = tr["romk_recycle"].as_f64().unwrap();
                assert!((tal[2].as_f64().unwrap() - nk + romk).abs() < 1e-12);
                assert!((0.0..=nk).contains(&romk));
                if q.pointer("/excretion/renal_v2/kcnj1_activity").is_some() {
                    assert_eq!(romk, 0.);
                }
                let tal_cl = 2. * nk - tr["tal_cl_return"].as_f64().unwrap()
                    + tr["adaptive_na"].as_f64().unwrap();
                assert!((tal[3].as_f64().unwrap() - tal_cl).abs() < 1e-12);
                let net_cl = (nk + (nk - romk) - tal[4].as_f64().unwrap()).max(0.);
                assert!((tal_cl - tr["adaptive_na"].as_f64().unwrap() - net_cl).abs() < 1e-12);
                if let Some(renal) = r.pointer("/conservation_bus/renal") {
                    for (j, key) in [(1, "urine_na_mmol_min"), (3, "urine_cl_mmol_min")] {
                        let terminal = renal[key].as_f64().unwrap();
                        assert!(terminal > 0.);
                        assert!((n["urine"][j].as_f64().unwrap() - terminal).abs() < 1e-12);
                        for seg in n["segments"].as_array().unwrap() {
                            assert!(seg["out"][j].as_f64().unwrap() + 1e-12 >= terminal);
                            assert!(seg["to_blood"][j].as_f64().unwrap() >= -1e-12);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn filtered_ions_share_the_host_endpoint() {
        use crate::{living_body::step_json, research::ResearchEngine};
        use serde_json::json;

        let eng = ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            let run = |seconds: f64, cp: &Value| {
                let q = json!({
                    "subject":subject, "elapsed_seconds":seconds, "checkpoint":cp,
                    "emit_checkpoint":true, "conservation_bus":{"maintenance_intake":"adaptive"},
                    "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                        "history":[{"start_min":0,"duration_min":1,"drink_ml":1000}]}}
                });
                step_json(&eng, &q.to_string()).unwrap()
            };
            let whole = run(3600., &Value::Null);
            let part = run(901.25, &Value::Null);
            let zero = run(0., &part["life_checkpoint"]);
            let tail = run(2698.75, &zero["life_checkpoint"]);
            for r in [&part, &zero, &tail, &whole] {
                let n = &r["nephron_segments"];
                let s = &r["conservation_bus"]["snapshot"]["stocks"];
                let ecf = ["plasma_volume_l","interstitial_volume_l","extravascular_lung_water_l"]
                    .map(|k| s[k].as_f64().unwrap()).iter().sum::<f64>();
                let gfr = n["gfr_ml_min"].as_f64().unwrap();
                for (j, ion) in ["sodium","potassium","chloride","hco3"].into_iter().enumerate() {
                    let amount = s[format!("{ion}_ecf_mmol")].as_f64().unwrap();
                    let rate = amount / ecf * gfr / 1000.;
                    let net = n["net_to_blood"][j + 1].as_f64().unwrap();
                    let urine = n["urine"][j + 1].as_f64().unwrap();
                    assert!((n["filtered"][j + 1].as_f64().unwrap() - rate).abs() < 1e-11, "{ion}");
                    assert!((net + urine - rate).abs() < 1e-11, "{ion}");
                }
                let o = &r["physical_exchange"]["flow_basis"]["committed"]["renal_oxygen"];
                assert!((o["net_reabsorbed_na_mmol_min"].as_f64().unwrap()
                    - n["net_to_blood"][1].as_f64().unwrap()).abs() < 1e-11);
            }
            assert_eq!(part["nephron_segments"]["filtered"], zero["nephron_segments"]["filtered"]);
            assert_eq!(whole["nephron_segments"]["filtered"], tail["nephron_segments"]["filtered"]);
        }
    }

    #[test]
    fn injury_never_reverses_chronic_loss_or_introduces_negative_transport() {
        for kind in [
            Injury::ShortIschaemia,
            Injury::IschaemicAtn,
            Injury::Nephrotoxic,
        ] {
            for hour in [0, 1, 3, 24, 72, 240, 720, 876000] {
                let state = Recovery {
                    insult: Insult { kind, severity: 1. },
                    elapsed_us: hour * 3600000000,
                };
                state.validate().unwrap();
                let (g, t) = state.deficits();
                assert!((0.0..1.).contains(&g) && (0.0..1.).contains(&t));
            }
        }
    }
}

// The field order matches the canonical, sorted JSON object.
#[derive(Clone, serde::Serialize)]
struct Segment {
    id: &'static str,
    other_anion_meq: f64,
    out: Flux,
    to_blood: Flux,
}

#[derive(Clone, serde::Serialize)]
struct Systemic {
    #[serde(skip_serializing_if = "Option::is_none")]
    before_redistribution_mmol_l: Option<f64>,
    mean_urine_ml_min: Option<f64>,
    plasma_deficit_ml: f64,
    serum_hco3_mmol_l: f64,
    serum_k_mmol_l: f64,
    sodium_deficit_mmol: f64,
    water_deficit_ml: f64,
}

#[derive(Clone, serde::Serialize)]
struct TransportMmolMin {
    adaptive_na: f64,
    braking_na: f64,
    cnt_enac: f64,
    enac: f64,
    ncc: f64,
    nhe3: f64,
    nkcc2: f64,
    romk_recycle: f64,
    sglt1: f64,
    sglt2: f64,
    tal_cl_return: f64,
}

#[derive(Clone, serde::Serialize)]
pub(crate) struct Report {
    aqp2_water_ml_min: f64,
    filtered: Flux,
    filtration_deficit: f64,
    gfr_ml_min: f64,
    macula_densa_cl_mmol_l: f64,
    max_balance_error: f64,
    net_to_blood: Flux,
    per_minute: [&'static str; 7],
    recovery: Option<Recovery>,
    reference_gfr_ml_min: f64,
    role: &'static str,
    segments: Vec<Segment>,
    sensed_cl_mmol_l: f64,
    systemic: Systemic,
    tgf_ratio: f64,
    transport_mmol_min: TransportMmolMin,
    tubular_deficit: f64,
    unadapted_water_na_k_per_min: [f64; 3],
    urine: Flux,
}

impl Report {
    pub(crate) fn sample_redistribution(&mut self, before: f64, after: f64) {
        self.systemic.before_redistribution_mmol_l = Some(before);
        self.systemic.serum_k_mmol_l = after;
    }
}
