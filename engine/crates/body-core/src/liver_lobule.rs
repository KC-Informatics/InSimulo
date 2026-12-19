//! Representative adult lobule. Parallel sinusoidal paths run from six
//! portal corners on two axial planes to a shared central venule. Flow/O2
//! are whole-organ equivalents, not mL/min through a single 1 mm hexagon.
//! Equal-volume radial shells use the generator's 500/40 µm geometry.
//! Spatial transfer coefficients are illustrative. See 10655244, 31292543,
//! 33452735, 24905542, 26236931 and 14663289 for mechanism and limitations.
use super::LivingBodyRequest;
use crate::acute_clinical;
use crate::gen::oxygen::{blood_o2_content, po2_from_content, OxygenOrgan};
use crate::pk_barrier::ClosedLoopClinicalState;
use serde::{Deserialize, Serialize};
use serde_json::Value;

const HOUR: f64 = 3_600_000_000.;
const PATHS: usize = 12;
const NAMES: [&str; 3] = ["periportal", "midzonal", "pericentral"];
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Episode {
    #[serde(default)]
    excess_dose_g: f64,
    #[serde(default)]
    oral_dose_g: Option<f64>,
    #[serde(default)]
    flow_ml_min: Option<f64>,
    nac_delay_h: Option<f64>,
    induction_drinks_day: f64,
    age_us: u64,
}
#[derive(Default, Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Memory {
    apap: Option<Episode>,
    hypoxic_injury: [f64; 3],
}
impl Memory {
    pub(crate) fn validate(&self) -> Result<(), String> {
        if let Some(a) = &self.apap {
            if a.oral_dose_g
                .map_or(!(a.excess_dose_g > 0. && a.excess_dose_g <= 56.), |g| {
                    !(g > 0. && g <= 60.) || a.excess_dose_g != 0.
                })
                || a.flow_ml_min.is_some_and(|q| !(0.0..=5000.).contains(&q))
                || a.nac_delay_h.is_some_and(|x| !(0.0..=96.).contains(&x))
                || !(0.0..=8.).contains(&a.induction_drinks_day)
                || a.age_us > 36500 * 24 * 3_600_000_000
            {
                return Err("invalid lobular APAP history".into());
            }
        }
        if !self.hypoxic_injury.iter().all(|x| (0.0..=1.).contains(x)) {
            return Err("invalid lobular injury".into());
        }
        Ok(())
    }
    // The displayed injury trace ends at 720 h, but the event epoch
    // stays fixed when a much longer host trajectory is split.
    pub(super) fn apap_drive(&self, end_us:u64) -> Option<(f64, f64, f64)> {
        self.apap.as_ref().map(|a|(end_us.saturating_sub(a.age_us) as f64/HOUR,
            a.induction_drinks_day, a.flow_ml_min.unwrap_or(1450.)))
    }
    pub(super) fn remaining_injury(&self) -> f64 {
        self.apap.as_ref().map_or(1., |e| {
            (-((e.age_us as f64 / HOUR) - 720.).max(0.) / 240.).exp()
        })
    }
    pub(crate) fn load(req: &LivingBodyRequest) -> Self {
        req.checkpoint
            .as_ref()
            .and_then(|x| x.liver_lobule.clone())
            .unwrap_or_default()
    }
    pub(crate) fn save(self) -> Option<Self> {
        (self.apap.is_some() || self.hypoxic_injury.iter().any(|&x| x > 0.)).then_some(self)
    }
    // Fixed exposure conditions stored at intake. Re-integrate from the same
    // microsecond origin to avoid split-dependent adaptive substeps.
    pub(super) fn acute(
        &mut self,
        req: &LivingBodyRequest,
        male: bool,
        flow: f64,
        drugs: &[&str],
    ) -> Result<acute_clinical::ApapTrace, String> {
        let input = &req.acute_clinical;
        let mut dose = input.acetaminophen_overdose_g;
        let mut dt = (req.horizon_days * 24. * HOUR).round() as u64;
        let drive = req.conservation_bus.unwrap_or_default().liver_coag_brain;
        drive.validate()?;
        // Both public inputs describe the same bolus. Feed a direct
        // prescription through the existing zonal history so clearance,
        // synthetic function and the local report use one exposure.
        let mut nac = input.nac_delay_hours;
        if drive.apap_dose_g > 0. {
            if dose > 0. || nac.is_some() {
                return Err("duplicate acetaminophen or rescue protocol".into());
            }
            let start = req.checkpoint.as_ref().and_then(|c| c.regional_brain.as_ref())
                .map_or_else(|| (req.elapsed_at_start()*24.*HOUR).round() as u64, |cp|cp.elapsed_us);
            let at = (drive.apap_at_h * HOUR).round() as u64;
            if self.apap.is_none() {
                dt = dt.saturating_sub(at.saturating_sub(start));
            } else if at > 0 && self.apap.as_ref().is_some_and(|e| start.saturating_sub(e.age_us) != at) {
                return Err("cannot move a saved acetaminophen exposure".into());
            }
            if start.saturating_add((req.horizon_days * 24. * HOUR).round() as u64) >= at {
                dose = drive.apap_dose_g;
                nac = drive.nac_delay_h;
            }
        }
        if let Some(saved) = &mut self.apap {
            if dose > 0.
                && (dose - saved.oral_dose_g.unwrap_or(saved.excess_dose_g + 4.)).abs() > 1e-12
            {
                return Err("changing a saved APAP bolus requires a new episode".into());
            }
            if let Some(t) = nac {
                let age = saved.age_us as f64 / HOUR;
                if saved.nac_delay_h != Some(t)
                    && (t < age || saved.nac_delay_h.is_some_and(|prev| prev < age))
                {
                    return Err("cannot rewrite past NAC treatment".into());
                }
                saved.nac_delay_h = Some(t);
            } else if drugs.contains(&"nac") && saved.nac_delay_h.is_none() {
                let age = saved.age_us as f64 / HOUR;
                if age <= 96. {
                    saved.nac_delay_h = Some(age);
                }
            }
            saved.age_us += dt;
        } else if dose > 0. {
            self.apap = Some(Episode {
                excess_dose_g: 0.,
                oral_dose_g: Some(dose),
                flow_ml_min: Some(flow),
                induction_drinks_day: req.exposures.alcohol_drinks_day.clamp(0., 8.),
                nac_delay_h: nac
                    .or_else(|| drugs.contains(&"nac").then_some(4.)),
                age_us: dt,
            });
        }
        self.validate()?;
        let (g, h, nac, ind, q) = self.apap.as_ref().map_or(
            (0., dt as f64 / HOUR, input.nac_delay_hours, 0., flow),
            |e| {
                (
                    e.oral_dose_g.unwrap_or(e.excess_dose_g + 4.),
                    e.age_us as f64 / HOUR,
                    e.nac_delay_h,
                    e.induction_drinks_day,
                    e.flow_ml_min.unwrap_or(flow),
                )
            },
        );
        Ok(crate::apap_zonal::simulate(
            g,
            h.min(720.),
            nac,
            male,
            ind,
            q,
        ))
    }
}

pub(super) struct Supply {
    pub portal: f64,
    pub delivered: f64,
    pub functional: f64,
    pub zone_capacity: [f64; 3],
}
fn split(total: f64, w: [f64; 3]) -> [f64; 3] {
    let scale = total / w.iter().sum::<f64>();
    let a = w[0] * scale;
    let b = w[1] * scale;
    [a, b, total - (a + b)]
}

// A repeated haemoglobin dissociation inversion has identical roots at
// identical content and Hct. Only the scalar inversion is reused. Geometry,
// extraction and the incoming oxygen budget are computed for every call.
fn path_po2(content: f64, hct: f64) -> f64 {
    thread_local! {
        static ROOTS: std::cell::RefCell<std::collections::BTreeMap<(u64,u64), f64>> =
            const { std::cell::RefCell::new(std::collections::BTreeMap::new()) };
    }
    ROOTS.with(|roots| {
        let mut roots = roots.borrow_mut();
        let key = (content.to_bits(), hct.to_bits());
        if let Some(&p) = roots.get(&key) {
            return p;
        }
        let p = po2_from_content(content, hct);
        if roots.len() >= 256 {
            roots.clear();
        }
        roots.insert(key, p);
        p
    })
}

struct Perfusion {
    qp: f64,
    qa: f64,
    bypass: f64,
    q: f64,
    art: f64,
    port: f64,
    inlet: f64,
    pos: [[f64; 3]; PATHS],
    paths: [[f64; 3]; PATHS],
    path_flow: [f64; PATHS],
    weighted: [f64; 3],
    taken: [f64; 3],
    central: f64,
    flow_error: f64,
    oxygen_error: f64,
}

#[derive(Clone, Copy, PartialEq)]
struct Inflow {
    male: bool,
    arterial_scale: f64,
    shunt: f64,
}

impl Inflow {
    fn new(req: &LivingBodyRequest, male: bool) -> Self {
        let b = &req.biliary_and_hepatic_detox;
        Self { male, arterial_scale: b.hepatic_arterial_flow_scale, shunt: b.portosystemic_shunt_fraction }
    }
}

fn perfusion<const HISTORY: bool>(inflow: Inflow, cl: &ClosedLoopClinicalState) -> Perfusion {
    let qp = cl.portal_flow_ml_min;
    let qa = (cl.hepatic_blood_flow_ml_min - qp).max(0.) * inflow.arterial_scale;
    let bypass = qp * inflow.shunt;
    let q = qp - bypass + qa;
    let art = cl.arterial_o2_content_ml_dl / 100.;
    let p = OxygenOrgan::Liver.params(inflow.male);
    // Estimate upstream extraction once from the reference mixed-inlet
    // oxygen content. Mix haemoglobin-bound and dissolved oxygen, not PO2.
    let port = (art
        - (blood_o2_content(95., cl.hct_fraction)
            - blood_o2_content(p.inlet_po2_mmhg, cl.hct_fraction))
            * 1450.
            / 1050.)
        .max(0.);
    let oxygen = port * (qp - bypass) + art * qa;
    let inlet = if q > 0. { oxygen / q } else { 0. };
    let demand = 1450. * p.vo2_ml_100g_min / p.perfusion_ml_100g_min;
    let mut pos = [[0.; 3]; PATHS];
    let mut paths = [[0.; 3]; PATHS];
    let mut path_flow = [0.; PATHS];
    let mut weighted = [0.; 3];
    let mut taken = [0.; 3];
    let mut central = 0.;
    // Each track serves equal tissue volume. Complementary conductance
    // deviations change transit time in 3D without changing total inflow.
    for i in 0..PATHS {
        let a = std::f64::consts::TAU * (i % 6) as f64 / 6.;
        let height = if i < 6 { -1. } else { 1. };
        pos[i] = [500. * a.cos(), 500. * a.sin(), height * 125.];
        let flow = if i + 1 == PATHS {
            q - path_flow[..i].iter().sum::<f64>()
        } else {
            q * (1. + height * (0.05 + 0.04 * a.cos())) / PATHS as f64
        };
        path_flow[i] = flow;
        let mut content = inlet;
        for (j, w) in [0.41, 0.34, 0.25].into_iter().enumerate() {
            let uptake = (flow * content * 0.88).min(demand * w / PATHS as f64);
            let next = if flow > 0. {
                content - uptake / flow
            } else {
                0.
            };
            paths[i][j] = 0.5 * (content + next);
            taken[j] += uptake;
            content = next;
        }
        central += flow * content;
    }
    // For history only the deficit drives the update. The dissociation
    // curve is increasing. If every midpoint clears the threshold then
    // the mean clears it too. Keep a margin above the inverse solver's
    // content tolerance. The endpoint always reports the complete paths.
    let threshold = blood_o2_content(HYPOXIA_PO2, cl.hct_fraction) + 1e-10;
    for j in 0..3 {
        if HISTORY && paths.iter().all(|row| row[j] >= threshold) {
            weighted[j] = HYPOXIA_PO2;
            continue;
        }
        for row in &mut paths {
            row[j] = path_po2(row[j], cl.hct_fraction);
            weighted[j] += row[j] / PATHS as f64;
        }
    }
    let flow_error = q - path_flow.iter().sum::<f64>();
    let oxygen_error = oxygen - central - taken.iter().sum::<f64>();
    Perfusion {
        qp, qa, bypass, q, art, port, inlet, pos, paths, path_flow,
        weighted, taken, central, flow_error, oxygen_error,
    }
}

const HYPOXIA_PO2: f64 = 30.;

fn advance(hypoxic: &mut [f64; 3], weighted: [f64; 3], time: f64) {
    for z in 0..3 {
        // A reversible hypoxic component with an exact piecewise-constant
        // first-order update. Ischaemia and APAP act on survivors only.
        let deficit = (1. - weighted[z] / HYPOXIA_PO2).clamp(0., 1.);
        let attack = deficit.powi(2) * [0.014, 0.027, 0.056][z];
        let k = attack + 1. / 72.;
        let prev = hypoxic[z];
        let hyp = (prev + (attack / k - prev) * (-(-k * time).exp_m1())).clamp(0., 1.);
        hypoxic[z] = hyp;
    }
}

// Stream accepted pulmonary cells, without saving a second gas clock.
// Only a fixed local background can be replayed from these observations.
// The independent portal/arterial assay is NOT a partition of the bus's
// total hepatic-flow estimate. Keep that supply law unchanged.
pub(crate) struct Exposure {
    reference: crate::conservation_bus::CompartmentState,
    base: ClosedLoopClinicalState,
    pub(crate) position: ExposurePosition,
}

// The reference state and base are fixed by sex. All other inputs to the
// history reduction travel with the position, including the opening injury.
#[derive(Clone, Copy, PartialEq)]
pub(crate) struct ExposurePosition {
    inflow: Inflow,
    cursor: u64,
    hypoxic: [f64; 3],
    contiguous: bool,
}

impl Exposure {
    pub(super) fn start(req: &LivingBodyRequest, male: bool, start: u64, memory: &Memory) -> Self {
        use crate::conservation_bus::Subject;
        let subject = if male { Subject::MaleRef } else { Subject::FemaleRef };
        Self {
            reference: crate::conservation_bus::CompartmentState::reference(subject),
            base: ClosedLoopClinicalState::evaluate(male, 1., 0., 60., 0., 105., 1., 1.),
            position: ExposurePosition {
                inflow: Inflow::new(req, male),
                cursor: start,
                hypoxic: memory.hypoxic_injury,
                contiguous: true,
            },
        }
    }

    pub(super) fn fixed(&self, host: &ClosedLoopClinicalState) -> bool {
        host.hct_fraction == self.base.hct_fraction
            && host.hepatic_blood_flow_ml_min == self.base.hepatic_blood_flow_ml_min
            && host.portal_flow_ml_min == self.base.portal_flow_ml_min
    }

    pub(crate) fn observe(&mut self, at: u64, end: u64,
        stocks: &crate::conservation_bus::CompartmentState, gas: bool) {
        let pos = &mut self.position;
        pos.contiguous &= pos.cursor == at && at <= end;
        if !pos.contiguous { return; }
        let mut host = self.base;
        host.set_blood_fraction(crate::humoral_immune::blood_fraction(
            self.base.hct_fraction, stocks, &self.reference,
        ));
        if gas {
            host.apply_ards_target_pao2(stocks.pao2_mmhg);
        }
        let p = perfusion::<true>(pos.inflow, &host);
        advance(&mut pos.hypoxic, p.weighted, (end - at) as f64 / HOUR);
        pos.cursor = end;
    }

    pub(super) fn finish(self, end: u64, chronic_o2: f64) -> Option<[f64; 3]> {
        let pos = self.position;
        (pos.contiguous && pos.cursor == end && chronic_o2 == self.base.pao2_mmhg)
            .then_some(pos.hypoxic)
    }
}

pub(super) fn evaluate(
    req: &LivingBodyRequest,
    male: bool,
    cl: &ClosedLoopClinicalState,
    memory: &mut Memory,
    history: Option<[f64; 3]>,
    apap: acute_clinical::ApapTrace,
    out: &Value,
) -> (Report, Supply) {
    let challenge = &req.biliary_and_hepatic_detox;
    let Perfusion {
        qp, qa, bypass, q, art, port, inlet, pos, paths, path_flow,
        weighted, taken, central, flow_error, oxygen_error,
    } = perfusion::<false>(Inflow::new(req, male), cl);
    let fe = &out["iron_heme"]["iron_v2"];
    let hepatic_fe = fe["hepatic_mg"].as_f64().unwrap_or(0.);
    let excess = (hepatic_fe - if male { 850. } else { 320. }).max(0.);
    let iron_drive = excess / (800. + excess);
    let lipid = &out["lipid_v2"];
    let tg = lipid["hepatic_tg_g"].as_f64();
    // Equilibrium stock shares from serial oxygen extraction and relative
    // oxygen-dependent oxidation. Not a second source of hepatic lipid.
    let lipid_weight = weighted.map(|po2| 1. / (10. + po2).powi(2));
    let signal = split(3., lipid_weight);
    let tg_z = tg.map(|t| split(t, lipid_weight));
    let pdff = lipid["hepatic_pdff_pct"].as_f64();
    let bilirubin = &out["biliary_and_hepatic_detox"]["hepatic_detox"]["bilirubin_and_ugt1a1"]
        ["total_bilirubin_umol_l"];
    let scar = out["liver"]["current"]["total_fibrosis_scar"]
        .as_f64()
        .unwrap_or(0.);
    let steatosis = out["liver"]["current"]["steatosis_fraction"]
        .as_f64()
        .unwrap_or(0.);
    // Periportal excess stain above a sex-specific reference. Resident iron
    // stays distributed evenly. Never withdraw metal from the iron owner.
    let baseline_fe = (hepatic_fe - excess) / 3.;
    let mut iron_in = excess;
    let mut iron_z = [baseline_fe; 3];
    for (j, pool) in iron_z.iter_mut().enumerate() {
        let uptake = if j == 2 {
            iron_in
        } else {
            iron_in * (-(-0.9 * weighted[j] / 50.).exp_m1())
        };
        iron_in -= uptake;
        *pool += uptake;
    }
    let acute_age = memory.apap.as_ref().map_or(0., |e| e.age_us as f64 / HOUR);
    let tail = (acute_age - 720.).max(0.);
    let mut total_toxic = 0.;
    let mut capacity = [0.; 3];
    let mut injury = [0.; 3];
    let mut zones = Vec::with_capacity(3);
    let mut reserve = 0.;
    if let Some(integrated) = history {
        memory.hypoxic_injury = integrated;
    } else {
        advance(&mut memory.hypoxic_injury, weighted, req.horizon_days * 24.);
    }
    for z in 0..3 {
        let hyp = memory.hypoxic_injury[z];
        let iron = iron_drive * [0.40, 0.18, 0.06][z];
        let toxic = apap.z[z].loss * (-tail / 240.).exp();
        total_toxic += toxic;
        let viable = (1. - hyp) * (1. - iron) * (1. - toxic);
        injury[z] = 1. - viable;
        capacity[z] = viable * (weighted[z] / 30.).clamp(0., 1.);
        reserve += capacity[z] / 3.;
        // Equal water signal per shell. PDFF is undefined unless the upstream
        // signal calibration exists. Fractions do not average linearly.
        let signal = signal[z];
        let local_pdff = pdff.map(|p| 100. * p * signal / (100. - p + p * signal));
        zones.push(Zone {
            apap_injury: toxic,
            gsh_nadir_fraction: (apap.dose > 0.).then_some(apap.z[z].gsh_nadir),
            cyp2e1_km_mmol_l: (apap.dose > 0.).then_some(crate::apap_zonal::OX_KM_MM),
            cyp2e1_rel: (crate::apap_zonal::CYP)[z] * capacity[z],
            cyp3a4_rel: ([0.35, 0.85, 1.80])[z]
                * capacity[z]
                * req.pharmacogenomics.cyp3a4_activity,
            gluconeogenesis_rel: ([1.55, 1., 0.45])[z] * capacity[z],
            gsh_fraction: 1. - (1. - apap.z[z].gsh) * (-tail * 0.055).exp(),
            hepatic_iron_mg: iron_z[z],
            hepatic_tg_g: tg_z.map(|m| m[z]),
            hypoxic_injury: hyp,
            injury: injury[z],
            iron_stress: iron,
            lipogenesis_rel: signal * capacity[z],
            name: NAMES[z],
            o2_uptake_ml_min: taken[z],
            oxidative_capacity_rel: ([1.23, 1.02, 0.75])[z] * capacity[z],
            pdff_pct: local_pdff,
            po2_mmhg: weighted[z],
            steatosis_index: (steatosis * signal).min(1.),
            urea_capacity_rel: ([1.65, 1., 0.35])[z]
                * capacity[z]
                * challenge.periportal_urea_capacity,
            zone: z + 1,
        });
    }
    let extra = (injury.iter().sum::<f64>() - total_toxic).max(0.);
    let first_pass = reserve * (1. - 0.55 * scar);
    let dmg = &out["acute_clinical"]["liver_dili"];
    // Legacy excess ledger is a proportional subset of the full bolus.
    // New mass/kinetics fields in liver_dili.sinusoidal cover every molecule.
    let excess_g = (apap.dose - 4.).max(0.);
    let share = excess_g / apap.dose.max(1e-12);
    let report = Report {
        evidence: "illustrative_adult_representative_lobule",
        flow: Flow {
            arterial_ml_min: qa,
            bypass_ml_min: bypass,
            central_ml_min: q,
            portal_ml_min: qp,
            residual_ml_min: flow_error,
        },
        functional_reserve: first_pass,
        geometry: Geometry {
            central_axis_xy_um: [0, 0],
            central_radius_um: 40.,
            flow_ml_min: path_flow,
            kind: "hex_lobule",
            po2_mmhg: paths,
            portal_xyz_um: pos,
            shell_edges_um: [
                500.,
                (1600. + (250000. - 1600.) * 2. / 3_f64).sqrt(),
                (1600. + (250000. - 1600.) / 3_f64).sqrt(),
                40.,
            ],
        },
        injury: Injury {
            alt_proxy_u_l: 24. + (apap.alt - 24.) * (-tail * 0.015).exp() + 550. * extra,
            apap_episode_hours: acute_age,
            apap_excess_remaining_g: apap.remaining() * share,
            apap_other_disposal_g: (apap.dose - apap.remaining() - apap.napqi()).max(0.) * share,
            ast_proxy_u_l: 22. + (apap.ast - 22.) * (-tail * 0.04077).exp() + 500. * extra,
            host_bilirubin_umol_l: (bilirubin).clone(),
            host_pdff_pct: pdff,
            napqi_generated_g_equiv: apap.napqi() * share,
            peak_apap_alt_u_l: (dmg["peak_alt_u_l"]).clone(),
            peak_apap_ast_u_l: (dmg["peak_ast_u_l"]).clone(),
            zone3_gsh_nadir: (dmg["gsh_nadir_fraction"]).clone(),
        },
        oxygen: Oxygen {
            arterial_ml_min: qa * art,
            central_ml_min: central,
            consumed_ml_min: taken.iter().sum::<f64>(),
            inlet_mmhg: po2_from_content(inlet, cl.hct_fraction),
            outlet_mmhg: if q > 0. {
                po2_from_content(central / q, cl.hct_fraction)
            } else {
                0.
            },
            portal_ml_min: port * (qp - bypass),
            residual_ml_min: oxygen_error,
        },
        pmids: [
            "10655244", "31292543", "33452735", "24905542", "26236931", "14663289",
        ],
        zones,
    };
    (
        report,
        Supply {
            portal: qp,
            delivered: qp - bypass,
            functional: first_pass,
            zone_capacity: capacity,
        },
    )
}

// The field order matches the canonical, sorted JSON object.
#[derive(Clone, serde::Serialize)]
struct Zone {
    apap_injury: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    cyp2e1_km_mmol_l: Option<f64>,
    cyp2e1_rel: f64,
    cyp3a4_rel: f64,
    gluconeogenesis_rel: f64,
    gsh_fraction: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    gsh_nadir_fraction: Option<f64>,
    hepatic_iron_mg: f64,
    hepatic_tg_g: Option<f64>,
    hypoxic_injury: f64,
    injury: f64,
    iron_stress: f64,
    lipogenesis_rel: f64,
    name: &'static str,
    o2_uptake_ml_min: f64,
    oxidative_capacity_rel: f64,
    pdff_pct: Option<f64>,
    po2_mmhg: f64,
    steatosis_index: f64,
    urea_capacity_rel: f64,
    zone: usize,
}

#[derive(Clone, serde::Serialize)]
struct Flow {
    arterial_ml_min: f64,
    bypass_ml_min: f64,
    central_ml_min: f64,
    portal_ml_min: f64,
    residual_ml_min: f64,
}

#[derive(Clone, serde::Serialize)]
struct Geometry {
    central_axis_xy_um: [i32; 2],
    central_radius_um: f64,
    flow_ml_min: [f64; PATHS],
    kind: &'static str,
    po2_mmhg: [[f64; 3]; PATHS],
    portal_xyz_um: [[f64; 3]; PATHS],
    shell_edges_um: [f64; 4],
}

#[derive(Clone, serde::Serialize)]
struct Injury {
    alt_proxy_u_l: f64,
    apap_episode_hours: f64,
    apap_excess_remaining_g: f64,
    apap_other_disposal_g: f64,
    ast_proxy_u_l: f64,
    host_bilirubin_umol_l: Value,
    host_pdff_pct: Option<f64>,
    napqi_generated_g_equiv: f64,
    peak_apap_alt_u_l: Value,
    peak_apap_ast_u_l: Value,
    zone3_gsh_nadir: Value,
}

#[derive(Clone, serde::Serialize)]
struct Oxygen {
    arterial_ml_min: f64,
    central_ml_min: f64,
    consumed_ml_min: f64,
    inlet_mmhg: f64,
    outlet_mmhg: f64,
    portal_ml_min: f64,
    residual_ml_min: f64,
}

#[derive(Clone, serde::Serialize)]
pub(crate) struct Report {
    evidence: &'static str,
    flow: Flow,
    functional_reserve: f64,
    geometry: Geometry,
    injury: Injury,
    oxygen: Oxygen,
    pmids: [&'static str; 6],
    zones: Vec<Zone>,
}

#[cfg(test)]
mod oxygen_tests {
    use crate::living_body::step_json;
    use crate::research::ResearchEngine;
    use serde_json::{json, Value};

    #[test]
    fn screened_paths_preserve_injury_and_recovery() {
        use super::{advance, perfusion, Inflow, ClosedLoopClinicalState};
        for male in [true, false] {
            let mut host = ClosedLoopClinicalState::evaluate(male, 1., 0., 60., 0., 105., 1., 1.);
            for hct in [0.1, 0.24, 0.4, 0.44, 0.55] {
                host.set_blood_fraction(hct);
                for pa in [15., 30., 40., 55., 75., 95., 150., 500.] {
                    host.pao2_mmhg = 95.;
                    host.apply_ards_target_pao2(pa);
                    for (arterial_scale, shunt) in [(1., 0.), (0.3, 0.65), (0.1, 0.9)] {
                        let input = Inflow { male, arterial_scale, shunt };
                        let mut full = [0., 0.15, 0.5];
                        let mut fast = full;
                        advance(&mut full, perfusion::<false>(input, &host).weighted, 1.);
                        advance(&mut fast, perfusion::<true>(input, &host).weighted, 1.);
                        assert_eq!(full, fast);
                    }
                }
            }
        }
    }

    #[test]
    fn repeated_exposure_respects_local_flow_and_clipped_horizon() {
        let eng = ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        ).unwrap();
        for subject in ["female_ref", "male_ref"] {
            let run = |shunt: f64, t: f64| {
                let q = json!({
                    "subject":subject,"elapsed_seconds":t,"emit_checkpoint":true,
                    "acute_clinical":{"viral_pneumonia_severity":1.},
                    "biliary_and_hepatic_detox":{"hepatic_detox_enabled":true,
                        "portosystemic_shunt_fraction":shunt,
                        "hepatic_arterial_flow_scale":0.3,"elapsed_min":60.}
                });
                step_json(&eng, &q.to_string()).unwrap()
            };
            let short = run(0., 3600.375);
            let mut changed = run(0.65, 86400.);
            let original = run(0., 86400.);
            let path = "/life_checkpoint/liver_lobule/hypoxic_injury";
            assert_ne!(original.pointer(path).unwrap(), changed.pointer(path).unwrap());
            assert_eq!(original, run(0., 86400.));
            assert_eq!(short, run(0., 3600.375));
            assert_eq!(changed, run(0.65, 86400.));
            changed = run(0.65, 86400.375);
            assert_eq!(changed, run(0.65, 86400.375));
        }
    }

    #[test]
    fn pulmonary_lobule_chronology() {
        let eng = ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        )
        .unwrap();
        for subject in ["female_ref", "male_ref"] {
            // Unmodified fixtures from test_liver_lobules_and_microbiome_exchange
            // and test_r2_stage3_all4loops. Only partition the observation.
            for (name, query) in [
                ("rest", json!({})),
                (
                    "active",
                    json!({"conservation_bus":{"maintenance_intake":"adaptive"}}),
                ),
                (
                    "local",
                    json!({"biliary_and_hepatic_detox":{"hepatic_detox_enabled":true,
                    "portosystemic_shunt_fraction":0.65,"hepatic_arterial_flow_scale":0.3,"elapsed_min":60}}),
                ),
                (
                    "oxygen",
                    json!({"acute_clinical":{"viral_pneumonia_severity":1}}),
                ),
                (
                    "heart",
                    json!({"cardiovascular":{"contractility_scale":0.6,"mitral_eroa_cm2":0.5}}),
                ),
                (
                    "hepatic",
                    json!({"conservation_bus":{"liver_coag_brain":{
                    "fibrosis_frac":0.65,"portosystemic_shunt_frac":0.5}}}),
                ),
            ] {
                let run = |secs: f64, cp: &Value| {
                    let mut q = query.clone();
                    q["subject"] = json!(subject);
                    q["elapsed_seconds"] = json!(secs);
                    q["emit_checkpoint"] = json!(true);
                    q["checkpoint"] = cp.clone();
                    step_json(&eng, &q.to_string()).unwrap()
                };
                let values = |r: &Value| {
                    [0, 1, 2].map(|j: usize| {
                        r["liver_lobule"]["zones"][j]["hypoxic_injury"]
                            .as_f64()
                            .unwrap()
                    })
                };
                let whole = run(86400., &Value::Null);
                let h = values(&whole);
                if name == "oxygen" {
                    assert!(h[2] > h[1] && h[1] > h[0]);
                    let opening = run(300., &Value::Null);
                    assert_eq!(values(&opening), [0.; 3], "first cell uses original oxygen");
                }
                for cut in [3600., 21600., 21600.375] {
                    let first = run(cut, &Value::Null);
                    let read = run(0., &first["life_checkpoint"]);
                    let tail = run(86400. - cut, &read["life_checkpoint"]);
                    let y = values(&tail);
                    let max = |a: [f64; 3], b: [f64; 3]| {
                        (0..3).map(|j| (a[j] - b[j]).abs()).fold(0., f64::max)
                    };
                    let dz = max(values(&first), values(&read));
                    let delta = max(h, y);
                    let lob = &whole["liver_lobule"];
                    println!(
                        "H116 {}",
                        json!({"s":subject,"name":name,"cut":cut,"whole":h,
                        "tail":y,"zero":dz,"delta":delta,"flow":lob["flow"],"oxygen":lob["oxygen"],
                        "reserve":lob["functional_reserve"],"shared":whole.pointer("/conservation_bus/snapshot/derived/hepatic_blood_flow_l_min"),
                        "scar":whole.pointer("/life_checkpoint/irreversible_state/liver_fibrosis_f4")})
                    );
                    assert!(
                        delta < 1e-12 && dz < 1e-12,
                        "{subject} {name} {cut} {delta} {dz}"
                    );
                    assert_eq!(
                        whole.pointer("/conservation_bus/snapshot/stocks"),
                        tail.pointer("/conservation_bus/snapshot/stocks")
                    );
                    assert_eq!(lob["flow"], tail["liver_lobule"]["flow"]);
                    assert_eq!(lob["oxygen"], tail["liver_lobule"]["oxygen"]);
                    assert!(lob["oxygen"]["residual_ml_min"].as_f64().unwrap().abs() < 1e-12);
                    assert_eq!(
                        whole.pointer("/life_checkpoint/irreversible_state/liver_fibrosis_f4"),
                        tail.pointer("/life_checkpoint/irreversible_state/liver_fibrosis_f4")
                    );
                }
            }
        }
    }
}
