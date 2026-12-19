//! Shared cellular reaction engine. The standalone glucose assay holds
//! external baths fixed. The live mode consumes accepted host inputs.
//! Lumped reducing equivalents assume rapid shuttling between cytosol
//! and matrix. This is not a genome-scale or a drug dosing model.
use super::{Molecular, SUBJECTS};
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::HashMap;

#[derive(Clone, Copy, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Input {
    pub pao2_mmhg: f64,
    pub complex_i_inhibition: f64,
    pub metformin_um: f64,
    pub uncoupling: f64,
    pub elapsed_min: f64,
    pub initial_lactate_mm: f64,
    pub refinement: u8,
}
impl Default for Input {
    fn default() -> Self {
        Self {
            pao2_mmhg: 95.,
            complex_i_inhibition: 0.,
            metformin_um: 0.,
            uncoupling: 0.,
            elapsed_min: 15.,
            initial_lactate_mm: 1.,
            refinement: 1,
        }
    }
}

mod live;
pub(crate) use live::BioInput;
use live::{FuelMode, MitoSignals};

const ADENINE: f64 = 6.2;
const NAD_POOL: f64 = 1.;
#[derive(Clone, Copy, Debug, PartialEq)]
struct FastCell {
    // Number of transferable phosphate bonds. Adenylate kinase transfers
    // phosphate between 2 ADP and ATP + AMP without changing this coordinate.
    bonds: f64,
    nadh: f64,
    pyruvate: f64,
    lactate: f64,
    pmf: f64,
    ros: f64,
    gsh: f64,
}
impl FastCell {
    const REST: Self = Self {
        bonds: 11.,
        nadh: 0.2,
        pyruvate: 0.1,
        lactate: 1.,
        pmf: 1.,
        ros: 0.001,
        gsh: 4.90,
    };
    #[inline(always)]
    fn adenylates(self) -> [f64; 3] {
        // Solve [ADP]^2 = [ATP][AMP] at unit apparent equilibrium constant.
        let b = self.bonds;
        let sum = 3. * b + ADENINE;
        let atp = 2. * b * b / (sum + (sum * sum - 12. * b * b).sqrt());
        let adp = b - 2. * atp;
        [atp, adp, ADENINE - atp - adp]
    }
    #[inline(always)]
    fn add(self, d: Self, h: f64) -> Self {
        Self {
            bonds: self.bonds + h * d.bonds,
            nadh: self.nadh + h * d.nadh,
            pyruvate: self.pyruvate + h * d.pyruvate,
            lactate: self.lactate + h * d.lactate,
            pmf: self.pmf + h * d.pmf,
            ros: self.ros + h * d.ros,
            gsh: self.gsh + h * d.gsh,
        }
    }
    #[inline(always)]
    fn valid(self) -> bool {
        (0.0..2. * ADENINE).contains(&self.bonds)
            && self.bonds > 0.
            && (0.0..NAD_POOL).contains(&self.nadh)
            && self.gsh > 0. && self.gsh <= 5.
            && (0. ..=f64::MAX).contains(&self.pyruvate)
            && (0. ..=f64::MAX).contains(&self.lactate)
            && (0. ..=f64::MAX).contains(&self.pmf)
            && (0. ..=f64::MAX).contains(&self.ros)
    }
}

#[derive(Clone, Copy)]
struct Capacity {
    mode: FuelMode,
    oxygen: f64,
    ci: f64,
    downstream: f64,
    tca: f64,
    synthase: f64,
    pfk: f64,
    ldh: f64,
    leak: f64,
}

#[derive(Clone, Copy)]
struct Flux {
    fat: f64,
    ketone: f64,
    gpx: f64,
    gr: f64,
    glucose: f64,
    ldh: f64,
    oxidation: f64,
    ci: f64,
    ros: f64,
    pump: f64,
    synth: f64,
    leak: f64,
    hydrolysis: f64,
    export: f64,
}

impl Capacity {
    #[inline(always)]
    fn rates(&self, s: FastCell) -> Flux {
        let [atp, adp, amp] = s.adenylates();
        let nad = NAD_POOL - s.nadh;
        // Pasteur response via ADP/AMP activation and oxidised cofactor
        // availability. LDH is reversible mass action, including back flux.
        let activation = (adp + 2. * amp) / 1.4;
        if let FuelMode::LiveBus(mix) = self.mode {
            return mix.rates(self, s, atp, adp, activation, nad);
        }
        let glucose = 0.05 * self.pfk * activation * 0.92 * nad / (0.8 * (0.12 + nad));
        let ldh = self.ldh * (5. * s.pyruvate * s.nadh - 0.1 * s.lactate * nad);
        let acceptor = self.oxygen * self.downstream;
        let oxidation = 0.08 * self.tca * (s.pyruvate / 0.1) * (nad / 0.8) * acceptor;
        // Respiratory control: dissipation relieves the back pressure
        // of the proton gradient. One NADH pair pumps 10 H+, one
        // succinate-derived pair pumps 6 H+. A small fraction of reductant
        // goes to oxygen radicals instead of pumping protons.
        let ci = 0.4 * self.ci * acceptor * (s.nadh / 0.2) * 2. / (1. + s.pmf * s.pmf);
        let ros = ci * 0.01 * s.pmf * s.pmf / (0.5 + s.nadh) * 0.7;
        let pump = 10. * (ci - ros) + 6. * oxidation;
        // Four proton equivalents per ATP including phosphate transport.
        // All constants below specify the unperturbed operating point.
        let synth = 1.01 * self.synthase * s.pmf * s.pmf * (1.7 * adp / (0.7 + adp));
        let leak = self.leak * s.pmf;
        let hydrolysis = 1.19 * atp / 5.;
        Flux {
            fat: 0., ketone: 0., gpx: 0., gr: 0.,
            glucose,
            ldh,
            oxidation,
            ci,
            ros,
            pump,
            synth,
            leak,
            hydrolysis,
            export: 0.02 * s.lactate,
        }
    }
    #[inline(always)]
    fn derivative(&self, s: FastCell) -> FastCell {
        let f = self.rates(s);
        // One glucose gives 2 pyruvate, 2 NADH, 2 ATP. Each fully
        // oxidized pyruvate gives 4 NADH, 1 FADH2 and 1 GTP equivalent.
        FastCell {
            bonds: 2. * f.glucose + f.oxidation + 0.75 * f.fat + 0.5 * f.ketone + f.synth - f.hydrolysis,
            nadh: 2. * f.glucose + 4. * f.oxidation + 3.875 * f.fat + 3.5 * f.ketone - f.ldh - f.ci,
            pyruvate: 2. * f.glucose - f.oxidation - f.ldh,
            lactate: f.ldh - f.export,
            ros: match self.mode {
                FuelMode::GlucoseOnly => 0.,
                FuelMode::LiveBus(_) => f.ros - f.gpx,
            },
            gsh: 2. * (f.gr - f.gpx),
            pmf: (f.pump - 4. * f.synth - f.leak) / 6.,
        }
    }
    fn advance(&self, s: FastCell, minutes: f64, refinement: u8) -> Result<FastCell, String> {
        let tick = 0.2 / f64::from(refinement);
        let mut remaining = minutes;
        let mut state = s;
        while remaining > 0. {
            let h = remaining.min(tick);
            let (next, used) = self.substep(state, self.derivative(state), h)?;
            state = next;
            remaining -= used;
        }
        Ok(state)
    }

    // The live solver already evaluated the left derivative for its
    // stationary check. Accept exactly one midpoint, retrying any depleted
    // pool from the same left state. Report the accepted span to the caller.
    #[inline(always)]
    fn substep(&self, s: FastCell, d: FastCell, dt: f64) -> Result<(FastCell, f64), String> {
        let mut h = dt;
        loop {
            let mid = s.add(d, 0.5 * h);
            if mid.valid() {
                let next = s.add(self.derivative(mid), h);
                if next.valid() {
                    return Ok((next, h));
                }
            }
            h *= 0.5;
            if h < 1e-9 {
                return Err("bioenergetics step depleted a pool".into());
            }
        }
    }
}


// Matched normal oxygen and resting ATP demand for an opt-in host
// exposure. The standalone molecular API retains its supplied tissue,
// gene, oxygen and LDH background in both arms.
fn reference_cell() -> Capacity {
    Capacity {
        mode: FuelMode::GlucoseOnly,
        oxygen: 1.,
        ci: 1.,
        downstream: 1.,
        tca: 1.,
        synthase: 1.,
        pfk: 1.,
        ldh: 1.,
        leak: 0.4,
    }
}

fn relative_removal(drug: FastCell, control: FastCell) -> f64 {
    let redox = |s: FastCell| (NAD_POOL - s.nadh) / s.nadh;
    let availability = (redox(drug) / redox(control))
        * (drug.adenylates()[0] / control.adenylates()[0]);
    0.30 + 0.70 * availability
}

fn advance_excess(excess: f64, export: f64, removal: f64, dt_min: f64) -> f64 {
    excess + (export / removal - excess) * -(-2. * removal * dt_min / 60.).exp_m1()
}

fn inhibited_cell(um: f64) -> Capacity {
    Capacity { ci: 1. - 0.85 * um / (100. + um), ..reference_cell() }
}

/// The extracellular amount is a tagged subset of the bus lactate stock,
/// not another reservoir. During drug exposure the counterfactual fast
/// coordinates follow the same host forcing, with no second bus transfer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct MitoState {
    cell: FastCell,
    signals: MitoSignals,
    pub(crate) live_mode: bool,
    control: Option<FastCell>,
    pub(crate) tagged_mmol: f64,
    // Signed source integral relative to the resting cell, before removal.
    // A legacy treated checkpoint cannot reconstruct this from its net stock.
    pub(crate) cumulative_excess_export_mmol: Option<f64>,
}
impl MitoState {
    pub(crate) const REST: Self = Self {
        cell: FastCell::REST,
        signals: MitoSignals::REST,
        control: None,
        live_mode: false,
        tagged_mmol: 0.,
        cumulative_excess_export_mmol: Some(0.),
    };

    pub(crate) fn encode(self) -> [String; 6] {
        let s = self.cell;
        [s.bonds, s.nadh, s.pyruvate, s.lactate, s.pmf, self.tagged_mmol]
            .map(|x| x.to_bits().to_string())
    }
    pub(crate) fn decode(bits: [String; 6]) -> Result<Self, String> {
        let [bonds, nadh, pyruvate, lactate, pmf, tagged_mmol] =
            bits.map(|x| x.parse().map(f64::from_bits).unwrap_or(f64::NAN));
        let cell = FastCell { bonds, nadh, pyruvate, lactate, pmf, ..FastCell::REST };
        if !cell.valid() || !tagged_mmol.is_finite() || tagged_mmol < 0. {
            return Err("invalid mitochondrial checkpoint".into());
        }
        Ok(Self { cell, tagged_mmol, cumulative_excess_export_mmol: None, ..Self::REST })
    }
    #[cfg(test)]
    pub(crate) fn advance(&mut self, um: f64, ecf_l: f64, dt_h: f64, clearance: f64)
        -> Result<f64, String>
    {
        let before = self.tagged_mmol;
        // Replay the original fixed glucose assay with the common paired solver.
        self.control = Some(FastCell::REST);
        self.fast_interval(inhibited_cell(um), true, ecf_l, dt_h, clearance)?;
        Ok(self.tagged_mmol - before)
    }
}

// Local LDH production and lactate export are distinct. This extracellular
// estimate uses incremental export over the untreated arm. Assume the
// resting export supports 1 mmol/L at 2/h turnover (bus_metabolism_acidbase).
// The 70% oxidative sink requires NAD+ for lactate -> pyruvate, and ATP
// for gluconeogenesis. The other 30% is held fixed, so reduced GFR affects
// drug concentration upstream only. This is an illustrative sensitivity
// model, not a diagnostic threshold. PMIDs 37694284, 10839993, 24283301.
fn lactate_response(
    drug: Capacity,
    control: Capacity,
    input: Input,
) -> Result<(FastCell, Value), String> {
    let mut treated = FastCell {
        lactate: input.initial_lactate_mm,
        ..FastCell::REST
    };
    let mut untreated = treated;
    let mut excess = 0.;
    let mut elapsed = 0.;
    let mut removal = 1.;
    let tick = 0.2 / f64::from(input.refinement);
    while elapsed < input.elapsed_min {
        let dt = tick.min(input.elapsed_min - elapsed);
        let next = drug.advance(treated, dt, input.refinement)?;
        let baseline = control.advance(untreated, dt, input.refinement)?;
        let export = 0.5 * ((next.lactate - baseline.lactate) + (treated.lactate - untreated.lactate));
        removal = relative_removal(next, baseline);
        excess = advance_excess(excess, export, removal, dt);
        treated = next;
        untreated = baseline;
        elapsed += dt;
    }
    let flux = drug.rates(treated);
    let reference = control.rates(untreated);
    let [atp, adp, amp] = treated.adenylates();
    let nad = NAD_POOL - treated.nadh;
    if !excess.is_finite() || !removal.is_finite() {
        return Err("invalid lactate projection".into());
    }
    Ok((
        treated,
        json!({
            "role":"illustrative_matched_cell_and_extracellular_projection",
            "exposure_umol_l":input.metformin_um,"elapsed_min":input.elapsed_min,
            "complex_i_activity":drug.ci,"atp_mm":atp,"adp_mm":adp,"amp_mm":amp,
            "nadh_mm":treated.nadh,"nad_plus_mm":nad,
            "adenylate_residual_mm":atp+adp+amp-ADENINE,
            "redox_residual_mm":nad+treated.nadh-NAD_POOL,
            "cell_lactate_mm":treated.lactate,"control_cell_lactate_mm":untreated.lactate,
            "net_ldh_mmol_l_h":60.*flux.ldh,
            "additional_production_mmol_l_h":60.*(flux.ldh-reference.ldh),
            "additional_export_mmol_l_h":60.*(flux.export-reference.export),
            "relative_lactate_clearance":removal,
            "lactate_elevation_mmol_l":excess,"lactate_mmol_l":1.+excess,
            "evidence_pmids":["37694284","10839993","24283301"]
        }),
    ))
}

/// Pure host boundary. Supply the live unbound micromolar concentration
/// once, without a second GFR or dose multiplier. Report the cell-model
/// window explicitly even for a longer renal collection.
pub fn metformin_lactate(unbound_um: f64, elapsed_min: f64) -> Result<Value, String> {
    if !(0.0..=10000.).contains(&unbound_um) || !elapsed_min.is_finite() || elapsed_min < 0. {
        return Err("invalid metformin exposure or duration".into());
    }
    let input = Input {
        metformin_um: unbound_um,
        elapsed_min: elapsed_min.min(120.),
        ..Default::default()
    };
    // Host-only builds have no loaded Molecular atlas. Match the current
    // human1_core.json MAR06921 Hill-1 record. WASM tests verify parity
    // against the live data-driven molecular API at the same exposure.
    let control = reference_cell();
    let drug = inhibited_cell(unbound_um);
    Ok(lactate_response(drug, control, input)?.1)
}

/// Standalone opt-in display assay only. The living-body solver never
/// calls this endpoint helper. Its source is MitoState::advance_live in the
/// time-stepping bus, independent of this assay's visibility.
pub fn couple_metformin(
    rows: &mut [Value],
    acid: &crate::systemic_homeostasis_t2::AcidBaseInput,
) -> Result<f64, String> {
    if !acid.enabled || acid.metformin_exposure != 0. {
        return Ok(0.);
    }
    let Some(row) = rows.iter_mut().find(|r| r["drug_id"] == "metformin") else {
        return Ok(0.);
    };
    let exposure = row["cu_plasma_um"]
        .as_f64()
        .ok_or("missing free metformin concentration")?;
    let elapsed = (acid.elapsed_min - acid.metformin_start_min.unwrap_or(0.)).max(0.);
    if exposure == 0. || elapsed == 0. {
        return Ok(0.);
    }
    let response = metformin_lactate(exposure, elapsed)?;
    let extra = response["lactate_elevation_mmol_l"]
        .as_f64()
        .ok_or("missing lactate projection")?;
    if !(0.0..=25.).contains(&(acid.lactic_acid_challenge_mmol_l + extra)) {
        return Err("metformin plus acid load exceeds acid-base model domain".into());
    }
    row["mala"] = response;
    Ok(extra)
}

impl Molecular {
    /// Normalized activities from the existing Human-GEM gene/protein
    /// capacity model. A single perturbation is applied directly to the
    /// corresponding complexes, without a second signalling correction.
    pub fn bioenergetics(
        &self,
        subject: &str,
        organ: &str,
        input: Input,
        gene: Option<(&str, f64)>,
    ) -> Result<Value, String> {
        if !SUBJECTS.contains(&subject) || !self.tissues.iter().any(|x| x == organ) {
            return Err("unknown bioenergetics subject or tissue".into());
        }
        if !(0.0..=760.).contains(&input.pao2_mmhg)
            || !(0.0..=1.).contains(&input.complex_i_inhibition)
            || !(0.0..=10000.).contains(&input.metformin_um)
            || !(0.0..=1.).contains(&input.uncoupling)
            || !(0.0..=120.).contains(&input.elapsed_min)
            || !(0.0..=20.).contains(&input.initial_lactate_mm)
            || !matches!(input.refinement, 1 | 2 | 4)
        {
            return Err("invalid cellular challenge".into());
        }
        let mut factors = HashMap::new();
        if let Some((name, fold)) = gene {
            let relevant = [
                "MAR06921",
                "MAR06918",
                "MAR06914",
                "MAR08746",
                "MAR04652_ETC",
                "MAR06916",
                "MAR04379",
                "MAR04388",
            ]
            .iter()
            .any(|id| {
                self.reactions[self.rxn_ix[*id]]
                    .genes
                    .iter()
                    .any(|symbol| symbol == name)
            });
            if !relevant || !(0.0..=3.).contains(&fold) {
                return Err("invalid bioenergetics gene or fold".into());
            }
            factors.insert(name.to_owned(), fold);
        }
        let activity = |id: &str| {
            if factors.is_empty() {
                1.
            } else {
                self.capacity(&self.reactions[self.rxn_ix[id]], organ, &factors)
            }
        };
        // Arterial O2 is a delivery proxy, not mitochondrial pO2.
        let delivery = |p: f64| p.powi(3) / (p.powi(3) + 26.8_f64.powi(3));
        let control = Capacity {
            mode: FuelMode::GlucoseOnly,
            oxygen: delivery(input.pao2_mmhg) / delivery(95.),
            ci: activity("MAR06921") * (1. - input.complex_i_inhibition),
            downstream: activity("MAR06918") * activity("MAR06914"),
            tca: activity("MAR08746") * activity("MAR04652_ETC"),
            synthase: activity("MAR06916"),
            pfk: activity("MAR04379"),
            ldh: activity("MAR04388"),
            leak: 0.4 + 5. * input.uncoupling,
        };
        let c = Capacity {
            ci: control.ci * self.drug_factor("metformin", input.metformin_um),
            ..control
        };
        let (s, response) = if input.metformin_um > 0. {
            let (s, response) = lactate_response(c,control,input)?;
            (s, Some(response))
        } else {
            let initial = FastCell {lactate:input.initial_lactate_mm,..FastCell::REST};
            (c.advance(initial,input.elapsed_min,input.refinement)?, None)
        };
        let f = c.rates(s);
        let [atp, adp, amp] = s.adenylates();
        let nad = NAD_POOL - s.nadh;
        // Complete reduction uses 1/2 O2 per electron pair. Reduction
        // to peroxide consumes one O2 per diverted pair.
        let o2 = 0.5 * (f.ci + f.oxidation + f.ros);
        let mut out = json!({
            "role":"illustrative_glucose_fed_cell","subject":subject,"organ":organ,
            "elapsed_min":input.elapsed_min,"pao2_mmhg":input.pao2_mmhg,"complex_i_activity":c.ci,
            "atp_mm":atp,"adp_mm":adp,"amp_mm":amp,"atp_adp_ratio":atp/adp,
            "adenylate_residual_mm":atp+adp+amp-ADENINE,
            "nad_plus_mm":nad,"nadh_mm":s.nadh,"nadh_nad_ratio":s.nadh/nad,
            "redox_residual_mm":nad+s.nadh-NAD_POOL,"proton_motive_force_rel":s.pmf,
            "pyruvate_mm":s.pyruvate,"lactate_mm":s.lactate,
            "glycolysis_mm_min":f.glucose,"glycolytic_atp_mm_min":2.*f.glucose,
            "ldh_net_mm_min":f.ldh,"lactate_export_mm_min":f.export,
            "pdh_tca_mm_min":f.oxidation,"complex_i_mm_min":f.ci,
            "oxygen_mm_min":o2,"ros_pairs_mm_min":f.ros,
            "proton_pump_mm_min":f.pump,"proton_leak_mm_min":f.leak,
            "heat_proxy_rel":f.leak*s.pmf/0.4,
            "oxphos_atp_mm_min":f.synth,"atp_hydrolysis_mm_min":f.hydrolysis,
            "atp_per_oxygen":if o2>0.{Some(f.synth/o2)}else{None}
        });
        if let Some(v)=response {out["mala"]=v;}
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn live_cell_replays_the_paired_assay_without_a_second_sink() {
        for free in [0., 5., 12., 40., 200.] {
            let mut cell = MitoState::REST;
            let mut moved = 0.;
            for _ in 0..24 {
                moved += cell.advance(free, 14., 1. / 12., 1.).unwrap();
                cell = MitoState::decode(cell.encode()).unwrap();
            }
            let paired = metformin_lactate(free, 120.).unwrap();
            let expected = paired["lactate_elevation_mmol_l"].as_f64().unwrap();
            assert!((expected - moved / 14.).abs() < 1e-12);
            assert!((moved - cell.tagged_mmol).abs() < 1e-12);
        }
    }

    fn normal() -> Capacity {
        reference_cell()
    }

    #[test]
    fn metformin_source_is_incremental_and_exclusive() {
        use crate::systemic_homeostasis_t2::*;
        let mut acid = AcidBaseInput {
            enabled: true,
            elapsed_min: 120.,
            ..Default::default()
        };
        for is_male in [false, true] {
            let ctx = SystemicHomeostasisT2Context {
                is_male,
                gfr_ml_min: 5.,
                albumin_g_dl: 4.3,
                sweat_capacity_rel: 1.,
                sleep_phase_advance_min: 0.,
                sleep_mel_amp_rel: 1.,
                airway_mucociliary_vel_scale: 1.,
            };
            let mut ph = 8.;
            for um in [0., 5., 20., 100., 250., 500.] {
                let mut rows = [json!({"drug_id":"metformin","cu_plasma_um":um})];
                let extra = couple_metformin(&mut rows, &acid).unwrap();
                let mut t2 = SystemicHomeostasisT2Input {
                    acid_base: acid.clone(),
                    ..Default::default()
                };
                t2.acid_base.lactic_acid_challenge_mmol_l += extra;
                let result = evaluate_systemic_homeostasis_t2(&t2, ctx);
                let output = &result.json["acid_base"];
                let next = output["ph"].as_f64().unwrap();
                assert!(next < ph);
                ph = next;
                assert!((output["lactate_mmol_l"].as_f64().unwrap() - extra).abs() < 0.000051);
                if um == 0. {
                    assert_eq!(extra, 0.);
                    assert!(rows[0].get("mala").is_none());
                } else {
                    let m = &rows[0]["mala"];
                    assert_eq!(m["lactate_elevation_mmol_l"], extra);
                    assert!(m["adenylate_residual_mm"].as_f64().unwrap().abs() < 1e-12);
                    assert!(m["redox_residual_mm"].as_f64().unwrap().abs() < 1e-12);
                }
            }
        }
        let mut rows = [json!({"drug_id":"metformin","cu_plasma_um":100.})];
        acid.metformin_start_min = Some(acid.elapsed_min);
        assert_eq!(couple_metformin(&mut rows, &acid).unwrap(), 0.);
        acid.metformin_start_min = None;
        acid.metformin_exposure = 1.;
        assert_eq!(couple_metformin(&mut rows, &acid).unwrap(), 0.);
        acid.metformin_exposure = 0.;
        acid.enabled = false;
        assert_eq!(couple_metformin(&mut rows, &acid).unwrap(), 0.);
        assert!(rows[0].get("mala").is_none());
        assert!(metformin_lactate(-1., 60.).is_err());
    }
    #[test]
    fn conserved_pools_and_carbon_through_every_step() {
        for c in [
            normal(),
            Capacity {
                ci: 0.1,
                ..normal()
            },
            Capacity {
                oxygen: 0.,
                ..normal()
            },
            Capacity {
                leak: 5.4,
                ..normal()
            },
        ] {
            let mut s = FastCell::REST;
            for _ in 0..600 {
                let f = c.rates(s);
                let d = c.derivative(s);
                assert!(
                    (6. * f.glucose - 3. * (f.oxidation + f.export + d.pyruvate + d.lactate)).abs()
                        < 1e-13
                );
                assert!((4. * f.synth + f.leak + 6. * d.pmf - f.pump).abs() < 1e-13);
                s = c.advance(s, 0.2, 1).unwrap();
                let [a, b, m] = s.adenylates();
                assert!((a + b + m - ADENINE).abs() < 1e-13);
                assert!((a * m - b * b).abs() < 1e-13);
                assert!((2. * a + b - s.bonds).abs() < 1e-13);
                assert!((s.nadh + (NAD_POOL - s.nadh) - NAD_POOL).abs() < 1e-13);
                assert!([a, b, m].iter().all(|v| *v >= 0.));
            }
        }
    }

    #[test]
    fn reversible_ldh_and_resting_balance() {
        let c = normal();
        assert!(c.rates(FastCell::REST).ldh > 0.);
        assert!(
            c.rates(FastCell {
                lactate: 2.,
                ..FastCell::REST
            })
            .ldh < 0.
        );
        let s = c.advance(FastCell::REST, 120., 1).unwrap();
        for x in [
            s.bonds - 11.,
            s.nadh - 0.2,
            s.lactate - 1.,
            s.pyruvate - 0.1,
            s.pmf - 1.,
        ] {
            assert!(x.abs() < 1e-12);
        }
    }
}

#[cfg(test)]
pub(crate) mod live_tests;
