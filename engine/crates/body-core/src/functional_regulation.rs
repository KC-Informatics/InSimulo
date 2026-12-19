//! V1 functional-state model. These are conditional fractions *inside* the
//! sensitive population, never extra tumour cells. No gene-expression fold
//! is rewritten. Kinetics, core geometry and response contrasts are illustrative.
//! Evidence: Hegi (15758010), spatial sampling (30668814, 37083881),
//! all-copy BRCA1 silencing in ovarian cancer (30266954; TNBC is transfer),
//! reversible tolerance in cell lines (20371346), leukocyte AHRR (36621758).
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

#[derive(Clone, Copy, PartialEq, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Marker {
    Mgmt,
    Brca1,
    Egfr,
}

impl Marker {
    pub fn for_cancer(id: &str) -> Option<Self> {
        match id {
            "cancer_gbm" => Some(Self::Mgmt),
            "cancer_tnbc" => Some(Self::Brca1),
            "cancer_luad" => Some(Self::Egfr),
            _ => None,
        }
    }
    pub fn cancer(self) -> &'static str {
        match self {
            Self::Mgmt => "cancer_gbm",
            Self::Brca1 => "cancer_tnbc",
            Self::Egfr => "cancer_luad",
        }
    }
    pub fn treatment(self) -> &'static str {
        match self {
            Self::Mgmt => "temozolomide",
            Self::Brca1 => "olaparib",
            Self::Egfr => "osimertinib",
        }
    }
}

fn core_fraction() -> f64 {
    0.25
}
fn delivery() -> f64 {
    1.0
}

#[derive(Clone, Copy, PartialEq, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Assay {
    pub marker: Marker,
    /// Relative transcript abundance in non-silenced cells, if measured.
    #[serde(default)]
    pub expression_scale: Option<f64>,
    /// Independent residual repair function, not a genotype dosage.
    #[serde(default)]
    pub functional_activity_scale: Option<f64>,
    /// For BRCA1 a heterozygous inherited call alone does not establish HRD.
    #[serde(default)]
    pub germline_pathogenic: bool,
    #[serde(default)]
    pub tumour_second_hit: bool,
    /// Fraction with functional promoter silencing of all remaining copies.
    /// These are regional *cell fractions*, never a bulk methylation beta.
    #[serde(default)]
    pub rim_silenced_fraction: Option<f64>,
    #[serde(default)]
    pub core_silenced_fraction: Option<f64>,
    #[serde(default = "core_fraction")]
    pub core_fraction: f64,
    #[serde(default = "delivery")]
    pub core_delivery: f64,
}

impl Assay {
    fn unknown(marker: Marker) -> Self {
        Self {
            marker,
            expression_scale: None,
            functional_activity_scale: None,
            germline_pathogenic: false,
            tumour_second_hit: false,
            rim_silenced_fraction: None,
            core_silenced_fraction: None,
            core_fraction: core_fraction(),
            // No regional measurement: retain the parent TME penetration.
            // An assay can supply a local delivery contrast.
            core_delivery: 1.0,
        }
    }
    fn check(self) -> Result<(), String> {
        let has_status = self.rim_silenced_fraction.is_some();
        if self.core_silenced_fraction.is_some() != has_status
            || [
                self.rim_silenced_fraction,
                self.core_silenced_fraction,
                self.expression_scale,
                self.functional_activity_scale,
                Some(self.core_fraction),
                Some(self.core_delivery),
            ]
            .into_iter()
            .flatten()
            .any(|v| !(0.0..=1.0).contains(&v))
        {
            return Err(
                "both regional fractions required together; all assay scales must be in [0,1]"
                    .into(),
            );
        }
        if (self.germline_pathogenic && self.marker != Marker::Brca1)
            || (self.tumour_second_hit && !self.germline_pathogenic)
        {
            return Err("BRCA1 second hit requires corresponding pathogenic germline call".into());
        }
        if self.marker == Marker::Egfr
            && (has_status
                || self.functional_activity_scale.is_some()
                || self.expression_scale.is_some())
        {
            return Err("EGFR tolerance model does not infer promoter or mutation status".into());
        }
        Ok(())
    }

    // Co-observed defects describe the same bottleneck. The strongest
    // established impairment wins, including complete loss (epistatic).
    fn repair(self) -> Option<f64> {
        if self.tumour_second_hit {
            return Some(0.0);
        }
        match (self.expression_scale, self.functional_activity_scale) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        }
    }
}

/// Four strata (rim and core, each unsilenced/silenced), each with proliferating
/// and reversible drug-tolerant states. Fixed genetic escape is a different
/// compartment in each host solver and cannot be cleared by this transition.
#[derive(PartialEq, Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Mixture {
    pub assay: Assay,
    weights: [f64; 8],
    // Fraction of delayed drug onset still pending at the checkpoint.
    // Immediate day-zero dosing retains the established full response.
    #[serde(default)]
    ramp_remaining: f64,
}
impl Mixture {
    pub(crate) fn has_pending_onset(&self) -> bool {
        self.ramp_remaining > 0.
    }
    fn initial(assay: Assay) -> Self {
        let mut w = [0.; 8];
        for region in 0..2 {
            let p =
                [assay.rim_silenced_fraction, assay.core_silenced_fraction][region].unwrap_or(0.);
            let m = if region == 0 {
                1. - assay.core_fraction
            } else {
                assay.core_fraction
            };
            w[region * 4] = m * (1. - p);
            w[region * 4 + 2] = m * p;
        }
        Self {
            assay,
            weights: w,
            ramp_remaining: 0.0,
        }
    }
    pub fn check(&self) -> Result<(), String> {
        self.assay.check()?;
        let initial = Self::initial(self.assay).weights;
        if !(0.0..=1.0).contains(&self.ramp_remaining)
            || (self.weights.iter().sum::<f64>() - 1.).abs() > 1e-9
            || self.weights.iter().enumerate().any(|(i, &x)| {
                !(0.0..=1.0).contains(&x)
                    || (x > 0.
                        && (initial[i & !1] == 0.
                            || (i % 2 == 1 && self.assay.marker != Marker::Egfr)))
            })
        {
            return Err("invalid regulatory mixture stocks".into());
        }
        Ok(())
    }
    fn repair_sensitivity(&self, i: usize) -> f64 {
        let a = self.assay;
        // Unknown assay keeps the pre-existing matched-drug susceptibility.
        // Never infer methylation from the signature, drugs or symptom change.
        let residual = if i & 2 != 0 {
            0.
        } else {
            a.repair().unwrap_or(if a.rim_silenced_fraction.is_some() {
                1.
            } else {
                0.
            })
        };
        1. - 0.70 * residual
    }
    // Only intrinsic WT susceptibility. The spatial solver computes
    // delivery explicitly, so it must not reapply the assay multiplier.
    pub(crate) fn intrinsic_response(&self) -> f64 {
        self.weights.iter().enumerate().map(|(i, w)| {
            w * self.repair_sensitivity(i) * if i % 2 == 1 { 0.15 } else { 1. }
        }).sum::<f64>().clamp(0., 1.)
    }
    pub(crate) fn persister_fraction(&self) -> f64 {
        self.weights.iter().skip(1).step_by(2).sum()
    }
    fn sensitivity(&self, i: usize) -> f64 {
        let a = self.assay;
        let repair = self.repair_sensitivity(i);
        let supply = if i >= 4 { a.core_delivery } else { 1. };
        supply * repair * if i % 2 == 1 { 0.15 } else { 1. }
    }
    pub fn cycling(&self) -> f64 {
        (1.0 - self.weights.iter().skip(1).step_by(2).sum::<f64>()).clamp(0., 1.)
    }

    pub fn effective(&self) -> f64 {
        self.weights
            .iter()
            .enumerate()
            .map(|(i, w)| w * self.sensitivity(i))
            .sum()
    }
    fn evolve(&self, elapsed: f64, dose: f64, start: f64) -> Self {
        // A fork can change future exposure without advancing the clock.
        // Re-normalising the already validated fractions would move the stock.
        if elapsed == 0.0 {
            return *self;
        }
        let mut out = *self;
        let holiday = if dose <= 0. {
            elapsed
        } else {
            elapsed.min(start)
        };
        let dt = (elapsed - start).max(0.);
        // Integrated dimensionless exposure using the existing 4 d delayed
        // onset convention. The selected conditional composition is independent
        // of calendar sampling. No subtraction of cells from the host here.
        let pending = if start > 0. { 1. } else { self.ramp_remaining };
        let pressure = dose.clamp(0., 2.) * (dt + 4. * pending * (-dt / 4.).exp_m1()).max(0.);
        if elapsed > 0. {
            // A save exactly at onset has zero exposure and a full ramp left.
            out.ramp_remaining = if dose > 0. && elapsed >= start {
                pending * (-dt / 4.).exp()
            } else {
                0.
            };
        }
        let tolerance = self.assay.marker == Marker::Egfr;
        for j in (0..8).step_by(2) {
            let mut a = self.weights[j];
            let mut b = self.weights[j + 1];
            if a + b == 0. {
                continue;
            }
            if tolerance {
                // Re-equilibrate over untreated time, preserving cell numbers.
                let recovered = b * (-(-holiday * std::f64::consts::LN_2 / 14.).exp_m1());
                a += recovered;
                b -= recovered;
            }
            let s = self.sensitivity(j);
            let entry = if tolerance { 0.00015 * s } else { 0. };
            let k = 0.030 * s + entry;
            // Quiescent persisters forgo the nominal 0.03 / drug-day
            // proliferative opportunity in this conditional competition.
            // This changes composition, not the host death hazard.
            let r = 0.030 * (1.0 + self.sensitivity(j + 1));
            let survive = (-k * pressure).exp();
            let persist = (-r * pressure).exp();
            // Analytic triangular transition: dA=-(kill+entry)A,
            // dP=entry*A-kill_P*P. Stable as kill and entry approach zero.
            let induced = if entry == 0. {
                0.
            } else {
                a * entry * survive * (-(-(r - k) * pressure).exp_m1()) / (r - k)
            };
            out.weights[j] = a * survive;
            out.weights[j + 1] = b * persist + induced;
        }
        let total = out.weights.iter().sum::<f64>();
        for w in &mut out.weights {
            *w /= total;
        }
        out
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Course {
    initial: Mixture,
    origin: Mixture,
    elapsed_us: u64,
    dose: f64,
    start: f64,
}
impl Course {
    pub fn new<'a>(
        id: Option<&str>,
        assay: Option<Assay>,
        saved: Option<Mixture>,
        drugs: impl Iterator<Item = (&'a str, f64, f64)>,
    ) -> Result<Option<Self>, String> {
        let Some(marker) = id.and_then(Marker::for_cancer) else {
            if assay.is_some() || saved.is_some() {
                return Err("tumour assay requires a matched cancer signature".into());
            }
            return Ok(None);
        };
        if let Some(a) = assay {
            a.check()?;
            if a.marker != marker || saved.is_some_and(|v| v.assay != a) {
                return Err("tumour assay conflicts with tissue or saved primary".into());
            }
        }
        let initial = saved
            .unwrap_or_else(|| Mixture::initial(assay.unwrap_or_else(|| Assay::unknown(marker))));
        initial.check()?;
        if initial.assay.marker != marker {
            return Err("saved tumour belongs to another primary".into());
        }
        let (dose, start) = drugs
            .filter_map(|(drug, v, t)| (drug == marker.treatment()).then_some((v, t)))
            .next()
            .unwrap_or((0., 0.));
        Ok(Some(Self {
            initial,
            origin: initial,
            elapsed_us: 0,
            dose,
            start,
        }))
    }
    pub fn drug(self) -> &'static str {
        self.initial.assay.marker.treatment()
    }
    // Re-read the same analytical trajectory on continuation. Renormalising
    // its eight fractions at each arbitrary read would lose the last bits.
    pub fn state(self, t: f64) -> Mixture {
        if self.elapsed_us == 0 {
            return self.initial.evolve(t, self.dose, self.start);
        }
        self.origin.evolve(self.course_days(t), self.dose, self.start)
    }
    pub fn at_checkpoint(self, initial: Mixture, replay_days: f64) -> Self {
        let elapsed_us = self.elapsed_us.saturating_sub((replay_days * US_PER_DAY).round() as u64);
        Self { initial, elapsed_us, ..self }
    }
    pub(crate) fn continuing(self, saved: &SelectionAnchor) -> Self {
        Self { origin: saved.origin, elapsed_us: saved.elapsed_us, ..self }
    }
    // Translate once against the retained course origin. A fork starts from
    // the observed mixture and never applies selection to the preceding time.
    pub(crate) fn on_host_clock(mut self, entry: f64) -> Self {
        let origin = (entry * US_PER_DAY).round() - self.elapsed_us as f64;
        if origin > 0. && self.start > 0. && self.dose > 0. {
            let delay = ((self.start * US_PER_DAY).round() - origin) / US_PER_DAY;
            self.start = delay.max(0.);
            if delay <= 0. {
                self.origin.ramp_remaining = (delay / 4.).exp();
                if self.elapsed_us == 0 {
                    self.initial = self.origin;
                }
            }
        }
        self
    }
    pub(crate) fn course_days(self, t: f64) -> f64 {
        (self.elapsed_us as f64 + (t * US_PER_DAY).round()) / US_PER_DAY
    }
    pub(crate) fn projection_origin(self) -> Option<Mixture> {
        (self.elapsed_us != 0).then_some(self.origin)
    }
    pub(crate) fn anchor(self, dt_us: u64, context: String) -> SelectionAnchor {
        SelectionAnchor { origin: self.origin, elapsed_us: self.elapsed_us + dt_us, context }
    }
    pub fn continuation_factor(self, id: &str, t: f64) -> f64 {
        if self.start > 0. || self.drug() != id || self.initial.ramp_remaining == 0. {
            return 1.0;
        }
        1. - self.initial.ramp_remaining * (-t / 4.).exp()
    }
    pub fn static_response(self) -> bool {
        self.initial.ramp_remaining == 0.
            && self.initial.assay.marker != Marker::Egfr
            && self.initial.assay.core_delivery == 1.0
            && self.initial.assay.rim_silenced_fraction.is_none()
    }
    pub fn describe(self, t: f64) -> Value {
        let mut end = self.state(t);
        // The pending ramp is restart state, not exposure at the boundary.
        if self.start > 0. && self.course_days(t) <= self.start {
            end.ramp_remaining = 0.;
        }
        let a = end.assay;
        let persisters: f64 = end.weights.iter().skip(1).step_by(2).sum();
        let silent: f64 = end
            .weights
            .iter()
            .enumerate()
            .filter(|(i, _)| i & 2 != 0)
            .map(|(_, v)| v)
            .sum();
        json!({
            "marker":a.marker,"matched_drug":self.drug(),"assay":a,
            "non_silenced_residual_repair":a.repair(),
            "scope":"illustrative selection within sensitive lineage; not tumour-wide prevalence",
            "order":["rim","rim_tolerant","rim_silenced","rim_silenced_tolerant",
                     "core","core_tolerant","core_silenced","core_silenced_tolerant"],
            "initial":self.initial.weights, "fractions":end.weights,
            "silenced_fraction":a.rim_silenced_fraction.map(|_|silent),
            "reversible_persister_fraction":persisters, "cycling_fraction":end.cycling(),
            "core_fraction":end.weights[4..].iter().sum::<f64>(),
            "relative_susceptibility":end.effective(), "delayed_onset_remaining":end.ramp_remaining,
            "evidence":match a.marker {
                Marker::Mgmt=>"15758010 clinical association; 30668814 and 37083881 spatial sampling",
                Marker::Brca1=>"30266954 all-copy ovarian rucaparib; TNBC olaparib transfer unvalidated",
                Marker::Egfr=>"20371346 cell-line chromatin tolerance; osimertinib transfer unvalidated"
            }
        })
    }
    pub fn partition(self, t: f64, n: u64) -> [u64; 8] {
        let mut left = n;
        let mut sum = 0.;
        let state = self.state(t);
        std::array::from_fn(|i| {
            sum += state.weights[i];
            let next = if i == 7 {
                0
            } else {
                n.saturating_sub((sum * n as f64).round() as u64).min(left)
            };
            let v = left - next;
            left = next;
            v
        })
    }
}

/// Replay a partial leap from the preceding day boundary only when the
/// same patient continues the same constant regimen. A changed intervention
/// uses the observed state at the fork and cannot rewrite that partial day.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PendingDay {
    pub anchor: crate::life_checkpoint::SavedCancerState,
    pub mixture: Mixture,
    pub day: u64,
    pub seed: u64,
    pub drugs: Vec<(String, f64)>,
    pub ddr: f64,
    pub smoking: f64,
}

const US_PER_DAY: f64 = 86_400_000_000.;

/// Only for an uninterrupted, time-independent regimen. A fork starts from
/// the saved current composition, never from a hypothetical untreated one.
#[derive(PartialEq, Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct SelectionAnchor {
    origin: Mixture,
    elapsed_us: u64,
    pub context: String,
}

#[derive(PartialEq, Default, Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Memory {
    pub primary: Option<Mixture>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) selection_anchor: Option<SelectionAnchor>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pending: Option<PendingDay>,
    pub ahrr_deficit: f64,
}

impl Memory {
    pub fn validate(&self) -> Result<(), String> {
        if let Some(m) = self.primary {
            m.check()?
        }
        if let Some(a) = &self.selection_anchor {
            a.origin.check()?;
            if a.elapsed_us > 9_007_199_254_740_991
                || self.primary.is_none_or(|m| m.assay != a.origin.assay)
                || a.context.len() != 64 || !a.context.bytes().all(|b| b.is_ascii_hexdigit())
            {
                return Err("invalid regulatory course anchor".into());
            }
        }
        if let Some(p) = &self.pending {
            p.mixture.check()?;
            if self.primary.is_none_or(|m| m.assay != p.mixture.assay)
                || p.anchor.cancer_id != p.mixture.assay.marker.cancer()
                || p.anchor.clones.iter().any(|&n| n > 100_000_000)
                || p.anchor
                    .metastatic_sites
                    .iter()
                    .any(|v| v.colony_cells > 100_000_000)
                || p.anchor.metastatic_sites.len() > 32
            {
                return Err("invalid unfinished tumour day".into());
            }
        }
        if !(0.0..=1.0).contains(&self.ahrr_deficit) {
            return Err("invalid AHRR deficit".into());
        }
        Ok(())
    }
}

/// Leukocyte cg05575921 exposure marker (PMID 36621758). A surrogate, never
/// a second causal smoking hazard. Decline in recovery with age is directional.
/// Absolute methylation or expression is not inferred from pack-years.
pub fn smoking(
    initial: Option<f64>,
    age: f64,
    days: f64,
    pack_years: f64,
    active: bool,
    quit: Option<f64>,
) -> f64 {
    let exposed = if active {
        quit.unwrap_or(days).min(days)
    } else {
        0.
    };
    let x = initial.unwrap_or_else(|| {
        if active {
            1. - (-pack_years / 8.).exp()
        } else {
            0.
        }
    });
    let at_quit = 1. - (1. - x) * (-exposed / (365. * 8.)).exp();
    // Integral of a piecewise constant age-dependent recovery rate.
    let before65 = ((65. - age) * 365.).clamp(exposed, days);
    at_quit
        * (-std::f64::consts::LN_2 / 365. * ((before65 - exposed) / 3. + (days - before65) / 6.))
            .exp()
}

/// Rendering is a consumer. The count sample is a deterministic stratified
/// synopsis, not the number of meshes currently in view. Rendering can show
/// zero of these due to culling, resolution, a hidden layer, or a tiny clone.
pub fn bind_sampling(out: &mut Value, budget: u16) {
    let cancer = &out["stochastic_biology"]["cancer_evolution"];
    let onc = &out["oncology_and_stroma"];
    let seeded = cancer["active"] == true;
    if !seeded && !onc.is_object() {
        return;
    }
    let organ = if seeded {
        let cid = cancer["cancer_id"].as_str().unwrap_or_default();
        crate::research::oncology::tropism_catalog()
            .cancers
            .get(cid)
            .map(|c| c.primary_organ.as_str())
            .or_else(|| onc["organ"].as_str())
    } else {
        onc["organ"].as_str()
    };
    let Some(organ) = organ.map(str::to_owned) else {
        return;
    };
    let total = if seeded {
        cancer["total_cells"].as_u64()
    } else {
        None
    };
    let distant = if seeded {
        cancer["total_viable_metastatic_cells"].as_u64()
    } else {
        None
    };
    let extinct = if seeded {
        cancer["disease_free_extinct"].as_bool()
    } else {
        None
    };
    let last = |v: &Value| v.as_array().and_then(|v| v.last()).and_then(Value::as_f64);
    let mut burden = last(&onc["clonal_relapse"]["total_burden_fraction"]).unwrap_or(0.);
    let mut planned = None;
    let mut counts = Vec::new();
    let mut origin = "continuous_capacity_only";
    if let Some(n) = total {
        origin = "stochastic_biology.cancer_evolution";
        burden = (n as f64 / 10_000_000.).min(1.);
        let take = n.min(u64::from(budget));
        planned = Some(take);
        let mut running = 0_u64;
        let mut placed = 0;
        for clone in cancer["clones"].as_array().into_iter().flatten() {
            running += clone["cells"].as_u64().unwrap_or(0);
            let next = if n == 0 {
                0
            } else {
                ((running as u128 * take as u128 + n as u128 / 2) / n as u128) as u64
            };
            counts.push(json!({"clone":clone["id"],"cells":clone["cells"],"sample":next-placed}));
            placed = next;
        }
        let resistant = cancer["resistant_fraction"].clone();
        let flux = cancer["episode_ledger"]["last_ctc_shedding_index"]
            .as_f64()
            .unwrap_or(0.);
        let sites = out["stochastic_biology"]["metastatic_seeding"]["sites"]
            .as_array()
            .map(|a| {
                a.iter()
                    .filter_map(|site| {
                        Some((
                            site["organ_id"].as_str()?.to_owned(),
                            site["colony_cells"].as_u64()?,
                        ))
                    })
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        let tiles = &mut out["organ_tile_remodeling"];
        if let Some(tile) = tiles.get_mut(&organ) {
            tile["micro_colony_burden"] = json!(burden);
            tile["resistant_fraction"] = resistant;
        }
        for (target, n) in sites {
            if target != organ {
                if let Some(tile) = tiles.get_mut(&target) {
                    tile["micro_colony_burden"] = json!((n as f64 / 2_000_000.).min(1.));
                }
            }
        }
        if let Some(routes) = out["vascular_cell_transport"].as_array_mut() {
            routes.retain_mut(|route| {
                if route["cell_type"] != "ctc" || route["source_organ"] != organ {
                    return true;
                }
                let weight = route["arrest_probability"].as_f64().unwrap_or(0.);
                route["flux_intensity"] = json!((flux * weight).clamp(0., 1.));
                flux * weight > 1e-4
            });
        }
    }
    let tile = &out["organ_tile_remodeling"][&organ];
    out["tumour_sampling"] = json!({
        "source":origin,"organ":organ,"primary_cells":total,"viable_distant_cells":distant,
        "capacity_fraction":burden,"disease_free_extinct":extinct,
        "sample_size":planned,"sample_by_clone":counts,
        "sample_fraction":total.filter(|n|*n>0).map(|n| planned.unwrap() as f64/n as f64),
        "cd8_infiltration_01":tile["t_cell_infiltration"],"cd8_population_cells":Value::Null,
        "drawn_counts":Value::Null,
        "viewer_count_source":"tissue_remodeling_state.counts: colony_cells, cd8_outer, cd8_inner, immune_synapses",
        "zero_markers_imply_eradication":false,
        "scope":"Stratified primary model sample. Visible glyphs are view-dependent. CD8 is an index."
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    fn mixture(marker: Marker) -> Mixture {
        Mixture::initial(Assay::unknown(marker))
    }
    #[test]
    fn zero_time_identity_even_after_a_new_prescription() {
        for marker in [Marker::Mgmt, Marker::Brca1, Marker::Egfr] {
            let saved = mixture(marker).evolve(12.5, 1., 0.);
            for (dose, start) in [(0., 0.), (1., 0.), (1., 15.)] {
                assert_eq!(saved.evolve(0., dose, start), saved);
            }
        }
    }

    #[test]
    fn continuous_equals_split_and_holiday_preserves_the_nest() {
        for marker in [Marker::Mgmt, Marker::Brca1, Marker::Egfr] {
            let init = mixture(marker);
            let once = init.evolve(365., 1., 0.);
            let split = init.evolve(180.4, 1., 0.).evolve(184.6, 1., 0.);
            for (a, b) in once.weights.iter().zip(split.weights) {
                assert!((a - b).abs() < 1e-12);
            }
            let holiday = once.evolve(70., 0., 0.);
            for j in (0..8).step_by(2) {
                assert!(
                    (holiday.weights[j] + holiday.weights[j + 1]
                        - once.weights[j]
                        - once.weights[j + 1])
                        .abs()
                        < 1e-12
                );
            }
            if marker == Marker::Egfr {
                assert!(holiday.weights[1] < once.weights[1]);
            }
        }
    }
    #[test]
    fn tissue_restriction_and_missingness() {
        let mut a = Assay::unknown(Marker::Mgmt);
        assert!(a.repair().is_none());
        a.rim_silenced_fraction = Some(0.7);
        assert!(a.check().is_err());
        assert!(Course::new(Some("cancer_luad"), Some(a), None, std::iter::empty()).is_err());
        assert!(Course::new(None, Some(a), None, std::iter::empty()).is_err());
    }
}
