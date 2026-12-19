//! Delay conversion of output-only data until the actual consumer is
//! known. Fields are emitted in the same order as serde_json::Map. Keep
//! a single typed source for native consumers and the streaming encoder.
use super::*;
pub(super) mod compact;

#[derive(Serialize)]
#[serde(untagged)]
pub(super) enum Section {
    Arteries(crate::arterial_flow::Report),
    Physiology(pk_barrier::ClinicalReport),
    Capacities(pk_barrier::Capacities),
    Ecg(crate::ecg_synthesis::Waveform),
    Brain(Box<brain_neuro::Report>),
    Heart(crate::cardiovascular::Report),
    Excretion(excretion::Report),
    Liver(liver_lobule::Report),
    Nephron(crate::nephron_segments::Report),
    Tiles(BTreeMap<String, Tile>),
    Lipid(Box<lipoprotein_tg::Report>),
    Microbiome(microbiome_exchange::Report),
    Systemic(systemic_homeostasis_t2::HostReport),
    Evidence(Evidence),
}

#[derive(Default)]
pub(super) struct Fields(Option<Vec<(&'static str, Section)>>);

impl Fields {
    pub fn direct() -> Self {
        Self(Some(Vec::with_capacity(14)))
    }

    pub fn clear(&mut self) {
        if let Some(items) = &mut self.0 {
            items.clear();
        }
    }
    pub fn add(&mut self, body: &mut Value, key: &'static str, field: Section) {
        if let Some(items) = &mut self.0 {
            items.push((key, field));
        } else {
            body[key] = serde_json::to_value(field).expect("typed living-body section");
        }
    }

    pub fn add_tiles(&mut self, body: &mut Value, tiles: BTreeMap<String, Tile>) {
        // bind_sampling reads the primary tile and rewrites seeded sites.
        // Keep these inputs mutable until its edits are complete.
        if body["oncology_and_stroma"].is_object()
            || body["stochastic_biology"]["cancer_evolution"]["active"] == true
        {
            body["organ_tile_remodeling"] = serde_json::to_value(tiles).expect("organ tiles");
        } else {
            self.add(body, "organ_tile_remodeling", Section::Tiles(tiles));
        }
    }

    pub fn encode(&mut self, body: &Value) -> Result<String, String> {
        let Some(items) = self.0.as_mut() else {
            return compact::to_string(body);
        };
        // Sort references, not the multi-kilobyte report payloads.
        let mut order: Vec<_> = items.iter().collect();
        order.sort_unstable_by_key(|x| x.0);
        compact::response(body.as_object().ok_or("invalid step response")?, &order)
    }
}

#[derive(Serialize)]
pub(super) struct Evidence {
    acute_clinical: &'static [&'static str],
    autonomic: &'static [&'static str],
    biliary_and_hepatic_detox: &'static [&'static str],
    bone_mineral: &'static [&'static str],
    brain_neuro: &'static [&'static str],
    brain_stroke: &'static [&'static str],
    cascades_and_vessels: &'static [&'static str],
    coagulation: &'static [&'static str],
    ddi_polypharmacy: &'static [&'static str],
    endocrine_axes: &'static [&'static str],
    excretion: &'static [&'static str],
    gi_transit: &'static [&'static str],
    gut_liver_axis: &'static [&'static str],
    heart_mi: &'static [&'static str],
    humoral_immune: &'static [&'static str],
    iron_heme: &'static [&'static str],
    kidney: &'static [&'static str],
    liver: &'static [&'static str],
    lungs: &'static [&'static str],
    lymphatics: &'static [&'static str],
    pgx_prodrug_warfarin: &'static [&'static str],
    pk_barrier: &'static [&'static str],
    systemic_clinical: &'static [&'static str],
    systemic_homeostasis_t2: &'static [&'static str],
    tissue_microenv: &'static [&'static str],
    trauma_biomechanics: &'static [&'static str],
}
pub(super) fn evidence() -> Evidence {
    Evidence {
        acute_clinical: &acute_clinical::ACUTE_CLINICAL_PMIDS,
        autonomic: &autonomic::AUTONOMIC_PMIDS,
        biliary_and_hepatic_detox: &biliary_and_hepatic_detox::BILIARY_HEPATIC_PMIDS,
        bone_mineral: &bone_mineral::BONE_MINERAL_PMIDS,
        brain_neuro: &brain_neuro::NEURO_PMIDS,
        brain_stroke: &STROKE_PMIDS,
        cascades_and_vessels: &CASCADE_PMIDS,
        coagulation: &coagulation::COAGULATION_PMIDS,
        ddi_polypharmacy: &pk_barrier::DDI_PMIDS,
        endocrine_axes: &endocrine_axes::ENDOCRINE_PMIDS,
        excretion: &excretion::EXCRETION_PMIDS,
        gi_transit: &gi_transit::GI_TRANSIT_PMIDS,
        gut_liver_axis: &GUT_LIVER_PMIDS,
        heart_mi: &HEART_MI_PMIDS,
        humoral_immune: &humoral_immune::HUMORAL_IMMUNE_PMIDS,
        iron_heme: &iron_heme::IRON_HEME_PMIDS,
        kidney: &KIDNEY_PMIDS,
        liver: &LIVER_PMIDS,
        lungs: &LUNG_PMIDS,
        lymphatics: &lymphatics::LYMPHATICS_PMIDS,
        pgx_prodrug_warfarin: &pk_barrier::PGX_PRODRUG_WARFARIN_PMIDS,
        pk_barrier: &pk_barrier::PK_BARRIER_PMIDS,
        systemic_clinical: &systemic_clinical::SYSTEMIC_CLINICAL_PMIDS,
        systemic_homeostasis_t2: &systemic_homeostasis_t2::SYSTEMIC_HOMEOSTASIS_T2_PMIDS,
        tissue_microenv: &tme::TME_PMIDS,
        trauma_biomechanics: &trauma_biomech::TRAUMA_BIOMECH_PMIDS,
    }
}

// Tile field names are literals. Retain their borrowed keys for the common
// read-only path. Late overlays (injury, ageing, etc.) may still edit a
// tile as a normal JSON object without changing the serialization order.
pub(super) enum Tile {
    Flat(Vec<(&'static str, Value)>),
    Dynamic(Value),
}
impl Tile {
    pub(super) fn flat(mut fields: Vec<(&'static str, Value)>) -> Self {
        fields.sort_unstable_by_key(|pair| pair.0);
        debug_assert!(fields.windows(2).all(|w| w[0].0 < w[1].0));
        Self::Flat(fields)
    }

    pub(super) fn materialize(&mut self) -> &mut Value {
        if let Self::Flat(fields) = self {
            let object = std::mem::take(fields)
                .into_iter()
                .map(|(k, v)| (k.to_owned(), v))
                .collect();
            *self = Self::Dynamic(Value::Object(object));
        }
        let Self::Dynamic(value) = self else {
            unreachable!()
        };
        value
    }

    pub(super) fn as_object_mut(&mut self) -> Option<&mut serde_json::Map<String, Value>> {
        self.materialize().as_object_mut()
    }
}
impl Serialize for Tile {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        match self {
            Self::Flat(fields) => s.collect_map(fields.iter().map(|(k, v)| (*k, v))),
            Self::Dynamic(value) => value.serialize(s),
        }
    }
}
macro_rules! tile {
    ({$($key:literal : $value:expr),* $(,)?}) => {
        wire::Tile::flat(vec![$(($key, serde_json::json!($value))),*])
    }
}
pub(super) use tile;

#[cfg(test)]
mod speed_tests;
