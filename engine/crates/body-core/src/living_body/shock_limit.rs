//! Reporting boundary only. A long protocol plus a severe endpoint does
//! not establish how long the endpoint signs have been present.
use crate::conservation_bus::active::{Outcome, Saved};
use serde_json::{json, Value};

// acute_clinical::immune_sepsis_and_marrow reports a 72 h projection.
// Reuse that window as a conservative extrapolation flag, not a validated
// viability cutoff. The endpoint triad is the existing Stage 3 shock check
// in tools/test_r2_stage3_all4loops.mjs (MAP, lactate and filtration).
const WINDOW_H: u64 = 72;
const HOUR_US: u64 = 3_600_000_000;

pub(super) fn assess(bus: &Outcome, saved: &Saved) -> Option<Value> {
    let v = &bus.snapshot.derived;
    if bus.duct_only
        || bus.acid_only
        || bus.snapshot.time_h <= WINDOW_H as f64
        || !(v.map_mmhg < 65.0 && v.lactate_mmol_l > 4.0 && v.gfr_ml_min < 45.0)
    {
        return None;
    }

    let span = saved.observation_span_us(bus.sepsis)?;
    (span > WINDOW_H * HOUR_US).then(|| json!({
        "status": "out_of_model_limits",
        "scope": "non_clinical",
        "reason": "prolonged_severe_shock",
        "protocol_hours": span as f64 / HOUR_US as f64,
        "acute_window_hours": WINDOW_H,
        "interpretation": "Severe shock pattern at the endpoint of a prolonged protocol. This extrapolation cannot establish shock duration or survival."
    }))
}
