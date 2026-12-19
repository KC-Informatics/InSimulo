//! Whole-body tissue homeostasis in pure Rust: keratinocyte conveyor, hair and nail growth, immune wound repair and the
//! cell-turnover census. A line-for-line port of `sim/homeostasis/{epidermis,appendages,repair,census}.py` plus the
//! request handling of `engine/homeostasis_api.py`, reading the static route `turnover_kinetics.json`, so the viewer
//! needs no Python (or SciPy) to run any of it. Integration is the same fixed-step RK4 in the same operation order, so
//! results match Python to the last printed digit.
use crate::molecular::{pyround, Molecular};
use serde_json::{json, Map, Value};
use std::collections::BTreeMap;

pub const SUBJECTS: [&str; 2] = ["male_ref", "female_ref"];
pub const HAIR_REGIONS: [&str; 4] = ["scalp", "eyebrow", "beard", "body"];
pub const NAIL_REGIONS: [&str; 2] = ["fingernail", "toenail"];
const ALL_REGIONS: [&str; 6] = ["scalp", "eyebrow", "beard", "body", "fingernail", "toenail"];
const DAYS_PER_MONTH: f64 = 30.4375;
const SECONDS_PER_DAY: f64 = 86400.0;

/// Gene-fold request map (keys already upper-case, like `_genes()` in the Python API).
pub type Genes = BTreeMap<String, f64>;

pub struct Homeostasis {
    k: Value,
}

fn at<'a>(v: &'a Value, path: &[&str]) -> Result<&'a Value, String> {
    let mut cur = v;
    for p in path {
        cur = cur.get(*p).ok_or_else(|| format!("turnover_kinetics.json lacks {}", path.join(".")))?;
    }
    Ok(cur)
}

/// `float(node["value"])` (or the node itself when it is a bare number).
fn val(v: &Value, path: &[&str]) -> Result<f64, String> {
    let n = at(v, path)?;
    n.get("value").unwrap_or(n).as_f64().ok_or_else(|| format!("turnover_kinetics.json: {} is not a number", path.join(".")))
}

fn py_f(x: f64) -> String {
    format!("{:?}", x)
}

fn finite_in(name: &str, x: f64, lo: f64, hi: f64) -> Result<f64, String> {
    if !x.is_finite() || x < lo || x > hi {
        return Err(format!("{name} must be finite in [{}, {}], got {}", py_f(lo), py_f(hi), py_f(x)));
    }
    Ok(x)
}

fn gene_map_value(g: &Genes) -> Value {
    let mut m = Map::new();
    for (k, v) in g {
        m.insert(k.clone(), json!(v));
    }
    Value::Object(m)
}

impl Homeostasis {
    pub fn from_json(kinetics: &str) -> Result<Self, String> {
        let k: Value = serde_json::from_str(kinetics).map_err(|e| format!("turnover_kinetics.json: {e}"))?;
        let h = Homeostasis { k };
        // fail at load rather than on first use
        h.epidermis_constants()?;
        for r in HAIR_REGIONS {
            val(&h.k, &["appendages", "hair", r, "anagen_days"])?;
        }
        for r in NAIL_REGIONS {
            val(&h.k, &["appendages", "nails", r, "growth_rate_mm_per_month"])?;
        }
        h.wound_rates()?;
        at(&h.k, &["whole_body_census", "lineages"])?;
        Ok(h)
    }

    // ----------------------------------------------------------------------------------------------------------
    // epidermis.py
    // ----------------------------------------------------------------------------------------------------------

    fn epidermis_constants(&self) -> Result<Epi, String> {
        let k = &self.k;
        let c0 = val(k, &["epidermis", "corneocyte_density_per_mm2"])?;
        let tau_c = val(k, &["epidermis", "stratum_corneum_transit_days"])?;
        let tau_s = val(k, &["epidermis", "stratum_spinosum_transit_days"])?;
        let tau_g = val(k, &["epidermis", "stratum_granulosum_transit_days"])?;
        let tc_days = val(k, &["epidermis", "basal_cell_cycle_hours"])? / 24.0;
        let gf = val(k, &["epidermis", "basal_growth_fraction"])?;
        let j0 = c0 / tau_c;
        let tau_b = tc_days / gf;
        Ok(Epi {
            b0: j0 * tau_b,
            s0: j0 * tau_s,
            g0: j0 * tau_g,
            c0,
            j0,
            tau_b,
            tau_s,
            tau_g,
            tau_c,
            th: [
                val(k, &["epidermis", "thickness_um", "basal"])?,
                val(k, &["epidermis", "thickness_um", "spinosum"])?,
                val(k, &["epidermis", "thickness_um", "granulosum"])?,
                val(k, &["epidermis", "thickness_um", "corneum"])?,
            ],
            alpha_b: val(k, &["epidermis", "homeostatic_feedback_basal_gain"])?,
            alpha_c: val(k, &["epidermis", "homeostatic_feedback_barrier_gain"])?,
        })
    }

    fn depth_age_profile(&self, e: &Epi, r: [f64; 4]) -> Value {
        let (t_b, t_s, t_g, t_c) = (e.th[0] * r[0], e.th[1] * r[1], e.th[2] * r[2], e.th[3] * r[3]);
        let total = t_b + t_s + t_g + t_c;
        let a1 = e.tau_b;
        let a2 = a1 + e.tau_s;
        let a3 = a2 + e.tau_g;
        let a4 = a3 + e.tau_c;
        json!([
            {"layer": "basement_membrane", "age_days": pyround(0.0, 2), "depth_from_surface_um": pyround(total, 2)},
            {"layer": "stratum_basale_top", "age_days": pyround(a1, 2), "depth_from_surface_um": pyround(total - t_b, 2)},
            {"layer": "stratum_spinosum_top", "age_days": pyround(a2, 2), "depth_from_surface_um": pyround(t_g + t_c, 2)},
            {"layer": "stratum_granulosum_top", "age_days": pyround(a3, 2), "depth_from_surface_um": pyround(t_c, 2)},
            {"layer": "stratum_corneum_surface", "age_days": pyround(a4, 2), "depth_from_surface_um": 0.0},
        ])
    }

    pub fn simulate_epidermis(&self, days: f64, barrier_loss: f64, basal_loss: f64, genes: Option<&Genes>, dt_days: f64) -> Result<Value, String> {
        if !days.is_finite() || days <= 0.0 {
            return Err(format!("days must be finite and > 0, got {}", py_f(days)));
        }
        if days > 3650.0 {
            return Err(format!("days must be <= 3650, got {}", py_f(days)));
        }
        if !barrier_loss.is_finite() || barrier_loss < 0.0 {
            return Err(format!("barrier_loss must be finite and >= 0, got {}", py_f(barrier_loss)));
        }
        if barrier_loss > 1.0 {
            return Err(format!("barrier_loss must be in [0, 1], got {}", py_f(barrier_loss)));
        }
        if !basal_loss.is_finite() || basal_loss < 0.0 {
            return Err(format!("basal_loss must be finite and >= 0, got {}", py_f(basal_loss)));
        }
        if basal_loss > 0.9 {
            return Err(format!("basal_loss must be in [0, 0.9], got {}", py_f(basal_loss)));
        }
        if !dt_days.is_finite() || dt_days <= 0.0 {
            return Err(format!("dt_days must be finite and > 0, got {}", py_f(dt_days)));
        }
        let sample_points: usize = 121;
        let e = self.epidermis_constants()?;
        let (mit_mult, apop_rate) = gene_epidermal_factors(genes)?;
        let (kb, ks, kg, kc) = (1.0 / e.tau_b, 1.0 / e.tau_s, 1.0 / e.tau_g, 1.0 / e.tau_c);
        let th_tot0 = e.th[0] + e.th[1] + e.th[2] + e.th[3];

        let mut y = [
            e.b0 * (1.0 - basal_loss),
            e.s0 * (1.0 - 0.15 * barrier_loss),
            e.g0 * (1.0 - 0.35 * barrier_loss),
            e.c0 * (1.0 - barrier_loss),
            0.0,
            0.0,
            0.0,
        ];
        let init_stock = y[0] + y[1] + y[2] + y[3];

        let deriv = |st: &[f64; 7]| -> [f64; 7] {
            let (b, s, g, c) = (st[0], st[1], st[2], st[3]);
            let fb = (1.0 + e.alpha_b * ((e.b0 - b) / e.b0) + e.alpha_c * ((e.c0 - c) / e.c0)).min(4.5).max(0.05);
            let p_mit = e.j0 * mit_mult * (b / e.b0) * fb;
            let p_apop = apop_rate * b;
            let f_bs = kb * b;
            let f_sg = ks * s;
            let f_gc = kg * g;
            let f_desq = kc * c;
            [p_mit - f_bs - p_apop, f_bs - f_sg, f_sg - f_gc, f_gc - f_desq, p_mit, p_apop, f_desq]
        };

        let n_steps = ((days / dt_days).ceil() as i64).max(1) as usize;
        let h = days / n_steps as f64;
        let stride = (n_steps / (sample_points - 1).max(1)).max(1);

        let mut times = vec![];
        let (mut b_ser, mut s_ser, mut g_ser, mut c_ser, mut thick_ser, mut mit_ser) = (vec![], vec![], vec![], vec![], vec![], vec![]);
        let mut peak_mit = 1.0f64;
        let mut barrier_recovered: Option<f64> = if barrier_loss < 0.05 { Some(0.0) } else { None };

        let mut record = |t: f64, st: &[f64; 7], peak: &mut f64, rec: &mut Option<f64>| {
            let d = deriv(st);
            let m_ratio = d[4] / e.j0;
            if m_ratio > *peak {
                *peak = m_ratio;
            }
            if rec.is_none() && st[3] >= 0.95 * e.c0 {
                *rec = Some(t);
            }
            times.push(pyround(t, 4));
            b_ser.push(pyround(st[0], 2));
            s_ser.push(pyround(st[1], 2));
            g_ser.push(pyround(st[2], 2));
            c_ser.push(pyround(st[3], 2));
            let thick = e.th[0] * (st[0] / e.b0) + e.th[1] * (st[1] / e.s0) + e.th[2] * (st[2] / e.g0) + e.th[3] * (st[3] / e.c0);
            thick_ser.push(pyround(thick, 3));
            mit_ser.push(pyround(m_ratio, 4));
        };

        record(0.0, &y, &mut peak_mit, &mut barrier_recovered);
        for step in 1..=n_steps {
            let k1 = deriv(&y);
            let mut y2 = [0.0; 7];
            for i in 0..7 {
                y2[i] = y[i] + 0.5 * h * k1[i];
            }
            let k2 = deriv(&y2);
            let mut y3 = [0.0; 7];
            for i in 0..7 {
                y3[i] = y[i] + 0.5 * h * k2[i];
            }
            let k3 = deriv(&y3);
            let mut y4 = [0.0; 7];
            for i in 0..7 {
                y4[i] = y[i] + h * k3[i];
            }
            let k4 = deriv(&y4);
            for i in 0..7 {
                y[i] += (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
            let t_now = step as f64 * h;
            let d_now = deriv(&y);
            let m_now = d_now[4] / e.j0;
            if m_now > peak_mit {
                peak_mit = m_now;
            }
            if barrier_recovered.is_none() && y[3] >= 0.95 * e.c0 {
                barrier_recovered = Some(t_now);
            }
            if step % stride == 0 || step == n_steps {
                record(t_now, &y, &mut peak_mit, &mut barrier_recovered);
            }
        }

        let final_stock = y[0] + y[1] + y[2] + y[3];
        let conservation = (final_stock - init_stock) - (y[4] - y[5] - y[6]);
        let ratios = [y[0] / e.b0, y[1] / e.s0, y[2] / e.g0, y[3] / e.c0];
        let final_thickness = e.th[0] * ratios[0] + e.th[1] * ratios[1] + e.th[2] * ratios[2] + e.th[3] * ratios[3];
        let total_turnover = e.tau_b + e.tau_s + e.tau_g + e.tau_c;
        Ok(json!({
            "model": "epidermis_4compartment_conveyor",
            "inputs": {"days": days, "barrier_loss": barrier_loss, "basal_loss": basal_loss,
                       "gene_multipliers": genes.map(gene_map_value).unwrap_or_else(|| json!({}))},
            "steady_state_reference": {
                "basal_cells_mm2": pyround(e.b0, 2), "spinosum_cells_mm2": pyround(e.s0, 2),
                "granulosum_cells_mm2": pyround(e.g0, 2), "corneum_cells_mm2": pyround(e.c0, 2),
                "flux_cells_mm2_day": pyround(e.j0, 3), "stratum_corneum_transit_days": e.tau_c,
                "post_mitotic_transit_days": e.tau_s + e.tau_g + e.tau_c,
                "total_turnover_days": pyround(total_turnover, 2), "thickness_um": th_tot0},
            "summary": {
                "final_basal_cells_mm2": pyround(y[0], 2), "final_spinosum_cells_mm2": pyround(y[1], 2),
                "final_granulosum_cells_mm2": pyround(y[2], 2), "final_corneum_cells_mm2": pyround(y[3], 2),
                "final_thickness_um": pyround(final_thickness, 3),
                // Stratum-corneum stock ratio relative to basal steady-state c0 (`y[3] / c0`); intentionally
                // unbounded above 1.0 under hyperproliferative oncogene forcing (e.g. KRAS/MYC/EGFR + TP53=0).
                "barrier_integrity_fraction": pyround(y[3] / e.c0, 4), "peak_mitotic_fold": pyround(peak_mit, 4),
                "barrier_95pct_recovery_day": barrier_recovered.map(|d| pyround(d, 2)),
                "cumulative_cells_born_per_mm2": pyround(y[4], 2),
                "cumulative_cells_apoptosed_per_mm2": pyround(y[5], 2),
                "cumulative_cells_desquamated_per_mm2": pyround(y[6], 2),
                "conservation_residual_cells_mm2": conservation},
            "depth_vs_age": self.depth_age_profile(&e, ratios),
            "series": {"days": times, "basal_cells_mm2": b_ser, "spinosum_cells_mm2": s_ser,
                       "granulosum_cells_mm2": g_ser, "corneum_cells_mm2": c_ser, "thickness_um": thick_ser,
                       "mitotic_fold": mit_ser},
            "sources": ["PMID_14675195", "PMID_6725985", "PMID_4551262"],
        }))
    }

    // ----------------------------------------------------------------------------------------------------------
    // appendages.py
    // ----------------------------------------------------------------------------------------------------------

    // Hair-cycle kinetics (including `beard`) use a shared reference-parameter table rather than
    // sex-specific follicle kinetics; subject-specific androgen/hair dimorphism is not inferred here.
    pub fn simulate_hair(&self, days: f64, region: &str, telogen_shift: f64, sample_points: usize) -> Result<Value, String> {
        let days = validate_days(days)?;
        let reg = region.trim().to_lowercase();
        if !HAIR_REGIONS.contains(&reg.as_str()) {
            return Err(format!("Unknown hair region {:?}; expected one of {}", region, py_tuple(&HAIR_REGIONS)));
        }
        if !telogen_shift.is_finite() || telogen_shift < 0.0 || telogen_shift > 0.6 {
            return Err(format!("telogen_shift must be in [0, 0.6], got {}", py_f(telogen_shift)));
        }
        let dt_days = 0.5;
        let k = &self.k;
        let p = ["appendages", "hair", reg.as_str()];
        let g = |f: &str| val(k, &[p[0], p[1], p[2], f]);
        let (tau_a, tau_k, tau_t) = (g("anagen_days")?, g("catagen_days")?, g("telogen_days")?);
        let rate = g("growth_rate_mm_per_day")?;
        let n_foll_f = g("follicle_count_total")?;
        let n_foll = n_foll_f.trunc();
        let density = g("density_per_cm2")?;

        let tau_tot = tau_a + tau_k + tau_t;
        let (a_eq, k_eq, t_eq) = (tau_a / tau_tot, tau_k / tau_tot, tau_t / tau_tot);
        let moved = a_eq * telogen_shift;
        let a0 = a_eq - moved;
        let (ka, kk, kt) = (1.0 / tau_a, 1.0 / tau_k, 1.0 / tau_t);
        let deriv = |st: &[f64; 5]| -> [f64; 5] {
            let (aa, kks, tt) = (st[0], st[1], st[2]);
            [kt * tt - ka * aa, ka * aa - kk * kks, kk * kks - kt * tt, rate, n_foll * kt * tt]
        };
        let mut y = [a0, k_eq, t_eq + moved, 0.0, 0.0];
        let n_steps = ((days / dt_days).ceil() as i64).max(1) as usize;
        let h = days / n_steps as f64;
        let stride = (n_steps / (sample_points.saturating_sub(1)).max(1)).max(1);
        let (mut t_ser, mut a_ser, mut k_ser, mut tel_ser, mut shaft_ser, mut shed_ser) = (vec![], vec![], vec![], vec![], vec![], vec![]);
        let mut max_err = 0.0f64;
        let mut record = |t: f64, st: &[f64; 5], max_err: &mut f64| {
            let err = ((st[0] + st[1] + st[2]) - 1.0).abs();
            if err > *max_err {
                *max_err = err;
            }
            t_ser.push(pyround(t, 3));
            a_ser.push(pyround(st[0], 6));
            k_ser.push(pyround(st[1], 6));
            tel_ser.push(pyround(st[2], 6));
            shaft_ser.push(pyround(st[3], 3));
            shed_ser.push(pyround(n_foll * kt * st[2], 2));
        };
        record(0.0, &y, &mut max_err);
        for step in 1..=n_steps {
            let k1 = deriv(&y);
            let mut s2 = [0.0; 5];
            for i in 0..5 {
                s2[i] = y[i] + 0.5 * h * k1[i];
            }
            let k2 = deriv(&s2);
            let mut s3 = [0.0; 5];
            for i in 0..5 {
                s3[i] = y[i] + 0.5 * h * k2[i];
            }
            let k3 = deriv(&s3);
            let mut s4 = [0.0; 5];
            for i in 0..5 {
                s4[i] = y[i] + h * k3[i];
            }
            let k4 = deriv(&s4);
            for i in 0..5 {
                y[i] += (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
            let err = ((y[0] + y[1] + y[2]) - 1.0).abs();
            if err > max_err {
                max_err = err;
            }
            if step % stride == 0 || step == n_steps {
                record(step as f64 * h, &y, &mut max_err);
            }
        }
        Ok(json!({
            "kind": "hair", "region": reg, "inputs": {"days": days, "telogen_shift": telogen_shift},
            "parameters": {"anagen_days": tau_a, "catagen_days": tau_k, "telogen_days": tau_t,
                           "growth_rate_mm_per_day": rate, "growth_rate_mm_per_month": pyround(rate * DAYS_PER_MONTH, 2),
                           "follicle_count_total": n_foll as i64, "density_per_cm2": density,
                           "max_terminal_length_mm": pyround(rate * tau_a, 1)},
            "steady_state": {"anagen_fraction": pyround(a_eq, 6), "catagen_fraction": pyround(k_eq, 6),
                             "telogen_fraction": pyround(t_eq, 6),
                             "physiological_shed_per_day": pyround(n_foll * kt * t_eq, 2)},
            "summary": {"final_anagen_fraction": pyround(y[0], 6), "final_catagen_fraction": pyround(y[1], 6),
                        "final_telogen_fraction": pyround(y[2], 6), "active_shaft_growth_mm": pyround(y[3], 3),
                        "population_mean_growth_mm": pyround(y[3] * (0.5 * (a0 + y[0])), 3),
                        "cumulative_hairs_shed": pyround(y[4], 1),
                        "final_shed_per_day": pyround(n_foll * kt * y[2], 2), "max_phase_sum_error": max_err},
            "series": {"days": t_ser, "anagen_fraction": a_ser, "catagen_fraction": k_ser, "telogen_fraction": tel_ser,
                       "active_shaft_length_mm": shaft_ser, "shed_per_day": shed_ser},
            "sources": ["PMID_14819882", "PMID_5416680", "PMID_10441606", "PMID_16187948", "PMID_27019510", "PMID_30580453"],
        }))
    }

    pub fn simulate_nail(&self, days: f64, region: &str, age_years: f64, sample_points: usize) -> Result<Value, String> {
        let days = validate_days(days)?;
        let age_years = validate_age(age_years)?;
        let reg = region.trim().to_lowercase();
        if !NAIL_REGIONS.contains(&reg.as_str()) {
            return Err(format!("Unknown nail region {:?}; expected one of {}", region, py_tuple(&NAIL_REGIONS)));
        }
        let k = &self.k;
        let g = |f: &str| val(k, &["appendages", "nails", reg.as_str(), f]);
        let base_mm_mo = g("growth_rate_mm_per_month")?;
        let plate = g("plate_length_mm")?;
        let age_ref = g("age_reference_years")?;
        let age_slope = g("age_slope_per_year")?;
        let age_factor = (1.0 + age_slope * (age_years - age_ref)).min(1.15).max(0.45);
        let rate_mo = base_mm_mo * age_factor;
        let rate_d = rate_mo / DAYS_PER_MONTH;
        let full_days = plate / rate_d;
        let full_months = full_days / DAYS_PER_MONTH;
        let n_pts = sample_points.min(366).max(2);
        let (mut t_ser, mut len_ser, mut repl_ser) = (vec![], vec![], vec![]);
        for i in 0..n_pts {
            let t = days * i as f64 / (n_pts - 1) as f64;
            let grown = rate_d * t;
            t_ser.push(pyround(t, 3));
            len_ser.push(pyround(grown, 3));
            repl_ser.push(pyround(grown / plate, 4));
        }
        let total = rate_d * days;
        Ok(json!({
            "kind": "nail", "region": reg, "inputs": {"days": days, "age_years": age_years},
            "parameters": {"baseline_mm_per_month": base_mm_mo, "age_factor": pyround(age_factor, 4),
                           "growth_rate_mm_per_month": pyround(rate_mo, 3), "growth_rate_mm_per_day": pyround(rate_d, 5),
                           "plate_length_mm": plate, "full_plate_replacement_days": pyround(full_days, 1),
                           "full_plate_replacement_months": pyround(full_months, 2)},
            "summary": {"total_growth_mm": pyround(total, 3), "plate_turnovers_completed": pyround(total / plate, 4),
                        "growth_rate_mm_per_month": pyround(rate_mo, 3), "growth_rate_mm_per_day": pyround(rate_d, 5),
                        "full_plate_replacement_months": pyround(full_months, 2)},
            "series": {"days": t_ser, "cumulative_growth_mm": len_ser, "plate_turnovers": repl_ser},
            "sources": ["PMID_19744178", "PMID_7352807"],
        }))
    }

    pub fn simulate_appendages(&self, days: f64, region: &str, age_years: f64, telogen_shift: f64) -> Result<Value, String> {
        let reg = region.trim().to_lowercase();
        if reg == "all" {
            let mut hair = Map::new();
            for r in HAIR_REGIONS {
                hair.insert(r.into(), self.simulate_hair(days, r, telogen_shift, 61)?);
            }
            let mut nails = Map::new();
            for r in NAIL_REGIONS {
                nails.insert(r.into(), self.simulate_nail(days, r, age_years, 61)?);
            }
            return Ok(json!({"kind": "all_appendages",
                             "inputs": {"days": validate_days(days)?, "age_years": validate_age(age_years)?, "telogen_shift": telogen_shift},
                             "hair": hair, "nails": nails}));
        }
        if HAIR_REGIONS.contains(&reg.as_str()) {
            return self.simulate_hair(days, &reg, telogen_shift, 121);
        }
        if NAIL_REGIONS.contains(&reg.as_str()) {
            return self.simulate_nail(days, &reg, age_years, 121);
        }
        Err(format!("Unknown appendage region {:?}; expected one of {} or 'all'", region, py_tuple(&ALL_REGIONS)))
    }

    // ----------------------------------------------------------------------------------------------------------
    // repair.py
    // ----------------------------------------------------------------------------------------------------------

    fn wound_rates(&self) -> Result<Rates, String> {
        let r = |n: &str| val(&self.k, &["wound_repair", "rates_per_day", n]);
        Ok(Rates {
            fibrin_decay: r("fibrin_decay")?,
            debris_clear_neutrophil: r("debris_clear_neutrophil")?,
            debris_clear_m1: r("debris_clear_m1")?,
            neutrophil_recruit: r("neutrophil_recruit")?,
            neutrophil_apoptosis: r("neutrophil_apoptosis")?,
            m1_to_m2_switch: r("m1_to_m2_switch")?,
            m1_recruit: r("m1_recruit")?,
            m1_decay: r("m1_decay")?,
            m2_decay: r("m2_decay")?,
            cytokine_prod_n: r("cytokine_prod_n")?,
            cytokine_prod_m1: r("cytokine_prod_m1")?,
            cytokine_decay: r("cytokine_decay")?,
            fibroblast_recruit: r("fibroblast_recruit")?,
            fibroblast_decay: r("fibroblast_decay")?,
            reepith_rate: r("reepith_rate")?,
            ecm_basal_turnover: r("ecm_basal_turnover")?,
            ecm_mmp_degradation: r("ecm_mmp_degradation")?,
            ecm_deposit_rate: r("ecm_deposit_rate")?,
            age_slowdown_per_year: r("age_slowdown_per_year")?,
        })
    }

    #[allow(clippy::too_many_arguments)]
    pub fn simulate_wound_repair(
        &self,
        wound_mm: f64,
        age_years: f64,
        inflammation_factor: f64,
        days: f64,
        uv_barrier_loss: f64,
        genes: Option<&Genes>,
        dt_days: f64,
    ) -> Result<Value, String> {
        let wound_mm = finite_in("wound_mm", wound_mm, 0.0, 50.0)?;
        let age_years = finite_in("age_years", age_years, 18.0, 110.0)?;
        let infl = finite_in("inflammation_factor", inflammation_factor, 0.2, 10.0)?;
        let days = finite_in("days", days, 0.5, 365.0)?;
        let uv = finite_in("uv_barrier_loss", uv_barrier_loss, 0.0, 1.0)?;
        let dt_days = finite_in("dt_days", dt_days, 1e-4, 0.25)?;
        let sample_points: usize = 121;
        let r = self.wound_rates()?;
        let ref_mm = val(&self.k, &["wound_repair", "reference_wound_mm"])?;
        let (fib_mult, epi_mult) = gene_repair_factors(genes)?;
        let age_scale = 1.0 / (1.0 + r.age_slowdown_per_year * (age_years - 30.0).max(0.0));

        // Macroscopic exposed-bed normalization: any `wound_mm > 0.0` initializes epithelial coverage
        // normalized to the open wound bed (`epi_init = 0.0`) with a resolved lower geometric floor
        // `size_scale = (wound_mm / ref_mm).max(0.35)` (~1.75 mm for a 5 mm reference wound). Lesions
        // smaller than that floor (e.g. 1e-6 mm) are below the macroscopic mm-scale validity limit.
        let (size_scale, epi_init, ecm_init, debris_init, clot_init);
        if wound_mm > 0.0 {
            size_scale = (wound_mm / ref_mm).max(0.35);
            epi_init = 0.0;
            ecm_init = (1.0 - (0.65 * (wound_mm / ref_mm).powf(0.35)).min(0.85)).max(0.10);
            debris_init = (0.85 * (wound_mm / ref_mm).powf(0.30)).min(2.0);
            clot_init = (1.0 * (wound_mm / ref_mm).powf(0.20)).min(1.5);
        } else if uv > 0.0 {
            size_scale = 0.45;
            epi_init = 1.0 - uv;
            ecm_init = 1.0 - 0.10 * uv;
            debris_init = 0.25 * uv;
            clot_init = 0.0;
        } else {
            size_scale = 1.0;
            epi_init = 1.0;
            ecm_init = 1.0;
            debris_init = 0.0;
            clot_init = 0.0;
        }
        let mut y = [epi_init, ecm_init, debris_init, clot_init, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let ecm_target = 1.0 + (0.35 * (fib_mult - 1.0)).max(0.0);

        let deriv = |st: &[f64; 11]| -> [f64; 11] {
            let (e, m, d, p, n, m1, m2, f, c) = (st[0], st[1], st[2], st[3], st[4], st[5], st[6], st[7], st[8]);
            let dp = -r.fibrin_decay * p * (1.0 + 0.35 * (n + m1));
            let dd = -(r.debris_clear_neutrophil * n + r.debris_clear_m1 * m1) * d;
            let c_sat = c / (1.0 + 0.30 * c);
            let dn = r.neutrophil_recruit * (p + 0.85 * d + 0.18 * infl * c_sat) - r.neutrophil_apoptosis * n;
            let switch_inhibit = 1.0 / (1.0 + 2.2 * d + 0.65 * (infl - 1.0).max(0.0) * (1.0 + c_sat));
            let switch_flux = r.m1_to_m2_switch * age_scale * switch_inhibit * m1 / infl;
            let dm1 = r.m1_recruit * (0.75 * d + 0.35 * p + 0.40 * infl * c_sat) - switch_flux - r.m1_decay * m1;
            let dm2 = switch_flux - r.m2_decay * m2;
            let dc = infl * (r.cytokine_prod_n * n + r.cytokine_prod_m1 * m1 + 0.30 * d) - r.cytokine_decay * (1.0 + 0.50 * m2) * c;
            let ecm_deficit = (ecm_target - m).max(0.0);
            let df = r.fibroblast_recruit * age_scale * fib_mult * (m2 + 0.70 * ecm_deficit * (0.35 + m2)) - r.fibroblast_decay * f;
            let cytokine_drag = 1.0 / (1.0 + 0.85 * (c - 0.40).max(0.0) * infl.max(1.0) + 1.2 * d);
            let drive_e = (0.35 + 1.25 * m2) * epi_mult * age_scale * cytokine_drag / size_scale;
            let de = r.reepith_rate * drive_e * (1.0 - e).max(0.0) * (0.25 + 0.75 * e);
            let basal_deg = r.ecm_basal_turnover * m;
            let basal_syn = r.ecm_basal_turnover * 1.0;
            let mmp_deg = r.ecm_mmp_degradation * c.max(0.0) * infl.max(1.0) * m;
            let fib_syn = r.ecm_deposit_rate * age_scale * fib_mult * f * (ecm_target - m).max(0.0) / size_scale.powf(0.5);
            let dm = (basal_syn + fib_syn) - (basal_deg + mmp_deg);
            [de, dm, dd, dp, dn, dm1, dm2, df, dc, basal_deg + mmp_deg, basal_syn + fib_syn]
        };

        let n_steps = ((days / dt_days).ceil() as i64).max(1) as usize;
        let h = days / n_steps as f64;
        let stride = (n_steps / (sample_points - 1).max(1)).max(1);

        let mut series: [Vec<f64>; 10] = Default::default(); // t, E, M, D, P, N, M1, M2, F, C
        let mut peak_n = 0.0f64;
        let mut peak_n_day: Option<f64> = None;
        let mut peak_m1 = 0.0f64;
        let mut switch_day: Option<f64> = None;
        let mut reepith_day: Option<f64> = if epi_init >= 0.95 { Some(0.0) } else { None };
        let mut collagen_day: Option<f64> = if ecm_init >= 0.90 { Some(0.0) } else { None };
        let mut max_ecm = ecm_init;

        let mut track = |t: f64, st: &[f64; 11]| {
            if st[4] > peak_n && st[4] > 1e-4 {
                peak_n = st[4];
                peak_n_day = Some(t);
            }
            if st[5] > peak_m1 {
                peak_m1 = st[5];
            }
            if switch_day.is_none() && peak_m1 > 0.05 && st[6] >= st[5] && t > 0.5 {
                switch_day = Some(t);
            }
            if reepith_day.is_none() && st[0] >= 0.95 {
                reepith_day = Some(t);
            }
            if collagen_day.is_none() && st[1] >= 0.90 {
                collagen_day = Some(t);
            }
            if st[1] > max_ecm {
                max_ecm = st[1];
            }
        };
        let record = |series: &mut [Vec<f64>; 10], t: f64, st: &[f64; 11]| {
            series[0].push(pyround(t, 3));
            for (i, k) in [0usize, 1, 2, 3, 4, 5, 6, 7, 8].iter().enumerate() {
                series[i + 1].push(pyround(st[*k], 4));
            }
        };
        track(0.0, &y);
        record(&mut series, 0.0, &y);
        for step in 1..=n_steps {
            let k1 = deriv(&y);
            let mut s2 = [0.0; 11];
            for i in 0..11 {
                s2[i] = (y[i] + 0.5 * h * k1[i]).max(0.0);
            }
            let k2 = deriv(&s2);
            let mut s3 = [0.0; 11];
            for i in 0..11 {
                s3[i] = (y[i] + 0.5 * h * k2[i]).max(0.0);
            }
            let k3 = deriv(&s3);
            let mut s4 = [0.0; 11];
            for i in 0..11 {
                s4[i] = (y[i] + h * k3[i]).max(0.0);
            }
            let k4 = deriv(&s4);
            for i in 0..11 {
                y[i] = (y[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])).max(0.0);
            }
            y[0] = y[0].min(1.0);
            let t_now = step as f64 * h;
            track(t_now, &y);
            if step % stride == 0 || step == n_steps {
                record(&mut series, t_now, &y);
            }
        }

        let scar = pyround((max_ecm - 1.0).max(0.0) + 0.25 * (fib_mult - 1.0).max(0.0) * if wound_mm > 0.0 { 1.0 } else { 0.0 }, 4);
        let round_opt = |d: Option<f64>| d.map(|x| pyround(x, 2));
        let [t_s, e_s, m_s, d_s, p_s, n_s, m1_s, m2_s, f_s, c_s] = series;
        Ok(json!({
            "model": "immune_wound_repair_9state",
            "inputs": {"wound_mm": wound_mm, "uv_barrier_loss": uv, "age_years": age_years, "inflammation_factor": infl,
                       "days": days, "gene_multipliers": genes.map(gene_map_value).unwrap_or_else(|| json!({}))},
            "milestones": {"neutrophil_peak_day": round_opt(peak_n_day), "m1_to_m2_switch_day": round_opt(switch_day),
                           "reepithelialization_95pct_day": round_opt(reepith_day), "collagen_90pct_day": round_opt(collagen_day),
                           "healed": y[0] >= 0.95 && y[1] >= 0.85, "scar_fibrosis_index": scar},
            "summary": {"final_epithelium_integrity": pyround(y[0], 4), "final_ecm_integrity": pyround(y[1], 4),
                        "final_debris": pyround(y[2], 4), "final_m1_macrophages": pyround(y[5], 4),
                        "final_m2_macrophages": pyround(y[6], 4), "final_cytokines": pyround(y[8], 4),
                        "cumulative_ecm_degraded": pyround(y[9], 5), "cumulative_ecm_synthesized": pyround(y[10], 5),
                        "ecm_net_balance": pyround(y[10] - y[9], 5), "age_speed_factor": pyround(age_scale, 4)},
            "series": {"days": t_s, "epithelium_integrity": e_s, "ecm_collagen_integrity": m_s, "necrotic_debris": d_s,
                       "fibrin_clot": p_s, "neutrophils": n_s, "m1_macrophages": m1_s, "m2_macrophages": m2_s,
                       "fibroblasts": f_s, "cytokines": c_s},
            "sources": ["PMID_10471461", "PMID_18480812", "PMID_25473038", "PMID_27180275", "PMID_14961191"],
        }))
    }

    // ----------------------------------------------------------------------------------------------------------
    // census.py
    // ----------------------------------------------------------------------------------------------------------

    /// Whole-body turnover ledger. `blood_life_days` is the erythrocyte lifespan of the blood model (baked from
    /// `sim.blood`); `bridge` is the molecular engine whose signed gene graph propagates the gene folds.
    pub fn compute_turnover_census(
        &self,
        subject: &str,
        days: f64,
        genes: Option<&Genes>,
        blood_life_days: Option<f64>,
        bridge: Option<&Molecular>,
    ) -> Result<Value, String> {
        let subj = subject.trim().to_lowercase();
        if !SUBJECTS.contains(&subj.as_str()) {
            return Err(format!("Unknown subject {:?}; expected one of {}", subject, py_tuple(&SUBJECTS)));
        }
        if !days.is_finite() || days <= 0.0 || days > 36500.0 {
            return Err(format!("days must be finite in (0, 36500], got {}", py_f(days)));
        }
        let k = &self.k;
        let subj_cfg = at(k, &["subjects", subj.as_str()])?;
        let census = at(k, &["whole_body_census"])?;
        let (lineage_mults, mol_meta) = propagate_gene_effects(genes, bridge)?;

        let (mut total_pool, mut total_cells, mut total_mass) = (0.0, 0.0, 0.0);
        let (mut blood_cells, mut blood_mass, mut gut_mass) = (0.0, 0.0, 0.0);
        let mut blood_coupled = false;
        let mut out = vec![];
        for item in at(census, &["lineages"])?.as_array().ok_or("lineages is not an array")? {
            let lid = item["id"].as_str().ok_or("lineage id")?;
            let scale_key = item["scale_by"].as_str().ok_or("scale_by")?;
            let ref_scale = item["ref_male_scale"].as_f64().ok_or("ref_male_scale")?;
            let subj_scale = val(subj_cfg, &[scale_key])?;
            let ratio = subj_scale / ref_scale;
            let pool = val(item, &["pool_cells_male_ref"])? * ratio;
            let mut life = val(item, &["lifespan_days"])?;
            if lid == "erythrocytes" {
                match blood_life_days {
                    Some(l) if l.is_finite() && l > 0.0 => {
                        life = l;
                        blood_coupled = true;
                    }
                    _ => blood_coupled = false,
                }
            }
            let cell_mass_g = val(item, &["cell_mass_pg"])? * 1e-12;
            let g_mult = lineage_mults.get(lid).copied().unwrap_or(1.0);
            let cells_day = (pool / life) * g_mult;
            let mass_day = cells_day * cell_mass_g;
            total_pool += pool;
            total_cells += cells_day;
            total_mass += mass_day;
            let category = item["category"].as_str().unwrap_or("");
            if category == "blood" {
                blood_cells += cells_day;
                blood_mass += mass_day;
            }
            if lid == "gut_enterocytes" {
                gut_mass += mass_day;
            }
            out.push(json!({
                "id": lid, "label": item["label"], "category": category, "scale_by": scale_key,
                "scale_ratio_vs_male_ref": pyround(ratio, 4), "pool_cells": pool, "lifespan_days": pyround(life, 2),
                "gene_multiplier": pyround(g_mult, 4), "cells_per_day": cells_day,
                "cells_per_second": cells_day / SECONDS_PER_DAY, "biomass_g_per_day": pyround(mass_day, 4),
                "cumulative_cells_replaced": cells_day * days, "cumulative_biomass_g": pyround(mass_day * days, 3),
                "source": item["lifespan_days"]["source"],
            }));
        }
        let mut coupling = Map::new();
        coupling.insert("blood_erythropoiesis_coupled".into(), json!(blood_coupled));
        if let Value::Object(m) = mol_meta {
            coupling.extend(m);
        }
        Ok(json!({
            "model": "whole_body_cell_turnover_census", "subject": subj, "sex": subj_cfg["sex"],
            "body_mass_kg": val(subj_cfg, &["body_mass_kg"])?, "bsa_m2": val(subj_cfg, &["bsa_m2"])?, "days": days,
            "coupling": coupling,
            "totals": {"tracked_pool_cells": total_pool, "cells_per_day": total_cells,
                       "cells_per_second": total_cells / SECONDS_PER_DAY, "biomass_g_per_day": pyround(total_mass, 3),
                       "cumulative_cells_replaced": total_cells * days, "cumulative_biomass_g": pyround(total_mass * days, 3),
                       "blood_cell_count_share": pyround(blood_cells / total_cells, 4),
                       "blood_plus_gut_mass_share": pyround((blood_mass + gut_mass) / total_mass, 4)},
            "benchmarks_sender_milo_2021": {
                "reference_man_cells_per_day": census["benchmarks_sender_milo_2021"]["cells_per_day_reference_man"]["value"],
                "reference_man_mass_g_per_day": census["benchmarks_sender_milo_2021"]["mass_g_per_day_reference_man"]["value"],
                "source": "PMID_33432173"},
            "lineages": out,
            "sources": ["ICRP_89", "PMID_33432173", "PMID_27541692", "PMID_23801920", "PMID_20410504", "PMID_14134007",
                        "PMID_14675195", "PMID_35649419", "PMID_18454136", "PMID_26073943", "PMID_39569515", "PMID_11126309"],
        }))
    }

    // ----------------------------------------------------------------------------------------------------------
    // homeostasis_api.py
    // ----------------------------------------------------------------------------------------------------------

    pub fn catalog(&self) -> Result<Value, String> {
        Ok(json!({
            "subjects": SUBJECTS,
            "hair_regions": HAIR_REGIONS,
            "nail_regions": NAIL_REGIONS,
            "all_appendage_regions": ALL_REGIONS.iter().chain(["all"].iter()).collect::<Vec<_>>(),
            "defaults": {
                "turnover": {"subject": "male_ref", "days": 30.0},
                "epidermis": {"days": 60.0, "barrier_loss": 0.0},
                "appendages": {"days": 180.0, "region": "scalp", "age_years": 30.0, "telogen_shift": 0.0},
                "wound": {"wound_mm": 5.0, "age_years": 30.0, "inflammation_factor": 1.0, "days": 60.0}},
            "references": at(&self.k, &["meta", "references"])?.clone(),
        }))
    }

    /// `dispatch(action, obj)` of the Python API (without `elapsed_ms`, which the caller times).
    pub fn dispatch(&self, action: &str, obj: &Value, blood_life_days: Option<f64>, bridge: Option<&Molecular>) -> Result<Value, String> {
        let Some(map) = obj.as_object() else { return Err("body must be a JSON object".into()) };
        match action {
            "turnover" => {
                let subj = py_str(map.get("subject"), "male_ref").trim().to_lowercase();
                if !SUBJECTS.contains(&subj.as_str()) {
                    return Err(format!("subject must be one of {}", py_tuple(&SUBJECTS)));
                }
                let days = num(map, "days", 1.0, 1e-3, 36500.0)?;
                let genes = genes_of(map)?;
                self.compute_turnover_census(&subj, days, genes.as_ref(), blood_life_days, bridge)
            }
            "epidermis" => {
                let days = num(map, "days", 60.0, 0.5, 3650.0)?;
                let barrier = num(map, "barrier_loss", 0.0, 0.0, 1.0)?;
                let basal = num(map, "basal_loss", 0.0, 0.0, 0.9)?;
                self.simulate_epidermis(days, barrier, basal, genes_of(map)?.as_ref(), 0.1)
            }
            "appendages" => {
                let days = num(map, "days", 180.0, 0.5, 3650.0)?;
                let region = py_str(map.get("region"), "scalp").trim().to_lowercase();
                if region != "all" && !ALL_REGIONS.contains(&region.as_str()) {
                    let list: Vec<String> = ALL_REGIONS.iter().map(|r| format!("'{r}'")).chain(["'all'".to_string()]).collect();
                    return Err(format!("region must be one of [{}]", list.join(", ")));
                }
                let age = num(map, "age_years", 30.0, 18.0, 110.0)?;
                let shift = num(map, "telogen_shift", 0.0, 0.0, 0.6)?;
                self.simulate_appendages(days, &region, age, shift)
            }
            "wound" => {
                let wound = num(map, "wound_mm", 5.0, 0.0, 50.0)?;
                let age = num(map, "age_years", 30.0, 18.0, 110.0)?;
                let infl = num(map, "inflammation_factor", 1.0, 0.2, 10.0)?;
                let days = num(map, "days", 60.0, 0.5, 365.0)?;
                let uv = num(map, "uv_barrier_loss", 0.0, 0.0, 1.0)?;
                self.simulate_wound_repair(wound, age, infl, days, uv, genes_of(map)?.as_ref(), 0.05)
            }
            other => Err(format!("unknown homeostasis action '{other}'")),
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// helpers
// ---------------------------------------------------------------------------------------------------------------

struct Epi {
    b0: f64,
    s0: f64,
    g0: f64,
    c0: f64,
    j0: f64,
    tau_b: f64,
    tau_s: f64,
    tau_g: f64,
    tau_c: f64,
    th: [f64; 4],
    alpha_b: f64,
    alpha_c: f64,
}

struct Rates {
    fibrin_decay: f64,
    debris_clear_neutrophil: f64,
    debris_clear_m1: f64,
    neutrophil_recruit: f64,
    neutrophil_apoptosis: f64,
    m1_to_m2_switch: f64,
    m1_recruit: f64,
    m1_decay: f64,
    m2_decay: f64,
    cytokine_prod_n: f64,
    cytokine_prod_m1: f64,
    cytokine_decay: f64,
    fibroblast_recruit: f64,
    fibroblast_decay: f64,
    reepith_rate: f64,
    ecm_basal_turnover: f64,
    ecm_mmp_degradation: f64,
    ecm_deposit_rate: f64,
    age_slowdown_per_year: f64,
}

fn py_tuple(items: &[&str]) -> String {
    let inner: Vec<String> = items.iter().map(|s| format!("'{s}'")).collect();
    if inner.len() == 1 { format!("({},)", inner[0]) } else { format!("({})", inner.join(", ")) }
}

/// `str(obj.get(key, default))` for the string-valued request fields.
fn py_str(v: Option<&Value>, default: &str) -> String {
    match v {
        None => default.to_string(),
        Some(Value::String(s)) => s.clone(),
        Some(Value::Bool(b)) => if *b { "True".into() } else { "False".into() },
        Some(Value::Null) => "None".into(),
        Some(other) => other.to_string(),
    }
}

fn validate_days(days: f64) -> Result<f64, String> {
    if !days.is_finite() || days <= 0.0 || days > 3650.0 {
        return Err(format!("days must be finite in (0, 3650], got {}", py_f(days)));
    }
    Ok(days)
}

fn validate_age(age: f64) -> Result<f64, String> {
    if !age.is_finite() || age < 18.0 || age > 110.0 {
        return Err(format!("age_years must be in [18, 110], got {}", py_f(age)));
    }
    Ok(age)
}

/// `_num` of the API: the field must be a JSON number inside [lo, hi].
fn num(obj: &Map<String, Value>, key: &str, default: f64, lo: f64, hi: f64) -> Result<f64, String> {
    let x = match obj.get(key) {
        None => default,
        Some(Value::Number(n)) => n.as_f64().unwrap_or(f64::NAN),
        Some(_) => return Err(format!("{key} must be a number")),
    };
    if !x.is_finite() || x < lo || x > hi {
        return Err(format!("{key} must be finite in [{}, {}]", py_f(lo), py_f(hi)));
    }
    Ok(x)
}

/// `_genes` of the API.
fn genes_of(obj: &Map<String, Value>) -> Result<Option<Genes>, String> {
    let Some(raw) = obj.get("gene_multipliers") else { return Ok(None) };
    if raw.is_null() {
        return Ok(None);
    }
    let Some(m) = raw.as_object() else { return Err("gene_multipliers must be an object mapping gene -> fold multiplier".into()) };
    let mut out = Genes::new();
    for (k, v) in m {
        if k.trim().is_empty() {
            return Err("gene_multipliers keys must be non-empty strings".into());
        }
        let Value::Number(n) = v else { return Err(format!("gene_multipliers['{k}'] must be a number")) };
        let fv = n.as_f64().unwrap_or(f64::NAN);
        if !fv.is_finite() || !(0.0..=10.0).contains(&fv) {
            return Err(format!("gene_multipliers['{k}'] must be in [0, 10]"));
        }
        out.insert(k.trim().to_uppercase(), fv);
    }
    Ok(Some(out))
}

fn gene_epidermal_factors(genes: Option<&Genes>) -> Result<(f64, f64), String> {
    let Some(g) = genes.filter(|g| !g.is_empty()) else { return Ok((1.0, 0.0)) };
    let mut mit = 1.0;
    let mut apop = 0.0;
    if let Some(&tp53) = g.get("TP53") {
        if !tp53.is_finite() || tp53 < 0.0 {
            return Err(format!("gene_multipliers['TP53'] must be finite and >= 0, got {}", py_f(tp53)));
        }
        if tp53 < 1.0 {
            mit *= 1.0 + 0.35 * (1.0 - tp53);
        } else if tp53 > 1.0 {
            apop += 0.015 * (tp53 - 1.0).min(3.0);
        }
    }
    for onc in ["KRAS", "EGFR", "MYC"] {
        if let Some(&x) = g.get(onc) {
            if !x.is_finite() || x < 0.0 {
                return Err(format!("gene_multipliers['{onc}'] must be finite and >= 0, got {}", py_f(x)));
            }
            mit *= x.powf(0.35).min(2.5).max(0.3);
        }
    }
    Ok((mit, apop))
}

fn gene_repair_factors(genes: Option<&Genes>) -> Result<(f64, f64), String> {
    let Some(g) = genes.filter(|g| !g.is_empty()) else { return Ok((1.0, 1.0)) };
    let mut fib = 1.0;
    let mut epi = 1.0;
    if let Some(&x) = g.get("TGFB1") {
        let tgf = finite_in("gene_multipliers['TGFB1']", x, 0.0, 10.0)?;
        fib *= tgf.powf(0.65).min(3.0).max(0.3);
    }
    if let Some(&x) = g.get("TP53") {
        let tp53 = finite_in("gene_multipliers['TP53']", x, 0.0, 10.0)?;
        if tp53 < 1.0 {
            epi *= 1.0 + 0.25 * (1.0 - tp53);
        }
    }
    if let Some(&x) = g.get("KRAS") {
        let kras = finite_in("gene_multipliers['KRAS']", x, 0.0, 10.0)?;
        epi *= kras.powf(0.25).min(2.0).max(0.5);
    }
    Ok((fib, epi))
}

/// `_propagate_gene_effects` of census.py.
fn propagate_gene_effects(genes: Option<&Genes>, bridge: Option<&Molecular>) -> Result<(BTreeMap<String, f64>, Value), String> {
    let Some(norm) = genes.filter(|g| !g.is_empty()) else {
        return Ok((BTreeMap::new(), json!({"coupled_gene_bridge": false, "propagated_fold_activity": {}})));
    };
    for (g, v) in norm {
        if !v.is_finite() || *v < 0.0 || *v > 10.0 {
            return Err(format!("gene_multipliers['{g}'] must be finite in [0, 10], got {}", py_f(*v)));
        }
    }
    let mut fold: BTreeMap<String, f64> = norm.clone();
    let mut bridge_used = false;
    if let Some(m) = bridge {
        let known: Vec<(String, f64)> = norm.iter().filter(|(g, _)| m.has_bridge_gene(g)).map(|(g, v)| (g.clone(), *v)).collect();
        if !known.is_empty() {
            for (k, v) in m.propagate(&known).fold_activity {
                fold.insert(k, v);
            }
            bridge_used = true;
        }
    }
    let mut lineage = BTreeMap::new();
    let mut epi_mult = 1.0;
    if let Some(&t) = fold.get("TP53") {
        if t < 1.0 {
            epi_mult *= 1.0 + 0.35 * (1.0 - t);
        }
    }
    for onc in ["KRAS", "MYC", "EGFR"] {
        if let Some(&x) = fold.get(onc) {
            epi_mult *= x.powf(0.30).min(2.2).max(0.5);
        }
    }
    if epi_mult != 1.0 {
        lineage.insert("epidermal_keratinocytes".to_string(), epi_mult);
        lineage.insert("gut_enterocytes".to_string(), epi_mult);
    }
    if let Some(&e) = fold.get("EPO") {
        if e != 1.0 {
            lineage.insert("erythrocytes".to_string(), e.powf(0.45).min(2.5).max(0.4));
        }
    }
    if let Some(&t) = fold.get("TGFB1") {
        if t != 1.0 {
            lineage.insert("endothelial_cells".to_string(), t.powf(0.25).min(2.0).max(0.5));
        }
    }
    let mut prop = Map::new();
    for (k, v) in &fold {
        if (v - 1.0).abs() > 1e-4 {
            prop.insert(k.clone(), json!(pyround(*v, 4)));
        }
    }
    Ok((lineage, json!({"coupled_gene_bridge": bridge_used, "propagated_fold_activity": prop})))
}
