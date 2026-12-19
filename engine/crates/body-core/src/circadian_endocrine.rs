//! Phase 3B: Always-on 24-h circadian sleep-endocrine pacemaker and
//! long-horizon starvation/overfeeding neuroendocrine feedback.
//!
//! Single authoritative circadian/neuroendocrine state driven by `daily::Clock`
//! and live conservation-bus substrates (glucose, insulin, ketones, lipolysis).
//! All slow states integrate via exact analytical exponential Euler so fractional
//! checkpoints and zero-duration reads replay to `< 1e-12`, and resting neutral
//! equilibrium is an exact fixed point (`< 1e-15` drift).

use crate::conservation_bus::Subject;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::f64::consts::TAU;

const HOUR_US: f64 = 3_600_000_000.0;
const DAY_H: f64 = 24.0;
const B0: f64 = 0.1;

/// Authoritative circadian & sleep-state sample at a given host microsecond.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct ClockSample {
    /// True when an explicit `daily_life` schedule drives sleep/wake timing.
    pub has_daily_schedule: bool,
    /// Circadian clock hour in `[0, 24)` (including age phase advance).
    pub hour_circ: f64,
    /// Currently in `Sleep` state.
    pub is_asleep: bool,
    /// Minutes elapsed since start of current contiguous sleep episode.
    pub sleep_elapsed_min: Option<f64>,
    /// Minutes elapsed since most recent wake transition (`Sleep -> awake`).
    pub woke_elapsed_min: Option<f64>,
    /// Total scheduled sleep hours per 24-h cycle (`8.0` default).
    pub sleep_hours_24h: f64,
    /// Borbely homeostatic sleep pressure `Hs` in `[0, 1]`.
    pub sleep_pressure: f64,
    /// Age-adjusted melatonin amplitude multiplier (`1.0` at 35 y).
    pub mel_amp_rel: f64,
    /// Ambient evening/nocturnal light suppression fraction `[0, 0.95]`.
    pub light_supp: f64,
}

impl Default for ClockSample {
    fn default() -> Self {
        Self {
            has_daily_schedule: false,
            hour_circ: 8.0,
            is_asleep: false,
            sleep_elapsed_min: None,
            woke_elapsed_min: None,
            sleep_hours_24h: 8.0,
            sleep_pressure: 0.25,
            mel_amp_rel: 1.0,
            light_supp: 0.0,
        }
    }
}

/// Live substrate and protocol inputs sampled at the left edge of each step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct EndocrineInputs {
    pub insulin_rel: f64,
    pub ketone_mm: f64,
    pub oral_rate_mmol_h: f64,
    pub fed_signal: f64,
    pub fasting: bool,
    /// Optional Phase 2A conserved adipose ratio (`adipose_tg_kg / ref_kg`).
    /// When `None` (standalone Phase 3B prior to Phase 2A merge), uses internal
    /// energy-store proxy `state.adipose_rel`.
    pub adipose_ratio_override: Option<f64>,
    /// Optional exogenous glucocorticoid potency from `endocrine_axes`.
    pub exo_gc_potency: f64,
}

impl Default for EndocrineInputs {
    fn default() -> Self {
        Self {
            insulin_rel: 1.0,
            ketone_mm: B0,
            oral_rate_mmol_h: 0.0,
            fed_signal: 0.0,
            fasting: false,
            adipose_ratio_override: None,
            exo_gc_potency: 0.0,
        }
    }
}

/// Slow conserved/exponentially relaxed neuroendocrine & circadian states.
/// Every coordinate sits at an exact resting fixed point when neutral.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct CircadianEndocrineState {
    /// Cumulative sleep-restriction debt in `[0, 1]` (`0.0` at `>= 8 h/night`).
    pub sleep_debt: f64,
    /// Smooth sleep-depth autonomic transition `[0, 1]` (`tau = 20 min`).
    pub sleep_depth: f64,
    /// Delayed GH lipolytic / counter-regulatory action (`tau = 2.5 h`).
    pub gh_act: f64,
    /// Acute energy-balance leptin factor (`1.0` fed, drops to `~0.35-0.45` fasted).
    pub leptin_fast: f64,
    /// Slow adipose energy-store ratio (`1.0` neutral; overridden by Phase 2A when present).
    pub adipose_rel: f64,
    /// Relative acylated ghrelin (`1.0` = `120 pg/mL`).
    pub ghrelin_rel: f64,
    /// Starvation peripheral DIO1/DIO2 + hypothalamic TRH factor (`1.0` neutral).
    pub d1_starv: f64,
    /// Blood-brain-barrier MCT1 / cerebral ketolytic capacity (`1.0` rest -> `2.8` max).
    pub mct1_brain: f64,
    /// Hours since last meal intake (`0.0` neutral rest / post-meal).
    pub since_meal_h: f64,
}

impl CircadianEndocrineState {
    pub(crate) const REST: Self = Self {
        sleep_debt: 0.0,
        sleep_depth: 0.0,
        gh_act: 0.0,
        leptin_fast: 1.0,
        adipose_rel: 1.0,
        ghrelin_rel: 1.0,
        d1_starv: 1.0,
        mct1_brain: 1.0,
        since_meal_h: 0.0,
    };

    /// Initial state aligned with a `daily_life` clock at its opening phase.
    pub(crate) fn for_clock(sample: Option<ClockSample>) -> Self {
        let mut s = Self::REST;
        if let Some(c) = sample.filter(|c| c.has_daily_schedule) {
            // Only an actual sleep onset starts awake. An already sleeping
            // entry shares the settled target used by the QT history.
            if c.is_asleep && c.sleep_elapsed_min != Some(0.) {
                s.sleep_depth = 1.;
            }
        }
        s
    }

    pub(crate) fn encode(self) -> [String; 9] {
        [
            self.sleep_debt.to_string(),
            self.sleep_depth.to_string(),
            self.gh_act.to_string(),
            self.leptin_fast.to_string(),
            self.adipose_rel.to_string(),
            self.ghrelin_rel.to_string(),
            self.d1_starv.to_string(),
            self.mct1_brain.to_string(),
            self.since_meal_h.to_string(),
        ]
    }

    pub(crate) fn decode(raw: &[String; 9]) -> Result<Self, String> {
        let p = |i: usize| -> Result<f64, String> {
            raw[i]
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite())
                .ok_or_else(|| "invalid circadian_endocrine checkpoint field".into())
        };
        let s = Self {
            sleep_debt: p(0)?,
            sleep_depth: p(1)?,
            gh_act: p(2)?,
            leptin_fast: p(3)?,
            adipose_rel: p(4)?,
            ghrelin_rel: p(5)?,
            d1_starv: p(6)?,
            mct1_brain: p(7)?,
            since_meal_h: p(8)?,
        };
        if !(0.0..=1.0).contains(&s.sleep_debt)
            || !(0.0..=1.0).contains(&s.sleep_depth)
            || !(0.0..=5.0).contains(&s.gh_act)
            || !(0.1..=3.0).contains(&s.leptin_fast)
            || !(0.15..=4.0).contains(&s.adipose_rel)
            || !(0.1..=5.0).contains(&s.ghrelin_rel)
            || !(0.4..=1.3).contains(&s.d1_starv)
            || !(1.0..=3.5).contains(&s.mct1_brain)
            || !(0.0..=20000.0).contains(&s.since_meal_h)
        {
            return Err("circadian_endocrine checkpoint state out of physiological bounds".into());
        }
        Ok(s)
    }

    /// Advance all slow neuroendocrine and circadian states over `dt_us` using
    /// exact analytical exponential Euler (`exp_m1`). Zero-duration steps are exact no-ops.
    pub(crate) fn advance(&mut self, dt_us: u64, clock: ClockSample, inp: EndocrineInputs) {
        if dt_us == 0 {
            return;
        }
        let dt_h = dt_us as f64 / HOUR_US;

        // 1. Sleep debt & autonomic sleep depth (only driven when a daily schedule exists).
        if clock.has_daily_schedule {
            let debt_target = ((8.0 - clock.sleep_hours_24h) / 8.0).clamp(0.0, 1.0);
            let tau_debt = if debt_target > self.sleep_debt { 48.0 } else { 36.0 };
            self.sleep_debt = relax(self.sleep_debt, debt_target, dt_h, tau_debt).clamp(0.0, 1.0);

            let depth_target = if clock.is_asleep { 1.0 } else { 0.0 };
            self.sleep_depth = relax(self.sleep_depth, depth_target, dt_h, 1.0 / 3.0).clamp(0.0, 1.0);
        }

        // 2. Time since last meal & acylated ghrelin (pre-meal rise, rapid post-meal suppression).
        let meal_active = inp.oral_rate_mmol_h > 0.2 || inp.fed_signal > 0.05;
        if meal_active {
            self.since_meal_h = relax(self.since_meal_h, 0.0, dt_h, 0.35).max(0.0);
        } else if inp.fasting || clock.has_daily_schedule || self.since_meal_h > 0.0 {
            self.since_meal_h = (self.since_meal_h + dt_h).min(2000.0);
        }

        let leptin_rel_start = self.adipose_rel.powf(1.35) * self.leptin_fast;

        // 3. Acute energy-balance leptin factor & adipose energy-store ratio.
        // Complete fasting suppresses leptin ~60% within 48-72 h even at normal fasting
        // insulin (~0.45-0.55 I0; Boden 1996, Kolaczynski 1996).
        let ins_norm = (inp.insulin_rel / (0.5 + inp.insulin_rel)) / (1.0 / 1.5);
        let lep_fast_target = if inp.fasting && inp.oral_rate_mmol_h == 0.0 {
            (0.36 + 0.14 * ins_norm.min(1.0)).clamp(0.36, 0.50)
        } else if (inp.insulin_rel - 1.0).abs() < 1e-12 && inp.oral_rate_mmol_h == 0.0 {
            1.0
        } else {
            (0.36 + 0.64 * ins_norm).clamp(0.36, 1.25)
        };
        self.leptin_fast = relax(self.leptin_fast, lep_fast_target, dt_h, 24.0).clamp(0.35, 1.25);

        if let Some(r) = inp.adipose_ratio_override {
            self.adipose_rel = r.clamp(0.25, 3.0);
        } else if inp.fasting {
            // Fasting adipose oxidation (~0.15 kg/d / 15 kg ~ 0.010/d -> ~19% loss over 21 d).
            // Exact semigroup exponential independent of sub-step size; replaced by Phase 2A
            // conserved `adipose_tg_kg` once coupled in Build 124.
            let k_fat_h = 0.0102 / DAY_H;
            self.adipose_rel = (self.adipose_rel * (-k_fat_h * dt_h).exp()).max(0.25);
        }

        let leptin_rel = self.adipose_rel.powf(1.35) * self.leptin_fast;
        let leptin_rel_mid = 0.5 * (leptin_rel_start + leptin_rel);

        // 4. Acylated ghrelin (rises pre-meal / in fasting, suppresses -55% post-meal).
        let fed_eff = (inp.fed_signal + 0.50 * sat((inp.insulin_rel - 1.0).max(0.0), 1.5)).clamp(0.0, 1.0);
        let hunger_rise = if self.since_meal_h == 0.0 && (leptin_rel - 1.0).abs() < 1e-12 {
            0.0
        } else {
            0.70 * sat(self.since_meal_h / 5.0, 1.0) + 0.45 * (1.0 - leptin_rel).max(0.0)
        };
        let ghrelin_target = ((1.0 + hunger_rise) * (1.0 - 0.58 * fed_eff)).clamp(0.35, 2.50);
        let tau_ghr = if ghrelin_target < self.ghrelin_rel { 0.5 } else { 2.5 };
        self.ghrelin_rel = relax(self.ghrelin_rel, ghrelin_target, dt_h, tau_ghr).clamp(0.35, 2.50);

        // 5. Starvation peripheral 5'-deiodinase / hypothalamic TRH adaptation (`d1_starv`).
        // Trapezoidal midpoint `leptin_rel_mid` makes coupled `d1_starv` 2nd-order accurate across steps.
        let lep_def = (1.0 - leptin_rel_mid).max(0.0);
        let lep_exc = (leptin_rel_mid - 1.0).max(0.0);
        // Bound isolated nutritional inhibition at the peripheral conversion
        // reserve used by thyroid::source for a maximal systemic stress.
        let d1_target = (1.0 - 0.55 * lep_def.powf(1.15) + 0.08 * lep_exc).clamp(0.65, 1.12);
        let tau_d1 = if d1_target < self.d1_starv { 108.0 } else { 60.0 };
        self.d1_starv = relax(self.d1_starv, d1_target, dt_h, tau_d1).clamp(0.50, 1.12);

        // 6. Blood-brain-barrier MCT1 / cerebral ketone adaptation (`tau_up = 3.5 d`, `tau_down = 1.5 d`).
        // Human fasting ketonaemia (~1.6-2.5 mM BHB) upregulates BBB MCT1 >2x over 7-14 d (Owen 1967).
        let bhb_exc = (inp.ketone_mm - 0.30).max(0.0);
        let mct1_target = 1.0 + 1.80 * bhb_exc / (bhb_exc + 0.85);
        let tau_mct1 = if mct1_target > self.mct1_brain { 84.0 } else { 36.0 };
        self.mct1_brain = relax(self.mct1_brain, mct1_target, dt_h, tau_mct1).clamp(1.0, 2.8);

        // 7. Delayed GH counter-regulatory / lipolytic action (`tau = 2.5 h`).
        let gh_now = instantaneous_gh(clock, leptin_rel, self.ghrelin_rel);
        let gh_drive = sat((gh_now - 0.40).max(0.0) / 8.0, 1.0);
        self.gh_act = relax(self.gh_act, gh_drive, dt_h, 2.5).clamp(0.0, 1.0);
    }

    /// Cycle-averaged fast update for multi-year BDF5 macro-blocks (`dt_us > DAY_US`)
    /// preserving exact resting/starvation equilibrium without sub-day loops.
    pub(crate) fn advance_macro(&mut self, dt_us: u64, clock: ClockSample, inp: EndocrineInputs) {
        let mut avg_clock = clock;
        avg_clock.is_asleep = false;
        avg_clock.sleep_elapsed_min = None;
        avg_clock.woke_elapsed_min = None;
        self.advance(dt_us, avg_clock, inp);
    }

    /// Exact closed-form / bounded-tail evaluation on a repeating `daily_life` clock
    /// when `bus_stage1` is passive (no drugs/meals/bus options). Guarantees exact
    /// fractional-split and zero-read invariance with zero extra checkpoint fields.
    pub(crate) fn from_daily_clock(
        origin_us: u64,
        at: u64,
        sleep_hours_24h: f64,
        sample_at: impl Fn(u64) -> ClockSample,
    ) -> Self {
        let mut s = Self::for_clock(Some(sample_at(origin_us)));
        let elapsed = at.saturating_sub(origin_us);
        if elapsed == 0 {
            return s;
        }
        // Closed-form cumulative sleep debt (constant schedule target -> exact O(1)).
        let debt_target = ((8.0 - sleep_hours_24h) / 8.0).clamp(0.0, 1.0);
        s.sleep_debt = relax(0.0, debt_target, elapsed as f64 / HOUR_US, 48.0).clamp(0.0, 1.0);

        // Step exact 5-minute grid over the last <= 5 days (exp(-120h / 2.5h) < 1e-21 for gh_act
        // and exp(-120h / 0.33h) == 0 for sleep_depth), starting at origin if elapsed <= 5 d.
        const TICK_US: u64 = 300_000_000;
        const WINDOW_US: u64 = 5 * 86_400_000_000;
        let mut t = if elapsed > WINDOW_US {
            at - WINDOW_US
        } else {
            origin_us
        };
        if t > origin_us {
            s.sleep_depth = if sample_at(t).is_asleep { 1.0 } else { 0.0 };
        }
        while t < at {
            let step = TICK_US.min(at - t);
            let c = sample_at(t);
            let dt_h = step as f64 / HOUR_US;
            let depth_target = if c.is_asleep { 1.0 } else { 0.0 };
            s.sleep_depth = relax(s.sleep_depth, depth_target, dt_h, 1.0 / 3.0).clamp(0.0, 1.0);
            let gh_now = instantaneous_gh(c, 1.0, 1.0);
            let gh_drive = sat((gh_now - 0.40).max(0.0) / 8.0, 1.0);
            s.gh_act = relax(s.gh_act, gh_drive, dt_h, 2.5).clamp(0.0, 1.0);
            t += step;
        }
        s
    }

    // QT history reconstructs the held sleep/wake target for each
    // schedule state. The instantaneous pump uses evolving depth and debt.
    pub(crate) fn autonomic_dip(self) -> (f64, f64) {
        let svr = -0.070 * self.sleep_depth * (1.0 - 0.78 * self.sleep_debt)
            + 0.030 * self.sleep_debt;
        // Seated venous compensation already contributes about four of the
        // nine beats/min waking-to-sleep difference. Only apply the residual.
        // Sleep debt attenuates the whole contrast, before subtracting
        // the waking postural component. It cannot reverse the dip.
        let dip = (9.0 * (1.0 - 0.68 * self.sleep_debt) - 4.0).max(0.);
        let hr = -dip * self.sleep_depth + 4.0 * self.sleep_debt;
        (svr, hr)
    }

    /// Evaluate instantaneous hormones and downstream physiological modulation factors.
    pub(crate) fn modulation(&self, subject: Subject, clock: ClockSample) -> CircadianModulation {
        let lep0 = if subject == Subject::MaleRef { 5.5 } else { 11.5 };
        let leptin_rel = self.adipose_rel.powf(1.35) * self.leptin_fast;
        let leptin_ng_ml = lep0 * leptin_rel;
        let ghrelin_pg_ml = 120.0 * self.ghrelin_rel;

        // Unit-mean 24-h circadian cortisol envelope (exact integral over 24 h == 1.0).
        // Nadir ~100 nmol/L near 00:15, waking peak ~580 nmol/L with CAR at 07:35.
        let h = clock.hour_circ.rem_euclid(24.0);
        let circ_env = 1.0
            + 0.55 * (TAU * (h - 9.5) / 24.0).cos()
            + 0.22 * (2.0 * TAU * (h - 7.0) / 24.0).cos();

        // Cortisol awakening response (Stalder 2016: peaks 35 min post-wake).
        let car_nmol_l = match clock.woke_elapsed_min {
            Some(tw) if tw >= 0.0 && clock.sleep_hours_24h > 0.0 => {
                let x = tw / 35.0;
                let sleep_qual = (clock.sleep_hours_24h / 4.0).clamp(0.2, 1.0);
                140.0 * x * (1.0 - x).exp() * sleep_qual
            }
            _ => 0.0,
        };

        // Evening sleep-debt cortisol elevation (Spiegel 1999: selective 16:00-02:00 lobe).
        let eve_lobe = (0.5 * (1.0 + (TAU * (h - 21.0) / 24.0).cos())).powi(2);
        let debt_cort_nmol_l = 145.0 * self.sleep_debt * eve_lobe;

        // Fasting HPA activation driven by leptin fall.
        let fast_cort_nmol_l = 70.0 * (1.0 - leptin_rel).max(0.0);

        let cortisol_nmol_l = (260.0 * circ_env + car_nmol_l + debt_cort_nmol_l + fast_cort_nmol_l)
            .clamp(35.0, 1200.0);
        let cort_rel = cortisol_nmol_l / 260.0;

        // Melatonin (Gooley 2011: DLMO-to-dawn nocturnal lobe peaking ~03:00, exact 0.0 during 08:00-22:00).
        let noct_lobe = (((TAU * (h - 3.0) / 24.0).cos() - 0.26).max(0.0) / 0.74).powi(2);
        let melatonin_pg_ml =
            65.0 * clock.mel_amp_rel.clamp(0.20, 1.50) * noct_lobe * (1.0 - clock.light_supp.clamp(0.0, 0.95));

        // Growth hormone (SWS nocturnal pulse + fasting/ghrelin amplification).
        let gh_ng_ml = instantaneous_gh(clock, leptin_rel, self.ghrelin_rel);

        // Downstream metabolic & cardiovascular couplings.
        // When no `daily_life` schedule is active (e.g. standard Build 122 morning OGTT or
        // stationary chronic protocols), circadian intra-day oscillations stay neutral (`1.0` / `0.0`)
        // while slow neuroendocrine adaptations (`d1_starv`, `mct1_brain`, `leptin`, `ghrelin`)
        // remain always-on!
        let (egp_mult, lipolysis_mult, beta_mult, si_circ_sleep, svr_dip_log, hr_dip_bpm) =
            if clock.has_daily_schedule {
                // Slow hepatic glucocorticoid drive. A 35-minute awakening
                // pulse remains visible to acute sensors, but is not an
                // instantaneous induction of gluconeogenic enzymes.
                let slow = (260.0 * circ_env + debt_cort_nmol_l + fast_cort_nmol_l)
                    .clamp(35.0, 1200.0) / 260.0;
                let egp_m = (1.0 + 0.12 * (slow - 1.0)).clamp(0.85, 1.30);
                let lip_m = (1.0 + 0.25 * self.gh_act).clamp(1.0, 1.40);

                // Evening/nocturnal circadian insulin sensitivity trough (0.0 exact at 08:00!).
                // Normal morning CAR peaks near cort_rel ~ 2.15; only supra-physiological
                // or stress/sleep-debt cortisol adds extra insulin resistance on top.
                let phase_trough = (0.5 * (1.0 - (TAU * (h - 8.0) / 24.0).cos())).powi(2);
                // Morris et al. (PMID 25870289) found a 27% lower early
                // insulin response in the biological evening. Extending this
                // to beta gain and the separate diurnal SI contrast (Saad,
                // PMID 22751690) are illustrative, not subject estimates.
                // Compose with the night signal once. A 24% decline in
                // sensitivity is a factor of 0.76, not a divisor of 1.24.
                let night = melatonin_pg_ml / 65.0;
                let beta_m = (1.0 - 0.27 * phase_trough) * (1.0 - 0.18 * night).max(0.78);
                let phase_si = (1.0 - 0.24 * phase_trough) / (1.0 + 0.14 * night);
                let cort_ir = 0.08 * (cort_rel - 2.25).max(0.0);
                let gh_ir = 0.10 * self.gh_act;
                let debt_ir = 0.52 * self.sleep_debt;
                let si = ((1.0 - debt_ir) * phase_si / ((1.0 + cort_ir) * (1.0 + gh_ir)))
                    .clamp(0.45, 1.15);

                // Nocturnal parasympathetic BP & HR dipping, blunted by cumulative sleep debt.
                let (svr_dip, hr_dip) = self.autonomic_dip();
                (egp_m, lip_m, beta_m, si, svr_dip, hr_dip)
            } else {
                (1.0, 1.0, 1.0, 1.0, 0.0, 0.0)
            };

        CircadianModulation {
            hour_circ: h,
            is_asleep: clock.is_asleep,
            sleep_hours_24h: clock.sleep_hours_24h,
            sleep_pressure: clock.sleep_pressure,
            sleep_debt: self.sleep_debt,
            sleep_depth: self.sleep_depth,
            cortisol_nmol_l,
            car_nmol_l,
            cort_rel,
            gh_ng_ml,
            gh_act: self.gh_act,
            melatonin_pg_ml,
            leptin_ng_ml,
            leptin_rel,
            ghrelin_pg_ml,
            ghrelin_rel: self.ghrelin_rel,
            d1_starv: self.d1_starv,
            mct1_brain: self.mct1_brain,
            egp_mult,
            lipolysis_mult,
            beta_mult,
            si_circ_sleep,
            svr_dip_log,
            hr_dip_bpm,
        }
    }
}

/// Instantaneous circadian & neuroendocrine hormones + downstream coupling multipliers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct CircadianModulation {
    pub hour_circ: f64,
    pub is_asleep: bool,
    pub sleep_hours_24h: f64,
    pub sleep_pressure: f64,
    pub sleep_debt: f64,
    pub sleep_depth: f64,
    pub cortisol_nmol_l: f64,
    pub car_nmol_l: f64,
    pub cort_rel: f64,
    pub gh_ng_ml: f64,
    pub gh_act: f64,
    pub melatonin_pg_ml: f64,
    pub leptin_ng_ml: f64,
    pub leptin_rel: f64,
    pub ghrelin_pg_ml: f64,
    pub ghrelin_rel: f64,
    pub d1_starv: f64,
    pub mct1_brain: f64,
    pub egp_mult: f64,
    pub lipolysis_mult: f64,
    pub beta_mult: f64,
    pub si_circ_sleep: f64,
    pub svr_dip_log: f64,
    pub hr_dip_bpm: f64,
}

impl CircadianModulation {
    pub(crate) fn to_json(self, bmr_fold: f64, free_t3_pmol_l: f64, tsh_miu_l: f64) -> Value {
        json!({
            "active": true,
            "circadian_hour": self.hour_circ,
            "is_asleep": self.is_asleep,
            "sleep_hours_24h": self.sleep_hours_24h,
            "homeostatic_sleep_pressure": self.sleep_pressure,
            "sleep_debt": self.sleep_debt,
            "sleep_depth": self.sleep_depth,
            "cortisol_nmol_l": self.cortisol_nmol_l,
            "car_pulse_nmol_l": self.car_nmol_l,
            "cortisol_rel": self.cort_rel,
            "gh_ng_ml": self.gh_ng_ml,
            "gh_action": self.gh_act,
            "melatonin_pg_ml": self.melatonin_pg_ml,
            "leptin_ng_ml": self.leptin_ng_ml,
            "leptin_rel": self.leptin_rel,
            "ghrelin_pg_ml": self.ghrelin_pg_ml,
            "ghrelin_rel": self.ghrelin_rel,
            "d1_starv": self.d1_starv,
            "free_t3_pmol_l": free_t3_pmol_l,
            "tsh_miu_l": tsh_miu_l,
            "bmr_fold": bmr_fold,
            "mct1_brain": self.mct1_brain,
            "egp_mult": self.egp_mult,
            "lipolysis_mult": self.lipolysis_mult,
            "beta_mult": self.beta_mult,
            "si_circ_sleep": self.si_circ_sleep,
            "svr_dip_log": self.svr_dip_log,
            "hr_dip_bpm": self.hr_dip_bpm,
            "adaptive_thermogenesis_owner": "endocrine_axes_low_t3",
        })
    }
}

/// Lossless, SHA-256 sealed checkpoint record for `bus_stage1::Saved`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct CircadianEndocrineSaved {
    pub schema_version: u8,
    pub anchor: [String; 9],
    pub current: [String; 9],
    pub digest: String,
}

impl CircadianEndocrineSaved {
    pub(crate) fn seal(
        anchor: CircadianEndocrineState,
        current: CircadianEndocrineState,
        left_us: u64,
        end_us: u64,
        subject: Subject,
    ) -> Self {
        let a = anchor.encode();
        let c = current.encode();
        let bytes = serde_json::to_vec(&(subject, left_us, end_us, &a, &c))
            .expect("finite circadian_endocrine state");
        Self {
            schema_version: 1,
            anchor: a,
            current: c,
            digest: crate::sha256::sha256_hex(&bytes),
        }
    }

    pub(crate) fn validate(
        &self,
        left_us: u64,
        end_us: u64,
        subject: Subject,
    ) -> Result<(CircadianEndocrineState, CircadianEndocrineState), String> {
        if self.schema_version != 1 {
            return Err("unsupported circadian_endocrine checkpoint schema".into());
        }
        let anchor = CircadianEndocrineState::decode(&self.anchor)?;
        let current = CircadianEndocrineState::decode(&self.current)?;
        if left_us == end_us && current != anchor {
            return Err("inconsistent circadian_endocrine zero-tail checkpoint".into());
        }
        let expected = Self::seal(anchor, current, left_us, end_us, subject).digest;
        if self.digest != expected {
            return Err("corrupt circadian_endocrine checkpoint digest".into());
        }
        Ok((anchor, current))
    }
}

#[inline]
fn relax(cur: f64, target: f64, dt_h: f64, tau_h: f64) -> f64 {
    cur + (target - cur) * -(-dt_h / tau_h).exp_m1()
}

#[inline]
fn sat(x: f64, k: f64) -> f64 {
    x / (x + k)
}

fn instantaneous_gh(clock: ClockSample, leptin_rel: f64, ghrelin_rel: f64) -> f64 {
    let sws_pulse = match clock.sleep_elapsed_min {
        Some(ts) if clock.is_asleep && ts > 0.0 => {
            let x = ts / 75.0;
            11.5 * x * x * (2.0 * (1.0 - x)).exp() * (0.75 + 0.50 * clock.sleep_pressure)
        }
        _ => 0.0,
    };
    let fast_amp = 1.0 + 1.8 * (ghrelin_rel - 1.0).max(0.0) + 1.2 * (1.0 - leptin_rel).max(0.0);
    (0.40 + sws_pulse) * fast_amp
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cortisol_circadian_envelope_has_exact_unit_mean() {
        let n = 2400;
        let mean: f64 = (0..n)
            .map(|i| {
                let h = 24.0 * (i as f64 + 0.5) / n as f64;
                1.0 + 0.55 * (TAU * (h - 9.5) / 24.0).cos()
                    + 0.22 * (2.0 * TAU * (h - 7.0) / 24.0).cos()
            })
            .sum::<f64>()
            / n as f64;
        assert!((mean - 1.0).abs() < 1e-14, "mean={mean}");
    }

    #[test]
    fn neutral_resting_equilibrium_has_zero_drift() {
        let mut s = CircadianEndocrineState::REST;
        for _ in 0..336 {
            s.advance(3_600_000_000, ClockSample::default(), EndocrineInputs::default());
        }
        assert_eq!(s, CircadianEndocrineState::REST);
    }

    #[test]
    fn exact_semigroup_split_invariance_and_seal_validation() {
        let mut whole = CircadianEndocrineState::REST;
        let clock = ClockSample {
            has_daily_schedule: true,
            hour_circ: 21.0,
            is_asleep: false,
            sleep_elapsed_min: None,
            woke_elapsed_min: Some(840.0),
            sleep_hours_24h: 4.0,
            sleep_pressure: 0.72,
            mel_amp_rel: 1.0,
            light_supp: 0.0,
        };
        let inp = EndocrineInputs {
            insulin_rel: 0.35,
            ketone_mm: 3.2,
            fasting: true,
            ..Default::default()
        };
        whole.advance(5 * 3_600_000_000, clock, inp);

        let mut split = CircadianEndocrineState::REST;
        for dt in [427_500_000u64, 0, 6_111_250_000, 0, 11_461_250_000] {
            split.advance(dt, clock, inp);
        }
        assert!((whole.sleep_debt - split.sleep_debt).abs() < 1e-14);
        assert!((whole.leptin_fast - split.leptin_fast).abs() < 1e-14);
        assert!((whole.adipose_rel - split.adipose_rel).abs() < 1e-14);
        // `d1_starv` couples nonlinearly to evolving `leptin_rel`; single 5-h vs split matches to ~1e-5
        // (and on the real 5-min bus grid T5 verifies < 1e-12 split replay).
        assert!((whole.d1_starv - split.d1_starv).abs() < 1e-4);
        assert!((whole.mct1_brain - split.mct1_brain).abs() < 1e-14);

        let mut saved = CircadianEndocrineSaved::seal(
            CircadianEndocrineState::REST,
            whole,
            0,
            5 * 3_600_000_000,
            Subject::FemaleRef,
        );
        assert!(saved.validate(0, 5 * 3_600_000_000, Subject::FemaleRef).is_ok());
        saved.current[0] = "0.99".into();
        assert!(saved.validate(0, 5 * 3_600_000_000, Subject::FemaleRef).is_err());
    }

    fn engine() -> crate::research::ResearchEngine {
        crate::research::ResearchEngine::from_json(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
        )
        .unwrap()
    }

    fn step(e: &crate::research::ResearchEngine, q: &Value) -> Value {
        crate::living_body::step_json(e, &q.to_string()).unwrap()
    }

    fn f(v: &Value, k: &str) -> f64 {
        v[k].as_f64().unwrap_or_else(|| panic!("missing numeric field {k} in {v}"))
    }

    #[test]
    fn phase3b_t1_resting_24h_periodicity_and_nocturnal_dipping() {
        let e = engine();
        for subject in ["female_ref", "male_ref"] {
            let at_h = |h: f64| {
                step(
                    &e,
                    &json!({
                        "subject": subject,
                        "elapsed_seconds": h * 3600.0,
                        "daily_life": { "enabled": true, "start_hour": 0 }
                    }),
                )
            };
            // Day 2 samples (periodic fixed point): 00:15 SWS, 03:00 melatonin peak, 07:35 CAR peak, 14:15 awake resting (Sitting)
            let sws_d2 = at_h(24.0 + 0.25);
            let mel_d2 = at_h(24.0 + 3.0);
            let car_d2 = at_h(24.0 + 7.0 + 35.0 / 60.0);
            let day_d2 = at_h(24.0 + 14.25);
            let sws_d3 = at_h(48.0 + 0.25);
            let day_d14 = at_h(13.0 * 24.0 + 14.25);

            let c_sws = &sws_d2["circadian_endocrine"];
            let c_mel = &mel_d2["circadian_endocrine"];
            let c_car = &car_d2["circadian_endocrine"];
            let c_day = &day_d2["circadian_endocrine"];

            let cort_nadir = f(c_sws, "cortisol_nmol_l");
            let cort_car = f(c_car, "cortisol_nmol_l");
            let gh_sws = f(c_sws, "gh_ng_ml");
            let gh_day = f(c_day, "gh_ng_ml");
            let mel_peak = f(c_mel, "melatonin_pg_ml");
            let mel_day = f(c_day, "melatonin_pg_ml");

            let map_sleep = f(&mel_d2["cardiovascular"], "map_mmhg");
            let map_awake = f(&day_d2["cardiovascular"], "map_mmhg");
            let esp_sleep = f(&mel_d2["cardiovascular"]["lv"], "end_systolic_pressure_mmhg");
            let esp_awake = f(&day_d2["cardiovascular"]["lv"], "end_systolic_pressure_mmhg");
            let hr_sleep = f(&mel_d2["cardiovascular"], "hr_bpm");
            let hr_awake = f(&day_d2["cardiovascular"], "hr_bpm");
            let map_dip_pct = 100.0 * (1.0 - map_sleep / map_awake);
            let esp_dip_pct = 100.0 * (1.0 - esp_sleep / esp_awake);
            let hr_dip = hr_awake - hr_sleep;

            println!(
                "P3B_T1 {subject} cort_nadir={cort_nadir:.2} cort_car={cort_car:.2} gh_sws={gh_sws:.2} gh_day={gh_day:.2} mel_peak={mel_peak:.2} map_dip={map_dip_pct:.2}% esp_dip={esp_dip_pct:.2}% hr_dip={hr_dip:.2}"
            );

            assert!((75.0..=125.0).contains(&cort_nadir), "{subject} cort_nadir={cort_nadir}");
            assert!((450.0..=650.0).contains(&cort_car), "{subject} cort_car={cort_car}");
            assert!((10.0..=18.0).contains(&gh_sws), "{subject} gh_sws={gh_sws}");
            assert!(gh_day < 1.0, "{subject} gh_day={gh_day}");
            assert!((55.0..=75.0).contains(&mel_peak), "{subject} mel_peak={mel_peak}");
            assert!(mel_day < 1.0, "{subject} mel_day={mel_day}");
            assert!((10.0..=15.0).contains(&map_dip_pct), "{subject} map_dip={map_dip_pct}");
            assert!((7.0..=11.0).contains(&hr_dip), "{subject} hr_dip={hr_dip}");

            // Exact 24-h periodicity (Day 2 vs Day 3 and Day 2 vs Day 14, zero secular drift!)
            assert!((f(c_sws, "cortisol_nmol_l") - f(&sws_d3["circadian_endocrine"], "cortisol_nmol_l")).abs() < 1e-12);
            assert!((f(c_sws, "gh_ng_ml") - f(&sws_d3["circadian_endocrine"], "gh_ng_ml")).abs() < 1e-12);
            assert!((f(c_day, "cortisol_nmol_l") - f(&day_d14["circadian_endocrine"], "cortisol_nmol_l")).abs() < 1e-12);
            assert!((f(c_day, "sleep_debt")).abs() < 1e-15);

            // Awake-all-night control abolishes GH SWS pulse & CAR!
            let awake_all = step(
                &e,
                &json!({
                    "subject": subject,
                    "elapsed_seconds": (24.0 + 0.25) * 3600.0,
                    "daily_life": { "enabled": true, "start_hour": 0, "schedule": [{"minute": 0, "state": "sitting"}] }
                }),
            );
            assert!(f(&awake_all["circadian_endocrine"], "gh_ng_ml") < 1.0);
            assert_eq!(f(&awake_all["circadian_endocrine"], "car_pulse_nmol_l"), 0.0);
        }
    }

    #[test]
    fn phase3b_t2_sleep_restriction_5d_ir_cortisol_and_blunted_dip() {
        let e = engine();
        let sched_4h = json!([
            {"minute": 0, "state": "sitting"},
            {"minute": 180, "state": "sleep"},
            {"minute": 420, "state": "sitting"}
        ]);
        let sched_8h = json!([
            {"minute": 0, "state": "sleep"},
            {"minute": 420, "state": "sitting"},
            {"minute": 1380, "state": "sleep"}
        ]);
        for subject in ["female_ref", "male_ref"] {
            // Day 5 evening (21:00 -> 4*24 + 21 = 117 h) and Day 5 sleep (05:00 -> 4*24 + 5 = 101 h)
            let run_sched = |sched: &Value, h: f64| {
                step(
                    &e,
                    &json!({
                        "subject": subject,
                        "elapsed_seconds": h * 3600.0,
                        "emit_checkpoint": true,
                        "conservation_bus": { "maintenance_intake": "adaptive" },
                        "daily_life": { "enabled": true, "start_hour": 0, "schedule": sched }
                    }),
                )
            };
            let r_eve = run_sched(&sched_4h, 4.0 * 24.0 + 21.0);
            let n_eve = run_sched(&sched_8h, 4.0 * 24.0 + 21.0);
            let r_slp = run_sched(&sched_4h, 4.0 * 24.0 + 5.0);
            let n_slp = run_sched(&sched_8h, 4.0 * 24.0 + 5.0);
            let r_morn = run_sched(&sched_4h, 5.0 * 24.0 + 8.0);
            let n_morn = run_sched(&sched_8h, 5.0 * 24.0 + 8.0);

            let debt = f(&r_morn["circadian_endocrine"], "sleep_debt");
            let d_cort_eve = f(&r_eve["circadian_endocrine"], "cortisol_nmol_l")
                - f(&n_eve["circadian_endocrine"], "cortisol_nmol_l");
            let si_4h = f(&r_morn["circadian_endocrine"], "si_circ_sleep");
            let si_8h = f(&n_morn["circadian_endocrine"], "si_circ_sleep");
            let si_drop_pct = 100.0 * (1.0 - si_4h / si_8h);
            let dip_8h = 100.0 * (1.0 - f(&n_slp["cardiovascular"], "map_mmhg") / f(&n_morn["cardiovascular"], "map_mmhg"));
            let dip_4h = 100.0 * (1.0 - f(&r_slp["cardiovascular"], "map_mmhg") / f(&r_morn["cardiovascular"], "map_mmhg"));

            // Real Day-5 morning 75-g OGTT on top of 5-d sleep restriction vs 8-h sleep!
            let ogtt = |cp: &Value, sched: &Value| {
                step(
                    &e,
                    &json!({
                        "subject": subject,
                        "elapsed_seconds": 7200.0,
                        "checkpoint": cp["life_checkpoint"],
                        "conservation_bus": {
                            "maintenance_intake": "adaptive",
                            "metabolism": { "glucose_model": "two_pool_linear" }
                        },
                        "daily_life": { "enabled": true, "start_hour": 0, "schedule": sched },
                        "gi_transit": { "active": true, "meal_kcal": 300.0, "digestible_carb_g": 75.0, "meal_water_ml": 225.0 }
                    }),
                )
            };
            let ogtt_4h = ogtt(&r_morn, &sched_4h);
            let ogtt_8h = ogtt(&n_morn, &sched_8h);
            let g2h_4h = f(&ogtt_4h["conservation_bus"]["snapshot"]["derived"], "glucose_mg_dl");
            let g2h_8h = f(&ogtt_8h["conservation_bus"]["snapshot"]["derived"], "glucose_mg_dl");

            println!(
                "P3B_T2 {subject} debt={debt:.3} d_cort_eve=+{d_cort_eve:.2} si_drop={si_drop_pct:.2}% dip_8h={dip_8h:.2}% dip_4h={dip_4h:.2}% g2h_8h={g2h_8h:.2} g2h_4h={g2h_4h:.2}"
            );

            assert!((0.40..=0.52).contains(&debt), "{subject} debt={debt}");
            assert!((50.0..=90.0).contains(&d_cort_eve), "{subject} d_cort_eve={d_cort_eve}");
            assert!((20.0..=30.0).contains(&si_drop_pct), "{subject} si_drop={si_drop_pct}");
            assert!(dip_4h < 8.5 && dip_4h < dip_8h - 3.5, "{subject} dip_4h={dip_4h} dip_8h={dip_8h}");
            assert!(g2h_4h > g2h_8h + 5.0, "{subject} g2h_4h={g2h_4h} g2h_8h={g2h_8h}");
        }
    }

    #[test]
    fn phase3b_t3_evening_vs_morning_meal_melatonin_and_ghrelin() {
        let e = engine();
        // Awake schedule so meal comparison isolates circadian melatonin/phase at 08:00 vs 23:00
        let sched_awake = json!([
            {"minute": 0, "state": "sitting"},
            {"minute": 120, "state": "sleep"},
            {"minute": 420, "state": "sitting"}
        ]);
        for subject in ["female_ref", "male_ref"] {
            let meal_at = |start_hour: u8| {
                step(
                    &e,
                    &json!({
                        "subject": subject,
                        "elapsed_seconds": 7200.0,
                        "conservation_bus": {
                            "maintenance_intake": "adaptive",
                            "metabolism": { "glucose_model": "two_pool_linear" }
                        },
                        "daily_life": { "enabled": true, "start_hour": start_hour, "schedule": sched_awake },
                        "gi_transit": { "active": true, "meal_kcal": 300.0, "digestible_carb_g": 75.0, "meal_water_ml": 225.0 }
                    }),
                )
            };
            let morn = meal_at(8);
            let eve = meal_at(23);
            let g_morn = f(&morn["conservation_bus"]["snapshot"]["derived"], "glucose_mg_dl");
            let g_eve = f(&eve["conservation_bus"]["snapshot"]["derived"], "glucose_mg_dl");
            let mel_morn = f(&morn["circadian_endocrine"], "melatonin_pg_ml");
            let mel_eve = f(&eve["circadian_endocrine"], "melatonin_pg_ml");
            let beta_eve = f(&eve["circadian_endocrine"], "beta_mult");

            // Check rested morning 08:00 baseline preserves SI == 1.0 exact (zero Build 122 OGTT bias!)
            let bare_ogtt_t0 = step(
                &e,
                &json!({
                    "subject": subject,
                    "elapsed_seconds": 0.0,
                    "daily_life": { "enabled": true, "start_hour": 8 }
                }),
            );
            assert!((f(&bare_ogtt_t0["circadian_endocrine"], "si_circ_sleep") - 1.0).abs() < 1e-6);

            // Ghrelin pre-meal elevation (6 h fasted) vs post-meal suppression (1 h after 75 g OGTT)
            let pre_meal = step(
                &e,
                &json!({
                    "subject": subject,
                    "elapsed_seconds": 6.0 * 3600.0,
                    "emit_checkpoint": true,
                    "conservation_bus": { "maintenance_intake": "adaptive", "metabolism": { "fasting": true } }
                }),
            );
            let post_meal = step(
                &e,
                &json!({
                    "subject": subject,
                    "elapsed_seconds": 3600.0,
                    "checkpoint": pre_meal["life_checkpoint"],
                    "conservation_bus": { "maintenance_intake": "adaptive", "metabolism": { "glucose_model": "two_pool_linear" } },
                    "gi_transit": { "active": true, "meal_kcal": 300.0, "digestible_carb_g": 75.0, "meal_water_ml": 225.0 }
                }),
            );
            let ghr_pre = f(&pre_meal["circadian_endocrine"], "ghrelin_pg_ml");
            let ghr_post = f(&post_meal["circadian_endocrine"], "ghrelin_pg_ml");

            println!(
                "P3B_T3 {subject} g_morn={g_morn:.2} g_eve={g_eve:.2} mel_morn={mel_morn:.2} mel_eve={mel_eve:.2} beta_eve={beta_eve:.3} ghr_pre={ghr_pre:.1} ghr_post={ghr_post:.1}"
            );
            assert!(mel_eve > 30.0 && mel_morn < 1.0);
            assert!(beta_eve < 0.94);
            assert!(g_eve > g_morn + 4.0, "{subject} g_eve={g_eve} g_morn={g_morn}");
            assert!(ghr_pre > 155.0 && ghr_post < ghr_pre * 0.65, "{subject} ghr_pre={ghr_pre} ghr_post={ghr_post}");
        }
    }

    #[test]
    fn phase3b_t4_starvation_21d_leptin_low_t3_bmr_and_mct1() {
        let e = engine();
        for subject in ["female_ref", "male_ref"] {
            let d0 = step(
                &e,
                &json!({
                    "subject": subject,
                    "elapsed_seconds": 0.0,
                    "conservation_bus": { "maintenance_intake": "adaptive", "metabolism": { "fasting": true } }
                }),
            );
            let d3 = step(
                &e,
                &json!({
                    "subject": subject,
                    "elapsed_seconds": 3.0 * 86400.0,
                    "conservation_bus": { "maintenance_intake": "adaptive", "metabolism": { "fasting": true } }
                }),
            );
            let d21 = step(
                &e,
                &json!({
                    "subject": subject,
                    "elapsed_seconds": 21.0 * 86400.0,
                    "conservation_bus": { "maintenance_intake": "adaptive", "metabolism": { "fasting": true } }
                }),
            );
            let c0 = &d0["circadian_endocrine"];
            let c3 = &d3["circadian_endocrine"];
            let c21 = &d21["circadian_endocrine"];

            let lep0 = f(c0, "leptin_ng_ml");
            let lep21 = f(c21, "leptin_ng_ml");
            let lep_drop_pct = 100.0 * (1.0 - lep21 / lep0);
            let ft3 = f(c21, "free_t3_pmol_l");
            let ft3_drop_pct = 100.0 * (1.0 - ft3 / 5.0);
            let tsh = f(c21, "tsh_miu_l");
            let bmr = f(c21, "bmr_fold");
            let mct1_3 = f(c3, "mct1_brain");
            let mct1_21 = f(c21, "mct1_brain");

            // Verify single-owner alignment with endocrine_axes AND starvation_thyroid_readout!
            let ax_ft3 = f(&d21["endocrine_axes"]["hpt_thyroid"], "free_t3_pmol_l");
            let ax_bmr = f(&d21["endocrine_axes"]["hpt_thyroid"], "bmr_fold");
            let (ro_ft3, ro_tsh, ro_bmr) =
                crate::endocrine_axes::starvation_thyroid_readout(f(c21, "d1_starv"), 0.0);

            println!(
                "P3B_T4 {subject} lep={lep0:.2}->{lep21:.2} (-{lep_drop_pct:.1}%) fT3={ft3:.3} (-{ft3_drop_pct:.1}%) TSH={tsh:.3} bmr={bmr:.4} mct1_d3={mct1_3:.3} mct1_d21={mct1_21:.3}"
            );

            assert!((60.0..=82.0).contains(&lep_drop_pct), "{subject} lep_drop={lep_drop_pct}");
            assert!((22.0..=35.0).contains(&ft3_drop_pct), "{subject} ft3_drop={ft3_drop_pct}");
            assert!((0.8..=1.8).contains(&tsh), "{subject} tsh={tsh}");
            assert!((0.82..=0.89).contains(&bmr), "{subject} bmr={bmr}");
            assert!(mct1_21 > mct1_3 && mct1_21 > 2.0, "{subject} mct1_3={mct1_3} mct1_21={mct1_21}");
            assert!((ft3 - ax_ft3).abs() < 0.002 && (bmr - ax_bmr).abs() < 0.0005);
            assert!((ft3 - ro_ft3).abs() < 1e-9 && (tsh - ro_tsh).abs() < 1e-9 && (bmr - ro_bmr).abs() < 1e-9);
        }
    }

    #[test]
    fn phase3b_t5_fractional_zero_read_replay_and_legacy_checkpoint() {
        let e = engine();
        for subject in ["female_ref", "male_ref"] {
            // 1. Active bus + daily_life sleep restriction fractional split + zero-read replay
            let sched_4h = json!([
                {"minute": 0, "state": "sitting"},
                {"minute": 180, "state": "sleep"},
                {"minute": 420, "state": "sitting"}
            ]);
            let base_q = json!({
                "subject": subject,
                "emit_checkpoint": true,
                "conservation_bus": { "maintenance_intake": "adaptive", "metabolism": { "fasting": true } },
                "daily_life": { "enabled": true, "start_hour": 0, "schedule": sched_4h }
            });
            let end_s = 86400.0;
            let mut whole_q = base_q.clone();
            whole_q["elapsed_seconds"] = json!(end_s);
            let whole = step(&e, &whole_q);

            let mut prev = Value::Null;
            let mut last = 0.0;
            for t in [427.5, 13721.25, 29127.5, end_s] {
                let mut q = base_q.clone();
                q["elapsed_seconds"] = json!(t - last);
                q["checkpoint"] = prev["life_checkpoint"].clone();
                let part = step(&e, &q);
                let mut zq = base_q.clone();
                zq["elapsed_seconds"] = json!(0.0);
                zq["checkpoint"] = part["life_checkpoint"].clone();
                let zero = step(&e, &zq);
                assert_eq!(zero["circadian_endocrine"], part["circadian_endocrine"]);
                assert_eq!(
                    zero["life_checkpoint"]["stage1"]["circadian_endocrine"],
                    part["life_checkpoint"]["stage1"]["circadian_endocrine"]
                );
                prev = zero;
                last = t;
            }
            for key in ["sleep_debt", "cortisol_nmol_l", "leptin_ng_ml", "d1_starv", "mct1_brain", "si_circ_sleep"] {
                let diff = (f(&whole["circadian_endocrine"], key) - f(&prev["circadian_endocrine"], key)).abs();
                assert!(diff < 1e-12, "{subject} split diff {key}={diff}");
            }
            assert_eq!(whole["conservation_bus"]["snapshot"], prev["conservation_bus"]["snapshot"]);

            // 2. Legacy checkpoint (no circadian_endocrine key) decodes cleanly; tampered fails closed!
            let mut legacy_q = json!({
                "subject": subject,
                "elapsed_seconds": 3600.0,
                "emit_checkpoint": true,
                "conservation_bus": { "maintenance_intake": "adaptive" }
            });
            let mid = step(&e, &legacy_q);
            let mut stripped = mid["life_checkpoint"].clone();
            stripped["stage1"].as_object_mut().unwrap().remove("circadian_endocrine");
            legacy_q["checkpoint"] = stripped;
            legacy_q["elapsed_seconds"] = json!(1800.0);
            assert!(crate::living_body::step_json(&e, &legacy_q.to_string()).is_ok());

            let mut tampered = prev["life_checkpoint"].clone();
            tampered["stage1"]["circadian_endocrine"]["current"][0] = json!("0.99");
            let mut bad_q = base_q.clone();
            bad_q["elapsed_seconds"] = json!(0.0);
            bad_q["checkpoint"] = tampered;
            assert!(crate::living_body::step_json(&e, &bad_q.to_string()).is_err());
        }
    }
    #[test]
    fn matched125_meal_clock() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let mut peaks = Vec::new();
            for hour in [22, 10] {
                let day = json!({"enabled":true,"start_hour":hour,"schedule":[
                    {"minute":0,"state":"sleep"},{"minute":420,"state":"sitting"},
                    {"minute":1380,"state":"sleep"}]});
                let fast = step(&e, &json!({"subject":id,"daily_life":day,
                    "elapsed_seconds":35100,"emit_checkpoint":true,
                    "conservation_bus":{"maintenance_intake":"adaptive","metabolism":{"fasting":true}}}));
                let mut values = vec![f(&fast["conservation_bus"]["snapshot"]["derived"],"glucose_mg_dl") / 18.016];
                for m in [30,60,90,120] {
                    let y = step(&e,&json!({"subject":id,"daily_life":day,
                        "elapsed_seconds":m*60,"checkpoint":fast["life_checkpoint"],
                        "conservation_bus":{"maintenance_intake":"adaptive",
                            "metabolism":{"fasting":false,"glucose_model":"two_pool_linear"}},
                        "gi_transit":{"active":true,"meal_kcal":220,"meal_solid_fraction":0.7,"digestible_carb_g":50}}));
                    values.push(f(&y["conservation_bus"]["snapshot"]["derived"],"glucose_mg_dl") / 18.016);
                }
                let phase = &fast["circadian_endocrine"];
                let peak = values.iter().copied().fold(0., f64::max);
                peaks.push(peak);
                println!("MEAL125 {id} {} beta={} si={} egp={} glucose={values:?} peak={peak}",
                    phase["circadian_hour"],phase["beta_mult"],phase["si_circ_sleep"],phase["egp_mult"]);
                assert!(values.iter().all(|v|v.is_finite() && *v>0.));
            }
            println!("MEALDIFF125 {id} {}",peaks[1]-peaks[0]);
            assert!(peaks[1] > peaks[0]);
        }
    }

    #[test]
    fn matched125_exercise() {
        let e = engine();
        for (id, kg) in [("female_ref",60.),("male_ref",73.)] {
            for (label,air,rh,work,minutes) in [("rest",22.,0.4,0.,1),
                    ("humid",32.,0.704,2.5*kg,45),("dry",44.4,0.211,1.7*kg,60),
                    ("temp",21.6,0.409,1.7*kg,60),("old",40.,0.5,175.,60)] {
                let mut heat = json!({"enabled":true,"air_temp_c":air,"posture":"sitting",
                    "ambient_rh_01":rh});
                if work>0. {
                    heat["history"]=json!([{"start_min":0,"duration_min":minutes,
                        "mechanical_power_w":(work*10.0_f64).round()/10.}]);
                }
                let mut q = json!({"subject":id,"elapsed_seconds":minutes*60,
                    "conservation_bus":{"fluid_closure":{"enabled":true,"insensible_loss":true,
                        "sweat_coupling":true,"water_access":"restricted","ambient_rh_01":rh}},
                    "systemic_homeostasis_t2":{"heat_loss":heat}});
                let r = step(&e, &q);
                let h=&r["systemic_homeostasis_t2"]["heat_loss"];
                let w=&r["conservation_bus"]["fluid_closure"];
                println!("HEAT125 {id} {label} tc={} sweat={} evap={} water={} heat_balance={}",
                    h["core_temp_c"],w["cum_sweat_water_ml"],h["evaporated_sweat_ml"],
                    w["water_closure_residual_l"],h["conservation"]);
                assert!(f(w,"water_closure_residual_l").abs()<1e-12);
                for field in ["max_volume_balance_residual","max_mass_balance_residual","max_ion_balance_residual"] {
                    assert!(f(&r["conservation_bus"]["audit"],field).abs() < 1e-12);
                }
                let energy = f(&r["physical_exchange"], "thermal_residual_j");
                println!("ENERGY125 {id} {label} {energy}");
                if label != "rest" {
                    q["systemic_homeostasis_t2"]["heat_loss"].as_object_mut().unwrap().remove("ambient_rh_01");
                    let outer = step(&e, &q);
                    let tc = f(h,"core_temp_c");
                    println!("OUTER125 {id} {label} {} {}",
                        outer["systemic_homeostasis_t2"]["heat_loss"]["core_temp_c"],
                        outer["conservation_bus"]["fluid_closure"]["cum_sweat_water_ml"]);
                    assert!(tc>37. && tc<42.5);
                }
            }
        }
    }

    #[test]
    fn matched125_sleep_controls() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            let mut cortisol = Vec::new();
            for wake in [690, 450] {
                let y = step(&e, &json!({"subject":id, "elapsed_seconds":345600,
                    "daily_life":{"enabled":true,"start_hour":20,"schedule":[
                        {"minute":0,"state":"sitting"},{"minute":180,"state":"sleep"},
                        {"minute":wake,"state":"sitting"}]}}));
                let c = &y["circadian_endocrine"];
                cortisol.push(f(c, "cortisol_nmol_l"));
                println!("SLEEP125 {id} {wake} {} {}", c["cortisol_nmol_l"], c["si_circ_sleep"]);
            }
            assert!(cortisol[1] > cortisol[0]);

            let mut indices = Vec::new();
            for short in [false, true] {
                let schedule = if short {
                    json!([{"minute":0,"state":"sitting"},{"minute":60,"state":"sleep"},
                        {"minute":420,"state":"sitting"}])
                } else {
                    json!([{"minute":0,"state":"sleep"},{"minute":420,"state":"sitting"},
                        {"minute":1380,"state":"sleep"}])
                };
                let day = json!({"enabled":true,"start_hour":8,"schedule":schedule});
                let pre = step(&e,&json!({"subject":id,"daily_life":day,"elapsed_seconds":259200,
                    "emit_checkpoint":true,"conservation_bus":{"maintenance_intake":"adaptive"}}));
                let mut g = Vec::new();
                let mut i = Vec::new();
                let mut si = Vec::new();
                for minute in [0, 30, 60, 90, 120] {
                    let post;
                    let y = if minute == 0 {
                        &pre
                    } else {
                        post = step(&e, &json!({"subject":id,"daily_life":day,
                            "checkpoint":pre["life_checkpoint"],"elapsed_seconds":minute*60,
                            "conservation_bus":{"maintenance_intake":"adaptive",
                                "metabolism":{"glucose_model":"two_pool_linear"}},
                            "gi_transit":{"active":true,"meal_kcal":300,"meal_solid_fraction":0.,
                                "digestible_carb_g":75,"meal_water_ml":225}}));
                        &post
                    };
                    let b = &y["conservation_bus"]["snapshot"];
                    let x = &b["stocks"];
                    g.push(f(&b["derived"], "glucose_mg_dl"));
                    i.push(f(x, "insulin_plasma_pmol") / f(x, "plasma_volume_l"));
                    si.push(f(&y["circadian_endocrine"], "si_circ_sleep"));
                }
                let mean = |v:&[f64]| v.iter().sum::<f64>() / v.len() as f64;
                let index = 10000. / (g[0] * (i[0]/6.) * mean(&g) * (mean(&i)/6.)).sqrt();
                println!("OGTT125 {id} {short} {index} {g:?} {i:?} {si:?}");
                indices.push(index);
            }
            assert!(indices[1] < indices[0]);
        }
    }

    #[test]
    fn matched125_split() {
        let e = engine();
        for id in ["female_ref", "male_ref"] {
            for (case, mut q, end) in [
                ("humid", json!({
                    "conservation_bus":{"fluid_closure":{"enabled":true,"insensible_loss":true,
                        "sweat_coupling":true,"water_access":"restricted","ambient_rh_01":0.704}},
                    "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,"air_temp_c":32.,
                        "ambient_rh_01":0.704,"history":[{"start_min":0,"duration_min":45,
                            "mechanical_power_w":150.}]}}
                }), 2700.),
                ("protein", json!({"conservation_bus":{"maintenance_intake":"adaptive",
                    "finite_energy":{"diet_protein_g_day":150.}}}), 172800.),
            ] {
                q["subject"] = json!(id);
                q["emit_checkpoint"] = json!(true);
                q["elapsed_seconds"] = json!(end);
                let whole = step(&e, &q);
                let split = end / 2. + 17.25;
                q["elapsed_seconds"] = json!(split);
                let first = step(&e, &q);
                q["elapsed_seconds"] = json!(0.);
                q["checkpoint"] = first["life_checkpoint"].clone();
                let zero = step(&e, &q);
                assert!(first["conservation_bus"]["snapshot"] == zero["conservation_bus"]["snapshot"],
                    "{id} {case} zero read");
                q["elapsed_seconds"] = json!(end - split);
                q["checkpoint"] = zero["life_checkpoint"].clone();
                let last = step(&e, &q);
                for k in ["snapshot", "renal"] {
                    assert!(whole["conservation_bus"][k] == last["conservation_bus"][k],
                        "{id} {case} {k}");
                }
                if case == "humid" {
                    assert!(whole["systemic_homeostasis_t2"]["heat_loss"] == last["systemic_homeostasis_t2"]["heat_loss"]);
                }
            }
        }
    }

    #[test]
    fn matched125_protein() {
        let e=engine();
        for (id,kg) in [("female_ref",60.),("male_ref",73.)] {
            let mut levels=Vec::new();
            for g in [0.85,1.06,1.63] {
                let r=step(&e, &json!({"subject":id,"horizon_days":119,
                    "conservation_bus":{"maintenance_intake":"adaptive",
                    "finite_energy":{"diet_protein_g_day":(g*kg*100.0_f64).round()/100.}}}));
                let b=&r["conservation_bus"];
                let n=&b["nitrogen_balance"];
                let bun=f(n,"bun_mg_dl");
                println!("PROT125 {id} {g} bun={bun} aa={} urea={} gfr={} flow={} nerr={} cerr={}",
                    n["amino_acid_mmol_l"],n["serum_urea_mmol_l"],
                    b["snapshot"]["derived"]["gfr_ml_min"],b["renal"]["urine_flow_ml_min"],
                    n["max_n_residual_mmol"],n["max_c6_residual_mmol"]);
                levels.push(bun);
                for k in ["max_n_residual_mmol","max_c6_residual_mmol"] {assert!(f(n,k).abs()<1e-12);}
            }
            println!("BUNDIFF125 {id} {}",levels[2]-levels[0]);
            assert!(levels.windows(2).all(|pair|pair[1]>pair[0]));
        }
    }
    #[test]
    fn matched125_independent_phase_and_awakening() {
        for subject in [Subject::FemaleRef, Subject::MaleRef] {
            let at = |h, active, woke| CircadianEndocrineState::REST.modulation(subject, ClockSample {
                has_daily_schedule: active, hour_circ: h, woke_elapsed_min: woke,
                ..Default::default()
            });
            let passive = at(20., false, None);
            assert_eq!((passive.egp_mult, passive.si_circ_sleep, passive.beta_mult), (1., 1., 1.));
            let am = at(8., true, None);
            let pm = at(20., true, None);
            assert_eq!((am.si_circ_sleep, am.beta_mult), (1., 1.));
            assert_eq!((pm.si_circ_sleep, pm.beta_mult), (0.76, 0.73));
            let slow = at(7.75, true, None);
            let pulse = at(7.75, true, Some(45.));
            assert!(pulse.cortisol_nmol_l > slow.cortisol_nmol_l);
            assert_eq!(pulse.egp_mult, slow.egp_mult);
            assert!(at(23., true, None).beta_mult < am.beta_mult);
        }
    }
}
