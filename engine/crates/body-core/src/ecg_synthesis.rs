//! Deterministic phase-domain ECG for illustrative adult simulations.
//! LF/HF inspiration: McSharry 12669985. Potassium phenotypes illustrate
//! possible changes (5338052, 18235147), not deterministic clinical rules.
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::f64::consts::TAU;

#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum Rhythm {
    #[default]
    Sinus,
    AtrialFibrillation,
    Pvc,
    AvBlock,
    Torsades,
    // Output phenotypes only. Explicit rhythm requests remain authoritative.
    #[serde(skip_deserializing)]
    SineWave,
    #[serde(skip_deserializing)]
    VentricularFibrillation,
}
#[derive(Clone, Copy, Debug, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Input {
    pub rhythm: Rhythm,
    pub twelve_lead: bool,
}
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub(crate) struct Memory {
    from_us: u32,
    target_us: u32,
    elapsed_us: u64,
}
impl Memory {
    pub fn validate(&self) -> Result<(), String> {
        if !(180000..=3000000).contains(&self.from_us)
            || !(180000..=3000000).contains(&self.target_us)
            || self.elapsed_us > 3_600_000_000
        {
            return Err("invalid QT adaptation state".into());
        }
        Ok(())
    }
    fn rr(self) -> f64 {
        (self.target_us as f64
            + (self.from_us as f64 - self.target_us as f64)
                * (-(self.elapsed_us as f64) / 90e6).exp())
            / 1000.
    }
    pub(crate) fn advance(prior: Option<Self>, rr: f64, dt: u64) -> Self {
        let target_us = (rr * 1000.).round() as u32;
        let mut x = prior.unwrap_or(Self {
            from_us: target_us,
            target_us,
            elapsed_us: 0,
        });
        if x.target_us != target_us {
            x = Self {
                from_us: (x.rr() * 1000.).round() as u32,
                target_us,
                elapsed_us: 0,
            };
        }
        x.elapsed_us = x.elapsed_us.saturating_add(dt).min(3_600_000_000);
        // At the existing one-hour memory limit (40 time constants), the
        // remaining RR error is below one binary64 ULP. Drop the stale
        // origin so settled saves agree across different sampling grids.
        if x.elapsed_us == 3_600_000_000 {
            x.from_us = x.target_us;
        }
        x
    }

    // Use the left endpoint of each interval on the mechanical work grid.
    // Consume only the part after the save, retaining the original grid even
    // when the checkpoint falls within a tick. Coalesce constant workloads.
    pub(crate) fn during_work<T: Copy + Default + PartialEq>(
        mut prior: Option<Self>, start: u64, end: u64,
        samples: impl Iterator<Item = (u64, T)>, mut bpm: impl FnMut(T) -> f64,
    ) -> Option<Self> {
        let mut cursor = start;
        let mut held = T::default();
        let mut integrate = |drive, dt| {
            let rr = 60000. / bpm(drive).clamp(20., 300.);
            prior = Some(Self::advance(prior, rr, dt));
        };
        for (at, drive) in samples.take_while(|(t, _)| *t < end) {
            if at > cursor && drive != held {
                integrate(held, at - cursor);
                cursor = at;
            }
            held = drive;
        }
        if cursor < end {
            integrate(held, end - cursor);
        }
        prior
    }
}
const N: usize = 192;
fn bell(x: f64, mean: f64, width: f64) -> f64 {
    let z = (x - mean) / width;
    if z.abs() > 6. {
        0.
    } else {
        (-0.5 * z * z).exp()
    }
}
fn projection(v: [f64; 3]) -> [f64; 12] {
    // Illustrative orthogonal dipole projection. Exact limb identities.
    let [x, y, z] = v;
    let ii = 0.5 * x + 0.8660254037844386 * y;
    [
        x,
        ii,
        ii - x,
        -0.5 * (x + ii),
        x - 0.5 * ii,
        ii - 0.5 * x,
        -0.5 * x + z,
        -0.2 * x + z,
        0.25 * x + z,
        0.7 * x + 0.8 * z,
        x + 0.4 * z,
        x,
    ]
}
fn smooth(x: f64) -> f64 {
    let u = x.clamp(0., 1.);
    u * u * (3. - 2. * u)
}

/// The upstream QTc already includes hypokalaemia, scar and drug effects.
/// Increased K conductance shortens the repolarization component. The
/// square-root extracellular K dependence is a reduced IKr approximation.
/// Retain the adapted sinus interval as a latent model parameter when
/// QRS and T merge. It is then unsuitable for waveform measurement.
fn intervals(qtc: f64, k: f64, adapted_rr: f64, rr: f64, qrs: f64) -> (f64, f64) {
    let conductance = (1. + (k - 5.2).max(0.) / 4.2).sqrt();
    let qt = ((86. + (qtc - 86.) / conductance) * (adapted_rr / 1000.).cbrt()).max(qrs + 12.);
    (qt, qt / (rr / 1000.).cbrt())
}

pub(crate) fn evaluate(
    input: Input,
    prior: Option<Memory>,
    dt: u64,
    body: &Value,
    inferior: bool,
) -> (Waveform, Memory) {
    let a = &body["autonomic"];
    let h = &body["acute_clinical"]["heart_arrhythmia_and_thrombus"];
    let muscle = &body["heart"]["current"];
    let bpm = a["baroreflex"]["hr_bpm"]
        .as_f64()
        .unwrap_or(70.)
        .clamp(20., 300.);
    let rr = 60000. / bpm;
    let mem = Memory::advance(prior, rr, dt);
    let upstream_qtc = h["qtc_ms"].as_f64().unwrap_or(410.);
    let k = h["effective_serum_k_mmol_l"].as_f64().unwrap_or(4.2);
    let low = ((3.5 - k) / 1.0).clamp(0., 1.);
    let high = ((k - 5.2) / 2.3).clamp(0., 1.6);
    let scar = (4. * muscle["scar_fraction"].as_f64().unwrap_or(0.)).min(1.);
    let injury = (6. * muscle["necrotic_debris"].as_f64().unwrap_or(0.)).min(1.);
    // Severity describes one possible progression, not a patient-specific
    // prediction. Preserve explicit rhythm challenges and the mild plateau.
    let sine = if input.rhythm == Rhythm::Sinus {
        smooth((k - 7.5) / 0.5)
    } else {
        0.
    };
    let vf = if input.rhythm == Rhythm::Sinus {
        smooth((k - 8.) / 0.75)
    } else {
        0.
    };
    let rhythm = if vf >= 0.5 {
        Rhythm::VentricularFibrillation
    } else if sine >= 0.5 {
        Rhythm::SineWave
    } else {
        input.rhythm
    };
    let af = rhythm == Rhythm::AtrialFibrillation;
    let block = rhythm == Rhythm::AvBlock;
    let pr = if block {
        260.
    } else {
        158. + 70. * high * high
    };
    let p = if af {
        0.
    } else {
        0.13 * ((7. - k) / 1.5).clamp(0., 1.)
    };
    let qrs = 86. + 83. * high.powi(2);
    let (qt, qtc_fridericia_ms) = intervals(upstream_qtc, k, mem.rr(), rr, qrs);
    let width = (rr * 0.057).clamp(25., 54.) * (1. - 0.42 * high.min(1.));
    let t_peak = (qt - 0.42 * qrs - 2.25 * width).max(0.92 * qrs);
    let t_height = 0.31 * (1. - 0.94 * low) + 0.44 * high;
    let u = 0.29 * low;
    let st = 0.20 * injury - 0.095 * scar - 0.14 * low;
    let r = 1. - 0.27 * scar;
    let resp = a["chemoreflex_and_ventilation"]["respiratory_rate_bpm"]
        .as_f64()
        .unwrap_or(15.)
        / 60.;
    // The upstream beat counter can be disabled or perfectly periodic.
    // Supply a small intrinsic fluctuation in that case. Apportion variance
    // between Mayer waves and respiratory sinus arrhythmia using vagal tone.
    let vagal = a["baroreflex"]["parasympathetic_drive"]
        .as_f64()
        .unwrap_or(0.5)
        .clamp(0., 1.);
    let sd = a["hrv"]["sdnn_ms"]
        .as_f64()
        .unwrap_or(0.)
        .max(rr * (0.012 + 0.018 * vagal))
        .min(rr * 0.12);
    let hf_share = 0.25 + 0.5 * vagal;
    let lf_amp = sd * (2. * (1. - hf_share)).sqrt();
    let hf_amp = sd * (2. * hf_share).sqrt();
    // The state is already quantized upstream. Match exact bits, including
    // the adapted RR contribution, and always advance QT memory on a hit.
    type Key = (Rhythm, bool, bool, [u64; 8]);
    thread_local! {
        static WAVES: std::cell::RefCell<std::collections::VecDeque<(Key, Waveform)>> =
            const {std::cell::RefCell::new(std::collections::VecDeque::new())};
    }
    let key = (
        rhythm,
        input.twelve_lead,
        inferior,
        [bpm, qt, k, scar, injury, resp, lf_amp, hf_amp].map(f64::to_bits),
    );
    if let Some(out) = WAVES.with(|waves| {
        waves
            .borrow()
            .iter()
            .find(|(id, _)| *id == key)
            .map(|(_, v)| v.clone())
    }) {
        return (out, mem);
    }
    let mut time = 0.;
    let intervals: [u32; 48] = std::array::from_fn(|i| {
        // Separate beat-to-beat Mayer and respiratory phases. Arrhythmias
        // are explicit rhythm challenges, never draws from a risk score.
        let lf = (TAU * 0.10 * time).sin();
        let hf = (TAU * resp * time + 0.67).sin();
        let t = match rhythm {
            Rhythm::Pvc if i % 6 == 3 => 0.62 * rr,
            Rhythm::Pvc if i % 6 == 4 => 1.38 * rr,
            Rhythm::AtrialFibrillation => {
                rr * (1. + 0.29 * (i as f64 * 2.37).sin() + 0.17 * (i as f64 * 1.39).cos())
            }
            Rhythm::Torsades => 265. + 18. * lf,
            _ => rr + lf_amp * lf + hf_amp * hf,
        };
        time += t / 1000.;
        (1000. * t).round() as u32
    });
    let mut leads = if input.twelve_lead {
        vec![[0i16; N]; 12]
    } else {
        vec![]
    };
    let mut trace = [0i16; N];
    let mut ectopic = [0i16; N];
    let mv = |x: f64| (x * 1000.).round() as i16;
    for i in 0..N {
        let t = i as f64 * rr / N as f64;
        let next = t - rr;
        let vent = |x: f64| {
            -0.16 * bell(x, -qrs * 0.26, qrs * 0.085) + r * bell(x, 0., qrs * 0.115)
                - 0.30 * bell(x, qrs * 0.30, qrs * 0.11)
        };
        let dep = vent(t) + vent(next) + p * bell(next, -(pr - 0.15 * qrs).min(rr * 0.35), 27.);
        let rep = t_height * (bell(t, t_peak, width) + bell(t + rr, t_peak, width))
            + u * bell(t, t_peak + 150., 40.);
        let plateau =
            st / (1. + ((0.48 * qrs - t) / 5.).exp()) / (1. + ((t - t_peak + width) / 12.).exp());
        let mut y = dep + rep;
        if sine > 0. {
            let phase = TAU * t / rr;
            let fused = phase.cos();
            // Superimpose phase-modulated ventricular oscillators as
            // organized activation is lost. This is an illustrative strip.
            let seconds = t / 1000.;
            let coarse = (TAU * 4.7 * seconds + 0.8 * (TAU * 1.7 * seconds).sin()).cos();
            let fine = (TAU * 7.3 * seconds + 1.3).sin();
            y = (1. - sine) * y + sine * ((1. - vf) * fused + vf * (0.72 * coarse + 0.28 * fine));
        }
        if rhythm == Rhythm::Torsades {
            y = (TAU * t / rr).cos();
        }
        let z = 0.25 * ((1. - sine) * dep + sine * y) + if inferior { 0. } else { plateau };
        let shift = if inferior { plateau } else { -0.15 * plateau };
        let xyz = [0.76 * y, (0.62 * y + shift) / 0.8660254037844386, z];
        trace[i] = mv(y + plateau);
        if rhythm == Rhythm::Pvc {
            ectopic[i] =
                mv(1.2 * bell(t, 56., 42.) - 0.7 * bell(t, 142., 49.) - 0.4 * bell(t, 310., 65.));
        }
        if input.twelve_lead {
            for (lead, v) in leads.iter_mut().zip(projection(xyz)) {
                lead[i] = mv(v);
            }
        }
    }
    let out = Waveform {
        bpm,
        ectopic_uv: (rhythm == Rhythm::Pvc).then(|| ectopic.to_vec()),
        hf_hz: resp,
        label: "Model-derived ECG · illustrative",
        lead_order: input.twelve_lead.then_some([
            "I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6",
        ]),
        leads_uv: input
            .twelve_lead
            .then(|| leads.into_iter().map(Vec::from).collect()),
        lf_hz: 0.1,
        p_mv: p,
        pr_ms: (p > 0.).then_some(pr),
        qrs,
        qt,
        qtc_fridericia_ms,
        // QT adapts more slowly than the current beat spacing. The
        // nominal template and all displayed beats must accommodate it.
        // Keep the latent duration, waveform and restart state intact.
        intervals_interpretable: sine == 0. && rhythm != Rhythm::Torsades
            && qt < rr && intervals.iter().all(|&us| qt * 1000. < us as f64),
        sine_wave_fraction: sine * (1. - vf),
        vf_fraction: vf,
        lf_amplitude_ms: lf_amp,
        hf_amplitude_ms: hf_amp,
        r_height: r,
        rhythm,
        rr,
        rr_us: intervals.to_vec(),
        st,
        t_height,
        t_peak,
        t_width: width,
        trace_uv: trace.to_vec(),
        twist_gain: (rhythm == Rhythm::Torsades)
            .then(|| std::array::from_fn(|i| (TAU * i as f64 / 12.).cos())),
        u_mv: u,
    };
    WAVES.with(|waves| {
        let mut waves = waves.borrow_mut();
        if waves.len() == 16 {
            waves.pop_front();
        }
        waves.push_back((key, out.clone()));
    });
    (out, mem)
}

// Maintain serialized key order for streaming/value byte parity.
#[derive(Clone, Serialize)]
pub(crate) struct Waveform {
    bpm: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    ectopic_uv: Option<Vec<i16>>,
    hf_amplitude_ms: f64,
    hf_hz: f64,
    intervals_interpretable: bool,
    label: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    lead_order: Option<[&'static str; 12]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    leads_uv: Option<Vec<Vec<i16>>>,
    lf_amplitude_ms: f64,
    lf_hz: f64,
    p_mv: f64,
    pr_ms: Option<f64>,
    qrs: f64,
    qt: f64,
    qtc_fridericia_ms: f64,
    #[serde(rename = "rHeight")]
    r_height: f64,
    rhythm: Rhythm,
    rr: f64,
    rr_us: Vec<u32>,
    sine_wave_fraction: f64,
    st: f64,
    #[serde(rename = "tHeight")]
    t_height: f64,
    #[serde(rename = "tPeak")]
    t_peak: f64,
    #[serde(rename = "tWidth")]
    t_width: f64,
    trace_uv: Vec<i16>,
    #[serde(skip_serializing_if = "Option::is_none")]
    twist_gain: Option<[f64; 12]>,
    u_mv: f64,
    vf_fraction: f64,
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn fridericia_tracks_effective_qt_and_replays_exactly() {
        let body = |rate, k| {
            json!({"autonomic":{"baroreflex":{"hr_bpm":rate}},
            "acute_clinical":{"heart_arrhythmia_and_thrombus":{"effective_serum_k_mmol_l":k,"qtc_ms":420.}}})
        };
        let input = Input::default();
        let (rest, m) = evaluate(input, None, 0, &body(72., 4.2), false);
        let (mild, _) = evaluate(input, None, 0, &body(72., 4.6), false);
        assert_eq!(rest.trace_uv, mild.trace_uv);
        assert!(rest.rr_us.windows(2).any(|v| v[0] != v[1]));
        let b = body(110., 7.5);
        let (_, prefix) = evaluate(input, Some(m), 371250, &b, false);
        let (x, s) = evaluate(input, Some(prefix), 19628750, &b, false);
        let (y, t) = evaluate(input, Some(m), 20_000_000, &b, false);
        assert_eq!(s, t);
        assert_eq!(x.qt, y.qt);
        assert_eq!(x.rr_us, y.rr_us);
        assert!(x.qt < rest.qt && x.qrs > rest.qrs);
        assert_eq!(x.qtc_fridericia_ms, x.qt / (x.rr / 1000.).cbrt());
    }

    #[test]
    fn short_ectopic_beat_can_overlap_an_otherwise_separate_qt() {
        let body = json!({"autonomic":{"baroreflex":{"hr_bpm":120.}},
            "acute_clinical":{"heart_arrhythmia_and_thrombus":{"qtc_ms":420.}}});
        let (sinus, before) = evaluate(Input::default(), None, 0, &body, false);
        let (pvc, after) = evaluate(Input { rhythm: Rhythm::Pvc, ..Default::default() },
            None, 0, &body, false);
        assert!(sinus.intervals_interpretable && !pvc.intervals_interpretable);
        assert!(pvc.qt < pvc.rr && pvc.rr_us.iter().any(|&us| us as f64 <= 1000. * pvc.qt));
        assert_eq!(sinus.qt, pvc.qt);
        assert_eq!(before, after);
    }

    #[test]
    fn potassium_fusion_and_vf_are_distinct_illustrative_traces() {
        let signal = |k| {
            evaluate(Input::default(),None,0,&json!({
            "acute_clinical":{"heart_arrhythmia_and_thrombus":{"effective_serum_k_mmol_l":k}}
        }),false).0
        };
        let fused = signal(8.);
        let unstable = signal(8.5);
        assert_eq!(fused.rhythm, Rhythm::SineWave);
        assert_eq!(unstable.rhythm, Rhythm::VentricularFibrillation);
        assert!(!fused.intervals_interpretable && !unstable.intervals_interpretable);
        assert_ne!(fused.trace_uv, unstable.trace_uv);
        assert!(unstable.vf_fraction > 0.5);
        assert_eq!(signal(4.6).rhythm, Rhythm::Sinus);
    }
}
