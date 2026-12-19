//! Heart beat display (sim/circulation/heart_pack.py -> packages/<subject>/circulation/heart_l1.json).
//!
//! The chamber volumes over one beat come from the L1 circulation model; heart_pack.py turns them into a few numbers per
//! sample (base descent left / right, ventricle radial shortening, twist, atrial swelling). Every frame the viewer
//! interpolates them at the flow clock's beat phase (the same clock as the blood-flow streaks) and hands them to the
//! shaders as the `heart` rows of the frame uniform; common.wgsl `heart_disp` moves the vertices of the heart meshes
//! (instance flag 2) and of the vessels near the heart (flag 3, faded out beyond the gate radius) and the flow streaks.

use serde_json::Value;

/// Illustrative excursion (Allen & Kentish 1985, PMID 3900426 for length-tension
/// physiology, not an individual strain measurement). L1 supplies the waveform.
pub const FIBRE_SHORTENING_PEAK: f32 = 1. - 1.8/2.2;
pub fn period_nm(strain:f32)->f32 { 2200. * (1. - strain) }

pub struct HeartBeat {
    pub subject: String,
    pub beat_s: f32,
    apex: [f32; 3],
    axis: [f32; 3],
    len: f32,
    ha: f32,
    rdir: [f32; 3],
    rh: f32,
    la: [f32; 3],
    ra: [f32; 3],
    gate_c: [f32; 3],
    gate_r: f32,
    /// structure ids of the heart's own meshes (full motion)
    pub parts: Vec<String>,
    /// per sample: descent L (m), descent R (m), radial_v, twist_apex (rad), radial_a, twist_base (rad)
    samples: Vec<[f32; 6]>,
}

fn v3(v: &Value) -> Result<[f32; 3], String> {
    let a = v.as_array().ok_or("vec3 expected")?;
    if a.len() != 3 {
        return Err("vec3 expected".into());
    }
    Ok([a[0].as_f64().unwrap_or(0.0) as f32, a[1].as_f64().unwrap_or(0.0) as f32, a[2].as_f64().unwrap_or(0.0) as f32])
}

fn f(v: &Value, k: &str) -> Result<f32, String> {
    v.get(k).and_then(|x| x.as_f64()).map(|x| x as f32).ok_or_else(|| format!("heart: {k} missing"))
}

impl HeartBeat {
    pub fn parse(subject: &str, json: &str) -> Result<HeartBeat, String> {
        let j: Value = serde_json::from_str(json).map_err(|e| e.to_string())?;
        if j.get("format").and_then(|x| x.as_str()) != Some("kc-body-heart v1") {
            return Err("heart: not kc-body-heart v1".into());
        }
        let fr = j.get("frame").ok_or("heart: frame missing")?;
        let g = |k: &str| fr.get(k).ok_or_else(|| format!("heart: frame.{k} missing"));
        let samples: Vec<[f32; 6]> = j
            .get("samples")
            .and_then(|s| s.as_array())
            .ok_or("heart: samples missing")?
            .iter()
            .filter_map(|r| {
                let a = r.as_array()?;
                if a.len() < 6 {
                    return None;
                }
                let mut o = [0f32; 6];
                for k in 0..6 {
                    o[k] = a[k].as_f64()? as f32;
                }
                Some(o)
            })
            .collect();
        if samples.len() < 4 {
            return Err("heart: too few samples".into());
        }
        let parts = j
            .get("parts")
            .and_then(|p| p.as_array())
            .map(|a| a.iter().filter_map(|x| x.as_str().map(String::from)).collect())
            .unwrap_or_default();
        Ok(HeartBeat {
            subject: subject.to_string(),
            beat_s: f(&j,"beat_s")?,
            apex: v3(g("apex")?)?,
            axis: v3(g("axis")?)?,
            len: f(fr, "length_m")?,
            ha: f(fr, "atrial_height")?,
            rdir: v3(g("rdir")?)?,
            rh: f(fr, "rv_blend_m")?,
            la: v3(g("la")?)?,
            ra: v3(g("ra")?)?,
            gate_c: v3(g("gate_centre")?)?,
            gate_r: f(fr, "gate_radius_m")?,
            parts,
            samples,
        })
    }

    pub fn near(&self, p: [f32;4]) -> bool {
        (0..3).map(|i|(p[i]-self.gate_c[i]).powi(2)).sum::<f32>() < (self.gate_r+0.022).powi(2)
    }

    /// Sample values at beat phase 0..1 (linear, wrapping).
    pub fn at(&self, phase: f32) -> [f32; 6] {
        let n = self.samples.len();
        let t = phase.rem_euclid(1.0) * n as f32;
        let i = (t.floor() as usize) % n;
        let k = t - t.floor();
        let (a, b) = (&self.samples[i], &self.samples[(i + 1) % n]);
        let mut o = [0f32; 6];
        for c in 0..6 {
            o[c] = a[c] * (1.0 - k) + b[c] * k;
        }
        o
    }

    /// Heart muscle fibre shortening at `phase` for the tissue views: the ventricle's radial shortening (from the L1 chamber
    /// volumes) over the beat, scaled so its peak is `FIBRE_SHORTENING_PEAK`.
    pub fn fibre_strain(&self, phase: f32) -> f32 {
        let peak = self.samples.iter().map(|s| s[2]).fold(0.0f32, f32::max);
        if peak <= 0.0 {
            return 0.0;
        }
        (self.at(phase)[2] / peak).clamp(0.0, 1.0) * FIBRE_SHORTENING_PEAK
    }

    /// The seven `heart` rows of the frame uniform at `phase`, motion scaled by `amp` (0 = still: gate radius 0 = off).
    pub fn rows(&self, phase: f32, amp: f32) -> [[f32; 4]; 7] {
        if amp <= 0.0 {
            return [[0.0; 4]; 7];
        }
        let s = self.at(phase);
        let (a, u, r) = (self.apex, self.axis, self.rdir);
        [
            [a[0], a[1], a[2], self.len],
            [u[0], u[1], u[2], self.ha],
            [r[0], r[1], r[2], self.rh],
            [s[0] * amp, s[1] * amp, s[2] * amp, s[3] * amp],
            [self.la[0], self.la[1], self.la[2], s[4] * amp],
            [self.ra[0], self.ra[1], self.ra[2], s[5] * amp],
            [self.gate_c[0], self.gate_c[1], self.gate_c[2], self.gate_r],
        ]
    }
}

/// Phase-locked longitudinal section. The camera remains in resting coordinates.
/// The central crown stays at 600 nm from M while the other half-units slide.
/// Four asynchronous stroke opportunities per beat and the duty envelope are
/// illustration controls, not a measured cardiac cross-bridge rate.
pub fn section(
    fu:&mut crate::gpu::BodyFrame, detail:&mut crate::detail::Detail,
    cam:&body_core::camera::CameraState, aspect:f64, node:usize,
    phase:f32, on:bool,
) {
    let f=detail.focus_axis.unwrap_or([1.,0.,0.]);
    let dot=|r:[f32;4]| f[0]*r[0]+f[1]*r[1]+f[2]*r[2];
    let (x,y)=(dot(fu.right),dot(fu.up));
    let l=x.hypot(y);
    let (x,y)=if l>1e-5 {(x/l,y/l)}else{(1.,0.)};
    let origin=detail.section_origin.filter(|(id,_)|*id==node).map_or(cam.focus,|(_,p)|p);
    detail.section_origin=Some((node,origin));
    let p=(cam.focus-origin).arr();
    let coord=|a:[f32;4]|(1e9*(0..3).map(|i|p[i]*a[i] as f64).sum::<f64>()) as f32;
    let (u,v)=(coord(fu.right),coord(fu.up));
    let t=((8e-6-cam.w())/4e-6).clamp(0.,1.) as f32;
    let w=t*t*(3.-2.*t);
    let activation=(detail.heart_strain/FIBRE_SHORTENING_PEAK).clamp(0.,1.);
    let period=period_nm(detail.heart_strain);
    fu.sarc=[
        [(cam.w()*1e9) as f32,aspect as f32,w,period],
        [if on {phase*4.}else{0.},activation*0.31,activation,activation],
        [800.,1000.,80.,14.3],
        [x,y,600.+(x*u+y*v)*period/2200.,x*v-y*u],
        [6.,0.,0.,0.],
    ];
    detail.section_weight=w;
    if w>0.5 {
        detail.readout=Some(format!("Cardiac section diagram · {:.2} µm · Z discs violet · actin teal · myosin gold",period*0.001));
    }
}
