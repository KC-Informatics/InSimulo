//! Atlas chamber anchors and one-beat L1 replay from sim/circulation/chamber_pack.py.
//! No assumption that negative signed distance means LV blood: the LV field
//! is a myocardial shell. A port-aware mask identifies its endocardial side.
use serde::Deserialize;
use std::sync::OnceLock;

#[derive(Deserialize, Debug)]
pub struct Cavity {
    origin: [f64; 3],
    step: f64,
    shape: [usize; 3],
    runs: Vec<[usize; 2]>,
}

impl Cavity {
    pub fn contains(&self, p: [f64; 3]) -> bool {
        let mut index = 0;
        for (i, x) in p.into_iter().enumerate() {
            let q = ((x - self.origin[i]) / self.step).round();
            if !(0.0..self.shape[i] as f64).contains(&q) { return false; }
            index = index * self.shape[i] + q as usize;
        }
        let i = self.runs.partition_point(|r| r[1] <= index);
        self.runs.get(i).is_some_and(|r| index >= r[0])
    }
}

#[derive(Deserialize, Debug)]
pub struct Valve {
    pub id: String,
    pub centre: [f32; 3],
    pub normal: [f32; 3],
    pub u: [f32; 3],
    pub v: [f32; 3],
    pub start: [f32; 3],
    pub end: [f32; 3],
    pub bend: [f32; 3],
    samples: Vec<[f32; 3]>,
}

impl Valve {
    /// Effective open area fraction, signed flow (mL/s), net stroke fraction.
    /// Interpolate the last interval to the next stroke, never rewind a beat.
    pub fn at(&self, phase: f32) -> [f32; 3] {
        let n = self.samples.len();
        let t = phase.rem_euclid(1.) * n as f32;
        let i = (t as usize) % n;
        let mut b = self.samples[(i + 1) % n];
        if i + 1 == n { b[2] += 1.; }
        std::array::from_fn(|k| self.samples[i][k] + (b[k] - self.samples[i][k]) * t.fract())
    }
}

#[derive(Deserialize, Debug)]
pub struct Cycle {
    pub subject: String,
    pub beat: f32,
    pub lv: Cavity,
    /// MV, AV, TV, PV, in this order.
    pub valves: [Valve; 4],
}

pub fn cycle(subject: &str) -> Option<&'static Cycle> {
    static F: OnceLock<Cycle> = OnceLock::new();
    static M: OnceLock<Cycle> = OnceLock::new();
    let (slot, json) = match subject {
        "female_ref" => (&F, include_str!("../../../../data/routes/circulation/chambers_female_ref.json")),
        "male_ref" => (&M, include_str!("../../../../data/routes/circulation/chambers_male_ref.json")),
        _ => return None,
    };
    Some(slot.get_or_init(|| serde_json::from_str(json).expect("generated L1 chamber reference")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pressure_valves_and_phase_wrap() {
        assert!(cycle("unknown").is_none());
        for name in ["female_ref", "male_ref"] {
            let c = cycle(name).unwrap();
            assert_eq!(c.subject, name);
            assert!(c.lv.contains(c.valves[0].end.map(f64::from)));
            assert!(!c.lv.contains(c.valves[0].start.map(f64::from)));
            assert!(!c.lv.contains([f64::NAN; 3]));
            for (i, v) in c.valves.iter().enumerate() {
                assert_eq!(v.at(0.), v.at(1.));
                assert!((v.at(0.999999)[2]-1.).abs()<0.0001);
                let axis = |a:[f32;3],b:[f32;3]| (0..3).map(|j|(b[j]-a[j])*v.normal[j]).sum::<f32>();
                assert!(axis(v.start,v.centre)>0. && axis(v.centre,v.end)>0.);
                let mut open=0;
                let mut closed=0;
                for j in 0..1024 {
                    let p=j as f32/1024.;
                    let [area,rate,f]=v.at(p);
                    let other=c.valves[i^1].at(p);
                    assert!((0.0..=1.0).contains(&area));
                    if area>0.8 && rate>50. {
                        assert!(other[0]<0.1);
                        assert!(v.at(p+0.0001)[2] > f);
                        open+=1;
                    }
                    if area<0.01 && other[0]<0.01 { closed+=1; }
                }
                assert!(open>10 && closed>0, "{name} {} {open} {closed}",v.id);
            }
        }
    }

    #[test]
    fn swept_leaflet_envelopes_are_disjoint() {
        for name in ["female_ref", "male_ref"] {
            let c=cycle(name).unwrap();
            for (i,a) in c.valves.iter().enumerate() {
                for b in &c.valves[..i] {
                    let dot=|x:[f32;3],y:[f32;3]| (0..3).map(|k|x[k]*y[k]).sum::<f32>();
                    let d=std::array::from_fn(|k| b.centre[k]-a.centre[k]);
                    let len=dot(d,d).sqrt();
                    let n=d.map(|x| x/len);
                    let reach=|v:&Valve, sign:f32| {
                        let r=dot(v.u,v.u).min(dot(v.v,v.v)).sqrt();
                        dot(v.u,n).hypot(dot(v.v,n))+0.55*r*(sign*dot(v.normal,n)).max(0.)
                    };
                    assert!(reach(a,1.)+reach(b,-1.)<len);
                }
            }
        }
    }
}
