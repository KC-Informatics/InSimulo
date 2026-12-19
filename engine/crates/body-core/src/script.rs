//! Scripted camera flights for automation (`?script=<name>`). Pure state machine: the app feeds it dt, the camera and
//! whether the scene is ready (nothing missing, nothing pending), and gets events back (checkpoints etc.).

use crate::camera::{CameraState, OrbitCamera};
use crate::scales::BODY_FIT_HEIGHT;
use crate::testscene::{chain_centre, level_size, sites, Site};

/// Home view: whole body fitted to the viewport height.
pub fn home_state(aspect: f64) -> CameraState {
    CameraState::new(crate::math::v3(0.0, 0.9, 0.0), 0.0, 0.0, BODY_FIT_HEIGHT * aspect)
}

/// A view centred on the site's dive-chain item of level `level` at screen width `w`.
pub fn deep_state(site: &Site, level: usize, w: f64, yaw: f64, pitch: f64) -> CameraState {
    CameraState::new(chain_centre(site, level), yaw, pitch, w)
}

#[derive(Clone, Debug)]
pub enum Step {
    Jump(CameraState),
    FlyTo(CameraState),
    Hold(f64),
    /// Wait until the scene reports ready (or give up after the timeout, in seconds).
    WaitReady(f64),
    Orbit { secs: f64, yaw_rate: f64, pitch_rate: f64 },
    Pan { secs: f64, right: f64, up: f64 },
    /// Record a checkpoint (camera state + scene stats are captured by the app).
    Checkpoint(String),
    /// Pause for a screenshot: the app stops the script until `Script::resume()` (or the timeout, seconds).
    Gate(String, f64),
    /// Ask the app to do something (E2: "home", "fly:<name>", "out", "switch:next", "stress_setup" ...). Fires once.
    Action(String),
    /// Wait until the camera flight started by the previous Action has finished (or the timeout, seconds).
    WaitFlight(f64),
}

#[derive(Clone, Debug, PartialEq)]
pub enum Event {
    Checkpoint(String),
    Gate(String),
    /// A scripted Action for the app to carry out.
    Action(String),
    FlightStart,
    FlightEnd,
    Finished,
}

pub struct Script {
    pub name: String,
    pub steps: Vec<Step>,
    idx: usize,
    t: f64,
    entered: bool,
    gate_open: bool,
    pub finished: bool,
    flying: bool,
    pub waited_ready: f64,
}

pub const SCRIPT_NAMES: [&str; 7] = ["deepzoom", "hop", "orbitpan", "fullzoom", "tour", "stress", "heartwall"];

impl Script {
    pub fn new(name: &str, aspect: f64) -> Option<Script> {
        let steps = match name {
            "deepzoom" => deepzoom(aspect),
            "hop" => hop(),
            "orbitpan" => orbitpan(aspect),
            "fullzoom" => fullzoom(aspect),
            "tour" => tour(),
            "stress" => stress(),
            "heartwall" => heartwall(),
            _ => return None,
        };
        Some(Script { name: name.to_string(), steps, idx: 0, t: 0.0, entered: false, gate_open: false, finished: false, flying: false, waited_ready: 0.0 })
    }

    pub fn resume(&mut self) {
        self.gate_open = true;
    }

    pub fn current(&self) -> Option<&Step> {
        self.steps.get(self.idx)
    }

    fn advance(&mut self) {
        self.idx += 1;
        self.t = 0.0;
        self.entered = false;
        self.gate_open = false;
    }

    /// Drive one frame. Returns true while still running.
    pub fn update(&mut self, cam: &mut OrbitCamera, ready: bool, dt: f64, ev: &mut Vec<Event>) -> bool {
        if self.finished {
            return false;
        }
        // loop so zero-duration steps (jump, checkpoint) chain within one frame
        for _ in 0..16 {
            let Some(step) = self.steps.get(self.idx).cloned() else {
                self.finished = true;
                ev.push(Event::Finished);
                return false;
            };
            let first = !self.entered;
            self.entered = true;
            match step {
                Step::Jump(s) => {
                    cam.set_state(s);
                    self.advance();
                }
                Step::FlyTo(s) => {
                    if first {
                        cam.fly_to(s);
                        self.flying = true;
                        ev.push(Event::FlightStart);
                        return true;
                    }
                    if cam.flight.is_none() {
                        self.flying = false;
                        ev.push(Event::FlightEnd);
                        self.advance();
                    } else {
                        return true;
                    }
                }
                Step::Hold(s) => {
                    self.t += dt;
                    
                    if self.t >= s {
                        self.advance();
                    } else {
                        return true;
                    }
                }
                Step::WaitReady(timeout) => {
                    self.t += dt;
                    if ready || self.t >= timeout {
                        self.waited_ready = self.t;
                        self.advance();
                    } else {
                        return true;
                    }
                }
                Step::Orbit { secs, yaw_rate, pitch_rate } => {
                    self.t += dt;
                    cam.orbit(yaw_rate * dt / -0.0055, pitch_rate * dt / 0.0055);
                    if self.t >= secs {
                        self.advance();
                    } else {
                        return true;
                    }
                }
                Step::Pan { secs, right, up } => {
                    self.t += dt;
                    cam.key_pan(right, up, dt);
                    if self.t >= secs {
                        self.advance();
                    } else {
                        return true;
                    }
                }
                Step::Checkpoint(n) => {
                    ev.push(Event::Checkpoint(n));
                    self.advance();
                }
                Step::Action(a) => {
                    ev.push(Event::Action(a));
                    self.advance();
                    // end the frame so the app can act (start a flight, change a layer) before the next step looks
                    return true;
                }
                Step::WaitFlight(timeout) => {
                    self.t += dt;
                    if (!first && cam.flight.is_none()) || self.t >= timeout {
                        if self.flying {
                            self.flying = false;
                            ev.push(Event::FlightEnd);
                        }
                        self.advance();
                    } else {
                        if cam.flight.is_some() && !self.flying {
                            self.flying = true;
                            ev.push(Event::FlightStart);
                        }
                        return true;
                    }
                }
                Step::Gate(n, timeout) => {
                    if first {
                        ev.push(Event::Gate(n));
                    }
                    self.t += dt;
                    if self.gate_open || self.t >= timeout {
                        self.advance();
                    } else {
                        return true;
                    }
                }
            }
        }
        true
    }
}

fn ck(name: &str) -> Vec<Step> {
    vec![Step::WaitReady(6.0), Step::Hold(0.5), Step::Checkpoint(name.to_string()), Step::Gate(name.to_string(), 12.0)]
}

fn ck_body(name: &str) -> Vec<Step> {
    vec![Step::WaitReady(60.0), Step::Hold(0.6), Step::Checkpoint(name.to_string()), Step::Gate(name.to_string(), 20.0)]
}

/// E2: whole body -> heart -> left ventricle -> out -> left kidney -> brain -> knee, then switch subject at the same place.
pub fn tour() -> Vec<Step> {
    let mut v = vec![Step::Action("home".into())];
    v.extend(ck_body("tour_whole"));
    for (act, name) in [
        ("fly:heart", "tour_heart"),
        ("fly:left ventricle", "tour_lv"),
        ("out", "tour_out"),
        ("fly:left kidney", "tour_kidney"),
        ("fly:brain", "tour_brain"),
        ("fly:knee", "tour_knee"),
    ] {
        v.push(Step::Action(act.into()));
        v.push(Step::WaitFlight(12.0));
        v.extend(ck_body(name));
    }
    v.push(Step::Action("switch:next".into()));
    v.extend(ck_body("tour_switched"));
    v
}

/// E2: orbit the whole body with every system visible at the finest LOD the error rule asks for.
pub fn stress() -> Vec<Step> {
    let mut v = vec![Step::Action("home".into()), Step::WaitReady(60.0), Step::Action("stress_setup".into())];
    v.extend(ck_body("stress_start"));
    v.push(Step::Orbit { secs: 6.0, yaw_rate: 1.05, pitch_rate: 0.0 });
    v.push(Step::Orbit { secs: 3.0, yaw_rate: 0.0, pitch_rate: 0.35 });
    v.push(Step::Orbit { secs: 6.0, yaw_rate: -1.05, pitch_rate: 0.0 });
    v.extend(ck_body("stress_end"));
    v
}

/// Screen widths of the E4 heart-wall run: 5 cm down to 50 um.
pub const HEARTWALL_WIDTHS: [(&str, f64); 10] = [
    ("5cm", 5e-2), ("2cm", 2e-2), ("1cm", 1e-2), ("5mm", 5e-3), ("2mm", 2e-3),
    ("1mm", 1e-3), ("500um", 5e-4), ("200um", 2e-4), ("100um", 1e-4), ("50um", 5e-5),
];

/// E4: whole body -> left ventricle -> a point in the middle of its wall at 5 cm -> zoom in steps to 50 um.
/// The app handles `hw:load` (load the generators' fields now), `hw:target` (fly to the wall point) and `hw:w:<metres>` (same focus, new screen width); `ready` for this
/// script also waits for the generator runtime (fields loaded, wanted tiles in).
pub fn heartwall() -> Vec<Step> {
    let mut v = vec![Step::Action("home".into())];
    v.extend(ck_body("hw_whole"));
    v.push(Step::Action("fly:struct:ventricle_l,heart_ventricle_l".into())); // the left ventricle by structure id, both bodies
    v.push(Step::WaitFlight(12.0));
    v.push(Step::Action("hw:load".into()));
    v.extend(ck_body("hw_lv"));
    v.push(Step::Action("hw:target".into()));
    v.push(Step::WaitFlight(12.0));
    v.extend(ck_body("hw_5cm"));
    for (name, w) in HEARTWALL_WIDTHS.iter().skip(1) {
        v.push(Step::Action(format!("hw:w:{w:e}")));
        v.push(Step::WaitFlight(12.0));
        v.extend(ck_body(&format!("hw_{name}")));
    }
    v
}

/// Whole body -> 5 nm at the heart through every decade -> straight back out.
pub fn deepzoom(aspect: f64) -> Vec<Step> {
    let heart = &sites()[0];
    let mut v = vec![Step::Jump(home_state(aspect))];
    v.extend(ck("dz_body"));
    // decades: W = 1 m .. 10 nm, then 5 nm
    let (yaw, pitch) = (0.35, 0.22);
    for d in 0..=8usize {
        let w = 10f64.powi(-(d as i32));
        v.push(Step::FlyTo(deep_state(heart, d, w, yaw, pitch)));
        v.extend(ck(&format!("dz_w{d}")));
    }
    v.push(Step::FlyTo(deep_state(heart, 8, 5e-9, yaw, pitch)));
    v.extend(ck("dz_5nm"));
    v.push(Step::FlyTo(home_state(aspect)));
    v.extend(ck("dz_back"));
    v
}

/// Extra (not in the brief): ONE continuous flight whole body -> 5 nm at the heart and ONE straight back, to measure the
/// NAVIGATION.md "full zoom body -> protein < 3 s, worst frame < 33 ms" budget without per-decade pauses.
pub fn fullzoom(aspect: f64) -> Vec<Step> {
    let heart = &sites()[0];
    let mut v = vec![Step::Jump(home_state(aspect))];
    v.extend(ck("fz_body"));
    v.push(Step::FlyTo(deep_state(heart, 8, 5e-9, 0.35, 0.22)));
    v.extend(ck("fz_5nm"));
    v.push(Step::FlyTo(home_state(aspect)));
    v.extend(ck("fz_back"));
    v
}

/// Deep at the heart -> deep at the left foot -> deep at the brain, no manual zoom-out in between.
pub fn hop() -> Vec<Step> {
    let s = sites();
    let deep = |i: usize| deep_state(&s[i], 8, 5e-9, 0.35, 0.22);
    let mut v = vec![Step::Jump(deep(0))];
    v.extend(ck("hop_heart"));
    v.push(Step::FlyTo(deep(5)));
    v.extend(ck("hop_foot"));
    v.push(Step::FlyTo(deep(2)));
    v.extend(ck("hop_brain"));
    v
}

/// Orbit and pan at 1 m, 1 mm and 100 nm.
pub fn orbitpan(aspect: f64) -> Vec<Step> {
    let heart = &sites()[0];
    let mut v = vec![Step::Jump(home_state(aspect))];
    let stops: [(&str, usize, f64); 3] = [("op_1m", 0, 1.0), ("op_1mm", 2, 1e-3), ("op_100nm", 6, 1e-7)];
    for (name, lvl, w) in stops {
        v.push(Step::Jump(deep_state(heart, lvl, w, 0.2, 0.15)));
        v.push(Step::WaitReady(6.0));
        v.push(Step::Hold(0.3));
        v.push(Step::Checkpoint(format!("{name}_start")));
        v.push(Step::Orbit { secs: 2.5, yaw_rate: 1.0, pitch_rate: 0.25 });
        v.push(Step::Orbit { secs: 1.5, yaw_rate: -1.0, pitch_rate: -0.4 });
        v.push(Step::Pan { secs: 1.5, right: 1.0, up: 0.3 });
        v.push(Step::Pan { secs: 1.5, right: -1.0, up: -0.3 });
        v.push(Step::Hold(0.5));
        v.extend(ck(&format!("{name}_end")));
    }
    let _ = level_size(0);
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(name: &str, ready: bool) -> (Vec<Event>, f64, OrbitCamera) {
        let aspect = 16.0 / 9.0;
        let mut s = Script::new(name, aspect).unwrap();
        let mut cam = OrbitCamera::new(home_state(aspect), aspect);
        let mut ev = vec![];
        let mut t = 0.0;
        let mut n = 0;
        while s.update(&mut cam, ready, 1.0 / 60.0, &mut ev) {
            cam.update(1.0 / 60.0);
            if matches!(s.current(), Some(Step::Gate(..))) {
                s.resume();
            }
            t += 1.0 / 60.0;
            n += 1;
            assert!(n < 100_000, "script {name} does not terminate");
        }
        (ev, t, cam)
    }

    #[test]
    fn deepzoom_reaches_5nm_at_heart_and_returns() {
        let (ev, t, cam) = run("deepzoom", true);
        let names: Vec<_> = ev.iter().filter_map(|e| if let Event::Checkpoint(n) = e { Some(n.clone()) } else { None }).collect();
        assert!(names.contains(&"dz_5nm".to_string()));
        assert_eq!(names.len(), 12, "{names:?}");
        assert!(t < 40.0, "{t}");
        assert!((cam.cur.w() - home_state(16.0 / 9.0).w()).abs() < 1e-9);
    }

    #[test]
    fn hop_visits_three_sites_with_three_flight_events() {
        let (ev, _, cam) = run("hop", true);
        let flights = ev.iter().filter(|e| **e == Event::FlightEnd).count();
        assert_eq!(flights, 2);
        let brain = &sites()[2];
        assert!((cam.cur.focus - crate::testscene::dive_point(brain)).len() < 1e-15);
        assert!((cam.cur.w() - 5e-9).abs() < 1e-18);
    }

    #[test]
    fn orbitpan_runs_three_stops() {
        let (ev, _, _) = run("orbitpan", true);
        let n = ev.iter().filter(|e| matches!(e, Event::Checkpoint(_))).count();
        assert_eq!(n, 6);
    }

    #[test]
    fn wait_ready_times_out() {
        let (ev, _, _) = run("hop", false);
        assert!(ev.contains(&Event::Finished));
    }

    #[test]
    fn tour_emits_actions_in_order_and_finishes() {
        let (ev, _, _) = run("tour", true);
        let acts: Vec<_> = ev.iter().filter_map(|e| if let Event::Action(a) = e { Some(a.clone()) } else { None }).collect();
        assert_eq!(acts, vec!["home", "fly:heart", "fly:left ventricle", "out", "fly:left kidney", "fly:brain", "fly:knee", "switch:next"]);
        assert!(ev.contains(&Event::Finished));
        let cks = ev.iter().filter(|e| matches!(e, Event::Checkpoint(_))).count();
        assert_eq!(cks, 8);
    }

    #[test]
    fn stress_sets_up_then_orbits() {
        let (ev, t, _) = run("stress", true);
        assert!(ev.contains(&Event::Action("stress_setup".into())));
        assert!(t > 15.0 && t < 40.0, "{t}");
    }

    #[test]
    fn heartwall_zooms_through_ten_widths() {
        let (ev, _, _) = run("heartwall", true);
        let acts: Vec<_> = ev.iter().filter_map(|e| if let Event::Action(a) = e { Some(a.clone()) } else { None }).collect();
        assert_eq!(acts.len(), 1 + 1 + 1 + 1 + 9, "{acts:?}");
        assert!(acts.contains(&"hw:target".to_string()));
        assert!(acts.last().unwrap().starts_with("hw:w:5e-5"), "{acts:?}");
        let cks = ev.iter().filter(|e| matches!(e, Event::Checkpoint(_))).count();
        assert_eq!(cks, 3 + 9);
    }

    #[test]
    fn unknown_script_is_none() {
        assert!(Script::new("nope", 1.0).is_none());
        for n in SCRIPT_NAMES {
            assert!(Script::new(n, 1.7).is_some());
        }
    }
}
