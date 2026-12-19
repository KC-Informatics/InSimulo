//! Automatic cutaway: decide which structures between the camera and what the user is looking at get faded out.
//!
//! Per sample ray, the surfaces it crosses are sorted by distance (one entry per structure, its first crossing). The
//! *target* of the ray is the first structure that is "small enough to be what you are looking at": its diameter is at
//! most `K x W` (W = the screen width in metres). Everything the ray crosses before the target that is bigger than that
//! is a *blocker* (skin, then muscle layers, then the rib cage, then lungs ... as you zoom toward the heart), and
//! fades out. If no structure on the ray is small enough, the threshold relaxes to 1.5x the smallest diameter on the
//! ray so the ray still has a target. A pinned structure (selected, or the destination of a fly-to) is the target of
//! every ray that crosses it, which makes "go to the heart" reveal the heart whatever the zoom.
//!
//! Structures that contain the camera (a closed mesh the camera is inside) are blockers too, except the targets.
//! `CutState` adds hysteresis so a structure on the edge of the rule does not flicker.

use std::collections::HashMap;

#[derive(Copy, Clone, Debug)]
pub struct HitInfo {
    pub node: usize,
    pub t: f64,
    pub diam: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct RayCut {
    pub target: Option<usize>,
    pub blockers: Vec<usize>,
    /// The ray crosses the pinned structure: everything in front of it on this ray is a blocker whatever its size.
    pub forced: bool,
    /// The screen-centre ray: its target is what the user is looking at, so it is never cut.
    pub primary: bool,
}

/// Default "looking at" size factor: a structure up to this many screen widths across can be the target.
pub const DEFAULT_K: f64 = 3.0;

pub fn evaluate_ray(hits: &[HitInfo], w: f64, k: f64, pinned: Option<usize>) -> RayCut {
    if hits.is_empty() {
        return RayCut::default();
    }
    let mut h: Vec<HitInfo> = hits.to_vec();
    h.sort_by(|a, b| a.t.partial_cmp(&b.t).unwrap_or(std::cmp::Ordering::Equal));
    let mut thr = k * w;
    let pin_pos = pinned.and_then(|p| h.iter().position(|x| x.node == p));
    let tpos = if let Some(i) = pin_pos {
        i
    } else {
        if !h.iter().any(|x| x.diam <= thr) {
            let m = h.iter().map(|x| x.diam).fold(f64::INFINITY, f64::min);
            thr = thr.max(1.5 * m);
        }
        h.iter().position(|x| x.diam <= thr).unwrap_or(0)
    };
    // a pinned target hides EVERYTHING between it and the camera (ENGINE_E2: "any structure between the camera and the focus")
    let blockers = h[..tpos].iter().filter(|x| pin_pos.is_some() || x.diam > thr).map(|x| x.node).collect();
    RayCut { target: Some(h[tpos].node), blockers, forced: pin_pos.is_some(), primary: false }
}

/// Union of the per-ray blockers and the camera-containing structures, minus every ray's target.
pub fn merge(rays: &[RayCut], inside: &[usize]) -> Vec<usize> {
    // Protected = what is being looked at: the target of the centre ray and of every ray through the pinned structure.
    // Peripheral rays that happen to end on a big structure (a ray grazing the skin) do not protect it.
    let protected: Vec<usize> = rays.iter().filter(|r| r.primary || r.forced).filter_map(|r| r.target).collect();
    let mut out: Vec<usize> = vec![];
    for r in rays {
        for &b in &r.blockers {
            if !protected.contains(&b) && !out.contains(&b) {
                out.push(b);
            }
        }
    }
    for &b in inside {
        if !protected.contains(&b) && !out.contains(&b) {
            out.push(b);
        }
    }
    out.sort_unstable();
    out
}

// ---------------------------------------------------------------------------------------------------------------
// E3: the reveal rule. After a flight to a node, at least `REVEAL_MIN` of what the target covers on screen must show
// the target (or a descendant), whatever stands in front of it.

/// Share of the target's on-screen footprint that must show the target (ENGINE_E3: 60 %).
pub const REVEAL_MIN: f64 = 0.6;

/// One sample ray through the target's screen rectangle: every structure it crosses, (node, t), in any order.
pub type SampleHits = Vec<(usize, f64)>;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Reveal {
    /// samples in the target's screen rectangle
    pub total: usize,
    /// samples whose ray crosses the target at all (the target's footprint inside the rectangle)
    pub footprint: usize,
    /// footprint samples whose first uncut surface is the target (or a descendant)
    pub shown: usize,
    /// shown / footprint: the number the rule is about (1.0 when the target has no footprint)
    pub frac: f64,
    /// shown / total: the strict "share of the bounding rectangle" reading (a thin diagonal structure cannot reach 60 %)
    pub rect: f64,
}

fn first_uncut(hits: &SampleHits, cut: &dyn Fn(usize) -> bool) -> Option<usize> {
    hits.iter().filter(|h| !cut(h.0)).min_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal)).map(|h| h.0)
}

/// Measure the reveal of `is_target` over the samples with the structures in `is_cut` faded out.
pub fn reveal_stats(samples: &[SampleHits], is_cut: &dyn Fn(usize) -> bool, is_target: &dyn Fn(usize) -> bool) -> Reveal {
    let mut r = Reveal { total: samples.len(), ..Default::default() };
    for s in samples {
        if !s.iter().any(|h| is_target(h.0)) {
            continue;
        }
        r.footprint += 1;
        if first_uncut(s, is_cut).map(is_target).unwrap_or(false) {
            r.shown += 1;
        }
    }
    r.frac = if r.footprint == 0 { 1.0 } else { r.shown as f64 / r.footprint as f64 };
    r.rect = if r.total == 0 { 1.0 } else { r.shown as f64 / r.total as f64 };
    r
}

/// Peel the layers in front of the target until the rule holds or nothing in front is left. `already_cut` is what the
/// ordinary cutaway removes. Returns (extra structures to cut, final measurement, rounds used). Each round cuts the
/// first uncut surface of every footprint sample that is not the target.
pub fn plan_reveal(samples: &[SampleHits], is_target: &dyn Fn(usize) -> bool, already_cut: &[usize], min_frac: f64, max_rounds: usize) -> (Vec<usize>, Reveal, usize) {
    let mut cut: std::collections::HashSet<usize> = already_cut.iter().copied().collect();
    let mut extra: Vec<usize> = vec![];
    let mut rounds = 0;
    loop {
        let r = reveal_stats(samples, &|n| cut.contains(&n), is_target);
        if r.frac >= min_frac || rounds >= max_rounds {
            return (extra, r, rounds);
        }
        let mut add: Vec<usize> = vec![];
        for s in samples {
            if !s.iter().any(|h| is_target(h.0)) {
                continue;
            }
            if let Some(n) = first_uncut(s, &|n| cut.contains(&n)) {
                if !is_target(n) && !add.contains(&n) {
                    add.push(n);
                }
            }
        }
        if add.is_empty() {
            return (extra, r, rounds);
        }
        for n in add {
            cut.insert(n);
            extra.push(n);
        }
        rounds += 1;
    }
}

/// Hysteresis: a node stays cut for `hold` seconds after the rule last asked for it.
pub struct CutState {
    last: HashMap<usize, f64>,
    pub hold: f64,
}

impl CutState {
    pub fn new(hold: f64) -> Self {
        CutState { last: HashMap::new(), hold }
    }
    pub fn update(&mut self, now: f64, blockers: &[usize]) {
        for &b in blockers {
            self.last.insert(b, now);
        }
        let hold = self.hold;
        self.last.retain(|_, t| now - *t < hold + 5.0);
    }
    pub fn is_cut(&self, node: usize, now: f64) -> bool {
        self.last.get(&node).map(|t| now - t < self.hold).unwrap_or(false)
    }
    pub fn any(&self, now: f64) -> Vec<usize> {
        self.last.iter().filter(|(_, t)| now - **t < self.hold).map(|(n, _)| *n).collect()
    }
    pub fn clear(&mut self) {
        self.last.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // A ray from the front of the body: skin (1.8 m), rib (0.25), lung (0.3), heart (0.14), spine (0.3)
    fn body() -> Vec<HitInfo> {
        vec![
            HitInfo { node: 0, t: 1.0, diam: 1.8 },
            HitInfo { node: 1, t: 1.2, diam: 0.25 },
            HitInfo { node: 2, t: 1.25, diam: 0.30 },
            HitInfo { node: 3, t: 1.3, diam: 0.14 },
            HitInfo { node: 4, t: 1.5, diam: 0.30 },
        ]
    }

    #[test]
    fn whole_body_view_shows_only_the_skin() {
        let r = evaluate_ray(&body(), 2.0, DEFAULT_K, None);
        assert_eq!(r.target, Some(0));
        assert!(r.blockers.is_empty());
    }

    #[test]
    fn zooming_in_peels_layers_in_order() {
        // W = 0.5 -> thr 1.5: skin too big, rib is the target, skin fades
        let r = evaluate_ray(&body(), 0.5, DEFAULT_K, None);
        assert_eq!((r.target, r.blockers.clone()), (Some(1), vec![0]));
        // W = 0.05 -> thr 0.15: skin, rib, lung fade; heart is the target
        let r = evaluate_ray(&body(), 0.05, DEFAULT_K, None);
        assert_eq!((r.target, r.blockers.clone()), (Some(3), vec![0, 1, 2]));
    }

    #[test]
    fn no_small_structure_relaxes_the_threshold() {
        let hits = vec![HitInfo { node: 0, t: 1.0, diam: 1.8 }, HitInfo { node: 1, t: 1.1, diam: 0.9 }];
        // W = 0.01 -> thr 0.03 < every diameter; relaxes to 1.5*0.9 = 1.35 so the inner one is the target
        let r = evaluate_ray(&hits, 0.01, DEFAULT_K, None);
        assert_eq!(r.target, Some(1));
        assert_eq!(r.blockers, vec![0]);
    }

    #[test]
    fn pinned_structure_is_always_the_target_when_hit() {
        // whole-body zoom but the heart is pinned: everything big in front of it fades, small things stay
        let mut h = body();
        h.insert(2, HitInfo { node: 9, t: 1.22, diam: 0.02 });
        let r = evaluate_ray(&h, 2.0, DEFAULT_K, Some(3));
        assert_eq!(r.target, Some(3));
        assert!(r.forced);
        let mut b = r.blockers.clone();
        b.sort();
        assert_eq!(b, vec![0, 1, 2, 9], "everything in front of the pinned structure fades, small or large");
        let r = evaluate_ray(&h, 0.04, DEFAULT_K, Some(3));
        assert_eq!(r.target, Some(3));
        // pinned not on this ray: ordinary rule
        let r = evaluate_ray(&body(), 0.5, DEFAULT_K, Some(77));
        assert_eq!(r.target, Some(1));
    }

    #[test]
    fn unsorted_input_is_fine_and_empty_input_is_safe() {
        let mut h = body();
        h.reverse();
        assert_eq!(evaluate_ray(&h, 0.05, DEFAULT_K, None).target, Some(3));
        assert_eq!(evaluate_ray(&[], 1.0, DEFAULT_K, None), RayCut::default());
    }

    #[test]
    fn merge_removes_targets_and_adds_containers() {
        let a = evaluate_ray(&body(), 0.05, DEFAULT_K, None); // target 3, blockers 0 1 2
        let mut a = a;
        a.primary = true;
        let b = RayCut { target: Some(1), blockers: vec![0], forced: false, primary: false }; // a peripheral ray that ends on the rib
        let m = merge(&[a, b], &[5, 3]);
        // 3 is the centre ray's target (protected); the rib (1) is only a peripheral target, so it is cut like any blocker
        assert_eq!(m, vec![0, 1, 2, 5]);
    }

    #[test]
    fn hysteresis_holds_then_releases() {
        let mut s = CutState::new(0.4);
        s.update(1.0, &[7, 8]);
        assert!(s.is_cut(7, 1.2) && s.is_cut(8, 1.3));
        s.update(1.3, &[8]);
        assert!(s.is_cut(7, 1.35));
        assert!(!s.is_cut(7, 1.45));
        assert!(s.is_cut(8, 1.65) && !s.is_cut(8, 1.75));
    }

    // --- reveal rule -------------------------------------------------------------------------------------------
    // node ids: 0 skin, 1 sternum, 2 lung, 3 heart (target), 31 a heart vessel (descendant), 9 something behind
    fn tgt(n: usize) -> bool {
        n == 3 || n == 31
    }

    fn column(hs: &[(usize, f64)]) -> SampleHits {
        hs.to_vec()
    }

    #[test]
    fn reveal_is_zero_behind_the_sternum_and_full_once_it_is_cut() {
        // 10 samples: 5 look through skin+sternum+heart, 5 through skin+lung+heart
        let mut s = vec![];
        for _ in 0..5 {
            s.push(column(&[(0, 1.0), (1, 1.1), (3, 1.3)]));
        }
        for _ in 0..5 {
            s.push(column(&[(0, 1.0), (2, 1.1), (3, 1.3)]));
        }
        let r0 = reveal_stats(&s, &|n| n == 0, &tgt); // only the skin is cut
        assert_eq!((r0.footprint, r0.shown), (10, 0));
        assert_eq!(r0.frac, 0.0);
        let r1 = reveal_stats(&s, &|n| n <= 2, &tgt);
        assert_eq!(r1.frac, 1.0);
    }

    #[test]
    fn plan_reveal_does_not_stop_at_the_first_layers() {
        // three layers deep: skin, sternum, pericardium (4) all in front of the heart on every sample
        let s: Vec<SampleHits> = (0..8).map(|_| column(&[(0, 1.0), (1, 1.1), (4, 1.2), (3, 1.3)])).collect();
        let (extra, r, rounds) = plan_reveal(&s, &tgt, &[0], REVEAL_MIN, 16);
        assert!(r.frac >= REVEAL_MIN, "{r:?}");
        assert_eq!(r.frac, 1.0);
        let mut e = extra.clone();
        e.sort();
        assert_eq!(e, vec![1, 4], "the sternum and the pericardium are cut on top of the skin");
        assert_eq!(rounds, 2);
    }

    #[test]
    fn plan_reveal_does_nothing_when_the_rule_already_holds_and_never_cuts_the_target() {
        let s: Vec<SampleHits> = (0..10).map(|_| column(&[(0, 1.0), (3, 1.3), (9, 1.5)])).collect();
        let (extra, r, rounds) = plan_reveal(&s, &tgt, &[0], REVEAL_MIN, 16);
        assert!(extra.is_empty() && rounds == 0 && r.frac == 1.0);
        // a descendant of the target in front of the target's own surface is never a blocker
        let s: Vec<SampleHits> = (0..4).map(|_| column(&[(31, 1.0), (3, 1.2)])).collect();
        let (extra, r, _) = plan_reveal(&s, &tgt, &[], REVEAL_MIN, 16);
        assert!(extra.is_empty() && r.frac == 1.0);
    }

    #[test]
    fn plan_reveal_stops_at_sixty_percent_and_peels_only_what_is_needed() {
        // 10 samples: 4 are behind the sternum (1), 6 are open; 60 % already show the heart -> nothing more is cut
        let mut s: Vec<SampleHits> = vec![];
        for _ in 0..4 {
            s.push(column(&[(1, 1.0), (3, 1.3)]));
        }
        for _ in 0..6 {
            s.push(column(&[(3, 1.3)]));
        }
        let (extra, r, _) = plan_reveal(&s, &tgt, &[], REVEAL_MIN, 16);
        assert!(extra.is_empty());
        assert!((r.frac - 0.6).abs() < 1e-12);
        // 3 open, 7 behind the sternum: 30 % -> the sternum goes
        let mut s: Vec<SampleHits> = vec![];
        for _ in 0..7 {
            s.push(column(&[(1, 1.0), (3, 1.3)]));
        }
        for _ in 0..3 {
            s.push(column(&[(3, 1.3)]));
        }
        let (extra, r, _) = plan_reveal(&s, &tgt, &[], REVEAL_MIN, 16);
        assert_eq!(extra, vec![1]);
        assert_eq!(r.frac, 1.0);
    }

    #[test]
    fn samples_that_miss_the_target_do_not_count_against_it_but_show_in_the_rectangle_share() {
        // a thin diagonal target: 3 of 10 rectangle samples touch it, all 3 are visible
        let mut s: Vec<SampleHits> = vec![];
        for _ in 0..3 {
            s.push(column(&[(3, 1.0)]));
        }
        for _ in 0..7 {
            s.push(column(&[(2, 1.0)]));
        }
        let r = reveal_stats(&s, &|_| false, &tgt);
        assert_eq!((r.total, r.footprint, r.shown), (10, 3, 3));
        assert_eq!(r.frac, 1.0);
        assert!((r.rect - 0.3).abs() < 1e-12);
        // no footprint at all (target not under any sample): the rule is vacuously fine and nothing is cut
        let (extra, r, _) = plan_reveal(&[column(&[(2, 1.0)])], &tgt, &[], REVEAL_MIN, 16);
        assert!(extra.is_empty() && r.frac == 1.0 && r.footprint == 0);
    }

    #[test]
    fn plan_reveal_terminates_when_nothing_in_front_is_left() {
        // the target is hit but is never the first uncut surface because the blocker is "cut" only in name: the
        // blocker is added once, then there is nothing left to add
        let s: Vec<SampleHits> = (0..4).map(|_| column(&[(1, 1.0), (3, 1.3)])).collect();
        let (extra, r, rounds) = plan_reveal(&s, &tgt, &[], 2.0, 16); // impossible target of 200 %
        assert_eq!(extra, vec![1]);
        assert_eq!(r.frac, 1.0);
        assert!(rounds <= 2);
    }
}
