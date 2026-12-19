//! Which tiles are on screen, how strongly a generator is shown, and the cache that keeps what was made.
use std::collections::HashMap;

/// Weight 0..1 of a generator at screen width `w` (metres): 0 outside `[w_show, w_hide]`, cross-fade over 20 % of the
/// band (measured in log10 W) at each end, 1 in the middle.
pub fn band_weight(w: f64, w_show: f64, w_hide: f64) -> f64 {
    if !(w > 0.0) {
        return 0.0;
    }
    let (ls, lh, lw) = (w_show.log10(), w_hide.log10(), w.log10());
    let span = lh - ls;
    if lw <= ls || lw >= lh || span <= 0.0 {
        return 0.0;
    }
    let f = 0.2 * span;
    let s = |x: f64| {
        let t = x.clamp(0.0, 1.0);
        t * t * (3.0 - 2.0 * t)
    };
    s((lw - ls) / f) * s((lh - lw) / f)
}

/// Hysteresis switch for a finer detail level handing off from a coarser one (e.g. L4 under L3):
/// turns on below `0.85 * w_hide` and off above `0.95 * w_hide`. Driving the upper handoff with a
/// time-smoothed binary switch instead of `band_weight`'s wide spatial ramp prevents L4 tiles from
/// freezing at ~50 % IGN screen-door dither when the user stops zooming around 350-500 um.
pub fn finer_band_on(w: f64, w_hide: f64, was_on: bool) -> bool {
    if !(w > 0.0 && w_hide > 0.0) {
        return false;
    }
    if was_on {
        w <= 0.95 * w_hide
    } else {
        w <= 0.85 * w_hide
    }
}

/// The sample block: a view-aligned box centred on the focus, `w` wide, `w / aspect` high, `depth_frac * w` deep.
#[derive(Copy, Clone, Debug)]
pub struct Block {
    pub centre: [f64; 3],
    pub axes: [[f64; 3]; 3], // right, up, forward
    pub half: [f64; 3],
}

impl Block {
    pub fn new(centre: [f64; 3], right: [f64; 3], up: [f64; 3], fwd: [f64; 3], w: f64, aspect: f64, depth_frac: f64) -> Block {
        Block { centre, axes: [right, up, fwd], half: [w * 0.5, w * 0.5 / aspect, w * depth_frac * 0.5] }
    }

    /// The same box grown by `m` on every side.
    pub fn grown(mut self, m: f64) -> Block {
        for h in self.half.iter_mut() {
            *h += m;
        }
        self
    }

    /// Is the oriented box intersecting the tile cube with minimum corner `lo` and edge `e` (separating axis test)?
    pub fn hits_tile(&self, lo: [f64; 3], e: f64) -> bool {
        let tc = [lo[0] + e * 0.5, lo[1] + e * 0.5, lo[2] + e * 0.5];
        let d = [tc[0] - self.centre[0], tc[1] - self.centre[1], tc[2] - self.centre[2]];
        let h = e * 0.5;
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        // axes of the tile (world axes)
        for k in 0..3 {
            let r: f64 = (0..3).map(|i| self.half[i] * self.axes[i][k].abs()).sum();
            if d[k].abs() >= h + r {
                return false;
            }
        }
        // axes of the box
        for i in 0..3 {
            let r: f64 = (0..3).map(|k| h * self.axes[i][k].abs()).sum();
            if dot(d, self.axes[i]).abs() >= self.half[i] + r {
                return false;
            }
        }
        // edge cross products
        for i in 0..3 {
            for k in 0..3 {
                let mut ax = [0.0; 3];
                let mut wk = [0.0; 3];
                wk[k] = 1.0;
                let a = self.axes[i];
                ax[0] = a[1] * wk[2] - a[2] * wk[1];
                ax[1] = a[2] * wk[0] - a[0] * wk[2];
                ax[2] = a[0] * wk[1] - a[1] * wk[0];
                let l2 = dot(ax, ax);
                if l2 < 1e-12 {
                    continue;
                }
                let l = l2.sqrt();
                let proj_d = dot(d, ax).abs() / l;
                let rb: f64 = (0..3).map(|j| self.half[j] * dot(self.axes[j], ax).abs()).sum::<f64>() / l;
                let rt: f64 = (0..3).map(|j| h * ax[j].abs()).sum::<f64>() / l;
                if proj_d > rb + rt {
                    return false;
                }
            }
        }
        true
    }

    /// Tiles of edge `e` touching the block, nearest to the focus first, at most `max` of them (the farthest dropped).
    pub fn tiles(&self, e: f64, max: usize) -> Vec<[i64; 3]> {
        let mut lo = [f64::MAX; 3];
        let mut hi = [f64::MIN; 3];
        for k in 0..3 {
            let r: f64 = (0..3).map(|i| self.half[i] * self.axes[i][k].abs()).sum();
            lo[k] = self.centre[k] - r;
            hi[k] = self.centre[k] + r;
        }
        let i0: Vec<i64> = (0..3).map(|k| (lo[k] / e).floor() as i64).collect();
        let i1: Vec<i64> = (0..3).map(|k| (hi[k] / e).floor() as i64).collect();
        let mut out: Vec<(f64, [i64; 3])> = vec![];
        for i in i0[0]..=i1[0] {
            for j in i0[1]..=i1[1] {
                for k in i0[2]..=i1[2] {
                    let l = [i as f64 * e, j as f64 * e, k as f64 * e];
                    if self.hits_tile(l, e) {
                        let c = [l[0] + e * 0.5 - self.centre[0], l[1] + e * 0.5 - self.centre[1], l[2] + e * 0.5 - self.centre[2]];
                        out.push((c[0] * c[0] + c[1] * c[1] + c[2] * c[2], [i, j, k]));
                    }
                }
            }
        }
        out.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        out.truncate(max);
        out.into_iter().map(|x| x.1).collect()
    }
}

/// Least-recently-used cache with a byte cap. `T` reports its size through the `bytes` given at insert.
pub struct Lru<K: std::hash::Hash + Eq + Clone, T> {
    map: HashMap<K, (T, usize, u64)>,
    pub bytes: usize,
    pub cap: usize,
    tick: u64,
}

impl<K: std::hash::Hash + Eq + Clone, T> Lru<K, T> {
    pub fn new(cap: usize) -> Self {
        Lru { map: HashMap::new(), bytes: 0, cap, tick: 0 }
    }
    pub fn len(&self) -> usize {
        self.map.len()
    }
    pub fn contains(&self, k: &K) -> bool {
        self.map.contains_key(k)
    }
    /// Mark as used this frame and return it.
    pub fn touch(&mut self, k: &K) -> Option<&T> {
        self.tick += 1;
        let t = self.tick;
        self.map.get_mut(k).map(|e| {
            e.2 = t;
            &e.0
        })
    }
    pub fn get(&self, k: &K) -> Option<&T> {
        self.map.get(k).map(|e| &e.0)
    }
    pub fn insert(&mut self, k: K, v: T, bytes: usize) {
        self.tick += 1;
        if let Some(old) = self.map.insert(k, (v, bytes, self.tick)) {
            self.bytes -= old.1;
        }
        self.bytes += bytes;
    }
    /// Drop the least recently used entries (never one in `keep`) until under the cap. Returns the number dropped.
    pub fn evict(&mut self, keep: &dyn Fn(&K) -> bool) -> usize {
        let mut n = 0;
        while self.bytes > self.cap {
            let victim = self.map.iter().filter(|(k, _)| !keep(k)).min_by_key(|(_, e)| e.2).map(|(k, _)| k.clone());
            match victim {
                Some(k) => {
                    let e = self.map.remove(&k).unwrap();
                    self.bytes -= e.1;
                    n += 1;
                }
                None => break,
            }
        }
        n
    }
    pub fn iter(&self) -> impl Iterator<Item = (&K, &T)> {
        self.map.iter().map(|(k, e)| (k, &e.0))
    }
    /// Keep only the entries `f` accepts (an unloaded generator slot takes its tiles with it). Returns the number dropped.
    pub fn retain(&mut self, f: &dyn Fn(&K) -> bool) -> usize {
        let before = self.map.len();
        let mut freed = 0;
        self.map.retain(|k, e| {
            let keep = f(k);
            if !keep {
                freed += e.1;
            }
            keep
        });
        self.bytes -= freed;
        before - self.map.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn band_edges_and_middle() {
        assert_eq!(band_weight(1e-5, 1.2e-4, 1.2e-2), 0.0);
        assert_eq!(band_weight(1.2e-4, 1.2e-4, 1.2e-2), 0.0);
        assert!(band_weight(1e-3, 1.2e-4, 1.2e-2) > 0.999);
        assert_eq!(band_weight(0.1, 1.2e-4, 1.2e-2), 0.0);
        let a = band_weight(1.5e-4, 1.2e-4, 1.2e-2);
        let b = band_weight(2.5e-4, 1.2e-4, 1.2e-2);
        assert!(a > 0.0 && a < b && b < 1.0);
        // monotone through the fade
        let mut p = 0.0;
        for i in 0..200 {
            let w = 1.2e-4 * 10f64.powf(i as f64 * 0.0025);
            let v = band_weight(w, 1.2e-4, 1.2e-2);
            assert!(v + 1e-12 >= p);
            p = v;
        }
    }
    #[test]
    fn l3_l4_handover_is_continuous() {
        // L4 band 1.2e-5..6e-4, L3 band 1.2e-4..1.2e-2: through the overlap the sum of weights never drops to zero
        let mut w = 1.2e-4;
        while w < 6e-4 {
            let s = band_weight(w, 1.2e-4, 1.2e-2) + band_weight(w, 1.2e-5, 6e-4);
            assert!(s > 0.0, "gap at {w}");
            w *= 1.01;
        }
    }
    #[test]
    fn finer_band_switch_has_hysteresis_and_no_midband_stall() {
        let wh = 6e-4;
        // 1 mm: off regardless of previous state
        assert!(!finer_band_on(1e-3, wh, false));
        assert!(!finer_band_on(1e-3, wh, true));
        // 400 um: solidly on (so L4 reaches alpha 1.0 instead of stalling at 0.53 IGN dither)
        assert!(finer_band_on(4e-4, wh, false));
        assert!(finer_band_on(4e-4, wh, true));
        // 540 um (between 0.85*wh=510 um and 0.95*wh=570 um): holds prior state
        assert!(!finer_band_on(5.4e-4, wh, false));
        assert!(finer_band_on(5.4e-4, wh, true));
    }
    #[test]
    fn block_tiles_aligned_box() {
        let b = Block::new([0.5e-3, 0.5e-3, 0.5e-3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1e-3, 1.0, 1.0);
        let t = b.tiles(1e-3, 100);
        assert_eq!(t.len(), 1);
        assert_eq!(t[0], [0, 0, 0]);
        let b2 = Block::new([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1e-3, 1.0, 1.0);
        assert_eq!(b2.tiles(1e-3, 100).len(), 8);
        // negative addresses work and the nearest come first
        let n = b2.tiles(1e-3, 3);
        assert_eq!(n.len(), 3);
    }
    #[test]
    fn rotated_box_not_more_than_cap() {
        let c = (45f64).to_radians().cos();
        let b = Block::new([0.0; 3], [c, 0.0, c], [0.0, 1.0, 0.0], [-c, 0.0, c], 2e-3, 1.7, 0.35);
        let t = b.tiles(1e-4, 200);
        assert!(t.len() <= 200 && !t.is_empty());
    }
    #[test]
    fn lru_evicts_oldest_and_respects_keep() {
        let mut l: Lru<i32, i32> = Lru::new(10);
        l.insert(1, 1, 4);
        l.insert(2, 2, 4);
        l.touch(&1);
        l.insert(3, 3, 4);
        assert_eq!(l.evict(&|_| false), 1);
        assert!(l.contains(&1) && !l.contains(&2) && l.contains(&3));
        l.insert(4, 4, 4);
        l.evict(&|k| *k == 1 || *k == 3 || *k == 4);
        assert_eq!(l.len(), 3);
    }
}
