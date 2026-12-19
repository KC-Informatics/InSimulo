//! Sub-allocator for the big GPU vertex / index pages. Pure bookkeeping (offsets in elements), so it is testable
//! natively; the viewer owns the actual `wgpu::Buffer` per page.

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Alloc {
    pub page: u32,
    pub start: u32,
    pub len: u32,
}

pub struct Arena {
    default_cap: u32,
    caps: Vec<u32>,
    free: Vec<Vec<(u32, u32)>>, // per page: (start, len), sorted by start, non-adjacent
    used: u64,
}

impl Arena {
    pub fn new(default_cap: u32) -> Arena {
        Arena { default_cap, caps: vec![], free: vec![], used: 0 }
    }
    pub fn pages(&self) -> usize {
        self.caps.len()
    }
    pub fn page_cap(&self, page: usize) -> u32 {
        self.caps[page]
    }
    /// Elements currently allocated.
    pub fn used(&self) -> u64 {
        self.used
    }
    /// Elements reserved by all pages.
    pub fn capacity(&self) -> u64 {
        self.caps.iter().map(|&c| c as u64).sum()
    }

    /// Allocate `len` elements (best fit over all pages; a new page is added when nothing fits).
    pub fn alloc(&mut self, len: u32) -> Alloc {
        let len = len.max(1);
        let mut best: Option<(usize, usize, u32)> = None;
        for (p, fl) in self.free.iter().enumerate() {
            for (i, &(_, l)) in fl.iter().enumerate() {
                if l >= len && best.map_or(true, |(_, _, bl)| l < bl) {
                    best = Some((p, i, l));
                }
            }
        }
        let (p, i) = match best {
            Some((p, i, _)) => (p, i),
            None => {
                let cap = self.default_cap.max(len);
                self.caps.push(cap);
                self.free.push(vec![(0, cap)]);
                (self.caps.len() - 1, 0)
            }
        };
        let (s, l) = self.free[p][i];
        if l == len {
            self.free[p].remove(i);
        } else {
            self.free[p][i] = (s + len, l - len);
        }
        self.used += len as u64;
        Alloc { page: p as u32, start: s, len }
    }

    pub fn free(&mut self, a: Alloc) {
        self.used -= a.len as u64;
        let fl = &mut self.free[a.page as usize];
        let pos = fl.partition_point(|&(s, _)| s < a.start);
        fl.insert(pos, (a.start, a.len));
        // merge with next, then previous
        if pos + 1 < fl.len() && fl[pos].0 + fl[pos].1 == fl[pos + 1].0 {
            fl[pos].1 += fl[pos + 1].1;
            fl.remove(pos + 1);
        }
        if pos > 0 && fl[pos - 1].0 + fl[pos - 1].1 == fl[pos].0 {
            fl[pos - 1].1 += fl[pos].1;
            fl.remove(pos);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alloc_free_reuse_and_merge() {
        let mut a = Arena::new(100);
        let x = a.alloc(30);
        let y = a.alloc(30);
        let z = a.alloc(30);
        assert_eq!((x.page, x.start, y.start, z.start), (0, 0, 30, 60));
        assert_eq!(a.used(), 90);
        a.free(y);
        a.free(x);
        // x and y merged into one 60 block
        let w = a.alloc(55);
        assert_eq!((w.page, w.start), (0, 0));
        a.free(w);
        a.free(z);
        assert_eq!(a.used(), 0);
        // fully merged back into one range
        let big = a.alloc(100);
        assert_eq!((big.page, big.start), (0, 0));
        assert_eq!(a.pages(), 1);
    }

    #[test]
    fn new_page_when_full_and_oversized_requests() {
        let mut a = Arena::new(100);
        let x = a.alloc(80);
        let y = a.alloc(80);
        assert_eq!((x.page, y.page), (0, 1));
        let big = a.alloc(500);
        assert_eq!(big.page, 2);
        assert_eq!(a.page_cap(2), 500);
        assert_eq!(a.capacity(), 700);
    }

    #[test]
    fn no_overlaps_under_random_churn() {
        let mut a = Arena::new(1000);
        let mut live: Vec<Alloc> = vec![];
        let mut seed = 7u64;
        let mut rnd = |n: u32| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) as u32) % n
        };
        for _ in 0..3000 {
            if live.len() > 20 && rnd(2) == 0 {
                let i = rnd(live.len() as u32) as usize;
                a.free(live.swap_remove(i));
            } else {
                live.push(a.alloc(1 + rnd(120)));
            }
            // check disjointness within pages
            let mut v: Vec<_> = live.iter().map(|x| (x.page, x.start, x.start + x.len)).collect();
            v.sort();
            for w in v.windows(2) {
                if w[0].0 == w[1].0 {
                    assert!(w[0].2 <= w[1].1, "overlap {:?} {:?}", w[0], w[1]);
                }
            }
            for x in &live {
                assert!(x.start + x.len <= a.page_cap(x.page as usize));
            }
        }
        assert_eq!(a.used(), live.iter().map(|x| x.len as u64).sum::<u64>());
    }
}
