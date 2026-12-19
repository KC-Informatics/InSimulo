//! Range streaming plan: turn "these LOD blocks are wanted" into a few HTTP range requests on `lods.bin`.
//!
//! A block (one LOD of one node) is `vertices*12 + triangles*12` bytes at `offset` in `lods.bin`. Blocks that lie close
//! together on disk are fetched with ONE request: neighbours in the anatomy tree are neighbours in the file (see
//! `pipeline/build_lodpack.py`), so one request for the heart brings in its vessels and ventricles too.
//!
//! Rules (docs/ENGINE_E3.md):
//!  * two blocks go into the same request when the gap between them is at most `MERGE_GAP` (256 KB);
//!  * a request never grows past `MAX_REQUEST` (8 MB) by merging (one block larger than that is sent alone);
//!  * at most `MAX_GROUPS_INFLIGHT` (4) requests are in flight; the next ones are chosen nearest-to-focus first;
//!  * a request whose blocks nobody wants any more (the camera left) is cancelled.

pub const MERGE_GAP: u64 = 256 * 1024;
pub const MAX_REQUEST: u64 = 8 * 1024 * 1024;
pub const MAX_GROUPS_INFLIGHT: usize = 4;
/// Groups the engine keeps handed over to the loader (running + waiting in the loader's own queue). The loader (JS) runs
/// at most `MAX_GROUPS_INFLIGHT` of them on the network and starts the next the moment one finishes, so the pipe never
/// idles for a frame. Waiting groups can be cancelled for free.
pub const GROUP_HANDOVER: usize = 8;

/// Bytes of one raw block: float32 xyz per vertex + uint32 x3 per triangle.
pub fn block_len(vertices: u64, triangles: u64) -> u64 {
    vertices * 12 + triangles * 12
}

#[derive(Clone, Debug, PartialEq)]
pub struct Want {
    pub node: usize,
    pub lod: usize,
    pub offset: u64,
    pub len: u64,
    pub vertices: u64,
    pub triangles: u64,
    /// distance from the camera focus to the node's box, metres (0 = the focus is inside it): smaller = more urgent
    pub dist: f64,
    /// size on screen in pixels (tie-break: bigger first)
    pub px: f64,
}

impl Want {
    pub fn end(&self) -> u64 {
        self.offset + self.len
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Group {
    /// byte range [start, end) of the request
    pub start: u64,
    pub end: u64,
    /// the blocks inside it, ordered by offset
    pub items: Vec<Want>,
}

impl Group {
    pub fn bytes(&self) -> u64 {
        self.end - self.start
    }
    pub fn dist(&self) -> f64 {
        self.items.iter().map(|w| w.dist).fold(f64::INFINITY, f64::min)
    }
    pub fn px(&self) -> f64 {
        self.items.iter().map(|w| w.px).fold(0.0, f64::max)
    }
}

/// Merge wanted blocks into requests and return them in the order they should be sent (nearest to the focus first,
/// then biggest on screen). Duplicated blocks (same offset) are collapsed.
pub fn plan(wants: &[Want], gap: u64, max_bytes: u64) -> Vec<Group> {
    let mut v: Vec<&Want> = wants.iter().collect();
    v.sort_by(|a, b| a.offset.cmp(&b.offset).then(a.node.cmp(&b.node)).then(a.lod.cmp(&b.lod)));
    v.dedup_by(|b, a| a.offset == b.offset);
    let mut out: Vec<Group> = vec![];
    for w in v {
        if let Some(g) = out.last_mut() {
            if w.offset <= g.end + gap && w.end().max(g.end) - g.start <= max_bytes {
                g.end = g.end.max(w.end());
                g.items.push(w.clone());
                continue;
            }
        }
        out.push(Group { start: w.offset, end: w.end(), items: vec![w.clone()] });
    }
    out.sort_by(|a, b| {
        a.dist().partial_cmp(&b.dist()).unwrap_or(std::cmp::Ordering::Equal).then(b.px().partial_cmp(&a.px()).unwrap_or(std::cmp::Ordering::Equal))
    });
    out
}

/// Is a request for `[start, end)` that is currently in flight still needed? True when at least one of its blocks is
/// in `wanted` (node, lod) pairs. When it is not needed the loader aborts it.
pub fn still_wanted(items: &[(usize, usize)], wanted: &std::collections::HashSet<(usize, usize)>) -> bool {
    items.iter().any(|i| wanted.contains(i))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn w(node: usize, offset: u64, len: u64, dist: f64) -> Want {
        Want { node, lod: 0, offset, len, vertices: len / 24, triangles: len / 24, dist, px: 10.0 }
    }

    #[test]
    fn handover_is_at_least_the_network_limit() {
        assert!(GROUP_HANDOVER >= MAX_GROUPS_INFLIGHT && MAX_GROUPS_INFLIGHT == 4);
    }

    #[test]
    fn block_length_is_12_bytes_per_vertex_and_per_triangle() {
        assert_eq!(block_len(3445, 6862), 3445 * 12 + 6862 * 12);
    }

    #[test]
    fn adjacent_and_close_blocks_merge_into_one_request() {
        let k = 1024;
        // 0..100k, 100k..200k (adjacent), 400k..500k (gap 200k <= 256k), 900k..950k (gap 400k: separate)
        let g = plan(&[w(1, 0, 100 * k, 1.0), w(2, 100 * k, 100 * k, 1.0), w(3, 400 * k, 100 * k, 1.0), w(4, 900 * k, 50 * k, 1.0)], MERGE_GAP, MAX_REQUEST);
        assert_eq!(g.len(), 2);
        let first = g.iter().find(|x| x.start == 0).unwrap();
        assert_eq!((first.start, first.end), (0, 500 * k));
        assert_eq!(first.items.iter().map(|i| i.node).collect::<Vec<_>>(), vec![1, 2, 3]);
        let second = g.iter().find(|x| x.start == 900 * k).unwrap();
        assert_eq!(second.items.len(), 1);
    }

    #[test]
    fn the_gap_limit_is_inclusive_and_exact() {
        // gap exactly 256 KB merges, 256 KB + 1 does not
        let a = w(1, 0, 1000, 1.0);
        let at_limit = w(2, 1000 + MERGE_GAP, 1000, 1.0);
        let over = w(3, 1000 + MERGE_GAP + 1, 1000, 1.0);
        assert_eq!(plan(&[a.clone(), at_limit], MERGE_GAP, MAX_REQUEST).len(), 1);
        assert_eq!(plan(&[a, over], MERGE_GAP, MAX_REQUEST).len(), 2);
    }

    #[test]
    fn a_request_never_exceeds_the_size_cap_unless_one_block_alone_is_bigger() {
        let mb = 1024 * 1024;
        // ten 3 MB blocks, adjacent: 2 per request (6 MB; a third would make 9 MB > 8 MB)
        let ws: Vec<Want> = (0..10).map(|i| w(i, i as u64 * 3 * mb, 3 * mb, 1.0)).collect();
        let g = plan(&ws, MERGE_GAP, MAX_REQUEST);
        assert!(g.iter().all(|x| x.bytes() <= MAX_REQUEST), "{:?}", g.iter().map(|x| x.bytes()).collect::<Vec<_>>());
        assert_eq!(g.iter().map(|x| x.items.len()).sum::<usize>(), 10);
        assert_eq!(g.len(), 5);
        // one 20 MB block is sent alone, whole
        let g = plan(&[w(0, 0, 20 * mb, 1.0), w(1, 20 * mb, 1000, 1.0)], MERGE_GAP, MAX_REQUEST);
        assert_eq!(g.len(), 2);
        assert!(g.iter().any(|x| x.bytes() == 20 * mb));
    }

    #[test]
    fn requests_are_ordered_nearest_to_focus_first_then_biggest() {
        let mut far = w(1, 0, 1000, 0.5);
        far.px = 500.0;
        let near = w(2, 10_000_000, 1000, 0.01);
        let mut near_big = w(3, 20_000_000, 1000, 0.01);
        near_big.px = 900.0;
        let g = plan(&[far, near, near_big], MERGE_GAP, MAX_REQUEST);
        assert_eq!(g.iter().map(|x| x.items[0].node).collect::<Vec<_>>(), vec![3, 2, 1]);
    }

    #[test]
    fn a_merged_group_takes_the_distance_of_its_nearest_block() {
        let g = plan(&[w(1, 0, 1000, 0.9), w(2, 2000, 1000, 0.02), w(3, 50_000_000, 1000, 0.1)], MERGE_GAP, MAX_REQUEST);
        assert_eq!(g.len(), 2);
        assert_eq!(g[0].items.len(), 2, "the group holding the nearest block is first");
        assert!((g[0].dist() - 0.02).abs() < 1e-12);
    }

    #[test]
    fn unsorted_duplicate_and_empty_input() {
        assert!(plan(&[], MERGE_GAP, MAX_REQUEST).is_empty());
        let g = plan(&[w(2, 5000, 1000, 1.0), w(1, 0, 1000, 1.0), w(1, 0, 1000, 1.0)], MERGE_GAP, MAX_REQUEST);
        assert_eq!(g.len(), 1);
        assert_eq!(g[0].items.len(), 2, "same block listed twice is fetched once");
        assert_eq!((g[0].start, g[0].end), (0, 6000));
    }

    #[test]
    fn every_block_is_inside_exactly_one_request_range() {
        // pseudo-random layout; no block lost, none split, every item inside its group's byte range
        let mut s = 12345u64;
        let mut next = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            s >> 33
        };
        let mut off = 0u64;
        let mut ws = vec![];
        for i in 0..500 {
            let len = 1000 + next() % 400_000;
            off += next() % 600_000;
            ws.push(w(i, off, len, (next() % 100) as f64 / 100.0));
            off += len;
        }
        let g = plan(&ws, MERGE_GAP, MAX_REQUEST);
        let mut seen = vec![0; 500];
        for x in &g {
            for i in &x.items {
                assert!(i.offset >= x.start && i.end() <= x.end);
                seen[i.node] += 1;
            }
            assert!(x.bytes() <= MAX_REQUEST || x.items.len() == 1);
            for p in x.items.windows(2) {
                assert!(p[1].offset >= p[0].end(), "blocks of one request do not overlap");
                assert!(p[1].offset - p[0].end() <= MERGE_GAP);
            }
        }
        assert!(seen.iter().all(|&c| c == 1));
    }

    #[test]
    fn still_wanted_is_true_while_any_block_of_the_request_is_wanted() {
        let items = vec![(1, 0), (2, 0), (3, 1)];
        let mut want = std::collections::HashSet::new();
        assert!(!still_wanted(&items, &want));
        want.insert((3, 1));
        assert!(still_wanted(&items, &want));
        want.clear();
        want.insert((3, 0)); // same node, different LOD: not this request's block
        assert!(!still_wanted(&items, &want));
    }
}
