//! ILLUSTRATIVE PLACEHOLDER SCENE (provenance tier: illustrative). It is NOT anatomy and will be replaced by real
//! packages. Purpose: prove precision, streaming and "zoom somewhere else".
//!
//! Body frame (contract): metres, +X subject's left, +Y up, +Z front, origin on the floor between the heels, ~1.76 m.
//!
//! Six sites (heart, liver, brain, left biceps, right knee, left foot) each hold a deterministic nested structure with
//! distinct geometry at every decade from 10 cm down to 1 nm. Level k (k = 0..8) has item size 0.1 m * 10^-k. A level-k
//! item contains a lattice of 32 level-(k+1) items (1/10 the size). Level k+1 is generated on demand from an integer
//! address (site, level, child-index path) and a seed, so memory is bounded and returning to a place shows the same
//! thing.
//!
//! Visibility of a level is driven by W/s (screen width over item size): an item is fully solid while W/s >= 3 and
//! dissolves into its children between W/s = 3 and 1.2. Dissolving is a *screen-door interval* (see `Item::lo/hi`),
//! complementary between parent and children, so there are never holes and never double drawing, and a parent whose
//! children are not generated yet simply stays solid (parent-until-ready).

use crate::camera::CameraState;
use crate::math::{quat_axes, smoothstep, v3, V3};
use crate::scene::{pixel_diameter, sphere_visible, Band, SceneTree};
use std::collections::HashMap;

pub const LEVELS: usize = 9;
pub const LATTICE_N: usize = 4;
pub const LATTICE_PITCH: f64 = 0.24;
pub const LATTICE_KEEP_R: f64 = 0.46;
pub const CHILD_RATIO: f64 = 0.1;
/// Dissolve band in W / size.
pub const DISSOLVE_START: f64 = 3.0;
pub const DISSOLVE_END: f64 = 1.2;
/// Children are requested early (prefetch) once W / size drops below this.
pub const PREFETCH_RATIO: f64 = 60.0;
pub const CROSSFADE_S: f64 = 0.15;
/// Items further than this many focus-distances d are dropped (fog hides them anyway).
pub const CULL_D: f64 = 14.0;
pub const MIN_PIXELS: f64 = 1.2;

pub fn level_size(k: usize) -> f64 {
    0.1 * 10f64.powi(-(k as i32))
}

pub const LEVEL_NAMES: [&str; LEVELS] = [
    "organ 10 cm", "organ part 1 cm", "tissue block 1 mm", "tissue unit 100 µm", "cell 10 µm", "organelle 1 µm",
    "assembly 100 nm", "protein 10 nm", "atom cluster 1 nm",
];

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Shape {
    Sphere = 0,
    Cube = 1,
    Cylinder = 2,
    Octa = 3,
}
pub const SHAPE_BY_LEVEL: [Shape; LEVELS] = [
    Shape::Sphere, Shape::Cube, Shape::Cylinder, Shape::Octa, Shape::Sphere, Shape::Cube, Shape::Cylinder, Shape::Octa,
    Shape::Sphere,
];
/// One distinct colour per level (linear-ish RGB).
pub const LEVEL_COLOURS: [[f32; 3]; LEVELS] = [
    [0.90, 0.25, 0.28], // 10 cm  red
    [0.98, 0.60, 0.18], // 1 cm   orange
    [0.96, 0.88, 0.25], // 1 mm   yellow
    [0.55, 0.85, 0.30], // 100 um green
    [0.20, 0.80, 0.62], // 10 um  teal
    [0.25, 0.70, 0.95], // 1 um   sky
    [0.38, 0.45, 0.98], // 100 nm blue
    [0.65, 0.40, 0.95], // 10 nm  violet
    [0.95, 0.45, 0.80], // 1 nm   pink
];

// ---------------------------------------------------------------------------------------------------------------
// hashing

pub fn splitmix(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E3779B97F4A7C15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}
fn unit(h: u64) -> f64 {
    (h >> 11) as f64 / (1u64 << 53) as f64
}

// ---------------------------------------------------------------------------------------------------------------
// body (static layer)

#[derive(Copy, Clone, Debug)]
pub struct BodyPart {
    pub name: &'static str,
    pub centre: V3,
    pub half: V3, // semi-axes, metres
}

pub fn body_parts() -> Vec<BodyPart> {
    let p = |name, c: (f64, f64, f64), h: (f64, f64, f64)| BodyPart { name, centre: v3(c.0, c.1, c.2), half: v3(h.0, h.1, h.2) };
    let mut v = vec![
        p("Head", (0.0, 1.64, 0.0), (0.095, 0.12, 0.105)),
        p("Neck", (0.0, 1.52, 0.0), (0.05, 0.06, 0.05)),
        p("Chest", (0.0, 1.28, 0.0), (0.19, 0.24, 0.11)),
        p("Abdomen", (0.0, 1.02, 0.0), (0.16, 0.14, 0.10)),
        p("Pelvis", (0.0, 0.88, 0.0), (0.17, 0.11, 0.10)),
    ];
    for (side, sx, nm) in [("left", 1.0, 'l'), ("right", -1.0, 'r')] {
        let _ = nm;
        v.push(p(leak(format!("Upper arm ({side})")), (0.25 * sx, 1.30, 0.0), (0.05, 0.15, 0.05)));
        v.push(p(leak(format!("Forearm ({side})")), (0.27 * sx, 1.02, 0.02), (0.04, 0.14, 0.04)));
        v.push(p(leak(format!("Hand ({side})")), (0.28 * sx, 0.82, 0.02), (0.035, 0.07, 0.02)));
        v.push(p(leak(format!("Thigh ({side})")), (0.09 * sx, 0.72, 0.0), (0.085, 0.22, 0.09)));
        v.push(p(leak(format!("Shin ({side})")), (0.09 * sx, 0.36, 0.0), (0.06, 0.2, 0.06)));
        v.push(p(leak(format!("Foot ({side})")), (0.09 * sx, 0.04, 0.05), (0.05, 0.04, 0.12)));
    }
    v
}
fn leak(s: String) -> &'static str {
    Box::leak(s.into_boxed_str())
}

// ---------------------------------------------------------------------------------------------------------------
// sites

#[derive(Clone, Debug)]
pub struct Site {
    pub id: u8,
    pub name: &'static str,
    pub centre: V3,
    /// anisotropic squash of the level-0 organ shape (and its lattice)
    pub squash: V3,
    pub seed: u64,
    /// child-lattice index chosen at levels 1..=8 along the deterministic dive chain
    pub chain: [u8; 8],
}

pub fn sites() -> Vec<Site> {
    let mk = |id: u8, name, c: (f64, f64, f64), sq: (f64, f64, f64)| {
        let seed = splitmix(0xB0D1_0000 + id as u64);
        let mut chain = [0u8; 8];
        for (i, ch) in chain.iter_mut().enumerate() {
            let h = splitmix(seed ^ (i as u64 + 1) * 0x1234_5678_9ABC);
            // central eight cells only (indices with i,j,k in {1,2})
            let (a, b, c) = ((h & 1) as u8 + 1, ((h >> 1) & 1) as u8 + 1, ((h >> 2) & 1) as u8 + 1);
            *ch = a + 4 * b + 16 * c;
        }
        Site { id, name, centre: v3(c.0, c.1, c.2), squash: v3(sq.0, sq.1, sq.2), seed, chain }
    };
    vec![
        mk(0, "Heart", (0.04, 1.31, 0.05), (1.0, 1.15, 0.9)),
        mk(1, "Liver", (-0.08, 1.12, 0.06), (1.5, 0.85, 1.0)),
        mk(2, "Brain", (0.0, 1.66, 0.0), (1.3, 1.0, 1.2)),
        mk(3, "Left biceps", (0.255, 1.30, 0.05), (0.8, 1.5, 0.8)),
        mk(4, "Right knee", (-0.09, 0.50, 0.06), (1.0, 1.0, 1.0)),
        mk(5, "Left foot", (0.09, 0.05, 0.10), (1.0, 0.8, 1.6)),
    ]
}

/// Address of a node in a site's nest. `path[i]` is the lattice index chosen at level i+1.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct NodeAddr {
    pub site: u8,
    pub level: u8,
    pub path: [u8; 8],
}

impl NodeAddr {
    pub fn root(site: u8) -> Self {
        NodeAddr { site, level: 0, path: [0; 8] }
    }
    pub fn child(&self, idx: u8) -> NodeAddr {
        let mut p = self.path;
        p[self.level as usize] = idx;
        NodeAddr { site: self.site, level: self.level + 1, path: p }
    }
    /// The integer tile address as one key.
    pub fn key(&self) -> u64 {
        let mut k = (self.site as u64) << 56 | (self.level as u64) << 52;
        for i in 0..self.level as usize {
            k |= (self.path[i] as u64) << (6 * i);
        }
        k
    }
    pub fn parent(&self) -> Option<NodeAddr> {
        if self.level == 0 {
            return None;
        }
        let mut p = self.path;
        p[self.level as usize - 1] = 0;
        Some(NodeAddr { site: self.site, level: self.level - 1, path: p })
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Child {
    pub idx: u8,
    pub offset: V3,
    pub rot: [f32; 4],
}

fn lattice_cells() -> Vec<(u8, V3)> {
    let mut v = vec![];
    let n = LATTICE_N as i32;
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let o = v3(
                    (i as f64 - 1.5) * LATTICE_PITCH,
                    (j as f64 - 1.5) * LATTICE_PITCH,
                    (k as f64 - 1.5) * LATTICE_PITCH,
                );
                if o.len() <= LATTICE_KEEP_R {
                    v.push(((i + 4 * j + 16 * k) as u8, o));
                }
            }
        }
    }
    v
}

fn random_quat(h: u64) -> [f32; 4] {
    // Shoemake uniform random rotation
    let (u1, u2, u3) = (unit(splitmix(h)), unit(splitmix(h ^ 0x55)), unit(splitmix(h ^ 0xAA)));
    let (s1, s2) = ((1.0 - u1).sqrt(), u1.sqrt());
    let t = std::f64::consts::TAU;
    [
        (s1 * (t * u2).sin()) as f32,
        (s1 * (t * u2).cos()) as f32,
        (s2 * (t * u3).sin()) as f32,
        (s2 * (t * u3).cos()) as f32,
    ]
}

/// Pure function of (site, address): the children of a node, offsets in metres relative to the node centre.
/// This is the "generator": deterministic on every machine, no state.
pub fn generate_children(site: &Site, addr: &NodeAddr) -> Vec<Child> {
    let s = level_size(addr.level as usize);
    let squash = if addr.level == 0 { site.squash } else { v3(1.0, 1.0, 1.0) };
    let mut out = Vec::with_capacity(32);
    for (idx, o) in lattice_cells() {
        let child_addr = addr.child(idx);
        let h = splitmix(site.seed ^ child_addr.key().wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let rot = random_quat(h);
        out.push(Child { idx, offset: v3(o.x * squash.x, o.y * squash.y, o.z * squash.z) * s, rot });
    }
    out
}

/// Centre of the node at `addr` (f64 sum down the chain of offsets).
pub fn node_centre(site: &Site, addr: &NodeAddr) -> V3 {
    let mut a = NodeAddr::root(site.id);
    let mut c = site.centre;
    for l in 0..addr.level as usize {
        let idx = addr.path[l];
        let ch = generate_children(site, &a).into_iter().find(|c| c.idx == idx).expect("valid address");
        c += ch.offset;
        a = a.child(idx);
    }
    c
}

/// Address of the deterministic dive chain at `level` (0..=8).
pub fn chain_addr(site: &Site, level: usize) -> NodeAddr {
    let mut a = NodeAddr::root(site.id);
    for l in 0..level {
        a = a.child(site.chain[l]);
    }
    a
}

/// World position of the 1 nm item at the end of the dive chain: the "deep" destination of a site.
pub fn dive_point(site: &Site) -> V3 {
    node_centre(site, &chain_addr(site, 8))
}

/// World position of the dive chain's item at `level`.
pub fn chain_centre(site: &Site, level: usize) -> V3 {
    node_centre(site, &chain_addr(site, level))
}

/// Dissolve fraction of a level-k item at screen width W: 0 while W/s >= 3, 1 once W/s <= 1.2.
pub fn dissolve(k: usize, w: f64) -> f64 {
    if k + 1 >= LEVELS {
        return 0.0;
    }
    let ratio = (w / level_size(k)).max(1e-30);
    1.0 - smoothstep(DISSOLVE_END.ln(), DISSOLVE_START.ln(), ratio.ln())
}

// ---------------------------------------------------------------------------------------------------------------
// generator cache with budgeted, prioritised on-demand generation

struct Entry {
    children: Vec<Child>,
    ready_t: f64,
    last_used: u64,
}

pub struct GenCache {
    map: HashMap<NodeAddr, Entry>,
    pending: HashMap<NodeAddr, (f64, u64)>, // priority (smaller = sooner), frame stamp
    pub cap: usize,
    pub frame: u64,
    pub generated_total: u64,
    pub evicted_total: u64,
}

impl GenCache {
    pub fn new(cap: usize) -> Self {
        GenCache { map: HashMap::new(), pending: HashMap::new(), cap, frame: 0, generated_total: 0, evicted_total: 0 }
    }
    pub fn begin_frame(&mut self) {
        self.frame += 1;
    }
    pub fn len(&self) -> usize {
        self.map.len()
    }
    pub fn pending_len(&self) -> usize {
        self.pending.len()
    }
    /// Look up children; marks as used. Returns (children slice, ready time).
    fn get(&mut self, a: &NodeAddr) -> Option<(&[Child], f64)> {
        let f = self.frame;
        self.map.get_mut(a).map(|e| {
            e.last_used = f;
            (e.children.as_slice(), e.ready_t)
        })
    }
    pub fn is_ready(&self, a: &NodeAddr) -> bool {
        self.map.contains_key(a)
    }
    pub fn request(&mut self, a: NodeAddr, prio: f64) {
        if self.map.contains_key(&a) {
            return;
        }
        let f = self.frame;
        self.pending.entry(a).and_modify(|e| *e = (prio.min(e.0), f)).or_insert((prio, f));
    }
    /// Generate the highest-priority pending node. Returns false when nothing is pending. Stale requests (not
    /// re-requested for 3 frames) are dropped.
    pub fn pump_one(&mut self, sites: &[Site], now: f64) -> bool {
        let f = self.frame;
        self.pending.retain(|_, v| v.1 + 3 >= f);
        let best = self.pending.iter().min_by(|a, b| a.1 .0.partial_cmp(&b.1 .0).unwrap()).map(|(k, _)| *k);
        let Some(a) = best else { return false };
        self.pending.remove(&a);
        let children = generate_children(&sites[a.site as usize], &a);
        self.map.insert(a, Entry { children, ready_t: now, last_used: f });
        self.generated_total += 1;
        if self.map.len() > self.cap + self.cap / 8 {
            self.evict();
        }
        true
    }
    fn evict(&mut self) {
        let mut ages: Vec<(u64, NodeAddr)> = self.map.iter().map(|(k, e)| (e.last_used, *k)).collect();
        ages.sort_unstable_by_key(|x| x.0);
        let n_remove = self.map.len() - self.cap;
        for (_, k) in ages.into_iter().take(n_remove) {
            self.map.remove(&k);
            self.evicted_total += 1;
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// the scene and its per-frame traversal

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum ItemKind {
    Body,
    Site,
}

/// One drawable. `lo..hi` is the screen-door interval in [0,1): a fragment is drawn when its noise value is inside.
#[derive(Copy, Clone, Debug)]
pub struct Item {
    pub kind: ItemKind,
    pub centre: V3,
    /// semi-axes in metres, along the rotated axes
    pub half: V3,
    pub rot: [f32; 4],
    pub shape: Shape,
    pub colour: [f32; 3],
    pub lo: f32,
    pub hi: f32,
    pub level: u8,
    pub addr: NodeAddr,
    pub part: u16,
}

impl Item {
    pub fn coverage(&self) -> f64 {
        (self.hi - self.lo) as f64
    }
    pub fn bound_radius(&self) -> f64 {
        self.half.x.max(self.half.y).max(self.half.z) * 1.75
    }
}

#[derive(Copy, Clone, Debug, Default)]
pub struct TravStats {
    pub items: usize,
    pub nodes_expanded: usize,
    /// nodes that wanted their children (they are inside the dissolve zone) but could not have them yet
    pub missing: usize,
    pub requested: usize,
}

pub struct TestScene {
    pub parts: Vec<BodyPart>,
    pub sites: Vec<Site>,
    pub tree: SceneTree,
    pub cache: GenCache,
    pub body_alpha: f64,
}

pub const SITE_PAYLOAD: u32 = 0x1000;

impl TestScene {
    pub fn new(cache_cap: usize) -> Self {
        let parts = body_parts();
        let sites = sites();
        let mut tree = SceneTree::default();
        let root = tree.add(None, "Body", v3(0.0, 0.9, 0.0), 1.3, Band::ALWAYS, u32::MAX);
        for (i, p) in parts.iter().enumerate() {
            let r = p.half.x.max(p.half.y).max(p.half.z) * 1.75;
            tree.add(Some(root), p.name, p.centre, r, Band { w_show: 0.45, w_hide: f64::INFINITY, fade_octaves: 1.0 }, i as u32);
        }
        for s in &sites {
            let r = level_size(0) * 0.5 * s.squash.x.max(s.squash.y).max(s.squash.z) * 1.75;
            tree.add(Some(root), s.name, s.centre, r, Band::ALWAYS, SITE_PAYLOAD + s.id as u32);
        }
        TestScene { parts, sites, tree, cache: GenCache::new(cache_cap), body_alpha: 0.55 }
    }

    pub fn world_bound(&self) -> f64 {
        3.0
    }

    /// Build the visible item list for this frame. Requests missing children (never blocks).
    pub fn collect(&mut self, cam: &CameraState, aspect: f64, height_px: f64, now: f64, out: &mut Vec<Item>) -> TravStats {
        out.clear();
        self.cache.begin_frame();
        let mut st = TravStats::default();
        let d = cam.distance(aspect);
        let max_dist = CULL_D * d;
        let cam_pos = cam.position(aspect);

        // static layer
        let mut hits: Vec<(usize, f64)> = vec![];
        self.tree.visit(cam, aspect, max_dist, &mut |id, wt| hits.push((id, wt)));
        for (id, wt) in hits {
            let n = &self.tree.nodes[id];
            if n.payload == u32::MAX {
                continue;
            }
            if n.payload >= SITE_PAYLOAD {
                let site = n.payload - SITE_PAYLOAD;
                self.expand_site(site as usize, cam, aspect, height_px, now, cam_pos, max_dist, out, &mut st);
            } else {
                let p = self.parts[n.payload as usize];
                let a = (self.body_alpha * wt) as f32;
                if a > 0.0 {
                    out.push(Item {
                        kind: ItemKind::Body,
                        centre: p.centre,
                        half: p.half,
                        rot: [0.0, 0.0, 0.0, 1.0],
                        shape: Shape::Sphere,
                        colour: [0.62, 0.66, 0.74],
                        lo: 0.0,
                        hi: a,
                        level: 0,
                        addr: NodeAddr::root(255),
                        part: n.payload as u16,
                    });
                }
            }
        }
        st.items = out.len();
        st
    }

    #[allow(clippy::too_many_arguments)]
    fn expand_site(&mut self, site_idx: usize, cam: &CameraState, aspect: f64, height_px: f64, now: f64, cam_pos: V3, max_dist: f64, out: &mut Vec<Item>, st: &mut TravStats) {
        let site = self.sites[site_idx].clone();
        let root_half = site.squash * (level_size(0) * 0.5);
        self.expand(&site, NodeAddr::root(site.id), site.centre, root_half, 1.0, cam, aspect, height_px, now, cam_pos, max_dist, out, st);
    }

    /// Emit the node's own solid plus its children. `r` = fraction of the screen-door interval still unclaimed.
    #[allow(clippy::too_many_arguments)]
    fn expand(&mut self, site: &Site, addr: NodeAddr, centre: V3, half: V3, r: f64, cam: &CameraState, aspect: f64, height_px: f64, now: f64, cam_pos: V3, max_dist: f64, out: &mut Vec<Item>, st: &mut TravStats) {
        let k = addr.level as usize;
        let bound = half.x.max(half.y).max(half.z) * 1.75;
        if !sphere_visible(cam, aspect, centre, bound, max_dist) {
            return;
        }
        let z = (centre - cam_pos).dot(cam.basis().forward);
        if k > 0 && pixel_diameter(cam, height_px, bound, z.max(bound * 0.01)) < MIN_PIXELS {
            return;
        }
        st.nodes_expanded += 1;
        let w = cam.w();
        let dis = dissolve(k, w);
        // children
        let mut blend = 0.0;
        if k + 1 < LEVELS {
            let ratio = w / level_size(k);
            if ratio < PREFETCH_RATIO || dis > 0.0 {
                let dist = (centre - cam_pos).len() / cam.distance(aspect);
                let have = self.cache.get(&addr).map(|(_, t)| t);
                match have {
                    Some(t) => blend = ((now - t) / CROSSFADE_S).clamp(0.0, 1.0),
                    None => {
                        self.cache.request(addr, dist);
                        st.requested += 1;
                        if dis > 0.0 {
                            st.missing += 1;
                        }
                    }
                }
            }
        }
        let a = 1.0 - dis * blend; // solid fraction of this node
        let lo = 1.0 - r;
        let hi = 1.0 - r * (1.0 - a);
        if hi > lo + 1e-6 {
            let rot = if k == 0 { [0.0, 0.0, 0.0, 1.0] } else { rot_of(site, &addr) };
            out.push(Item {
                kind: ItemKind::Site,
                centre,
                half,
                rot,
                shape: SHAPE_BY_LEVEL[k],
                colour: LEVEL_COLOURS[k],
                lo: lo as f32,
                hi: hi as f32,
                level: k as u8,
                addr,
                part: site.id as u16,
            });
        }
        let r_next = r * (1.0 - a);
        if r_next > 1e-4 && blend > 0.0 {
            let kids: Vec<Child> = match self.cache.get(&addr) {
                Some((c, _)) => c.to_vec(),
                None => return,
            };
            let cs = level_size(k + 1);
            for c in kids {
                self.expand(site, addr.child(c.idx), centre + c.offset, v3(cs * 0.5, cs * 0.5, cs * 0.5), r_next, cam, aspect, height_px, now, cam_pos, max_dist, out, st);
            }
        }
    }

    /// Run the generator within a work budget: at most `max_nodes` nodes this call.
    pub fn pump(&mut self, max_nodes: usize, now: f64) -> usize {
        let mut n = 0;
        let sites = self.sites.clone();
        while n < max_nodes && self.cache.pump_one(&sites, now) {
            n += 1;
        }
        n
    }
}

fn rot_of(site: &Site, addr: &NodeAddr) -> [f32; 4] {
    let h = splitmix(site.seed ^ addr.key().wrapping_mul(0x9E37_79B9_7F4A_7C15));
    random_quat(h)
}

// ---------------------------------------------------------------------------------------------------------------
// picking and breadcrumbs

/// Exact ray vs the item's real shape (sphere/ellipsoid, box, capped cylinder along local Y, octahedron), in f64.
/// Returns the distance along the (unit) ray to the first surface hit in front of the origin.
pub fn ray_item(o: V3, d: V3, it: &Item) -> Option<f64> {
    let ax = quat_axes(it.rot);
    let rel = o - it.centre;
    let h = [it.half.x, it.half.y, it.half.z];
    // local = R^T v (axes are the images of the local basis vectors), then divide by the half-axes
    let local = |v: V3| -> [f64; 3] {
        [
            (ax[0][0] * v.x + ax[0][1] * v.y + ax[0][2] * v.z) / h[0],
            (ax[1][0] * v.x + ax[1][1] * v.y + ax[1][2] * v.z) / h[1],
            (ax[2][0] * v.x + ax[2][1] * v.y + ax[2][2] * v.z) / h[2],
        ]
    };
    let (ro, rd) = (local(rel), local(d));
    // convex-set clipping: (t_enter, t_exit)
    let (mut t0, mut t1) = (f64::NEG_INFINITY, f64::INFINITY);
    let slab = |n: [f64; 3], off: f64, t0: &mut f64, t1: &mut f64| -> bool {
        // constraint n . (ro + t rd) <= off
        let nd = n[0] * rd[0] + n[1] * rd[1] + n[2] * rd[2];
        let no = n[0] * ro[0] + n[1] * ro[1] + n[2] * ro[2];
        if nd.abs() < 1e-300 {
            return no <= off;
        }
        let t = (off - no) / nd;
        if nd > 0.0 {
            *t1 = t1.min(t);
        } else {
            *t0 = t0.max(t);
        }
        true
    };
    match it.shape {
        Shape::Sphere => {
            let a = rd[0] * rd[0] + rd[1] * rd[1] + rd[2] * rd[2];
            let b = 2.0 * (ro[0] * rd[0] + ro[1] * rd[1] + ro[2] * rd[2]);
            let c = ro[0] * ro[0] + ro[1] * ro[1] + ro[2] * ro[2] - 1.0;
            let disc = b * b - 4.0 * a * c;
            if disc < 0.0 || a == 0.0 {
                return None;
            }
            let s = disc.sqrt();
            t0 = (-b - s) / (2.0 * a);
            t1 = (-b + s) / (2.0 * a);
        }
        Shape::Cube => {
            for i in 0..3 {
                for sgn in [-1.0, 1.0] {
                    let mut n = [0.0; 3];
                    n[i] = sgn;
                    if !slab(n, 1.0, &mut t0, &mut t1) {
                        return None;
                    }
                }
            }
        }
        Shape::Octa => {
            for sx in [-1.0, 1.0] {
                for sy in [-1.0, 1.0] {
                    for sz in [-1.0, 1.0] {
                        if !slab([sx, sy, sz], 1.0, &mut t0, &mut t1) {
                            return None;
                        }
                    }
                }
            }
        }
        Shape::Cylinder => {
            for sgn in [-1.0, 1.0] {
                if !slab([0.0, sgn, 0.0], 1.0, &mut t0, &mut t1) {
                    return None;
                }
            }
            let a = rd[0] * rd[0] + rd[2] * rd[2];
            let b = 2.0 * (ro[0] * rd[0] + ro[2] * rd[2]);
            let c = ro[0] * ro[0] + ro[2] * ro[2] - 1.0;
            if a < 1e-300 {
                if c > 0.0 {
                    return None;
                }
            } else {
                let disc = b * b - 4.0 * a * c;
                if disc < 0.0 {
                    return None;
                }
                let s = disc.sqrt();
                t0 = t0.max((-b - s) / (2.0 * a));
                t1 = t1.min((-b + s) / (2.0 * a));
            }
        }
    }
    if t0 > t1 {
        return None;
    }
    if t0 > 0.0 {
        Some(t0)
    } else if t1 > 0.0 {
        Some(t1)
    } else {
        None
    }
}

/// Nearest hit among items drawn mostly opaque (coverage > 0.5). Returns (t, index).
pub fn pick_ray(items: &[Item], o: V3, d: V3) -> Option<(f64, usize)> {
    let mut best: Option<(f64, usize)> = None;
    for (i, it) in items.iter().enumerate() {
        if it.coverage() < 0.5 {
            continue;
        }
        // quick sphere reject
        let rel = it.centre - o;
        let t = rel.dot(d);
        let br = it.bound_radius();
        if (rel - d * t).len2() > br * br || t < -br {
            continue;
        }
        if let Some(t) = ray_item(o, d, it) {
            if best.map(|b| t < b.0).unwrap_or(true) {
                best = Some((t, i));
            }
        }
    }
    best
}

#[derive(Clone, Debug)]
pub struct Crumb {
    pub label: String,
    pub centre: V3,
    /// a good screen width for flying to this crumb
    pub width: f64,
}

/// Breadcrumb for the structure nearest the focus: Body > site > level 1 > ... Chooses the visible item (coverage >
/// 0.5) whose surface is nearest the focus, preferring deeper levels on ties.
pub fn breadcrumb(scene: &TestScene, items: &[Item], focus: V3) -> Vec<Crumb> {
    let mut crumbs = vec![Crumb { label: "Body".into(), centre: v3(0.0, 0.95, 0.0), width: 3.6 }];
    let mut best: Option<(f64, i32, usize)> = None;
    for (i, it) in items.iter().enumerate() {
        if it.coverage() < 0.5 {
            continue;
        }
        let r = it.half.x.max(it.half.y).max(it.half.z);
        let dist = ((it.centre - focus).len() - r).max(0.0);
        let score = (dist / r.max(1e-30), -(it.level as i32));
        let key = (score.0, score.1);
        if best.map(|b| key < (b.0, b.1)).unwrap_or(true) {
            best = Some((key.0, key.1, i));
        }
    }
    let Some((_, _, i)) = best else { return crumbs };
    let it = &items[i];
    match it.kind {
        ItemKind::Body => {
            let p = scene.parts[it.part as usize];
            crumbs.push(Crumb { label: p.name.to_string(), centre: p.centre, width: (p.half.y * 5.0).max(0.1) });
        }
        ItemKind::Site => {
            let site = &scene.sites[it.part as usize];
            let mut a = NodeAddr::root(site.id);
            for l in 0..=it.level as usize {
                if l > 0 {
                    a = a.child(it.addr.path[l - 1]);
                }
                let c = node_centre(site, &a);
                let label = if l == 0 {
                    format!("{} ({})", site.name, LEVEL_NAMES[0])
                } else {
                    format!("{} #{}", LEVEL_NAMES[l], a.path[l - 1])
                };
                crumbs.push(Crumb { label, centre: c, width: level_size(l) * 5.0 });
            }
        }
    }
    crumbs
}

pub fn quat_identity() -> [f32; 4] {
    [0.0, 0.0, 0.0, 1.0]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::camera::CameraState;

    const ASPECT: f64 = 16.0 / 9.0;

    #[test]
    fn six_sites_inside_body_box() {
        let s = sites();
        assert!(s.len() >= 6);
        for a in &s {
            assert!(a.centre.y > 0.0 && a.centre.y < 1.76 && a.centre.x.abs() < 0.4);
            for b in &s {
                if a.id != b.id {
                    assert!((a.centre - b.centre).len() > 0.1, "{} and {} overlap", a.name, b.name);
                }
            }
        }
    }

    #[test]
    fn generator_is_deterministic_and_seamless() {
        let s = sites();
        let a = NodeAddr::root(0).child(5).child(6);
        let c1 = generate_children(&s[0], &a);
        let c2 = generate_children(&s[0], &a);
        assert_eq!(c1.len(), c2.len());
        for (x, y) in c1.iter().zip(c2.iter()) {
            assert_eq!(x.idx, y.idx);
            assert_eq!(x.offset, y.offset);
            assert_eq!(x.rot, y.rot);
        }
        assert_eq!(c1.len(), 32);
        // different node -> different rotations
        let c3 = generate_children(&s[0], &NodeAddr::root(0).child(5).child(9));
        assert_ne!(c1[0].rot, c3[0].rot);
        // children fit inside the parent sphere
        for c in &c1 {
            assert!(c.offset.len() + level_size(3) * 0.87 <= level_size(2) * 0.5 * 1.15 + 1e-12);
        }
    }

    #[test]
    fn address_key_is_unique_and_parent_roundtrips() {
        let mut seen = std::collections::HashSet::new();
        let a = NodeAddr::root(2);
        for i in 0..64u8 {
            for j in 0..64u8 {
                let k = a.child(i).child(j);
                assert!(seen.insert(k.key()), "dup key");
                assert_eq!(k.parent().unwrap(), a.child(i));
            }
        }
        assert_eq!(a.child(3).level, 1);
    }

    #[test]
    fn dive_point_has_each_level_item_around_it() {
        for s in sites() {
            let p = dive_point(&s);
            for l in 0..LEVELS {
                // the chain item at level l contains the final point within its bound
                let c = chain_centre(&s, l);
                let rad = level_size(l) * 0.5 * if l == 0 { 1.6 } else { 1.0 };
                assert!((p - c).len() <= rad * 1.001 + 1e-15, "{} level {l}: {} > {}", s.name, (p - c).len(), rad);
            }
            assert!(p.y > 0.0 && p.y < 1.8);
        }
    }

    #[test]
    fn dissolve_curve() {
        assert_eq!(dissolve(3, level_size(3) * 3.0), 0.0);
        assert_eq!(dissolve(3, level_size(3) * 1000.0), 0.0);
        assert_eq!(dissolve(3, level_size(3) * 1.2), 1.0);
        assert_eq!(dissolve(3, level_size(3) * 0.1), 1.0);
        assert_eq!(dissolve(8, 1e-9), 0.0, "leaf never dissolves");
        let mut prev = 2.0;
        let mut w = level_size(2) * 0.5;
        while w < level_size(2) * 10.0 {
            let x = dissolve(2, w);
            assert!(x <= prev + 1e-12);
            prev = x;
            w *= 1.02;
        }
    }

    fn view_at(site: &Site, level: usize, ratio: f64) -> CameraState {
        CameraState::new(chain_centre(site, level), 0.4, 0.25, level_size(level) * ratio)
    }

    /// Run frames with the pump on until quiescent; return the final items.
    fn settle(sc: &mut TestScene, cam: &CameraState, t: &mut f64) -> (Vec<Item>, TravStats) {
        let mut items = vec![];
        for _ in 0..40 {
            sc.collect(cam, ASPECT, 1080.0, *t, &mut items);
            sc.pump(100000, *t);
            *t += 0.05;
        }
        let st = sc.collect(cam, ASPECT, 1080.0, *t, &mut items);
        (items, st)
    }

    #[test]
    fn coverage_has_no_holes_or_overlaps_along_any_chain() {
        // For each item, [lo,hi) intervals along a chain of ancestors tile [0,1) without gaps or overlaps: a child's lo
        // equals its parent's hi, and a solid leaf-of-view ends at 1 once children are ready.
        let mut sc = TestScene::new(100_000);
        let site = sc.sites[0].clone();
        let mut t = 0.0;
        for lvl in 0..8 {
            for &ratio in &[1.0, 1.5, 2.0, 2.5, 4.0, 8.0, 20.0] {
                let cam = view_at(&site, lvl, ratio);
                let (items, st) = settle(&mut sc, &cam, &mut t);
                assert_eq!(st.missing, 0);
                // group site items by address; the chain item and its parent must join
                let by_addr: std::collections::HashMap<_, _> = items.iter().filter(|i| i.kind == ItemKind::Site && i.part == 0).map(|i| (i.addr, *i)).collect();
                for it in by_addr.values() {
                    if let Some(p) = it.addr.parent() {
                        if let Some(par) = by_addr.get(&p) {
                            assert!((par.hi - it.lo).abs() < 1e-5, "gap between parent hi {} and child lo {}", par.hi, it.lo);
                        }
                    }
                    assert!(it.hi <= 1.0 + 1e-6 && it.lo >= 0.0 && it.hi > it.lo);
                }
            }
        }
    }

    #[test]
    fn every_decade_has_distinct_visible_geometry() {
        let mut sc = TestScene::new(100_000);
        let mut t = 0.0;
        for site in sc.sites.clone() {
            for lvl in 0..LEVELS {
                let cam = view_at(&site, lvl, 5.0);
                let (items, st) = settle(&mut sc, &cam, &mut t);
                assert_eq!(st.missing, 0);
                // the chain item at this level is present, nearly opaque, with the level's colour and shape
                let want = chain_addr(&site, lvl);
                let it = items.iter().find(|i| i.kind == ItemKind::Site && i.addr == want).unwrap_or_else(|| panic!("{} level {lvl} chain item missing", site.name));
                assert!(it.coverage() > 0.95, "{} L{lvl} coverage {}", site.name, it.coverage());
                assert_eq!(it.colour, LEVEL_COLOURS[lvl]);
                assert_eq!(it.shape, SHAPE_BY_LEVEL[lvl]);
                // neighbours at the same level are present too (a lattice, not a lone shape)
                let same: usize = items.iter().filter(|i| i.kind == ItemKind::Site && i.level as usize == lvl && i.part == site.id as u16).count();
                assert!(lvl == 0 || same >= 4, "{} L{lvl}: only {same} items of this level", site.name);
                assert!(items.len() < 20_000, "too many items {}", items.len());
            }
        }
    }

    #[test]
    fn colours_and_shapes_differ_per_level() {
        for a in 0..LEVELS {
            for b in a + 1..LEVELS {
                assert_ne!(LEVEL_COLOURS[a], LEVEL_COLOURS[b]);
            }
        }
        // adjacent levels have different shapes
        for a in 0..LEVELS - 1 {
            assert_ne!(SHAPE_BY_LEVEL[a], SHAPE_BY_LEVEL[a + 1]);
        }
    }

    #[test]
    fn parent_stays_solid_until_children_ready_then_crossfades() {
        let mut sc = TestScene::new(100_000);
        let site = sc.sites[0].clone();
        // look from inside the dissolve zone of level 2 (W/s = 1.3)
        let cam = view_at(&site, 2, 1.3);
        let mut items = vec![];
        // ancestors ready long ago, but level-2 children not generated yet
        sc.cache.request(NodeAddr::root(site.id), 0.0);
        sc.cache.request(chain_addr(&site, 1), 0.0);
        sc.pump(2, -10.0);
        let st = sc.collect(&cam, ASPECT, 1080.0, 0.0, &mut items);
        assert!(st.missing > 0, "should report missing children");
        let parent = items.iter().find(|i| i.addr == chain_addr(&site, 2)).unwrap();
        assert!((parent.hi - 1.0).abs() < 1e-6 && parent.lo.abs() < 1e-6, "parent must be solid while waiting");
        // ready at t=1.0, cross-fade over 150 ms
        sc.pump(1_000_000, 1.0);
        let mut cov = vec![];
        for &t in &[1.0, 1.05, 1.10, 1.16, 1.5] {
            sc.collect(&cam, ASPECT, 1080.0, t, &mut items);
            sc.pump(1_000_000, t);
            let parent = items.iter().find(|i| i.addr == chain_addr(&site, 2)).unwrap();
            cov.push(parent.coverage());
        }
        assert!(cov[0] > 0.999, "{:?}", cov);
        assert!(cov.windows(2).all(|w| w[1] <= w[0] + 1e-6), "monotonic cross-fade {:?}", cov);
        assert!(cov[4] < 0.2, "ends dissolved {:?}", cov);
    }

    #[test]
    fn budgeted_pump_defers_but_never_leaves_holes() {
        let mut sc = TestScene::new(100_000);
        let site = sc.sites[3].clone();
        let mut t = 0.0;
        let cam = view_at(&site, 4, 2.0);
        let mut items = vec![];
        let mut first_missing = 0;
        let mut frames_to_ready = 0;
        for frame in 0..6000 {
            let st = sc.collect(&cam, ASPECT, 1080.0, t, &mut items);
            if frame == 0 {
                first_missing = st.missing;
            }
            // a parent is either solid, or its children cover the dissolved part: intervals are never empty
            for it in items.iter().filter(|i| i.kind == ItemKind::Site) {
                assert!(it.hi > it.lo);
            }
            if st.missing == 0 && sc.cache.pending_len() == 0 {
                frames_to_ready = frame;
                break;
            }
            sc.pump(1, t); // one node per frame only
            t += 1.0 / 60.0;
        }
        assert!(first_missing > 0);
        assert!(frames_to_ready > 5, "the budget must actually defer work ({frames_to_ready})");
        assert!(frames_to_ready > 0 && frames_to_ready < 6000);
    }

    #[test]
    fn cache_is_bounded_and_regenerates_identically() {
        let mut sc = TestScene::new(64);
        let site = sc.sites[0].clone();
        let mut t = 0.0;
        let a = chain_addr(&site, 5);
        let before = node_centre(&site, &a);
        // fly around a lot of places to churn the cache
        for lvl in 0..8 {
            for ratio in [2.0, 3.0, 5.0] {
                let cam = view_at(&site, lvl, ratio);
                let mut items = vec![];
                sc.collect(&cam, ASPECT, 1080.0, t, &mut items);
                sc.pump(1000, t);
                t += 0.1;
                sc.collect(&cam, ASPECT, 1080.0, t, &mut items);
                sc.pump(1000, t);
            }
        }
        assert!(sc.cache.len() <= 64 + 64 / 8 + 1100, "cache {}", sc.cache.len());
        assert!(sc.cache.generated_total > 64, "test must exercise eviction");
        let again = node_centre(&site, &a);
        assert_eq!(before, again);
    }

    #[test]
    fn item_counts_stay_bounded_at_every_depth() {
        let mut sc = TestScene::new(100_000);
        let mut t = 0.0;
        let site = sc.sites[0].clone();
        let mut max_items = 0;
        for lvl in 0..LEVELS {
            for ratio in [1.2, 1.5, 3.0, 8.0, 20.0, 50.0] {
                let cam = view_at(&site, lvl, ratio);
                let (items, _) = settle(&mut sc, &cam, &mut t);
                max_items = max_items.max(items.len());
            }
        }
        assert!(max_items < 12_000, "max items {max_items}");
    }

    #[test]
    fn pick_hits_surface_in_front() {
        let it = Item {
            kind: ItemKind::Site,
            centre: v3(0.21, 1.31, 0.07),
            half: v3(0.5e-9, 0.5e-9, 0.5e-9),
            rot: quat_identity(),
            shape: Shape::Sphere,
            colour: [1.0; 3],
            lo: 0.0,
            hi: 1.0,
            level: 8,
            addr: NodeAddr::root(0),
            part: 0,
        };
        let o = it.centre + v3(0.0, 0.0, 3e-9);
        let (t, i) = pick_ray(&[it], o, v3(0.0, 0.0, -1.0)).unwrap();
        assert_eq!(i, 0);
        // f64 limit: 1.31 m has ulp 2.2e-16 m, so a 3 nm offset carries ~1e-7 relative error
        assert!((t - 2.5e-9).abs() < 1e-12, "t {t}");
        assert!(pick_ray(&[it], o, v3(0.0, 1.0, 0.0)).is_none());
    }

    #[test]
    fn pick_hits_exact_shape_surfaces() {
        let mk = |shape, rot| Item {
            kind: ItemKind::Site,
            centre: v3(0.1, 1.0, 0.2),
            half: v3(1.0, 2.0, 3.0),
            rot,
            shape,
            colour: [1.0; 3],
            lo: 0.0,
            hi: 1.0,
            level: 3,
            addr: NodeAddr::root(0),
            part: 0,
        };
        let id = quat_identity();
        let o = v3(0.1, 1.0, 20.0);
        let dz = v3(0.0, 0.0, -1.0);
        // box: front face at z = 0.2 + 3, ray along -z hits it at 20 - 3.2 = 16.8; a corner ray at (0.9, 1.9) still hits
        let (t, _) = pick_ray(&[mk(Shape::Cube, id)], o, dz).unwrap();
        assert!((t - 16.8).abs() < 1e-9, "{t}");
        let (t, _) = pick_ray(&[mk(Shape::Cube, id)], o + v3(0.95, 1.9, 0.0), dz).unwrap();
        assert!((t - 16.8).abs() < 1e-9, "corner of the box must be pickable: {t}");
        // the sphere/ellipsoid misses the same corner ray
        assert!(pick_ray(&[mk(Shape::Sphere, id)], o + v3(0.95, 1.9, 0.0), dz).is_none());
        // ellipsoid centre ray
        let (t, _) = pick_ray(&[mk(Shape::Sphere, id)], o, dz).unwrap();
        assert!((t - 16.8).abs() < 1e-9);
        // octahedron: front tip at z = 0.2 + 3
        let (t, _) = pick_ray(&[mk(Shape::Octa, id)], o, dz).unwrap();
        assert!((t - 16.8).abs() < 1e-9, "{t}");
        // octahedron is hollow at its corners: a ray through the box corner misses
        assert!(pick_ray(&[mk(Shape::Octa, id)], o + v3(0.9, 1.8, 0.0), dz).is_none());
        // cylinder (axis local Y, half height 2, radius 1 x 3): ray along z hits the side at x=0 -> z = 0.2 + 3
        let (t, _) = pick_ray(&[mk(Shape::Cylinder, id)], o, dz).unwrap();
        assert!((t - 16.8).abs() < 1e-9, "{t}");
        // from above along -y hits the cap at y = 1 + 2
        let (t, _) = pick_ray(&[mk(Shape::Cylinder, id)], v3(0.1, 11.0, 0.2), v3(0.0, -1.0, 0.0)).unwrap();
        assert!((t - 8.0).abs() < 1e-9, "{t}");
        // rotation: 90 degrees about Y swaps x and z half-axes: box front face is now at z = 0.2 + 1
        let s = std::f32::consts::FRAC_1_SQRT_2;
        let (t, _) = pick_ray(&[mk(Shape::Cube, [0.0, s, 0.0, s])], o, dz).unwrap();
        assert!((t - (20.0 - 1.2)).abs() < 1e-6, "{t}");
        // origin inside: returns the exit
        let (t, _) = pick_ray(&[mk(Shape::Cube, id)], v3(0.1, 1.0, 0.2), dz).unwrap();
        assert!((t - 3.0).abs() < 1e-9);
    }

    #[test]
    fn breadcrumb_names_site_and_level() {
        let mut sc = TestScene::new(100_000);
        let mut t = 0.0;
        let site = sc.sites[0].clone();
        let cam = view_at(&site, 4, 5.0);
        let (items, _) = settle(&mut sc, &cam, &mut t);
        let crumbs = breadcrumb(&sc, &items, cam.focus);
        assert_eq!(crumbs[0].label, "Body");
        assert!(crumbs[1].label.starts_with("Heart"), "{:?}", crumbs);
        assert_eq!(crumbs.len(), 2 + 4, "{:?}", crumbs);
        assert!(crumbs.last().unwrap().label.starts_with("cell 10 µm"));
        // whole body view: a body part
        let cam = CameraState::new(v3(0.0, 0.95, 0.0), 0.0, 0.0, 3.6);
        let (items, _) = settle(&mut sc, &cam, &mut t);
        let crumbs = breadcrumb(&sc, &items, cam.focus);
        assert!(crumbs.len() >= 2);
    }
}
