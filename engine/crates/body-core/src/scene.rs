//! Scene node tree: bounding sphere (f64 centre + radius), a visible band of screen widths, cross-fade weights,
//! and frustum / size culling. Stored anatomy (L0-L2) lives here; generators (L3+) plug in through `payload`.

use crate::camera::CameraState;
use crate::math::{smoothstep, V3};

/// Visible band of screen widths `[w_show, w_hide]`: the node is drawn while the screen width W is inside it.
/// Below `w_show` the node has been replaced by finer detail; above `w_hide` it is too small to be worth drawing.
/// The edges cross-fade over `fade_octaves` octaves of W (smoothstep in log2 W), so nothing pops.
#[derive(Copy, Clone, Debug)]
pub struct Band {
    pub w_show: f64,
    pub w_hide: f64,
    pub fade_octaves: f64,
}

impl Band {
    pub const ALWAYS: Band = Band { w_show: 0.0, w_hide: f64::INFINITY, fade_octaves: 1.0 };
    /// Weight in 0..=1 at screen width `w`.
    pub fn weight(&self, w: f64) -> f64 {
        let lw = w.max(1e-30).log2();
        let lo = if self.w_show > 0.0 {
            smoothstep(self.w_show.log2(), self.w_show.log2() + self.fade_octaves, lw)
        } else {
            1.0
        };
        let hi = if self.w_hide.is_finite() {
            1.0 - smoothstep(self.w_hide.log2() - self.fade_octaves, self.w_hide.log2(), lw)
        } else {
            1.0
        };
        lo * hi
    }
}

pub type NodeId = usize;

#[derive(Clone, Debug)]
pub struct SceneNode {
    pub name: String,
    pub centre: V3,
    pub radius: f64,
    pub band: Band,
    pub parent: Option<NodeId>,
    pub children: Vec<NodeId>,
    /// Opaque handle for the owner of the node (an index into the representation table).
    pub payload: u32,
}

#[derive(Default)]
pub struct SceneTree {
    pub nodes: Vec<SceneNode>,
}

/// Is a sphere (centre c, radius r) potentially visible from the camera? Frustum test + view distance limit.
pub fn sphere_visible(cam: &CameraState, aspect: f64, c: V3, r: f64, max_dist: f64) -> bool {
    let b = cam.basis();
    let rel = c - cam.position(aspect);
    let z = rel.dot(b.forward);
    if z + r < 0.0 || z - r > max_dist {
        return false;
    }
    let ty = cam.tan_half_y();
    let tx = ty * aspect;
    let x = rel.dot(b.right).abs();
    let y = rel.dot(b.up).abs();
    x <= z * tx + r * (1.0 + tx * tx).sqrt() && y <= z * ty + r * (1.0 + ty * ty).sqrt()
}

/// Projected diameter in pixels of a sphere of radius r at forward depth z (screen height `height_px`).
pub fn pixel_diameter(cam: &CameraState, height_px: f64, r: f64, z: f64) -> f64 {
    if z <= 0.0 {
        return f64::INFINITY;
    }
    2.0 * r / (z * 2.0 * cam.tan_half_y()) * height_px
}

impl SceneTree {
    pub fn add(&mut self, parent: Option<NodeId>, name: &str, centre: V3, radius: f64, band: Band, payload: u32) -> NodeId {
        let id = self.nodes.len();
        self.nodes.push(SceneNode { name: name.to_string(), centre, radius, band, parent, children: vec![], payload });
        if let Some(p) = parent {
            self.nodes[p].children.push(id);
        }
        id
    }

    /// Depth-first visit of visible nodes: calls `f(id, weight)` for each node whose band weight is > 0 and whose
    /// bounding sphere passes the frustum test. Children of culled nodes are skipped (parents must bound children).
    pub fn visit<F: FnMut(NodeId, f64)>(&self, cam: &CameraState, aspect: f64, max_dist: f64, f: &mut F) {
        let w = cam.w();
        let mut stack: Vec<NodeId> = self.nodes.iter().enumerate().filter(|(_, n)| n.parent.is_none()).map(|(i, _)| i).collect();
        while let Some(id) = stack.pop() {
            let n = &self.nodes[id];
            if !sphere_visible(cam, aspect, n.centre, n.radius, max_dist) {
                continue;
            }
            let wt = n.band.weight(w);
            if wt > 0.0 {
                f(id, wt);
            }
            stack.extend(n.children.iter().copied());
        }
    }

    pub fn path_to(&self, mut id: NodeId) -> Vec<NodeId> {
        let mut v = vec![id];
        while let Some(p) = self.nodes[id].parent {
            v.push(p);
            id = p;
        }
        v.reverse();
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::v3;

    #[test]
    fn band_weights() {
        let b = Band { w_show: 0.4, w_hide: 10.0, fade_octaves: 1.0 };
        assert_eq!(b.weight(0.3), 0.0);
        assert_eq!(b.weight(0.4), 0.0);
        assert_eq!(b.weight(0.8), 1.0);
        assert_eq!(b.weight(1.0), 1.0);
        assert_eq!(b.weight(10.0), 0.0);
        assert_eq!(b.weight(20.0), 0.0);
        let mid = b.weight(0.4 * 2f64.sqrt());
        assert!((mid - 0.5).abs() < 1e-9, "{mid}");
        // monotonic rise across the lower edge
        let mut prev = -1.0;
        let mut w = 0.4;
        while w < 0.8 {
            let x = b.weight(w);
            assert!(x >= prev);
            prev = x;
            w *= 1.01;
        }
        assert_eq!(Band::ALWAYS.weight(1e-9), 1.0);
        assert_eq!(Band::ALWAYS.weight(100.0), 1.0);
    }

    #[test]
    fn frustum_and_distance_cull() {
        let cam = CameraState::new(v3(0.0, 1.0, 0.0), 0.0, 0.0, 1.0);
        let a = 16.0 / 9.0;
        // focus point is visible
        assert!(sphere_visible(&cam, a, v3(0.0, 1.0, 0.0), 0.01, 100.0));
        // far off to the side
        assert!(!sphere_visible(&cam, a, v3(50.0, 1.0, 0.0), 0.5, 100.0));
        // behind the camera
        assert!(!sphere_visible(&cam, a, v3(0.0, 1.0, 50.0), 0.5, 100.0));
        // big sphere that straddles the edge is kept
        assert!(sphere_visible(&cam, a, v3(2.0, 1.0, 0.0), 1.9, 100.0));
        // distance limit
        assert!(!sphere_visible(&cam, a, v3(0.0, 1.0, -500.0), 0.5, 100.0));
        assert!((pixel_diameter(&cam, 1080.0, 0.5, 1.0) - 1.0 / (2.0 * cam.tan_half_y()) * 1080.0).abs() < 1e-9);
    }

    #[test]
    fn tree_visit_respects_bands_and_culling() {
        let mut t = SceneTree::default();
        let root = t.add(None, "body", v3(0.0, 0.9, 0.0), 1.2, Band::ALWAYS, 0);
        let torso = t.add(Some(root), "torso", v3(0.0, 1.2, 0.0), 0.3, Band { w_show: 0.5, w_hide: f64::INFINITY, fade_octaves: 1.0 }, 1);
        let _foot = t.add(Some(root), "foot", v3(0.09, 0.05, 0.1), 0.1, Band::ALWAYS, 2);
        let cam = CameraState::new(v3(0.0, 1.2, 0.0), 0.0, 0.0, 3.0);
        let mut seen = vec![];
        t.visit(&cam, 16.0 / 9.0, 100.0, &mut |id, w| seen.push((id, w)));
        assert!(seen.iter().any(|&(id, w)| id == torso && w == 1.0));
        // zoom in tight on the torso: torso band fades out, foot is out of the frustum
        let cam = CameraState::new(v3(0.0, 1.2, 0.0), 0.0, 0.0, 0.2);
        let mut seen = vec![];
        t.visit(&cam, 16.0 / 9.0, 100.0, &mut |id, w| seen.push((id, w)));
        assert!(!seen.iter().any(|&(id, _)| id == torso));
        assert!(!seen.iter().any(|&(id, _)| id == 2));
        assert_eq!(t.path_to(torso), vec![root, torso]);
    }
}
