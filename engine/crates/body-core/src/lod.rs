//! Screen-space-error LOD selection.
//!
//! Rule: for a node, the wanted LOD is the COARSEST one whose `max_error_m` is below `err_px` pixels at the node's
//! distance from the camera. One pixel at forward distance z is `px_m = 2 z tan(fovy/2) / H_px` metres, so a LOD with
//! `max_error_m <= err_px * px_m` projects to at most `err_px` pixels of geometric error. LOD files are ordered finest
//! first (lod0 error 0) with error increasing with the index, so "coarsest acceptable" = the largest index passing.

use crate::anatomy::LodInfo;

/// Metres covered by one pixel at forward distance `z`.
pub fn pixel_size(z: f64, tan_half_y: f64, height_px: f64) -> f64 {
    2.0 * z.max(0.0) * tan_half_y / height_px.max(1.0)
}

/// Index of the wanted LOD (see module docs). `z` is the distance to the nearest point of the node.
pub fn choose_lod(lods: &[LodInfo], z: f64, tan_half_y: f64, height_px: f64, err_px: f64) -> usize {
    if lods.is_empty() {
        return 0;
    }
    let budget = err_px * pixel_size(z, tan_half_y, height_px);
    let mut pick = 0;
    for (i, l) in lods.iter().enumerate() {
        if l.max_error_m <= budget {
            pick = i;
        }
    }
    pick
}

/// Distance from point `p` to an axis-aligned box (0 inside).
pub fn dist_to_box(p: crate::math::V3, lo: crate::math::V3, hi: crate::math::V3) -> f64 {
    let dx = (lo.x - p.x).max(0.0).max(p.x - hi.x);
    let dy = (lo.y - p.y).max(0.0).max(p.y - hi.y);
    let dz = (lo.z - p.z).max(0.0).max(p.z - hi.z);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::v3;

    fn lods() -> Vec<LodInfo> {
        [(100000, 0.0), (10000, 0.0004), (1000, 0.003), (100, 0.02)]
            .iter()
            .map(|&(t, e)| LodInfo { file: format!("lod{t}.glb"), triangles: t, max_error_m: e, pack: None })
            .collect()
    }

    const TH: f64 = 0.41421356237;

    #[test]
    fn far_picks_coarsest_near_picks_finest() {
        let l = lods();
        // 1080 px high; at z = 3 m one pixel is 3*2*0.414/1080 = 2.3 mm -> error 0.02 (8.7 px) is NOT ok, 0.003 (1.3 px) not ok at 1 px,
        // 0.0004 is ok.
        assert_eq!(choose_lod(&l, 3.0, TH, 1080.0, 1.0), 1);
        // at 40 m everything is under a pixel
        assert_eq!(choose_lod(&l, 40.0, TH, 1080.0, 1.0), 3);
        // at 5 cm one pixel is 38 µm: only lod0 is acceptable
        assert_eq!(choose_lod(&l, 0.05, TH, 1080.0, 1.0), 0);
    }

    #[test]
    fn the_chosen_lod_never_exceeds_the_error_budget_and_the_next_coarser_does() {
        let l = lods();
        for &z in &[0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 20.0] {
            let i = choose_lod(&l, z, TH, 1080.0, 1.0);
            let px = pixel_size(z, TH, 1080.0);
            assert!(i == 0 || l[i].max_error_m <= px, "z {z}");
            if i + 1 < l.len() {
                assert!(l[i + 1].max_error_m > px, "z {z}: coarser would also have been fine");
            }
        }
    }

    #[test]
    fn tighter_tolerance_gives_finer_lod() {
        let l = lods();
        assert!(choose_lod(&l, 3.0, TH, 1080.0, 0.01) <= choose_lod(&l, 3.0, TH, 1080.0, 1.0));
        assert_eq!(choose_lod(&l, 3.0, TH, 1080.0, 1e-6), 0);
    }

    #[test]
    fn single_lod_nodes_are_always_zero() {
        let l = vec![LodInfo { file: "lod0.glb".into(), triangles: 10, max_error_m: 0.0, pack: None }];
        assert_eq!(choose_lod(&l, 100.0, TH, 1080.0, 1.0), 0);
        assert_eq!(choose_lod(&[], 1.0, TH, 1080.0, 1.0), 0);
    }

    #[test]
    fn box_distance() {
        let (lo, hi) = (v3(0.0, 0.0, 0.0), v3(1.0, 1.0, 1.0));
        assert_eq!(dist_to_box(v3(0.5, 0.5, 0.5), lo, hi), 0.0);
        assert!((dist_to_box(v3(3.0, 0.5, 0.5), lo, hi) - 2.0).abs() < 1e-12);
        assert!((dist_to_box(v3(2.0, 2.0, 0.5), lo, hi) - 2f64.sqrt()).abs() < 1e-12);
    }
}
