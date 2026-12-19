//! A section through a contusion is a patch of vascular injury, not a scaled incision.
//! Units here are micrometres relative to the sampled skin plane.
use super::*;

#[derive(Default, Clone, Copy, PartialEq)]
pub(super) struct Injury {
    pub contusion: f32,
    pub pool: f32,
    pub cleanup: f32,
    pub open: f32,
    pub gap: Option<f32>,
    pub bridge: Option<f32>,
    pub misaligned: f32,
    pub haematoma: f32,
    pub soft: f32,
    pub woven: f32,
    pub inflammation: f32,
}

impl Mesh {
    pub(super) fn contusion(&mut self, r: Response, sites: &Sites) {
        let state = r.injury;
        if state.contusion <= 0.0 && state.open <= 0.0 {
            return;
        }
        let n = sites.normal.unwrap_or([0., 0., 1.]);
        let axes = basis(n);
        let outward = |p: V| p[0] * n[0] + p[1] * n[1] + p[2] * n[2];
        // Prefer observed microvessels, then actual dermal stromal landmarks.
        // A deep skin section can also contain only interstitial background.
        let mut anchors: Vec<_> = sites
            .capillaries
            .iter()
            .chain(sites.dermal.iter())
            .filter(|p| norm(**p) < 154. && outward(**p) < 24.)
            .copied()
            .collect();
        anchors.sort_by(|a, b| norm(*a).total_cmp(&norm(*b)));
        anchors.truncate(24);
        if anchors.is_empty() {
            for i in 0..9 {
                let phi = 2.4 * i as f32;
                let rad = (i as f32).sqrt() * 36.;
                anchors.push(along(axes, [-23., rad * phi.cos(), rad * phi.sin()]));
            }
        }
        let loc = |i: usize| {
            let a = anchors[(i * 13 + 7) % anchors.len()];
            let q = sphere(i % 127, 127);
            let delta = mul(q, 9. + 55. * noise(i * 71 + 2).sqrt());
            let p = add(a, delta);
            // A shallow focal plane should leave epidermis intact. Stop at
            // the dermal boundary, even when the view rotates or is scrubbed.
            let max_depth = (sites.depth_um - 90.).min(12.);
            sub(p, mul(n, (outward(p) - max_depth).max(0.)))
        };
        for i in 0..count(state.pool, 1000.) {
            let p = loc(i);
            let ax = unit(add(n, mul(sphere(i % 79, 79), 1.35)));
            let color = if noise(i * 17) < 0.34 {
                0x971a32
            } else {
                0xc43142
            };
            self.shape(p, ax, [1.25, 3.7, 3.6], color);
            self.mark("extravascular_erythrocytes");
        }
        for i in 0..count(state.cleanup, 180.) {
            let p = loc(i + 3011);
            self.cell(p, 7.4, 0xb0876e, 0x593e66);
            for j in 0..5 {
                self.ball(add(p, mul(sphere(i * 5 % 47 + j, 52), 6.7)), 1.2, 0x965626);
            }
            self.mark("haem_clearing_macrophages");
        }
        if state.open > 0. {
            // An explicitly communicating wound is an irregular defect.
            // Closed contusions never enter this branch.
            let extent = 66. * state.open.sqrt();
            for i in 0..count(state.open, 175.) {
                let p = mul(sphere(i, 175), extent * (0.6 + 0.39 * noise(i + 321)));
                self.shape(
                    p,
                    n,
                    [4., 7., 5.],
                    if i % 2 == 0 { 0x8c2532 } else { 0xc96259 },
                );
                self.mark("open_fracture_bed");
            }
        }
    }

    pub(super) fn repair_section(&mut self, r: Response) {
        let state = r.injury;
        let Some(bridge) = state.bridge else {
            return;
        };
        let frame = basis([1., 0.14, 0.08]);
        // Residual angulation is a local schematic cue in a cortical sample.
        // There is no claim that the atlas long bone has been re-segmented.
        let site = |i: usize, x: f32| {
            let y = 218. * (noise(31 * i + 2) - 0.5);
            let z = 152. * (noise(31 * i + 7) - 0.5);
            along(
                frame,
                [
                    x + 36.
                        + state.misaligned * 0.32 * y
                        + 4. * (y * 0.07).sin()
                        + 2. * (y * 0.23 + z * 0.14).sin(),
                    y,
                    z,
                ],
            )
        };
        for i in 0..count(state.haematoma, 450.) {
            self.shape(
                site(i, 34. * (noise(i + 301) - 0.5)),
                sphere(i, 450),
                [1.3, 3.7, 3.7],
                0x9c2640,
            );
            self.mark("fracture_haematoma");
        }
        for i in 0..count(state.soft, 115.) {
            self.cell(
                site(i, 39. * (noise(i + 77) - 0.5)),
                5.6,
                0x9dabb6,
                0x685476,
            );
            self.mark("soft_callus");
        }
        for i in 0..count(state.woven, 205.) {
            let a = site(i, -8. - 12. * noise(i + 27));
            let b = add(
                site(i, 8. + 13. * noise(i + 13)),
                along(
                    frame,
                    [0., 18. * (noise(i + 4) - 0.5), 10. * (noise(i + 1) - 0.5)],
                ),
            );
            self.rod(
                a,
                b,
                0.62 + 0.73 * bridge,
                if i % 2 == 0 { 0xeac591 } else { 0xc58c60 },
            );
            self.mark("woven_callus");
        }
        for i in 0..count(state.inflammation, 85.) {
            let p = site(i + 100, 64. * (noise(i + 19) - 0.5));
            self.ball(p, 5.3, 0xe8daee);
            for j in 0..3 {
                self.ball(add(p, mul(sphere(i % 33 + 11 * j, 55), 3.6)), 2.5, 0x60357e);
            }
            self.mark("fracture_inflammatory_cells");
        }
        if bridge >= 0.95 && state.misaligned > 0. {
            // Persistent offset in healed lamellae, no permanent open cleft.
            for i in 0..300 {
                let a = site(i, 7. * (noise(i + 42) - 0.5));
                let b = add(a, along(frame, [5., 18., 1.]));
                self.rod(a, b, 0.85, if i % 3 == 0 { 0xc68d6b } else { 0xf1d6a2 });
                self.mark("malaligned_lamellae");
            }
        }
        if bridge < 0.95 {
            let half = 2.3 * (1. - bridge);
            for i in 0..460 {
                self.shape(site(i, 0.), frame[0], [half, 5., 5.], 0x743541);
                self.mark("cortical_cleft");
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn intact_contusion_and_cortical_sections_are_distinct() {
        let mut mesh = Mesh::default();
        let mut r = Response::default();
        r.injury.contusion = 0.8;
        r.injury.pool = 0.5;
        mesh.injury(r, &Sites::default());
        assert_eq!(mesh.counts.len(), 1);
        assert_eq!(mesh.counts["extravascular_erythrocytes"], 500);
        assert_eq!(r.open_width_um(), 0.);
        let mut r = Response::default();
        r.fracture = 1.;
        r.injury.bridge = Some(1.);
        r.injury.misaligned = 1.;
        let mut bone = Mesh::default();
        bone.injury(r, &Sites::default());
        assert!(bone.counts.contains_key("malaligned_lamellae"));
        assert!(!bone.counts.contains_key("cortical_cleft"));
    }
}
