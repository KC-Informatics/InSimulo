//! `neuron` motif: realistic branching cortical / cerebellar neurons and glia (soma mesh, pale round nucleus, tapering
//! apical/basal/multipolar/planar-fan dendrites, thin axons, and astrocyte vascular end-feet hugging the capillary
//! network).
//!
//! Tile-border continuity & determinism:
//!   * Somas sit on a seeded 3D lattice (or iso-depth monolayer when `monolayer: true`, e.g. cerebellar Purkinje cells).
//!   * A soma and its nucleus are emitted ONLY by the tile that owns `soma_pos` (`owned(soma_pos, tile, edge)`), so no
//!     soma or nucleus is ever duplicated or missing.
//!   * Every dendritic / axonal / glial polyline is split into contiguous runs of sub-segments whose midpoints are owned
//!     by `tile`. Because every sub-segment `(pts[k], pts[k+1])` has a single deterministic midpoint, it belongs to
//!     exactly one tile; adjacent tiles share the exact endpoint `(pts[k], rads[k])` for bit-exact continuity even when
//!     an apical dendrite rises several tiles above its Layer V soma.
use super::*;
use crate::genseed::mix;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Form {
    Pyramidal,
    Interneuron,
    Astrocyte,
    Oligodendrocyte,
    Microglia,
    Purkinje,
    Granule,
}

#[derive(Clone, Debug)]
pub(super) struct NeuronP {
    pub form: Form,
    pub soma_m: [f64; 3],
    pub soma_tpl: String,
    pub nuc_d: f64,
    pub apical_len: f64,
    pub apical_r: [f64; 2],
    pub tuft_depth: f64,
    pub tuft_n: u32,
    pub oblique_n: u32,
    pub basal_n: u32,
    pub basal_len: f64,
    pub basal_r: [f64; 2],
    pub axon_len: f64,
    pub axon_r: f64,
    pub fan_width: f64,
    pub monolayer: bool,
    /// Optional capillary `network` lattice parameters so astrocytes can steer end-feet onto real capillaries.
    pub cap_lattice: Option<String>,
    pub cap_pitch: f64,
    pub cap_jitter: f64,
    pub cap_r: f64,
    /// Colour classes (1000 + RGB565): [dendrite, axon, nucleus, endfoot]
    pub cls: [f64; 4],
}

impl NeuronP {
    /// Maximum world-space reach from a soma to the farthest tip of its processes (used for tile search padding).
    pub fn max_reach(&self) -> f64 {
        let up = self.apical_len;
        let down = self.axon_len;
        let side = self.basal_len.max(0.6 * self.fan_width).max(if self.cap_lattice.is_some() { 1.5 * self.cap_pitch } else { 0.0 });
        up.max(down).max(side) + self.soma_m[0].max(self.soma_m[2])
    }
}

pub(super) fn parse(m: &Value) -> Option<NeuronP> {
    let n = m.get("neuron")?;
    let form = match n.get("form").and_then(|x| x.as_str()).unwrap_or("pyramidal") {
        "pyramidal" => Form::Pyramidal,
        "interneuron" => Form::Interneuron,
        "astrocyte" => Form::Astrocyte,
        "oligodendrocyte" => Form::Oligodendrocyte,
        "microglia" => Form::Microglia,
        "purkinje" => Form::Purkinje,
        "granule" => Form::Granule,
        _ => return None,
    };
    let soma_m = v3(n, "soma_m", [1.5e-5, 1.5e-5, 2.0e-5]);
    let default_tpl = match form {
        Form::Pyramidal | Form::Purkinje => "soma_pyr",
        _ => "ball",
    };
    let soma_tpl = n.get("soma_template").and_then(|x| x.as_str()).unwrap_or(default_tpl).to_string();
    let r2 = |k: &str, d: [f64; 2]| -> [f64; 2] {
        match n.get(k).and_then(|x| x.as_array()) {
            Some(a) if a.len() >= 2 => [a[0].as_f64().unwrap_or(d[0]), a[1].as_f64().unwrap_or(d[1])],
            _ => d,
        }
    };
    let base_rgb = m.get("rgb").cloned().unwrap_or_else(|| serde_json::json!([0.82, 0.72, 0.95]));
    let c = n.get("rgb");
    let cls = |k: &str, fallback: &Value| {
        rgb_class(c.and_then(|x| x.get(k)).or(Some(fallback)))
    };
    let nuc_rgb = serde_json::json!([0.66, 0.58, 0.88]);
    let axon_rgb = serde_json::json!([0.74, 0.68, 0.88]);
    let ef_rgb = serde_json::json!([0.48, 0.78, 0.66]);
    let cap_lattice = n.get("cap_lattice").and_then(|x| x.as_str()).map(|s| s.to_string());
    Some(NeuronP {
        form,
        soma_m,
        soma_tpl,
        nuc_d: f(n, "nucleus_d_m", 0.58 * soma_m[0]),
        apical_len: f(n, "apical_len_m", 0.0),
        apical_r: r2("apical_r_m", [1.6e-6, 0.45e-6]),
        tuft_depth: f(n, "tuft_depth_m", 1.8e-4),
        tuft_n: f(n, "tuft_branches", 4.0).round().clamp(0.0, 8.0) as u32,
        oblique_n: f(n, "oblique_branches", 2.0).round().clamp(0.0, 6.0) as u32,
        basal_n: f(n, "basal_n", 5.0).round().clamp(0.0, 12.0) as u32,
        basal_len: f(n, "basal_len_m", 7e-5),
        basal_r: r2("basal_r_m", [1.0e-6, 0.28e-6]),
        axon_len: f(n, "axon_len_m", 0.0),
        axon_r: f(n, "axon_r_m", 0.45e-6),
        fan_width: f(n, "fan_width_m", 2.0e-4),
        monolayer: n.get("monolayer").and_then(|x| x.as_bool()).unwrap_or(false),
        cap_lattice,
        cap_pitch: f(n, "cap_pitch_m", 4e-5),
        cap_jitter: f(n, "cap_jitter", 0.45),
        cap_r: f(n, "cap_r_m", 3.5e-6),
        cls: [
            cls("dendrite", &base_rgb),
            cls("axon", &axon_rgb),
            cls("nucleus", &nuc_rgb),
            cls("endfoot", &ef_rgb),
        ],
    })
}

/// Emit contiguous sub-segments of a variable-radius polyline whose segment midpoints are owned by `tile`.
/// Guarantees every sub-segment is emitted by exactly one tile and adjacent tiles meet at identical endpoints.
fn emit_tube_owned(
    b: &mut Batch,
    pts: &[V3],
    rads: &[f64],
    tile: [i64; 3],
    edge: f64,
    corner: V3,
    params: [f64; 4],
    rank: f64,
) {
    if pts.len() < 2 || pts.len() != rads.len() {
        return;
    }
    let mut run_start: Option<usize> = None;
    for k in 0..(pts.len() - 1) {
        let mid = [
            0.5 * (pts[k][0] + pts[k + 1][0]),
            0.5 * (pts[k][1] + pts[k + 1][1]),
            0.5 * (pts[k][2] + pts[k + 1][2]),
        ];
        if owned(mid, tile, edge) {
            if run_start.is_none() {
                run_start = Some(k);
            }
        } else if let Some(s0) = run_start.take() {
            push_tube_var(b, &pts[s0..=k], &rads[s0..=k], corner, params, rank);
            b.mark_tube_ends(0);
        }
    }
    if let Some(s0) = run_start {
        push_tube_var(b, &pts[s0..], &rads[s0..], corner, params, rank);
        // the branch's tip is free (its base sits in the parent; a cut at a tile face is a joint)
        b.mark_tube_ends(2);
    }
}

/// Build an organically curved, smoothly tapering branch from `p0` along `dir` of length `len` with `segs` segments.
fn make_branch(
    p0: V3,
    dir: V3,
    len: f64,
    r0: f64,
    r1: f64,
    segs: usize,
    wobble: f64,
    seed: u64,
    steer: Option<V3>,
) -> (Vec<V3>, Vec<f64>) {
    let segs = segs.max(1);
    let mut pts = Vec::with_capacity(segs + 1);
    let mut rads = Vec::with_capacity(segs + 1);
    let mut p = p0;
    let mut d = norm(dir);
    let ds = len / segs as f64;
    pts.push(p);
    rads.push(r0);
    for k in 1..=segs {
        let t = k as f64 / segs as f64;
        // smooth organic curvature (deterministic per vertex)
        let e1 = perp(d);
        let e2 = cross(d, e1);
        let a1 = (2.0 * u(seed, 30 + 2 * k as i64) - 1.0) * wobble;
        let a2 = (2.0 * u(seed, 31 + 2 * k as i64) - 1.0) * wobble;
        let mut nd = add(d, add(mul(e1, a1), mul(e2, a2)));
        if let Some(st) = steer {
            nd = add(nd, mul(st, 0.25));
        }
        d = norm(nd);
        p = add(p, mul(d, ds));
        pts.push(p);
        // slightly faster proximal taper (realistic dendritic calibre profile)
        let r = r0 + (r1 - r0) * t.powf(0.8);
        rads.push(r);
    }
    (pts, rads)
}

/// Nearest point on the world-grid capillary `network` lattice to `p` (matches `Recipe::network` node formula).
fn nearest_capillary_target(cls: &LatticeSeed, pitch: f64, jitter: f64, p: V3, max_d: f64) -> Option<V3> {
    let ci = (p[0] / pitch).floor() as i64;
    let cj = (p[1] / pitch).floor() as i64;
    let ck = (p[2] / pitch).floor() as i64;
    let node = |i: i64, j: i64, k: i64| -> V3 {
        let sd = cls.cell(i, j, k);
        [
            (i as f64 + 0.5 + jitter * (2.0 * u(sd, 1) - 1.0)) * pitch,
            (j as f64 + 0.5 + jitter * (2.0 * u(sd, 2) - 1.0)) * pitch,
            (k as f64 + 0.5 + jitter * (2.0 * u(sd, 3) - 1.0)) * pitch,
        ]
    };
    let mut best: Option<(f64, V3)> = None;
    let md2 = max_d * max_d;
    for di in -1..=1 {
        for dj in -1..=1 {
            for dk in -1..=1 {
                let q = node(ci + di, cj + dj, ck + dk);
                let dd = sub(q, p);
                let d2 = dot(dd, dd);
                if d2 < md2 && d2 > 1e-12 && best.map(|b| d2 < b.0).unwrap_or(true) {
                    best = Some((d2, q));
                }
            }
        }
    }
    best.map(|x| x.1)
}

/// Squared distance from point `p` to AABB `[lo, hi]`.
#[inline]
fn box_d2(p: V3, lo: V3, hi: V3) -> f64 {
    let dx = (lo[0] - p[0]).max(0.0).max(p[0] - hi[0]);
    let dy = (lo[1] - p[1]).max(0.0).max(p[1] - hi[1]);
    let dz = (lo[2] - p[2]).max(0.0).max(p[2] - hi[2]);
    dx * dx + dy * dy + dz * dz
}

impl Recipe {
    pub(super) fn neurons(&self, m: &Motif, np: &NeuronP, pr: &Probe, tile: [i64; 3], out: &mut [Batch], base: usize, corner: V3) {
        let (lo, hi) = tile_box(tile, self.edge);
        let tc = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])];
        let half_diag = 0.5 * 3f64.sqrt() * self.edge;
        let reach = np.max_reach();

        // Depth quick-reject: skip the whole motif when the tile cannot intersect any soma or branch.
        let dc = pr.depth(tc);
        if !dc.is_finite() {
            return;
        }
        let (d_lo, d_hi) = if np.monolayer { (m.at, m.at) } else { (m.d0, m.d1) };
        let up_reach = np.apical_len.max(np.basal_len) + half_diag + 2e-5;
        let dn_reach = np.axon_len.max(np.basal_len) + half_diag + 2e-5;
        if dc < d_lo - up_reach || dc > d_hi + dn_reach {
            return;
        }

        let ls = self.lseed(&m.lattice);
        let cap_ls = np.cap_lattice.as_ref().map(|l| self.lseed(l));
        let p = m.pitch;
        let pad = reach + p;
        let i0 = ((lo[0] - pad) / p).floor() as i64;
        let i1 = ((hi[0] + pad) / p).floor() as i64;
        let j0 = ((lo[1] - pad) / p).floor() as i64;
        let j1 = ((hi[1] + pad) / p).floor() as i64;
        let k0 = ((lo[2] - pad) / p).floor() as i64;
        let k1 = ((hi[2] + pad) / p).floor() as i64;

        let soma_cls = m.variants[0].class;
        let dend_cls = np.cls[0];
        let axon_cls = np.cls[1];
        let nuc_cls = np.cls[2];
        let ef_cls = np.cls[3];
        let r_max2 = (reach + 1e-5).powi(2);

        for i in i0..=i1 {
            for j in j0..=j1 {
                for k in k0..=k1 {
                    let sd = ls.cell(i, j, k);
                    if u(sd, 0) >= m.prob {
                        continue;
                    }
                    let mut c = [
                        (i as f64 + 0.5 + m.jitter * (2.0 * u(sd, 1) - 1.0)) * p,
                        (j as f64 + 0.5 + m.jitter * (2.0 * u(sd, 2) - 1.0)) * p,
                        (k as f64 + 0.5 + m.jitter * (2.0 * u(sd, 3) - 1.0)) * p,
                    ];
                    if box_d2(c, lo, hi) > r_max2 {
                        continue;
                    }
                    let mut depth = pr.depth(c);
                    if !depth.is_finite() {
                        continue;
                    }
                    // Monolayer placement (e.g. Purkinje cells at depth `m.at`): keep lattice cells within half a pitch
                    // of `m.at` and project onto the iso-depth surface.
                    let n_out;
                    if np.monolayer {
                        if (depth - m.at).abs() > 0.5 * p {
                            continue;
                        }
                        let Some(no) = pr.normal(c) else { continue };
                        // depth = -signed_distance; outward normal `no` decreases depth, so moving by `(depth - m.at) * no`
                        // lands on depth == m.at.
                        c = add(c, mul(no, depth - m.at));
                        depth = m.at;
                        n_out = no;
                    } else {
                        if depth < m.d0 || depth > m.d1 {
                            continue;
                        }
                        n_out = pr.normal(c).unwrap_or_else(|| rand_dir(sd, 4));
                    }

                    // Local cortical frame: `up` = outward normal (towards pia), tilted slightly per cell.
                    let up = {
                        let e1 = perp(n_out);
                        let e2 = cross(n_out, e1);
                        let ang = TAU * u(sd, 5);
                        let tl = m.tilt * u(sd, 6);
                        norm(add(n_out, add(mul(e1, tl * ang.cos()), mul(e2, tl * ang.sin()))))
                    };
                    let (t1, t2) = {
                        let e1 = perp(up);
                        let e2 = cross(up, e1);
                        let ph = TAU * u(sd, 7);
                        (add(mul(e1, ph.cos()), mul(e2, ph.sin())), add(mul(e1, -ph.sin()), mul(e2, ph.cos())))
                    };

                    // Directional bounding reject for tall polarized cells (pyramidal / Purkinje): skip neurons whose
                    // dendritic/axonal cylinder cannot touch the tile.
                    if matches!(np.form, Form::Pyramidal | Form::Purkinje) {
                        let rel = sub(tc, c);
                        let along = dot(rel, up);
                        let side_v = sub(rel, mul(up, along));
                        let side_r = np.basal_len.max(0.65 * np.fan_width).max(9e-5) + half_diag;
                        if along < -(np.axon_len + half_diag + 2e-5)
                            || along > (np.apical_len + half_diag + 4e-5)
                            || dot(side_v, side_v) > side_r * side_r
                        {
                            continue;
                        }
                    }

                    let sj = 1.0 + m.size_jit * (2.0 * u(sd, 8) - 1.0);
                    let sw = np.soma_m[0] * sj;
                    let sy = np.soma_m[1] * sj;
                    let sh = np.soma_m[2] * sj;
                    let rank = u(sd, 13);

                    // 1) Soma + pale round nucleus (emitted ONLY by the tile owning `c`).
                    if owned(c, tile, self.edge) {
                        let (sx_ax, sy_ax, sz_ax) = match np.form {
                            Form::Pyramidal | Form::Purkinje => (up, t1, t2),
                            _ => {
                                let rx = rand_dir(sd, 9);
                                let ry = perp(rx);
                                (rx, ry, cross(rx, ry))
                            }
                        };
                        // Note: soma_pyr is oriented with its apex along +x (same convention as scatter templates).
                        let (ax_x, ax_y, ax_z) = match np.form {
                            Form::Pyramidal | Form::Purkinje => (mul(sx_ax, sh), mul(sy_ax, sw), mul(sz_ax, sy)),
                            _ => (mul(sx_ax, sw), mul(sy_ax, sy), mul(sz_ax, sh)),
                        };
                        push_mesh(&mut out[base], ax_x, ax_y, ax_z, c, corner, [soma_cls, u(sd, 12), 0.0, 0.0], rank);
                        if np.nuc_d > 1e-7 {
                            let nd = np.nuc_d * sj;
                            // Tuck nucleus gently toward the broader basal body of pyramidal/Purkinje somas.
                            let nc = match np.form {
                                Form::Pyramidal | Form::Purkinje => add(c, mul(up, -0.10 * sh)),
                                _ => c,
                            };
                            push_mesh(&mut out[base + 1], mul(sx_ax, nd), mul(sy_ax, nd), mul(sz_ax, nd), nc, corner, [nuc_cls, u(sd, 14), 0.0, 0.0], rank);
                        }
                    }

                    // 2) Form-specific branching arbors (every segment split deterministically by tile ownership).
                    match np.form {
                        Form::Pyramidal => {
                            self.emit_pyramidal(np, pr, c, depth, up, t1, t2, sw, sh, sd, tile, corner, out, base, dend_cls, axon_cls, rank);
                        }
                        Form::Interneuron => {
                            self.emit_interneuron(np, c, sw, sd, tile, corner, out, base, dend_cls, axon_cls, rank);
                        }
                        Form::Astrocyte => {
                            self.emit_astrocyte(np, cap_ls.as_ref(), c, sw, sd, tile, corner, out, base, dend_cls, ef_cls, rank);
                        }
                        Form::Oligodendrocyte => {
                            self.emit_oligo(np, c, sw, sd, tile, corner, out, base, dend_cls, rank);
                        }
                        Form::Microglia => {
                            self.emit_microglia(np, c, sw, sd, tile, corner, out, base, dend_cls, rank);
                        }
                        Form::Purkinje => {
                            self.emit_purkinje(np, pr, c, up, sw, sh, sd, tile, corner, out, base, dend_cls, axon_cls, rank);
                        }
                        Form::Granule => {
                            self.emit_granule(np, c, up, sw, sd, tile, corner, out, base, dend_cls, axon_cls, rank);
                        }
                    }
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn emit_pyramidal(
        &self,
        np: &NeuronP,
        pr: &Probe,
        c: V3,
        depth: f64,
        up: V3,
        t1: V3,
        t2: V3,
        sw: f64,
        sh: f64,
        sd: u64,
        tile: [i64; 3],
        corner: V3,
        out: &mut [Batch],
        base: usize,
        dend_cls: f64,
        axon_cls: f64,
        rank: f64,
    ) {
        let edge = self.edge;
        let dp = [dend_cls, u(sd, 15), 0.0, 0.0];
        let ap = [axon_cls, u(sd, 16), 0.0, 0.0];

        // --- Apical dendrite: rises from soma apex towards pia along local outward normal, tapering smoothly.
        // Stop before piercing the pial surface (keep >= 35 um below surface).
        let max_rise = (depth - 3.5e-5).max(4e-5);
        let a_len = (np.apical_len * (0.85 + 0.30 * u(sd, 20))).min(max_rise);
        // Bifurcate into apical tuft near Layer I (tuft_depth) or at 72 % of the apical length.
        let dist_to_tuft = (depth - np.tuft_depth).max(0.45 * a_len);
        let shaft_len = dist_to_tuft.min(0.76 * a_len).max(3.5e-5);
        let segs = ((shaft_len / 5.5e-5).ceil() as usize).clamp(3, 8);
        let ds = shaft_len / segs as f64;
        let r0 = np.apical_r[0];
        let r_tuft = np.apical_r[0] * 0.42 + np.apical_r[1] * 0.58;

        let mut pts = Vec::with_capacity(segs + 1);
        let mut rads = Vec::with_capacity(segs + 1);
        let mut q = add(c, mul(up, 0.38 * sh));
        let mut dir = up;
        pts.push(q);
        rads.push(r0);
        for s in 1..=segs {
            let t = s as f64 / segs as f64;
            // Gently follow the local cortical normal so long apical trunks bend around gyri.
            let loc_n = pr.normal(q).unwrap_or(up);
            let e1 = perp(dir);
            let e2 = cross(dir, e1);
            let w1 = (2.0 * u(sd, 100 + 2 * s as i64) - 1.0) * 0.11;
            let w2 = (2.0 * u(sd, 101 + 2 * s as i64) - 1.0) * 0.11;
            dir = norm(add(mul(dir, 0.65), add(mul(loc_n, 0.35), add(mul(e1, w1), mul(e2, w2)))));
            q = add(q, mul(dir, ds));
            pts.push(q);
            rads.push(r0 + (r_tuft - r0) * t.powf(0.75));
        }
        emit_tube_owned(&mut out[base + 2], &pts, &rads, tile, edge, corner, dp, rank);

        // --- Oblique side branches emerging off the middle of the apical shaft.
        for ob in 0..np.oblique_n {
            let os = mix(sd, 200 + ob as i64);
            let idx = (1 + (ob as usize % (segs.saturating_sub(1).max(1)))).min(segs - 1);
            let anchor = pts[idx];
            let r_here = rads[idx];
            let az = TAU * (ob as f64 / np.oblique_n.max(1) as f64 + 0.35 * u(os, 1));
            let side = add(mul(t1, az.cos()), mul(t2, az.sin()));
            let odir = norm(add(mul(side, 0.85), mul(up, 0.52)));
            let olen = np.basal_len * (0.45 + 0.35 * u(os, 2));
            let (bp, br) = make_branch(anchor, odir, olen, 0.62 * r_here, np.apical_r[1], 2, 0.22, os, None);
            emit_tube_owned(&mut out[base + 2], &bp, &br, tile, edge, corner, dp, rank);
        }

        // --- Apical tuft: primary Y-fork at the shaft top, each daughter splitting into spreading Layer I branches.
        let top = *pts.last().unwrap();
        let top_dir = dir;
        let (tu1, tu2) = {
            let e1 = perp(top_dir);
            let e2 = cross(top_dir, e1);
            let ph = TAU * u(sd, 250);
            (add(mul(e1, ph.cos()), mul(e2, ph.sin())), add(mul(e1, -ph.sin()), mul(e2, ph.cos())))
        };
        let tuft_len = (a_len - shaft_len).max(3.5e-5).min(1.1e-4);
        let n_main = (np.tuft_n / 2).clamp(2, 3);
        for ti in 0..n_main {
            let ts = mix(sd, 300 + ti as i64);
            let az = TAU * (ti as f64 / n_main as f64) + 0.4 * (u(ts, 1) - 0.5);
            let side = add(mul(tu1, az.cos()), mul(tu2, az.sin()));
            let bdir = norm(add(mul(top_dir, 0.72), mul(side, 0.69)));
            let l1 = tuft_len * (0.50 + 0.22 * u(ts, 2));
            let r_mid = 0.70 * r_tuft;
            let (p1, r1) = make_branch(top, bdir, l1, 0.80 * r_tuft, r_mid, 2, 0.20, ts, None);
            emit_tube_owned(&mut out[base + 2], &p1, &r1, tile, edge, corner, dp, rank);
            // Fork each primary tuft branch into 2 fine terminal twigs spreading horizontally into Layer I.
            let fork_p = *p1.last().unwrap();
            let perp_s = norm(cross(top_dir, side));
            for sub_i in 0..2 {
                let ss = mix(ts, 10 + sub_i);
                let sgn = if sub_i == 0 { 1.0 } else { -1.0 };
                let tdir = norm(add(mul(bdir, 0.60), add(mul(side, 0.35), mul(perp_s, sgn * 0.65))));
                let l2 = tuft_len * (0.45 + 0.25 * u(ss, 1));
                let (p2, r2) = make_branch(fork_p, tdir, l2, 0.75 * r_mid, np.apical_r[1] * 0.75, 2, 0.22, ss, None);
                emit_tube_owned(&mut out[base + 2], &p2, &r2, tile, edge, corner, dp, rank);
            }
        }

        // --- Basal dendrites: 4-6 spreading sideways & slightly downward from soma base, each bifurcating once.
        let n_b = np.basal_n.max(1);
        let b_base = add(c, mul(up, -0.28 * sh));
        for bi in 0..n_b {
            let bs = mix(sd, 400 + bi as i64);
            let az = TAU * (bi as f64 + 0.35 * (2.0 * u(bs, 1) - 1.0)) / n_b as f64;
            let rad_dir = add(mul(t1, az.cos()), mul(t2, az.sin()));
            let down_tilt = -0.18 - 0.28 * u(bs, 2);
            let bdir = norm(add(mul(rad_dir, 1.0), mul(up, down_tilt)));
            let anchor = add(b_base, mul(rad_dir, 0.35 * sw));
            let blen = np.basal_len * (0.75 + 0.50 * u(bs, 3));
            let l1 = 0.52 * blen;
            let r_mid = 0.55 * (np.basal_r[0] + np.basal_r[1]);
            let (p1, r1) = make_branch(anchor, bdir, l1, np.basal_r[0], r_mid, 2, 0.20, bs, None);
            emit_tube_owned(&mut out[base + 2], &p1, &r1, tile, edge, corner, dp, rank);
            // Dichotomous fork into 2 fine tapering daughter branches.
            let fork_p = *p1.last().unwrap();
            let lat = norm(cross(up, rad_dir));
            for sub_i in 0..2 {
                let ss = mix(bs, 20 + sub_i);
                let sgn = if sub_i == 0 { 1.0 } else { -1.0 };
                let d2 = norm(add(mul(bdir, 0.76), add(mul(lat, sgn * 0.52), mul(up, 0.22 * (2.0 * u(ss, 1) - 1.0)))));
                let l2 = (blen - l1) * (0.80 + 0.40 * u(ss, 2));
                let (p2, r2) = make_branch(fork_p, d2, l2, 0.76 * r_mid, np.basal_r[1], 2, 0.24, ss, None);
                emit_tube_owned(&mut out[base + 2], &p2, &r2, tile, edge, corner, dp, rank);
            }
        }

        // --- Descending thin axon running inward (-up) from soma base.
        if np.axon_len > 1e-6 {
            let axs = mix(sd, 600);
            let ax0 = add(c, mul(up, -0.46 * sh));
            let ax_len = np.axon_len * (0.80 + 0.40 * u(axs, 1));
            let ax_segs = ((ax_len / 6e-5).ceil() as usize).clamp(3, 6);
            let (axp, axr) = make_branch(ax0, mul(up, -1.0), ax_len, np.axon_r * 1.25, np.axon_r, ax_segs, 0.14, axs, None);
            emit_tube_owned(&mut out[base + 3], &axp, &axr, tile, edge, corner, ap, rank);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn emit_interneuron(
        &self,
        np: &NeuronP,
        c: V3,
        sw: f64,
        sd: u64,
        tile: [i64; 3],
        corner: V3,
        out: &mut [Batch],
        base: usize,
        dend_cls: f64,
        axon_cls: f64,
        rank: f64,
    ) {
        let edge = self.edge;
        let dp = [dend_cls, u(sd, 15), 0.0, 0.0];
        let ap = [axon_cls, u(sd, 16), 0.0, 0.0];
        let n_d = np.basal_n.max(3);
        let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
        let rot = rand_dir(sd, 30);
        let r1 = perp(rot);
        let r2 = cross(rot, r1);
        for di in 0..n_d {
            let ds = mix(sd, 700 + di as i64);
            let y = 1.0 - 2.0 * (di as f64 + 0.5) / n_d as f64;
            let rr = (1.0 - y * y).max(0.0).sqrt();
            let th = golden * di as f64 + 0.4 * (u(ds, 1) - 0.5);
            let dir = norm(add(mul(rot, y), add(mul(r1, rr * th.cos()), mul(r2, rr * th.sin()))));
            let p0 = add(c, mul(dir, 0.42 * sw));
            let len = np.basal_len * (0.72 + 0.55 * u(ds, 2));
            let l1 = 0.52 * len;
            let r_mid = 0.55 * (np.basal_r[0] + np.basal_r[1]);
            let (p1, rad1) = make_branch(p0, dir, l1, np.basal_r[0], r_mid, 2, 0.25, ds, None);
            emit_tube_owned(&mut out[base + 2], &p1, &rad1, tile, edge, corner, dp, rank);
            let fp = *p1.last().unwrap();
            let lat = perp(dir);
            for sub_i in 0..2 {
                let ss = mix(ds, 10 + sub_i);
                let sgn = if sub_i == 0 { 1.0 } else { -1.0 };
                let d2 = norm(add(mul(dir, 0.72), mul(lat, sgn * 0.62)));
                let (p2, rad2) = make_branch(fp, d2, (len - l1) * (0.75 + 0.4 * u(ss, 1)), 0.75 * r_mid, np.basal_r[1], 2, 0.28, ss, None);
                emit_tube_owned(&mut out[base + 2], &p2, &rad2, tile, edge, corner, dp, rank);
            }
        }
        if np.axon_len > 1e-6 {
            let axs = mix(sd, 790);
            let adir = rand_dir(axs, 1);
            let (axp, axr) = make_branch(add(c, mul(adir, 0.45 * sw)), adir, np.axon_len * (0.75 + 0.5 * u(axs, 2)), np.axon_r * 1.1, np.axon_r, 3, 0.30, axs, None);
            emit_tube_owned(&mut out[base + 3], &axp, &axr, tile, edge, corner, ap, rank);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn emit_astrocyte(
        &self,
        np: &NeuronP,
        cap_ls: Option<&LatticeSeed>,
        c: V3,
        sw: f64,
        sd: u64,
        tile: [i64; 3],
        corner: V3,
        out: &mut [Batch],
        base: usize,
        dend_cls: f64,
        ef_cls: f64,
        rank: f64,
    ) {
        let edge = self.edge;
        let dp = [dend_cls, u(sd, 15), 0.0, 0.0];
        let ep = [ef_cls, u(sd, 16), 0.0, 0.0];
        let n_d = np.basal_n.max(5);
        let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
        let rot = rand_dir(sd, 40);
        let r1 = perp(rot);
        let r2 = cross(rot, r1);
        for di in 0..n_d {
            let ds = mix(sd, 800 + di as i64);
            let y = 1.0 - 2.0 * (di as f64 + 0.5) / n_d as f64;
            let rr = (1.0 - y * y).max(0.0).sqrt();
            let th = golden * di as f64 + 0.45 * (u(ds, 1) - 0.5);
            let dir = norm(add(mul(rot, y), add(mul(r1, rr * th.cos()), mul(r2, rr * th.sin()))));
            let p0 = add(c, mul(dir, 0.40 * sw));
            let len = np.basal_len * (0.70 + 0.55 * u(ds, 2));
            let l1 = 0.55 * len;
            let r_mid = 0.55 * (np.basal_r[0] + np.basal_r[1]);
            let (p1, rad1) = make_branch(p0, dir, l1, np.basal_r[0], r_mid, 2, 0.24, ds, None);
            emit_tube_owned(&mut out[base + 2], &p1, &rad1, tile, edge, corner, dp, rank);
            let fp = *p1.last().unwrap();
            let lat = perp(dir);
            for sub_i in 0..2 {
                let ss = mix(ds, 10 + sub_i);
                let sgn = if sub_i == 0 { 1.0 } else { -1.0 };
                let d2 = norm(add(mul(dir, 0.70), mul(lat, sgn * 0.65)));
                let (p2, rad2) = make_branch(fp, d2, (len - l1) * (0.7 + 0.5 * u(ss, 1)), 0.72 * r_mid, np.basal_r[1], 2, 0.28, ss, None);
                emit_tube_owned(&mut out[base + 2], &p2, &rad2, tile, edge, corner, dp, rank);
            }
        }

        // Vascular end-foot: steer a stout astrocyte process onto the nearest capillary junction and flare at its wall.
        if let Some(cls) = cap_ls {
            let max_d = 1.6 * np.basal_len.max(np.cap_pitch);
            if let Some(target) = nearest_capillary_target(cls, np.cap_pitch, np.cap_jitter, c, max_d) {
                let delta = sub(target, c);
                let dist = dot(delta, delta).sqrt();
                if dist > sw + np.cap_r {
                    let dir = mul(delta, 1.0 / dist);
                    let start = add(c, mul(dir, 0.42 * sw));
                    // Stop right on the outer wall of the capillary tube.
                    let wall = add(target, mul(dir, -np.cap_r * 0.92));
                    let mid = add(
                        [0.5 * (start[0] + wall[0]), 0.5 * (start[1] + wall[1]), 0.5 * (start[2] + wall[2])],
                        mul(perp(dir), 0.10 * dist * (2.0 * u(sd, 880) - 1.0)),
                    );
                    let pre_foot = add(wall, mul(dir, -3.5e-6));
                    let pts = [start, mid, pre_foot, wall];
                    // Process tapers along stalk, then flares into a perivascular end-foot pad hugging the vessel.
                    let rads = [np.basal_r[0] * 1.1, np.basal_r[0] * 0.75, np.basal_r[0] * 0.80, (np.cap_r * 0.55).max(1.8e-6)];
                    emit_tube_owned(&mut out[base + 3], &pts, &rads, tile, edge, corner, ep, rank);
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn emit_oligo(
        &self,
        np: &NeuronP,
        c: V3,
        sw: f64,
        sd: u64,
        tile: [i64; 3],
        corner: V3,
        out: &mut [Batch],
        base: usize,
        dend_cls: f64,
        rank: f64,
    ) {
        let edge = self.edge;
        let dp = [dend_cls, u(sd, 15), 0.0, 0.0];
        let n_p = np.basal_n.clamp(2, 6);
        let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
        let rot = rand_dir(sd, 50);
        let r1 = perp(rot);
        let r2 = cross(rot, r1);
        for di in 0..n_p {
            let ds = mix(sd, 900 + di as i64);
            let y = 1.0 - 2.0 * (di as f64 + 0.5) / n_p as f64;
            let rr = (1.0 - y * y).max(0.0).sqrt();
            let th = golden * di as f64 + 0.5 * (u(ds, 1) - 0.5);
            let dir = norm(add(mul(rot, y), add(mul(r1, rr * th.cos()), mul(r2, rr * th.sin()))));
            let p0 = add(c, mul(dir, 0.45 * sw));
            let len = np.basal_len * (0.70 + 0.55 * u(ds, 2));
            let (pts, rads) = make_branch(p0, dir, len, np.basal_r[0], np.basal_r[1], 2, 0.16, ds, None);
            emit_tube_owned(&mut out[base + 2], &pts, &rads, tile, edge, corner, dp, rank);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn emit_microglia(
        &self,
        np: &NeuronP,
        c: V3,
        sw: f64,
        sd: u64,
        tile: [i64; 3],
        corner: V3,
        out: &mut [Batch],
        base: usize,
        dend_cls: f64,
        rank: f64,
    ) {
        let edge = self.edge;
        let dp = [dend_cls, u(sd, 15), 0.0, 0.0];
        let n_p = np.basal_n.clamp(3, 6);
        let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
        let rot = rand_dir(sd, 60);
        let r1 = perp(rot);
        let r2 = cross(rot, r1);
        for di in 0..n_p {
            let ds = mix(sd, 1000 + di as i64);
            let y = 1.0 - 2.0 * (di as f64 + 0.5) / n_p as f64;
            let rr = (1.0 - y * y).max(0.0).sqrt();
            let th = golden * di as f64 + 0.4 * (u(ds, 1) - 0.5);
            let dir = norm(add(mul(rot, y), add(mul(r1, rr * th.cos()), mul(r2, rr * th.sin()))));
            let p0 = add(c, mul(dir, 0.42 * sw));
            let len = np.basal_len * (0.75 + 0.45 * u(ds, 2));
            let l1 = 0.42 * len;
            let r_m1 = 0.72 * np.basal_r[0];
            let (p1, rad1) = make_branch(p0, dir, l1, np.basal_r[0], r_m1, 2, 0.25, ds, None);
            emit_tube_owned(&mut out[base + 2], &p1, &rad1, tile, edge, corner, dp, rank);
            let f1 = *p1.last().unwrap();
            let lat1 = perp(dir);
            for b1 in 0..2 {
                let s1 = mix(ds, 10 + b1);
                let sg1 = if b1 == 0 { 1.0 } else { -1.0 };
                let d1 = norm(add(mul(dir, 0.68), mul(lat1, sg1 * 0.70)));
                let l2 = 0.34 * len * (0.8 + 0.4 * u(s1, 1));
                let r_m2 = 0.68 * r_m1;
                let (p2, rad2) = make_branch(f1, d1, l2, 0.80 * r_m1, r_m2, 2, 0.28, s1, None);
                emit_tube_owned(&mut out[base + 2], &p2, &rad2, tile, edge, corner, dp, rank);
                // Second dichotomous split -> fine surveillant microglial twigs.
                let f2 = *p2.last().unwrap();
                let lat2 = cross(d1, lat1);
                for b2 in 0..2 {
                    let s2 = mix(s1, 20 + b2);
                    let sg2 = if b2 == 0 { 1.0 } else { -1.0 };
                    let d2 = norm(add(mul(d1, 0.65), mul(lat2, sg2 * 0.75)));
                    let l3 = 0.26 * len * (0.75 + 0.45 * u(s2, 1));
                    let (p3, rad3) = make_branch(f2, d2, l3, 0.75 * r_m2, np.basal_r[1], 1, 0.20, s2, None);
                    emit_tube_owned(&mut out[base + 2], &p3, &rad3, tile, edge, corner, dp, rank);
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn emit_purkinje(
        &self,
        np: &NeuronP,
        pr: &Probe,
        c: V3,
        up: V3,
        _sw: f64,
        sh: f64,
        sd: u64,
        tile: [i64; 3],
        corner: V3,
        out: &mut [Batch],
        base: usize,
        dend_cls: f64,
        axon_cls: f64,
        rank: f64,
    ) {
        let edge = self.edge;
        let dp = [dend_cls, u(sd, 15), 0.0, 0.0];
        let ap = [axon_cls, u(sd, 16), 0.0, 0.0];
        // Purkinje dendritic fan lies in ONE plane across the cerebellar folium (perpendicular to the folium long axis).
        let ax = pr.axis(c).unwrap_or_else(|| pr.axis0());
        let fan_u = {
            let v = cross(up, ax);
            if dot(v, v) > 1e-6 { norm(v) } else { perp(up) }
        };
        let fan_z = cross(up, fan_u); // thin out-of-plane normal (~parallel to folium axis / parallel fibres)

        // Recursive planar binary tree (4 generations: 1 trunk -> 2 -> 4 -> 8 -> 16 fine spiny branchlets).
        let trunk_len = np.apical_len * 0.22;
        let p0 = add(c, mul(up, 0.42 * sh));
        let p1 = add(p0, mul(up, trunk_len));
        let r0 = np.apical_r[0];
        let r1 = r0 * 0.74;
        emit_tube_owned(&mut out[base + 2], &[p0, p1], &[r0, r1], tile, edge, corner, dp, rank);

        // Iterative queue: (start_pos, angle_in_fan_plane, len, r_start, depth, seed)
        let mut stack: Vec<(V3, f64, f64, f64, u32, u64)> = vec![(p1, 0.0, np.apical_len * 0.26, r1, 0, mix(sd, 1100))];
        while let Some((sp, ang, len, rad, gen, bsd)) = stack.pop() {
            let spread = match gen {
                0 => 0.62,
                1 => 0.48,
                2 => 0.42,
                _ => 0.36,
            };
            for side_i in 0..2 {
                let cs = mix(bsd, 10 + side_i);
                let sgn = if side_i == 0 { -1.0 } else { 1.0 };
                let a = (ang + sgn * spread * (0.78 + 0.40 * u(cs, 1))).clamp(-1.18, 1.18);
                let l = len * (0.78 + 0.38 * u(cs, 2));
                // Keep fan flat (tiny out-of-plane jitter < +-6 um) while spreading wide along `fan_u`.
                let dz = (2.0 * u(cs, 3) - 1.0) * 0.06;
                let dir = norm(add(mul(up, a.cos()), add(mul(fan_u, a.sin()), mul(fan_z, dz))));
                let r_end = (rad * 0.68).max(np.apical_r[1]);
                let mid = add(sp, add(mul(dir, 0.5 * l), mul(fan_u, 0.08 * l * (2.0 * u(cs, 4) - 1.0))));
                let end = add(sp, mul(dir, l));
                emit_tube_owned(&mut out[base + 2], &[sp, mid, end], &[rad, 0.5 * (rad + r_end), r_end], tile, edge, corner, dp, rank);
                if gen < 3 {
                    stack.push((end, a, l * 0.80, r_end, gen + 1, cs));
                }
            }
        }

        // Thin descending axon into the granular layer.
        if np.axon_len > 1e-6 {
            let axs = mix(sd, 1200);
            let ax0 = add(c, mul(up, -0.46 * sh));
            let (axp, axr) = make_branch(ax0, mul(up, -1.0), np.axon_len, np.axon_r * 1.2, np.axon_r, 3, 0.15, axs, None);
            emit_tube_owned(&mut out[base + 3], &axp, &axr, tile, edge, corner, ap, rank);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn emit_granule(
        &self,
        np: &NeuronP,
        c: V3,
        up: V3,
        sw: f64,
        sd: u64,
        tile: [i64; 3],
        corner: V3,
        out: &mut [Batch],
        base: usize,
        dend_cls: f64,
        axon_cls: f64,
        rank: f64,
    ) {
        let edge = self.edge;
        let dp = [dend_cls, u(sd, 15), 0.0, 0.0];
        let ap = [axon_cls, u(sd, 16), 0.0, 0.0];
        // 3-4 short claw dendrites around the tiny granule soma.
        let n_d = np.basal_n.clamp(2, 4);
        let rot = rand_dir(sd, 70);
        let r1 = perp(rot);
        let r2 = cross(rot, r1);
        for di in 0..n_d {
            let ds = mix(sd, 1300 + di as i64);
            let y = 1.0 - 2.0 * (di as f64 + 0.5) / n_d as f64;
            let rr = (1.0 - y * y).max(0.0).sqrt();
            let th = 2.39996 * di as f64;
            let dir = norm(add(mul(rot, y), add(mul(r1, rr * th.cos()), mul(r2, rr * th.sin()))));
            let p0 = add(c, mul(dir, 0.45 * sw));
            let p1 = add(p0, mul(dir, np.basal_len * (0.75 + 0.45 * u(ds, 1))));
            emit_tube_owned(&mut out[base + 2], &[p0, p1], &[np.basal_r[0], np.basal_r[1]], tile, edge, corner, dp, rank);
        }
        // Thin ascending axon rising towards the molecular layer (only for a fraction so the granular layer stays clean).
        if np.axon_len > 1e-6 && u(sd, 1350) < 0.35 {
            let axs = mix(sd, 1360);
            let (axp, axr) = make_branch(add(c, mul(up, 0.45 * sw)), up, np.axon_len, np.axon_r, np.axon_r, 2, 0.10, axs, None);
            emit_tube_owned(&mut out[base + 3], &axp, &axr, tile, edge, corner, ap, rank);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::{HashMap, HashSet};

    struct Ball(f64);
    impl BodyQuery for Ball {
        fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
            match name {
                "signed_distance" => Some([dot(p, p).sqrt() - self.0, 0.0, 0.0]),
                "tissue_axis" | "tissue_axis0" => Some([0.0, 0.0, 1.0]),
                _ => None,
            }
        }
        fn inside(&self, p: [f64; 3]) -> bool {
            dot(p, p).sqrt() < self.0
        }
    }

    fn make_recipe(j: Value) -> Recipe {
        Recipe {
            id: "tissue.cortex.l4".into(),
            level: 4,
            edge: 1.6e-4,
            sid: "gyrus".into(),
            motifs: parse_motifs(&j).unwrap(),
            seed: 0,
            child: None,
            family: "tissue.cortex".into(),
        }
    }

    #[test]
    fn pyramidal_neurons_are_deterministic_unique_and_continuous_across_tile_borders() {
        let j = serde_json::json!({
            "motifs": [{
                "name": "pyramidal_l23",
                "kind": "neuron",
                "levels": [4],
                "d_m": [0.0003, 0.00115],
                "pitch_m": 4.4e-5,
                "prob": 0.75,
                "rgb": [0.82, 0.72, 0.95],
                "cell_type": "pyramidal_neuron",
                "neuron": {
                    "form": "pyramidal",
                    "soma_m": [1.4e-5, 1.4e-5, 1.9e-5],
                    "nucleus_d_m": 8.0e-6,
                    "apical_len_m": 2.6e-4,
                    "apical_r_m": [1.6e-6, 0.45e-6],
                    "tuft_depth_m": 1.8e-4,
                    "tuft_branches": 4,
                    "oblique_branches": 2,
                    "basal_n": 5,
                    "basal_len_m": 7.0e-5,
                    "basal_r_m": [1.1e-6, 0.30e-6],
                    "axon_len_m": 1.6e-4,
                    "axon_r_m": 0.42e-6
                }
            }]
        });
        let r = make_recipe(j);
        let body = Ball(0.01); // depth 0.3..1.15 mm is radius 8.85..9.70 mm -> x = 9.0..9.6 mm -> tx = 56..59
        let mut somas: Vec<[i64; 3]> = vec![];
        let mut nuclei = 0usize;
        let mut seg_mids: Vec<[i64; 3]> = vec![];
        let mut border_starts: HashSet<[i64; 3]> = HashSet::new();
        let mut border_ends: Vec<[i64; 3]> = vec![];
        let mut end_rounded: Vec<bool> = vec![];
        // each piece's first and last step (unit): a piece continued in the next tile goes on in the same direction
        let mut first_dir: HashMap<[i64; 3], Vec<V3>> = HashMap::new();
        let mut last_dir: Vec<V3> = vec![];
        let mut tapered = false;

        for tx in 56..=59 {
            for ty in -1..=0 {
                for tz in -1..=0 {
                    let t = [tx, ty, tz];
                    let corner = tile_box(t, r.edge).0;
                    let b1 = r.region(&body, t);
                    let b2 = r.region(&body, t);
                    assert_eq!(b1.iter().map(|b| b.count).sum::<usize>(), b2.iter().map(|b| b.count).sum::<usize>(), "deterministic");
                    for b in &b1 {
                        let k = b.kind.as_deref().unwrap_or("");
                        if b.prim == Prim::Mesh && k.ends_with("pyramidal_neuron") {
                            for i in 0..b.count {
                                let p = [
                                    ((b.transforms[i * 12 + 3] as f64 + corner[0]) * 1e8).round() as i64,
                                    ((b.transforms[i * 12 + 7] as f64 + corner[1]) * 1e8).round() as i64,
                                    ((b.transforms[i * 12 + 11] as f64 + corner[2]) * 1e8).round() as i64,
                                ];
                                somas.push(p);
                            }
                        } else if b.prim == Prim::Mesh && k.ends_with("nucleus") {
                            nuclei += b.count;
                        } else if b.prim == Prim::Tube && k.ends_with("dendrite") {
                            // rounded ends: tips only, never a start (Batch::tube_caps)
                            assert_eq!(b.tube_caps.len(), b.count);
                            assert!(b.tube_caps.iter().all(|c| *c == 0 || *c == 2));
                            end_rounded.extend(b.tube_caps.iter().map(|c| *c == 2));
                            let npt = b.points.len() / 4;
                            let starts: Vec<usize> = b.index.iter().map(|x| *x as usize).collect();
                            for (pi, &s0) in starts.iter().enumerate() {
                                let e0 = if pi + 1 < starts.len() { starts[pi + 1] } else { npt };
                                let pt = |idx: usize| {
                                    [
                                        b.points[idx * 4] as f64 + corner[0],
                                        b.points[idx * 4 + 1] as f64 + corner[1],
                                        b.points[idx * 4 + 2] as f64 + corner[2],
                                    ]
                                };
                                let r_start = b.points[s0 * 4 + 3] as f64;
                                let r_end = b.points[(e0 - 1) * 4 + 3] as f64;
                                if r_start > r_end * 1.15 {
                                    tapered = true;
                                }
                                let qk = |p: V3| [(p[0] * 1e7).round() as i64, (p[1] * 1e7).round() as i64, (p[2] * 1e7).round() as i64];
                                border_starts.insert(qk(pt(s0)));
                                border_ends.push(qk(pt(e0 - 1)));
                                let unit = |a: V3, b: V3| {
                                    let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                                    let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-30);
                                    [d[0] / l, d[1] / l, d[2] / l]
                                };
                                first_dir.entry(qk(pt(s0))).or_default().push(unit(pt(s0), pt(s0 + 1)));
                                last_dir.push(unit(pt(e0 - 2), pt(e0 - 1)));
                                for v in s0..(e0 - 1) {
                                    let a = pt(v);
                                    let bpt = pt(v + 1);
                                    seg_mids.push(qk([0.5 * (a[0] + bpt[0]), 0.5 * (a[1] + bpt[1]), 0.5 * (a[2] + bpt[2])]));
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(somas.len() > 20, "somas {}", somas.len());
        assert_eq!(nuclei, somas.len(), "one nucleus per pyramidal soma");
        assert!(tapered, "dendrites taper along their length");
        // No duplicate somas across tiles
        let mut us = somas.clone();
        us.sort();
        us.dedup();
        assert_eq!(us.len(), somas.len(), "no duplicate somas");
        // No duplicate dendritic sub-segments across tiles
        let mut um = seg_mids.clone();
        um.sort();
        um.dedup();
        assert_eq!(um.len(), seg_mids.len(), "no duplicate dendrite segments across tiles");
        // Branches crossing tile borders continue cleanly from exact shared endpoints
        let joined = border_ends.iter().filter(|e| border_starts.contains(*e)).count();
        assert!(joined > 10, "cross-border joined pieces {joined}");
        // a piece that goes on in the next tile keeps that end open (a rounded end would poke into the next piece);
        // the branches' tips are rounded (a tip where child branches start, at an angle, rounds the fork)
        for ((e, r), d) in border_ends.iter().zip(&end_rounded).zip(&last_dir) {
            let goes_on = first_dir.get(e).map_or(false, |ds| ds.iter().any(|f| f[0] * d[0] + f[1] * d[1] + f[2] * d[2] > 0.9999));
            assert!(!(*r && goes_on), "rounded end at a tile-face joint");
        }
        assert!(end_rounded.iter().filter(|r| **r).count() > 10, "tips rounded");
    }

    #[test]
    fn astrocyte_endfeet_reach_capillary_network_and_purkinje_fan_is_planar() {
        let j = serde_json::json!({
            "motifs": [
                {"name": "cap", "kind": "network", "levels": [4], "d_m": [0.0, 0.02], "pitch_m": 4e-5, "radius_m": 3.5e-6, "lattice": "capillary", "rgb": [0.75, 0.1, 0.12]},
                {"name": "astro", "kind": "neuron", "levels": [4], "d_m": [0.0, 0.02], "pitch_m": 5.5e-5, "prob": 0.9, "rgb": [0.55, 0.80, 0.70], "cell_type": "astrocyte",
                 "neuron": {"form": "astrocyte", "soma_m": [1.0e-5, 1.0e-5, 1.0e-5], "basal_n": 6, "basal_len_m": 4.5e-5, "cap_lattice": "capillary", "cap_pitch_m": 4e-5, "cap_jitter": 0.45, "cap_r_m": 3.5e-6}},
                {"name": "pk", "kind": "neuron", "levels": [4], "at_m": 0.00035, "pitch_m": 5.5e-5, "prob": 1.0, "rgb": [0.82, 0.72, 0.95], "cell_type": "purkinje_cell",
                 "neuron": {"form": "purkinje", "monolayer": true, "soma_m": [3.0e-5, 2.6e-5, 3.4e-5], "apical_len_m": 2.2e-4, "apical_r_m": [2.6e-6, 0.45e-6], "fan_width_m": 1.9e-4, "axon_len_m": 1.2e-4, "axon_r_m": 0.55e-6}}
            ]
        });
        let r = make_recipe(j);
        let body = Ball(0.01);
        let mut endfeet = 0usize;
        let mut pk_somas = 0usize;
        let mut pk_z_span = 0.0f64;
        let mut pk_y_span = 0.0f64;
        // x ~ 9.65 mm -> depth ~ 0.35 mm (Purkinje layer)
        for tx in 59..=61 {
            for ty in -1..=0 {
                let t = [tx, ty, 0];
                for b in r.region(&body, t) {
                    let k = b.kind.as_deref().unwrap_or("");
                    if k.ends_with("astrocyte_endfoot") {
                        endfeet += b.count;
                    }
                    if k.ends_with("purkinje_cell") && b.prim == Prim::Mesh {
                        pk_somas += b.count;
                    }
                    if k.ends_with("purkinje_dendrite") && b.prim == Prim::Tube {
                        // tissue_axis is z, outward normal at +x is x -> fan spreads in x-y, thin in z!
                        let npt = b.points.len() / 4;
                        let (mut zlo, mut zhi, mut ylo, mut yhi) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
                        for v in 0..npt {
                            let y = b.points[v * 4 + 1] as f64;
                            let z = b.points[v * 4 + 2] as f64;
                            ylo = ylo.min(y);
                            yhi = yhi.max(y);
                            zlo = zlo.min(z);
                            zhi = zhi.max(z);
                        }
                        if npt > 0 {
                            pk_y_span = pk_y_span.max(yhi - ylo);
                            pk_z_span = pk_z_span.max(zhi - zlo);
                        }
                    }
                }
            }
        }
        assert!(endfeet > 0, "astrocyte vascular end-feet generated");
        assert!(pk_somas > 0, "purkinje somas generated on 0.35 mm monolayer");
        assert!(pk_y_span > 5e-5, "purkinje fan spreads across folium ({pk_y_span})");
        assert!(pk_z_span < 1.6e-4, "purkinje fan stays constrained in z ({pk_z_span})");
    }
}
