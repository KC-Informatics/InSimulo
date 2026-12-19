//! Extramacular retinal illustration. See tools/retina_chart.py and
//! tools/retina_reference.py. Units inside the chart are micrometres.
//! The atlas shell supplies location only. No gradient-based layer inference.
use super::{add, class_of, dot, mul, owned, push_mesh, push_tube, sub, Batch, BodyQuery, GenInit, TileGenerator, V3};
use crate::gen::kidney_tissue::{mesh_batch, tube_batch};
use serde::Deserialize;
use std::collections::BTreeMap;

#[derive(Deserialize)]
struct Eye {
    c: V3,
    disc: V3,
    radius: f64,
    macula: V3,
    mr: f64,
    fovea: V3,
    grid: Vec<String>,
    #[serde(skip)]
    nodes: Vec<Vec<u16>>,
    anchor: V3,
}
#[derive(Deserialize)]
struct Row {
    name: String,
    template: String,
    tag: String,
    rgb: V3,
    size: V3,
    pitch: f64,
    z: f64,
    family: i32,
}
#[derive(Deserialize)]
struct Blood {
    diameter_m: f64,
    clearance_m: f64,
    end_inset_m: f64,
    min_pitch_m: f64,
    rates_hz: [f64; 3],
}
#[derive(Deserialize)]
struct Chart {
    erythrocytes: Option<Blood>,
    r: f64,
    limit: f64,
    step: f64,
    eyes: BTreeMap<String, Eye>,
    layers: Vec<Row>,
}
struct Section {
    chart: Chart,
    edge: f64,
    coarse: bool,
    child: Option<String>,
    seed: i64,
}
#[derive(Clone, Copy)]
struct Frame {
    center: V3,
    x: V3,
    y: V3,
    d: V3,
    scale: f64,
    ecc: f64,
}
impl Frame {
    fn depth(&self, z: f64) -> f64 {
        (z - 218.) * if z < 218. { self.scale } else { 1. } + 109. * self.scale - 39.
    }
    fn point(&self, z: f64) -> V3 {
        add(self.center, mul(self.d, z * 1e-6))
    }
}

pub(super) fn make(init: &GenInit, cfg: &serde_json::Value) -> Result<Box<dyn TileGenerator>, String> {
    let s = init.spec;
    let side = match init.structure_id {
        "retina_l" => "_l",
        "retina_r" => "_r",
        _ => return Err("expected main retinal shell".into()),
    };
    let a = decode(cfg, side)?;
    if a.layers.iter().any(|m| !init.templates.contains_key(&m.template)) {
        return Err("missing retina template".into());
    }
    if let Some(flow) = &a.erythrocytes {
        if s.level != 4
            || !init.templates.contains_key("rbc_retina")
            || !(flow.diameter_m > 0.0
                && flow.diameter_m <= flow.clearance_m
                && flow.clearance_m < 6e-6
                && flow.end_inset_m >= flow.diameter_m * 0.5
                && flow.min_pitch_m > flow.clearance_m
                && flow.rates_hz.iter().all(|x| *x > 0.0))
        {
            return Err("invalid retinal cell motion configuration".into());
        }
    }
    Ok(Box::new(Section {
        chart: a,
        edge: s.tile_edge_m,
        coarse: s.level == 3,
        child: s.children.first().cloned(),
        seed: 0,
    }))
}

fn decode(cfg: &serde_json::Value, side: &str) -> Result<Chart, String> {
    let mut a: Chart = serde_json::from_value(cfg.clone()).map_err(|e| e.to_string())?;
    a.eyes.retain(|k, _| k.ends_with(side));
    if a.eyes.len() != 2 || !(a.step > 0. && a.r > 0.) || a.layers.iter().any(|m| m.pitch <= 0.) {
        return Err("incomplete retinal section definition".into());
    }
    for eye in a.eyes.values_mut() {
        let n = (2. * a.limit / a.step) as usize + 1;
        if eye.grid.len() != n {
            return Err("retinal grid height".into());
        }
        for line in eye.grid.drain(..) {
            if line.len() != n * 3 || !line.is_ascii() {
                return Err("retinal grid width".into());
            }
            let row = (0..n)
                .map(|i| u16::from_str_radix(&line[i * 3..i * 3 + 3], 16))
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| e.to_string())?;
            eye.nodes.push(row);
        }
    }

    Ok(a)
}

/// Optional viewer query. Uses exactly the generated section, including its
/// unsupported cells. The loading code can verify the atlas at anchor().
pub struct RetinalFocus(Chart);
impl RetinalFocus {
    pub fn new(spec: &crate::gen::spec::GenSpec, subject: &str, sid: &str) -> Option<Box<Self>> {
        if !matches!(spec.id.as_str(), "tissue.retina.l3" | "tissue.retina.l4") {
            return None;
        }
        let side = match sid {
            "retina_l" => "_l",
            "retina_r" => "_r",
            _ => return None,
        };
        let mut a = decode(spec.recipe.as_ref()?.get("retina")?, side).ok()?;
        let key = format!("{subject}{side}");
        a.eyes.retain(|k, _| k == &key);
        if a.eyes.len() != 1 {
            return None;
        }
        Some(Box::new(Self(a)))
    }
    fn eye(&self) -> &Eye {
        self.0.eyes.values().next().unwrap()
    }
    pub fn anchor(&self) -> V3 {
        self.eye().anchor
    }
    fn sample(&self, p: V3) -> Option<(Frame,f64)> {
        let e = self.eye();
        let q = sub(p, e.c);
        let r = dot(q, q).sqrt();
        if !(0.0093..=0.01175).contains(&r) || q[2] >= r {
            return None;
        }
        let k = self.0.r * (2. / (1. - q[2] / r)).sqrt() / r;
        let fr = self.0.frame(e, q[0] * k, q[1] * k)?;
        let mid = sub(fr.center, e.c);
        let delta = (r - dot(mid, mid).sqrt())*1e6;
        (delta.abs()<39. + 109.*fr.scale).then_some((fr,delta))
    }
    pub fn contains(&self, p: V3) -> bool {
        self.sample(p).is_some()
    }
    /// Corresponding shell direction and within-layer depth, never a donor
    /// cell identity. Both eyes must support the point in their own charts.
    pub fn corresponding_point(&self, target: &Self, p: V3) -> Option<V3> {
        let (src, offset) = self.sample(p)?;
        let k = target.0.r * (2. / (1. - src.d[2])).sqrt();
        let dst = target.0.frame(target.eye(), k * src.d[0], k * src.d[1])?;
        // Invert the inner-band compression, then apply it in the other eye.
        let distance = offset - src.depth(218.);
        let z = 218. + if distance < 0. { distance / src.scale } else { distance };
        let out = dst.point(dst.depth(z));
        target.contains(out).then_some(out)
    }
    /// Display positions use the same depth transform as generated cell geometry.
    pub fn section(&self, p: V3) -> Option<serde_json::Value> {
        let (fr, offset) = self.sample(p)?;
        let bounds = [0.,36.,72.,101.,133.,159.,218.,282.,296.].map(|z|fr.depth(z));
        Some(serde_json::json!({"center":fr.center, "radial":fr.d, "bounds_um":bounds,
            "offset_um":offset, "eccentricity_um":fr.ecc}))
    }
}
impl Chart {
    fn frame(&self, eye: &Eye, u: f64, v: f64) -> Option<Frame> {
        if u * u + v * v >= self.limit * self.limit {
            return None;
        }
        let x = (u + self.limit) / self.step;
        let y = (v + self.limit) / self.step;
        let (i, j) = (x as usize, y as usize);
        if eye.nodes[j][i] & 2048 == 0 {
            return None;
        }
        let (f, g) = (x - i as f64, y - j as f64);
        let mut sum = 0.;
        for (dx, dy, w) in [(0, 0, (1. - f) * (1. - g)), (1, 0, f * (1. - g)), (0, 1, (1. - f) * g), (1, 1, f * g)] {
            sum += w * ((eye.nodes[j + dy][i + dx] & 2047) as f64);
        }
        let (x, y) = (u / self.r, v / self.r);
        let h = (1. - (x * x + y * y) * 0.25).sqrt();
        let d = [x * h, y * h, (x * x + y * y) * 0.5 - 1.];
        for (center, r) in [(eye.disc, eye.radius), (eye.macula, eye.mr)] {
            let q = sub(center, eye.c);
            let k = dot(q, d);
            if k > 0. && dot(q, q) - k * k <= (r + 0.0003).powi(2) {
                return None;
            }
        }
        let ecc = self.r * dot(d, eye.fovea).clamp(-1., 1.).acos();
        if !(3000.0..=20000.0).contains(&ecc) {
            return None;
        }
        let scale = 1. - 108. / 218. * ((ecc - 3000.) / 6000.).clamp(0., 1.);
        let t = 0.25 / h;
        Some(Frame {
            center: add(eye.c, mul(d, (9500. + sum) * 1e-6)),
            x: [x * x * t - h, x * y * t, -x],
            y: [-x * y * t, h - y * y * t, y],
            d,
            scale,
            ecc,
        })
    }
}

impl Section {
    fn noise(&self, i: i32, j: i32, group: i32, ch: i32) -> f64 {
        let k = (4 * group + ch) as u32;
        let mut x = (self.seed ^ (self.seed >> 32)) as u32
            ^ (i as u32).wrapping_mul(0x9e3779b1)
            ^ (j as u32).wrapping_mul(0x85ebca77)
            ^ k.wrapping_mul(0xc2b2ae3d);
        x = (x ^ (x >> 16)).wrapping_mul(0x7feb352d);
        x = (x ^ (x >> 15)).wrapping_mul(0x846ca68b);
        (x ^ (x >> 16)) as f64 / 4294967296. - 0.5
    }
    fn vessel(&self, i: i32, j: i32) -> (f64, f64) {
        (i as f64 * 80. + 34. * self.noise(i, j, 60, 0), j as f64 * 80. + 34. * self.noise(i, j, 60, 1))
    }
}
// One linear +Z slot per moving cell, as used by detail.wgsl. Red cells
// inherit the parent link's tile. Sampling a neighbour here never generates
// it. No additional vessels and no transport through inter-plexus bridges.
impl Section {
    #[allow(clippy::too_many_arguments)]
    fn red_cells(
        &self,
        flow: &Blood,
        node: &impl Fn(i32, i32) -> Option<Frame>,
        i: i32,
        j: i32,
        z: f64,
        di: i32,
        dj: i32,
        p: V3,
        q: V3,
        normal: V3,
        corner: V3,
        cells: &mut Batch,
    ) {
        use crate::gen::kidney_tissue::{cross, norm};
        let length = |v: V3| dot(v, v).sqrt();
        let reach = |i: i32, j: i32, p: V3, di: i32, dj: i32, along: V3| {
            let mut floor = flow.min_pitch_m;
            let mut stop = 0.;
            for (du, dv) in [(-di, -dj), (-dj, di), (dj, -di)] {
                let opposite = (du, dv) == (-di, -dj);
                let Some(fr) = node(i + du, j + dv)
                    .filter(|f| f.ecc <= std::f64::consts::FRAC_PI_2 * self.chart.r && (z != 97. || f.ecc <= 7000.))
                else {
                    if opposite {
                        stop = flow.end_inset_m
                    }
                    continue;
                };
                let other = norm(sub(fr.point(fr.depth(z)), p));
                let sin_half = 0.5 * length(sub(along, other));
                // Lower bound on centre separation is the sum of the
                // distances from this junction times sin(included angle/2).
                let fraction = if opposite { 0.9375 } else { 0.375 };
                floor = floor.max(flow.clearance_m / (fraction * sin_half));
            }
            (floor, stop)
        };
        let axis = norm(sub(q, p));
        let (a, head) = reach(i, j, p, di, dj, axis);
        let (b, tail) = reach(i + di, j + dj, q, -di, -dj, mul(axis, -1.));
        let travel = length(sub(q, p)) - head - tail;
        let count = (travel / a.max(b)) as usize;
        if count == 0 {
            return;
        }
        let spacing = travel / count as f64;
        let row = if di != 0 { j } else { i };
        let layer = if z == 36. {
            0
        } else if z == 97. {
            1
        } else {
            2
        };
        let jitter = (self.noise(row, layer, 61, dj) * 2.).round_ties_even() as i32;
        let phase = (3 + 9 * layer + 16 * dj + jitter).rem_euclid(32) as f64 / 32.;
        let (start, dir) = if self.noise(row, layer, 62, dj) < 0. {
            (sub(q, mul(axis, tail)), mul(axis, -1.))
        } else {
            (add(p, mul(axis, head)), axis)
        };
        let x = norm(cross(dir, normal));
        let size = flow.diameter_m;
        let speed = spacing * flow.rates_hz[layer as usize];
        for k in 0..count {
            let pos = add(start, mul(dir, k as f64 * spacing));
            push_mesh(
                cells,
                mul(x, size),
                mul(cross(dir, x), size),
                mul(dir, size),
                pos,
                corner,
                [9., phase, speed, -spacing],
                self.noise(i, j, 63, k as i32) + 0.5,
            );
        }
    }
}

impl TileGenerator for Section {
    fn set_global_seed(&mut self, seed: i64) {
        self.seed = seed;
    }
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let a = &self.chart;
        let edge = self.edge;
        let corner = tile.map(|i| i as f64 * edge);
        // Match actual fields even for headless callers without a subject flag.
        let Some(eye) = a.eyes.iter().find_map(|(name, e)| {
            if body.male().is_some_and(|m| m != name.starts_with("male_")) {
                return None;
            }
            body.field("signed_distance", e.anchor).filter(|p| p[0] < 0.).map(|_| e)
        }) else {
            return vec![];
        };
        let ctr = sub(add(corner, [edge * 0.5; 3]), eye.c);
        let dist = dot(ctr, ctr).sqrt();
        let half = 0.75f64.sqrt() * edge;
        if dist + half < 0.0093 || dist - half > 0.01175 {
            return vec![];
        }
        // Circumscribed angular cap times maximum Lambert stretch. No longitude seam.
        let alpha = (half / dist).asin();
        let theta = (-ctr[2] / dist).acos();
        if theta - alpha > 2. * (a.limit / (2. * a.r)).asin() {
            return vec![];
        }
        let radius = alpha * a.r / (0.5 * (theta + alpha)).cos();
        let uv = mul(ctr, a.r * (2. / (1. - ctr[2] / dist)).sqrt() / dist);
        let lo = uv.map(|x| (x - radius).max(-a.limit));
        let hi = uv.map(|x| (x + radius).min(a.limit));
        let range = |k: usize, p: f64, h: f64| ((lo[k] - h) / p).floor() as i32..=((hi[k] + h) / p).ceil() as i32;
        let mut out = vec![];
        let child = self.child.as_deref();
        // Several glyphs share one photoreceptor frame. The cache is tile-local
        // and keyed by the same (i,j) iteration as the reference generator.
        let mut receptors: Vec<Option<Frame>> = Vec::new();
        // Survey layers at one pitch use the same chart. Share the expensive
        // projection, but evaluate depth and tile ownership per lamina.
        let mut pitch_cached = None;
        let mut survey = Vec::new();
        for row in &a.layers {
            // Only the viewer sets this tag. The canonical chart and flow
            // vectors keep the original pigment marker and sample count.
            if self.coarse && row.tag.starts_with("retinal_lamina_") {
                // Adjacent survey patches share projected corners, so each
                // lamina bends with the registered globe instead of using
                // independently rotated box templates.
                let mut layer = super::sections::prisms(&row.tag);
                let pitch = row.pitch;
                if pitch_cached != Some(pitch) {
                    pitch_cached = Some(pitch);
                    survey.clear();
                    for i in range(0, pitch, pitch) {
                        for j in range(1, pitch, pitch) {
                            let u = i as f64 * pitch;
                            let v = j as f64 * pitch;
                            if let Some(fr) = a.frame(eye, u, v) {
                                survey.push((u, v, fr, None));
                            }
                        }
                    }
                }
                for &mut (u, v, fr, ref mut corners) in &mut survey {
                    if !owned(fr.point(fr.depth(row.z)), tile, edge) {
                        continue;
                    }
                    let frames = corners.get_or_insert_with(|| {
                        [(-0.5, -0.5), (-0.5, 0.5), (0.5, 0.5), (0.5, -0.5)]
                            .map(|(x, y)| a.frame(eye, u + pitch * x, v + pitch * y))
                    });
                    if let [Some(p), Some(q), Some(r), Some(s)] = *frames {
                        let ring = |z: f64| [p, q, r, s].map(|vtx| {
                            vtx.point(vtx.depth(row.z + z * row.size[2]))
                        });
                        super::sections::prism(&mut layer, &ring(0.5), &ring(-0.5), corner, row.rgb, 0.5);
                    }
                }
                if layer.count>0{out.push(layer)}
                continue;
            }
            if row.tag == "retinal_pigment_epithelial_cell" {
                let mut pigment = super::sections::prisms(&row.tag);
                let mut nuclei = mesh_batch("ball", Some("nucleus"), child);
                let pitch = row.pitch;
                let dy = 0.5*3f64.sqrt()*pitch;
                for i in range(0,pitch,pitch) {
                    for j in range(1,dy,pitch) {
                        let u = (i as f64 + 0.5*j.rem_euclid(2) as f64)*pitch;
                        let v = j as f64*dy;
                        let Some(fr) = a.frame(eye,u,v) else { continue };
                        let p = fr.point(fr.depth(row.z));
                        if !owned(p,tile,edge) { continue; }
                        let rank = self.noise(i,j,row.family,0)+0.5;
                        // Map shared corners back through the same chart.
                        let mut rings = [[p;6];2];
                        let mut valid = true;
                        for k in 0..6 {
                            let angle = -std::f64::consts::PI*(k as f64+0.5)/3.;
                            let r = pitch/3f64.sqrt();
                            if let Some(vtx) = a.frame(eye,u+r*angle.cos(),v+r*angle.sin()) {
                                for (side, z) in [0.5,-0.5].iter().enumerate() {
                                    rings[side][k] = vtx.point(vtx.depth(row.z+z*row.size[2]));
                                }
                            } else { valid=false; }
                        }
                        if !valid { continue; }
                        super::sections::prism(&mut pigment,&rings[0],&rings[1],corner,
                            [0.19+rank*0.08,0.071+rank*0.043,0.035],rank);
                        push_mesh(&mut nuclei,mul(fr.x,6e-6),mul(fr.y,6e-6),mul(fr.d,5e-6),p,corner,
                            [class_of([0.18,0.092,0.21]),rank,0.,0.],rank);
                    }
                }
                out.extend([pigment,nuclei].into_iter().filter(|b|b.count>0));
                continue;
            }
            let mut batch = mesh_batch(&row.template, (!row.tag.is_empty()).then_some(row.tag.as_str()), child);
            let pitch = row.pitch;
            let k = row.family;
            let offset = if self.coarse { 0. } else { 0.16 };
            let class = class_of(row.rgb);
            let cache = k == 40 && pitch == 10.;
            let first = cache && receptors.is_empty();
            let mut ix = 0;
            for i in range(0, pitch, pitch) {
                for j in range(1, pitch, pitch) {
                    let u = (i as f64 + offset * self.noise(i, j, k, 0)) * pitch;
                    let v = (j as f64 + offset * self.noise(i, j, k, 1)) * pitch;
                    let hit = if cache {
                        if first {
                            receptors.push(a.frame(eye, u, v));
                        }
                        let fr = receptors[ix];
                        ix += 1;
                        fr
                    } else {
                        a.frame(eye, u, v)
                    };
                    if k == 40 && (row.tag == "cone_photoreceptor") != (self.noise(i, j, 40, 3) + 0.5 < 1. / 21.) {
                        continue;
                    }
                    let Some(fr) = hit else { continue };
                    let n = self.noise(i, j, k, 2);
                    let z = row.z + if row.name.ends_with("soma") { 46. * n } else { 0. };
                    let start = fr.depth(z - row.size[2] * 0.5);
                    let stop = fr.depth(z + row.size[2] * 0.5);
                    let p = fr.point((start + stop) * 0.5);
                    if !owned(p, tile, edge) {
                        continue;
                    }
                    if !self.coarse && row.z > 36. && row.z < 134. {
                        let (x, y) =
                            self.vessel(4 * (u / 320. + 0.5).floor() as i32, 4 * (v / 320. + 0.5).floor() as i32);
                        if (u - x).hypot(v - y) < 4. + row.size[0].max(row.size[1]) * 0.5 {
                            continue;
                        }
                    }
                    let [x, y, z] = [row.size[0], row.size[1], stop - start].map(|s| s * 1e-6);
                    push_mesh(
                        &mut batch,
                        mul(fr.x, x),
                        mul(fr.y, y),
                        mul(fr.d, z),
                        p,
                        corner,
                        [class, n + 0.5, 0., 0.],
                        n + 0.5,
                    );
                }
            }
            if batch.count > 0 {
                out.push(batch)
            }
        }
        let mut cells = mesh_batch("rbc_retina", Some("erythrocyte"), None);
        let mut vessels = tube_batch("capillary", child);
        let node = |i, j| {
            let (u, v) = self.vessel(i, j);
            a.frame(eye, u, v)
        };
        // Topology is recovered from the same global lattice, never from
        // the current tile's partial list of visible links.
        let joint = |i: i32, j: i32, z: f64, p: V3, q: V3, fr: Frame| {
            use crate::gen::kidney_tissue::norm;
            let mut dirs = Vec::with_capacity(6);
            dirs.push(norm(sub(q, p)));
            let mut incident = |other| {
                if other != q {
                    dirs.push(norm(sub(other, p)));
                }
            };
            for (di, dj) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
                if let Some(n) = node(i + di, j + dj) {
                    if n.ecc <= std::f64::consts::FRAC_PI_2 * a.r && (z != 97. || n.ecc <= 7000.) {
                        incident(n.point(n.depth(z)));
                    }
                }
            }
            if i % 4 == 0 && j % 4 == 0 {
                let levels: &[f64] = if fr.ecc <= 7000. { &[36., 97., 134.] } else { &[36., 134.] };
                for pair in levels.windows(2) {
                    if pair[0] == z || pair[1] == z {
                        let next = pair[0] + pair[1] - z;
                        incident(fr.point(fr.depth(next)));
                    }
                }
            }
            crate::gen::batch::TubeJoint { center: sub(p, corner), dirs }
        };
        for i in range(0, 80., 160.) {
            for j in range(1, 80., 160.) {
                let Some(fr) = node(i, j) else { continue };
                if fr.ecc > std::f64::consts::FRAC_PI_2 * a.r {
                    continue;
                }
                let planes: &[f64] = if fr.ecc <= 7000. { &[36., 97., 134.] } else { &[36., 134.] };
                for (layer, &z) in planes.iter().enumerate() {
                    let bridge = planes.get(layer + 1).map_or(0., |next| next - z);
                    for (di, dj, dz) in [(1, 0, 0.), (0, 1, 0.), (0, 0, bridge)] {
                        if di + dj == 0 && (dz == 0. || i % 4 != 0 || j % 4 != 0) {
                            continue;
                        }
                        if self.coarse && (di * j + dj * i) % 2 != 0 {
                            continue;
                        }
                        let Some(end) = node(i + di, j + dj) else { continue };
                        if fr.ecc.max(end.ecc) > std::f64::consts::FRAC_PI_2 * a.r || (z == 97. && end.ecc > 7000.) {
                            continue;
                        }
                        let (p, q) = (fr.point(fr.depth(z)), end.point(end.depth(z + dz)));
                        if owned(mul(add(p, q), 0.5), tile, edge) {
                            push_tube(
                                &mut vessels,
                                &[p, q],
                                3e-6,
                                corner,
                                [class_of([0.75, 0.07, 0.09]), 0.5, 0., 0.],
                                0.5,
                            );
                            if !self.coarse {
                                vessels.tube_joints.push([
                                    joint(i, j, z, p, q, fr),
                                    joint(i + di, j + dj, z + dz, q, p, end),
                                ]);
                            }
                            if let Some(flow) = a.erythrocytes.as_ref().filter(|_| dz == 0.) {
                                self.red_cells(flow, &node, i, j, z, di, dj, p, q, fr.d, corner, &mut cells);
                            }
                        }
                    }
                }
            }
        }
        if vessels.count > 0 {
            out.push(vessels)
        }
        if cells.count > 0 {
            out.push(cells)
        }
        out
    }
}
