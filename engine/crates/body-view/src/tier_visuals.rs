//! Opt-in sectional indicators. All geometry is in material micrometres.
//! These normalized inputs are visual drives, not estimators of clot mass,
//! fluid volume, haemoglobin, matrix loss, clone size or drug efficacy.
use super::*;

#[derive(Default, Clone, Copy, PartialEq, Debug)]
pub(crate) struct Indicators {
    fibrin: f32,
    plug: f32,
    lysis: f32,
    pub fluid: f32,
    priming: f32,
    pub pits: f32,
    pub pallor: f32,
    clearance: f32,
    mucus: f32,
    bile: f32,
}
impl Indicators {
    pub fn set(&mut self, organ: &str, k: &str, x: f32) -> bool {
        let clot = matches!(organ, "arteries" | "vessels" | "heart" | "brain" | "skin");
        match k {
            "fibrin_clot_mesh" if clot => self.fibrin = x,
            "platelet_plug" if clot => self.plug = x,
            "clot_lysis_01" if clot => self.lysis = x,
            "interstitial_edema_01" if matches!(organ, "skin" | "liver" | "lungs" | "lymph") => {
                self.fluid = x
            }
            "lymph_node_priming_01" if matches!(organ, "lymph" | "skin" | "liver" | "lungs") => {
                self.priming = x
            }
            "osteolysis_01" if matches!(organ, "bone" | "bone_marrow") => self.pits = x,
            "anemia_pallor_01" if matches!(organ, "bone" | "bone_marrow") => self.pallor = x,
            "mucociliary_clearance_01" if organ == "lungs" => self.clearance = x,
            "airway_mucus" if organ == "lungs" => self.mucus = x,
            "cholestasis_01" if organ == "liver" => self.bile = x,
            _ => return false,
        }
        true
    }
    pub fn active(self) -> bool {
        self.fibrin
            + self.plug
            + self.fluid
            + self.priming
            + self.pits
            + self.pallor
            + self.clearance
            + self.mucus
            + self.bile
            > 0.
    }
    pub fn clot(self) -> bool {
        self.fibrin * (1. - self.lysis) + self.plug > 0.
    }
    pub fn vascular(self) -> bool {
        self.clot() || self.fluid > 0.
    }
    pub fn airway(self) -> bool {
        self.clearance + self.mucus > 0.
    }
    pub fn speed(self) -> f32 {
        self.clearance * (1. - 0.85 * self.mucus)
    }
    pub fn scoped(mut self, id: &str) -> Self {
        if !(id.ends_with(".l4") || id.contains(".l4.")) {
            return Self::default();
        }
        if !matches!(id, "tissue.airway.l4" | "tissue.airway_small.l4") {
            self.clearance = 0.;
            self.mucus = 0.;
        }
        if id != "tissue.liver.l4" {
            self.bile = 0.;
        }
        if !matches!(
            id,
            "tissue.lung.l4" | "tissue.liver.l4" | "skin.l4.epidermis_cells" | "tissue.lymphoid.l4"
        ) {
            self.fluid = 0.;
        }
        if id != "tissue.lymphoid.l4" {
            self.priming = 0.;
        }
        if !matches!(
            id,
            "tissue.artery.l4"
                | "heart.l4.cardiomyocyte_and_capillary"
                | "tissue.cortex.l4"
                | "skin.l4.epidermis_cells"
        ) {
            self.fibrin = 0.;
            self.plug = 0.;
            self.lysis = 0.;
        }
        if !matches!(
            id,
            "tissue.bone_spongy.l4" | "tissue.bone_shell.l4" | "tissue.bone.l4"
        ) {
            self.pits = 0.;
            self.pallor = 0.;
        }
        self
    }
    pub fn inherit(&mut self, other: Self, id: &str) {
        if id == "tissue.bone_spongy.l4" {
            self.pits = self.pits.max(other.pits);
            self.pallor = self.pallor.max(other.pallor);
        }
        if id == "tissue.lymphoid.l4" {
            self.priming = self.priming.max(other.priming);
        }
    }
}

#[derive(Default)]
pub(crate) struct Local {
    pub links: Vec<Link>,
    pub tufts: Vec<[V; 3]>,
    pub contacts: Vec<[V; 2]>,
    pub lymph: Vec<V>,
    pub mineral: Vec<V>,
    pub marrow: Vec<V>,
}

#[derive(Clone, Copy)]
pub(crate) struct Section {
    pub p: V,
    pub dir: V,
    pub r: f32,
    pub half: f32,
}
impl Section {
    pub fn mask(&self, center: [f32; 4], d: f64, mode: f32) -> [f32; 8] {
        let k = 1e-6 / d as f32;
        let x = add([center[0], center[1], center[2]], mul(self.p, k));
        let t = mul(self.dir, self.half * k);
        [x[0], x[1], x[2], self.r * k, t[0], t[1], t[2], mode]
    }
}

impl Local {
    pub fn push(&mut self, kind: &str, p: V) {
        match kind {
            "lymphocyte" if norm(p) < 86. => self.lymph.push(p),
            "osteocyte" | "bone_lining_cell" | "osteoclast" => self.mineral.push(p),
            "myelocyte" | "adipocyte" | "erythroblast" => self.marrow.push(p),
            _ => {}
        }
    }
    pub fn gather(&mut self, drive: Indicators, off: V, links: &[Link], tile: &Anchors) {
        if drive.vascular() {
            for l in links {
                let (a, b) = (add(l.a, off), add(l.b, off));
                let v = sub(b, a);
                let p = add(a, mul(v, (-dot(a, v) / dot(v, v).max(1e-6)).clamp(0., 1.)));
                if norm(p) < 100. {
                    self.links.push(Link { a, b, ..*l })
                }
            }
        }
        if drive.airway() {
            self.tufts.extend(
                tile.tufts
                    .iter()
                    .map(|&[p, x, z]| [add(off, p), x, z])
                    .filter(|a| norm(a[0]) < 115.),
            );
        }
        if drive.bile > 0. {
            self.contacts.extend(
                tile.contacts
                    .iter()
                    .map(|&[a, b]| [add(a, off), add(b, off)])
                    .filter(|p| norm(mul(add(p[0], p[1]), 0.5)) < 115.),
            );
        }
    }
    fn section(&self) -> Option<Section> {
        self.links
            .iter()
            .filter_map(|l| {
                let v = sub(l.b, l.a);
                let span = norm(v);
                if span < 9. {
                    return None;
                }
                let t = unit(v);
                let half = (span * 0.44).min(17.);
                let p = add(l.a, mul(t, (-dot(l.a, t)).clamp(half, span - half)));
                Some(Section {
                    p,
                    dir: t,
                    r: l.r,
                    half,
                })
            })
            .min_by(|a, b| (norm(a.p) - a.half * 0.65).total_cmp(&(norm(b.p) - b.half * 0.65)))
    }
}

// Read geometry once during upload. The original blobs, templates, draw
// buffers, picks, fields, and phase lanes stay unchanged.
#[derive(Default)]
pub(crate) struct Anchors {
    tufts: Vec<[V; 3]>,
    contacts: Vec<[V; 2]>,
}
impl Anchors {
    pub fn bytes(&self) -> usize {
        self.tufts.capacity() * 36 + self.contacts.capacity() * 24
    }
    pub fn cilia(&mut self, buf: &[u8]) {
        for row in buf.chunks_exact(80) {
            let col = |i: usize| {
                mul(
                    [
                        f32_at(row, i * 4),
                        f32_at(row, i * 4 + 16),
                        f32_at(row, i * 4 + 32),
                    ],
                    1e6,
                )
            };
            let (x, z) = (col(0), col(2));
            if norm(x) > 0. && norm(z) > 0. {
                self.tufts
                    .push([add(col(3), mul(z, 0.5)), unit(x), unit(z)])
            }
        }
    }
    // Lobule prisms: two cap triangles then a lateral quad per polygon
    // edge. Pair opposed side faces, never use the portal bile duct as a
    // canaliculus. Midlines are inferred visual guides, not resolved lumina.
    pub fn liver(&mut self, verts: &[u8], idx: &[u8]) {
        let mut faces: HashMap<[i32; 3], Vec<(V, V, V)>> = HashMap::new();
        for q in idx.chunks_exact(48) {
            let vi = [6usize, 7, 8, 11]
                .map(|k| u32::from_le_bytes(q[k * 4..k * 4 + 4].try_into().unwrap()) as usize);
            if vi.iter().any(|&i| i >= verts.len() / 40) {
                continue;
            }
            let [p, r, s, t] =
                vi.map(|i| std::array::from_fn(|k| f32_at(verts, i * 40 + k * 4) * 1e6));
            let a = mul(add(p, r), 0.5);
            let b = mul(add(s, t), 0.5);
            if norm(sub(b, a)) < 6. {
                continue;
            }
            let m = mul(add(a, b), 0.5);
            let cell = m.map(|x| (x / 5.).floor() as i32);
            let normal = unit(cross(sub(r, p), sub(s, p)));
            let mut matched = false;
            'check: for i in 0..27 {
                let key = [
                    cell[0] + i % 3 - 1,
                    cell[1] + (i / 3) % 3 - 1,
                    cell[2] + i / 9 - 1,
                ];
                if let Some(list) = faces.get_mut(&key) {
                    if let Some(k) = list.iter().position(|&(c, d, n)| {
                        dot(normal, n) < -0.96 && norm(sub(c, b)) < 2.75 && norm(sub(d, a)) < 2.75
                    }) {
                        let (c, d, _) = list.swap_remove(k);
                        self.contacts
                            .push([mul(add(a, d), 0.5), mul(add(b, c), 0.5)]);
                        matched = true;
                        break 'check;
                    }
                }
            }
            if !matched {
                faces.entry(cell).or_default().push((a, b, normal));
            }
        }
    }
}

impl Mesh {
    fn tag(&mut self, tag: f32) {
        self.instances.last_mut().unwrap()[13] = tag;
    }
    fn moving(&mut self, tag: f32, travel: V, phase: f32, rate: f32) {
        let i = self.instances.last_mut().unwrap();
        i[13] = tag;
        i[14] = phase;
        i[17..20].copy_from_slice(&travel);
        i[16] = rate;
    }
    fn clot(&mut self, c: Section, d: Indicators) {
        // Irregular cross-links inside a capped local chord. The platelet
        // drive is independent of fibrinolysis (alteplase does not directly
        // dissolve a platelet plug).
        let b = basis(c.dir);
        let at = |x: f32, r: f32, theta: f32| {
            add(
                c.p,
                along(
                    b,
                    [x * c.half, r * c.r * theta.sin(), r * c.r * theta.cos()],
                ),
            )
        };
        let remaining = d.fibrin * (1. - d.lysis);
        let fiber = (c.r * 0.031).min(0.17);
        if remaining > 0. {
            // Irregular rings of shared branch points span the local chord.
            // Lysis severs individual edges; the surviving ends recede.
            let rows = (c.half / 2.1).ceil() as usize + 2;
            let knot = |j: usize, k: usize| {
                let i = j * 8 + k % 8;
                let x = (j as f32 + 0.52 * noise(i + 361)) / rows as f32;
                let angle = (k % 8) as f32 * std::f32::consts::FRAC_PI_4
                    + 0.46 * noise(i + 232)
                    + 0.35 * j as f32;
                let rad = if k % 2 == 0 { 0.73 } else { 0.2 };
                at((x - 0.5) * 1.72, rad + 0.15 * noise(i + 914), angle)
            };
            for j in 0..rows {
                for k in 0..8 {
                    let a = knot(j, k);
                    for (s, (row, col)) in [(j, k + 1), (j + 1, k), (j + 1, k + 1)]
                        .into_iter()
                        .enumerate()
                    {
                        if row >= rows {
                            continue;
                        }
                        let key = (j * 8 + k) * 3 + s;
                        let w = ramp((remaining - noise(key + 211)) * 14. + 0.35);
                        if w <= 0. {
                            continue;
                        }
                        let length = 1. - d.lysis * (0.4 + 0.55 * noise(key + 191));
                        let v = mul(sub(knot(row, col), a), length);
                        let r = fiber * w.sqrt() * (1. - 0.64 * d.lysis);
                        self.shape(
                            add(a, mul(v, 0.5)),
                            v,
                            [norm(v) * 0.5 + r * 0.4, r, r],
                            if key % 3 == 0 { 0xffb53c } else { 0xffefbc },
                        );
                        self.tag(-211.);
                        self.mark("fibrin_strands");
                    }
                }
            }
        }
        let n = count(d.plug, (c.r * c.half * 0.29).clamp(6., 85.));
        for j in 0..n {
            let a = 2.399963 * j as f32;
            let p = at((noise(j + 96) - 0.5) * 1.5, 0.52 * noise(j + 81).sqrt(), a);
            let size = c.r.min(5.) * 0.265 * (0.75 + 0.42 * noise(j + 66)) * d.plug.sqrt();
            self.shape(
                p,
                along(b, [a.sin(), a.cos(), 1.]),
                [0.5 * size, size, size * 1.4],
                0xffc95d,
            );
            self.mark("activated_platelets");
            for k in 0..3 {
                let t = a + 2.094 * k as f32;
                self.rod(
                    p,
                    add(
                        p,
                        mul(along(b, [0.4 * t.cos(), t.cos(), t.sin()]), size * 1.62),
                    ),
                    0.135 * size,
                    0xffdf99,
                );
            }
        }
        let flow = d.fibrin * 4. * d.lysis * (1. - d.lysis);
        for j in 0..count(flow, 22.) {
            let t = 6.283185 * noise(j + 724);
            self.shape(
                at(0., 0.68 * noise(j + 51), t),
                c.dir,
                [fiber * 5., fiber * 1.65, fiber * 1.65],
                0xffe8a2,
            );
            self.moving(-212., mul(c.dir, 1.62 * c.half), noise(j + 96), 3.2);
            self.mark("fibrin_fragments");
        }
    }
    fn fluid(&mut self, s: &Local, amount: f32) {
        let mut links: Vec<_> = s.links.iter().collect();
        links.sort_by(|a, b| norm(add(a.a, a.b)).total_cmp(&norm(add(b.a, b.b))));
        let mut placed = vec![];
        for l in links {
            let p = mul(add(l.a, l.b), 0.5);
            let t = sub(l.b, l.a);
            let h = norm(t) * 0.52;
            if h < 3. || placed.iter().any(|&q| norm(sub(q, p)) < l.r * 2.) {
                continue;
            }
            let frame = basis(t);
            // Tangent crescents around the outside of the vessel leave the
            // whole axial file of erythrocytes unobstructed.
            let width = amount.sqrt() * l.r * 0.90;
            for k in 0..12 {
                let a = k as f32 * std::f32::consts::TAU / 12.;
                let offset = along(frame, [0., a.sin(), a.cos()]);
                let u = add(p, mul(offset, l.r + width));
                self.shape(
                    u,
                    unit(t),
                    [h, width, width],
                    if k % 3 == 0 { 0x84dcff } else { 0x68c8e3 },
                );
                self.tag(-213.);
            }
            self.mark("perivascular_fluid");
            placed.push(p);
            if placed.len() >= 18 {
                break;
            }
        }
    }

    fn mucosa(&mut self, local: &Local, d: Indicators) {
        let mut sites = local.tufts.clone();
        sites.sort_by(|a, b| norm(a[0]).total_cmp(&norm(b[0])));
        let mut used = Vec::new();
        let retained = d.mucus * (1. - d.speed());
        for (i, [p, x, z]) in sites.into_iter().enumerate() {
            if used.iter().any(|&q| norm(sub(q, p)) < 8.) {
                continue;
            }
            let h = 0.52 + 3.15 * retained;
            let c = add(p, mul(z, h * 0.95));
            self.shape(c, z, [h, 4.5, 4.5], tint(0x94e1d7, 0xffab43, retained));
            self.tag(-214.);
            self.mark("mucus_film");
            let seed = noise(i + 36);
            let a = add(c, mul(z, h * 0.92));
            self.shape(a, x, [1.9, 0.74, 0.72], 0xffe1a2);
            self.moving(-215., mul(x, 9.), seed, d.speed() * 0.75);
            self.mark("mucociliary_tracers");
            used.push(p);
            if used.len() >= 260 {
                break;
            }
        }
    }
    fn bile_plugs(&mut self, local: &Local, f: f32) {
        let mut lines = local.contacts.clone();
        lines.sort_by(|a, b| norm(add(a[0], a[1])).total_cmp(&norm(add(b[0], b[1]))));
        for (i, [a, b]) in lines.into_iter().take(350).enumerate() {
            let fill = ramp((f - 0.83 * noise(i + 18)) * 5.88);
            if fill <= 0. {
                continue;
            }
            let dx = sub(b, a);
            let p = add(a, mul(dx, 0.50));
            let r = 0.51 + 0.85 * fill;
            // One uninterrupted plug per apposed face pair. Vary the stain
            // between sites rather than overdrawing overlapping deposits.
            // The width is slightly exaggerated for section readability.
            self.shape(
                p,
                unit(dx),
                [norm(dx) * 0.44 * fill, r, r],
                tint(0x387321, 0xc5bf28, noise(i + 912)),
            );
            self.tag(-216.);
            self.mark("inferred_canalicular_plugs");
        }
    }
    fn pit(&mut self, local: &Local, load: f32) -> Option<Section> {
        // The spongy L4 recipe samples intra-trabecular osteocytes but
        // does not emit the L3 mineral surface. Estimate a local interface
        // only where the mineral and marrow populations meet.
        let mut mineral = local.mineral.clone();
        mineral.sort_by(|a, b| norm(*a).total_cmp(&norm(*b)));
        let (p, q) = mineral
            .into_iter()
            .take(32)
            .filter_map(|p| {
                let &q = local
                    .marrow
                    .iter()
                    .min_by(|a, b| norm(sub(**a, p)).total_cmp(&norm(sub(**b, p))))?;
                (norm(sub(q, p)) < 95.).then_some((p, q))
            })
            .min_by(|(p, q), (x, y)| norm(add(*p, *q)).total_cmp(&norm(add(*x, *y))))?;
        let n = unit(sub(q, p));
        let frame = basis(n);
        let c = mul(add(p, q), 0.5);
        let scale = load.sqrt();
        let at = |x, y, z| add(c, mul(along(frame, [z, x, y]), scale));
        let mut pad =
            |x, y, z, h, r, color| self.shape(at(x, y, z), n, mul([h, r, r], scale), color);
        pad(0., 0., -10., 11., 29., 0xe2c594);
        // Overlapping scoops at different depths make an irregular
        // scalloped rim. A multinucleated cell sits on the excavated side.
        for i in 0..8 {
            let t = i as f32 * 0.7853982;
            let r = 9. + 3. * noise(i + 9);
            pad(12. * t.cos(), 12. * t.sin(), -1.8, 3.0, r, 0x653738);
            pad(11. * t.cos(), 11. * t.sin(), -0.9, 2.45, r * 0.85, 0x986043);
        }
        self.shape(at(0., 0., 5.), n, mul([6.5, 17., 14.], scale), 0xc87558);
        for j in 0..8 {
            let t = 2.399963 * j as f32;
            let r = 4.9 * (j as f32).sqrt();
            let h = 5. + 5. * (1. - (r / 16.).powi(2)).sqrt();
            self.ball(at(t.cos() * r, t.sin() * r, h), 2.43 * scale, 0x573355);
            self.mark("osteoclast_nuclei");
        }
        for i in 0..18 {
            let a = std::f32::consts::TAU * i as f32 / 18.;
            self.rod(
                at(13. * a.cos(), 13. * a.sin(), 4.),
                at(17. * a.cos(), 17. * a.sin(), 0.6),
                0.85 * scale,
                0xf09a6d,
            );
        }
        self.mark("osteoclast_resorption_pits");
        Some(Section {
            p: c,
            dir: n,
            r: 26. * scale,
            half: 11. * scale,
        })
    }
    pub(super) fn indicators(&mut self, r: Response, s: &Sites, id: &str) -> Option<Section> {
        let d = r.tier;
        if !d.active() {
            return None;
        }
        let local = &s.local;
        if d.airway() {
            self.mucosa(local, d)
        }
        if d.bile > 0. {
            self.bile_plugs(local, d.bile)
        }
        if d.fluid > 0. {
            self.fluid(local, d.fluid)
        }
        if d.pits > 0. {
            return self.pit(local, d.pits);
        }
        if d.priming > 0. {
            // Use resident lymphocytes, not a second layer of invented
            // floating cells. The fragment shader colours clonal foci.
            if let Some(&p) = local
                .lymph
                .iter()
                .min_by(|a, b| norm(**a).total_cmp(&norm(**b)))
            {
                self.mark("lymphocyte_activation_focus");
                return Some(Section {
                    p,
                    dir: [1., 0., 0.],
                    r: 12. + 20. * d.priming,
                    half: 1.,
                });
            }
        }
        let section = if id == "tissue.artery.l4" {
            s.lumen_anchor().zip(s.lumen).map(|(p, n)| {
                let mut t = basis(n)[1];
                if let Some(a) = s
                    .intima
                    .iter()
                    .map(|q| sub(*q, p))
                    .filter(|q| norm(*q) > 10. && norm(*q) < 28.)
                    .min_by(|a, b| norm(*a).total_cmp(&norm(*b)))
                {
                    t = unit(sub(a, mul(n, dot(n, a))));
                }
                let height = if r.plaque > 0. {
                    (60. + 2. + 10. * (1. - r.instability)) * r.plaque.sqrt()
                } else {
                    0.
                };
                Section {
                    p: add(p, mul(n, 10. + height)),
                    dir: t,
                    r: 12.,
                    half: 22.,
                }
            })
        } else {
            local.section()
        };
        if let Some(c) = section.filter(|_| d.clot()) {
            self.clot(c, d)
        }
        section
    }
}

impl Indicators {
    pub fn host(
        self,
        u: &mut [u8],
        kind: &str,
        tpl: &str,
        section: Option<Section>,
        center: [f32; 4],
        d: f64,
        occupied: bool,
    ) {
        let signal = if self.pallor > 0. && kind == "erythrocyte" {
            self.pallor
        } else if self.airway() && tpl == "cilia_tuft" {
            -1. - self.speed()
        } else if self.priming > 0. && kind == "lymphocyte" {
            2. + self.priming
        } else if self.priming > 0. && kind == "lymphocyte_nucleus" {
            4. + self.priming
        } else {
            0.
        };
        if signal != 0. {
            u[172..176].copy_from_slice(&signal.to_le_bytes());
        }
        if occupied {
            return;
        }
        if let Some(c) = section {
            let mode = if self.pits > 0. {
                5.
            } else if self.priming > 0. {
                6.
            } else if wall(kind) {
                1.
            } else if blood(kind) && (self.fibrin * (1. - self.lysis)).max(self.plug) > 0.65 {
                2.
            } else if blood(kind) {
                0.
            } else if self.clot() || self.fluid > 0. {
                4.
            } else {
                0.
            };
            if mode > 0. {
                u[224..256].copy_from_slice(bytemuck::cast_slice(&c.mask(center, d, mode)));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn one_arterial_clot_thins_without_lysing_platelets() {
        let site = Section {
            p: [0.; 3],
            dir: [1., 0., 0.],
            half: 22.,
            r: 12.,
        };
        let mut strands = usize::MAX;
        for lysis in [0., 0.25, 0.5, 0.75, 1.] {
            let mut m = Mesh::default();
            m.clot(
                site,
                Indicators {
                    fibrin: 1.,
                    plug: 0.8,
                    lysis,
                    ..Default::default()
                },
            );
            assert_eq!(m.counts["activated_platelets"], 62);
            let n = m.counts.get("fibrin_strands").copied().unwrap_or(0);
            assert!(n < strands);
            assert_eq!(n == 0, lysis == 1.);
            assert_eq!(
                m.counts.contains_key("fibrin_fragments"),
                lysis > 0. && lysis < 1.
            );
            assert!(m.instances.iter().flatten().all(|v| v.is_finite()));
            for inst in &m.instances {
                let [x, y, z] = [inst[3], inst[7], inst[11]].map(|v| v * 1e6);
                assert!(x.abs() < site.half && y.hypot(z) < site.r);
            }
            strands = n;
        }
    }
    #[test]
    fn organ_scope_and_empty_sites() {
        let p=Profile::parse(r#"{"bone":{"osteolysis_01":0.9},"liver":{"cholestasis_01":1},"lungs":{"airway_mucus":1},"heart":{"fibrin_clot_mesh":1},"lymph":{"lymph_node_priming_01":1}}"#).unwrap();
        for bad in [
            "tissue.bone_spongy.l3",
            "tissue.liver_surface.l4",
            "tissue.lung.l4",
            "tissue.lymphoid.l3",
            "heart.l5.sarcomere",
            "skin.l4.epidermis_cells",
        ] {
            assert!(p.get(bad).is_none(), "{bad}");
        }
        for id in [
            "tissue.bone_spongy.l4",
            "tissue.liver.l4",
            "tissue.airway_small.l4",
            "heart.l4.cardiomyocyte_and_capillary",
            "tissue.lymphoid.l4",
        ] {
            let mut m = Mesh::default();
            let d = p.get(id).unwrap();
            assert!(m.indicators(d, &Sites::default(), id).is_none());
            assert!(m.instances.is_empty() && m.counts.is_empty());
        }
    }
    #[test]
    fn airway_transport_is_apical_and_stalls_with_clearance() {
        let mut s = Local::default();
        s.tufts.push([[2., 4., 0.], [0., 1., 0.], [0., 0., 1.]]);
        let mut h = 0.;
        for (clearance, mucus) in [(1., 0.25), (0., 1.)] {
            let mut m = Mesh::default();
            m.mucosa(
                &s,
                Indicators {
                    clearance,
                    mucus,
                    ..Default::default()
                },
            );
            let film = m.instances[0];
            let tracer = m.instances[1];
            assert!(film[11] > h);
            h = film[11];
            assert!(tracer[11] > film[11]);
            assert_eq!(tracer[17..20], [0., 9., 0.]);
            assert_eq!(tracer[16] == 0., clearance == 0.);
        }
    }
    #[test]
    fn no_orphan_pits_or_bile_tracks() {
        let mut s = Local::default();
        s.mineral.push([0.; 3]);
        let mut m = Mesh::default();
        assert!(m.pit(&s, 1.).is_none());
        s.marrow.push([24., 0., 0.]);
        assert!(m.pit(&s, 1.).is_some());
        assert_eq!(m.counts["osteoclast_nuclei"], 8);
        let mut a = Anchors::default();
        let mut vertices = [[0f32; 10]; 8];
        for (i, b) in vertices.iter_mut().enumerate() {
            b[0] = (i % 2) as f32 * 8e-6;
            b[1] = ((i / 2) % 2) as f32 * 14e-6;
            b[2] = (i / 4) as f32 * 1.2e-6;
        }
        let mut index = [0u32; 24];
        index[6..9].copy_from_slice(&[0, 1, 2]);
        index[11] = 3;
        index[18..21].copy_from_slice(&[6, 7, 4]);
        index[23] = 5;
        a.liver(
            bytemuck::cast_slice(&vertices),
            bytemuck::cast_slice(&index[0..12]),
        );
        assert!(a.contacts.is_empty());
        a.liver(
            bytemuck::cast_slice(&vertices),
            bytemuck::cast_slice(&index),
        );
        assert_eq!(a.contacts.len(), 1);
        let mut local = Local::default();
        local.contacts = a.contacts.clone();
        let mut bile = Mesh::default();
        bile.bile_plugs(&local, 1.);
        assert_eq!(bile.instances.len(), 1);
        assert_eq!(bile.instances[0][13], -216.);
        assert_eq!(bile.counts["inferred_canalicular_plugs"], 1);
        for p in a.contacts[0] {
            assert!((p[2] - 0.6).abs() < 0.01);
        }
    }
}
