//! Batches (contract section 5), budget enforcement (thinning by rank) and the checksum of the test vectors
//! (heart-generators.md section 9). Port of the batch parts of `generators/kcgen.py`.
use crate::sha256::Sha256;

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Prim {
    Mesh,
    Tube,
    Spheres,
    Sheet,
}
impl Prim {
    pub fn name(self) -> &'static str {
        match self {
            Prim::Mesh => "mesh",
            Prim::Tube => "tube",
            Prim::Spheres => "spheres",
            Prim::Sheet => "sheet",
        }
    }
}

/// Provenance tiers ordered strongest to weakest, so `max` is the weakest.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Tier {
    Measured = 0,
    Statistical = 1,
    Predicted = 2,
    Illustrative = 3,
}
impl Tier {
    pub fn name(self) -> &'static str {
        ["measured", "statistical", "predicted", "illustrative"][self as usize]
    }
    pub fn parse(s: &str) -> Tier {
        match s {
            "measured" => Tier::Measured,
            "statistical" => Tier::Statistical,
            "predicted" => Tier::Predicted,
            _ => Tier::Illustrative,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Thinning {
    pub drawn_fraction: f64,
    pub true_count: f64,
    pub rule: String,
}

/// Render-only neighbourhood, including incident links owned by adjacent tiles.
#[derive(Clone, Debug)]
pub struct TubeJoint {
    pub center: [f64; 3],
    pub dirs: Vec<[f64; 3]>, // unit directions leaving the joint, own link first
}

#[derive(Clone, Debug)]
pub struct Batch {
    pub prim: Prim,
    pub template: Option<String>,
    pub tier: Tier,
    pub species: String,
    pub child: Option<String>,
    pub kind: Option<String>,
    pub thinning: Option<Thinning>,
    pub count: usize,
    /// n x 12 (3x4 row-major) for mesh / spheres, empty otherwise
    pub transforms: Vec<f32>,
    /// n x 4: colour class, phase, two free values
    pub params: Vec<f32>,
    /// tube: x y z r per control point; sheet: x y z 0
    pub points: Vec<f32>,
    /// tube: start offset of each polyline; sheet: triangles (global vertex numbers)
    pub index: Vec<u32>,
    /// per instance rank in [0,1) used by the thinning rule (not part of the output)
    pub rank: Vec<f64>,
    /// Optional non-canonical owner lattice key, paired with each drawn instance.
    /// Shared by ventricular cells and their L5 sub-elements across tile sizes.
    pub cell_lineage: Vec<u64>,
    pub pyramidal_axon: bool,
    /// the direction this batch's muscle shortens along when it contracts (unit, world; heart muscle): the viewer
    /// deforms the tile round the focus with the heartbeat. Not part of the checksum.
    pub axis: Option<[f64; 3]>,
    /// its rhythm (Hz; 0 = the heartbeat) and peak shortening (0 = the viewer's default for heart muscle)
    pub rhythm_hz: f64,
    pub peak: f64,
    /// the direction this batch's fibres run (unit, world; muscle fibres, collagen bundles), whether or not they contract:
    /// the guided zoom lands side-on to it (end-on, fibres read as columns). Not part of the checksum.
    pub fibre: Option<[f64; 3]>,
    /// optional dimensionless drug clearance coordinate xi >= 0 solved from `drugflow` on the drawn bed:
    /// per-instance for Mesh/Sheet, or per-control-point (points.len()/4) / per-polyline (count) for Tube.
    /// Empty when unused. Not part of the test-vector checksum or budget byte count.
    pub drug_xi: Vec<f32>,
    /// optional per-instance RBC animation parameters [phase, speed_m_s, flow_w_code] packed into GPU
    /// instance prm.yzw by TileOut (used by heart_l4 and skin_l4 so test-vector checksums stay unchanged).
    /// Empty when unused. Not part of the test-vector checksum or budget byte count.
    pub rbc_flow: Vec<[f32; 3]>,
    /// Optional mesh Hermite spans: local end, both tangents and endpoint diameters.
    /// Start comes from the canonical transform. Reuses the GPU instance payload.
    pub rbc_path: Vec<[f32; 11]>,
    /// optional per-instance (Mesh/Spheres) or per-point (Tube/Sheet) oxygen transport coordinates
    /// `[axial_s, radial_rho]` solved from the tile's drawn capillaries (`oxygen.rs`):
    /// `axial_s in [0, 1]` along blood flow (`< 0` unused), `radial_rho = 0` in capillary lumen / RBCs
    /// or `d_cap / R_k > 0` for tissue cells. Not part of the test-vector checksum or budget byte count.
    pub o2_coord: Vec<[f32; 2]>,
    /// optional per-instance oxygen gradient [ds_dx, drho_core] packed into GPU o2.zw (e.g. heart_l4
    /// per-vertex radial + axial Krogh diffusion across cardiomyocytes). Non-canonical.
    pub o2_grad: Vec<[f32; 2]>,
    /// optional per-polyline rounded ends for Tube (bit 0: round the start, bit 1: round the end), set only where an
    /// end is free (a scattered vessel piece, a fibre leaving the tissue, a dendrite's tip); empty = all ends open.
    /// Pieces laid end to end (fibre pieces, capillary segments, a process cut at a tile face) keep their joints open:
    /// a rounded end there pokes into the next piece and showed as a flat disc or ring wherever the view's cut plane
    /// passed near the joint. Not part of the checksum or budget byte count.
    pub tube_caps: Vec<u8>,
    /// Only equal-radius retinal L4 links. Canonical centre lines stay unchanged.
    pub tube_joints: Vec<[TubeJoint; 2]>,
    /// Sheet only: every piece is a packed-cell prism laid out as `recipe::packed` builds it (k top corners, k base
    /// corners, the top's centre, the base's centre; per side a top-fan triangle, a base-fan triangle and a wall quad).
    /// `geom::expand_sheets` then shades the top, the walls and the base each on its own: the walls round smoothly from
    /// one to the next however sharp the corner, and the rim stays a clean edge. Not part of the checksum.
    pub sheet_prisms: bool,
    /// Viewer-only packed-cell relief. Excluded from vector and cell counts.
    pub(crate) epithelium: Option<super::geom::epithelium::Profile>,
}

impl Batch {
    pub fn new(prim: Prim, template: Option<&str>, tier: Tier, species: &str, child: Option<&str>) -> Batch {
        Batch {
            prim,
            template: template.map(|t| t.to_string()),
            tier,
            species: species.to_string(),
            child: child.map(|c| c.to_string()),
            kind: None,
            thinning: None,
            count: 0,
            transforms: vec![],
            params: vec![],
            points: vec![],
            index: vec![],
            rank: vec![],
            cell_lineage: vec![],
            pyramidal_axon: false,
            axis: None,
            rhythm_hz: 0.0,
            peak: 0.0,
            fibre: None,
            drug_xi: vec![],
            rbc_flow: vec![],
            rbc_path: vec![],
            o2_coord: vec![],
            o2_grad: vec![],
            tube_caps: vec![],
            tube_joints: vec![],
            sheet_prisms: false,
            epithelium: None,
        }
    }
    /// Record the ends of the polyline just pushed (`tube_caps`), as long as every earlier polyline has its entry.
    pub fn mark_tube_ends(&mut self, ends: u8) {
        if self.tube_caps.len() + 1 == self.count {
            self.tube_caps.push(ends);
        }
    }
    pub fn bytes(&self) -> usize {
        self.transforms.len() * 4 + self.params.len() * 4 + self.points.len() * 4 + self.index.len() * 4
    }
    /// Keep the instances with `keep[i]`; tube / sheet point ranges are rebuilt exactly as `kcgen.select` does.
    pub fn select(&self, keep: &[bool]) -> Batch {
        let mut o = self.clone();
        o.count = keep.iter().filter(|k| **k).count();
        o.params = vec![];
        o.rank = vec![];
        o.cell_lineage.clear();
        let xi_per_inst = self.drug_xi.len() == self.count && self.count > 0;
        let xi_per_pt = self.prim == Prim::Tube && self.drug_xi.len() == self.points.len() / 4 && !self.drug_xi.is_empty();
        let has_flow = self.rbc_flow.len() == self.count && self.count > 0;
        let o2_per_pt = matches!(self.prim, Prim::Tube | Prim::Sheet)
            && self.o2_coord.len() == self.points.len() / 4
            && !self.o2_coord.is_empty();
        let o2_per_inst = !o2_per_pt && self.o2_coord.len() == self.count && self.count > 0;
        let has_o2_grad = self.o2_grad.len() == self.count && self.count > 0;
        let has_caps = self.tube_caps.len() == self.count && self.count > 0;
        o.drug_xi = vec![];
        o.rbc_flow = vec![];
        o.rbc_path = vec![];
        o.o2_coord = vec![];
        o.o2_grad = vec![];
        o.tube_caps = vec![];
        if !o.tube_joints.is_empty() {
            let mut flags = keep.iter();
            o.tube_joints.retain(|_| flags.next() == Some(&true));
        }
        for (i, k) in keep.iter().enumerate() {
            if *k {
                o.params.extend_from_slice(&self.params[i * 4..i * 4 + 4]);
                o.rank.push(self.rank[i]);
                if self.cell_lineage.len()==self.count {o.cell_lineage.push(self.cell_lineage[i]);}
                if xi_per_inst && !xi_per_pt {
                    o.drug_xi.push(self.drug_xi[i]);
                }
                if self.rbc_path.len()==self.count { o.rbc_path.push(self.rbc_path[i]); }
                if has_flow {
                    o.rbc_flow.push(self.rbc_flow[i]);
                }
                if o2_per_inst {
                    o.o2_coord.push(self.o2_coord[i]);
                }
                if has_o2_grad {
                    o.o2_grad.push(self.o2_grad[i]);
                }
                if has_caps {
                    o.tube_caps.push(self.tube_caps[i]);
                }
            }
        }
        match self.prim {
            Prim::Mesh | Prim::Spheres => {
                o.transforms = vec![];
                for (i, k) in keep.iter().enumerate() {
                    if *k {
                        o.transforms.extend_from_slice(&self.transforms[i * 12..i * 12 + 12]);
                    }
                }
            }
            Prim::Tube => {
                let starts: Vec<usize> = self.index.iter().map(|v| *v as usize).collect();
                let npt = self.points.len() / 4;
                o.points = vec![];
                o.index = vec![];
                for (i, k) in keep.iter().enumerate() {
                    if *k {
                        let (s, e) = (starts[i], if i + 1 < starts.len() { starts[i + 1] } else { npt });
                        o.index.push((o.points.len() / 4) as u32);
                        o.points.extend_from_slice(&self.points[s * 4..e * 4]);
                        if xi_per_pt {
                            o.drug_xi.extend_from_slice(&self.drug_xi[s..e]);
                        }
                        if o2_per_pt {
                            o.o2_coord.extend_from_slice(&self.o2_coord[s..e]);
                        }
                    }
                }
            }
            Prim::Sheet => {
                let n = self.count;
                let ntri_each = if n > 0 { self.index.len() / n } else { 0 };
                o.points = vec![];
                o.index = vec![];
                let mut f = 0u32;
                let mut j = 0;
                for (i, k) in keep.iter().enumerate() {
                    if !*k {
                        continue;
                    }
                    let first = self.params[i * 4 + 2] as u32;
                    let nv = self.params[i * 4 + 3] as u32;
                    o.points.extend_from_slice(&self.points[first as usize * 4..(first + nv) as usize * 4]);
                    if o2_per_pt {
                        o.o2_coord.extend_from_slice(&self.o2_coord[first as usize..(first + nv) as usize]);
                    }
                    for t in &self.index[i * ntri_each..(i + 1) * ntri_each] {
                        o.index.push(t - first + f);
                    }
                    o.params[j * 4 + 2] = f as f32;
                    o.params[j * 4 + 3] = nv as f32;
                    f += nv;
                    j += 1;
                }
            }
        }
        o
    }
}

/// Port of `kcgen.enforce_budget`: if the place exceeds max_instances or max_bytes, thin batches from the LAST to the
/// FIRST, dropping the highest ranks first. Returns true when anything was thinned.
pub fn enforce_budget(batches: &mut Vec<Batch>, max_instances: usize, max_bytes: usize) -> bool {
    let totals = |b: &Vec<Batch>| (b.iter().map(|x| x.count).sum::<usize>(), b.iter().map(|x| x.bytes()).sum::<usize>());
    let (mut n, mut nb) = totals(batches);
    let mut thinned = false;
    for bi in (0..batches.len()).rev() {
        if n <= max_instances && nb <= max_bytes {
            break;
        }
        let b = &batches[bi];
        if b.count == 0 {
            continue;
        }
        let over_n = n.saturating_sub(max_instances);
        let per_b = b.bytes() as f64 / b.count as f64;
        let over_b = nb.saturating_sub(max_bytes);
        let drop = b.count.min(over_n.max((over_b as f64 / per_b.max(1e-9)).ceil() as usize));
        // stable argsort of the ranks (numpy kind='stable')
        let mut order: Vec<usize> = (0..b.count).collect();
        order.sort_by(|a, c| b.rank[*a].partial_cmp(&b.rank[*c]).unwrap_or(std::cmp::Ordering::Equal));
        let mut keep = vec![false; b.count];
        for &i in order.iter().take(b.count - drop) {
            keep[i] = true;
        }
        let mut nb2 = b.select(&keep);
        if drop > 0 {
            let before = b.count as f64;
            nb2.thinning = Some(Thinning {
                drawn_fraction: nb2.count as f64 / before,
                true_count: before,
                rule: "per-tile budget: highest ranks dropped first".into(),
            });
        }
        batches[bi] = nb2;
        thinned = true;
        let t = totals(batches);
        n = t.0;
        nb = t.1;
    }
    thinned
}

fn q(a: f64, unit: f64) -> i64 {
    (a / unit).round_ties_even() as i64
}

/// Canonical bytes of one batch (header JSON with sorted keys + arrays rounded to fixed units, little endian).
pub fn batch_canonical(b: &Batch, edge: f64) -> Vec<u8> {
    let js = |o: &Option<String>| match o {
        Some(s) => format!("\"{}\"", s),
        None => "null".into(),
    };
    let head = format!(
        "{{\"child\":{},\"count\":{},\"primitive\":\"{}\",\"species\":\"{}\",\"template\":{},\"tier\":\"{}\"}}",
        js(&b.child),
        b.count,
        b.prim.name(),
        b.species,
        js(&b.template),
        b.tier.name()
    );
    let mut out = vec![];
    out.extend_from_slice(&(head.len() as u32).to_le_bytes());
    out.extend_from_slice(head.as_bytes());
    let n = b.transforms.len() / 12;
    out.extend_from_slice(&(n as u64).to_le_bytes());
    for r in 0..n {
        for c in 0..12 {
            let unit = if c == 3 || c == 7 || c == 11 { edge * 1e-7 } else { 1e-6 };
            out.extend_from_slice(&q(b.transforms[r * 12 + c] as f64, unit).to_le_bytes());
        }
    }
    let np = b.params.len() / 4;
    out.extend_from_slice(&(np as u64).to_le_bytes());
    for v in &b.params {
        out.extend_from_slice(&q(*v as f64, 1e-4).to_le_bytes());
    }
    let m = b.points.len() / 4;
    out.extend_from_slice(&(m as u64).to_le_bytes());
    for v in &b.points {
        out.extend_from_slice(&q(*v as f64, edge * 1e-7).to_le_bytes());
    }
    out.extend_from_slice(&(b.index.len() as u64).to_le_bytes());
    for v in &b.index {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out
}

pub fn checksum(batches: &[Batch], edge: f64) -> String {
    let mut h = Sha256::new();
    for b in batches {
        h.update(&batch_canonical(b, edge));
    }
    h.finish().iter().map(|x| format!("{:02x}", x)).collect()
}
