//! Regional choroid plexus. Fronds, epithelial cells and capillary loops
//! use the same sheet anchors. The wall orientation and placement are
//! illustrative, not a segmentation of individual villi or fenestrae.
use super::*;

pub(super) fn append(motifs: &mut Vec<Motif>, cfg: &Value, sid: &str) -> Result<(), String> {
    let Some(direction) = cfg["normals"].get(sid) else {
        return Ok(());
    };
    let normal: V3 = serde_json::from_value(direction.clone()).map_err(|e| e.to_string())?;
    let mut regional = parse_motifs(cfg)?;
    if (dot(normal, normal) - 1.).abs() > 1e-6
        || regional.len() != 3
        || regional[0].kind != Kind::Sheet
        || !regional[0].protrude
        || regional[1].kind != Kind::Cover
        || regional[1].parent != Some(0)
        || regional[2].kind != Kind::Network
        || regional[2].parent != Some(0)
        || regional[2].rbc.is_none()
    {
        return Err(format!("invalid plexus recipe for {sid}"));
    }
    regional[0].plexus_normal = Some(normal);
    for m in &mut regional[1..] {
        m.parent = Some(motifs.len());
    }
    motifs.append(&mut regional);
    Ok(())
}

impl Recipe {
    // Illustrative hairpin within each frond. Its two legs enter the
    // subependyma; their connections to the wall network are unresolved.
    pub(super) fn choroidal_loops(
        &self,
        m: &Motif,
        parent: &Motif,
        pr: &Probe,
        tile: [i64; 3],
        out: &mut [Batch],
        base: usize,
        red: Option<usize>,
        corner: V3,
    ) {
        let (Some(rp), Some(ri)) = (m.rbc.as_ref(), red) else {
            return;
        };
        let (lo, hi) = tile_box(tile, self.edge);
        let reach = [parent.size[2] * (1. + parent.size_jit); 3];
        for v in self.instances(parent, pr, sub(lo, reach), add(hi, reach)) {
            let root = sub(v.c, mul(v.z, 0.5 * v.s[2]));
            let radius = 0.18 * v.s[0].min(v.s[1]);
            let turn = v.s[2] - 0.5 * v.s[0];
            let point = |x, z| add(root, add(mul(v.x, x), mul(v.z, z)));
            let mut pts = vec![point(-radius, -0.25 * v.s[2])];
            for i in 0..=4 {
                let a = std::f64::consts::PI * i as f64 / 4.;
                pts.push(point(-radius * a.cos(), turn + radius * a.sin()));
            }
            pts.push(point(radius, -0.25 * v.s[2]));
            // Match the existing instance shader's per-link motion convention.
            // One period across the loop prevents a phase jump at each bend.
            let len = |d: V3| dot(d, d).sqrt();
            let pitch = rp.vol / (rp.hct * std::f64::consts::PI * m.radius * m.radius);
            let cells = |l: f64| (l / pitch).round().max(1.) as usize;
            let (mut total, mut count) = (0., 0);
            for w in pts.windows(2) {
                let l = len(sub(w[1], w[0]));
                total += l;
                count += cells(l);
            }
            let period = total / (count as f64 * by_sex(rp.v, pr.body.male()));
            for (k, w) in pts.windows(2).enumerate() {
                if !owned(w[0], tile, self.edge) {
                    continue;
                }
                push_tube(
                    &mut out[base],
                    w,
                    m.radius,
                    corner,
                    [m.variants[0].class, 0., 0., 0.],
                    u(v.seed, k as i64),
                );
                let delta = sub(w[1], w[0]);
                let dir = norm(delta);
                let n = cells(len(delta));
                let step = len(delta) / n as f64;
                let width = rp.d.min(1.7 * m.radius);
                for i in 0..n {
                    push_mesh(
                        &mut out[ri],
                        mul(v.y, width),
                        mul(cross(dir, v.y), width),
                        mul(dir, rp.t),
                        add(w[0], mul(dir, step * i as f64)),
                        corner,
                        [rp.class, u(v.seed, 40), step / period, -step],
                        u(v.seed, 50 + (k * 64 + i) as i64),
                    );
                }
            }
        }
    }
}
