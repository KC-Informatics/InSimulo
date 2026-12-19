//! Versioned parent-local generator entry points shared by the renderer
//! and the CPU/WASM regression vectors. No world xyz is converted to f32.
use super::{cell_l5_organelles as cell, cell_l6_molecular as mol, skeletal_l5_sarcomere as sar};
use crate::math::V3;
use cell::{vec, Handle, Parent, Scene};
use serde::Deserialize;
use serde_json::{json, Value};

pub fn route(p: cell::Profile, level: u8, crista: bool) -> &'static str {
    if level == 5 {
        return cell::ID;
    }
    if !crista {
        match p.surface {
            "cardiac_myocyte" => return sar::CARDIAC,
            "skeletal_myocyte" => return sar::SKELETAL,
            _ => {}
        }
    }
    mol::ID
}

pub fn generate(p: &Parent, width_nm: f64, motion: sar::Motion, crista: bool) -> (Scene, V3) {
    let mut scene = Scene::default();
    let mut site = p.site(if width_nm < 700. { 6 } else { 5 });
    if crista {
        cell::organelles(p, &mut scene);
        if let Some(t) = scene.shapes.iter().find(|t| t.name == "crista_ridge") {
            site = t.at;
            if width_nm < 700. {
                scene.shapes.clear();
                mol::patch(p, &mut scene, site, width_nm, true);
            }
        } else {
            scene.shapes.clear()
        }
    } else if p.profile.muscle() {
        if width_nm >= 700. {
            cell::organelles(p, &mut scene)
        }
        sar::filaments(p, &mut scene, width_nm, motion);
    } else {
        if width_nm >= 700. {
            cell::organelles(p, &mut scene)
        }
        if width_nm < 1000. {
            mol::patch(p, &mut scene, p.site(6), width_nm, false)
        }
    }
    (scene, site)
}

/// A displacement in parent coordinates, carried into the resting body
/// frame, then transported exactly once by the local material derivative.
/// Camera and anchor translations cancel before any precision reduction.
pub fn relative(p: &Parent, local_nm: V3, focus: V3, pose: Option<[[f64; 3]; 3]>) -> V3 {
    let v = (p.origin - focus) * 1e9 + p.direction(local_nm);
    transport(v, pose)
}
pub fn transport(v: V3, pose: Option<[[f64; 3]; 3]>) -> V3 {
    pose.map_or(v, |m| vec(m[0]) * v.x + vec(m[1]) * v.y + vec(m[2]) * v.z)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Vector {
    handle: Handle,
    origin_m: [f64; 3],
    axes: [[f64; 3]; 2],
    radius_nm: f64,
    width_m: f64,
    #[serde(default)]
    phase: f64,
    #[serde(default)]
    strain: f64,
    #[serde(default)]
    crista: bool,
    #[serde(default)]
    specialised: bool,
    patch: Option<[i32; 2]>,
    pose: Option<[[f64; 3]; 3]>,
}
/// This is a geometry test vector, not evidence of runtime registration.
/// No caller-supplied vector can modify the actual viewer or progress matrix.
pub fn vector(input: &str) -> Result<Value, String> {
    let r: Vector = serde_json::from_str(input).map_err(|e| e.to_string())?;
    if !(1e-7..=1e-5).contains(&r.width_m)
        || !(0.0..=1.0).contains(&r.phase)
        || !(0.0..=0.25).contains(&r.strain)
    {
        return Err("outside spatial domain".into());
    }
    let mut p = Parent::new(
        r.handle,
        vec(r.origin_m),
        vec(r.axes[0]),
        vec(r.axes[1]),
        r.radius_nm,
    )
    .ok_or("invalid parent frame or cell type")?;
    p.specialised = r.specialised;
    if let Some(cols) = r.pose {
        let [x, y, z] = cols.map(vec);
        if !(0.001..=10.).contains(&x.cross(y).dot(z))
            || cols.iter().flatten().any(|v| v.abs() > 5.)
        {
            return Err("invalid material frame".into());
        }
    }
    if let Some([i, j]) = r.patch {
        if i.abs_diff(0) > 1024 || j.abs_diff(0) > 1024 {
            return Err("invalid patch".into());
        }
        let ix = i as i64 * 32;
        let iz = j as i64 * 32;
        let sample = |x, z| mol::lipid(&p, x, z).arr();
        // Enumerate an overlap halo, assigning a jittered site to exactly
        // one half-open patch by its actual position.
        let mut owned = 0;
        let mut mean = 0.;
        for x in ix - 16..=ix + 16 {
            for z in iz - 16..=iz + 16 {
                let pos = mol::lipid(&p, x, z);
                if mol::owner(pos.x, pos.z) == [i as i64, j as i64] {
                    owned += 1;
                    mean += pos.x - x as f64 * 3.;
                }
            }
        }
        let seam = |off| {
            (0..32)
                .map(|z| sample(ix + off, iz + z - 16))
                .collect::<Vec<_>>()
        };
        let cross = |off| {
            (0..32)
                .map(|x| sample(ix + x - 16, iz + off))
                .collect::<Vec<_>>()
        };
        return Ok(
            json!({"owned":owned,"mean_jitter_nm":mean/owned as f64,"left":seam(-16),"right":seam(16),"near":cross(-16),"far":cross(16),
    "owner":mol::owner(i as f64*mol::EDGE,j as f64*mol::EDGE),
    "seed":mol::seed(&p,ix,iz).to_string(),"pitch_nm":3.0}),
        );
    }
    let mut m = sar::Motion::rest(p.profile);
    m.period *= 1. - r.strain;
    m.phase = r.phase;
    m.duty = r.strain * 1.6;
    let (scene, site) = generate(&p, r.width_m * 1e9, m, r.crista);
    if scene.clipped || scene.shapes.is_empty() {
        return Err("no complete child geometry".into());
    }
    let focus = p.world(site);
    let objects:Vec<_>=scene.shapes.iter().map(|s|json!({"kind":s.name,"compartment":s.compartment,"local_nm":s.at.arr(),"radii_nm":s.radii.arr(),"axes":s.axes.map(|a|a.arr()),"relative_nm":relative(&p,s.at,focus,r.pose).arr()})).collect();
    Ok(
        json!({"handle":p.handle,"identity":p.seed.to_string(),"width_m":r.width_m,
 "version":cell::VERSION,"profile":p.profile,"isoform":sar::isoform(p.profile),
 "focus_m":focus.arr(),"site_nm":site.arr(),"round_trip_nm":p.local(focus).arr(),
 "period_nm":if p.profile.muscle(){Some(m.period)}else{None},
 "generator":route(p.profile,if r.width_m<7e-7{6}else{5},r.crista),
 "tier":"illustrative","mode":"anchored","objects":objects}),
    )
}

/// Optional sidecar attached to the original worker batch. Mesh rows use
/// their original transforms. Sheets use their own geometry. An axon
/// branch split by the tile plane can never own a terminal there.
/// Row = tile-relative centre, longitudinal axis, outward axis, radius.
pub fn child_frames(b: &super::batch::Batch, pick: &[f32]) -> Vec<f32> {
    use super::batch::Prim;
    let kind = b
        .kind
        .as_deref()
        .unwrap_or("")
        .rsplit('#')
        .next()
        .unwrap_or("");
    let name = b.template.as_deref().unwrap_or("");
    let key = if name == "sarcomere_prism" {
        name
    } else {
        kind
    };
    if name.contains("nucleus")
        || name.starts_with("nuc_")
        || matches!(name, "brush_border" | "cilia_tuft")
        || !cell::PROFILES.iter().any(|p| p.kind == key)
    {
        return vec![];
    }
    let mut rows = Vec::with_capacity(10 * b.count);
    let point = |i: usize| {
        let a = &b.points[i * 4..];
        vec([a[0] as f64, a[1] as f64, a[2] as f64])
    };
    for (i, hit) in pick.chunks_exact(4).enumerate() {
        let mut pos = vec([hit[0] as f64, hit[1] as f64, hit[2] as f64]);
        let (x, y, r) = match b.prim {
            Prim::Mesh | Prim::Spheres => {
                let t = &b.transforms[i * 12..];
                let axis = |k: usize| vec([t[k] as f64, t[4 + k] as f64, t[8 + k] as f64]);
                let y = match kind {
                    "proximal_tubule_epithelial_cell" => -axis(2),
                    "podocyte" => axis(2),
                    _ => axis(1),
                };
                let r = if y.len() > 0.001 {
                    hit[3] as f64 * 0.6
                } else {
                    0.5 * y.len()
                };
                (axis(0), y, r)
            }
            Prim::Tube => {
                let a = b.index[i] as usize;
                let z = b
                    .index
                    .get(i + 1)
                    .map_or(b.points.len() / 4, |q| *q as usize);
                if z <= a + 1
                    || (kind == "axon"
                        && (!b.pyramidal_axon || b.tube_caps.get(i).copied().unwrap_or(0) & 2 == 0))
                {
                    rows.extend_from_slice(&[0.; 10]);
                    continue;
                }
                let tangent = (point(z - 1) - point(z - 2)).norm();
                let perp = tangent
                    .cross(if tangent.z.abs() < 0.9 {
                        cell::Z
                    } else {
                        cell::Y
                    })
                    .norm();
                let r = b.points[(z - 1) * 4 + 3] as f64;
                if kind == "axon" {
                    pos = point(z - 1);
                    (perp, tangent, r)
                } else {
                    let mid = (a + z - 1) / 2;
                    pos = (point(mid) + point(mid + 1)) * 0.5;
                    // Local wall sample, not a fictitious cell in the lumen.
                    let thickness = match kind {
                        "hepatic_sinusoid" => Some(0.75e-6),
                        "interlobular_bile_duct" | "thick_ascending_limb_cell" => Some(3.0e-6),
                        _ => None,
                    };
                    let radius = if let Some(half) = thickness {
                        let h = r.min(half);
                        pos = pos + perp * (r-h);
                        h
                    } else { r };
                    ((point(mid + 1) - point(mid)).norm(), perp, radius)
                }
            }
            Prim::Sheet => {
                let a = b.params[4 * i + 2] as usize;
                let n = b.params[4 * i + 3] as usize;
                if n < 3 {
                    rows.extend_from_slice(&[0.; 10]);
                    continue;
                }
                pos = (a..a + n).fold(V3::ZERO, |acc, k| acc + point(k)) / n as f64;
                let x = point(a + 1) - point(a);
                let y = x.cross(point(a + 2) - point(a)).norm();
                let h = (a..a + n)
                    .map(|k| (point(k) - pos).dot(y).abs())
                    .fold(0., f64::max);
                (x, y, if h > 1e-7 { h } else { hit[3] as f64 * 0.48 })
            }
        };
        for q in [pos, x.norm(), y.norm()] {
            rows.extend(q.arr().map(|f| f as f32))
        }
        rows.push(r as f32);
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        gen::batch::{Batch, Prim, Tier},
        math::v3,
    };
    fn parent(p: cell::Profile) -> Parent {
        let (version, structures) = cell::parent_spec(p.generator).unwrap();
        Parent::new(
            Handle {
                subject: if p.row == "prostate" {
                    "male_ref"
                } else {
                    "female_ref"
                }
                .into(),
                structure: structures[0].into(),
                generator: p.generator.into(),
                version,
                tile: [1, -2, 3],
                batch: 2,
                instance: 4,
                kind: p.kind.into(),
                owner_seed: None,
            },
            v3(0.321, 1.765, 0.005),
            cell::X,
            cell::Y,
            5000.,
        )
        .unwrap()
    }
    #[test]
    fn free_axon_tips_only() {
        let mut b = Batch::new(Prim::Tube, None, Tier::Illustrative, "human", None);
        b.kind = Some("axon".into());
        b.index = vec![0, 2];
        b.count = 2;
        b.points = vec![
            0., 0., 0., 4e-7, 1e-6, 0., 0., 4e-7, 1e-6, 0., 0., 4e-7, 2e-6, 0., 0., 4e-7,
        ];
        b.tube_caps = vec![0, 2];
        assert!(child_frames(&b, &super::super::geom::pick_spheres(&b, 0.))
            .iter()
            .all(|v| *v == 0.));
        b.pyramidal_axon = true;
        let rows = child_frames(&b, &super::super::geom::pick_spheres(&b, 0.));
        assert_eq!(rows.len(), 20);
        assert_eq!(rows[9], 0.);
        assert_eq!(rows[10], 2e-6);
        assert_eq!(rows[19], 4e-7);
    }
    #[test]
    fn cutaways_fit_budget_through_handoffs() {
        for profile in cell::PROFILES {
            let p = parent(*profile);
            for w in [
                100., 160., 161., 300., 320., 335., 400., 460., 500., 699., 700., 800., 999.,
                1000., 3000., 9000.,
            ] {
                for strain in [0., 0.16] {
                    let mut m = sar::Motion::rest(*profile);
                    m.period *= 1. - strain;
                    let (scene, _) = generate(&p, w, m, false);
                    assert!(
                        !scene.clipped && !scene.shapes.is_empty(),
                        "{} at {w}",
                        p.profile.kind
                    );
                    for q in scene.shapes {
                        assert!(q.radii.arr().iter().all(|x| x.is_finite() && *x > 0.));
                        assert!(q.axes[0].cross(q.axes[1]).dot(q.axes[2]) > 0.99999);
                        if q.name == "nuclear_pore" {
                            assert_eq!(q.compartment, "nuclear_envelope")
                        }
                        if q.name == "myosin_S1" {
                            assert!(profile.muscle())
                        }
                        if q.name == "synaptic_vesicle" {
                            assert_eq!(profile.kind, "axon")
                        }
                    }
                }
            }
        }
    }
    #[test]
    fn lipid_ownership_and_leaflet_spacing() {
        let p = parent(cell::PROFILES[16]);
        for i in -16..=16 {
            for j in -16..=16 {
                let point = mol::lipid(&p, i, j);
                let (surface, n) = mol::sheet(point.x, point.z, p.radius);
                assert_eq!(point, surface);
                let top = p.world(p.site(6) + point + n * mol::HALF);
                let bottom = p.world(p.site(6) + point - n * mol::HALF);
                assert!(((top - bottom).len() * 1e9 - 4.4).abs() < 1e-5);
                assert_eq!(
                    mol::owner(point.x, point.z),
                    [
                        (point.x + 48.).div_euclid(96.) as i64,
                        (point.z + 48.).div_euclid(96.) as i64
                    ]
                );
            }
        }
    }
}
