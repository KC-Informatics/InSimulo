// kc-body generated detail (E4): instanced meshes, round tubes / sheet triangles, sphere impostors. Opaque, dithered
// fade (band weight x tile fade-in), lit by the same shade() as the anatomy meshes. One palette for all generators.
// Everything is in render space: the camera-relative origin is the focus, 1 unit = d; a tile's corner offset
// (corner - focus) / d is computed in f64 on the CPU and arrives in `du.off`.

struct DrawU {
    off: vec4<f32>,      // xyz: tile corner in render space, w: 1 / d (metres -> render units)
    misc: vec4<f32>,     // x: alpha 0..1, y: default colour class (used when the instance's class is 0), z: opacity factor, w: focal-plane cut z in render units (discard if dot(wpos, fwd) < w)
    defo: vec4<f32>,     // heart muscle beating: xyz fibre direction (unit), w shortening along it now (0 = none)
    drug: vec4<f32>,     // L1->L4 drug overlay: x conc scale (mg/L), y lambda decay rate, z c_max ceiling (mg/L; <=0 off), w mode (1 cap, 2 cell)
    o2_blood: vec4<f32>, // L1->L4 oxygen overlay: blood PO2 (mmHg) at axial knots s = 0, 1/3, 2/3, 1
    o2_rad: vec4<f32>,   // L1->L4 oxygen overlay: x dp_wall (mmHg), y k_krogh (mmHg), z p_max (mmHg; <=0 off), w rc_over_rk
    o2_mb: vec4<f32>,    // L1->L4 myoglobin facilitation: x P_fac (mmHg; <=0 none), y P50_Mb (mmHg), z/w unused
    expr: vec4<f32>,     // gene expression overlay: x 1 = on, y colour level 0..1, z 1 = the atlas resolves this cell kind (else grey)
    lesion: vec4f, // xyz material patch centre, w radius in render units
    damage: vec4f, // scar, cilia loss, septal loss, local parenchymal replacement
    renal: vec4f, // tuft capillary, podocyte and red-cell sclerosis channels
    path: vec4f, // cortical thinning proxy, myelin loss, Zone 3 response, signed marrow response
    vein: vec4f, // central vein segment origin, relative µm
    vein_axis: vec4f,
};

// Same material coordinate field as tissue_remodel::renal_patch.
fn myelin_patch(w:vec3f)->f32 {
    // Stable, smoothly tapering material-space internodal plaques.
    let p=w*(1e6/du.off.w)+fr.focus.xyz*1e6;
    let f=sin(.035*p.x+.026*p.y)*cos(.028*p.z)+.49*sin(.063*p.z-.027*p.y);
    return du.path.y*smoothstep(-.56,.46,f);
}
// Bend the existing endothelial sheet and its nuclei over the intimal
// lens. The microscopic cap itself remains distinct from the vessel wall.
fn intimal_lift(w:vec3f)->vec3f {
    let n=du.vein_axis.xyz;
    let p=(w-du.lesion.xyz)*(1e6/du.off.w)-du.vein.xyz;
    let r=sqrt(du.vein.w);
    let cap=2.+10.*(1.-du.vein_axis.w);
    let t=length(cross(n,p))/((80.+cap)*r);
    let h=22.8+(37.2+cap)*sqrt(max(0.,1.-t*t));
    return n*(h*r*(1.-smoothstep(.95,1.32,t))*1e-6*du.off.w);
}
fn zone3(w:vec3f)->f32 {
    let p=(w-du.lesion.xyz)*(1e6/du.off.w)-du.vein.xyz;
    let radius=length(cross(p,du.vein_axis.xyz));
    return du.path.z*(1.-smoothstep(90.,157.,radius));
}
fn renal_patch(w:vec3f) -> f32 {
    let p=(w-du.lesion.xyz)*(1e6/du.off.w);
    let z=.5+.5*cos(.042*p.x+.023*p.y)*cos(.036*p.z-.017*p.y);
    return smoothstep(.28,.70,z);
}

// Record depth only for a requested atlas pixel. Match the real fragment path,
// including clipping, mesh section caps, motion and sphere impostors.
@group(1) @binding(1) var<storage, read_write> hover_depths: array<atomic<u32>>;
fn record_hit(pos: vec2<f32>, depth: f32) {
    if (du.expr.w > 0.0 && all(floor(pos) == du.o2_mb.zw) && depth > 0.0 && depth <= 1.0) {
        atomicMax(&hover_depths[u32(du.expr.w) - 1u], bitcast<u32>(depth));
    }
}

// Heart muscle contracting with the heartbeat: the tile is shortened along the fibre by defo.w and widened across it so
// the volume stays the same, about the focus (the render-space origin). Every tile of the slot gets the same fibre
// direction, so the tissue stays joined, and the cells, capillaries and red cells in it move together.
fn contract(w: vec3<f32>) -> vec3<f32> {
    if (fr.transport[0].w > 0.0) {
        return fr.transport[0].xyz*w.x + fr.transport[1].xyz*w.y + fr.transport[2].xyz*w.z;
    }
    var e = du.defo.w;
    if (du.damage.x > 0.) {
        let edge = distance(w,du.lesion.xyz)/du.lesion.w;
        e *= 1. - du.damage.x*(1.-smoothstep(0.78,1.55,edge));
    }
    if (e == 0.0) { return w; }
    let f = du.defo.xyz;
    let a = dot(w, f);
    return f * (a * (1.0 - e)) + (w - f * a) * inverseSqrt(1.0 - e);
}
fn contract_n(n: vec3<f32>) -> vec3<f32> {
    if (fr.transport[0].w > 0.0) {
        return normalize(fr.transport[3].xyz*n.x + fr.transport[4].xyz*n.y + fr.transport[5].xyz*n.z);
    }
    let e = du.defo.w;
    if (e == 0.0) { return n; }
    let f = du.defo.xyz;
    let a = dot(n, f);
    return f * (a / (1.0 - e)) + (n - f * a) * sqrt(1.0 - e);
}
@group(1) @binding(0) var<uniform> du: DrawU;

struct VOut {
    @builtin(position) pos: vec4<f32>,
    @location(0) nrm: vec3<f32>,
    @location(1) wpos: vec3<f32>,
    @location(2) @interpolate(flat) cls: f32,
    @location(3) obj: vec3<f32>,                        // template-local position (meshes; zero for tubes / sheets)
    @location(4) @interpolate(flat) aux: vec3<f32>,     // the instance's params y z w (meshes; zero for tubes / sheets)
    @location(5) drug_xi: f32,                          // solved drugflow clearance coordinate xi >= 0 (<0 = unused)
    @location(6) o2: vec2<f32>,                         // solved oxygen [axial_s, radial_rho] (s < 0 = unused)
    @location(7) @interpolate(flat) scl: vec3<f32>,     // the instance's size along its template x y z in metres (meshes; zero otherwise)
    @location(9) tissue: vec3f, // sheet geometry in tile-local micrometres
    @location(8) @interpolate(flat) ocam: vec3<f32>,    // the camera in the instance's template frame (meshes; for cut sections)
};

// 5-stop perceptual scientific colour ramp in linear RGB (matches legend CSS: #121c42 -> #1f5cad -> #1aad98 -> #9edb42 -> #fcf047).
fn drug_ramp(u_in: f32) -> vec3<f32> {
    let u = clamp(u_in, 0.0, 1.0);
    let c0 = vec3<f32>(0.006, 0.011, 0.056);
    let c1 = vec3<f32>(0.014, 0.107, 0.427);
    let c2 = vec3<f32>(0.010, 0.427, 0.312);
    let c3 = vec3<f32>(0.349, 0.718, 0.055);
    let c4 = vec3<f32>(0.978, 0.872, 0.064);
    let s = u * 4.0;
    if (s < 1.0) { return mix(c0, c1, s); }
    if (s < 2.0) { return mix(c1, c2, s - 1.0); }
    if (s < 3.0) { return mix(c2, c3, s - 2.0); }
    return mix(c3, c4, s - 3.0);
}

// Gene expression colour ramp in linear RGB (matches legend CSS #exprleg: #1b0c41 -> #6a176e -> #bc3754 -> #f37819 -> #fcffa4);
// a cell kind the atlas does not resolve is a flat neutral grey, outside the ramp.
fn expr_ramp(u_in: f32) -> vec3<f32> {
    let u = clamp(u_in, 0.0, 1.0);
    let c0 = vec3<f32>(0.011, 0.004, 0.053);
    let c1 = vec3<f32>(0.144, 0.009, 0.159);
    let c2 = vec3<f32>(0.503, 0.040, 0.089);
    let c3 = vec3<f32>(0.896, 0.188, 0.010);
    let c4 = vec3<f32>(0.973, 1.000, 0.371);
    let s = u * 4.0;
    if (s < 1.0) { return mix(c0, c1, s); }
    if (s < 2.0) { return mix(c1, c2, s - 1.0); }
    if (s < 3.0) { return mix(c2, c3, s - 2.0); }
    return mix(c3, c4, s - 3.0);
}
fn expr_colour(c: vec3<f32>) -> vec3<f32> {
    if (du.expr.x < 0.5) { return c; }
    return select(vec3<f32>(0.30, 0.30, 0.30), expr_ramp(du.expr.y), du.expr.z > 0.5);
}

// Physiological PO2 colour ramp in linear RGB (matches legend CSS #o2leg):
// 0 mmHg anoxic dark violet -> 10 mmHg hypoxia magenta-purple -> 25 mmHg blue -> 45 mmHg teal -> 70 mmHg gold -> 95+ mmHg arterial crimson.
fn o2_ramp(po2_in: f32) -> vec3<f32> {
    let p = clamp(po2_in, 0.0, 100.0);
    let c0 = vec3<f32>(0.042, 0.005, 0.088); // 0 mmHg  #380c54
    let c1 = vec3<f32>(0.107, 0.010, 0.195); // 10 mmHg #5c197a (hypoxia threshold)
    let c2 = vec3<f32>(0.012, 0.098, 0.392); // 25 mmHg #1d58a8
    let c3 = vec3<f32>(0.017, 0.392, 0.270); // 45 mmHg #23a88e
    let c4 = vec3<f32>(0.823, 0.479, 0.034); // 70 mmHg #eab834
    let c5 = vec3<f32>(0.694, 0.019, 0.019); // 95 mmHg #d92626
    if (p < 10.0) { return mix(c0, c1, p / 10.0); }
    if (p < 25.0) { return mix(c1, c2, (p - 10.0) / 15.0); }
    if (p < 45.0) { return mix(c2, c3, (p - 25.0) / 20.0); }
    if (p < 70.0) { return mix(c3, c4, (p - 45.0) / 25.0); }
    return mix(c4, c5, clamp((p - 70.0) / 25.0, 0.0, 1.0));
}

fn eval_o2_po2(coord: vec2<f32>, knots: vec4<f32>, rad: vec4<f32>, mb: vec4<f32>) -> f32 {
    let s3 = clamp(coord.x, 0.0, 1.0) * 3.0;
    var pb: f32;
    if (s3 <= 1.0) {
        pb = mix(knots.x, knots.y, s3);
    } else if (s3 <= 2.0) {
        pb = mix(knots.y, knots.z, s3 - 1.0);
    } else {
        pb = mix(knots.z, knots.w, s3 - 2.0);
    }
    if (coord.y <= 0.001 || rad.y <= 0.0) {
        return pb;
    }
    let rho0 = clamp(rad.w, 0.02, 0.9);
    let rho = max(coord.y, rho0);
    let r_in = min(rho, 1.0);
    var g = max(0.0, 2.0 * log(r_in / rho0) - (r_in * r_in - rho0 * rho0));
    if (rho > 1.0) {
        g = g + 0.65 * (rho - 1.0);
    }
    let pw = max(0.0, pb - rad.x);
    let p_fac = mb.x;
    if (p_fac <= 0.0) {
        return max(0.0, pw - rad.y * g);
    }
    let p50 = max(mb.y, 0.01);
    let psi_w = pw + p_fac * (pw / (pw + p50));
    let psi = max(0.0, psi_w - rad.y * g);
    let b = psi - p50 - p_fac;
    return 0.5 * (b + sqrt(b * b + 4.0 * p50 * psi));
}

fn palette(c: f32) -> vec3<f32> {
    // classes >= 1000: the colour itself, 1000 + RGB565 (generic tissue recipes, body-core gen/recipe.rs)
    if (c >= 999.5) {
        let k = u32(c - 1000.0 + 0.5);
        return vec3<f32>(f32((k >> 11u) & 31u) / 31.0, f32((k >> 5u) & 63u) / 63.0, f32(k & 31u) / 31.0);
    }
    var p = array<vec3<f32>, 58>(
        vec3<f32>(0.72, 0.72, 0.74),  // 0  neutral
        vec3<f32>(0.88, 0.55, 0.52),  // 1  tissue pink
        vec3<f32>(0.76, 0.30, 0.30),  // 2  muscle red
        vec3<f32>(0.34, 0.56, 0.88),  // 3  vessel blue
        vec3<f32>(0.30, 0.76, 0.66),  // 4  teal
        vec3<f32>(0.92, 0.80, 0.36),  // 5  yellow
        vec3<f32>(0.64, 0.46, 0.82),  // 6  violet
        vec3<f32>(0.94, 0.60, 0.28),  // 7  orange
        vec3<f32>(0.74, 0.70, 0.90),  // 8  membrane / sheet lavender
        vec3<f32>(0.82, 0.14, 0.16),  // 9  red blood cell
        vec3<f32>(0.55, 0.78, 0.40),  // 10 green
        vec3<f32>(0.90, 0.45, 0.65),  // 11 magenta
        vec3<f32>(0.45, 0.70, 0.90),  // 12 sky
        vec3<f32>(0.80, 0.66, 0.46),  // 13 tan
        vec3<f32>(0.50, 0.50, 0.80),  // 14 indigo
        vec3<f32>(0.95, 0.95, 0.95),  // 15 white
        // skin family (a negative `misc.y` forces one of these over the generator's own classes)
        vec3<f32>(0.21, 0.14, 0.10),  // 16 terminal hair
        vec3<f32>(0.68, 0.58, 0.46),  // 17 vellus hair
        vec3<f32>(0.93, 0.74, 0.66),  // 18 dermo-epidermal junction
        vec3<f32>(0.90, 0.84, 0.78),  // 19 dermal fibroblast
        vec3<f32>(0.96, 0.90, 0.55),  // 20 sebaceous gland
        vec3<f32>(0.68, 0.30, 0.30),  // 21 arrector pili
        vec3<f32>(0.35, 0.72, 0.70),  // 22 sweat gland
        vec3<f32>(0.80, 0.24, 0.30),  // 23 dermal vessel / capillary
        vec3<f32>(0.97, 0.85, 0.45),  // 24 fat lobule
        vec3<f32>(0.95, 0.95, 0.62),  // 25 mechanoreceptor
        vec3<f32>(0.52, 0.34, 0.20),  // 26 melanocyte
        vec3<f32>(0.45, 0.76, 0.48),  // 27 Langerhans cell
        vec3<f32>(0.92, 0.56, 0.52),  // 28 basal keratinocyte
        vec3<f32>(0.94, 0.70, 0.62),  // 29 spinous keratinocyte
        vec3<f32>(0.96, 0.82, 0.72),  // 30 granular keratinocyte
        vec3<f32>(0.98, 0.92, 0.84),  // 31 corneocyte
        // inside the heart muscle cell (heart.l5 / the L4 nuclei); the bands and cristae are laid on in fs_tri
        vec3<f32>(0.70, 0.27, 0.27),  // 32 myofibril (sarcomere)
        vec3<f32>(0.80, 0.55, 0.33),  // 33 mitochondrion
        vec3<f32>(0.36, 0.33, 0.64),  // 34 nucleus
        vec3<f32>(0.80, 0.85, 0.93),  // 35 T-tubule membrane
        // liver (classes of generators/liver.*: the liver session may retune these)
        vec3<f32>(0.74, 0.44, 0.36),  // 36 hepatocyte
        vec3<f32>(0.80, 0.24, 0.28),  // 37 sinusoid
        vec3<f32>(0.55, 0.62, 0.42),  // 38 Kupffer cell
        vec3<f32>(0.34, 0.42, 0.78),  // 39 central vein
        vec3<f32>(0.42, 0.50, 0.86),  // 40 portal vein
        vec3<f32>(0.62, 0.76, 0.36),  // 41 bile duct
        vec3<f32>(0.86, 0.30, 0.30),  // 42 hepatic artery
        vec3<f32>(0.70, 0.46, 0.38),  // 43 lobule
        // kidney (generators/kidney.l3 / kidney.l4; tubule colours follow their H&E staining: proximal deeply eosinophilic,
        // distal paler, thin limb and collecting duct pale)
        vec3<f32>(0.88, 0.66, 0.62),  // 44 renal corpuscle (Bowman capsule)
        vec3<f32>(0.82, 0.42, 0.40),  // 45 proximal tubule cell
        vec3<f32>(0.74, 0.56, 0.72),  // 46 distal convoluted tubule cell
        vec3<f32>(0.96, 0.82, 0.80),  // 47 brush border (microvilli)
        vec3<f32>(0.58, 0.48, 0.80),  // 48 podocyte
        vec3<f32>(0.88, 0.82, 0.88),  // 49 parietal epithelial cell
        vec3<f32>(0.80, 0.20, 0.24),  // 50 glomerular capillary
        vec3<f32>(0.92, 0.86, 0.78),  // 51 thin limb of the loop of Henle
        vec3<f32>(0.90, 0.58, 0.44),  // 52 thick ascending limb
        vec3<f32>(0.62, 0.74, 0.88),  // 53 collecting duct
        vec3<f32>(0.82, 0.24, 0.28),  // 54 descending vasa recta
        vec3<f32>(0.48, 0.36, 0.72),  // 55 ascending vasa recta
        // heart muscle seen as cells: the L4 cardiomyocyte (cross-striated in fs_tri) and the L3 lamina drawn as its cells
        vec3<f32>(0.66, 0.25, 0.27),  // 56 cardiomyocyte (L4)
        vec3<f32>(0.66, 0.25, 0.27)   // 57 myocardial lamina (L3)
    );
    let i = u32(clamp(c, 0.0, 57.0));
    // follow the display choices: hair colour for shafts, the skin tone at the focus for the epidermal layers
    let skin = fr.epi.rgb;
    let hairc = fr.hair.rgb;
    switch i {
        case 16u: { return hairc; }
        // vellus: fine, unmedullated and lightly pigmented or unpigmented, so close to the colour of bare keratin with a
        // quarter of the scalp hair's colour in it (illustrative share)
        case 17u: { return mix(vec3<f32>(0.80, 0.72, 0.58), hairc, 0.25); }
        case 18u: { return mix(skin, vec3<f32>(0.80, 0.30, 0.30), 0.22); }
        case 26u: { return skin * 0.38; }
        case 28u: { return skin * 0.90; }
        case 29u: { return skin; }
        case 30u: { return mix(skin, vec3<f32>(1.0), 0.07); }
        case 31u: { return mix(skin, vec3<f32>(1.0), 0.14); }
        default: { return p[i]; }
    }
}

fn pick_class(inst_cls: f32) -> f32 {
    if (du.misc.y < 0.0) { return -du.misc.y; }
    if (inst_cls > 0.5) { return inst_cls; }
    return du.misc.y;
}

// Hair shaft diameter by class, as the skin generator makes them: vellus 20 um (trichoscopy cutoff vellus <= 30 um,
// records l2.hair.shaft_diameter_vellus), terminal 45 to 85 um by site (65 taken).
fn hair_diam(c: f32) -> f32 {
    return select(65e-6, 20e-6, c > 16.5);
}

// Light on a hair shaft. Keratin is translucent: light reaches the fibre's shadowed side through it, so the diffuse wraps
// round the fibre instead of going black on the far side (the generic shade() made every fine shaft a grey line). One
// soft cuticle highlight. Same key / fill directions as shade() and the skin. Illustrative lighting, not a fibre model.
fn hair_shade(base: vec3<f32>, n_in: vec3<f32>, wpos: vec3<f32>) -> vec3<f32> {
    let v = normalize(fr.cam.xyz - wpos);
    var n = normalize(n_in);
    if (dot(n, v) < 0.0) { n = -n; }
    let key = normalize(-fr.fwd.xyz * 0.62 - fr.right.xyz * 0.45 + fr.up.xyz * 0.65);
    let fill = normalize(-fr.fwd.xyz * 0.55 + fr.right.xyz * 0.75 - fr.up.xyz * 0.25);
    let wk = 0.5 + 0.5 * dot(n, key);
    let wf = 0.5 + 0.5 * dot(n, fill);
    let diff = 0.30 + 0.62 * wk + 0.22 * wf;
    let spec = pow(max(dot(n, normalize(key + v)), 0.0), 24.0) * 0.06;
    return base * diff + vec3<f32>(spec);
}

// Static, uncut, fully opaque arterial media only. Reuse the mesh
// transform, lighting and fog but do not export fragment depth. The
// general path handles cuts, fades, expression, drug, oxygen and picks.
struct MediaOut {
    @builtin(position) pos: vec4f,
    @location(0) nrm: vec3f,
    @location(1) wpos: vec3f,
    @location(2) @interpolate(flat) base: vec3f,
};
@vertex
fn vs_media(@location(0) p: vec3f, @location(1) n: vec3f,
    @location(2) r0: vec4f, @location(3) r1: vec4f, @location(4) r2: vec4f,
    @location(5) prm: vec4f) -> MediaOut {
    var o: MediaOut;
    let c0 = vec3f(r0.x, r1.x, r2.x);
    let c1 = vec3f(r0.y, r1.y, r2.y);
    let c2 = vec3f(r0.z, r1.z, r2.z);
    let local = vec3f(dot(r0.xyz,p)+r0.w, dot(r1.xyz,p)+r1.w, dot(r2.xyz,p)+r2.w);
    o.wpos = du.off.xyz + local * du.off.w;
    o.pos = fr.view_proj * vec4f(o.wpos, 1.);
    o.base = palette(pick_class(prm.x));
    // normal matrix: inverse transpose of the 3x3 (columns are scaled axes)
    o.nrm = c0 * (n.x / max(dot(c0, c0), 1e-30)) + c1 * (n.y / max(dot(c1, c1), 1e-30)) + c2 * (n.z / max(dot(c2, c2), 1e-30));
    return o;
}
@fragment
fn fs_media(in: MediaOut) -> @location(0) vec4f {
    if (dot(in.nrm, normalize(fr.cam.xyz - in.wpos)) < 0.) {
        return vec4f(encode(in.base * .97), 1.);
    }
    return vec4f(encode(apply_interior_fog(shade(in.base, in.nrm, in.wpos, 0.), in.wpos)), 1.);
}

// ---- instanced mesh -------------------------------------------------------------------------------------------------
@vertex
fn vs_mesh(@location(0) p: vec3<f32>, @location(1) n: vec3<f32>,
           @location(2) r0: vec4<f32>, @location(3) r1: vec4<f32>, @location(4) r2: vec4<f32>,
           @location(5) prm: vec4<f32>, @location(6) o2: vec4<f32>) -> VOut {
    var anchor = vec3<f32>(r0.w, r1.w, r2.w);
    var c0 = vec3<f32>(r0.x, r1.x, r2.x);
    var c1 = vec3<f32>(r0.y, r1.y, r2.y);
    var c2 = vec3<f32>(r0.z, r1.z, r2.z);
    // Fully outside tufts need no trigonometry or rasterization. Enclose
    // the whole swept stroke about the anchor, including the basal offset.
    if (prm.w >= 10.0 && prm.w < 11.0 && du.defo.w==0. && fr.transport[0].w<=0.) {
        let clip = fr.view_proj * vec4f(du.off.xyz + anchor*du.off.w,1.);
        let bound = (0.5*(length(c0)+length(c1))+1.51*length(c2))*du.off.w;
        let scale = vec2f(length((fr.view_proj*vec4f(fr.right.xyz,0.)).xy),
                          length((fr.view_proj*vec4f(fr.up.xyz,0.)).xy));
        if (any(abs(clip.xy)>vec2f(clip.w)+bound*(scale+vec2f(1.)))) {
            var culled: VOut;
            culled.pos = vec4f(2.,2.,2.,1.);
            return culled;
        }
    }
    // In dense L4 liver and lymphatic tissue, reject meshes entirely
    // in front of the section. Include the full swept RBC displacement.
    // Curved, moving and deformed instances stay on the original path.
    if (du.renal.x<0. && du.defo.w==0. && fr.transport[0].w<=0. && prm.w > -5.) {
        let axis = fr.fwd.xyz;
        let depth = dot(axis, du.off.xyz + anchor * du.off.w);
        let half_z = 0.51 * (abs(dot(axis,c0))+abs(dot(axis,c1))+abs(dot(axis,c2)));
        if (depth + (half_z + max(0.,-prm.w))*du.off.w < du.misc.w - 1e-5) {
            var culled: VOut;
            culled.pos = vec4f(2.,2.,2.,1.);
            return culled;
        }
    }
    // Reject a whole myocardial sheet only if even its farthest corner
    // is in front of the slice. The GLB fits in [-.5,.5]^3. Heart strain is
    // symmetric, so projecting the view axis gives the exact box support.
    if (du.misc.y == -57.0 && fr.transport[0].w <= 0.0) {
        let axis = contract(fr.fwd.xyz);
        let depth = dot(axis, du.off.xyz + anchor * du.off.w);
        let half_z = 0.5 * du.off.w * (abs(dot(axis,c0)) + abs(dot(axis,c1)) + abs(dot(axis,c2)));
        if (depth + half_z < du.misc.w - 1e-5) {
            var culled: VOut;
            culled.pos = vec4<f32>(2.0,2.0,2.0,1.0);
            return culled;
        }
    }
    // Glomerular cells only. The packed columns hold the endpoint and two
    // tangents, with negative diameters in the unused oxygen gradient lanes.
    let curved = prm.w < 0.0 && o2.z < 0.0 && o2.w < 0.0;
    var grad = o2.zw;
    if (curved) {
        // Each tracer traverses one complete inlet-loop-outlet path. All
        // spans of the tuft share one clock. Integer gates wrap together.
        let tick = fr.params.w * 87.5 + fract(prm.y);
        let period = max(1u,u32(-prm.w));
        if u32(tick) % period != u32(prm.y) {
            var hidden: VOut;
            hidden.pos = vec4<f32>(2.0,2.0,2.0,1.0);
            return hidden;
        }
        let t = fract(tick);
        let u = 1.0 - t;
        let delta = c0 - anchor;
        anchor += delta * (t*t*(3.0-2.0*t)) + (c1*u - c2*t)*(t*u);
        let tangent = delta*(6.0*t*u) + c1*(u*(1.0-3.0*t)) + c2*(t*(3.0*t-2.0));
        let z = normalize(tangent);
        // Stable orthonormal basis around the local path direction.
        let sign_z = select(-1.0,1.0,z.z >= 0.0);
        let inv = -1.0/(sign_z+z.z);
        let xy = z.x*z.y*inv;
        let diameter = -mix(o2.z,o2.w,t);
        c0 = vec3<f32>(1.0+sign_z*z.x*z.x*inv,sign_z*xy,-sign_z*z.x)*diameter;
        c1 = vec3<f32>(xy,sign_z+z.y*z.y*inv,-z.y)*diameter;
        c2 = z*min(2.4e-6,0.45*diameter);
        grad = vec2<f32>(0.0);
    }
    var local = vec3<f32>(dot(r0.xyz, p) + r0.w, dot(r1.xyz, p) + r1.w, dot(r2.xyz, p) + r2.w);
    if (curved) { local = anchor + c0*p.x + c1*p.y + c2*p.z; }
    // The selected lineage and its paired nuclei share one material anchor.
    // Granulocytic and erythroid drives are assigned separately on the host.
    if (du.path.w>0.) {
        let q=vec3u(round(max(anchor*1e7,vec3f(0.))));
        var h=(q.x*73856093u) ^ (q.y*19349663u) ^ (q.z*83492791u);
        h=(h^(h>>16u))*2246822519u;
        if (f32(h & 65535u) / 65536.0 < du.path.w) {
            var hidden:VOut;
            hidden.pos=vec4f(2.,2.,2.,1.);
            return hidden;
        }
    } else if (du.path.w<0.) {
        let scale=1.-.09*du.path.w;
        c0*=scale; c1*=scale; c2*=scale;
        local=anchor+(local-anchor)*scale;
    }
    if (du.vein.w>0.) {
        let lift=intimal_lift(du.off.xyz+anchor*du.off.w)/du.off.w;
        anchor+=lift;
        local+=lift;
    }
    if (du.path.x>0. || du.path.z>0.) {
        var loss=du.path.x;
        if (du.path.z>0.) {loss=zone3(du.off.xyz+anchor*du.off.w);}
        let scale=1.-.76*loss;
        c0*=scale;c1*=scale;c2*=scale;
        local=anchor+(local-anchor)*scale;
    }
    if (du.renal.y+du.renal.z>0.) {
        let zone = renal_patch(du.off.xyz+anchor*du.off.w);
        // The third podocyte basis vector is the normal to the loop.
        // Keep its foot in contact as the loop narrows. Preserve the
        // original tracer trajectory, phase and all solver coordinates.
        if (du.renal.y>0.) {
            let f=zone*du.renal.y;
            anchor -= normalize(c2)*(2.55e-6*f);
            c0 *= 1.-.36*f;
            c1 *= 1.-.36*f;
            c2 *= 1.-.74*f;
        } else {
            let scale = 1.-.78*zone*du.renal.z;
            c0 *= scale; c1 *= scale;
        }
        local=anchor+c0*p.x+c1*p.y+c2*p.z;
    }
    // In the viable epidermis the flattened tiers nest into their
    // neighbours. Preserve the outer corneocyte and basement surfaces.
    let epidermal = du.misc.y <= -28. && du.misc.y >= -30.;
    // Maintain the fibril cross-section between the two branch points.
    if (prm.y == -211.) {
        let radius = min(2.5,0.5/max(length(p.yz),0.001));
        local = anchor+c0*p.x+(c1*p.y+c2*p.z)*radius;
    }
    if (epidermal) {
        let belly = 1. - smoothstep(.22,.49,abs(p.z));
        local += (c0*p.x+c1*p.y)*(.105*belly);
    }
    // normal matrix: inverse transpose of the 3x3 (columns are scaled axes)
    let nn = c0 * (n.x / max(dot(c0, c0), 1e-30)) + c1 * (n.y / max(dot(c1, c1), 1e-30)) + c2 * (n.z / max(dot(c2, c2), 1e-30));
    // flowing red cells: params z = speed (m/s), y = phase, w = -spacing (m) for +Z flow axis (recipe networks /
    // lobule sinusoids / kidney PTCs) or w = -spacing - 10.0 (< -5) for +X flow axis (rbc_bullet in heart_l4 / skin_l4).
    // Each cell slides along its flow axis by one spacing per period so the file of cells moves continuously.
    var shift = vec3<f32>(0.0);
    var hide = false;
    if (prm.w < -5.0 && !curved) {
        let s = -prm.w - 10.0;
        shift = normalize(c0) * (fract(fr.params.w * prm.z / s + prm.y) * s);
    } else if (prm.w < 0.0 && !curved) {
        let s = -prm.w;
        // Form cycles/s before applying elapsed time. Adjacent retinal
        // links with different pitches must wrap on exactly the same frame.
        // Hardware division may use an approximate reciprocal. Recover an
        // integral rate only when it exactly reconstructs the packed speed.
        let rate = prm.z / s;
        let integral = round(rate);
        let cycles_per_second = select(rate, integral, integral * s == prm.z);
        let fl = fr.params.w * cycles_per_second + fract(prm.y);
        shift = normalize(c2) * (fract(fl) * s);
        // a rare cell travelling a whole link (recipe networks: white cells, platelets): the file moves one slot per period
        // and the cell is drawn in every slot, each copy shown only in its turn. params y = phase + 1000 + gate, gate =
        // g + 64 N (+ 4096 inverted): shown when the period count mod N is g (inverted: hidden then - the red cell whose
        // slot the white cell holds in that period)
        if (prm.y >= 1000.0) {
            var gate = floor(prm.y) - 1000.0;
            let inv = gate >= 4096.0;
            gate = gate - select(0.0, 4096.0, inv);
            let ns = max(floor(gate / 64.0), 1.0);
            let g = gate - 64.0 * ns;
            let c = floor(fl);
            let k = c - ns * floor(c / ns);
            hide = (abs(k - g) < 0.5) == inv;
        }
    } else if (prm.y == -212. || prm.y == -215.) {
        // Tracers use a static shader lane and a material-space path.
        // The display clock carries local blood flow. Mucus follows the
        // apical stroke along the exact x direction of its parent tuft.
        let t = select(fr.params.y,fr.params.w,prm.y == -212.);
        let phase = fract(t*o2.x + prm.z);
        let edge = smoothstep(0.,.12,min(phase,1.-phase));
        let fade = select(edge,1.,o2.x<=0.);
        shift = (phase-.5)*o2.yzw*1e-6 - (1.-fade)*(local-anchor);
    } else if (prm.w >= 10.0 && prm.w < 11.0) {
        // beating cilia (recipe packed sheets): the tuft bends about its base, more towards the tip; params z = beat
        // frequency (Hz), y = metachronal phase (cells further along the axis lag, so a wave runs along the lining).
        // Fast effective stroke along the tuft's x over a third of the cycle, slow recovery back over the rest
        // (illustrative beat shape, amplitude 0.9 rad).
        let drive = select(1.,clamp(-du.renal.w-1.,0.,1.),du.renal.w<=-1.);
        let ph = fract(fr.params.y * (prm.z*drive) - prm.y);
        let th = select(-0.9 + 1.8 * ((ph - 0.33) / 0.67), 0.9 - 1.8 * (ph / 0.33), ph < 0.33);
        let s = clamp(p.z + 0.5, 0.0, 1.0);
        let len = length(c2);
        let a = th * s * sqrt(drive);
        shift = normalize(c0) * (len * s * sin(a)) - normalize(c2) * (len * s * (1.0 - cos(a)));
        if (du.damage.y > 0.) {
            // Shorten from the apical anchor, including the beating stroke.
            shift -= du.damage.y * (c2 * s + shift);
            if (du.damage.y >= 1.) { hide = true; }
        }
    }
    // a hidden instance collapses onto its anchor (no area: nothing drawn)
    let w = contract(du.off.xyz + select(local + shift, vec3<f32>(r0.w, r1.w, r2.w), hide) * du.off.w);
    var o: VOut;
    o.pos = fr.view_proj * vec4<f32>(w, 1.0);
    o.nrm = contract_n(nn);
    o.wpos = w;
    o.cls = pick_class(prm.x);
    o.obj = p;
    o.aux = prm.yzw;
    let rbc_drug_xi = select(-1.0, max(o2.x, 0.0), prm.w < 0.0 && du.drug.z > 0.0);
    o.drug_xi = select(rbc_drug_xi, prm.w - 20.0, prm.w >= 19.5 && prm.w < 30.0);
    let o2_s = clamp(o2.x + grad.x * p.x, 0.0, 1.0);
    let o2_rho = max(0.0, o2.y + grad.y * (1.0 - clamp(length(p.yz) * 2.0, 0.0, 1.0)));
    o.o2 = select(vec2<f32>(-1.0, 0.0), vec2<f32>(o2_s, o2_rho), o2.x >= 0.0);
    o.scl = vec3<f32>(length(c0), length(c1), length(c2));
    // L5 bands run through the section. Undo the volume-preserving
    // myocardial stretch before mapping a ray to template coordinates.
    var eye = fr.cam.xyz;
    if ((prm.x == 32.0 || prm.x == 33.0) && du.defo.w != 0.0 && fr.transport[0].w <= 0.0) {
        let axis = du.defo.xyz * dot(eye, du.defo.xyz);
        let stretch = 1.0 - du.defo.w;
        eye = axis / stretch + (eye - axis) * sqrt(stretch);
    }
    let cam_l = (eye - du.off.xyz) / max(du.off.w, 1e-30) - anchor;
    let x12 = cross(c1, c2);
    let det = dot(c0, x12);
    o.ocam = select(vec3<f32>(1e9), vec3<f32>(dot(x12, cam_l), dot(cross(c2, c0), cam_l), dot(cross(c0, c1), cam_l)) / det, abs(det) > 1e-30);
    return o;
}

// ---- tube / sheet triangles (positions in tile-local metres) -------------------------------------------------------------
@vertex
fn vs_geom(@location(0) p: vec3<f32>, @location(1) n: vec3<f32>, @location(2) cls: f32, @location(3) xi: f32, @location(4) o2: vec2<f32>) -> VOut {
    var w = contract(du.off.xyz + p * du.off.w);
    // Recede hepatocyte plate surfaces only within the sampled central
    // vein territory. Nuclei shrink about their own anchors in vs_mesh.
    if (du.path.z > 0.) {
        w -= n * (1.1e-6 * du.off.w * zone3(w));
    }
    if (du.vein.w>0.) {w+=intimal_lift(w);}
    if (du.path.y>0.) {
        // The white matter profile is one tapered axon; expose its
        // narrower core without dropping segments or breaking the path.
        w-=n*(1.02e-6*du.off.w*myelin_patch(w));
    }
    if (du.renal.x>0.) {
        // The narrowest generated junction has radius 0.55 * 5.5 µm.
        // Stay below that radius at full drive; erosion is visual only.
        w -= n*(du.off.w*2.55e-6*du.renal.x*renal_patch(w));
    }
    let c = pick_class(cls);
    if (c == 16.0 || c == 17.0) {
        // a hair shaft thinner than a pixel only lights the pixels whose centre it happens to cross, so it drew as a broken
        // dashed line. Grow the tube along its own (radial) normal to a band at least 1.2 px wide; the fragment stage then
        // lays it over the skin with the share of that band the real shaft covers (hair_cover).
        let px_m = (fr.view_proj * vec4<f32>(w, 1.0)).w * fr.params.z / max(du.off.w, 1e-30);
        let grow = max(0.0, 0.6 * px_m - 0.5 * hair_diam(c));
        w = w + normalize(n) * (grow * du.off.w);
    }
    var o: VOut;
    o.pos = fr.view_proj * vec4<f32>(w, 1.0);
    o.nrm = contract_n(n);
    o.wpos = w;
    o.cls = select(pick_class(cls), cls, cls == -42.0 || cls <= -81.0);
    // Compare flora at their actual depth against the rounded surface.
    // Pushing them behind the entire tissue hid the near-facing colonies
    // when another wall of the lumen happened to be in the background.
    o.obj = vec3<f32>(0.0);
    o.aux = vec3<f32>(0.0);
    // geom/epithelium.rs packs only the display class. Leave the
    // per-vertex oxygen and drug channels available for their overlays.
    if (cls <= -65536.) {
        o.tissue = p * 1e6;
        let tag = u32(-cls);
        o.cls = 1.;
        o.aux = vec3f(f32(tag >> 16u), f32((tag >> 10u) & 63u)/63., -86.);
        o.obj = vec3f(f32(tag & 31u)/31., f32((tag >> 5u) & 31u)/31.,
                      dot(p,vec3f(.48,.69,.54))*1e6);
    }
    o.drug_xi = xi;
    // Keep each stripe fixed to its fibre, independent of camera position.
    o.o2 = o2;
    o.scl = vec3<f32>(0.0);
    o.ocam = vec3<f32>(1e9);
    return o;
}

// Cross-striation of one sarcomere (template x in [-0.5, 0.5] from Z-line to Z-line). t = distance from the sarcomere
// centre in sarcomere lengths; a = A-band / sarcomere length, z = Z-disc / sarcomere length (generator params);
// aa = the screen size of one unit of x (anti-aliasing). Light I-band, dark A-band with a paler H-zone and a dark M-line
// at its middle, near-black Z-disc at the ends. H-zone 0.25 um and M-line 0.04 um are illustrative widths (relative to the
// 2.1 um sarcomere). Colours are illustrative (stain-like tones), not a microscope rendering.
fn sarcomere_colour(base: vec3<f32>, t: f32, a: f32, z: f32, aa: f32) -> vec3<f32> {
    let w = max(aa, 1e-4);
    let i_band = mix(base, vec3<f32>(0.95, 0.74, 0.70), 0.72);
    let a_band = base * 0.66;
    let h_zone = base * 0.82;
    let line = base * 0.24;
    var c = mix(a_band, i_band, smoothstep(0.5 * a - w, 0.5 * a + w, t));
    c = mix(h_zone, c, smoothstep(0.06 - w, 0.06 + w, t));
    c = mix(line, c, smoothstep(0.010 - w, 0.010 + w, t));
    c = mix(c, line, smoothstep(0.5 - 0.5 * z - w, 0.5 - 0.5 * z + w, t));
    return c;
}

fn apply_interior_fog(col: vec3<f32>, wpos: vec3<f32>) -> vec3<f32> {
    if (fr.fog.w <= 0.0) { return col; }
    // Planar depth behind the focal cut plane (matching cut_z = 0) so the foreground cut face stays crisp to the
    // screen edges instead of fogging radially with distance from the camera.
    let dist = max(0.0, dot(wpos, fr.fwd.xyz));
    let f = 1.0 - exp(-dist * fr.fog.w);
    return mix(col, fr.fog.rgb, f);
}

fn hash31(p: vec3<f32>) -> f32 {
    let q = fract(p * vec3<f32>(0.1031, 0.1030, 0.0973));
    let r = q + dot(q, q.yzx + 33.33);
    return fract((r.x + r.y) * r.z);
}

// Sarcomere cross-striation laid along a muscle cell. s = metres along the cell's long axis, aa_s = its screen footprint
// (metres per pixel). Sarcomere 2.0 um at rest (it shortens with the cell when the tile contracts: the stripes are in the
// cell's own frame), A-band 1.55 um, Z-disc 0.1 um (textbook values). Faded out as the stripes approach the pixel size
// (no moire at L3), and blended at 55 % so the cells read as cells first and the bands as their texture.
fn striate(base: vec3<f32>, s: f32, aa_s: f32) -> vec3<f32> {
    let sl = 2.0e-6;
    let k = s / sl;
    let t = abs(k - round(k));
    let aa = aa_s / sl;
    let c = sarcomere_colour(base, t, 0.775, 0.05, aa);
    let vis = 1.0 - smoothstep(0.18, 0.40, aa);
    return mix(base, c, 0.55 * vis);
}

// Thin dark line at the integer crossings of a coordinate (cell borders), anti-aliased, faded when the cells get small.
fn border_line(k: f32, aa: f32, half_w: f32) -> f32 {
    let d = abs(k - round(k));
    let w = max(aa, 1e-4);
    return (1.0 - smoothstep(half_w - w, half_w + w, d)) * (1.0 - smoothstep(0.12, 0.3, aa));
}

// The near cut plane is on for this draw (cut_z 0, or -0.65 for the kinds cut a little in front); -10 = not cut
fn cut_on() -> bool {
    return du.misc.w > -5.0;
}

// Dermis behind skin tissue (detail.rs `skin_plane`): a full-screen triangle drawn first, only where nothing else is
// (depth test Equal to the clear value). A pixel is dermis when its view ray goes into the skin, i.e. points below the
// local skin surface plane (du.off.xyz: outward unit normal); above the plane (side views) it stays open. du.misc.x
// alpha, du.defo.xy tan of the half field of view (x, y), du.drug.rgb dermis colour (linear).
struct BOut {
    @builtin(position) pos: vec4<f32>,
    @location(0) ndc: vec2<f32>,
};

@vertex
fn vs_backdrop(@builtin(vertex_index) vi: u32) -> BOut {
    let xy = vec2<f32>(f32((vi << 1u) & 2u) * 2.0 - 1.0, f32(vi & 2u) * 2.0 - 1.0);
    var o: BOut;
    o.pos = vec4<f32>(xy, 0.0, 1.0);
    o.ndc = xy;
    return o;
}

@fragment
fn fs_backdrop(in: BOut) -> @location(0) vec4<f32> {
    let dir = normalize(fr.fwd.xyz + fr.right.xyz * (in.ndc.x * du.defo.x) + fr.up.xyz * (in.ndc.y * du.defo.y));
    let s = dot(dir, du.off.xyz);
    let a = smoothstep(0.0, 0.015, -s) * du.misc.x;
    if (a <= 0.0) {
        discard;
    }
    // a little lighter looking straight down into it than at a grazing angle (depth cue near the horizon)
    let col = du.drug.rgb * (0.82 + 0.18 * clamp(-s * 2.0, 0.0, 1.0));
    return vec4<f32>(encode(col), a);
}

// Same colours, section plane and depth as fs_tri. A pointer request
// restores the atomic hit path; otherwise early Z can skip hidden plates.
@fragment
fn fs_geom_idle(in: VOut) -> @location(0) vec4<f32> {
    return tri_colour(in, false);
}

@fragment
fn fs_tri(in: VOut) -> @location(0) vec4<f32> {
    let color = tri_colour(in, false);
    record_hit(in.pos.xy, in.pos.z);
    return color;
}

struct CapOut {
    @location(0) col: vec4<f32>,
    @builtin(frag_depth) depth: f32,
};

// Cells (instanced meshes): a recipe cell (spindle, capsule, ball, flat cell - convex) the near cut plane has opened is
// drawn as a solid section ON the cut plane: its far wall's fragments move forward to where the view ray crosses the
// plane, in the cut-face colour. At its own depth the far wall read as an empty cup inside the uncut rim (Neon, uterus /
// ovary / bladder). The cell counts as opened when the view ray enters the ellipsoid inscribed in its template box in
// front of the plane (a bounding box test covered capillaries in the grooves of notched heart cells with half-moons, so
// those and every non-recipe kind keep their far wall at its own depth). A section is set back along the ray by 0.2 % of
// the cell's size, so the section of a cut nucleus shows on its cell's. Tubes keep their open cut (fs_tri).
// The L5 template profiles are convex. Only advance the far wall
// when the slice is inside the rounded profile, never the whole box.
fn cardiac_section(in: VOut) -> vec3<f32> {
    let ray = max(dot(in.wpos - fr.cam.xyz, fr.fwd.xyz), 1e-12);
    let t = (dot(in.wpos, fr.fwd.xyz) - du.misc.w) / ray;
    return in.obj + t * (in.ocam - in.obj);
}
fn cardiac_inside(in: VOut) -> bool {
    let q = abs(cardiac_section(in)) * 2.0;
    if (in.cls == 32.0) {
        let rad = 1.0 - max(q.x - 0.976, 0.0);
        return q.x < 1.0 && dot(q.yz * q.yz, q.yz) < rad*rad*rad;
    }
    return pow(q.y,3.2) + pow(q.z,3.2) < pow(max(0.0, 1.0 - pow(q.x,4.5)), 3.2/4.5);
}
// Transparent fluid films use screen-door coverage and real surface
// depth. Avoid writing frag_depth or doing analytic organ shading and
// atomic picking on these unpickable, heavily overlapping annotations.
@fragment
fn fs_film(in: VOut) -> @location(0) vec4f {
    let coverage = select(select(1., .54, in.aux.x == -214.), .29, in.aux.x == -213.);
    if (dot(in.wpos,fr.fwd.xyz) < du.misc.w || ign(in.pos.xy) >= du.misc.x * coverage) { discard; }
    let colour = shade(palette(in.cls), in.nrm, in.wpos, 0.);
    return vec4f(encode(apply_interior_fog(colour,in.wpos)),1.);
}

// Class 57 uses the same slice shading but never moves fragment depth.
// Without a cursor probe neither a depth export nor an atomic is needed.
@fragment
fn fs_lamina(in: VOut) -> @location(0) vec4<f32> {
    return tri_colour(in, true);
}

@fragment
fn fs_mesh(in: VOut) -> CapOut {
    var o: CapOut;
    o.col = tri_colour(in, true);
    o.depth = in.pos.z;
    if ((in.cls == 32.0 || in.cls == 33.0) && cut_on() && dot(in.nrm, fr.cam.xyz - in.wpos) < 0.0 && cardiac_inside(in)) {
        let cp = fr.view_proj * vec4<f32>(fr.cam.xyz + fr.fwd.xyz * (du.misc.w - dot(fr.cam.xyz, fr.fwd.xyz)), 1.0);
        o.depth = clamp(cp.z/cp.w, 0.0, 1.0);
    }
    if (in.cls > 999.5 && cut_on() && dot(in.nrm, normalize(fr.cam.xyz - in.wpos)) < 0.0 && in.ocam.x < 1e8 && !(in.aux.z > 39.5 && in.aux.z < 40.5)) {
        let d = in.obj - in.ocam;
        let a = dot(d, d);
        let b = dot(in.ocam, d);
        let c = dot(in.ocam, in.ocam) - 0.25;
        let disc = b * b - a * c;
        if (disc > 0.0 && a > 1e-30) {
            let t_in = (-b - sqrt(disc)) / a;
            let entry = fr.cam.xyz + max(t_in, 0.0) * (in.wpos - fr.cam.xyz);
            if (dot(entry, fr.fwd.xyz) < du.misc.w) {
                let v = normalize(in.wpos - fr.cam.xyz);
                let vf = max(dot(v, fr.fwd.xyz), 1e-6);
                // The interstitial matrix sits behind the canal section.
                // Resolve adjacent profiles by distance from the fibre
                // centreline, rather than z-fighting at a shared edge.
                var depth_factor=select(select(.002,.027,in.aux.z==118.),.58,in.aux.z==148.);
                if(in.aux.z==141. || in.aux.z==142.){
                    let xy=cardiac_section(in).xy;
                    depth_factor=.0004+.029*dot(xy,xy);
                }
                if (in.aux.z==145.) { depth_factor=.45; }
                if (in.aux.z==146.) { depth_factor=.22; }
                if (in.aux.z==156.) { depth_factor=.12; }
                let bias = depth_factor * max(in.scl.x, max(in.scl.y, in.scl.z)) * du.off.w;
                let t = (du.misc.w - dot(fr.cam.xyz, fr.fwd.xyz)) / vf + bias;
                let cp = fr.view_proj * vec4<f32>(fr.cam.xyz + v * t, 1.0);
                o.depth = clamp(cp.z / cp.w, 0.0, 1.0);
            }
        }
    }
    record_hit(in.pos.xy, o.depth);
    return o;
}

fn tri_colour(in: VOut, capped: bool) -> vec4<f32> {
    // screen derivatives first: they must be taken in uniform control flow
    let dx = dpdx(in.wpos);
    let dy = dpdy(in.wpos);
    let aa_x = fwidth(in.obj.x);
    let aa_y = fwidth(in.obj.y);
    let aa_z = fwidth(in.obj.z);
    let aa_xi = fwidth(in.drug_xi);
    // Only local display overlays have these sentinels. Use the opaque
    // renderer's screen-door coverage to retain underlying septal detail.
    var coverage=select(1.,.50,in.aux.x == -93.);
    if in.aux.x == -211. {coverage=.82;}
    if in.aux.x == -213. {coverage=.29;}
    if in.aux.x == -214. {coverage=.54;}
    if (ign(in.pos.xy) >= du.misc.x * du.misc.z * coverage) { discard; }
    if (dot(in.wpos, fr.fwd.xyz) < du.misc.w) { discard; }
    // Negative aperture is reserved for disrupted epithelium. Closed
    // ecchymoses retain the intact cell layer and its original picks.
    if (du.vein_axis.w<0.) {
        let q=(in.wpos-du.lesion.xyz)*(1e6/du.off.w);
        let width=-du.vein_axis.w;
        let along=dot(q,du.vein_axis.xyz);
        let radius=length(q);
        if (dot(du.vein_axis.xyz,du.vein_axis.xyz)<0.01) {
            if (radius<width*(1.+.12*sin(q.x*.25)*cos(q.y*.26))) {discard;}
        } else if (radius<109. && abs(along)<width*(1.-.48*pow(radius/110.,4.))) {discard;}
    }
    if (du.damage.z>0.) {
        let q=(in.wpos-du.lesion.xyz)/du.off.w*1e6;
        let p=dot(sin(q*0.083),cos(q.yzx*0.093));
        if (p>2.4-3.35*du.damage.z) { discard; }
    }
    if (du.damage.w>0. && distance(in.wpos,du.lesion.xyz)<du.lesion.w*du.damage.w) { discard; }
    if (in.cls == -81.0 || in.cls == -82.0) {
        if (du.expr.x > 0.5 || du.o2_rad.z > 0.0 || du.drug.z > 0.0) { discard; }
        let n = normalize(in.nrm);
        if (dot(n,fr.cam.xyz-in.wpos)<0.) {discard;}
        let edge = 1. - abs(dot(n,normalize(fr.cam.xyz-in.wpos)));
        let stain = mix(select(vec3f(.045,.55,.49),vec3f(.92,.52,.11),in.cls == -82.),
                         vec3f(.96,.93,.78),.48*edge*edge);
        return vec4f(encode(shade(stain,n,in.wpos,0.)),1.);
    }
    if (in.cls == -83.0) {
        // The far wall connects the epithelial layers without hiding the lumen.
        if (dot(in.nrm,fr.cam.xyz-in.wpos)>0. || du.expr.x>0.5 || du.o2_rad.z>0. || du.drug.z>0.) {discard;}
        let matrix = shade(vec3f(.46,.19,.30),-in.nrm,in.wpos,0.);
        return vec4f(encode(apply_interior_fog(matrix,in.wpos)),1.);
    }
    // Cortical water annotations. Read time and display frequency only
    // for this class. Suppress them during physiological/gene overlays.
    if (in.cls == -42.0) {
        if (du.expr.x > 0.5 || du.o2_rad.z > 0.0 || du.drug.z > 0.0) { discard; }
        let phase = fract((fr.params.w - in.o2.x) * in.o2.y);
        if (phase > 0.36) { discard; }
        let colour = mix(vec3<f32>(0.01,0.28,0.37), vec3<f32>(0.30,1.0,0.97), 1.0-smoothstep(0.0,0.36,phase));
        return vec4<f32>(encode(apply_interior_fog(colour, in.wpos)), 1.0);
    }
    // air spaces seen from inside (recipe `inside`, params w = 40: lung alveoli at L3): only the far, inner wall, lit as
    // the concave surface it is; overlapping sacs meet along their shared walls (a foam, not a pile of balls)
    let inside_only = in.aux.z > 39.5 && in.aux.z < 40.5;
    let facing = dot(in.nrm, normalize(fr.cam.xyz - in.wpos));
    if (inside_only) {
        if (facing > 0.0) { discard; }
        return vec4<f32>(encode(apply_interior_fog(shade(expr_colour(palette(in.cls)), -in.nrm, in.wpos, 0.0), in.wpos)), 1.0);
    }
    var base = palette(in.cls);
    if (du.expr.x > 0.5) {
        base = expr_colour(base);
    } else if (du.o2_rad.z > 0.0 && in.o2.x >= 0.0) {
        let po2 = eval_o2_po2(in.o2, du.o2_blood, du.o2_rad, du.o2_mb);
        base = o2_ramp(po2);
    } else if (du.drug.z > 0.0 && in.drug_xi >= 0.0) {
        let conc = du.drug.x * exp(-du.drug.y * in.drug_xi);
        let ratio = max(conc / du.drug.z, 0.0);
        let u = log(1.0 + 3.0 * ratio) / log(1.0 + 3.0 * 6.0);
        base = drug_ramp(u);
    }
    // Expression, oxygen and drug displays keep their quantitative palettes.
    if (du.expr.x<=0. && du.o2_rad.z<=0. && du.drug.z<=0.) {
        if (du.path.y>0.) {
            base=mix(base,vec3f(.20,.09,.13),min(1.,1.45*myelin_patch(in.wpos)));
        }
        if (du.path.z>0.) {
            let damage=zone3(in.wpos);
            let q=(in.wpos-du.lesion.xyz)*(1e6/du.off.w);
            let mottling=dot(sin(q*.247),cos(q.zxy*.213));
            if (mottling>2.24-1.9*damage && damage>.1) {discard;}
            base=mix(base,vec3f(.96,.68,.49),min(1.,1.25*damage));
        }
        if (du.path.x>0.) {
            let q=in.wpos*(1e6/du.off.w)+fr.focus.xyz*1e6;
            if (dot(sin(q*.021),cos(q.yzx*.032))>2.95-3.3*sqrt(du.path.x)) {discard;}
        }
    }
    // Glomerular tracer gates have periods of at least 40 ticks. Keep
    // their cut face distinct from the coral vessel wall in anatomy mode.
    if (capped && in.aux.z <= -40.0 && du.expr.x < 0.5 && du.o2_rad.z <= 0.0 && du.drug.z <= 0.0) {
        base = vec3<f32>(0.50,0.008,0.017);
    }
    // the colour a cut face takes: the expression / oxygen / drug colour when one is on, without the patterns laid on the walls below
    // Apical fringe (aggregate brush border) and illustrative nuclear
    // contrast. These marks must never modify gene, drug or oxygen scales.
    if (in.cls > 999.5 && in.aux.z >= 61.0 && in.aux.z <= 64.0 &&
            du.expr.x < 0.5 && du.o2_rad.z <= 0.0 && du.drug.z <= 0.0) {
        let mark = u32(in.aux.z + 0.5);
        let offset = select(0.0, 0.23, mark == 61u || mark == 64u);
        let r = select(0.28, 0.12, mark == 63u);
        let xy = in.obj.xy/r;
        let dz = (in.obj.z + offset)/0.19;
        let nucleus = 1.0 - smoothstep(0.72, 1.08, dot(xy,xy) + dz*dz);
        let dome = select(0.0, smoothstep(-0.15, 0.3, -in.obj.z), mark == 63u);
        base = mix(base, vec3<f32>(0.31,0.20,0.46), 0.8*max(nucleus,dome));
        if (mark == 61u) {
            let aa = max(aa_z,0.006);
            base = mix(base, vec3<f32>(0.99,0.77,0.40), smoothstep(0.46-aa,0.46+aa,in.obj.z));
        }
    }
    // Local stain follows template coordinates at both the curved surface
    // and the section plane. Never modulate a quantitative overlay.
    let anatomy_only = du.expr.x < 0.5 && du.o2_rad.z <= 0. && du.drug.z <= 0.;
    // Local anatomical stains for muscle, cartilage and adult salivary
    // gland profiles. The cut follows the same object coordinates as the
    // corresponding longitudinal meshes, including under deformation.
    if (capped && in.cls>999. && in.aux.z>=141. && in.aux.z<=156.) {
        let code=u32(in.aux.z+.5);
        let section=facing<0. && cut_on() && in.ocam.x<1e8;
        let plane=code==141u || code==142u || code==148u || code==156u;
        if (plane && (!anatomy_only || !section)) {discard;}
        var p=in.obj;
        if (section) {p=cardiac_section(in);}
        let seed=in.aux.x;
        let aa=clamp(aa_x+aa_y+aa_z,.001,.12);
        let r=length(p);
        let dark=vec3f(.14,.057,.26);
        if (code==141u || code==142u) {
            if(abs(p.z)>.2175) {discard;}
            let uv=3.4*p.xy;
            let u=abs(uv);
            let side=max(u.x,dot(u,vec2f(.5,.8660254)));
            if (side>1.06) {discard;}
            let fascia=vec3f(.99,.83,.68);
            var tint=vec3f(.78,.23,.25);
            if (code==141u){
                // Staggered centres with nearest-wall contrast across
                // the fascicular cut. A continuous outer collagen septum.
                let q=uv*8.3+.09*sin(uv.yx*6.);
                let step=vec2f(1.,1.73205);
                let a=fract(q/step+.5)*step-.5*step;
                let b=fract(q/step)*step-.5*step;
                let v=select(a,b,dot(b,b)<dot(a,a));
                let xy=abs(v);
                let h=max(xy.x,dot(xy,vec2f(.5,.8660254)));
                let tone=hash31(vec3f(q-v,23.));
                tint=mix(vec3f(.62,.135,.19),vec3f(.92,.36,.33),tone);
                let gap=smoothstep(.435-aa*2.,.487+aa*2.,h);
                tint=mix(tint,vec3f(.99,.66,.53),gap*.86);
                let nuc=length(v-vec2f(.37,.16)*select(-1.,1.,tone>.5));
                tint=mix(tint,dark,(1.-smoothstep(.036,.080+aa*2.,nuc))*.85);
            }else{
                // Keep the existing 2.4 um material phase, including the
                // branch cut in a fibre viewed obliquely.
                let t=seed+(.5+2.3*p.z)*in.aux.y;
                let grain=length(fract(uv*18.+.10*sin(uv.yx*17.))-.5);
                tint*=1.06-.25*smoothstep(.28,.55,grain)*(1.-smoothstep(.013,.035,aa));
                let stripe=abs(fract(t+.5)-.5);
                let pitch=aa_z*in.aux.y*2.3;
                let bands=sarcomere_colour(tint,stripe,.6667,.042,min(.5,pitch));
                tint=mix(tint,bands,.62*(1.-smoothstep(.18,.42,pitch)));
                tint*=1.-.24*smoothstep(.80,.99,side);
            }
            let rim=smoothstep(.94-aa,1.+aa,side);
            return vec4f(encode(mix(tint,fascia,rim)),1.);
        }
        if (code==156u) {
            if(r>.47){ discard; }
            let q=p.xy+.02*cos(30.*p.yx);
            let strand=sin(86.*q.y+15.*q.x);
            let stroma=vec3f(.94,.70,.59)*(.98+.054*strand);
            return vec4f(encode(stroma),1.);
        }
        if (code==148u){
            if(r>.47){discard;}
            let grain=.054*sin(78.*p.x+3.*cos(20.*p.y))*sin(54.*p.z+18.*p.y);
            let col=mix(vec3f(.58,.74,.84),vec3f(.51,.71,.71),seed);
            return vec4f(encode(col*(.99+grain)),1.);
        }
        if (anatomy_only){
            let edge=smoothstep(.39,.5,r);
            if(code==144u || code==145u){
                let col=mix(vec3f(.26,.23,.54),vec3f(.45,.51,.72),smoothstep(.22,.5,r));
                if(code==145u) {
                    if(!section && facing>0.){discard;}
                    base=col;
                }else{
                    let dir=normalize(in.ocam-in.obj);
                    let u=select(p-dir*dot(dir,p),p,section);
                    let pair=abs(u.z)-.18;
                    let d1=length(vec3f(u.xy,pair));
                    let d2=length(vec3f(abs(u.xy)-.16,u.z));
                    let d=select(d1,d2,seed>=.55);
                    base=mix(vec3f(.88,.80,.89),col,smoothstep(.122,.177+aa,d));
                    base=mix(base,dark,(1.-smoothstep(.047,.080+aa,d))*.90);
                }
            }else if(code==146u){
                if (!section && facing>0.){discard;}
                base=mix(vec3f(.95,.88,.96),vec3f(.59,.53,.82),edge);
            }else if(code==149u){
                let w=.5+.5*cos(19.*p.y+sin(15.*p.x+seed));
                base*=.82+.23*w;
                base=mix(base,dark,.87*(1.-smoothstep(.09,.22,length(p*vec3f(.64,2.4,1.6)))));
            }else if(code==150u || code==151u){
                let v=p+.041*sin(10.*p.yzx+seed*9.);
                let acinus=fract(v*2.65+.5)-.5;
                let q=length(acinus);
                let chromatin=length(fract(acinus*3.8+.5)-.5);
                let centre=1.-smoothstep(.077,.145+aa,q);
                let rim=smoothstep(.30,.46,q);
                base=mix(base,vec3f(.98,.87,.65),centre);
                let speck=1.-smoothstep(.15,.28+aa,chromatin);
                base=mix(base,dark,rim*select(.29,.16,code==151u)+.48*speck);
                base=mix(base,vec3f(.99,.81,.70),smoothstep(.63,.75,q));
                base*=1.08-.24*edge;
            }else{
                // Basal nuclei, luminal secretory granules, and basal
                // infoldings in columnar striated duct epithelium.
                let muc=code==155u;
                let basal=select(0.,select(.145,.245,muc),code>=152u);
                let z=p.z-basal;
                let n=length(vec3f(p.xy,z*select(1.,1.9,muc)));
                let grain=length(fract(p*6.+seed)-.5);
                if(code==153u){
                    let folds=.5+.5*cos(51.*p.x);
                    base*=1.-.24*folds*smoothstep(.04,.40,p.z);
                }
                if(code>=154u){
                    let apical=1.-smoothstep(-.13,.08,p.z);
                    let secretion=select(vec3f(.95,.48,.57),vec3f(.91,.98,.89),muc);
                    base=mix(base,secretion,apical*(.86-.26*smoothstep(.22,.48,grain)));
                }
                let nc=select(.192,.235,code==147u);
                base=mix(base,dark,.92*(1.-smoothstep(nc*.74,nc+aa,n)));
                base*=1.06-.17*edge;
            }
            if(section){return vec4f(encode(base*.965),1.);}
        }
    }

    if (in.aux.z == -86.) {
        // Rounded Voronoi walls remain shared. Even looking through a
        // section, distinguish cytoplasm from the apical glycocalyx.
        let kind = u32(in.aux.x);
        let tint = in.aux.y;
        let r = in.obj.x;
        let depth = in.obj.y;
        let st = in.tissue;
        let grain = hash31(floor(st*3.2))-.5;
        let mottle = sin(st.y+.5*st.z)*cos(st.x*.86+sin(st.z));
        let apical = 1.-smoothstep(.03,.17,depth);
        let brush = kind==6u || kind==7u;
        if (!anatomy_only && kind>=8u) {discard;}
        if (anatomy_only) {
            let inner = kind==2u || kind==4u || kind==8u;
            let blush = mix(vec3f(.72,.26,.27),vec3f(.98,.53,.43),tint);
            base = mix(blush,vec3f(.65,.25,.34),select(.05,.31,inner));
            if (kind==5u) {base=mix(base,vec3f(.47,.21,.33),.51);}
            if (brush) {
                // Secretory cup sits above the nucleus. The brush
                // border is an aggregate texture, not resolved microvilli.
                let cup = (1.-smoothstep(.31,.67,depth))*select(0.,1.,kind==7u);
                base = mix(base,vec3f(.46,.80,.81),cup*.87);
                base = mix(base,vec3f(.99,.75,.47),apical*(.39+.10*grain)*(1.-cup));
            }
            // Cut through a stack of squames rather than a solid block.
            // Native nuclei belong to the source layers. Interposed
            // layers are illustrative and absent from quantitative maps.
            let cell = smoothstep(.80,1.,r)*smoothstep(.24,.49,abs(depth-.49));
            let edge = max(cell,1.-smoothstep(.0,.13,min(depth,1.-depth)));
            base *= 1.+.066*grain+.022*mottle-.17*edge-.08*r*r;
            if (kind==9u) {
                let folds=sin(.7*st.x+.49*st.z+sin(st.y*.68));
                let fibril=pow(abs(folds),8.);
                base=mix(vec3f(.48,.15,.18),vec3f(.94,.50,.41),.42+.23*fibril+.08*mottle+.10*tint);
            }
            if (kind==8u) {
                // Illustrative nuclear profiles in the cut intermediate
                // strata. Use cell space, never screen-space grain.
                let z=(depth-.51+.034*mottle)*3.9;
                let u=fract(dot(st,vec3f(.034,.038,.017))+tint)-.5;
                let oval=37.*u*u+z*z;
                let dye=(1.-smoothstep(.48,1.08,oval))*select(.55,.87,facing<0.);
                base=mix(base,vec3f(.24,.063,.20)*(.97+.11*grain),dye);
            }
        }
        let n=select(-in.nrm,in.nrm,facing>=0.);
        let light=shade(base,n,in.wpos,0.);
        let gloss=pow(clamp(abs(facing),0.,1.),8.)*apical;
        let moisture=select(0.,.065,anatomy_only);
        let lit=mix(light,base*.90,select(.08,.77,facing<0.))+vec3f(.96,.89,.80)*gloss*moisture;
        return vec4f(encode(apply_interior_fog(lit,in.wpos)),1.);
    }
    if (anatomy_only && du.misc.y<=-28. && du.misc.y>=-31.) {
        // Keep the subject's selected tone. Use the existing layer-specific
        // melanin load to shade the basal cap, never the expression scale.
        var q=in.obj;
        if (facing<0. && capped && cut_on() && in.ocam.x<1e8) {
            q=cardiac_section(in);
        }
        let uv=q.xy;
        let level=-du.misc.y-28.;
        let rim=smoothstep(.31,.52,length(uv));
        let load=clamp(in.aux.x,0.,1.);
        let chroma=hash31(floor(59.*q+vec3f(2.,4.,7.)));
        let pigment=(1.-smoothstep(.0,2.6,level))*smoothstep(.01,.30,q.z);
        let warmth=mix(vec3f(.76,.27,.23),vec3f(.98,.76,.48),level/3.);
        base=mix(base,warmth,.44)*(1.-.22*rim-.34*load*pigment);
        if (level<2.5) {
            let d=q/vec3f(.31,.29,.35);
            let nuclear=1.-smoothstep(.49,.96,dot(d,d));
            base=mix(base,vec3f(.25,.096,.235)*(.84+.32*chroma),.69*nuclear);
            base*=1.+(.065+select(0.,.16,level>1.5))*(chroma-.5);
        } else {
            // No nuclei in the stratum corneum.
            let fold=sin(33.*uv.x+3.2*sin(8.*uv.y)+1.7*in.aux.y);
            base*=.96+.054*fold+.05*(chroma-.5);
        }
        let side=shade(base,select(-in.nrm,in.nrm,facing>=0.),in.wpos,0.);
        return vec4f(encode(apply_interior_fog(mix(side,base,select(.15,.83,facing<0.)),in.wpos)),1.);
    }
    // Endocrine profiles. All distances are local to a genuine mesh
    // including the position where the section plane passes through it.
    // Leave colour overlays and other organs entirely on the normal path.
    if (anatomy_only && capped && in.cls > 999. && in.aux.z >= 91. && in.aux.z <= 98.) {
        let mark = u32(in.aux.z + 0.5);
        let sliced = facing < 0. && cut_on() && in.ocam.x < 1e8;
        var q = in.obj;
        if (sliced) { q = cardiac_section(in); }
        let aa = clamp(aa_x + aa_y + aa_z, .002, .09);
        let r = length(q);
        let seed = in.aux.x;
        if (mark == 91u || mark == 92u) {
            let boundary = select(.5, .43, mark == 91u);
            let shell = smoothstep(boundary-aa, boundary+aa, r);
            let h = clamp(r/boundary,0.,1.);
            let gel = mix(vec3f(.99,.57,.23),vec3f(.76,.25,.12),h*h);
            let rim = 1.-smoothstep(.0,.046+aa,abs(r-boundary));
            let edge_light = 1. - clamp(abs(facing)/max(length(in.nrm),1e-10),0.,1.);
            let gloss = edge_light*edge_light*edge_light;
            let bead = length(fract(q*7.5+.5+seed)-.5);
            let spots = 1.-smoothstep(.18,.31+aa,bead);
            let wall = mix(vec3f(.90,.52,.55),vec3f(.30,.12,.36),.90*spots);
            base = mix(gel,wall,select(0.,shell,mark==91u)) + vec3f(.13,.10,.05)*rim;
            // Ordered screen-door transmission through colloid only.
            if ((mark == 92u || shell < .2) && ign(in.pos.yx+vec2f(47.,13.)) > .94+.055*h) { discard; }
            base += vec3f(.12,.16,.12)*gloss;
        } else if (mark==98u) {
            // Concentric keratin lamellae around a slightly irregular core.
            let warped = q + .024*sin(12.*q.yzx+seed*9.) + .014*cos(21.*q.zxy);
            let d = length(warped);
            let line = (.5+.5*cos(d*86.))*(1.-smoothstep(.02,.065,aa));
            let rim_nucleus = 1.-smoothstep(.16,.31,length(fract(5.8*q+.5)-.5));
            let lamella = mix(vec3f(.77,.265,.165),vec3f(1.,.69,.36),line);
            let ring = mix(lamella,vec3f(.37,.11,.23),rim_nucleus*smoothstep(.20,.42,r));
            base = mix(vec3f(1.,.84,.54),ring,smoothstep(.095,.145,d));
        } else if (mark==97u) {
            let cluster = q + .018*cos(22.*q.zxy+seed*7.);
            let granule = length(fract(cluster*10.+.5+seed)-.5);
            let stipple = 1.-smoothstep(.14,.28+aa*2.,granule);
            base *= 1.02-.37*stipple*(1.-smoothstep(.03,.09,aa));
        } else {
            let spot = length((q-vec3f(.03,.025,select(.0,.14,mark==93u)))/vec3f(.235,.22,.24));
            let stain = 1.-smoothstep(.82,1.+aa*1.5,spot);
            if (mark==95u) {
                let lipid = length(fract(q*3.6+seed)-.5);
                base = mix(base,vec3f(1.,.94,.72),.84*(1.-smoothstep(.24,.39+aa,lipid)));
            }
            base = mix(base,vec3f(.25,.105,.36),stain*.95);
            base *= 1.-.12*smoothstep(.39,.61,r);
        }
    }
    if (capped && in.cls>999. && in.aux.z==118.) {
        if (!anatomy_only || !cut_on() || facing>=0. || in.ocam.x>=1e8) { discard; }
        let p=cardiac_section(in);
        if (length(p)>.47) { discard; }
        let uv=p.xy+.011*sin(p.yx*36.);
        let grain=.015*sin(131.*uv.x+5.*sin(29.*uv.y));
        let inter=vec3f(.85,.65,.44)*(.985+grain);
        let d=length(fract(uv*vec2f(6.,9.)+.2)-.5);
        return vec4f(encode(inter*(1.-.2*(1.-smoothstep(.026,.074,d)))),1.);
    }
    // The wall of a tube projects to a line viewed down its axis.
    // Intersect the actual finite segment with the live section plane
    // inside its bounding ellipsoid. Never draw the ellipsoid itself.
    if (capped && in.cls > 999. && (in.aux.z==116. || in.aux.z==117.)) {
        if (!anatomy_only || !cut_on() || facing>=0. || in.ocam.x>=1e8) { discard; }
        let p=cardiac_section(in);
        if (abs(p.z)>select(.295,.235,in.aux.z==116.)) { discard; }
        let bone=in.aux.z==116.;
        let uv=p.xy*select(2.6,2.92,bone);
        let radius=length(uv);
        if (radius>select(1.,1.15,bone)) { discard; }
        let theta=atan2(uv.y,uv.x);
        let aa=clamp((aa_x+aa_y)*select(2.6,2.92,bone),.004,.09);
        let seed=in.aux.x;
        var colour=vec3f(.93,.74,.48);
        if (bone) {
            // Same 22.5:102 canal/osteon ratio and 4:102 vessel as
            // the parent tubes. Surrounding interstitial lamellae
            // remain distinct from the cement line at radius one.
            let wave=radius+.008*sin(theta*4.+seed*30.);
            let layer=wave*12.;
            let rings=.5+.5*cos(layer*6.283185);
            let pits=length(fract(vec2f(theta*4.+.25*floor(layer),layer))-.5);
            let lacuna=(1.-smoothstep(.105,.19+aa*1.5,pits))*(1.-smoothstep(.035,.086,aa));
            let matrix=mix(vec3f(.65,.36,.18),vec3f(.94,.75,.45),rings);
            let canals=mix(matrix,vec3f(.25,.115,.105),lacuna);
            let interstitial=vec3f(.87,.70,.51)*(.97+.054*cos(42.*radius+sin(6.*theta)));
            let outer=mix(canals,interstitial,smoothstep(.98-aa,1.+aa,radius));
            colour=mix(outer,vec3f(.41,.22,.15),1.-smoothstep(.004,.023+aa,abs(radius-.99)));
            colour=mix(vec3f(.66,.32,.26),colour,smoothstep(.213-aa,.228+aa,radius));
            colour=mix(vec3f(.48,.055,.065),colour,smoothstep(.039-aa,.039+aa,radius));
        } else {
            let band=radius*5.+.13*sin(19.*theta+6.*seed);
            let row=floor(band);
            let cells=fract(vec2f(theta*(2.+row)+seed*3.+.38*row+.17*cos(11.*theta),band))-.5;
            let spots=1.-smoothstep(.145,.32+aa,length(cells*vec2f(.82,1.16)));
            let mantle=mix(vec3f(.94,.60,.76),vec3f(.59,.35,.64),smoothstep(.37,.92,radius));
            colour=mix(mantle,vec3f(.24,.115,.42),.93*spots);
            colour=mix(vec3f(.99,.855,.73),colour,smoothstep(.30-aa,.34+aa,radius));
            colour*=1.-.29*smoothstep(.955,1.,radius);
        }
        return vec4f(encode(colour),1.);
    }

    // Histological stain in object coordinates so a section reveals the
    // same layers when it moves. Never tint the molecular or O2 overlays.
    if (anatomy_only && capped && in.cls>999. && in.aux.z>=101. && in.aux.z<=115.) {
        let code=u32(in.aux.z+.5);
        let section=facing<0. && cut_on() && in.ocam.x<1e8;
        var p=in.obj;
        if (section) { p=cardiac_section(in); }
        let aa=clamp(aa_x+aa_y+aa_z,.004,.09);
        let seed=in.aux.x;
        let radius=length(p);
        let soft_rim=smoothstep(.36,.53,radius);
        let norm_c=vec3f(.18,.075,.31);
        if (code==114u) {
            let border=length(p.xy);
            if (border<.216) {discard;}
            let theta=atan2(p.y,p.x);
            base*=.93+.06*cos(15.*theta);
            base=mix(base,vec3f(.17,.32,.38),.8*(1.-smoothstep(.216,.26+aa,border)));
        } else if (code==115u) {
            let fleck=length(fract(p*vec3f(4.,4.,8.)+.5)-.5);
            base*=1.-.25*(1.-smoothstep(.14,.27+aa,fleck));
        } else if (code==101u) {
            // Preantral follicle, oocyte, glycoprotein coat and granulosa.
            let uv=p+.012*sin(21.*p.yzx+6.*seed);
            let d=length(fract(uv*12.5+seed)-.5);
            let grains=1.-smoothstep(.19,.30+aa,d);
            let shell=mix(vec3f(.91,.52,.62),norm_c,.94*grains);
            let vitellus=mix(vec3f(.63,.26,.39),vec3f(.99,.65,.32),smoothstep(.064,.083,radius));
            let coat=mix(vitellus,vec3f(1.,.87,.59),smoothstep(.216,.231,radius));
            base=mix(coat,shell,smoothstep(.253,.265,radius));
        } else if (code==110u) {
            // Thin zona pellucida. Where a cut reveals the oocyte, let
            // that separate mesh supply its own colour and identity.
            if (section && radius<.437) {discard;}
            base=mix(vec3f(.99,.76,.38),vec3f(1.,.96,.74),soft_rim);
        } else if (code==102u) {
            let q=length(p-vec3f(.052,.032,0.));
            let cytoplasm=mix(vec3f(1.,.73,.46),vec3f(.92,.42,.30),soft_rim);
            base=mix(cytoplasm,vec3f(.64,.25,.38),1.-smoothstep(.135,.14+aa,q));
            base=mix(base,norm_c,1.-smoothstep(.025,.046,q));
        } else if (code==104u) {
            if (section && radius<.39) {discard;}
        } else {
            let shift=select(select(.0,.136,code==111u||code==113u),.29,code==108u);
            let nuc=vec3f(p.xy,p.z-shift);
            let size=select(.205,.269,code==106u||code==107u);
            let grain=.04*sin(35.*p.x+seed*3.)*cos(27.*p.y-17.*p.z);
            let chromatin=.70+.20*cos(45.*p.z+seed)*sin(29.*p.y);
            let n=length(nuc*vec3f(1.,1.,select(1.,4.,code==108u)));
            base*=1.04+grain-.14*soft_rim;
            base=mix(base,norm_c,chromatin*(1.-smoothstep(size*.8,size+aa,n)));
            if (code==111u) {base=mix(base,vec3f(.88,.99,.89),.60*smoothstep(.05,.43,-p.z));}
        }
        if (section) { return vec4f(encode(base*.96),1.); }
    }

    if (anatomy_only && in.cls > 999. && in.aux.z >= 71. && in.aux.z <= 73.) {
        let epithelial = in.aux.z == 72.;
        let cut = facing < 0. && capped && cut_on() && in.ocam.x < 1e8;
        var q = in.obj;
        if (cut) {q=cardiac_section(in);}
        let radial = length(q.xy);
        let aa = min(.14,aa_x+aa_y);
        let border = smoothstep(.35-aa,.51+aa,radial);
        let grain = .034*sin(21.*q.x+in.aux.x)*sin(19.*q.y+2.*q.z);
        base *= 1.03 + grain - .19*border;
        if(in.aux.z != 73.) {
            let uv = (q.xy+vec2f(.036*sin(in.aux.x),.026*cos(in.aux.x)))/select(.29,.20,epithelial);
            let thickness = abs(q.z+select(0.,.12,epithelial));
            let stain = 1.-smoothstep(.63,1.18+aa,dot(uv,uv)+thickness*thickness*select(2.,7.,cut));
            base = mix(base,vec3f(.16,.075,.26),.72*stain);
        }
    }
    if (anatomy_only && (in.cls==48. || in.cls==49.)) {
        // A dense podocyte soma and a paler parietal lining. Pedicels
        // retain their original mesh and capillary contact positions.
        let centre = length(in.obj.xy);
        let dye = 1.-smoothstep(.05,.28,centre);
        let vascular = in.cls==48.;
        let parenchyma = select(vec3f(.89,.67,.72),vec3f(.56,.35,.65),vascular);
        base=mix(parenchyma,vec3f(.16,.062,.27),dye*select(.42,.73,vascular));
    }
    if (anatomy_only && in.cls==50.) {
        base=vec3f(.70,.084,.12)*(.88+.12*abs(facing));
    }
    // The fourth renal lane is unused by kidney generators. For marrow
    // it carries the visual hypochromia signal; for lymph, priming.
    if du.renal.w>0. && du.renal.w<=1. && du.expr.x==0. && du.drug.z<=0. && du.o2_rad.z<=0. {
        let pale=1.-smoothstep(.11,.41,length(in.obj.xy));
        base=mix(base,vec3f(1.,.64,.51),du.renal.w*(.57+.39*pale));
    }
    if du.renal.w>2. && du.track.w==6. && du.expr.x==0. {
        let q=(in.wpos-du.window.xyz)/du.window.w;
        let depth=min(length(q),min(length(q-vec3f(1.4,.45,-.5)),length(q+vec3f(1.05,.8,.4))));
        let strength=select(du.renal.w-2.,du.renal.w-4.,du.renal.w>4.);
        let k=(1.-smoothstep(.62,1.12,depth))*strength;
        let tint=select(vec3f(.03,1.32,.81),vec3f(.017,.24,.30),du.renal.w>4.);
        base=mix(base,tint,k);
    }
    let plain = base;
    // Hair shafts thinner than a pixel. A thin tube only lights the pixels whose centre it crosses, each at full colour,
    // so a 20 um vellus hair seen at 70 um a pixel became a scatter of dark dots on the cheek (dirt, not fuzz). Blend
    // the shaft colour toward the skin by the share of the pixel the shaft covers: the pixel footprint here is the
    // screen step's part across the view ray, in metres. Diameters as the skin generator makes them: vellus 20 um,
    // terminal 45 to 85 um (65 taken). Full colour again once a shaft is a pixel wide (L2 zoom).
    // striated muscle fibres of the tissue recipes (skeletal muscle; heart wall outside the left ventricle): the vertex
    // carries the position along the fibre in sarcomeres, -(2 + t) (recipe.rs `sarc`); same banding as the L4 heart cells
    if (in.drug_xi <= -1.5) {
        let t = -in.drug_xi - 2.0;
        if (fr.transport[0].w > 0.0) {
            let aa = min(aa_xi, 0.5);
            var bands = sarcomere_colour(base, abs(t - round(t)), fr.transport[1].w, 0.10/fr.transport[0].w, aa);
            // Register the innermost stripes with the optical section. Use
            // nanometres relative to the focus, never an absolute f32 body point.
            if (fr.sarc[0].w > 0.0) {
                let v = vec2<f32>(dot(in.wpos,fr.right.xyz),dot(in.wpos,fr.up.xyz));
                let u = dot(v,fr.sarc[3].xy) * fr.focus.w*1e9 + fr.sarc[3].z;
                let period = fr.sarc[0].w;
                let z = abs(fract(u/period+0.5)-0.5);
                let inner = sarcomere_colour(base,z,1600./period,100./period,aa);
                bands = mix(inner,bands,smoothstep(28000.,62000.,fr.sarc[0].x));
            }
            base = mix(base, bands, 0.65 * (1.0 - smoothstep(0.18, 0.40, aa)));
        } else {
            base = striate(base, t * 2.0e-6, min(aa_xi, 0.5) * 2.0e-6);
        }
    }
    let ci = select(1023u, u32(max(in.cls, 0.0)), in.cls < 57.5);   // recipe colours (1000 + RGB565) take no class styling
    if (ci == 56u) {
        // L4 cardiomyocyte (template x = the long axis, unit length): its own shade (the generator's two column colours made
        // the muscle read as stacked boards), cross-striation, and the dark intercalated disc where it meets the next cell
        let len = max(in.scl.x, 1e-9);
        let tint = 0.90 + 0.16 * hash31(vec3<f32>(in.aux.z * 97.0, in.aux.y * 61.0, len * 1.0e5));
        // no stripes on the rounded cell ends (the last 7 % of the length): there they wrapped into target rings
        let from_end = (0.5 - abs(in.obj.x)) * len;
        let side_w = smoothstep(0.035 * len, 0.06 * len, from_end);
        base = mix(base * tint, striate(base * tint, in.obj.x * len, aa_x * len), side_w);
        let disc = 1.0 - smoothstep(0.35e-6, 0.35e-6 + aa_x * len, from_end);
        base = mix(base, base * 0.35, disc);
    } else if (ci == 57u) {
        // L3 lamina (template: round slab, x = fibre, y = sheet direction, z = sheet normal; aux = rows of cells across the
        // thickness, depth u, thickness t): drawn as the cells it is made of - columns about t / rows wide along the fibre,
        // 100 um long (generator cell_length_um), ends staggered like brickwork, each cell its own shade, dark borders
        // Sample the actual cut plane, not the back of a sliced fascicle.
        // Keep the underlying gene/oxygen/drug scale intact on overlays.
        let sliced = capped && facing < 0.0 && cut_on() && in.ocam.x < 1e8;
        let site = select(in.obj, cardiac_section(in), sliced);
        let rows = max(in.aux.x, 1.0);
        let cw = max(in.scl.z / rows, 5e-6);
        let kz = (site.z + 0.5) * rows;
        let jz = floor(kz);
        // each row of cells shifted by its own fraction of a cell (no square grid on the cut edges); cells a little
        // uneven in width along the row (a smooth wobble of the border, +-15 %)
        let ky0 = site.y * in.scl.y / cw + hash31(vec3<f32>(jz, 7.0, in.aux.y * 31.0));
        let ky = ky0 + 0.15 * sin(6.2832 * ky0 * 0.37 + jz * 1.7);
        let jy = floor(ky + 0.5);
        let lc = 100e-6;
        let kx = site.x * in.scl.x / lc + hash31(vec3<f32>(jy, jz, in.aux.y * 53.0));
        let jx = floor(kx + 0.5);
        let tint = 0.88 + 0.20 * hash31(vec3<f32>(jx, jy, jz + in.aux.y * 17.0));
        base = striate(base * tint, site.x * in.scl.x, aa_x * in.scl.x);
        let side = max(border_line(ky, aa_y * in.scl.y / cw, 0.03), border_line(kz, aa_z * rows, 0.03));
        let ends = border_line(kx, aa_x * in.scl.x / lc, 0.006);
        base = mix(base, base * 0.55, max(side * 0.6, ends * 0.8));
        if (sliced && anatomy_only) {
            // Subtle rounded shading across each exposed column and a
            // central nuclear profile. Coordinates stay in the beating sheet.
            let radial = vec2<f32>(ky-jy, fract(kz)-0.5);
            let r2 = dot(radial,radial);
            let nucleus = vec2<f32>((kx-jx)*12.0, length(radial)*4.7);
            let stain = 1.0-smoothstep(0.55,1.15,dot(nucleus,nucleus));
            let body = base*(0.98-0.52*min(r2,0.5));
            return vec4<f32>(encode(mix(body,vec3<f32>(0.22,0.09,0.20),stain*0.72)),1.0);
        }
    } else if (ci == 32u || ci == 33u) {
        let cut = facing < 0.0 && cut_on() && cardiac_inside(in);
        let px = select(in.obj.x, cardiac_section(in).x, cut);
        if (ci == 32u) {
            // The thick filament retains its length as the Z discs converge.
            let inverse = 1. / max(0.7,1. - du.defo.w);
            base = sarcomere_colour(base, abs(px), in.aux.x*inverse, in.aux.y*inverse, aa_x);
        } else {
            let k = (px + 0.5) * in.aux.x;
            let f = abs(fract(k) - 0.5);
            let ww = max(aa_x * in.aux.x, 1e-3);
            base = mix(base * 0.62, base, smoothstep(0.32 - ww, 0.32 + ww, f));
        }
        if (cut) { return vec4<f32>(encode(base * 0.92), 1.0); }
    } else if (ci == 34u) {
        // chromatin mottling (illustrative)
        let q = in.obj * 23.0;
        let n = sin(q.x * 1.7 + sin(q.y * 2.3)) * sin(q.y * 1.9 + sin(q.z * 2.1)) * sin(q.z * 1.3 + sin(q.x * 2.7));
        base = base * (0.88 + 0.16 * n);
    }
    if (ci == 16u || ci == 17u) {
        // the band drawn is max(diameter, 1.2 px) wide (vs_geom); the shaft covers diam / band of it, and the rest of the
        // pixel keeps the shaded skin under it (premultiplied blend, detail-hair pipeline)
        let v = normalize(fr.cam.xyz - in.wpos);
        let px_m = max(length(dx - v * dot(dx, v)), length(dy - v * dot(dy, v))) / max(du.off.w, 1e-30);
        let diam = hair_diam(in.cls);
        let a = clamp(diam / max(1.2 * px_m, diam), 0.0, 1.0);
        return vec4<f32>(encode(hair_shade(base, in.nrm, in.wpos)) * a, a);
    }
    var col = shade(base, in.nrm, in.wpos, 0.0);
    // The inside of a shape the camera has cut into (the near cut plane, or the camera inside the tissue) shows as a flat,
    // solid cut face, the way a section through tissue looks, not as a lit hollow shell: a cut tube reads as a solid rod
    // end, a cut cell as its cut surface. Membranes (8) and the basement sheet (18) are thin and keep their lit back.
    if (ci != 8u && ci != 18u && dot(in.nrm, normalize(fr.cam.xyz - in.wpos)) < 0.0) {
        col = base * 0.58;
        if (capped && cut_on()) {
            // drawn on the cut plane (fs_mesh): unfogged, a little lighter than a lit-hollow back wall so sections read solid
            // plain: the stripes / chromatin patterns are laid out on the cell's walls, not on the section through it
            // recipe cells (smooth muscle, stroma, fibroblasts...): a bright flat section - at 0.74 it matched the shaded
            // side of the walls and the cut cells read as empty cups next to their lit rims (Neon 10 Dec)
            // (in an oxygen or drug view the section takes that colour: plain palette pink sections stood out among blue
            // ischaemic cells after the oxygen merge)
            return vec4<f32>(encode(plain * select(0.74, 0.97, in.cls > 999.5)), 1.0);
        }
    }
    return vec4<f32>(encode(apply_interior_fog(col, in.wpos)), 1.0);
}

// ---- sphere impostors ---------------------------------------------------------------------------------------------------------
@group(2) @binding(0) var<storage, read> sinst: array<vec4<f32>>;   // per instance: 3 transform rows + params + o2 (5 vec4)
@group(2) @binding(1) var<storage, read> beads: array<vec4<f32>>;   // per bead: x y z r, then (class, 0, 0, 0)

struct SOut {
    @builtin(position) pos: vec4<f32>,
    @location(0) q: vec3<f32>,                              // point on the quad (render space)
    @location(1) @interpolate(flat) centre: vec4<f32>,      // xyz centre, w radius (render units)
    @location(2) @interpolate(flat) cls: f32,
    @location(3) @interpolate(flat) o2: vec2<f32>,
};

@vertex
fn vs_sphere(@builtin(vertex_index) vi: u32, @builtin(instance_index) ii: u32) -> SOut {
    var corners = array<vec2<f32>, 6>(vec2<f32>(-1.0, -1.0), vec2<f32>(1.0, -1.0), vec2<f32>(1.0, 1.0),
                                      vec2<f32>(-1.0, -1.0), vec2<f32>(1.0, 1.0), vec2<f32>(-1.0, 1.0));
    let bead = vi / 6u;
    let q = corners[vi % 6u];
    let r0 = sinst[ii * 5u];
    let r1 = sinst[ii * 5u + 1u];
    let r2 = sinst[ii * 5u + 2u];
    let prm = sinst[ii * 5u + 3u];
    let o2 = sinst[ii * 5u + 4u];
    let b = beads[bead * 2u];
    let bc = beads[bead * 2u + 1u].x;
    let local = vec3<f32>(dot(r0.xyz, b.xyz) + r0.w, dot(r1.xyz, b.xyz) + r1.w, dot(r2.xyz, b.xyz) + r2.w);
    let sc = max(length(vec3<f32>(r0.x, r1.x, r2.x)), max(length(vec3<f32>(r0.y, r1.y, r2.y)), length(vec3<f32>(r0.z, r1.z, r2.z))));
    let c = contract(du.off.xyz + local * du.off.w);
    let rad = b.w * sc * du.off.w;
    let w = c + (fr.right.xyz * q.x + fr.up.xyz * q.y) * rad * 1.3;
    var o: SOut;
    o.pos = fr.view_proj * vec4<f32>(w, 1.0);
    o.q = w;
    o.centre = vec4<f32>(c, rad);
    var k = bc;
    if (k < 0.5) { k = prm.x; }
    o.cls = pick_class(k);
    o.o2 = o2.xy;
    return o;
}

struct SFrag {
    @location(0) col: vec4<f32>,
    @builtin(frag_depth) depth: f32,
};

@fragment
fn fs_sphere(in: SOut) -> SFrag {
    let o = fr.cam.xyz;
    let dir = normalize(in.q - o);
    let oc = o - in.centre.xyz;
    let b = dot(oc, dir);
    let cc = dot(oc, oc) - in.centre.w * in.centre.w;
    let disc = b * b - cc;
    if (disc < 0.0 || ign(in.pos.xy) >= du.misc.x) { discard; }
    let t = -b - sqrt(disc);
    if (t < 0.0) { discard; }
    let hit = o + dir * t;
    let n = normalize(hit - in.centre.xyz);
    let clip = fr.view_proj * vec4<f32>(hit, 1.0);
    var base = palette(in.cls);
    if (du.expr.x > 0.5) {
        base = expr_colour(base);
    } else if (du.o2_rad.z > 0.0 && in.o2.x >= 0.0) {
        let po2 = eval_o2_po2(in.o2, du.o2_blood, du.o2_rad, du.o2_mb);
        base = o2_ramp(po2);
    }
    var r: SFrag;
    r.col = vec4<f32>(encode(apply_interior_fog(shade(base, n, hit, 0.0), hit)), 1.0);
    r.depth = clip.z / clip.w;
    record_hit(in.pos.xy, r.depth);
    return r;
}
