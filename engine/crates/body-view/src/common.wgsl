// shared by mesh.wgsl (anatomy) and detail.wgsl (generated tissue): frame uniform, dither, gamma, lighting.
struct Frame {
    view_proj: mat4x4<f32>,
    cam: vec4<f32>,     // camera position in render space
    right: vec4<f32>,   // camera basis (world axes), for camera-relative lights
    up: vec4<f32>,
    fwd: vec4<f32>,
    params: vec4<f32>,  // x: 1 = apply gamma (surface is not sRGB), y: time (s)
    bg: vec4<f32>,
    tint: array<vec4<f32>, 21>,   // skin colour (linear) + gloss per body site for the chosen tone
    hair: vec4<f32>,              // hair colour (linear) of the chosen style: generated shafts
    epi: vec4<f32>,               // skin colour (linear) at the focus: epidermal cells, melanocytes
    focus: vec4<f32>,             // focus in body space (m), w = d (m per render unit): body = focus + render * d
    sss: vec4<f32>,               // diffuse mean free path of light in the skin, r g b (mm), measured (appearance.json)
    surf: array<vec4<f32>, 21>,   // per site: furrow network spacing (mm), furrow depth (um), Beckmann roughness m, -
    zone: array<vec4<f32>, 12>,   // face colour zones: centre (body space, m), radius (m; 0 = unused)
    zlab: array<vec4<f32>, 12>,   // their CIELAB offsets dL, da, db
    fog: vec4<f32>,               // organ interior fog: linear RGB + rate k (1 / render_units); w == 0 off
    // heart beat (heart.rs): 0 apex xyz, length L (m); 1 long axis u (apex -> base), atrial height (L); 2 unit direction
    // to the right ventricle, left/right blend width (m); 3 base descent left, right (m), ventricle radial shortening,
    // apex twist (rad); 4 left atrium centre, atrial radial swelling; 5 right atrium centre, base twist (rad);
    // 6 gate centre, gate radius (m; 0 = still)
    heart: array<vec4<f32>, 7>,
    // the body seated on the exercise bike (body_core::pose::BodyPose::gpu_rows; pose_vertex below); row 55 w = 1 posed
    pose: array<vec4<f32>, 94>,
    muscles: array<vec4<f32>, 64>,
    transport: array<vec4<f32>, 6>,
    sarc: array<vec4<f32>, 5>,
    breath: array<vec4<f32>, 2>, // lung bounds and inspired volume / 2 L
    wardrobe: vec4<f32>, // coverage, female cut, diagram palette, active optical ageing
    areola: vec4<f32>,   // tone-dependent RGB and male_ref flag
    age_skin: vec4<f32>,   // general, forehead, periorbital, nasolabial
    age_finish: vec4<f32>, // dermal thinning, lentigines, grey, density
};
@group(0) @binding(0) var<uniform> fr: Frame;

// ---- the body seated on the exercise bike (docs/MOTION.md step 3): port of body_core::pose (master: tools/motion/pose.py).
// fr.pose rows: 0..36 twelve segment transforms in the trunk frame (3 rows each: R row i | t_i; 0 trunk = identity,
// 1/2 thigh l/r, 3/4 shank, 5/6 foot, 7/8 upper arm, 9/10 forearm, 11 crank); 36..39 the bike (world -> trunk frame);
// 39..53 per side l then r: hip, knee, ankle, shoulder, elbow, wrist, finger tip; 53..56 the blend rule; 55.w = 1 posed.
// Pose modes (instance): 0 not posed (trunk), 1..11 rigid with that segment, 12 blended across joints, 13 bike.
// Pattern coordinates are measured on the undeformed atlas, in metres.
// The garment shares every skin triangle including its LOD dithering,
// deformation and cutaway. No depth-biased second shell or pick surface.
// Signed pattern distances in metres. The instance bind pose also drives
// the hair root test, so the cut lines never slide during articulation.
fn garment(p: vec3<f32>) -> vec4<f32> {
    let female = fr.wardrobe.y > 0.5;
    let x = abs(p.x + select(0.003, 0.006, female));
    let y = p.y;
    let z = p.z + select(0.0, 0.062, female);
    let front = smoothstep(-0.075, 0.085, z);
    let side = smoothstep(0.025, 0.172, x);
    let waist = select(1.026, 0.953, female) + 0.008*side - 0.009*front - y;
    // Follow the lower thigh midline, which sits 2 mm to the right of
    // the female waist axis. Both arcs meet with a horizontal tangent.
    let medial = abs(p.x+.008);
    let hem = .681-.006*smoothstep(.021,.065,medial)
              + mix(.098,.152,front)*smoothstep(.062,.192,medial);
    let trunks = .783+(1.-front)*.010+mix(.051,.109,front)*smoothstep(.068,.192,x);
    let leg = select(trunks,hem,female);
    let brief = min(min(waist,y-leg),0.228-x);
    let under = y-1.092-0.005*side;
    let back = 1.-smoothstep(-0.084,-0.012,z);
    let neck = mix(1.273,1.317,back) + 0.046*smoothstep(0.,0.090,x)
               + 0.130*smoothstep(0.065,0.098,x);
    let frontWidth = 0.166-0.040*smoothstep(1.202,1.349,y);
    // The yoke narrows between the scapulae and divides into two straps.
    let rearWidth = 0.166-0.132*smoothstep(1.135,1.250,y)
                    + 0.092*smoothstep(1.244,1.371,y);
    let arm = mix(frontWidth,rearWidth,back)-x;
    let top = select(-1.,min(min(under,neck-y),min(arm,1.445-y)),female);
    let belt = select(waist,under,top>brief);
    let flank = x - select(0.146,0.139,female) + 0.039*smoothstep(0.02,0.107,waist)
                - 0.051*smoothstep(0.112,0.221,waist);
    let inset = x - mix(0.128,0.135,back) + 0.044*smoothstep(0.025,0.105,under)
                - 0.048*smoothstep(0.116,0.214,under);
    return vec4<f32>(max(brief,top),belt,select(flank,inset,top>brief),front);
}

// Local chart on male_ref, in metres. The midpoint of the anterior rib 4/5
// gap at the two clavicular lines is ~1.363 m. Positions and tangent frames
// are surface fits. Pigmentation, radii and relief are illustrative.
fn chestLocal(p: vec3f) -> vec2f {
    let left = p.x > .0025;
    let origin = select(vec3f(-.100,1.363,.1344),vec3f(.105,1.363,.1335),left);
    let normal = normalize(select(vec3f(-.182,.278,.943),vec3f(.209,.260,.943),left));
    let d = p-origin;
    if (abs(dot(d,normal))>.012) { return vec2f(.1); }
    let u = normalize(vec3f(normal.z,0.,-normal.x));
    return vec2f(dot(d,u),dot(d,cross(normal,u)));
}

fn chestRadius(uv: vec2f) -> f32 {
    return length(uv/vec2f(.0116,.0102));
}

fn pose_on() -> bool {
    return fr.pose[55].w > 0.5;
}
fn pose_xf(k: u32, p: vec3<f32>) -> vec3<f32> {
    let a = fr.pose[3u * k];
    let b = fr.pose[3u * k + 1u];
    let c = fr.pose[3u * k + 2u];
    return vec3<f32>(dot(a.xyz, p) + a.w, dot(b.xyz, p) + b.w, dot(c.xyz, p) + c.w);
}
fn pose_rot(k: u32, n: vec3<f32>) -> vec3<f32> {
    return vec3<f32>(dot(fr.pose[3u * k].xyz, n), dot(fr.pose[3u * k + 1u].xyz, n), dot(fr.pose[3u * k + 2u].xyz, n));
}
fn pose_sstep(e0: f32, e1: f32, x: f32) -> f32 {
    let t = clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}
fn pose_dseg(p: vec3<f32>, a: vec3<f32>, b: vec3<f32>) -> f32 {
    let ab = b - a;
    let t = clamp(dot(p - a, ab) / dot(ab, ab), 0.0, 1.0);
    return length(p - (a + t * ab));
}
// The grip (body_core::pose::BodyPose::hand, tools/motion/pose.py Pose.hand): side s's forearm-segment rest point x and
// normal n with the fingers curled round the bar and the forearm pronation twist. Rows (pose.rs gpu_rows): joints
// 39 + 7 s + (hip, knee, ankle, shoulder, elbow, wrist, tip); their w = palm normal xyz, twist from, twist (rad), curl
// radius (0 = no grip), curl max (rad); row 57 + s = knuckles, twist to.
struct Gripped {
    p: vec3<f32>,
    n: vec3<f32>,
}
// Shared material displacement in the atlas frame. The same field moves
// skin and internal anatomy. Its gain reaches zero before cellular detail.
fn breath_disp(p: vec3<f32>) -> vec3<f32> {
    let gain = fr.breath[1].x;
    if (gain <= 0.0 || abs(p.x) >= 0.265) { return vec3<f32>(0.0); }
    let b = fr.breath[0];
    let h = (p.y-b.x)/(b.y-b.x);
    if (h <= -0.82 || h >= 1.22) { return vec3<f32>(0.0); }
    let z = (p.z-b.z)/(b.w-b.z);
    let span = 1.-smoothstep(0.145,0.265,abs(p.x));
    let cage = span*smoothstep(-0.65,0.08,h)*(1.-smoothstep(0.65,1.22,h));
    let ventral = smoothstep(-0.12,1.1,z);
    let piston = span*smoothstep(-0.82,-0.18,h)*(1.-smoothstep(0.13,0.98,h))
        *(1.-smoothstep(0.10,0.185,abs(p.x)))*smoothstep(-0.20,0.12,z)*(1.-smoothstep(0.85,1.37,z));
    return gain*vec3<f32>(0.14*p.x*cage,0.010*cage*ventral-0.052*piston,0.026*cage*ventral);
}

fn pose_turn(v: vec3<f32>, k: vec3<f32>, a: f32) -> vec3<f32> {
    let c = cos(a);
    return v * c + cross(k, v) * sin(a) + k * (dot(v, k) * (1.0 - c));
}
fn pose_hand(s: u32, x: vec3<f32>, n: vec3<f32>) -> Gripped {
    var o: Gripped;
    o.p = x;
    o.n = n;
    let b = 39u + 7u * s;
    let rho = fr.pose[b + 5u].w;
    if (rho <= 0.0) {
        return o;
    }
    let np = vec3<f32>(fr.pose[b].w, fr.pose[b + 1u].w, fr.pose[b + 2u].w);
    let g = fr.pose[57u + s].xyz;
    let f = fr.pose[b + 6u].xyz - g;
    let nh = normalize(f - dot(f, np) * np);
    let thmax = fr.pose[b + 6u].w;
    let d = x - g;
    var t = dot(d, nh);
    var h = dot(d, np);
    let wrist = fr.pose[60u+s];
    if (wrist.w > 0.5) {
        let slope = 0.28*max(0.,t);
        h -= slope;
        let back = clamp(1.65*(h-0.012),0.,0.040)*pose_sstep(-0.090,0.,t);
        o.p -= slope*np + back*nh;
        t -= back;
    }
    let kk = cross(nh, np);
    let hw = fr.pose[56].y + f32(s) * (fr.pose[56].z - fr.pose[56].y);
    let slab = select(fr.pose[59].xy, fr.pose[59].zw, s == 1u);
    let bw = pose_sstep(slab.y, slab.x, abs(h)) * pose_sstep(hw + fr.pose[56].w, hw, abs(dot(d, kk)));
    if (t > 0.0 && bw > 0.0) {
        let th = clamp(t / rho, 0.0, thmax);
        let ex = max(t - thmax * rho, 0.0);
        let c = cos(th);
        let sn = sin(th);
        let bent = o.p - t * nh - h * np + rho * np + (rho - h) * (sn * nh - c * np) + ex * (c * nh + sn * np);
        o.p += bw * (bent - o.p);
        o.n = pose_turn(n, kk, bw * th);
    }
    let e = fr.pose[b + 4u].xyz;
    let fl = length(fr.pose[b + 5u].xyz - e);
    let fa = (fr.pose[b + 5u].xyz - e) / fl;
    let tau = dot(o.p - e, fa) / fl;
    let ang = fr.pose[b + 4u].w * pose_sstep(fr.pose[b + 3u].w, fr.pose[57u + s].w, tau);
    o.p = e + pose_turn(o.p - e, fa, ang);
    o.n = pose_turn(o.n, fa, ang);
    let size = length(wrist.xyz);
    if (size > 1e-10) {
        let pivot = fr.pose[b + 5u].xyz;
        let angle = size*pose_sstep(-0.045,0.045,dot(o.p-pivot,fa));
        o.p = pivot + pose_turn(o.p-pivot,wrist.xyz/size,angle);
        o.n = pose_turn(o.n,wrist.xyz/size,angle);
    }
    return o;
}

// blend weights of a rest point (body space, m) over the 12 segments (index 0 = trunk)
fn pose_weights(v: vec3<f32>) -> array<f32, 12> {
    var w: array<f32, 12>;
    let r0 = fr.pose[53];   // hip band, knee band, ankle band, leg gate
    let r1 = fr.pose[54];   // gate soft, midline soft, arm gate, arm gate soft
    let r2 = fr.pose[55];   // shoulder band, shoulder offset, elbow band
    for (var s = 0u; s < 2u; s++) {
        let sg = select(-1.0, 1.0, s == 0u);

        let base = 39u + 7u * s;
        let hc = fr.pose[base].xyz;
        let kc = fr.pose[base + 1u].xyz;
        let ac = fr.pose[base + 2u].xyz;
        let band = r1.y + select(0.0,0.05*pose_sstep(kc.y,hc.y-0.075,v.y),fr.pose[92].w > 0.5);
        let side = pose_sstep(-band, band, v.x * sg);
        let nh = normalize(kc - hc);
        let nk = normalize(ac - kc);
        let w1 = pose_sstep(-r0.x, r0.x, dot(v - hc, nh));
        let w2 = min(pose_sstep(-r0.y, r0.y, dot(v - kc, nk)), w1);
        let w3 = min(pose_sstep(-r0.z, r0.z, dot(v - ac, nk)), w2);
        let dax = min(pose_dseg(v, hc, kc), pose_dseg(v, kc, ac));
        var near = pose_sstep(r0.w + r1.x, r0.w - r1.x, dax);
        if (v.y < kc.y) {
            near = 1.0;
        }
        let g = side * near;
        w[1u + s] = (w1 - w2) * g;
        w[3u + s] = (w2 - w3) * g;
        w[5u + s] = w3 * g;
        let sc = fr.pose[base + 3u].xyz;
        let ec = fr.pose[base + 4u].xyz;
        let wc = fr.pose[base + 5u].xyz;
        let tc = fr.pose[base + 6u].xyz;
        let nu = normalize(ec - sc);
        let nf = normalize(wc - ec);
        let wu = pose_sstep(-r2.x, r2.x, dot(v - sc, nu) - r2.y);
        let wf = min(pose_sstep(-r2.z, r2.z, dot(v - ec, nf)), wu);
        let da = min(pose_dseg(v, sc, ec), pose_dseg(v, ec, wc));
        let dh = pose_dseg(v, wc, tc);
        let hg = fr.pose[56].x;   // the hand's own gate (wrist - finger tip)
        var ga = side * max(pose_sstep(r1.z + r1.w, r1.z - r1.w, da), pose_sstep(hg + r1.w, hg - r1.w, dh));
        let along = clamp((sc.y-v.y)/(sc.y-ec.y),0.,1.);
        let outward = abs(ec.x-sc.x)*along;
        let lateral = sg*(v.x-sc.x);
        var upper = pose_sstep(ec.y-0.130,ec.y+0.012,v.y);
        var across = pose_sstep(-0.138,0.167,lateral-0.10*outward);
        if (fr.pose[92].w > 0.5) {
            let abd = fr.pose[93][2u+s];
            let fold = abd*pose_sstep(0.025,0.110,sc.y-v.y);
            upper = max(abd,fr.pose[93][s])*pose_sstep(ec.y-0.103,ec.y+0.017,v.y);
            let margin = max(abs(sc.x)-0.167,0.)*pose_sstep(0.119,0.260,sc.y-v.y);
            across = mix(pose_sstep(-0.048,0.040,lateral),pose_sstep(0.152,0.221,sg*v.x-margin),fold);
        }
        ga = mix(ga,side*across,upper);
        let free = 1.0 - wu*ga;
        w[1u+s] *= free;
        w[3u+s] *= free;
        w[5u+s] *= free;
        w[7u + s] = (wu - wf) * ga;
        w[9u + s] = wf * ga;
    }
    var limb = 0.0;
    for (var k = 1u; k < 12u; k++) {
        limb += w[k];
    }
    if (limb > 1.0) {
        for (var k = 1u; k < 12u; k++) {
            w[k] = w[k] / limb;
        }
        limb = 1.0;
    }
    w[0] = 1.0 - limb;
    return w;
}
struct Posed {
    p: vec3<f32>,
    n: vec3<f32>,
};
// Interactive deformation. Normalise the blended dual quaternion once,
 // retaining the site code stored in the length of the normal.
fn art_rotate(q: vec4<f32>, p: vec3<f32>) -> vec3<f32> {
    return p + 2.0*cross(q.xyz, cross(q.xyz,p) + q.w*p);
}
// Value and derivative of a smooth shoulder support envelope.
fn axillary_span(x: f32, edges: vec4<f32>) -> vec2<f32> {
    let t = clamp((vec2<f32>(x)-edges.xz)/(edges.yw-edges.xz),vec2<f32>(0.),vec2<f32>(1.));
    let s = t*t*(vec2<f32>(3.)-2.*t);
    let ds = 6.*t*(vec2<f32>(1.)-t)/(edges.yw-edges.xz);
    return vec2<f32>(s.x*(1.-s.y),ds.x*(1.-s.y)-s.x*ds.y);
}
fn art_vertex(x: vec3<f32>, n: vec3<f32>, mode: u32) -> Posed {
    if (mode <= 8u || mode == 11u) {
        return Posed(pose_xf(mode,x),pose_rot(mode,n));
    }
    var w: array<f32,16>;
    if (mode == 12u) {
        var base = pose_weights(x);
        for (var i=0u; i<12u; i++) { w[i]=base[i]; }
        let neck = fr.pose[92];
        w[11] = w[0]*pose_sstep(neck.x-0.012,neck.y-0.021,x.y+0.28*max(0.0,x.z-neck.z));
        w[0] -= w[11];
    } else {
        w[mode] = 1.0;
    }
    for (var i=0u; i<2u; i++) {
        let e=fr.pose[43u+7u*i].xyz;
        let d=fr.pose[44u+7u*i].xyz-e;
        let t=dot(x-e,d)/dot(d,d);
        w[14u+i]=w[9u+i]*(1.0-pose_sstep(0.12,0.92,t));
        w[12u+i]=w[9u+i]*pose_sstep(0.91,1.09,t);
        w[9u+i]-=w[14u+i]+w[12u+i];
    }
    var q=vec4<f32>(0.0);
    var d=vec4<f32>(0.0);
    for(var i=0u; i<16u; i++) {
        if(w[i] != 0.0) {
            q+=w[i]*fr.pose[60u+2u*i];
            d+=w[i]*fr.pose[61u+2u*i];
        }
    }
    let t=2.0*(q.w*d.xyz-d.w*q.xyz+cross(q.xyz,d.xyz))/dot(q,q);
    q=normalize(q);
    var p = art_rotate(q,x)+t;
    var normal = art_rotate(q,n);
    if (mode == 12u) {
        let i = select(0u,1u,p.x<0.);
        let shoulder = fr.pose[42u+7u*i].xyz;
        let h = axillary_span(shoulder.y-p.y,vec4<f32>(0.012,0.235,0.235,0.375));
        let u = axillary_span(abs(p.x)-abs(shoulder.x),vec4<f32>(-0.021,0.055,0.056,0.193));
        let a = 0.106*fr.pose[93][2u+i];
        p.y += a*u.x*h.x;
        // Inverse-transpose for this vertical warp. Preserve packed skin site length.
        if (a*u.x*h.x > 0. && dot(normal,normal)>0.) {
            let ny = normal.y/(1.-a*u.x*h.y);
            normal = normalize(vec3<f32>(normal.x-sign(p.x)*a*u.y*h.x*ny,ny,normal.z))*length(n);
        }
    }
    return Posed(p,normal);
}
fn muscle_vertex(point: vec3<f32>, normal: vec3<f32>, code: f32) -> Posed {
    if (code < 0.5) { return Posed(point, normal); }
    let slot = 2u * (u32(code) - 1u);
    let origin = fr.muscles[slot];
    let axis = fr.muscles[slot + 1u];
    let offset = point - origin.xyz;
    let along = dot(offset, axis.xyz);
    if (along <= 0.0 || along >= origin.w) { return Posed(point, normal); }
    let tau = 6.28318530718;
    let phase = tau * along / origin.w;
    let change = 0.5 * (axis.w - 1.0);
    let axial = change * (0.5 * sin(2.0*phase) - sin(phase)) * origin.w / tau;
    let stretch = 1.0 + change * (cos(2.0*phase) - cos(phase));
    let lateral = inverseSqrt(stretch);
    let radial = offset - along * axis.xyz;
    let slope = change * tau * (sin(phase) - 2.0*sin(2.0*phase)) / origin.w;
    let projection = dot(normal, axis.xyz);
    let transverse = normal - projection * axis.xyz;
    let parallel = (projection + 0.5 * slope / stretch * dot(transverse, radial)) / stretch;
    return Posed(point + axis.xyz * axial + radial * (lateral-1.0),
                 normalize(axis.xyz * parallel + transverse / lateral) * length(normal));
}
// where the pose puts a mesh point x (body space, m) and its normal n (length kept: the skin's normal length carries
// its body sites), by the instance's pose mode
fn pose_vertex(x: vec3<f32>, n: vec3<f32>, mode: f32) -> Posed {
    var o: Posed;
    o.p = x;
    o.n = n;
    if (!pose_on() || mode < 0.5) {
        return o;
    }
    let m = u32(mode + 0.5);
    if (fr.pose[92].w > 0.5 && m <= 12u) { return art_vertex(x,n,m); }
    if (m == 13u) {
        o.p = pose_xf(12u, x);
        o.n = pose_rot(12u, n);
        return o;
    }
    if (m < 12u) {
        var g: Gripped;
        g.p = x;
        g.n = n;
        if (m == 9u || m == 10u) {
            g = pose_hand(m - 9u, x, n);
        }
        o.p = pose_xf(m, g.p);
        o.n = pose_rot(m, g.n);
        return o;
    }
    var w = pose_weights(x);
    var p = vec3<f32>(0.0);
    var q = vec3<f32>(0.0);
    for (var k = 0u; k < 12u; k++) {
        if (w[k] > 0.0) {
            if (k == 9u || k == 10u) {
                let g = pose_hand(k - 9u, x, n);
                p += w[k] * pose_xf(k, g.p);
                q += w[k] * pose_rot(k, g.n);
            } else {
                p += w[k] * pose_xf(k, x);
                q += w[k] * pose_rot(k, n);
            }
        }
    }
    o.p = p;
    o.n = q * (length(n) / max(length(q), 1e-12));
    return o;
}

// Heart beat: displacement (body space, m) of the point x (body space, m) of a heart mesh, or (gated) of a vessel / flow
// streak, which follows only near the heart. Display rule driven by the L1 model's chamber volumes (heart_pack.py).
fn heart_disp(x: vec3<f32>, gated: bool) -> vec3<f32> {
    let gc = fr.heart[6];
    if (gc.w <= 0.0) {
        return vec3<f32>(0.0);
    }
    var g = 1.0;
    if (gated) {
        g = 1.0 - smoothstep(gc.w, gc.w + 0.025, length(x - gc.xyz));
        if (g <= 0.0) {
            return vec3<f32>(0.0);
        }
    }
    let a = fr.heart[0].xyz;
    let len = fr.heart[0].w;
    let u = fr.heart[1].xyz;
    let ha = max(fr.heart[1].w, 0.05);
    let m = fr.heart[3];
    let q = x - a;
    let s = dot(q, u) / len;
    let rv = q - dot(q, u) * u;
    // base descent: left / right by the side of the septum, growing from the apex (still) to the base, and the atria
    // above pulled along less and less up to their roofs (held by the veins)
    let side = smoothstep(-fr.heart[2].w, fr.heart[2].w, dot(rv, fr.heart[2].xyz));
    let dsc = mix(m.x, m.y, side);
    var gl = clamp(s, 0.0, 1.0);
    if (s > 1.0) {
        gl = max(0.0, 1.0 - (s - 1.0) / ha);
    }
    var d = -u * dsc * gl;
    // ventricles: radial shortening and twist (apex and base turn opposite ways), none above the valve plane
    let wv = 1.0 - smoothstep(0.9, 1.05, s);
    d -= rv * m.z * wv;
    let ang = mix(m.w, fr.heart[5].w, clamp(s, 0.0, 1.0)) * wv;
    d += rv * (cos(ang) - 1.0) + cross(u, rv) * sin(ang);
    // atria: swell / shrink about their own centres, across the long axis
    let wa = smoothstep(0.9, 1.05, s) * (1.0 - smoothstep(1.0 + 0.7 * ha, 1.0 + 1.1 * ha, s));
    if (wa > 0.0) {
        let t = smoothstep(-0.008, 0.008, length(x - fr.heart[4].xyz) - length(x - fr.heart[5].xyz));
        let c = mix(fr.heart[4].xyz, fr.heart[5].xyz, t);
        let qa = x - c;
        d += (qa - dot(qa, u) * u) * fr.heart[4].w * wa;
    }
    return d * g;
}

fn ign(p: vec2<f32>) -> f32 {
    return fract(52.9829189 * fract(dot(p, vec2<f32>(0.06711056, 0.00583715))));
}

fn encode(c: vec3<f32>) -> vec3<f32> {
    if (fr.params.x > 0.5) {
        return pow(max(c, vec3<f32>(0.0)), vec3<f32>(1.0 / 2.2));
    }
    return c;
}

// key + fill + rim, all relative to the camera so the model always reads the same way while you orbit
fn shade(base: vec3<f32>, n_in: vec3<f32>, wpos: vec3<f32>, hl: f32) -> vec3<f32> {
    let v = normalize(fr.cam.xyz - wpos);
    var n = normalize(n_in);
    if (dot(n, v) < 0.0) { n = -n; }      // open meshes: the back face is lit like a front face
    let key = normalize(-fr.fwd.xyz * 0.62 - fr.right.xyz * 0.45 + fr.up.xyz * 0.65);
    let fill = normalize(-fr.fwd.xyz * 0.55 + fr.right.xyz * 0.75 - fr.up.xyz * 0.25);
    let hemi = 0.5 + 0.5 * dot(n, fr.up.xyz);
    let amb = 0.20 + 0.16 * hemi;
    let diff = 0.74 * max(dot(n, key), 0.0) + 0.26 * max(dot(n, fill), 0.0);
    let ndv = max(dot(n, v), 0.0);
    let rim = pow(1.0 - ndv, 2.6);
    let spec = pow(max(dot(n, normalize(key + v)), 0.0), 36.0) * 0.10;
    let rimcol = mix(base, vec3<f32>(0.75, 0.88, 1.0), 0.65);
    var c = base * (amb + diff) + rimcol * rim * 0.30 + vec3<f32>(spec);
    c = c + vec3<f32>(0.10, 0.30, 0.50) * hl * (0.55 + 0.45 * sin(fr.params.y * 5.0)) + vec3<f32>(0.10, 0.10, 0.10) * hl * rim;
    return c;
}


// ---------------------------------------------------------------------------------------------------------------
// skin surface. The skin is drawn from the anatomy mesh plus rules: the furrow network of the surface (primary lines,
// spacing and depth per body site, appearance.json skin_surface), light scattered inside the skin (measured mean free
// path per colour, Weyrich et al. 2006) that blurs the furrows out of the diffuse light but not out of the specular,
// and a Beckmann specular lobe with Fresnel F0 = 0.028 (d'Eon & Luebke 2007). Everything is computed from the body-space
// position, so the pattern is fixed to the body and the same at every zoom.

fn pcg3(v_in: vec3<u32>) -> vec3<u32> {
    var v = v_in * 1664525u + vec3<u32>(1013904223u);
    v.x = v.x + v.y * v.z;
    v.y = v.y + v.z * v.x;
    v.z = v.z + v.x * v.y;
    v = v ^ (v >> vec3<u32>(16u));
    v.x = v.x + v.y * v.z;
    v.y = v.y + v.z * v.x;
    v.z = v.z + v.x * v.y;
    return v;
}

// three uniforms in [0, 1) for a lattice cell
fn rnd3(c: vec3<i32>, salt: u32) -> vec3<f32> {
    let h = pcg3(bitcast<vec3<u32>>(c) ^ vec3<u32>(salt, salt * 2654435769u, salt * 2246822507u));
    return vec3<f32>(h >> vec3<u32>(8u)) * (1.0 / 16777216.0);
}

// linear sRGB (D65) <-> CIELAB, for colour offsets measured as L* a* b*
fn lab_f(t: f32) -> f32 {
    return select(7.787037 * t + 0.137931, pow(t, 1.0 / 3.0), t > 0.008856);
}
fn lab_fi(t: f32) -> f32 {
    return select((t - 0.137931) / 7.787037, t * t * t, t > 0.206897);
}
fn lin_to_lab(c: vec3<f32>) -> vec3<f32> {
    let x = dot(c, vec3<f32>(0.4124564, 0.3575761, 0.1804375)) / 0.95047;
    let y = dot(c, vec3<f32>(0.2126729, 0.7151522, 0.0721750));
    let z = dot(c, vec3<f32>(0.0193339, 0.1191920, 0.9503041)) / 1.08883;
    let fx = lab_f(x);
    let fy = lab_f(y);
    let fz = lab_f(z);
    return vec3<f32>(116.0 * fy - 16.0, 500.0 * (fx - fy), 200.0 * (fy - fz));
}
fn lab_to_lin(l: vec3<f32>) -> vec3<f32> {
    let fy = (l.x + 16.0) / 116.0;
    let x = 0.95047 * lab_fi(fy + l.y / 500.0);
    let y = lab_fi(fy);
    let z = 1.08883 * lab_fi(fy - l.z / 200.0);
    return max(vec3<f32>(3.2404542 * x - 1.5371385 * y - 0.4985314 * z,
                         -0.9692660 * x + 1.8760108 * y + 0.0415560 * z,
                         0.0556434 * x - 0.2040259 * y + 1.0572252 * z), vec3<f32>(0.0));
}

// Colour of the face by region (appearance.json skin_surface.face_zones, placed on the subject's face landmarks): the
// summed CIELAB offsets of the zones around body point bp, each weighted (1 - (d / r)^2)^2 inside its radius
fn face_zone_lab(bp: vec3<f32>) -> vec3<f32> {
    var o = vec3<f32>(0.0);
    for (var i = 0; i < 12; i++) {
        let z = fr.zone[i];
        if (z.w > 0.0) {
            let d = bp - z.xyz;
            let q = 1.0 - dot(d, d) / (z.w * z.w);
            if (q > 0.0) {
                o = o + fr.zlab[i].xyz * (q * q);
            }
        }
    }
    return o;
}

// smooth value noise in [-1, 1]
fn vnoise(x: vec3<f32>, salt: u32) -> f32 {
    let i = vec3<i32>(floor(x));
    let f = x - floor(x);
    let u = f * f * (3.0 - 2.0 * f);
    let a = mix(mix(rnd3(i, salt).x, rnd3(i + vec3<i32>(1, 0, 0), salt).x, u.x),
                mix(rnd3(i + vec3<i32>(0, 1, 0), salt).x, rnd3(i + vec3<i32>(1, 1, 0), salt).x, u.x), u.y);
    let b = mix(mix(rnd3(i + vec3<i32>(0, 0, 1), salt).x, rnd3(i + vec3<i32>(1, 0, 1), salt).x, u.x),
                mix(rnd3(i + vec3<i32>(0, 1, 1), salt).x, rnd3(i + vec3<i32>(1, 1, 1), salt).x, u.x), u.y);
    return 2.0 * mix(a, b, u.z) - 1.0;
}

// Distance (cell units) from x to the nearest wall of a jittered Voronoi tessellation. Cut by the skin surface the walls
// are a polygon network of lines, the pattern of the primary and secondary lines of the skin surface. Two passes: the
// nearest point, then the nearest bisector. dir = the direction in which the distance grows, d = the distance,
// r = a uniform in [0, 1) for that wall (the same seen from either cell).
struct VorEdge {
    dir: vec3<f32>,
    d: f32,
    r: f32,
};
fn vor_edge(x: vec3<f32>, salt: u32) -> VorEdge {
    let ip = vec3<i32>(floor(x));
    let fp = x - floor(x);
    var mr = vec3<f32>(0.0);
    var mg = vec3<i32>(0);
    var md = 8.0;
    for (var k = -1; k <= 1; k++) {
        for (var j = -1; j <= 1; j++) {
            for (var i = -1; i <= 1; i++) {
                let g = vec3<i32>(i, j, k);
                let r = vec3<f32>(g) + 0.15 + 0.7 * rnd3(ip + g, salt) - fp;
                let dd = dot(r, r);
                if (dd < md) {
                    md = dd;
                    mr = r;
                    mg = g;
                }
            }
        }
    }
    var o: VorEdge;
    o.d = 8.0;
    o.dir = vec3<f32>(0.0, 0.0, 1.0);
    o.r = 0.5;
    for (var k = -1; k <= 1; k++) {
        for (var j = -1; j <= 1; j++) {
            for (var i = -1; i <= 1; i++) {
                let g = mg + vec3<i32>(i, j, k);
                let r = vec3<f32>(g) + 0.15 + 0.7 * rnd3(ip + g, salt) - fp;
                let dr = r - mr;
                let l2 = dot(dr, dr);
                if (l2 > 1e-5) {
                    let nd = dr * inverseSqrt(l2);
                    let e = dot(0.5 * (mr + r), nd);
                    if (e < o.d) {
                        o.d = e;
                        o.dir = -nd;
                        // symmetric key of the two cells: their sum and the absolute difference
                        let a = ip + mg;
                        let b = ip + g;
                        o.r = rnd3(a + b, salt ^ (bitcast<u32>(dot(abs(vec3<f32>(b - a)), vec3<f32>(1.0, 3.0, 9.0))) * 747796405u)).y;
                    }
                }
            }
        }
    }
    return o;
}

// How much of a surface relief of spatial frequency f (cycles per mm) is left in the diffuse light after the light has
// scattered inside the skin, per colour: the transfer of the six-Gaussian diffusion profile of skin, d'Eon & Luebke 2007
// (GPU Gems 3 ch. 14, Fig. 14-13; variances in mm^2), each Gaussian transferring exp(-2 pi^2 v f^2)
fn sss_mtf(f: f32) -> vec3<f32> {
    let k = 19.7392088 * f * f;
    let e0 = exp(-k * 0.0064);
    let e1 = exp(-k * 0.0484);
    let e2 = exp(-k * 0.187);
    let e3 = exp(-k * 0.567);
    let e4 = exp(-k * 1.99);
    let e5 = exp(-k * 7.41);
    return vec3<f32>(0.233 * e0 + 0.100 * e1 + 0.118 * e2 + 0.113 * e3 + 0.358 * e4 + 0.078 * e5,
                     0.455 * e0 + 0.336 * e1 + 0.198 * e2 + 0.007 * e3 + 0.004 * e4,
                     0.649 * e0 + 0.344 * e1 + 0.007 * e3);
}

// one octave of the furrow network: x body position (m), s lattice spacing (m), dep relief height (m) from the bottom of a
// line to the top of the plateau beside it (Omotezako et al. 2025 measure this as the crista / sulcus height), pref =
// the locally preferred line direction's normal (unit, body space). The height is split into a V line (0.15 dep,
// half-width 0.06 s) and a rounded plateau (0.85 dep, rising over 0.355 s, half the mean plateau width 0.711 s of
// this tessellation). Lines are not all alike: each wall gets a depth factor from its orientation (walls across pref
// run deep and join into the long primary lines) and a random part, normalised to a mean of 1. Returns the height
// gradients (not yet projected on the surface) and how deep in a line x lies (0..1). The mean squared slope of one
// octave is then about (1.6, 7.4) (dep / s)^2 for (line, plateau) (relief_slope_var, tmp/lead/relief_slope.py), which
// the roughness accounts for. For the cheek (24.5 um on 0.365 mm) that is 0.040, inside the 0.067 (m 0.259) Weyrich
// et al. measured for the whole face; the narrow V of the first version (0.65 dep in 0.22 s) gave 0.075, more slope than
// the measured total, and drew the face as crocodile leather (06 Dec).
struct Furrow {
    groove: vec3<f32>,
    dome: vec3<f32>,
    depth: f32,
};
fn furrow(x: vec3<f32>, s: f32, dep: f32, pref: vec3<f32>, salt: u32) -> Furrow {
    let v = vor_edge(x / s, salt);
    let e = v.d * s;                         // metres to the line
    let wd = 0.06 * s;                       // half-width of the line (44 um on the cheek)
    let t = min(e / wd, 1.0);
    let c = dot(v.dir, pref);
    let f = (0.3 + 0.7 * c * c) * (0.6 + 0.8 * v.r) / 0.65;
    var o: Furrow;
    // V-shaped line with a rounded bottom: h = -0.15 dep f (1 - t)^2
    o.groove = v.dir * (0.3 * dep * f / wd * (1.0 - t));
    o.depth = min(f, 1.5) / 1.5 * (1.0 - t) * (1.0 - t);
    // plateau (the crista, measured as a hill 24.5 um high and 260 um wide on the cheek): h = 0.85 dep (1 - (1 - u)^2)
    let pr = 0.355 * s;
    let u = min(e / pr, 1.0);
    o.dome = v.dir * (1.7 * dep / pr * (1.0 - u));
    return o;
}
// mean squared slope of one octave (line part, plateau part); see furrow
fn relief_slope_var(s: f32, dep: f32) -> vec2<f32> {
    let r = dep / s;
    return vec2<f32>(1.6 * r * r, 7.4 * r * r);
}

// Beckmann specular of the Kelemen / Szirmay-Kalos form used for skin (d'Eon & Luebke 2007), Schlick Fresnel F0 = 0.028
fn skin_spec(n: vec3<f32>, l: vec3<f32>, v: vec3<f32>, m: f32) -> f32 {
    let ndl = dot(n, l);
    if (ndl <= 0.0) {
        return 0.0;
    }
    let h = l + v;
    let hn = normalize(h);
    let ndh = max(dot(n, hn), 1e-3);
    let c2 = ndh * ndh;
    let m2 = m * m;
    let ph = exp(-(1.0 - c2) / (c2 * m2)) / (m2 * c2 * c2);
    let b = 1.0 - max(dot(hn, v), 0.0);
    let b2 = b * b;
    let fres = 0.028 + 0.972 * b2 * b2 * b;
    return ndl * ph * fres / max(dot(h, h), 0.05);
}

// soft skin. base = linear skin colour of the site (tone x site tint), gloss = specular scale of the site,
// sf = site surface (spacing mm, depth um, roughness m). wpos is render space. dv = skin_derivs(wpos, n) taken by the
// fragment entry point in uniform control flow: body position (m), metres per pixel, mesh curvature (1/m).
struct SkinD {
    bp: vec3<f32>,
    px: f32,
    curv: f32,
};
fn skin_derivs(wpos: vec3<f32>, n: vec3<f32>) -> SkinD {
    var o: SkinD;
    o.bp = fr.focus.xyz + wpos * fr.focus.w;
    o.px = max(length(fwidth(o.bp)), 1e-9);
    o.curv = clamp(length(fwidth(n)) / o.px, 0.0, 2000.0);
    return o;
}
fn skin_shade(base_in: vec3<f32>, n_in: vec3<f32>, wpos: vec3<f32>, hl: f32, gloss: f32, sf: vec4<f32>, dv: SkinD) -> vec3<f32> {
    let v = normalize(fr.cam.xyz - wpos);
    var n = normalize(n_in);
    if (dot(n, v) < 0.0) { n = -n; }
    let bp = dv.bp;
    let px = dv.px;
    // pigment (melanin) and blood (haemoglobin) are not even over the face: two slow mottles a few mm to cm across
    let m1 = 0.6 * vnoise(bp * 70.0, 11u) + 0.4 * vnoise(bp * 260.0, 12u);
    let m2 = 0.6 * vnoise(bp * 110.0, 13u) + 0.4 * vnoise(bp * 380.0, 14u);
    var base = base_in * (1.0 + 0.05 * m1);
    base = base * vec3<f32>(1.0 + 0.04 * m2, 1.0 - 0.02 * m2, 1.0 - 0.01 * m2);
    let zl = .21*face_zone_lab(bp);
    if (dot(zl, zl) > 1e-4) {
        base = lab_to_lin(lin_to_lab(base) + zl);
    }

    // furrows: primary lines (site spacing and height) and secondary lines (a third of the spacing, a fifth of the
    // height). The measured roughness m of the site (Weyrich et al. 2006, fitted to whole-face photographs) already holds
    // the slopes of this relief; where the relief is drawn, its share of the slope variance comes off the roughness, so
    // the surface is equally glossy from far away and close up and the highlight breaks up on the drawn relief instead
    var g_spec = vec3<f32>(0.0);
    var g_r = vec3<f32>(0.0);
    var g_g = vec3<f32>(0.0);
    var g_b = vec3<f32>(0.0);
    var cav = 0.0;
    var rv = sf.z * sf.z;
    let s1 = sf.x * 1e-3;
    let d1 = sf.y * 1e-6;
    if (s1 > 0.0 && d1 > 0.0) {
        // preferred line direction: a slowly turning field (about 1 cm), so the deep lines run roughly parallel over a
        // patch, as the primary lines do (their true course, along the skin tension lines, is not modelled yet)
        let pref = normalize(vec3<f32>(vnoise(bp * 90.0, 41u), vnoise(bp * 90.0, 43u), vnoise(bp * 90.0, 47u)) + vec3<f32>(1e-3));
        for (var o = 0; o < 2; o++) {
            let s = select(s1 / 3.1, s1, o == 0);
            let dep = select(d1 * 0.2, d1, o == 0);
            // a shape narrower than about two pixels cannot be drawn: it fades and stays in the roughness instead
            let vis_g = smoothstep(0.8, 2.5, 0.09 * s / px);
            let vis_d = smoothstep(0.8, 2.5, 0.71 * s / px);
            let sv = relief_slope_var(s, dep);
            rv = rv - vis_g * sv.x - vis_d * sv.y;
            if (vis_d > 0.0) {
                let f = furrow(bp, s, dep, pref, select(31u, 37u, o == 0));
                let mg = sss_mtf(0.25e-3 / (0.06 * s));    // the line: frequency ~ 1 / (4 half-widths), cycles per mm
                let md = sss_mtf(1e-3 / s);                // the plateau: frequency ~ 1 / spacing
                g_spec = g_spec + vis_g * f.groove + vis_d * f.dome;
                g_r = g_r + vis_g * mg.x * f.groove + vis_d * md.x * f.dome;
                g_g = g_g + vis_g * mg.y * f.groove + vis_d * md.y * f.dome;
                g_b = g_b + vis_g * mg.z * f.groove + vis_d * md.z * f.dome;
                cav = max(cav, vis_g * f.depth * select(0.5, 1.0, o == 0));
            }
        }
    }
    // the stratum corneum keeps a fine roughness of its own (scales, 2 um relief on 40 um, Omotezako et al. 2025)
    let rough = sqrt(max(rv, 0.12 * 0.12));
    // height gradient -> normal: n' = n - (g - n (n . g))
    let ns = normalize(n - (g_spec - n * dot(n, g_spec)));
    let nr = normalize(n - (g_r - n * dot(n, g_r)));
    let ng = normalize(n - (g_g - n * dot(n, g_g)));
    let nb = normalize(n - (g_b - n * dot(n, g_b)));

    let key = normalize(-fr.fwd.xyz * 0.62 - fr.right.xyz * 0.45 + fr.up.xyz * 0.65);
    let fill = normalize(-fr.fwd.xyz * 0.55 + fr.right.xyz * 0.75 - fr.up.xyz * 0.25);
    let hemi = 0.5 + 0.5 * dot(n, fr.up.xyz);
    let amb = 0.22 + 0.16 * hemi;
    // light wraps further round a curved surface in the colours that travel further in the skin (red > green > blue):
    // wrap = 0.30 + 2 l_d / R from the mesh curvature 1/R (scattering softens a terminator over about l_d)
    let curv = dv.curv;
    let wrap = vec3<f32>(0.30) + clamp(2.0e-3 * fr.sss.xyz * curv, vec3<f32>(0.0), vec3<f32>(0.5));
    let ndk = vec3<f32>(dot(nr, key), dot(ng, key), dot(nb, key));
    let ndf = vec3<f32>(dot(nr, fill), dot(ng, fill), dot(nb, fill));
    let wk = max((ndk + wrap) / (1.0 + wrap), vec3<f32>(0.0));
    let wf = max((ndf + wrap) / (1.0 + wrap), vec3<f32>(0.0));
    let diff = 0.70 * wk * wk + 0.24 * wf;
    // skin turned away from the key light is still lit from inside by scattered light, so its shadow stays warm; without
    // this the shadow side read grey-green next to the warm terminator (the bare back of the male head, 05 Dec)
    let ndk0 = dot(n, key);
    let deep = 1.0 - smoothstep(-0.35, 0.05, ndk0);
    let sss = vec3<f32>(0.30, 0.10, 0.05) * deep * 0.25;
    // light reaching the bottom of a furrow is partly shadowed by its walls
    let occ = 1.0 - 0.12 * cav;
    let ndv = max(dot(ns, v), 0.0);
    let rim = pow(1.0 - max(dot(n, v), 0.0), 3.0);
    // Torrance-Sparrow lobe of Weyrich et al. 2006 (eq. 12): rho_s / pi D G F / (n.l n.v), in the Kelemen form
    // G / (n.l n.v) ~ 4 / |l + v|^2. Light: the diffuse terms above are albedo x E / pi with E / pi = 0.70 (key) and
    // 0.24 (fill), so the lobe is rho_s x 4 x E / pi x skin_spec. rho_s = 0.234 (cheeks) x gloss (rho_s of the site
    // relative to the cheeks, appearance.rs)
    // The lights are not points: the key is taken as a soft box about 0.6 m across at 1.5 m (half-angle 0.2 rad), the
    // fill as twice that. A source of half-angle a spreads the half vector by about a / 2, added to the slopes in
    // quadrature (illustrative studio set-up; the measured m of Weyrich et al. was fitted with their own small sources)
    let rough_k = sqrt(rough * rough + 0.1 * 0.1);
    let rough_f = sqrt(rough * rough + 0.2 * 0.2);
    let spec = 0.234 * gloss * (2.80 * skin_spec(ns, key, v, rough_k) + 0.96 * skin_spec(ns, fill, v, rough_f)) * (1.0 - 0.3 * cav);
    let sheen = mix(base, vec3<f32>(0.80, 0.86, 0.95), 0.55);
    // skin under a shown hair style carries gloss below 0.45 (body.rs: scalp_hair / beard_shadow); its grazing sheen fades
    // out there, so a hair-covered crown does not light up grey at the silhouette. Every bare skin site has gloss >= 0.6
    let sheen_k = smoothstep(0.0, 0.45, gloss);
    var c = base * (amb + diff) * occ + base * sss + sheen * rim * 0.10 * sheen_k + vec3<f32>(min(spec, 1.5));
    c = c + vec3<f32>(0.10, 0.30, 0.50) * hl * (0.55 + 0.45 * sin(fr.params.y * 5.0)) + vec3<f32>(0.10, 0.10, 0.10) * hl * rim;
    return c;
}
