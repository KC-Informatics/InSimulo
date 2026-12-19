// blood-flow layer (flow.rs): scan vessel centrelines as camera-facing ribbons, one instance per segment. Streaks move along
// each vessel by the distance the simulated blood has travelled (per-edge table over one beat, flow_pack.py), so they surge in
// systole and slow or stop in diastole; their brightness follows the instant speed.
struct FlowU {
    org: vec4<f32>,   // xyz = focus (body frame m), w = 1 / d: render space = (p - focus) / d
    p: vec4<f32>,     // x = world m per pixel per m of distance, y = minimum width (px), z = opacity, w = width x radius
    t: vec4<f32>,     // x = beat phase 0..1, y = unused, z = samples per beat, w = 1 if x-ray
    b: vec4<f32>,     // x = beat length now (s; 60 / heart rate in scenario playback), y = the file's rest beat (s)
};
@group(1) @binding(0) var<uniform> fu: FlowU;
@group(1) @binding(1) var<storage, read> edges: array<u32>;   // 16 words per edge (flow_pack.py)
@group(1) @binding(2) var<storage, read> disp: array<f32>;    // (samples + 1) per edge: distance moved since beat start (m)
@group(1) @binding(3) var<storage, read> pts: array<f32>;     // x y z r s per point
@group(1) @binding(4) var<storage, read> segs: array<u32>;    // per segment: first point, edge
// per edge: x = streak offset banked at the start of this beat (spacings, mod 1), y = flow multiplier this beat (flow.rs)
@group(1) @binding(5) var<storage, read> eph: array<f32>;

// The compute and draw layouts bind the same transformed buffer with
// different access. Shared ribbon endpoints must use the same pose.
@group(1) @binding(6) var<storage, read> transformed: array<vec4<f32>>;
@group(1) @binding(7) var<storage, read_write> projected: array<vec4<f32>>;

struct FOut {
    @builtin(position) pos: vec4<f32>,
    @location(0) col: vec3<f32>,
    @location(1) alpha: f32,
    @location(2) s: f32,
    @location(3) side: f32,
    // x = streak offset (in spacings), y = spacing (m), z = glow 0..1, w = direction along the point order (+1, -1, 0 = still)
    @location(4) @interpolate(flat) q: vec4<f32>,
    // round end caps: x = distance along the segment from its first point (render units), flat y = segment length seen
    // from the camera, z / w = cap radius at the first / last point (0 = no cap: the edge continues there)
    @location(5) along: f32,
    @location(6) @interpolate(flat) cap: vec3<f32>,
};

@compute @workgroup_size(64)
fn project_flow(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = id.x;
    if (i >= arrayLength(&projected)) { return; }
    var b = vec3<f32>(pts[5u * i], pts[5u * i + 1u], pts[5u * i + 2u]);
    let chest = breath_disp(b);
    if (pose_on()) {
        b = pose_vertex(b, vec3<f32>(0.0, 1.0, 0.0), 12.0).p;   // seated on the bike: limb vessels follow the limbs
    }
    let p = (b + chest + heart_disp(b, true) - fu.org.xyz) * fu.org.w;
    // Reuse the spare fourth component as a conservative clip mask. A
    // ribbon can extend by one half-width sideways AND one at an end.
    // Work in homogeneous coordinates so near-camera crossings stay valid.
    var mask = 0u;
    if (fu.b.z > 0.) {
        let h = fr.view_proj * vec4f(p, 1.);
        let w = max(pts[5u*i+3u]*fu.p.w*fu.org.w, .5*fu.p.y*fu.p.x*length(p-fr.cam.xyz));
        let sx = length((fr.view_proj * vec4f(fr.right.xyz,0.)).xy);
        let sy = length((fr.view_proj * vec4f(fr.up.xyz,0.)).xy);
        let guard = h.w + 2.01*w*(1. + max(sx,sy)) + 1e-5;
        mask = select(0u,1u,h.x < -guard) | select(0u,2u,h.x > guard)
             | select(0u,4u,h.y < -guard) | select(0u,8u,h.y > guard);
    }
    projected[i] = vec4<f32>(p, f32(mask));
}

fn fpt(i: u32) -> vec3<f32> {
    return transformed[i].xyz;
}

// ribbon half width (render units) at point i, `dist` from the camera: the vessel radius times the width setting, but a
// stub (skeleton spur a few mm long carrying a wide radius) is never wider than it is long; at least the minimum pixels
fn hw(i: u32, elen: f32, dist: f32) -> f32 {
    let radius = min(pts[5u * i + 3u] * fu.p.w, 0.5 * elen) * fu.org.w;
    return max(radius, 0.5 * fu.p.y * fu.p.x * dist);
}

@vertex
fn vs(@builtin(vertex_index) vid: u32, @builtin(instance_index) iid: u32) -> FOut {
    // Four corners in strip order. The second triangle reverses winding
    // automatically, producing (0,1,2), (2,1,3) without duplicate work.
    let c = vid;
    let p0 = segs[2u * iid];
    // Only skip if both enlarged endpoints miss the same plane. The
    // adjacent points remain available to the next segment's mitre.
    if ((u32(transformed[p0].w) & u32(transformed[p0+1u].w)) != 0u) {
        var out: FOut;
        out.pos=vec4f(2.,2.,2.,1.);
        return out;
    }
    let ei = segs[2u * iid + 1u];
    let kind = edges[ei * 16u + 2u];
    let flags = edges[ei * 16u + 3u];
    let spacing = bitcast<f32>(edges[ei * 16u + 8u]);
    let end = c >> 1u;
    let side = f32(c & 1u) * 2.0 - 1.0;
    let pi = p0 + end;
    let a = fpt(p0);
    let b = fpt(p0 + 1u);
    var pe = select(a, b, end == 1u);
    let r = pts[5u * pi + 3u];
    let s = pts[5u * pi + 4u];
    // tangent at this vertex from its neighbouring points along the edge (a mitred join): the two segments meeting at a
    // point get the same side vector there, so a wide vessel bends as one ribbon instead of splaying into a fan of quads
    let first = edges[ei * 16u];
    let last = first + edges[ei * 16u + 1u] - 1u;
    let ip = select(pi - 1u, pi, pi == first);
    let inx = min(pi + 1u, last);
    let tan = normalize(fpt(inx) - fpt(ip) + vec3<f32>(1e-9, 0.0, 0.0));
    let view = pe - fr.cam.xyz;
    let dist = length(view);
    // the segment's own side vector: the same at both its ends, so its quad never twists
    var sg = cross(b - a, view);
    let sgl = length(sg);
    sg = select(fr.right.xyz, sg / sgl, sgl > 1e-12);
    // where the vessel turns toward the camera (the top of the aortic arch seen from the front) the mitred side vector
    // swings round from one point to the next and the quads twist into bow ties (a starburst): keep it on the segment's
    // side, and use the segment's own where the vessel points within ~15 degrees of the view
    var sd = cross(tan, view);
    let sl = length(sd);
    sd = select(sg, sd / max(sl, 1e-12), sl > 0.25 * dist);
    sd = select(sd, -sd, dot(sd, sg) < 0.0);
    let elen = bitcast<f32>(edges[ei * 16u + 6u]);
    let half_w = hw(pi, elen, dist);
    let cov = clamp(min(r * fu.p.w, 0.5 * elen) * fu.org.w / half_w, 0.35, 1.0);
    // round caps where an edge starts or ends: the quad runs on by the half width and the fragment shader trims it to a
    // half disc, so a vessel seen end-on (the pulmonary trunk from the front) is a disc, not a flat square, and edges
    // meeting at an angle overlap at a junction instead of leaving a notch
    let mid = 0.5 * (a + b);
    let vd = normalize(mid - fr.cam.xyz);
    let sdir = b - a;
    var ax = sdir - vd * dot(sdir, vd);
    let seen = length(ax);
    ax = select(normalize(cross(vd, sd)), ax / seen, seen > 1e-9);
    let c0 = select(0.0, hw(p0, elen, length(a - fr.cam.xyz)), p0 == first);
    let c1 = select(0.0, hw(p0 + 1u, elen, length(b - fr.cam.xyz)), p0 + 1u == last);
    let ext = select(-c0, c1, end == 1u);
    var along = select(0.0, seen, end == 1u) + ext;
    if (fu.t.w < 0.5) {
        // in place: pull the ribbon just outside the vessel's near wall so thick CT vessel meshes (aorta, vena cava)
        // do not occlude it, while keeping small superficial vessels (r <= 1.5 mm, no outer mesh) behind the skin.
        // Scale the extra wall/smoothing clearance smoothly from 0 at r <= 1.5 mm to 3 mm at r >= 6.5 mm.
        let wall = clamp((r - 0.0015) * 0.6, 0.0, 0.003);
        pe = pe - view / max(dist, 1e-9) * (1.25 * r + wall) * fu.org.w;
    }
    let wp = pe + sd * (side * half_w) + ax * ext;

    // where the blood is in the beat: interpolate the per-edge displacement table, plus whole beats
    let ns = u32(fu.t.z + 0.5);
    let base = ei * (ns + 1u);
    let f = fu.t.x * f32(ns);
    let k = min(u32(floor(f)), ns - 1u);
    let d0 = disp[base + k];
    let d1 = disp[base + k + 1u];
    let dn = disp[base + ns];
    // the rest beat's shape, scaled by this edge's flow multiplier and played over the current beat length; whole beats
    // already done are banked per edge on the CPU (flow.rs), so a change of rate or flow never jumps the streaks
    let m = eph[2u * ei + 1u];
    let d_now = m * (d0 + (d1 - d0) * (f - f32(k)));
    let whole = eph[2u * ei];
    let v = m * (d1 - d0) / (fu.b.x / f32(ns));             // instant speed (m/s, signed along the point order)
    let glow = abs(v) / (abs(v) + 0.08);
    var dir = 0.0;
    if ((flags & 3u) == 3u) { dir = select(-1.0, 1.0, dn >= 0.0); }

    var colours = array<vec3<f32>, 5>(
        vec3<f32>(0.80, 0.04, 0.03),   // systemic artery: oxygenated
        vec3<f32>(0.06, 0.16, 0.80),   // systemic vein
        vec3<f32>(0.20, 0.30, 0.95),   // pulmonary artery: deoxygenated blood
        vec3<f32>(0.95, 0.12, 0.16),   // pulmonary vein: oxygenated
        vec3<f32>(0.45, 0.10, 0.70),   // portal vein
    );
    var col = colours[min(kind, 4u)];
    if ((flags & 1u) == 0u) { col = vec3<f32>(0.35, 0.35, 0.38); }   // pressure only: no flow modelled here

    var o: FOut;
    o.pos = fr.view_proj * vec4<f32>(wp, 1.0);
    o.col = col;
    o.alpha = fu.p.z * cov;
    o.s = s;
    o.side = side;
    o.q = vec4<f32>(whole + d_now / spacing, spacing, glow, dir);
    o.along = along;
    o.cap = vec3<f32>(seen, c0, c1);
    return o;
}

@fragment
fn fs(i: FOut) -> @location(0) vec4<f32> {
    let side = i.side;
    if (i.along < 0.0) {
        let u = i.along / max(i.cap.y, 1e-12);
        if (u * u + side * side > 1.0) { discard; }
    } else if (i.along > i.cap.x) {
        let u = (i.along - i.cap.x) / max(i.cap.z, 1e-12);
        if (u * u + side * side > 1.0) { discard; }
    }
    let rim = 1.0 - smoothstep(0.75, 1.0, abs(side));
    let tube = sqrt(max(1.0 - side * side, 0.0));
    // blood as comet particles in three lanes across the lumen, each lane a staggered phase so they do not line up into
    // bands; bright head leading in the flow direction, fading tail behind
    let u = (side * 0.5 + 0.5) * 3.0;
    let lane = min(floor(u), 2.0);
    let across = 1.0 - smoothstep(0.15, 0.48, abs(fract(u) - 0.5));
    var x = fract(i.s / i.q.y - i.q.x + lane * 0.37);
    if (i.q.w < 0.0) { x = 1.0 - x; }
    let head = smoothstep(0.45, 0.93, x) * (1.0 - smoothstep(0.93, 1.0, x));
    let k = select(0.0, head * across * (0.3 + 0.7 * i.q.z), i.q.w != 0.0);
    let c = i.col * (0.28 + 0.42 * tube) + mix(i.col, vec3<f32>(1.0, 0.95, 0.9), 0.6) * (1.9 * k);
    let a = i.alpha * rim * (0.35 + 0.65 * k);
    return vec4<f32>(encode(c) * a, a);
}
