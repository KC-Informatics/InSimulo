// kc-body instanced renderer. Instances are camera-relative and scaled by 1/d (see body-core camera::Frame).
// Dissolve between levels: a fragment is drawn when its screen-space noise value lies in [lo, hi). Parent and children
// own complementary intervals, so cross-fades have no holes, no double drawing, no sorting and no blending.

struct Frame {
    view_proj: mat4x4<f32>,
    cam: vec4<f32>,   // xyz: camera position in render space
    fog: vec4<f32>,   // x: fog start, y: fog end, z: gamma flag (1 = apply gamma), w: unused
    bg: vec4<f32>,
};
@group(0) @binding(0) var<uniform> fr: Frame;

struct VOut {
    @builtin(position) pos: vec4<f32>,
    @location(0) nrm: vec3<f32>,
    @location(1) wpos: vec3<f32>,
    @location(2) col: vec3<f32>,
    @location(3) @interpolate(flat) band: vec2<f32>,
};

fn qrot(q: vec4<f32>, v: vec3<f32>) -> vec3<f32> {
    let t = 2.0 * cross(q.xyz, v);
    return v + q.w * t + cross(q.xyz, t);
}

@vertex
fn vs(@location(0) p: vec3<f32>, @location(1) n: vec3<f32>,
      @location(2) i0: vec4<f32>, @location(3) i1: vec4<f32>,
      @location(4) i2: vec4<f32>, @location(5) i3: vec4<f32>) -> VOut {
    let half = i1.xyz;
    let hmax = max(half.x, max(half.y, half.z));
    let w = i0.xyz + qrot(i2, p * half);
    var o: VOut;
    o.pos = fr.view_proj * vec4<f32>(w, 1.0);
    o.nrm = qrot(i2, n * (hmax / half));
    o.wpos = w;
    o.col = i3.rgb * i3.w;
    o.band = vec2<f32>(i0.w, i1.w);
    return o;
}

// interleaved gradient noise (Jimenez 2014)
fn ign(p: vec2<f32>) -> f32 {
    return fract(52.9829189 * fract(dot(p, vec2<f32>(0.06711056, 0.00583715))));
}

@fragment
fn fs(in: VOut) -> @location(0) vec4<f32> {
    let nz = ign(in.pos.xy);
    if (nz < in.band.x || nz >= in.band.y) {
        discard;
    }
    let n = normalize(in.nrm);
    let l = normalize(vec3<f32>(0.35, 0.75, 0.55));
    let to_cam = fr.cam.xyz - in.wpos;
    let dist = length(to_cam);
    let v = to_cam / max(dist, 1e-20);
    let diff = max(dot(n, l), 0.0);
    let hemi = 0.5 + 0.5 * n.y;
    let rim = pow(1.0 - max(dot(n, v), 0.0), 3.0);
    var c = in.col * (0.22 + 0.30 * hemi + 0.62 * diff) + vec3<f32>(rim * 0.22);
    let f = smoothstep(fr.fog.x, fr.fog.y, dist);
    c = mix(c, fr.bg.rgb, f);
    if (fr.fog.z > 0.5) {
        c = pow(max(c, vec3<f32>(0.0)), vec3<f32>(1.0 / 2.2));
    }
    return vec4<f32>(c, 1.0);
}
