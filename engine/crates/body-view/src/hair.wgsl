// groomed hair strands (hair.l1.groom) as camera-facing ribbons, one instance per strand segment.
// Colour comes from the chosen hair colour; Kajiya-Kay shading (anisotropic highlight along the strand); strands thinner than
// a pixel are widened to ~1 px and their alpha reduced to the true coverage, resolved by a per-strand sample mask (no sorting):
// each strand covers a hashed subset of the MSAA samples, so strands lying over each other cover different samples and add up
// (alpha-to-coverage gives every strand of the same alpha the same samples, so a hundred overlapping strands stayed a 50 % veil).
struct HairU {
    colour: vec4<f32>,   // rgb linear hair colour, a = overall opacity for head groups (0..3)
    p: vec4<f32>,        // x = world metres per pixel per metre of distance (2 tan(fov/2) / pixel height), y = minimum strand width in pixels, z = highlight strength, w = MSAA samples
    s0: vec4<f32>,       // radius scale per group 0..3 (scalp, eyebrow, eyelash, beard)
    s1: vec4<f32>,       // radius scale per group 4..7 (pubic, axillary, trunk, limbs)
    org: vec4<f32>,      // xyz = focus (body frame metres), w = 1 / d: render space = (p - focus) / d, like the anatomy instances
    extra: vec4<f32>,    // x = body-hair opacity for groups 4..7 (fades cleanly as hair.l2.shafts takes over), yz = full scalp means for grey and loss
};
@group(1) @binding(0) var<uniform> hu: HairU;
@group(1) @binding(1) var<storage, read> strands: array<u32>;   // 8 words per strand
@group(1) @binding(2) var<storage, read> pts: array<f32>;       // x y z per point
@group(1) @binding(3) var<storage, read> segs: array<u32>;      // per segment: first point index, strand index

struct HOut {
    @builtin(position) pos: vec4<f32>,
    @location(0) col: vec3<f32>,
    @location(1) alpha: f32,
    @location(2) @interpolate(flat) seed: u32,
};

fn pt(i: u32, group: u32) -> vec3<f32> {
    var b = vec3<f32>(pts[3u * i], pts[3u * i + 1u], pts[3u * i + 2u]);
    if (group==0u) {
        if (fr.wardrobe.y>.5) {
            // A continuous shoulder-to-crown envelope closes the flare
            // of the back layers without drawing the locks into the ears.
            let side=b.x+.00564;
            let height=max(b.y-1.568,0.);
            let limit=.093-2.8*height*height;
            let fall=max(0.,abs(side)-limit)*smoothstep(1.425,1.480,b.y);
            b+=vec3f(-sign(side)*.845,0.,.16)*fall;
        } else {
            // Continuous crown envelope at the junction of crown and temple.
            let side=abs(b.x-.00072);
            let excess=max(0.,b.y-1.857+10.5*side*side);
            let curl=excess*smoothstep(.020,.058,side)*smoothstep(1.768,1.814,b.y);
            b-=vec3f(sign(b.x)*.23,.92,.45)*curl;
            // Blend the two lateral fans back into the short temple
            // hair. This envelope stays outside all sampled roots.
            let limit=.081-.12*clamp(b.y-1.745,0.,.060);
            let excess_side=max(0.,abs(b.x-.00072)-limit)*smoothstep(1.700,1.748,b.y);
            b-=vec3f(sign(b.x-.00072),0.,.24)*(.88*excess_side);

        }
    }
    let chest = breath_disp(b);
    if (pose_on()) {
        b = pose_vertex(b, vec3<f32>(0.0, 1.0, 0.0), 12.0).p;   // seated on the bike: body hair follows the limbs
    }
    b += chest;
    return (b - hu.org.xyz) * hu.org.w;
}

@vertex
fn vs(@builtin(vertex_index) vid: u32, @builtin(instance_index) iid: u32) -> HOut {
    var corner = array<u32, 6>(0u, 1u, 2u, 2u, 1u, 3u);
    let c = corner[vid];
    let p0 = segs[2u * iid];
    let si = segs[2u * iid + 1u];
    let off = strands[si * 8u + 3u];
    let w4 = strands[si * 8u + 4u];
    let count = f32(w4 & 0xffffu);
    let group = (w4 >> 16u) & 0xffu;
    let flags = (w4 >> 24u) & 0xffu;
    let r_root = bitcast<f32>(strands[si * 8u + 5u]);
    let r_tip = bitcast<f32>(strands[si * 8u + 6u]);
    let rnd = bitcast<f32>(strands[si * 8u + 7u]);
    let a = pt(p0, group);
    let b = pt(p0 + 1u, group);
    let t0 = f32(p0 - off) / max(count - 1.0, 1.0);
    let t1 = t0 + 1.0 / max(count - 1.0, 1.0);
    let end = c >> 1u;
    let side = f32(c & 1u) * 2.0 - 1.0;
    let t = select(t0, t1, end == 1u);
    let pe = select(a, b, end == 1u);
    let dirv = b - a;
    var tan = normalize(dirv + vec3<f32>(1e-9, 0.0, 0.0));
    // A shared strand tangent at each knot removes the alternating bright
    // bands from steeply curving locks. Keep both sides posed identically.
    if (group == 0u && t>0.001 && t<.999) {
        let prev = select(p0+2u,p0-1u,end==0u);
        let adj = normalize((pt(prev,group)-pe)*select(1.,-1.,end==0u) + vec3f(1e-9));
        tan = normalize(tan+adj+vec3f(1e-9));
    }
    let view = pe - fr.cam.xyz;
    var sd = cross(tan, view);
    let sl = length(sd);
    sd = select(fr.right.xyz, sd / sl, sl > 1e-12);
    let g = min(group, 7u);
    var g_alpha = select(hu.extra.x, hu.colour.a, g < 4u);
    var grey = 0.;
    var silver = 0.;
    var loss = 0.;
    if (g == 0u && fr.wardrobe.w > .5 && (fr.age_finish.z > 0. || fr.age_finish.w < 1.)) {
        let root = vec3u(strands[si*8u], strands[si*8u+1u], strands[si*8u+2u]);
        let key = hair_hash(root.x ^ hair_hash(root.y ^ hair_hash(root.z ^ strands[si*8u+7u])));
        let p = 1000.*bitcast<vec3f>(root);
        let f = fr.wardrobe.y > .5;
        let q = p - select(vec3f(.72,1723.66,93.57),vec3f(-5.64,1557.75,18.38),f);
        let b = (p - select(vec3f(2.56,1824.18,-26.16),vec3f(-6.01,1642.96,-112.97),f))/vec3f(52,25,52);
        let whorl = exp(-dot(b,b));
        let temple = smoothstep(42.,65.,abs(q.x)) * smoothstep(0.,22.,q.y)
            * (1.-smoothstep(54.,82.,q.y)) * smoothstep(-110.,-35.,q.z);
        loss = 1.-fr.age_finish.w;
        let delta = vec2f(max(temple,.7*whorl), max(whorl,.55*temple))-hu.extra.yz;
        grey = hair_weight(fr.age_finish.z, delta.x, hair_rank(key ^ 0xa3541137u));
        silver = hair_rank(key ^ 0x6ebc283du);
        g_alpha *= 1.-hair_weight(loss, delta.y, hair_rank(key ^ 0xb5297a4du));
    }
    if (g>=4u && (fr.wardrobe.x>0. || (g==6u && fr.areola.w>0.))) {
        let root_index = strands[si*8u+3u];
        let j = root_index*3u;
        let root = vec3<f32>(pts[j],pts[j+1u],pts[j+2u]);
        if (fr.wardrobe.x>0. && (g==4u || garment(root).x > -0.006)) { g_alpha *= 1.-fr.wardrobe.x; }
        if (g==6u && fr.areola.w>0. && abs(root.y-1.363)<.018) {
            g_alpha *= smoothstep(.82,1.12,chestRadius(chestLocal(root)));
        }
    }
    if (g>=4u && fr.wardrobe.z>0.5 && fr.wardrobe.x==0.) { g_alpha=0.; }
    if (g_alpha < 0.005) {
        var o_skip: HOut;
        o_skip.pos = vec4<f32>(2.0, 2.0, 2.0, 1.0);
        o_skip.col = vec3<f32>(0.0);
        o_skip.alpha = 0.0;
        o_skip.seed = si;
        return o_skip;
    }
    let gscale = select(hu.s1[g - 4u], hu.s0[g], g < 4u);
    var radius = mix(r_root, r_tip, t) * gscale * hu.org.w;
    if (loss > 0.) { radius *= 1.-.08*loss; }
    let dist = length(view);
    let wpp = hu.p.x * dist;   // world metres per pixel at this vertex
    let half_w = max(radius, 0.5 * hu.p.y * wpp);
    // coverage a little above the true area for dense mass hair (scalp, beard, pubic, axillary); sparse trunk/limb strands
    // and brows/lashes keep near-true physical coverage so they read as fine individual hairs rather than fur or false lashes
    var overlap = array<f32, 8>(1.5, 1.55, .92, 1.5, 1.35, 1.3, 1.05, 1.0);
    // Fine leading wisps and tips break up the hard contour of a dense groom.
    var edge = 1.;
    if (g == 0u) {
        let fine = smoothstep(.73,.99,rnd);
        edge = (1.-.25*fine)*(1.-.21*smoothstep(.72,1.,t));
        // Stagger coverage of fine roots instead of drawing a solid border.
        edge *= mix(.63+.25*rnd,1.,smoothstep(0.,.075,t));
    } else if (g == 1u) {
        edge = .94-.31*smoothstep(.45,1.,t);
    }
    let cov = clamp(overlap[g] * radius * edge / half_w, 0.0, 1.0);
    let wp = pe + sd * (side * half_w);
    var o: HOut;
    o.pos = fr.view_proj * vec4<f32>(wp, 1.0);
    // colour: per-strand variation, grey strands, darker toward the root (scalp/skin occlusion)
    var base = hu.colour.rgb * (1.0 + (rnd - 0.5) * 0.34);
    if ((flags & 1u) != 0u) { base = mix(base, vec3<f32>(0.62, 0.62, 0.64), 0.75); }
    else if (grey > 0.) {
        base = mix(base, mix(vec3f(.47,.48,.50),vec3f(.82,.83,.84),silver), grey);
    }
    // lashes carry more eumelanin; brows, pubic and axillary terminal hairs read slightly darker than scalp/limb hair
    if (g == 2u) { base *= .30; }
    else if (g == 1u) { base *= .47; }
    else if (g == 4u || g == 5u) { base = base * 0.85; }
    else if (g == 6u) { base = base * 0.92; }
    let occl = mix(0.45, 1.0, smoothstep(0.0, 0.45, t));
    let v = normalize(fr.cam.xyz - pe);
    let key = normalize(-fr.fwd.xyz * 0.62 - fr.right.xyz * 0.45 + fr.up.xyz * 0.65);
    let fill = normalize(-fr.fwd.xyz * 0.55 + fr.right.xyz * 0.75 - fr.up.xyz * 0.25);
    let tk = dot(tan, key);
    let tf = dot(tan, fill);
    let diff = 0.62 * sqrt(max(1.0 - tk * tk, 0.0)) + 0.22 * sqrt(max(1.0 - tf * tf, 0.0));
    // two shifted anisotropic highlights (primary white, secondary tinted), shifted along the strand per strand
    let h = normalize(key + v);
    let th = dot(tan, h) + (rnd - 0.5) * select(.18,.29,g==0u);
    let sin_th = sqrt(max(1.0 - th * th, 0.0));
    let th2 = th + 0.16;
    let sin_th2 = sqrt(max(1.0 - th2 * th2, 0.0));
    // brows, lashes, and body hair: short/curly strands whose specular highlight would look metallic/silvery if too strong
    let spec_k = select(1.0, 0.10, g == 1u || g == 2u || g >= 4u);
    // primary (white) highlight 0.18: at 0.40 the strands now adding up to full coverage turned dark-brown hair silver-grey
    let spec = (pow(sin_th, 64.0) * 0.119 + pow(sin_th2, 32.0) * 0.05) * spec_k;
    let amb = 0.20 + 0.12 * (0.5 + 0.5 * dot(tan, fr.up.xyz));
    let col = base * (amb + diff) * occl + mix(vec3<f32>(1.0), base, 0.5) * spec * hu.p.z * smoothstep(0.1, 0.5, t + 0.2);
    o.col = col;
    o.alpha = cov * g_alpha;
    o.seed = si;
    return o;
}

struct HFrag {
    @location(0) c: vec4<f32>,
    @builtin(sample_mask) mask: u32,
};

fn hair_hash(x: u32) -> u32 {
    var h = x;
    h = (h ^ (h >> 16u)) * 0x7feb352du;
    h = (h ^ (h >> 15u)) * 0x846ca68bu;
    return h ^ (h >> 16u);
}

fn hair_rank(key: u32) -> f32 {
    return (f32(hair_hash(key) >> 8u) + .5) / 16777216.;
}
fn hair_weight(q: f32, delta: f32, rank: f32) -> f32 {
    if (q <= 0.) { return 0.; }
    if (q >= 1.) { return 1.; }
    let threshold = q + .85*q*(1.-q)*delta;
    // Clip the transition at the endpoints, too, for a continuous first step.
    return smoothstep(max(0.,rank-.004),min(1.,rank+.004),threshold);
}

@fragment
fn fs(i: HOut) -> HFrag {
    let n = u32(hu.p.w + 0.5);
    let px = vec2<u32>(i.pos.xy);
    let h = hair_hash((i.seed * 0x9e3779b9u) ^ hair_hash(px.x + 7919u * px.y));
    let u = f32(h & 0xffffu) / 65536.0;
    var o: HFrag;
    o.c = vec4<f32>(encode(i.col), 1.0);
    o.mask = 0xffffffffu;
    if (n <= 1u) {
        if (u >= i.alpha) { discard; }       // no MSAA: stochastic coverage
        return o;
    }
    // k of the n samples (expected k = alpha * n), as a run of k bits rotated by a per-strand, per-pixel amount
    let k = min(u32(floor(i.alpha * f32(n) + u)), n);
    if (k == 0u) { discard; }
    let full = (1u << n) - 1u;
    let run = select((1u << k) - 1u, full, k >= n);
    let r = (h >> 16u) % n;
    o.mask = ((run << r) | (run >> ((n - r) % 32u))) & full;
    return o;
}
