// Cutaway projection shares the body's camera, pose and breathing displacement.
// Keep the same reverse-depth order inside the X-ray band as the cardiac pump.
struct Digest {
    waves: array<vec4f,7>, // mass, travelling offset in mm, amplitude, wavelength
    state: vec4f,          // motor time (s), pH, liquid mass, solid mass
    bounds: vec4f,         // gastric lower/upper y, arc length (mm), view width (m)
}
@group(1) @binding(0) var<uniform> gi: Digest;

struct GutVertex {
    @builtin(position) clip: vec4f,
    @location(0) pos: vec3f,
    @location(1) n: vec3f,
    @location(2) view: vec3f,
    @location(3) data: vec4f,
}

fn gut_project(mm: vec3f, n: vec3f, data: vec4f) -> GutVertex {
    let p = mm * 0.001;
    var q = p;
    if fr.breath[1].y > 0.5 { q = pose_xf(11u,p); }
    let w = (q + breath_disp(p) - fr.focus.xyz) / fr.focus.w;
    var clip = fr.view_proj * vec4f(w,1.);
    if clip.w > 0. { clip.z = clip.w*(0.70+0.25/(1.+clip.w)); }
    return GutVertex(clip,mm,n,fr.cam.xyz-w,data);
}

@vertex
fn gut_vs(@location(0) p:vec4f,@location(1) frame:vec4f) -> GutVertex {
    let i = u32(p.w);
    let x = gi.waves[i];
    let arc = frame.w;
    let pulse = 0.5+0.5*cos(6.283185*(arc-x.y)/x.w);
    let antrum = smoothstep(0.28,0.85,arc/gi.bounds.z);
    let ring = pow(max(pulse,0.),9.)*x.z*select(1.,0.2+0.8*antrum,i==1u);
    // Tube normals carry the local radius so contractions cannot invert
    // a narrow bend or occlude the tracer. Stomach normals are unit length.
    let n = normalize(frame.xyz);
    let inward = ring*select(min(0.23*length(frame.xyz),2.3),3.2,i==1u);
    return gut_project(p.xyz-inward*n,n,vec4f(p.w,arc,ring,x.x));
}

// The meniscus is an illustrative fill level, not a conversion to mL.
// Shade both intersections of a view ray with the moving gastric envelope.
fn reservoir(p:vec3f)->vec2f {
    let t = gi.state.x;
    let swirl = sin(0.16*p.x+0.12*p.z+t*1.24)+0.74*sin(0.09*p.z-0.23*p.x-t);
    let level = mix(gi.bounds.x,gi.bounds.y,clamp(gi.state.z*1.25+0.39*gi.state.w,0.,0.95));
    let h = level + 1.45*swirl - p.y;
    return vec2f(smoothstep(-1.,1.,h),1.-smoothstep(0.,1.8,abs(h)))*smoothstep(0.,0.015,gi.state.z);
}

fn chyme()->vec3f {
    return mix(vec3f(0.98,0.43,0.016),vec3f(0.66,0.183,0.018),smoothstep(1.8,4.6,gi.state.y));
}
@fragment
fn lumen_fs(v:GutVertex)->@location(0) vec4f {
    let n = normalize(v.n);
    let facing = dot(n,normalize(v.view));
    if facing>0.0 {discard;}
    let stomach = abs(v.data.x-1.)<0.45;
    let p = v.pos;
    let fold = 0.5+0.5*sin(0.58*v.data.y+1.65*sin(0.15*p.x+0.05*p.y)+0.4*sin(p.z*0.33));
    let stria = sin(dot(p,vec3f(0.86,-0.12,0.47))+2.25*sin(p.y*0.112+p.z*0.09));
    let ruga = select(fold,0.38*fold+0.31*(1.+stria),stomach);
    let light = max(0.,dot(-n,normalize(fr.up.xyz-fr.right.xyz-fr.fwd.xyz)));
    var c = vec3f(0.243,0.037,0.036)*(0.29+0.47*light+0.55*ruga*ruga);
    c *= 0.45-0.55*facing;
    if stomach {
        let pool = reservoir(p);
        c = mix(c,chyme()*(0.39+light*0.14+0.05*stria),pool.x);
        c += pool.y*vec3f(0.75,0.48,0.14);
    } else {
        let fluid = select(chyme(),vec3f(0.42,0.32,0.04),v.data.x>3.5);
        c = mix(c,fluid*(0.5+0.14*ruga),0.59*smoothstep(0.,0.26,v.data.w));
    }
    return vec4f(encode(c),1.);
}

@fragment
fn serosa_fs(v:GutVertex)->@location(0) vec4f {
    let n = normalize(v.n);
    let eye = normalize(v.view);
    let facing = dot(n,eye);
    if facing<=0. {discard;}
    let stomach = abs(v.data.x-1.)<0.45;
    let p = v.pos;
    let ring = v.data.z;
    let l = normalize(fr.up.xyz*0.85-fr.right.xyz*0.5-fr.fwd.xyz);
    let spec = pow(max(0.,dot(n,normalize(eye+l))),42.);
    let edge = 1.-smoothstep(0.11,select(0.85,0.66,stomach),facing);
    let ridge = sin(v.data.y*0.62+0.36*sin(p.z*0.35));
    let tone = select(vec3f(0.87,0.26,0.21),vec3f(0.74,0.22,0.26),v.data.x>4.5);
    var c = tone*(0.46+0.54*max(dot(l,n),0.)+0.081*ridge);
    c += vec3f(0.3,0.22,0.18)*spec;
    var alpha = 0.042+0.9*edge+0.115*spec;
    if stomach {
        let pool = reservoir(p);
        c = mix(c,chyme(),pool.x*(1.-edge));
        c += vec3f(0.85,0.54,0.27)*pool.y;
        alpha += 0.15*pool.x+0.45*pool.y;
    } else {
        alpha+=0.22*(1.-smoothstep(0.,0.055,v.data.w));
    }
    let rim = smoothstep(0.38,0.99,ring);
    c += vec3f(0.96,0.57,0.38)*rim;
    alpha += ring*0.55;
    return vec4f(encode(c),min(alpha,0.96));
}

// Instanced contoured food pieces, sieved droplets and two-tone oral tracer.
@vertex
fn food_vs(@location(0) bead:vec4f,@location(1) axis:vec4f,@builtin(vertex_index) k:u32)->GutVertex{
    let idx = k/6u;
    let corner = array<vec2f,6>(vec2f(0,0),vec2f(1,0),vec2f(1,1),vec2f(0,0),vec2f(1,1),vec2f(0,1))[k%6u];
    let uv = (vec2f(f32(idx%10u),f32(idx/10u))+corner)*vec2f(0.62831853,0.448799);
    let z = cos(uv.y);
    let t = axis.xyz;
    let u = normalize(cross(t,select(vec3f(1,0,0),vec3f(0,1,0),abs(t.x)>0.9)));
    let n = t*z+(u*cos(uv.x)+cross(t,u)*sin(uv.x))*sin(uv.y);
    var delta = n;
    if axis.w<1.5 {
        delta = n*(0.98+0.153*sin(dot(n,vec3f(4,5,2))+bead.y))+0.13*t*z;
    }
    if axis.w>3.5 {delta += t*clamp(z*4.,-1.,1.)*1.22;}
    if axis.w>1.5 && axis.w<3.5 {
        delta = n*0.82 + t*z*(0.63 + 0.28*sin(bead.x));
    }
    var o = gut_project(bead.xyz+delta*bead.w,n,vec4f(axis.w,z,bead.x,bead.y));
    // The optional tablet is an X-ray tracer, legible even through a bolus.
    if axis.w>3.5 && o.clip.w>0. {o.clip.z=o.clip.w*(0.96+0.035/(1.+o.clip.w));}
    return o;
}

@fragment
fn food_fs(v:GutVertex)->@location(0) vec4f {
    let n = normalize(v.n);
    let eye = normalize(v.view);
    let light = normalize(fr.up.xyz-fr.right.xyz-fr.fwd.xyz);
    let shine = pow(max(dot(normalize(light+eye),n),0.),25.);
    let limb = max(dot(eye,n),0.);
    let kind = v.data.x;
    var color = chyme()*vec3f(1.55,2.05,3.);
    if kind<1.5 {
        let variation = 0.5+0.5*sin(v.data.w*0.72+v.data.z);
        color = mix(vec3f(0.89,0.24,0.027),vec3f(1.,0.79,0.31),variation);
        color *= 0.93+0.07*sin(dot(v.pos,vec3f(3,6,9)));
    }
    if kind>2.5 {color = vec3f(0.60,0.47,0.052)*(0.83+0.24*sin(v.data.z));}
    if kind>3.5 {color = select(vec3f(1.),vec3f(0.005,0.89,0.82),v.data.y>0.);}
    let shade = 0.32+0.61*max(dot(n,light),0.)+0.19*limb;
    return vec4f(encode(color*shade+vec3f(0.72)*shine),1.);
}
