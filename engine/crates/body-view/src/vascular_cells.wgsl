// Vascular markers. One glyph per simulated agent, with an exaggerated
// size at body scale. The three lobes denote a cluster, not a cell count.
struct CellOut {
    @builtin(position) pos: vec4f,
    @location(0) uv: vec2f,
    @location(1) @interpolate(flat) info: vec2f,
    @location(2) @interpolate(flat) feather: f32,
    @location(3) @interpolate(flat) pulse: f32,
};
@vertex
fn cell_vs(@builtin(vertex_index) vi: u32, @builtin(instance_index) ii: u32, @location(0) inst: vec4f) -> CellOut {
    let corners = array<vec2f,4>(vec2f(-1,-1),vec2f(-1,1),vec2f(1,-1),vec2f(1,1));
    let a = u32(inst.x);
    let p = mix(fpt(a),fpt(a+1u),inst.y);
    let radius = mix(pts[a*5u+3u],pts[a*5u+8u],inst.y);
    // At close range use axial depth for the pixel cap. Radial
    // distance overestimates the footprint near the viewport corners.
    // fu.org.w is inverse focus distance (1/m). Keep overview scale.
    let close = select(0.,smoothstep(1.25,3.,fu.org.w),inst.z==0.);
    let depth = dot(p-fr.cam.xyz,fr.fwd.xyz);
    let px = max(1e-9,mix(length(p-fr.cam.xyz),depth,close)*fu.p.x);
    let vessel = radius*fu.p.w*fu.org.w;
    let size = select(clamp(vessel*2.,4.2*px,10.*px),clamp(vessel*2.65,7.6*px,mix(17.,13.5,close)*px),inst.z==0.);
    let offset = corners[vi]*1.58;
    var o:CellOut;
    o.pos = fr.view_proj * vec4f(p+size*(fr.right.xyz*offset.x+fr.up.xyz*offset.y),1.);
    o.uv = offset;
    if (inst.z==0.) {
        let angle = 2.399963*f32(ii);
        let rot = vec2f(cos(angle),sin(angle));
        o.uv = vec2f(dot(offset,rot),dot(offset,vec2f(-rot.y,rot.x)));
    }
    o.info = inst.zw;
    o.feather = .64*px/size;
    o.pulse = .5-.5*cos(6.2831853*fu.t.x);
    return o;
}
@fragment
fn cell_fs(o:CellOut) -> @location(0) vec4f {
    let r = length(o.uv);
    let kind = u32(o.info.x);
    let aa = o.feather;
    if (kind == 0u) {
        let pulse = o.pulse;
        let l = o.uv-vec2f(-.39,-.21);
        let h = o.uv-vec2f(.34,-.16);
        let c = o.uv-vec2f(.025,.35);
        let nearest = min(length(l),length(c));
        let dh = length(h);
        let d = min(nearest-.55,dh-.60);
        // The exterior is exactly transparent outside the pulsing halo.
        if (d >= .46+.1*pulse) { discard; }
        let face = 1.-smoothstep(-aa,aa,d);
        let ink = 1.-smoothstep(.13-aa,.13+aa,d);
        let glow = (.43+.19*pulse)*(1.-smoothstep(.02,.46+.1*pulse,d));
        let nucleus = min(nearest,dh);
        let under = mix(vec3f(.96,.008,.31),vec3f(.055,.001,.034),ink);
        let edge = 1.-smoothstep(-.16,-.04,d);
        let membrane = mix(vec3f(1.,.53,.09),vec3f(1.,.012,.28),edge);
        let dots = mix(membrane,vec3f(.25,.002,.10),1.-smoothstep(.19-aa,.19+aa,nucleus));
        let glint = 1.-smoothstep(.08,.19,length(h-vec2f(-.13,.16)));
        let color = mix(under,mix(dots,vec3f(1.,.94,.65),glint),face);
        let alpha = o.info.y * mix(glow,1.,ink);
        return vec4f(encode(color)*alpha,alpha);
    }
    let base = array<vec3f,4>(vec3f(0.),vec3f(.29,.92,1.),vec3f(.15,.65,1.),vec3f(1.,.47,.04))[kind];
    let n = vec3f(o.uv,sqrt(max(0.,1.-r*r)));
    let light = max(0.,dot(n,vec3f(-.45,.56,.69)));
    var rgb = base*(.53+.55*light) + vec3f(.86*pow(light,8.));
    if(kind==1u || kind==2u){
        let lobe = min(length(o.uv-vec2f(.24,.12)),length(o.uv+vec2f(.2,.11)));
        let nucleus = select(length(o.uv+vec2f(.12,0)),lobe,kind==1u);
        if(nucleus<select(.49,.27,kind==1u)){rgb=vec3f(.08,.16,.43);}
    }
    if(kind==3u && abs(o.uv.x+o.uv.y)<.19){rgb=vec3f(.39,.025,.015);}
    let a = o.info.y * select(.52*(1.-smoothstep(1.,1.55,r)),1.,r<1.);
    if(r>.79){rgb=select(vec3f(.022,.006,.035),base,r>=1.);}
    return vec4f(encode(rgb)*a,a);
}
