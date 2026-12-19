// One procedural annulus per L1 valve. All sheet points and blood
// trajectories share the myocardium's world transform and beat.
struct Port {
    centre: vec4<f32>, // w = number of cusps
    u: vec4<f32>,      // w = sheet opacity
    v: vec4<f32>,      // w = flow opacity
    axis: vec4<f32>,   // w = x-ray
    source: vec4<f32>,
    sink: vec4<f32>,
    bend: vec4<f32>,
    state: vec4<f32>,  // area fraction, signed mL/s, net stroke fraction, right heart
};
@group(1) @binding(0) var<uniform> ports: array<Port,4>;

struct Projected {
    @builtin(position) pos: vec4<f32>,
    @location(0) world: vec3<f32>,
    @location(1) colour: vec4<f32>,
    @location(2) @interpolate(flat) flow: u32,
};

fn project(p: vec3<f32>, xray: f32, colour: vec4<f32>, blood: u32) -> Projected {
    // Valve surfaces and jets also ride the running torso.
    var q = p;
    if (fr.breath[1].y > 0.5) { q = pose_xf(11u,p); }
    let w = (q + breath_disp(p) - fr.focus.xyz)/fr.focus.w;
    var clip = fr.view_proj*vec4<f32>(w,1.0);
    // Reserve a near depth range in X-ray mode, retaining depth order
    // between sheets and jets. In-place mode uses normal anatomy depth.
    if (xray>0.5 && clip.w>0.0) {
        clip.z=clip.w*(0.7+0.25/(1.0+clip.w));
    }
    return Projected(clip,w,colour,blood);
}

fn radius(a: Port) -> f32 { return min(length(a.u.xyz),length(a.v.xyz)); }

fn leaflet(a: Port, index: u32) -> Projected {
    // Rings partition a single surface into 2 or 3 scalloped leaflets.
    // The annular attachment is fixed. At coaptation the free edge
    // reaches the centre. No independently overlaid closed disc.
    let angle = 6.2831853*f32(index%72u)/72.0;
    let s = f32(index/72u)/10.0;
    let lobe = 0.5-0.5*cos(angle*a.centre.w);
    let opening = sqrt(clamp(a.state.x,0.0,1.0));
    let rim = 0.84*opening*(0.92+0.08*lobe);
    // The mitral cusps meet along a line rather than a radial point.
    // Keep the product of the two opening axes proportional to area.
    let major = mix(0.65,0.84,opening);
    let minor = 0.84*0.84*a.state.x/major;
    let aperture = select(vec2<f32>(rim),vec2<f32>(major,minor),a.centre.w==2.0);
    let radial = mix(vec2<f32>(1.0),aperture,s);
    let belly = sin(s*3.14159265);
    let sag = 0.11*belly*lobe + s*(0.09+opening*(0.17+0.16*lobe));
    let offset = a.u.xyz*cos(angle)*radial.x+a.v.xyz*sin(angle)*radial.y;
    let pos = a.centre.xyz+offset+a.axis.xyz*radius(a)*sag;
    let seam = 1.0-smoothstep(0.0,0.032,lobe);
    let base = mix(vec3<f32>(0.92,0.65,0.49),vec3<f32>(0.83,0.89,0.95),s);
    let tint = base*(1.0-0.4*seam)*(0.82+0.18*belly)+vec3<f32>(0.12)*smoothstep(0.87,1.0,s);
    // Bulk ventricular strain would fold the cusp surface. Translate
    // the annulus as a unit, then apply the intrinsic leaflet excursion.
    return project(pos+heart_disp(a.centre.xyz,false),a.axis.w,vec4<f32>(tint,a.u.w),0u);
}

// Quadratic halves enter/leave along the valve normal. Offset streamlines
// narrow to the effective orifice. These are illustrative, not CFD results.
fn line(a: Port, t: f32, offset: vec3<f32>) -> vec3<f32> {
    let s = 2.0*t-1.0;
    let d = select(a.source.xyz,a.sink.xyz,s>=0.0)-a.centre.xyz;
    let handle = a.axis.xyz * min(radius(a),0.44*abs(dot(d,a.axis.xyz)));
    let f = clamp(-s,0.0,1.0);
    let bump = 4.0*f*(1.0-f);
    let local = a.centre.xyz + a.bend.xyz*bump*bump + d*s*s + handle*2.0*s*(1.0-abs(s))
        + offset * (0.27*select(sqrt(a.state.x),a.state.x,a.centre.w==2.0)+0.12*s*s);
    let annular = heart_disp(a.centre.xyz,false);
    return local + mix(annular,heart_disp(local,false),smoothstep(0.0,1.0,abs(s)));
}

fn streak(a: Port, idx: u32) -> Projected {
    let lane = (idx/40u)%5u;
    let seq = idx/200u;
    let angle = 6.2831853*(f32(lane)+0.5)/5.0;
    let off = cos(angle)*a.u.xyz + sin(angle)*a.v.xyz;
    let along = f32((idx/8u)%5u)*0.25;
    // Integer repeat count makes the last event meet the next beat.
    let head = (fract(4.0*a.state.z+f32(lane)*0.381966)+f32(seq))/4.0;
    let t = head+(along-0.5)*0.092;
    let p = line(a,t,off);
    let n = normalize(line(a,t+0.002,off)-line(a,t-0.002,off));
    let side = normalize(cross(n,select(fr.up.xyz,fr.right.xyz,abs(dot(n,fr.up.xyz))>0.9)));
    let th = 6.2831853*f32(idx%8u)/8.0;
    let shape = max(0.0,sin(along*3.14159265))*(0.6+0.4*along);
    let r = min(0.00085,radius(a)*0.08)*shape*sqrt(a.state.x);
    let tip = p+r*(side*cos(th)+cross(n,side)*sin(th));
    let strength = smoothstep(0.0,0.10,head)*(1.0-smoothstep(0.90,1.0,head));
    let speed = smoothstep(0.0,45.0,abs(a.state.y));
    let alpha = a.v.w*strength*speed;
    let col = select(vec3<f32>(1.0,0.034,0.018),vec3<f32>(0.27,0.105,0.52),a.state.w>0.5);
    return project(tip,a.axis.w,vec4<f32>(col*(0.58+0.70*along),alpha),1u);
}

@vertex
fn cardiac_vs(@builtin(vertex_index) id:u32,@builtin(instance_index) iid:u32)->Projected {
    let a=ports[iid];
    // The first 72*10 quads form the sheet. Then 5 lanes * 4 strokes
    // with four body intervals and eight circumferential sides.
    let square=id/6u;
    let blood=square>=720u;
    if ((!blood && a.u.w<=0.0) || (blood && (a.v.w<=0.0 || a.state.x<=0.0 || a.state.y==0.0))) {
        var hidden:Projected;
        hidden.pos=vec4<f32>(2.0,2.0,2.0,1.0);
        return hidden;
    }
    let width=select(72u,8u,blood);
    let k=select(square,square-720u,blood);
    let corner=array<u32,6>(0u,1u,2u,2u,1u,3u)[id%6u];
    let row=k/width;
    let i=(k%width+(corner&1u))%width;
    let j=(corner>>1u);
    if (blood) { return streak(a,((row/4u)*5u+row%4u+j)*width+i); }
    return leaflet(a,(row+j)*width+i);
}

@fragment
fn cardiac_fs(in:Projected)->@location(0) vec4<f32> {
    let n=cross(dpdx(in.world),dpdy(in.world));
    if (in.colour.w<=0.002 || ign(in.pos.xy)>=in.colour.w) { discard; }
    let lit=shade(in.colour.rgb,n,in.world,0.0);
    let colour=select(lit,mix(lit,in.colour.rgb,0.68),in.flow==1u);
    return vec4<f32>(encode(colour),1.0);
}
