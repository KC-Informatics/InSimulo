// Longitudinal optical section through a tracked VL fibre. Distances in nm.
// The nearest filament plane is in focus. Analytic cylinders, helical beads
// and tapered motor domains share a common scale, including at the L4 handoff.
fn sarc_seed(p: vec2<f32>) -> f32 {
    let q = fract(vec3<f32>(p.x,p.y,p.x) * vec3<f32>(0.1031,0.1030,0.0973));
    let r = q + dot(q, q.yzx + 33.33);
    return fract((r.x+r.y)*r.z);
}
fn sarc_mask(d:f32, r:f32, aa:f32)->f32 {
    return 1.0-smoothstep(r-aa,r+aa,d);
}
fn sarc_round(d:f32, r:f32) -> f32 {
    let k=clamp(d/r,-1.0,1.0);
    let n=sqrt(max(0.,1.-k*k));
    return 0.27+0.6*n+0.21*k+0.4*pow(max(0.,0.87*n+0.49*k),14.);
}
fn sarc_link(p:vec2<f32>,a:vec2<f32>,b:vec2<f32>) -> f32 {
    let v=b-a;
    return length(p-a-v*clamp(dot(p-a,v)/max(0.001,dot(v,v)),0.,1.));
}

@fragment
fn fs_sarcomere(in:BOut)->@location(0) vec4<f32>{
    let view=fr.sarc[0];   // width nm, aspect, optical weight, sarcomere nm
    let cycle=fr.sarc[1];  // phase, duty, Ca normalised, activation
    let geom=fr.sarc[2];   // thick half, thin length, bare half, crown pitch
    let axis=fr.sarc[3].xy;
    let plane=in.ndc*vec2<f32>(1.,1./view.y)*view.x*0.5;
    let xy=vec2<f32>(dot(plane,axis),dot(plane,vec2<f32>(-axis.y,axis.x)))+fr.sarc[3].zw;
    let aa=max(0.045,0.59*fwidth(plane.x));
    let period=view.w;
    // Separate 1.05 um myofibrils containing 25 rows of the A-band lattice.
    let row=floor(xy.y/42.+0.5);
    let bundle=floor((row+12.)/25.);
    let local=xy.y-row*42.;
    let side=select(-1.,1.,local>=0.);
    let r=abs(local);
    let radial=(xy.y-bundle*1050.)/525.;
    let shade=0.66+0.34*sqrt(max(0.,1.-radial*radial));
    let j=sarc_seed(vec2<f32>(bundle,12.));
    let along=xy.x+select(105.*(j-0.5),0.,bundle==0.);
    let unit=floor(along/period+0.5);
    let x=abs(along-unit*period);
    let z=period*0.5-x;
    let a=1.-smoothstep(geom.x-aa,geom.x+aa,x);
    let thin=1.-smoothstep(geom.y-aa,geom.y+aa,z);
    let bare=smoothstep(geom.z-aa,geom.z+aa,x);
    let expand=1.-smoothstep(3000.,10000.,view.x);
    let bands_rgb=mix(vec3<f32>(0.57,0.21,0.17),vec3<f32>(0.28,0.055,0.07),a);
    var col=mix(bands_rgb,vec3<f32>(0.038,0.015,0.032),expand)*shade;
    col+=thin*vec3<f32>(0.018,0.042,0.057);
    let jitter=0.94+0.1*sarc_seed(vec2<f32>(row,unit));
    // Staggered layer behind the section, softened to keep contacts readable.
    let rear=sarc_mask(abs(r-12.),5.,aa+3.);
    col+=rear*(a*vec3<f32>(0.072,0.021,0.018)+thin*vec3<f32>(0.01,0.023,0.028));
    let tint=vec3<f32>(0.80,0.16,0.065)*jitter;
    let braid=sin(x*0.43939+row*1.71);
    let thickR=7.5+0.35*braid;
    let shaft=tint*(0.91+0.09*braid)*sarc_round(local,thickR);
    col=mix(col,shaft,a*sarc_mask(r,thickR,aa));
    // The phase of both actin strands is referenced to the moving Z disc.
    let az=z*(6.2831853/72.)+(row+0.5*side)*1.91;
    let bead=fract(z/5.5+0.5)-0.5;
    let filamentR=3.6+0.46*cos(bead*6.2831853);
    let helix=sin(az);
    let d=21.-r;
    let act=vec3<f32>(0.095,0.68,0.79)*(0.86+0.14*helix)*sarc_round(d,filamentR);
    col=mix(col,act,thin*sarc_mask(d,filamentR,aa));
    col+=thin*vec3<f32>(0.16,0.28,0.24)*sarc_mask(abs(d-abs(helix)*2.35),0.65,aa);
    // One projected S1 per crown per face. The azimuthal lattice is not
    // a tomographic reconstruction. Independent, repeatable phase offsets.
    if(view.x<6200. && x>=geom.z-8. && x<geom.x+8.){
        let crown=floor((x-geom.z)/geom.w);
        let root=geom.z+(crown+0.5)*geom.w;
        let id=vec2<f32>(crown+unit*131.+select(0.,57.,along<unit*period),2.*row+side*0.5);
        let seed=sarc_seed(id);
        let clock=fract(cycle.x+seed);
        let reachable=root>=period*0.5-geom.y && root<geom.x && root>=geom.z;
        let duty=select(0.,cycle.y,reachable);
        let phase=clock/max(0.00001,duty);
        let bound=clock<duty;
        let swing=clamp((phase-0.20)/0.65,0.,1.);
        let recover=clamp((clock-duty)/max(0.01,1.-duty),0.,1.);
        let reach=select((1.-smoothstep(0.,0.15,recover))+smoothstep(0.88,1.,recover),1.,bound);
        let extension=select(0.,reach,reachable && duty>0.00001);
        let drive=select(1.-smoothstep(0.12,0.76,recover),swing,bound);
        let shift=(0.5-drive)*fr.sarc[4].x;
        let tip=vec2<f32>(mix(3.6+sin(6.2831853*clock),shift,extension),mix(10.4+0.7*seed,16.,extension));
        let q=vec2<f32>(x-root,r);
        let hinge=vec2<f32>(tip.x*0.64-0.78,mix(8.3,12.3,extension));
        let lever=min(sarc_link(q,vec2<f32>(0.,5.6),hinge),sarc_link(q,hinge,tip));
        let bulb=length((q-tip)*vec2<f32>(0.83,1.05));
        let gold=mix(vec3<f32>(0.74,0.26,0.084),vec3<f32>(1.,0.77,0.21),extension);
        let visibility=(1.-smoothstep(2200.,6200.,view.x))*select(0.,1.,root>=geom.z && root<geom.x);
        col=mix(col,gold*(1.12-0.47*min(lever,1.)),sarc_mask(lever,1.12,aa)*visibility);
        let shine=exp(-0.52*dot(q-tip-vec2<f32>(-0.6,0.65),q-tip-vec2<f32>(-0.6,0.65)));
        col=mix(col,gold*(1.-0.15*bulb)+shine*vec3<f32>(0.67,0.66,0.42),sarc_mask(bulb,2.42,aa)*visibility);
    }
    // Crosslinks at the M line and corrugated Z discs shared by two sarcomeres.
    let zband=abs(z-5.*cos(xy.y*0.15));
    col=mix(col,vec3<f32>(0.82,0.51,0.35)*shade,0.68*sarc_mask(x,14.,aa));
    col=mix(col,vec3<f32>(0.91,0.80,0.59),0.9*sarc_mask(x,2.5,aa));
    col=mix(col,vec3<f32>(0.42,0.24,0.65)*shade,0.87*sarc_mask(zband,37.,aa));
    col+=vec3<f32>(0.45,0.43,0.53)*sarc_mask(abs(zband-22.),5.,aa);
    let edge=525.-abs(xy.y-bundle*1050.);
    col=mix(vec3<f32>(0.078,0.021,0.041),col,smoothstep(7.,21.+aa,edge));
    col*=0.96+0.08*cycle.z-0.13*dot(in.ndc,in.ndc);
    return vec4<f32>(encode(col),view.z);
}

// The analytic optical section above remains a diagram fallback. The
// anchored path uses a three-dimensional cloud of oriented ellipsoids.
// Solve the orthographic ray/quadric intersection in viewport-width units.
// A real fragment depth makes occlusion independent of instance order.
@fragment
fn fs_cell_bath(input:BOut) -> @location(0) vec4f {
    let radial = dot(input.ndc, input.ndc);
    return vec4f(encode(mix(vec3f(0.052,0.079,0.112),vec3f(0.013,0.021,0.043),
        smoothstep(0.,2.,radial))),fr.sarc[0].z);
}
struct CellOut {
    @builtin(position) pos: vec4f,
    @location(0) offset: vec2f,
    @location(1) @interpolate(flat) c: vec3f,
    @location(2) @interpolate(flat) a: vec3f,
    @location(3) @interpolate(flat) b: vec3f,
    @location(4) @interpolate(flat) d: vec3f,
    @location(5) @interpolate(flat) rgb: vec3f,
}
@vertex
fn vs_cell_ellipsoid(@builtin(vertex_index) vi:u32,
    @location(2) c:vec4f,@location(3) x:vec4f,@location(4) y:vec4f,
    @location(5) z:vec4f,@location(6) color:vec4f)->CellOut {
    var o:CellOut;
    let quad=array<vec2f,6>(vec2f(-1.,-1.),vec2f(1.,-1.),vec2f(1.,1.),
        vec2f(-1.,-1.),vec2f(1.,1.),vec2f(-1.,1.));
    let halfsize=sqrt(x.xy*x.xy+y.xy*y.xy+z.xy*z.xy);
    o.offset=quad[vi]*halfsize;
    o.pos=vec4f((c.xy+o.offset)*vec2f(2.,2.*fr.sarc[0].y),0.5,1.);
    // Cofactor inverse supports a single transported (even sheared) parent basis.
    let det=dot(x.xyz,cross(y.xyz,z.xyz));
    o.a=cross(y.xyz,z.xyz)/det;
    o.b=cross(z.xyz,x.xyz)/det;
    o.d=cross(x.xyz,y.xyz)/det;
    o.c=c.xyz;
    o.rgb=color.xyz;
    return o;
}
struct CellFragment {
    @builtin(frag_depth) depth:f32,
    @location(0) color:vec4f,
}
@fragment
fn fs_cell_ellipsoid(o:CellOut)->CellFragment {
    let q=vec3f(dot(o.a.xy,o.offset),dot(o.b.xy,o.offset),dot(o.d.xy,o.offset));
    let ray=vec3f(o.a.z,o.b.z,o.d.z);
    let a=dot(ray,ray);
    let closest=-dot(q,ray)/a;
    let foot=q+closest*ray;
    let delta=1.-dot(foot,foot);
    if delta<=0. {discard;}
    let t=closest+sqrt(delta/a);
    let hit=q+ray*t;
    let normal=normalize(o.a*hit.x+o.b*hit.y+o.d*hit.z);
    let l=normalize(vec3f(-0.43,0.58,0.82));
    let rim=pow(1.-clamp(normal.z,0.,1.),3.);
    let gloss=pow(max(0.,dot(normal,normalize(l+vec3f(0.,0.,1.)))),28.);
    let height=o.c.z+t;
    let haze=clamp(-1.15*height,0.,0.56);
    let light=o.rgb*(0.28+0.7*max(0.,dot(l,normal)))+vec3f(0.32*gloss)+rim*vec3f(0.05,0.095,0.13);
    var f:CellFragment;
    if o.rgb.x>2. {
        f.depth=1.;
        f.color=vec4f(0.23,1.,0.89,fr.sarc[0].z);
        return f;
    }
    f.depth=0.5+0.48*tanh(height*1.8);
    f.color=vec4f(encode(mix(light,vec3f(0.055,0.089,0.13),haze)),fr.sarc[0].z);
    return f;
}
