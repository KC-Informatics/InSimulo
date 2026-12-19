// kc-body anatomy renderer. One draw per mesh; instance = per-mesh placement (camera-relative, scaled by 1/d), colour,
// fade band and highlight. Two entry-point pairs: opaque (dithered cross-fade / cutaway fade, no blending, no sorting)
// and ghost (thin translucent shell, premultiplied blend, rim weighted).

struct VOut {
    @builtin(position) pos: vec4<f32>,
    @location(0) nrm: vec3<f32>,
    @location(1) wpos: vec3<f32>,
    @location(2) col: vec4<f32>,
    @location(3) @interpolate(flat) band: vec2<f32>,
    @location(4) @interpolate(flat) misc: vec2<f32>,   // x: highlight, y: 1 = skin material (tint from the site table)
    @location(5) gloss: f32,
    @location(8) @interpolate(flat) eye: f32, // iris, pupil, sclera, clear cornea, inner cheek
    @location(7) rest: vec3<f32>,
    @location(6) surf: vec4<f32>,                        // skin: furrow spacing (mm), depth (um), roughness m of the site
};

@vertex
fn vs(@location(0) p: vec3<f32>, @location(1) n_in: vec3<f32>,
      @location(2) i0: vec4<f32>, @location(3) i1: vec4<f32>, @location(4) i2: vec4<f32>, @location(5) i3: vec4<f32>) -> VOut {
    var w = i0.xyz + p * i0.w;
    var n = n_in;
    // A negative mode denotes static stage geometry. Transform the centred
    // mesh and normals back into the moving trunk frame like its origin.
    if (i3.x < -0.5) {
        let s = i3.y;
        let c = i3.z + 1.0;
        w = i0.xyz + vec3<f32>(p.x, c*p.y-s*p.z, s*p.y+c*p.z) * i0.w;
        n = vec3<f32>(n.x, c*n.y-s*n.z, s*n.y+c*n.z);
    }
    let rest = fr.focus.xyz + w * fr.focus.w;
    if (i3.x > 0.5 && pose_on()) {
        // seated on the bike: the instance's pose mode (common.wgsl pose_vertex), in body space and back to render space
        let muscle = muscle_vertex(fr.focus.xyz + w * fr.focus.w, n_in, i3.y);
        let q = pose_vertex(muscle.p, muscle.n, i3.x);
        w = (q.p - fr.focus.xyz) / fr.focus.w;
        n = q.n;
    }
    if (i2.w > 1.5) {
        // heart beat: 2 = heart mesh, 3 = vessel (follows near the heart only)
        w += heart_disp(fr.focus.xyz + w * fr.focus.w, i2.w > 2.5) / fr.focus.w;
    }
    if (i3.z > 0.5 && fr.breath[1].x > 0.) {
        w += breath_disp(rest) / fr.focus.w;
    }
    let skin = i2.w > 0.5 && i2.w < 1.5;
    var o: VOut;
    o.pos = fr.view_proj * vec4<f32>(w, 1.0);
    o.wpos = w;
    o.rest = rest;
    o.eye = i3.w;
    o.gloss = 0.0;
    o.surf = vec4<f32>(0.0, 0.0, 0.4, 0.0);
    if (skin) {
        // skin: the normal's length carries the body sites, 1 + a + 21 b + 441 q (strongest site, second site, blend 0..16 / 32);
        // the blended tint interpolates smoothly over a triangle, so site borders are gradients
        let len = length(n);
        let code = u32(max(round(len - 1.0), 0.0));
        let sa = min(code % 21u, 20u);
        let sb = min((code / 21u) % 21u, 20u);
        let q = f32(min(code / 441u, 16u)) / 32.0;
        let t = mix(fr.tint[sa], fr.tint[sb], q);
        o.nrm = n / max(len, 1e-6);
        o.col = vec4<f32>(t.rgb, i1.a);
        o.gloss = t.a;
        o.surf = mix(fr.surf[sa], fr.surf[sb], q);
    } else {
        // -1: the skin coloured by an overlay (gene expression): the instance colour, the normal without its site code
        o.nrm = select(n, n / max(length(n), 1e-6), i2.w < -0.5);
        o.col = i1;
    }
    o.band = i2.xy;
    o.misc = vec2<f32>(i2.z, select(select(0., -1., i2.w < -0.5), 1., skin));
    return o;
}



// Vector trim. Distances for the letters are in ems with +y upwards.
// One glyph per fragment, independent of viewport and texture resolution.
fn kcSegment(p: vec2f, a: vec2f, b: vec2f) -> f32 {
    let d = b - a;
    return length(p - a - d * clamp(dot(p-a,d) / dot(d,d),0.,1.));
}

fn kcBox(p: vec2f, halfSize: vec2f, r: f32) -> f32 {
    let q = abs(p) - halfSize + r;
    return length(max(q,vec2f(0.))) + min(max(q.x,q.y),0.) - r;
}

fn kcLetter(i: i32, p: vec2f) -> f32 {
    let x = p.x;
    let y = p.y;
    let stem = kcBox(p+vec2f(.294,0.),vec2f(.075,.5),0.);
    let cap = abs(y)-.5;
    let bowl = abs(kcBox(p,vec2f(.339,.425),.318))-.075;
    switch i {
        case 0: { // K
            let k = min(kcSegment(p,vec2f(-.27,-.10),vec2f(.326,.485)),
                        kcSegment(p,vec2f(-.069,.09),vec2f(.344,-.49)));
            return min(stem,max(cap,k-.085));
        }
        case 1,11: { return max(bowl,min(x-.076,.186-abs(y))); } // C
        case 2,10: { return kcBox(p,vec2f(.083,.5),0.); } // I
        case 3: { // N
            return min(kcBox(vec2f(abs(x)-.30,y),vec2f(.075,.5),0.),
                       max(cap,kcSegment(p,vec2f(-.30,.46),vec2f(.30,-.46))-.072));
        }
        case 4: { // F
            return min(stem,min(kcBox(p-vec2f(-.018,.425),vec2f(.347,.075),0.),
                                kcBox(p-vec2f(-.040,.033),vec2f(.288,.070),0.)));
        }
        case 5: { return bowl; } // O
        case 6: { // R
            let b = abs(kcBox(vec2f(max(x,.035)-.035,y-.196),vec2f(.235,.229),.229))-.075;
            return min(stem,min(max(b,-.30-x),max(cap,kcSegment(p,vec2f(.008,-.035),vec2f(.311,-.489))-.079)));
        }
        case 7: { // M
            let a = vec2f(abs(x),y);
            return min(kcBox(a-vec2f(.354,0.),vec2f(.072,.5),0.),
                       max(cap,kcSegment(a,vec2f(.346,.443),vec2f(0.,-.094))-.080));
        }
        case 8: { // A
            let d = kcSegment(vec2f(abs(x),y),vec2f(.012,.455),vec2f(.373,-.50));
            return max(cap,min(d-.079,kcBox(p+vec2f(0.,.178),vec2f(.248,.067),0.)));
        }
        case 9: { // T
            return min(kcBox(p,vec2f(.076,.50),0.),kcBox(p-vec2f(0.,.425),vec2f(.381,.075),0.));
        }
        default: { // S, two open bowls and a sloping spine
            let q = select(-p,p,y>=0.);
            let arc = abs(length(vec2f((q.x+.012)*.747,q.y-.236))-.19)-.074;
            let cut = min(.282-q.y,q.x+.055);
            let spine = kcSegment(p,vec2f(-.160,.073),vec2f(.160,-.073))-.075;
            return min(max(arc,cut),spine);
        }
    }
}

// KC INFORMATICS, 13 glyphs with optical spacing and a node separator.
// Six repeats put a word at both poles. Seven leave a rear gap for the crest.
fn kcWord(u: f32, y: f32) -> f32 {
    if (abs(u)>7.4) {
        return min(length(vec2f(abs(u)-8.4,y))-.146,
                   min(length(vec2f(abs(u)-7.94,y))-.084,max(abs(y)-.032,7.94-abs(u))));
    }
    let t = u+6.82;
    let index = i32(round(t-select(0.,.64,t>1.82)));
    if (index<0 || index>12) { return 2.; }
    return kcLetter(index,vec2f(t-f32(index)-select(0.,.64,index>=2),y));
}

// Linear-light equivalents of markGradient (#7BE7E1, #87A9FF, #A8D8B9).
fn kcGradient(t: f32) -> vec3f {
    let a = vec3f(.198,.799,.753);
    let b = vec3f(.242,.397,1.);
    let c = vec3f(.392,.687,.485);
    return mix(mix(a,b,clamp(t/.48,0.,1.)),c,clamp((t-.48)/.52,0.,1.));
}

fn kcNodes(p: vec2f, a: vec2f, b: vec2f, c: vec2f, d: vec2f, aa: f32) -> f32 {
    let dots = min(min(length(p-a)-11.,length(p-b)-11.),min(length(p-c)-10.,length(p-d)-11.));
    let link = min(kcSegment(p,a,b),min(kcSegment(p,b,c),kcSegment(p,c,d)))-3.5;
    return max(1.-smoothstep(-aa,aa,dots),.68*(1.-smoothstep(-aa,aa,link)));
}

// KC Informatics mark, homepage-v2/assets/kc-informatics-mark.svg.
// Adapt the 512-unit paths as analytic strokes. SVG coordinates have +y down.
fn kcBadge(base: vec3f, uv: vec2f, size: f32, pitch: f32, shine: f32) -> vec3f {
    if (max(abs(uv.x),abs(uv.y)) > size*.58+pitch) { return base; }
    let p = vec2f(256.,258.) + uv*vec2f(356.,-356.)/size;
    let aa = clamp(.66*pitch*356./size,1.,32.);
    let plate = kcBox(p-vec2f(256.,258.),vec2f(174.),74.);
    let glint = kcGradient(dot(p-vec2f(70.,76.),vec2f(372.,360.))/267984.);
    let ink = vec3f(.00243,.00561,.01033);
    var crest = mix(ink,glint*shine,1.-smoothstep(4.-aa,4.+aa,abs(plate)));
    let top = kcNodes(p,vec2f(126,134),vec2f(193,108),vec2f(272,130),vec2f(343,108),aa);
    let bot = kcNodes(p,vec2f(118,383),vec2f(190,349),vec2f(272,374),vec2f(361,338),aa);
    crest = mix(crest,glint*shine,max(top,bot));
    let stem = kcBox(p-vec2f(159.,254.),vec2f(19.,80.),0.);
    let arms = min(kcSegment(p,vec2f(160,284),vec2f(277,161))-18.,
                   kcSegment(p,vec2f(210,257),vec2f(284,347))-19.);
    let k = min(stem,max(arms,abs(p.y-254.)-80.));
    let ring = abs(length((p-vec2f(314.6,254.1))*vec2f(1.068,1.))-64.)-18.;
    let c = max(ring,min(p.x-320.,30.-abs(p.y-254.)));
    crest = mix(crest,vec3f(.922,.965,1.)*shine,1.-smoothstep(-aa,aa,k));
    crest = mix(crest,vec3f(.474,.905,.863)*shine,1.-smoothstep(-aa,aa,c));
    return mix(base,crest,1.-smoothstep(4.-aa,4.+aa,plate));
}

fn kcThread(s: f32, radius: f32, aa: f32) -> f32 {
    return 1.-smoothstep(radius-aa,radius+aa,abs(s));
}

// Elliptic cross sections, with a first-order arc-length correction. The
// positive tangent is +X on the front, -Z on the left and -X on the back.
// At the two poles flatten the mapping so spinal relief cannot stretch KC.
fn kcTurn(p: vec3f, female: bool, top: bool) -> f32 {
    let radius = select(select(vec2f(.179,.147),vec2f(.173,.135),female),vec2f(.158,.133),top);
    let planar = vec2f(p.x+select(.003,.006,female),p.z+select(-.002,.060,female))/radius;
    let dz = sqrt(max(.01,1.-planar.x*planar.x));
    let z = mix(select(-dz,dz,planar.y>0.),planar.y,smoothstep(.25,.78,abs(planar.x)));
    let a = atan2(planar.x,z);
    let correction = .5*(radius.x-radius.y)/(radius.x+radius.y);
    return (a+correction*sin(2.*a))*.15915494309;
}

// Compression knit and inlaid jacquard. Pixel footprint is evaluated before
// the fragment discard to filter grazing surfaces as well as distant views.
fn sportswear(o: VOut, skin: vec3f, footprint: f32, g: vec4f) -> vec3f {
    let p = o.rest;
    let pixel = fr.params.z*length(fr.cam.xyz-o.wpos)*fr.focus.w;
    let pitch = clamp(footprint,pixel,5.*pixel);
    let aa = clamp(.63*pitch,.00007,.004);
    if (g.x < -aa) { return skin; }
    let female = fr.wardrobe.y>.5;
    let top = female && p.y>1.;
    let x = p.x+select(.003,.006,female);
    let turns = kcTurn(p,female,top);
    let width = select(select(.034,.030,female),.028,top);
    let belt = 1.-smoothstep(width-aa,width+aa,g.y);
    let side = smoothstep(-aa,aa,g.z);
    let v = normalize(fr.cam.xyz-o.wpos);
    let key = normalize(-fr.fwd.xyz*.68-fr.right.xyz*.55+fr.up.xyz*.73);
    let fill = normalize(-fr.fwd.xyz*.43+fr.right.xyz*.82+fr.up.xyz*.31);
    // Preserve measured front relief. The fabric bridges the two narrow
    // folds with an elliptical support surface and retains the mesh normal
    // on exposed convex areas. Neither the mesh nor its pick surface moves.
    let lined = (1.-smoothstep(.044,.110,abs(x)))*g.w*select(1.,0.,top);
    var n0 = o.nrm;
    if (female && lined>0.) {
        let broad = normalize(vec3f(4.5*x,-.14,1.));
        n0 = normalize(mix(o.nrm,broad,.995*lined));
    } else if (lined>0.) {
        let q = vec2f(x/.058,(p.y-.821)/.067);
        let dome = exp(-.5*dot(q,q));
        let support = normalize(vec3f(4.5*x+.67*q.x*dome,-.20+.58*q.y*dome,1.));
        let bridge = 1.-smoothstep(.30,.90,dot(o.nrm,support));
        let weight = mix(.30,.86,bridge)*lined;
        n0 = normalize(mix(o.nrm,support,weight));
    }
    let lift = (1.-smoothstep(.00048,.0014,pitch));
    let ribTilt = .043*sin(6.2831853*g.y/.00112)*(1.-smoothstep(.00023,.00053,pitch));
    let seamTilt = .15*sign(g.z)*kcThread(abs(g.z)-.00155,.001,aa)*lift;
    let n = normalize(n0 + vec3f(seamTilt*sign(x),ribTilt,0.));
    let eye = clamp(abs(dot(n,v)),0.,1.);
    let velvet = pow(1.-eye,2.45);
    let diffuse = .56+.86*max(0.,dot(n,key))+.39*max(0.,dot(n,fill));
    let spec = pow(max(0.,dot(n,normalize(key+v))),17.);
    let glint = .79+.19*spec+.12*velvet;

    // #080D14 carbon at the binding, #0C1420 main knit and #152233 inserts.
    let carbon = vec3f(.00243,.00402,.00699);
    let navy = vec3f(.00368,.00699,.01444);
    let graphite = vec3f(.00750,.0160,.03310);
    let edge = min(g.x,abs(g.y-width));
    let bound = kcThread(g.x,.0045,aa);
    let underarm = smoothstep(.042,.128,g.y);
    var base = mix(navy,graphite,side);
    base = mix(base,carbon,max(belt,bound));
    let face = vec3f(.012,.020,.032)*(.36+.52*max(0.,dot(n,key))+.22*underarm);
    var cloth = base*diffuse+face*(1.-.52*belt);
    cloth += vec3f(.035,.054,.079)*spec*.54 + vec3f(.072,.111,.157)*velvet;
    // Opposing wale and course directions plus perforations on side inserts.
    // Filter each frequency below its Nyquist limit to avoid moire.
    let repeatPhase = 6.2831853*vec2f(turns*698.,p.y/.00155);
    let course = sin(repeatPhase.x+sin(repeatPhase.y)*.43);
    let weave = (1.-smoothstep(.00025,.00065,pitch))*(.075*course+.050*cos(repeatPhase.y));
    let mesh = (1.-smoothstep(.00046,.00105,pitch))*side*
               smoothstep(.40,.93,cos(repeatPhase.x*.57)*cos(repeatPhase.y*.65));
    let rib = (1.-smoothstep(.00020,.00053,pitch))*cos(6.2831853*g.y/.00112);
    cloth *= 1.+mix(weave-.24*mesh,.15*rib,belt);

    // Curved front gusset and side seams. Paired dark and bright shoulders
    // model the raised double needle edge around each recessed seam.
    let inseam = abs(x)-(.056+.029*smoothstep(.04,.097,g.y)-.046*smoothstep(.102,.22,g.y));
    let liner = select(1.,0.,top)*g.w*(1.-belt);
    let seam = min(min(abs(g.z),abs(g.y-width)),abs(g.x-.004));
    let trench = max(kcThread(seam,.0014,aa),liner*kcThread(inseam,.0011,aa));
    let roll = max(kcThread(seam-.00195,.00065,aa),liner*kcThread(inseam-.0017,.0006,aa));
    cloth = cloth*(1.-.52*trench)+vec3f(.018,.028,.042)*roll*(.44+.53*spec);
    let stitch = (.70+.30*sin(g.y*1850.)*(1.-smoothstep(.00045,.00125,pitch)));
    let lock = kcThread(abs(g.z)-.0028,.00035,aa)*stitch*(1.-belt);
    let trim = kcGradient(.49+.44*sin(turns*12.56637+g.y*18.));
    let line = kcThread(g.z,.00068,aa)*(1.-belt);
    let welting = kcThread(min(g.y,width-g.y)-.0022,.00060,aa)*belt;
    let tape = kcThread(g.x-.00155,.00032,aa)*(1.-belt);
    cloth = mix(cloth,trim*glint,clamp(.55*line+.80*welting+.30*tape+.16*lock,0.,1.));

    if (belt>0.) {
        let repeats = select(7.,6.,female);
        let flankLogo = !female && abs(turns)>.36;
        let u = (fract(turns*repeats+.5)-.5)*16.8*select(1.,1.085,flankLogo);
        let height = select(select(.012,.0115,female),.0106,top);
        let isPatch = flankLogo && abs(u)>7.38;
        let em = (g.y-width*.5)*select(-1.,1.,top)/height;
        let d = kcWord(u,em);
        let filterWidth = clamp(aa/height,.01,.23);
        let printed = (1.-smoothstep(-filterWidth,filterWidth,d))*(1.-smoothstep(.0018,.0045,pitch));
        let yarn = mix(vec3f(.77,.84,.925),trim,select(.10,.76,u< -5.3 || abs(u)>7.4));
        cloth = mix(cloth,yarn*glint,select(.95*printed*belt,0.,isPatch));
    }

    if (top) {
        if (g.w>.90) {
            cloth = kcBadge(cloth,vec2f(x-.073,(p.y-1.231)*1.16),.044,pitch,glint);
        } else if (g.w<.10) {
            cloth = kcBadge(cloth,vec2f(-x,p.y-1.275),.033,pitch,glint);
        }
    } else if (!female) {
        if (g.w>.84) {
            cloth = kcBadge(cloth,vec2f((x-.093)*1.06,p.y-.944),.038,pitch,glint);
        } else if (g.w<.10) {
            cloth = kcBadge(cloth,vec2f(-x,width*.5-g.y),.022,pitch,glint);
        }
    }
    return mix(skin,cloth,smoothstep(-aa,aa,g.x)*fr.wardrobe.x);
}

struct SkinSurface {
    colour: vec3f,
    normal: vec3f,
}

// Carry the rest-space height slope through the screen-space Jacobian into
// the posed tangent plane. This changes lighting only, with no extra shell.
fn chestSurface(o: VOut, rx: vec3f, ry: vec3f, wx: vec3f, wy: vec3f) -> SkinSurface {
    let p = o.rest;
    if (fr.areola.w==0. || abs(p.y-1.363)>.018 || abs(abs(p.x-.0025)-.1025)>.018) {
        return SkinSurface(o.col.rgb,o.nrm);
    }
    let uv = chestLocal(p);
    let r = chestRadius(uv);
    if (r>1.28) { return SkinSurface(o.col.rgb,o.nrm); }
    let pixels = max(length(rx),length(ry));
    let aa = min(.16,pixels/.011);
    let grain = vnoise(p*550.,82u)*(1.-smoothstep(.00055,.0016,pixels));
    let area = 1.-smoothstep(.77-aa,1.10+aa,r+.045*grain);
    let d2 = dot(uv,uv);
    let peak = exp(-.5*d2/2.56e-6);
    let soft = exp(-.5*d2/28.e-6);
    let core = 1.-smoothstep(.0019,.0034+pixels*.4,sqrt(d2));
    let tint = min(fr.areola.rgb*.94,o.col.rgb*vec3f(.94,.77,.75));
    let pigment = tint*(1.+grain*.055-.16*core-.06*soft);
    let colour = mix(o.col.rgb,pigment,area*.76);
    // Gaussian dome plus a central papilla (1.6 mm sigma). Reject grazing
    // singularities rather than amplifying subpixel slopes at a silhouette.
    let n = o.nrm;
    let det = dot(wx,cross(wy,n));
    if (abs(det)<1.e-13) { return SkinSurface(colour,n); }
    let g = -(peak*560.+soft*22.)*area;
    let hu = dot(uv,chestLocal(p+rx)-uv)*g;
    let hv = dot(uv,chestLocal(p+ry)-uv)*g;
    let slope = (hu*cross(wy,n)+hv*cross(n,wx))/det;
    let weight = (1.-smoothstep(.00085,.003,pixels))/max(1.,length(slope)*1.4);
    return SkinSurface(colour,normalize(n-slope*weight));
}

// Illustrative surface finish. Coordinates are frozen in the standing
// frame, in mm, even while pedalling or turning the head. No skin colour
// baked into the portrait. Only the loaded site's tint table is sampled.
fn soft_zone(q: vec2<f32>) -> f32 {
    return exp(-dot(q,q));
}

fn portrait_origin() -> vec3<f32> {
    return select(vec3<f32>(0.72,1723.66,93.57),vec3<f32>(-5.64,1557.75,18.38),fr.wardrobe.y>.5);
}

// Centre of each actual pupil, independent of the generic head midline.
fn pupil_delta(p: vec3<f32>) -> vec2<f32> {
    let left = p.x>0.;
    let m = select(vec2<f32>(-35.16,1724.06),vec2<f32>(36.97,1723.46),left);
    let f = select(vec2<f32>(-41.89,1558.06),vec2<f32>(32.01,1557.62),left);
    return p.xy-select(m,f,fr.wardrobe.y>.5);
}

// The lid arc matches the rest-space globe tangents of the two generic
// heads. Keep these functions in millimetres, including when articulated.
fn lid_height(dx: f32) -> f32 {
    let f = fr.wardrobe.y>.5;
    let a = (dx+1.)/select(12.6,13.7,f);
    return select(3.32,3.79,f)+select(.052,.087,f)*dx-4.42*a*a;
}

fn eye_lights(o: VOut, q: vec2<f32>, px: f32) -> f32 {
    let v = normalize(fr.cam.xyz-o.wpos);
    let u = q - 5.25*v.xy;
    // The tear film reflects a broad window with a smaller, high-radiance
    // source inside it. Fade the pair together below one projected pixel.
    let window = soft_zone((u-vec2f(-1.15,1.46))/vec2f(1.88,1.23));
    let key = soft_zone((u-vec2f(-1.56,1.57))/(vec2f(.43,.56)+px*.25));
    let pin = soft_zone((u-vec2f(-.65,1.69))/(.16+px*.24));
    let bounce = soft_zone((u-vec2f(2.41,-1.21))/(vec2f(.67,.23)+px*.29));
    return (.19*window+1.8*key+.92*pin+.42*bounce)*smoothstep(.18,.78,v.z)*(1.-smoothstep(.62,2.,px));
}

fn eye_finish(o: VOut, shaded: vec3<f32>, px: f32) -> vec3<f32> {
    let p = 1000.*o.rest;
    let q = pupil_delta(p);
    let r = length(q);
    let h = lid_height(q.x*sign(p.x));
    let shadow = .22+.78*smoothstep(-.35,4.6,h-q.y);
    var c = shaded;
    if (o.eye<1.5) {
        let angle = atan2(q.y,q.x);
        let t = smoothstep(1.68,5.24,r);
        let thread = sin(39.*angle+1.67*sin(7.*angle)+1.4*r);
        let fine = sin(93.*angle+3.*thread-r*2.3);
        let spoke = .30*thread*(1.-smoothstep(.13,.51,px))+.19*fine*(1.-smoothstep(.07,.25,px));
        let collarette = exp(-pow(abs(t-.24-.045*sin(17.*angle))*10.,2.));
        let tint = mix(vec3f(1.49,1.12,.81),vec3f(.65,1.15,1.39),t);
        let ring = 1.-.84*smoothstep(3.94-.22*px,4.97+.24*px,r+.065*thread);
        let glint = .46*soft_zone((q-vec2f(.64,-2.85))/vec2f(3.,1.41));
        c = mix(c,o.col.rgb,.76)*tint*(.73+.76*spoke+.26*collarette+.82*glint)*ring;
    } else if (o.eye>2.5) {
        let edge = smoothstep(5.,11.,r);
        c *= mix(vec3f(.48,.50,.52),vec3f(.36,.265,.26),edge);
        // Soften the transition from the sclera onto the dark limbus.
        c *= .16+.84*smoothstep(4.88,6.18,r);
        let meniscus = q.y+4.4-.023*pow(abs(q.x+1.),2.);
        c += vec3f(.11,.115,.12)*exp(-meniscus*meniscus/(.086+px*px));
    }
    c = c*shadow + vec3f(.44,.49,.54)*eye_lights(o,q,px);
    let anterior = smoothstep(0.,7.,p.z-portrait_origin().z);
    return mix(shaded,c,anterior*(1.-smoothstep(10.,13.,r)));
}

fn brow_line(x:f32, f:bool) -> f32 {
    let tail = max(x-45.,0.);
    let arch = select(14.9-.0048*(x-36.)*(x-36.),21.1-.008*(x-42.)*(x-42.),f);
    return arch-select(.025,.034,f)*tail*tail;
}

fn portrait_base(o: VOut) -> vec3<f32> {
    let p = o.rest*1000.;
    let q = p-portrait_origin();
    let f = fr.wardrobe.y>.5;
    let x = abs(q.x);
    let y = q.y;
    let front = smoothstep(-22.,7.,q.z);
    if (front<=0. || x>82. || y>61. || y< -139.) { return o.col.rgb; }
    let px = fr.params.z*length(fr.cam.xyz-o.wpos)*fr.focus.w;
    let texture = 1.-smoothstep(.00027,.00084,px);
    let brow = smoothstep(4.,12.,y)*(1.-smoothstep(31.,41.,y))*smoothstep(3.,11.,x)*(1.-smoothstep(60.,72.,x));
    let dyb=y-brow_line(x,f);
    let taper = smoothstep(11.,22.,x)*(1.-smoothstep(48.,61.,x));
    let weight=select(4.15,2.68,f)*(.48+.52*taper);
    let arch = exp(-dyb*dyb/(weight*weight))*taper;
    var c = mix(o.col.rgb,fr.tint[4].rgb,brow);
    c *= 1.-select(.68,.59,f)*arch;
    let eye = pupil_delta(p);
    let dx = eye.x*sign(p.x);
    let dy = eye.y-lid_height(dx);
    let width = 1.-smoothstep(10.,15.,abs(dx+1.));
    let lash = width*exp(-dy*dy/select(1.2,1.85,f));
    let fold = width*exp(-(dy-3.5)*(dy-3.5)/2.3);
    let socket = soft_zone(vec2f(dx/16.7,(eye.y-6.8)/7.9));
    c *= (1.-.73*lash-.19*fold)*mix(vec3f(1.),vec3f(.73,.58,.54),socket);
    let under_eye=soft_zone(vec2f(dx/15.,(eye.y+6.)/4.9));
    c *= mix(vec3f(1.),vec3f(.90,.815,.79),under_eye);
    // Local lower-lid contour, kept soft on the shaded side.
    let lower = eye.y + (4.4-.023*(dx+1.)*(dx+1.))-.075*dx;
    let edge_shadow=exp(-lower*lower/1.15)*width;
    c *= mix(vec3f(1.),vec3f(.81,.67,.64),edge_shadow);
    let wing_y = eye.y - (1.15+.23*(dx-12.));
    let wing = soft_zone(vec2f((dx-12.)/5.3,wing_y/1.51));
    let inner = soft_zone(vec2f((dx+13.)/3.6,(eye.y+1.3)/1.78));
    let lashbed=width*exp(-(dy-1.)*(dy-1.)/3.4);
    c *= 1.-select(.4,.66,f)*wing-.42*inner-.43*lashbed;
    let browShadow=soft_zone(vec2f(dx/20.,(dyb+2.)/4.3));
    c*=1.-select(.23,.13,f)*browShadow;
    if (f) {
        // A tapered lash root at the outer third, in the upper-lid frame.
        let line = exp(-pow(abs(dy-.23)/.76,2.)) * smoothstep(-11.,4.,dx);
        c *= 1.-.50*line*(1.-smoothstep(9.,14.,dx));
    }
    let bridge_side=soft_zone(vec2f((x-9.7+.10*y)/5.2,(y+14.)/20.5));
    c*=1.-.16*bridge_side;
    let ala = select(14.,13.,f);
    let sn = select(-50.,-48.,f);
    let recess = soft_zone(vec2f((x-9.3)/4.1,(y-sn-5.6)/2.67))*smoothstep(25.,32.,q.z)*(1.-smoothstep(39.,44.,q.z));
    let crease=soft_zone(vec2f((x-ala-.09*(y-sn))/1.93,(y-sn-6.)/6.));
    let nostril = soft_zone(vec2f((x-8.8)/4.6,(y-sn-5.4)/1.55));
    c *= 1.-.68*max(recess,nostril)-.21*crease;
    let under=soft_zone(vec2f(x/14.,(y-sn-.5)/3.5));
    c *= 1.-.22*under;
    let cheekbone=soft_zone(vec2f((x-51.)/21.,(y+21.-.24*(x-46.))/12.));
    let beneath=soft_zone(vec2f((x-52.)/19.,(y+40.-.47*(x-46.))/14.));
    c *= (1.+.079*cheekbone-.16*beneath);
    // Malar flush and bridge warmth vary relative to the selected tone.
    let warm = soft_zone(vec2f((x-40.)/22.,(y+24.-.25*(x-42.))/16.));
    c *= mix(vec3f(1.),vec3f(1.075,.835,.84),warm*select(.56,.9,f));
    let scatter = vnoise(o.rest*965.,871u)*texture;
    // Break up the very uniform diffuse colour with warm thin areas,
    // fading the small-scale variations using the projected pixel size.
    let thin=soft_zone(vec2f(x/18.,(y+35.)/20.));
    let variation=vnoise(o.rest*2320.,99u)*texture;
    c*=vec3f(1.022,.926,.916)*(1.+.052*scatter+.052*variation);
    c*=mix(vec3f(1.),vec3f(1.053,.88,.865),thin);
    // Cool the lower face at beard-bearing sites, without colouring
    // the vermilion or changing the selected scalp or beard style.
    if(!f) {
        let lower=smoothstep(41.,83.,-y+.37*x);
        let stubble=smoothstep(.05,.82,vnoise(o.rest*1550.,804u))*texture;
        c*=mix(vec3f(1.),vec3f(.795,.84,.89)*(1.-.15*stubble),lower);
    }
    // Tone-relative vermilion with the central tubercle between two peaks.
    let lip_y = y+select(71.7,68.2,f);
    if (abs(lip_y)<24. && x<40. && q.z>13.) {
        let a=x/select(28.4,26.4,f);
        let boundary=max(0.,1.-a*a);
        let bow=1.2*exp(-pow(abs(x-6.)/4.8,2.))-.98*exp(-x*x/15.);
        let top=(select(6.1,7.1,f)+bow)*pow(boundary,.72);
        let bottom=-select(8.3,10.4,f)*pow(boundary,.87);
        let taper = select(2.1,1.5,f)*smoothstep(6.,24.,x);
        let seam=lip_y-(taper+select(.35,.82,f)*(1.-exp(-x*x/15.)));
        let dist=min(top-lip_y+.68*a*a,lip_y-bottom-.47*a*a);
        let lip = smoothstep(-2.2,2.15,dist+.42*scatter)*(1.-smoothstep(.88,1.07,a));
        let edge = (1.-smoothstep(14.,23.,abs(lip_y)))*(1.-smoothstep(30.,40.,x))*smoothstep(17.,28.,q.z);
        let base = fr.tint[5].rgb;
        let rose=select(vec3f(.77,.52,.57),vec3f(.75,.42,.53),f);
        let ridges=vnoise(o.rest*vec3f(1400.,250.,520.),317u)*texture;
        let pigment=mix(base,fr.tint[6].rgb,.30)*rose*(1.+.105*ridges);
        let part=.53*exp(-seam*seam/2.35)*smoothstep(0.,.26,boundary);
        let vermilion=pigment*(1.-part)*(.92+.083*smoothstep(-.5,3.,-seam));
        c=mix(c,vermilion,edge*lip);
        c *= 1.-.13*soft_zone(vec2f((x-27.)/2.9,(lip_y-1.)/2.5))*edge;
    }
    c *= 1.-.13*soft_zone(vec2f(x/15.,(lip_y+15.)/3.95));
    let mask = (1.-smoothstep(62.,81.,x))*(1.-smoothstep(42.,60.,y))*smoothstep(-138.,-113.,y);
    return mix(o.col.rgb,c,front*mask);
}

// A directional soft box on the actual posed normals. Keep the warm
// grazing response local so body tones and chest shading are unchanged.
fn portrait_light(o: VOut, shaded: vec3f, base:vec3f) -> vec3f {
    let p=o.rest*1000.-portrait_origin();
    let f=fr.wardrobe.y>.5;
    let x=abs(p.x);
    let mask=smoothstep(-54.,-1.,p.z)*(1.-smoothstep(65.,84.,x))*
        smoothstep(-192.,-154.,p.y)*(1.-smoothstep(45.,75.,p.y));
    if(mask<=0.) {return shaded;}
    let n=normalize(o.nrm);
    let v=normalize(fr.cam.xyz-o.wpos);
    let l=normalize(-fr.fwd.xyz-.64*fr.right.xyz+.87*fr.up.xyz);
    let h=normalize(l+v);
    let key=dot(n,l);
    let wrap=clamp((vec3f(key)+vec3f(.55,.32,.24))/vec3f(1.55,1.32,1.24),vec3f(0.),vec3f(1.));
    let bridge=soft_zone(vec2f(x/5.,(p.y+17.)/22.));
    let bone=soft_zone(vec2f((x-50.)/15.,(p.y+21.)/10.));
    let brow=soft_zone(vec2f((x-34.)/20.,(p.y-16.)/6.));
    let dy=p.y+select(71.7,68.2,f);
    let lip=soft_zone(vec2f(x/18.,(dy+4.2)/4.6));
    let bow=soft_zone(vec2f((x-5.)/7.,(dy-7.)/2.3));
    let ndh=clamp(dot(n,h),0.,1.);
    // Filter subpixel pores. Vary lobe width and height together, retaining
    // broad diffuse light on the cheeks and a smaller moist lower lip lobe.
    let px = fr.params.z*length(fr.cam.xyz-o.wpos)*fr.focus.w;
    let grain = vnoise(o.rest*1620.,944u)*(1.-smoothstep(.0002,.00075,px));
    let power = 33.+9.*grain;
    var spec=pow(ndh,power)*(power/33.)*(.010+.037*bridge+.029*bone+.020*brow+.032*bow);
    spec += pow(ndh,56.)*.058*lip*(1.+.46*grain);
    if (f) {
        // Narrow humid rim along both peaks, broad lower vermilion reflection.
        let rim=soft_zone(vec2f((x-5.7)/5.3,(dy-7.8+.038*(x-6.)*(x-6.))/1.25));
        spec += (.051*rim+.039*lip)*pow(ndh,17.)*smoothstep(24.,34.,p.z);
    }
    let lower=-p.y+.24*x;
    let submental=smoothstep(95.,118.,lower)*(1.-smoothstep(16.,43.,p.z));
    let throat = smoothstep(104.,132.,lower)*(1.-smoothstep(132.,177.,-p.y));
    let jaw=smoothstep(86.,103.,lower)*(1.-smoothstep(103.,116.,lower));
    let sculpt=shaded*(.59+.19*clamp(key,0.,1.))+base*.313*wrap+vec3f(spec);
    // Interior creases should attenuate the specular term as well as
    // pigmentation. Use geometric depth to keep the lip corners soft.
    let seam = dy - select(2.1,1.5,f)*smoothstep(6.,24.,x)
        - select(.35,.82,f)*(1.-exp(-x*x/15.));
    let occlusion = (1.-smoothstep(1.65,4.,abs(seam)))*(1.-smoothstep(22.,30.,x))
        *(1.-smoothstep(31.,41.,p.z))*smoothstep(9.,23.,p.z);
    let q = pupil_delta(o.rest*1000.);
    let dx=q.x*sign(o.rest.x);
    let edge=abs(q.y-lid_height(dx));
    let eyelash=(1.-smoothstep(.75,2.1,edge))*(1.-smoothstep(10.,14.,abs(dx+1.)));
    let lash_shadow=select(.51,.66,f)*eyelash*smoothstep(4.,8.,p.z);
    let collar=1.-.36*submental-.10*throat+.046*jaw;
    // Broad directional studio contrast follows the normal. The sinuses
    // and temples remain softer than the cheekbone and frontal planes.
    let rollover=smoothstep(-.48,.81,key);
    let temple=soft_zone(vec2f((x-65.)/17.,(p.y-15.)/41.));
    let flank=1.-smoothstep(.065,.95,abs(dot(n,v)));
    let softbox=(.72+.34*rollover)*(1.-.20*temple-.065*flank);
    let key_shadow=1.-.36*(1.-smoothstep(-.83,-.24,n.y))*submental;
    let light=sculpt*collar*key_shadow*(1.-lash_shadow)*softbox;
    let oral=mix(light,base*vec3f(.37,.24,.24),.91*occlusion);
    // The narrow contact line is unlit even where the lip surface rolls
    // the soft box towards the camera. Keep its ends slightly upturned.
    let meet=exp(-seam*seam/1.5)*smoothstep(12.,23.,p.z)*(1.-smoothstep(23.,29.,x));
    // The open lip slit exposes a strip of the folded inner skin mesh.
    // Ambient occlusion follows the recessed surface, never the outer lip.
    let recess = (1.-smoothstep(17.,26.,p.z))*(1.-smoothstep(20.,29.,x))
        *(1.-smoothstep(9.,15.,abs(dy)))*smoothstep(-4.,3.,p.z);
    let cavity = mix(oral*(1.-.43*meet),base*vec3f(.092,.024,.031),recess);
    return mix(shaded,cavity,mask);
}


// Optical relief in rest millimetres. A field packs its exact spatial
// gradient in xyz and its scalar value in w. No fragment derivatives here.
fn ageStep(a:f32, b:f32, d:vec4f) -> vec4f {
    let t=clamp((d.w-a)/(b-a),0.,1.);
    return vec4f(d.xyz*(6.*t*(1.-t)/(b-a)), t*t*(3.-2.*t));
}
fn ageNot(x:vec4f) -> vec4f { return vec4f(-x.xyz,1.-x.w); }
fn ageMul(a:vec4f,b:vec4f) -> vec4f { return vec4f(a.xyz*b.w+b.xyz*a.w,a.w*b.w); }
fn ageBand(d:vec4f,l:f32,a:f32,b:f32,h:f32) -> vec4f {
    return ageMul(ageStep(l,a,d),ageNot(ageStep(b,h,d)));
}
// xyz is slope in mm/mm, w is linear ambient occlusion within the groove.
fn ageLine(d:vec4f, m:vec4f, sigma:f32, peak:f32, amount:f32, dx:vec3f, dy:vec3f) -> vec4f {
    if (m.w<=0. || amount<=0.) {return vec4f(0.);}
    let b=max(abs(dot(d.xyz,dx)),abs(dot(d.xyz,dy)));
    let variance=sigma*sigma+b*b/12.;
    if (b>=3.*sigma || d.w*d.w>12.25*variance) {return vec4f(0.);}
    let gain=amount*sigma*inverseSqrt(variance)*(1.-smoothstep(1.1*sigma,3.*sigma,b));
    let groove=gain*exp(-.5*d.w*d.w/variance);
    return vec4f(peak*groove*(m.w*d.w*d.xyz/variance-m.xyz),.05*m.w*groove);
}

fn ageSpot(uv:vec2f, px:f32, salt:u32) -> f32 {
    let level=fr.age_finish.y;
    if(level<=0.) {return 0.;}
    let cell=floor(uv/12.);
    let lattice=vec3i(vec2i(cell),0);
    let seed=rnd3(lattice,salt);
    let birth=smoothstep(seed.z-.03,seed.z+.03,level)*smoothstep(0.,.03,level);
    if (birth<=0.) {return 0.;}
    let shape=rnd3(lattice,salt^0x173f151bu);
    let delta=(uv-12.*cell-3.-6.*seed.xy)/vec2f(1.,.72+.28*shape.x);
    let radius=.5+1.7*shape.y;
    let feather=clamp(px,.18,.7);
    return birth*(1.-smoothstep(radius-feather,radius+feather,length(delta)))
        *(1.-smoothstep(radius,2.*radius,px));
}

// Match portrait_base's vermilion outline, including its feathered edge.
fn ageLip(q:vec3f,f:bool) -> f32 {
    let x=abs(q.x);
    let y=q.y+select(71.7,68.2,f);
    if (abs(y)>=24. || x>=40. || q.z<=13.) {return 0.;}
    let a=x/select(28.4,26.4,f);
    let boundary=max(0.,1.-a*a);
    let bow=1.2*exp(-pow(abs(x-6.)/4.8,2.))-.98*exp(-x*x/15.);
    let top=(select(6.1,7.1,f)+bow)*pow(boundary,.72);
    let bottom=-select(8.3,10.4,f)*pow(boundary,.87);
    let dist=min(top-y+.68*a*a,y-bottom-.47*a*a);
    return smoothstep(-2.,-1.,dist)*(1.-smoothstep(1.045,1.10,a));
}

// Metacarpal-3 frame. Columns are measured transverse, distal and dorsal axes.
fn ageHand(f:bool,left:bool) -> mat4x3f {
    if(f && left) {
        return mat4x3f(vec3f(.9223,.3779,.0807),vec3f(.3579,-.9142,.1901),
            vec3f(.1456,-.1464,-.9784),vec3f(398.05,852.95,-38.03));
    }
    if(f) {
        return mat4x3f(vec3f(-.7887,.6133,.0430),vec3f(-.5962,-.7801,.1897),
            vec3f(-.1499,-.1240,-.9809),vec3f(-398.50,850.21,-40.71));
    }
    if(left) {
        return mat4x3f(vec3f(.7780,.5826,-.2354),vec3f(.6216,-.7683,.1528),
            vec3f(-.0918,-.2652,-.9598),vec3f(440.02,904.94,-3.48));
    }
    return mat4x3f(vec3f(-.7643,.6180,-.1842),vec3f(-.6418,-.7567,.1244),
        vec3f(.0625,-.2133,-.9750),vec3f(-453.19,896.21,-4.82));
}

fn agedSkin(base:SkinSurface, rest:vec3f, rx:vec3f, ry:vec3f, wx:vec3f, wy:vec3f) -> SkinSurface {
    let p=1000.*rest;
    let q=p-portrait_origin();
    let f=fr.wardrobe.y>.5;
    let s=sign(q.x);
    let left=s>0.;
    let hand=abs(p.x)>300. && p.y>735. && p.y<1000.;
    if(!hand && (abs(q.x)>86. || q.y< -163. || q.y>60.)) {return base;}
    let dx=1000.*rx;
    let dy=1000.*ry;
    let px=max(length(dx),length(dy));
    if(px>5.) {return base;}
    let x=vec4f(s,0.,0.,abs(q.x));
    let y=vec4f(0.,1.,0.,q.y);
    let z=vec4f(0.,0.,1.,q.z);
    let strength=fr.age_skin;
    var relief=vec4f(0.);
    var warm=0.;
    var spot=0.;
    let salt=select(387u,649u,f);
    if(hand) {
        let frame=ageHand(f,p.x>0.);
        let offset=p-frame[3];
        let u=vec4f(frame[0],dot(offset,frame[0]));
        let v=vec4f(frame[1],dot(offset,frame[1]));
        let dorsal=vec4f(frame[2],dot(offset,frame[2]));
        let m=ageMul(ageMul(ageBand(u,-42.,-29.,27.,40.),ageBand(v,-48.,-35.,31.,48.)),ageStep(0.,5.,dorsal));
        if(m.w<=0.) {return base;}
        let path=v.w+.24*u.w+.65*sin(.27*u.w);
        let d=vec4f(v.xyz+u.xyz*(.24+.1755*cos(.27*u.w)),path-4.8*round(path/4.8));
        relief=ageLine(d,m,.34,.052,strength.x,dx,dy);
        warm=m.w;
        spot=m.w*ageSpot(vec2f(u.w,v.w),px,salt+select(10u,20u,p.x>0.));
    } else if(q.y< -108.) {
        let c3=select(vec3f(-3.21,1620.94,1.74),vec3f(-10.84,1459.53,-61.96),f);
        let c7=select(vec3f(-4.07,1552.34,-22.14),vec3f(-5.57,1401.86,-99.11),f);
        let k=(c7-c3)/(c7.y-c3.y);
        let r=p-(c3+k*(p.y-c3.y));
        let m=ageMul(ageBand(y,-163.,-148.,-121.,-108.),
            ageMul(ageBand(vec4f(0.,-k.z,1.,r.z),10.,25.,95.,115.),
                ageNot(ageStep(48.,72.,sign(r.x)*vec4f(1.,-k.x,0.,r.x)))));
        let t=q.y+.002*r.x*r.x;
        let d=vec4f(.004*r.x,1.-.004*r.x*k.x,0.,t+select(128.,144.,t< -136.));
        relief=ageLine(d,m,.80,.10,strength.x,dx,dy);
    } else {
        let front=ageMul(ageStep(-22.,7.,z),ageNot(ageStep(72.,83.,x)));
        if(q.z<= -38. || q.y< -91.) {return base;}
        let lip=ageLip(q,f);
        if(lip>=1.) {return base;}
        let brow=vec4f(-s*(select(-.0096*(x.w-36.),-.016*(x.w-42.),f)
            -select(.05,.068,f)*max(x.w-45.,0.)),1.,0.,y.w-brow_line(x.w,f));
        let browClear=ageNot(ageMul(ageBand(x,8.,15.,53.,65.),ageBand(brow,-7.,-4.,3.,6.)));
        let eye=pupil_delta(p);
        let lid=lid_height(eye.x*sign(p.x));
        let eyeClear=smoothstep(0.,1.,length(vec2f(eye.x/17.,eye.y/10.))-1.);
        if(y.w>=22. && strength.y>0.) {
            let m=ageMul(ageMul(front,browClear),ageMul(ageBand(y,22.,29.,51.,60.),ageNot(ageStep(32.,58.,x))));
            for(var i=0;i<3;i++) {
                let h=31.+9.*f32(i);
                let phase=.15*q.x+.2*h;
                let d=vec4f(.0048*q.x-.0825*cos(phase),1.,0.,y.w-h+.0024*q.x*q.x-.55*sin(phase));
                relief+=ageLine(d,m,.65,.12,strength.y,dx,dy);
            }
        }
        if(x.w<16. && strength.y>0.) {
            let g=p-select(vec3f(1.01,1738.11,118.06),vec3f(-4.92,1570.22,45.30),f);
            let m=ageMul(front,ageMul(ageBand(vec4f(0.,1.,0.,g.y),-1.,2.,16.,23.),
                ageNot(ageStep(8.,14.,sign(g.x)*vec4f(1.,0.,0.,g.x)))));
            for(var i=0;i<2;i++) {
                let j=select(-1.,1.,i>0);
                relief+=ageLine(vec4f(1.,j*.13,0.,g.x+j*(3.+.13*g.y)),m,.60,.14,strength.y,dx,dy);
            }
        }
        if(x.w>44. && abs(y.w)<18. && strength.z>0.) {
            let corner=select(select(vec2f(-49.30,1724.03),vec2f(51.08,1723.55),left),
                select(vec2f(-54.49,1558.52),vec2f(45.02,1558.19),left),f);
            let u=vec4f(s,0.,0.,s*(p.x-corner.x));
            let v=vec4f(0.,1.,0.,p.y-corner.y);
            let away=length(vec2f(u.w, eye.y-lid));
            let m=ageMul(ageMul(ageStep(-38.,-4.,z),ageBand(u,1.,4.,17.,26.)),
                ageNot(ageStep(10.,16.,sign(v.w)*v))) * smoothstep(2.,4.,away);
            let rays=array<f32,3>(-30.,-8.,17.);
            for(var i=0;i<3;i++) {
                let a=radians(rays[i]);
                relief+=ageLine(v*cos(a)-u*sin(a),m,.42,.095,strength.z,dx,dy);
            }
        }
        if(y.w< -34. && x.w<50. && strength.w>0.) {
            let nose=select(select(vec2f(-7.08,1681.74),vec2f(8.79,1681.04),left),
                select(vec2f(-14.47,1519.74),vec2f(3.41,1519.91),left),f);
            let mouth=select(select(vec2f(-28.12,1653.89),vec2f(29.49,1653.59),left),
                select(vec2f(-30.98,1490.74),vec2f(19.28,1490.14),left),f);
            let t=clamp((nose.y-p.y)/(nose.y-mouth.y+6.),0.,1.);
            let a=nose.x+5.*s;
            let h=mouth.x+7.*s;
            let b=mouth.x+6.*s;
            let path=mix(mix(a,h,t),mix(h,b,t),t);
            let dt=1./(nose.y-mouth.y+6.);
            let d=vec4f(s,2.*s*dt*mix(h-a,b-h,t),0.,s*(p.x-path));
            let m=ageMul(ageMul(front,ageStep(7.,19.,z)),
                ageBand(vec4f(0.,-dt,0.,t),0.,.13,.80,1.))*(1.-lip);
            relief+=ageLine(d,m,1.65,.38,strength.w,dx,dy);
        }
        // Restrict pigmentation to exposed skin. Neither eyelids nor beard
        // paint contribute to the vascular or sun-exposure fields.
        let cheek=smoothstep(-56.,-36.,y.w)*(1.-smoothstep(-17.,0.,y.w));
        let forehead=smoothstep(19.,30.,y.w)*(1.-smoothstep(45.,55.,y.w));
        let face=front.w*(1.-smoothstep(47.,62.,x.w))*eyeClear*browClear.w*(1.-lip);
        warm=face*cheek;
        spot=face*(cheek+forehead)*ageSpot(q.xy,px,salt);
    }
    if(all(relief==vec4f(0.)) && spot==0. && warm*fr.age_finish.x==0.) {return base;}
    let vessel=warm*(.55+.45*vnoise(p*.075,salt+59u));
    let colour=base.colour*(1.+fr.age_finish.x*vec3f(.055,-.015,-.012)*vessel)
        *exp(-spot*vec3f(.22,.35,.42))*(1.-min(.05,relief.w));
    var n=base.normal;
    let det=dot(n,cross(wx,wy));
    if(abs(det)>=1e-13 && any(relief.xyz!=vec3f(0.))) {
        let slope=(dot(relief.xyz,rx)*cross(wy,n)+dot(relief.xyz,ry)*cross(n,wx))/det;
        n=normalize(n-slope*min(1.,.32/max(1e-8,length(slope))));
    }
    return SkinSurface(colour,n);
}

// No second skin shell. Positions are in body metres, coverage is filtered
// against the pixel footprint and the original skin BRDF lights the result.
struct SurfaceMark {
    centre: vec4f, // xyz, radius
    axis: vec4f,   // normal, signed length (negative for stone)
    along: vec4f,  // tangent, days
    tint: vec4f,   // RGB, strength
    sweep: vec4f,
}
struct SurfaceMarks { count: vec4u, hits: array<SurfaceMark,8> }
@group(0) @binding(1) var<uniform> marks: SurfaceMarks;

fn markedSkin(base: SkinSurface, p: vec3f, px: f32) -> SkinSurface {
    var skin = base;
    for (var i=0u; i<marks.count.x; i++) {
        let m = marks.hits[i];
        let d = p-m.centre.xyz;
        let blunt = m.axis.w<0.;
        let radius = m.centre.w;
        let extent = select(.5*m.axis.w+.012,1.7*radius,blunt);
        if (dot(d,d)>extent*extent) { continue; }
        let n = m.axis.xyz;
        let u = m.along.xyz;
        let v = cross(n,u);
        let depth = abs(dot(d,n));
        let facing = (1.-smoothstep(.008,.026,depth))
            *smoothstep(-.22,.30,dot(normalize(base.normal),n));
        let weight = m.tint.w*facing;
        if (facing<=0. || (weight<=0. && m.sweep.y<=0.)) { continue; }
        let q = vec2f(dot(d,u),dot(d,v));
        let day = m.along.w;
        let noise = vnoise(p*240.,84u);
        let grit = vnoise(p*1380.,86u)*(1.-smoothstep(.0003,.002,px));
        let tone = clamp(dot(skin.colour,vec3f(.32,.56,.12)),0.,1.);
        let pigment = m.tint.rgb*(.69+.51*sqrt(tone));
        if (blunt) {
            let shape = q*vec2f(.94,1.09)/radius;
            let dist = length(shape)+.15*vnoise(p*73.,83u)+.077*noise+.048*grit;
            let spread = 1.+.26*smoothstep(.02,2.,day);
            let rim = 1.-smoothstep(.41,1.10,dist/spread);
            let fresh = 1.-smoothstep(.02,.24,day);
            let pool = (1.-smoothstep(.4,.91,dist))*(1.-smoothstep(2.,7.,day));
            let dark = mix(vec3f(.09,.009,.082),vec3f(.34,.005,.009),fresh);
            let hue = mix(pigment,dark,pool*.63);
            let absorbed = skin.colour*mix(vec3f(.3,.1,.32),vec3f(1.,.24,.18),fresh);
            let haem = mix(absorbed,hue,.79)*(1.+.21*noise+.16*grit);
            let halo = 1.-smoothstep(.62,1.21,dist/spread);
            let red = skin.colour*vec3f(1.07,.42,.39)+vec3f(.036,0.,0.);
            let gold = smoothstep(2.,5.,day)*smoothstep(.27,.88,dist/spread);
            let border = mix(pigment,vec3f(.53,.30,.036)*(.8+.3*sqrt(tone)),gold);
            skin.colour = mix(skin.colour,mix(red,border,smoothstep(.08,3.,day)),.63*weight*halo);
            let visibleBlood = smoothstep(.0003,.12,day);
            skin.colour = mix(skin.colour,mix(red,haem,visibleBlood),weight*rim);
            // The bruise alone leaves an intact epidermis. A communicating
            // fracture can have a separate defect after the bruise has faded.
            if (m.sweep.y>0.) {
                let gap = (1.-smoothstep(.10,.22,dist/sqrt(m.sweep.y)))*facing;
                let granulation = mix(vec3f(.24,.006,.012),vec3f(.33,.047,.042),smoothstep(1.,7.,day));
                skin.colour = mix(skin.colour,granulation*(.85+.25*grit),gap);
            }
            let slope = (.18*rim+.08*grit*rim)*weight*(1.-smoothstep(.4,4.,day));
            skin.normal = normalize(skin.normal+(shape.x*u+shape.y*v)*slope);
        } else {
            let halfLen = .5*m.axis.w;
            let tip = halfLen*(2.*m.sweep.x-1.);
            let y = q.y+.00024*noise+.00008*grit;
            let dist = length(vec2f(q.x-clamp(q.x,-halfLen,tip),y));
            let healed = smoothstep(5.,14.,day);
            let halfWidth = mix(.00134,.00046,healed)*(.98+.12*noise);
            let aa = max(.00005,.53*px);
            let line = 1.-smoothstep(halfWidth-aa,halfWidth+aa,dist);
            let halo = (1.-smoothstep(.001,.008,dist))*(1.-healed);
            let lip = 1.-smoothstep(.00018,.00087+aa,abs(dist-halfWidth));
            let wet = 1.-smoothstep(.02,.19,day);
            let seam = mix(pigment*mix(.25,1.,smoothstep(.03,1.,day)),
                mix(skin.colour,vec3f(.82,.58,.51),.41),healed);
            let flush = skin.colour*vec3f(1.04,.46,.43)+vec3f(.052,.002,.001);
            skin.colour = mix(skin.colour,flush,weight*halo);
            skin.colour = mix(skin.colour,seam,weight*line);
            skin.colour = mix(skin.colour,vec3f(.59,.007,.012)*(.88+.20*grit),lip*weight*wet);
            skin.normal = normalize(skin.normal+v*sign(y)*(line*.29-lip*.2)*weight*(1.-.86*healed));
        }
    }
    return skin;
}

struct EffectVertex {
    @builtin(position) pos: vec4f,
    @location(0) world: vec3f,
    @location(1) normal: vec3f,
    @location(2) tint: vec4f,
}
@vertex
fn vs_effect(@location(0) p:vec3f, @location(1) n:vec3f, @location(2) tint:vec4f) -> EffectVertex {
    let w=(p-fr.focus.xyz)/fr.focus.w;
    return EffectVertex(fr.view_proj*vec4f(w,1.),w,n,tint);
}
@fragment
fn fs_effect(e:EffectVertex) -> @location(0) vec4f {
    var rgb=shade(e.tint.rgb,e.normal,e.world,0.);
    if (e.tint.b>e.tint.r) {
        let h=normalize(fr.cam.xyz-e.world+fr.up.xyz*.68-fr.right.xyz*.21);
        rgb+=vec3f(.83,.90,1.)*pow(abs(dot(h,e.normal)),23.);
    }
    return vec4f(encode(rgb),e.tint.a);
}

@fragment
fn fs_solid(in: VOut) -> @location(0) vec4<f32> {
    let dv = skin_derivs(in.wpos, in.nrm);
    let rx = dpdx(in.rest);
    let ry = dpdy(in.rest);
    let wx = dpdx(in.wpos)*fr.focus.w;
    let wy = dpdy(in.wpos)*fr.focus.w;
    let footprint = max(length(rx),length(ry));
    let nz = ign(in.pos.xy);
    if (nz < in.band.x || nz >= in.band.y) {
        discard;
    }
    // Skip skin noise, pores and subsurface lighting only where the final
    // garment mix is exactly one. Keep the normal fade and the entire AA edge.
    let dressed = abs(in.misc.y)>0.5 && fr.wardrobe.x>0.;
    var panel = vec4f(-1.);
    if (dressed) {
        panel = garment(in.rest);
        if (fr.wardrobe.x==1. && panel.x>=.004) {
            return vec4f(encode(sportswear(in,vec3f(0.),footprint,panel)),1.);
        }
    }
    var colour = shade(in.col.rgb, in.nrm, in.wpos, in.misc.x);
    if (in.misc.y > 0.5) {
        var painted = in;
        painted.col = vec4f(portrait_base(in),in.col.a);
        var skin = chestSurface(painted,rx,ry,wx,wy);
        let aged = fr.wardrobe.w > .5 && fr.wardrobe.z < .5 && in.eye == 0. &&
            (any(fr.age_skin > vec4f(0.)) || any(fr.age_finish.xy > vec2f(0.)));
        if (aged) { skin = agedSkin(skin,in.rest,rx,ry,wx,wy); }
        if (marks.count.x>0u) {
            // Standing skin picks are in the bind pose. Use that same chart
            // through breathing. Articulated picks use posed coordinates.
            let point = select(in.rest,fr.focus.xyz+in.wpos*fr.focus.w,pose_on());
            skin = markedSkin(skin,point,dv.px);
        }
        colour = skin_shade(skin.colour, skin.normal, in.wpos, in.misc.x, in.gloss, in.surf, dv);
        var lit = in;
        if (aged || marks.count.x>0u) { lit.nrm = skin.normal; }
        colour = portrait_light(lit,colour,skin.colour);
        if (fr.wardrobe.z>0.5 && fr.wardrobe.x==0.) {
            let key = normalize(-fr.fwd.xyz + fr.up.xyz - fr.right.xyz*0.55);
            let steps = floor(8.*max(0.,dot(skin.normal,key)))/8.;
            colour = vec3<f32>(0.34,0.58,0.75)*(0.36+0.70*steps);
            // Retain the existing illustrative chest landmarks when the
            // diagram palette replaces the ordinary skin pigmentation.
            if (fr.areola.w>0. && abs(in.rest.y-1.363)<.018) {
                let radius = chestRadius(chestLocal(in.rest));
                colour *= .78+.22*smoothstep(.78,1.1,radius)-.28*(1.-smoothstep(.16,.31,radius));
            }
        }
    }
    if (in.eye>0. && in.eye<3.5) { colour = eye_finish(in,colour,1000.*dv.px); }
    // Oblique rays through the lip slit can see the inner cheek. The
    // lips block the soft box here. Keep inspection and overlays intact.
    if (in.eye>4.5) {
        let q = in.rest*1000.-portrait_origin();
        let line = q.y+select(71.7,68.2,fr.wardrobe.y>.5);
        let mouth = (1.-smoothstep(4.,9.,abs(line)))*(1.-smoothstep(26.,32.,abs(q.x)))
            *smoothstep(12.,24.,q.z);
        colour = mix(colour,vec3f(.042,.008,.014),mouth);
    }
    if (dressed) { colour = sportswear(in,colour,footprint,panel); }
    return vec4<f32>(encode(colour), 1.0);
}

@fragment
fn fs_ghost(in: VOut) -> @location(0) vec4<f32> {
    let dv = skin_derivs(in.wpos, in.nrm);
    let v = normalize(fr.cam.xyz - in.wpos);
    let ndv = abs(dot(normalize(in.nrm), v));
    let fres = pow(1.0 - ndv, 2.2);
    let a = in.col.a * (0.045 + 0.50 * fres);
    var c = encode(shade(in.col.rgb, in.nrm, in.wpos, in.misc.x));
    if (in.misc.y > 0.5) {
        c = encode(skin_shade(in.col.rgb, in.nrm, in.wpos, in.misc.x, in.gloss, in.surf, dv));
    }
    if (in.eye>3.5 && in.eye<4.5 && dot(in.nrm,v)>0.) {
        let light = .72*eye_lights(in,pupil_delta(in.rest*1000.),dv.px*1000.);
        return vec4<f32>(mix(c*a,vec3<f32>(.93,.96,1.),light),mix(a,1.,light));
    }
    return vec4<f32>(c * a, a);
}
