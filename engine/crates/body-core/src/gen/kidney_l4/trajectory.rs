//! Complete afferent -> loop -> efferent routes for sparse red-cell tracers.
//! Python reference: generators/kidney.l4.glomerulus_and_tubule_wall/glomerular.py. This is an animation clock,
//! not a blood velocity measurement or a solution of branch haemodynamics.
use super::*;
type Vessel = (u64,Vec<V3>,Vec<f64>);
pub const STEPS:usize=40;
pub const HZ:f64=87.5;
#[derive(Clone,Copy,Debug)]
pub struct Knot {
    pub p: V3,
    pub tangent: V3,
    pub diameter: f64,
}
fn curve(points: &[V3], radii: &[f64], max_d: f64) -> (Vec<Knot>,f64) {
    let len = points.len();
    if len<2 || len!=radii.len() {return (vec![],0.);}

    let distance = |p,q| {let d=sub(p,q);dot(d,d).sqrt()};
    let mut arc = Vec::with_capacity(len);
    arc.push(0.);
    for j in 1..len {
        arc.push(arc[j-1]+distance(points[j-1],points[j]));
    }
    let total = arc[len-1];
    if total<6e-6 {return (vec![],0.);}
    let count=STEPS;
    let step=total/count as f64;
    let sample=|s:f64| {
        let j=arc.partition_point(|&v|v<s).clamp(1,len-1);
        let f=((s-arc[j-1])/(arc[j]-arc[j-1]).max(1e-12)).clamp(0.,1.);
        let (i,k)=(j-1,j);
        (add(points[i],mul(sub(points[k],points[i]),f)),radii[i]+(radii[k]-radii[i])*f)
    };
    let mut knots:Vec<_>=(0..=count).map(|j|{
        let s=j as f64*step;
        let (p,r)=sample(s);
        let (lo,hi)=((s-0.25*step).max(0.),(s+0.25*step).min(total));
        let tangent=mul(sub(sample(hi).0,sample(lo).0),step/(hi-lo));
        Knot{p,tangent,diameter:max_d.min(1.64*r)}
    }).collect();
    // Compare at equal arc distance. Both spans sharing a knot use the
    // tighter diameter limit. Samples are a guard, not proof of containment.
    let mut limits=vec![1.0f64;count+1];
    for (i,w) in knots.windows(2).enumerate() {
        let (a,b)=(w[0],w[1]);
        for j in 0..=16 {
            let u=j as f64/16.;
            let (p,r)=sample((i as f64+u)*step);
            let q=add(add(a.p,mul(sub(b.p,a.p),(3.-2.*u)*u*u)),
                mul(sub(mul(a.tangent,1.-u),mul(b.tangent,u)),u*(1.-u)));
            let d=(1.-u)*a.diameter+u*b.diameter;
            let lim=(r-distance(p,q)-0.15e-6)/(0.53*d);
            if lim<=0. {return (vec![],0.);}
            limits[i]=limits[i].min(lim);
            limits[i+1]=limits[i+1].min(lim);
        }
    }
    for (k,scale) in knots.iter_mut().zip(limits){k.diameter*=scale;}
    (knots,step)
}


fn length(p:V3)->f64 {dot(p,p).sqrt()}

// Join to the native branch endpoint with a gradual lateral shift inside
// the original parent stem. Do not modify the vessel or create new branches.
fn connector(stem:&Vessel,point:V3,rad:f64)->Option<(Vec<V3>,Vec<f64>,f64)> {
    let (_,p,r)=stem;
    let mut best=(f64::INFINITY,0usize,0.,[0.;3]);
    for i in 0..p.len()-1 {
        let dir=sub(p[i+1],p[i]);
        let t=(dot(sub(point,p[i]),dir)/dot(dir,dir)).clamp(0.,1.);
        let foot=add(p[i],mul(dir,t));
        let off=length(sub(point,foot));
        if off<best.0 {best=(off,i,t,foot);}
    }
    let (off,i,f,foot)=best;
    let r0=r[i]+f*(r[i+1]-r[i]);
    if r0<=off {return None;}
    let (mut path,mut width)=(vec![],vec![]);
    let mut prev=foot;
    let mut arc=0.;
    for j in i+1..p.len(){
        let len=length(sub(p[j],prev));
        if len>1e-12 {
            for k in 1..=4 {
                let t=k as f64/4.;
                let s=arc+len*t;
                let z=(s/14e-6).min(1.);
                let scale=1.-z*z*(3.-2.*z);
                let q=add(add(prev,mul(sub(p[j],prev),t)),mul(sub(point,foot),scale));
                let start=if j==i+1{r0}else{r[j-1]};
                path.push(q);
                width.push((start+t*(r[j]-start)-scale*off).min(rad+s*0.4));
            }
        }
        prev=p[j];arc+=len;
    }
    Some((path,width,rad.min(r0-off)))
}

pub struct Route {
    pub seed:u64,
    pub knots:Vec<Knot>,
    pub spacing:f64,
}

fn route(path:&Vessel,stems:&[Vessel;2],max_d:f64)->Option<Route> {
    let (seed,p,r)=path;
    let (mut inlet,mut ir,r0)=connector(&stems[0],p[0],r[0])?;
    let (outlet,or,r1)=connector(&stems[1],*p.last()?,*r.last()?)?;
    inlet.reverse();ir.reverse();
    inlet.extend_from_slice(p);inlet.extend(outlet);
    ir.push(r0);ir.extend_from_slice(&r[1..r.len()-1]);ir.push(r1);ir.extend(or);
    let (knots,spacing)=curve(&inlet,&ir,max_d);
    (knots.len()==STEPS+1).then_some(Route{seed:*seed,knots,spacing})
}

// Bound the relative cubic's deviation from its chord over the entire
// tick. The Hermite residual is t*(1-t) times a blend of tangent errors.
fn separated(x:&[Knot],y:&[Knot])->bool {
    let u=sub(x[0].p,y[0].p);
    let v=sub(sub(x[1].p,x[0].p),sub(y[1].p,y[0].p));
    let t=(-dot(u,v)/dot(v,v).max(1e-30)).clamp(0.,1.);
    let closest=add(u,mul(v,t));
    let err=|i:usize|length(sub(sub(x[i].tangent,y[i].tangent),v));
    let bound=0.53*(x[0].diameter+y[0].diameter).max(x[1].diameter+y[1].diameter)
        +0.25*err(0).max(err(1))+0.05e-6;
    dot(closest,closest)>bound*bound
}

fn compatible(a:&Route,b:&Route,lag:usize)->bool {
    if lag>=STEPS{return true;}
    a.knots[lag..].windows(2).zip(b.knots.windows(2)).all(|(x,y)|separated(x,y))
}

fn place(paths:&[Route],order:&[usize],gap:usize,chosen:&mut Vec<usize>,tries:&mut usize)->bool {
    let n=paths.len();
    if chosen.len()==n{return true;}
    if *tries>=180{return false;}
    *tries+=1;
    for &i in order {
        if chosen.contains(&i){continue;}
        if chosen.iter().enumerate().all(|(t,&j)|{
            let lag=(chosen.len()-t)*gap;
            compatible(&paths[j],&paths[i],lag)&&compatible(&paths[i],&paths[j],n*gap-lag)
        }) {
            chosen.push(i);
            if place(paths,order,gap,chosen,tries){return true;}
            chosen.pop();
            if *tries>=180{return false;}
        }
    }
    false
}

pub struct Plan {
    pub paths:Vec<Route>,
    pub order:Vec<usize>,
    pub gap:usize,
    pub phase:f64,
}
impl Plan {
    pub fn params(&self,launch:usize,span:usize)->[f64;3] {
        let period=self.paths.len()*self.gap;
        let gate=(launch*self.gap+span)%period;
        [gate as f64+self.phase,HZ*self.paths[self.order[launch]].spacing,-(period as f64)]
    }
}

pub fn plan(seed:u64,loops:&[Vessel],stems:&[Vessel;2],max_d:f64)->Option<Plan> {
    let n=loops.len();
    if n==0||n>64{return None;}
    let paths=loops.iter().map(|p|route(p,stems,max_d)).collect::<Option<Vec<_>>>()?;
    let mut ids:Vec<_>=(0..n).collect();
    ids.sort_by(|&a,&b|paths[a].spacing.total_cmp(&paths[b].spacing));
    let order:Vec<_>=ids.iter().step_by(2).chain(ids.iter().skip(1).step_by(2).rev()).copied().collect();
    for gap in [2,4,5,8,10,20,40] {
        if gap*n<STEPS{continue;}
        let mut chosen=Vec::with_capacity(n);
        if place(&paths,&order,gap,&mut chosen,&mut 0) {
            return Some(Plan{paths,order:chosen,gap,phase:(u(seed,701)*512.).floor()/512.});
        }
    }
    None
}
