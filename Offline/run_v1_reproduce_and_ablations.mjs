// InSimulo v1.0. Offline public research-software demonstration. Node >= 22.
// No npm install. All profiles are synthetic. See REPRODUCE.md for endpoint definitions.
import {readFileSync,writeFileSync,existsSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {availableParallelism} from 'node:os';
import {fork} from 'node:child_process';
import {fileURLToPath} from 'node:url';
import assert from 'node:assert/strict';
import {isDeepStrictEqual as equal} from 'node:util';

const started=performance.now(), root=new URL('.',import.meta.url), path=k=>new URL(k,root);
const load=k=>readFileSync(path(k)), input=k=>load('inputs/'+k);
const sha=x=>createHash('sha256').update(x).digest('hex'), hash=x=>sha(JSON.stringify(x));
const parse=x=>JSON.parse(x.toString('utf8')), cfg=parse(input('manifest.json'));
assert.equal(sha(input('manifest.json')),'70b4df104163ca94212f471f8a1c6c11655582e6f5bc8739ef5512ada814b917');
assert.equal(cfg.source,'707426b39fbb4738ec5ee4822070975b95ed8d5e');
const localGraph='local-interactions.json';
const full=process.env.INSIMULO_REPLAY_PROFILE==='with-network';
const networkHash='1729efe0e5203799d3b4a7e0e161d20754b21e59c7681f642c5d05e9a4643000';
if(full) assert.equal(sha(load(localGraph)),networkHash,'Local graph does not match the replay inputs');
const omittedJobs=['pk-metformin-ckd','pk-atorvastatin-ckd'];
const registry=parse(input('stocks.json')).stocks;
assert.equal(Object.keys(registry).length,43);
const refs=['female_ref','male_ref'],tol=1e-12;
function verify(){
 const bytes=input('body_view_bg.wasm');
 assert.equal(bytes.length,17072647);
 assert.equal(sha(bytes),'b8c5d6c449eb2c869bf0193ef2cc5e850ffe06c2ead32eac7a198150946ba527');
 assert.equal(sha(bytes),cfg.wasm);assert(bytes.includes(Buffer.from(cfg.source)));
 assert.equal(sha(input('body_view.js')),cfg.js);
 for(const [file,key] of Object.entries(cfg.files))assert.equal(sha(input(file)),key,file);
 return bytes;
}
async function open(job){
 const bytes=verify();
 const m=await import('./inputs/body_view.js');
 const instance=await m.default({module_or_path:bytes});
 const route=k=>input(k+'.json').toString('utf8');
 m.molecular_load(...['human1_core','gene_bridge','cascades_static'].map(k=>route('molecular/'+k)));
 m.research_load(full && omittedJobs.includes(job)?load(localGraph).toString('utf8'):route('research/research_graph'),route('research/signatures_and_drugs'));
 m.research_load_odes(route('research/ode_bridges'));
 assert(m.molecular_loaded()&&m.research_loaded()&&m.research_has_odes());
 return {m,memory:()=>instance.memory.buffer.byteLength/1048576};
}
function finite(x){
 if(typeof x==='number')return Number.isFinite(x);
 if(typeof x==='string')return !/^[+-]?(NaN|Inf(inity)?)$/i.test(x);
 return !x||typeof x!=='object'||Object.values(x).every(finite);
}
const num=x=>{assert(Number.isFinite(x),'non-numeric field '+x);return x};
const ckd=(bp=185,g=16)=>({exposures:{chronic_hypertension_mmhg:bp,chronic_hyperglycemia_mmol_l:g}});
const tilt=(angle,minutes,frozen=false)=>({autonomic:{enabled:true,initial_posture_deg:0,tilt_angle_deg:angle,tilt_start_min:1,elapsed_min:minutes,freeze_baroreflex:frozen}});
const sip=(start_min,duration_min,drink_ml)=>({start_min,duration_min,drink_ml});
const water=(start=0)=>[0,15,30,45].map(x=>sip(start+x,1,250));
const serve=history=>({systemic_homeostasis_t2:{heat_loss:{enabled:true,history}}});
const food={gi_transit:{active:true,meal_kcal:404,digestible_carb_g:57,meal_solid_fraction:.7}};
const diet=fasting=>({conservation_bus:{maintenance_intake:'adaptive',metabolism:{fasting}}});
const clock={neuro:{circadian_hour:20}};
const cp=x=>x.life_checkpoint, snap=x=>x.conservation_bus.snapshot;
const state=x=>cp(x).stage1.current;
function point(y){
 const {stocks:s,derived:d}=snap(y),c=y.cardiovascular;
 const sbp=y.arterial_flow.vessels.brachial.sbp_mmhg;
 // Terminal projection of the model's oxygen content law. The actual debt
 // integrator samples the beginning of each accepted cell, not this endpoint.
 const p=Math.max(0,s.pao2_mmhg)**2.7;
 const content=3e-5*Math.max(0,s.pao2_mmhg)+.46744186*d.hematocrit_frac*p/(p+26.8**2.7);
 const x={map:c.map_mmhg,hr:c.hr_bpm,sv:c.lv.stroke_volume_ml,si:c.hr_bpm/sbp,brachial_sbp:sbp,
  co:c.forward_co_l_min,bus_co:d.co_l_min,do2:1000*d.co_l_min*content,pao2:s.pao2_mmhg,hct:d.hematocrit_frac,
  lactate:d.lactate_mmol_l,ph:d.arterial_ph,gfr:d.gfr_ml_min,urine:y.conservation_bus.urine_ml,
  flow:d.urine_flow_ml_min,glucose:d.glucose_mg_dl/18.016,insulin:s.insulin_plasma_pmol/s.plasma_volume_l,
  pv:s.plasma_volume_l*1000,na:d.serum_na_mmol_l,posm:d.plasma_osmolality_mosm_kg,
  absorbed:y.conservation_bus.thermal_transfer?.water_ml??0,portal:y.gi_transit?.exchange?.host_transfer?.amounts?.portal_mg??0};
 Object.values(x).forEach(num);return x;
}
async function worker(subject,job){
 assert(refs.includes(subject));
 const {m,memory}=await open(job),calls=[],ms=[],seen=new Set();
 const result={subject,job,calls},time={subject,job,loadedMiB:memory(),ms};
 function call(params,id){
  const q={subject,...params},str=JSON.stringify(q),begin=performance.now();
  const raw=id?m.living_body_micro_pk_profile(str,id):m.living_body_step(str);
  ms.push(performance.now()-begin);
  const log={q:q.checkpoint?{...q,checkpoint:hash(q.checkpoint)}:q,id,sha256:sha(raw)};
  if(calls.length===0)time.firstMiB=memory();
  calls.push(log);
  const y=JSON.parse(raw);assert(!y.error,job+' '+calls.length+' '+y.error);assert(finite(y),job+' non-finite');
  const b=y.conservation_bus;
  if(b?.audit){
   const a=b.audit,n=b.nitrogen_balance;
   const residual=[a.max_volume_balance_residual,a.max_mass_balance_residual,a.max_ion_balance_residual];
   if(n)residual.push(n.max_n_residual_mmol,n.max_c6_residual_mmol);
   log.residual=residual.map(x=>Math.abs(num(x)));
   assert(Math.max(...log.residual)<tol,job+' residual '+log.residual);
   for(const k of Object.keys(b.snapshot.stocks)){assert(Object.hasOwn(registry,k),k);seen.add(k)}
   for(const [k,r] of Object.entries(registry))assert(Number.isFinite(b.snapshot.stocks[k])||(r.omittedZero&&!(k in b.snapshot.stocks)),k);
  }
  return y;
 }
 const sim=(q,seconds,base)=>call({...q,elapsed_seconds:seconds,emit_checkpoint:true,...(base?{checkpoint:cp(base)}:{})});
 function replay(q,seconds,cut,base){
  const a=sim(q,seconds,base),x=sim(q,cut,base),z=sim(q,0,x),b=sim(q,seconds-cut,z);
  for(const [i,j] of [[x,z],[a,b]]){
   for(const [label,get]of Object.entries({stage:state,snapshot:snap,cardiac:v=>v.cardiovascular,autonomic:v=>v.autonomic,physical:v=>v.physical_exchange})){
    assert(equal(get(i),get(j)),job+' '+cut+' '+label+' replay');
   }
  }
  const err={};
  for(const [name,scale] of [['urine',1000],['absorbed',1000],['portal',180.16]]){
   assert.equal(point(z)[name],0);
   err[name]=(point(x)[name]+point(b)[name]-point(a)[name])/scale;
   assert(Math.abs(err[name])<tol);
  }
  return {cut,seconds,states:[x,z,a,b].map(v=>hash(state(v))),errors:err,stocks:snap(a).stocks,read:snap(z).stocks,law:cp(a).continuation.exchange_clock?.drink_source?.law,endpoint:point(a)};
 }
 if(['severe','healthy','mid','reference','off','offHealthy'].includes(job)){
  const horizon_days=job==='reference'?365:job==='mid'?1825:3650;
  const q={horizon_days,...(job==='mid'?ckd(180,14):['severe','off'].includes(job)?ckd():{}),
    bone_mineral:{active:true},iron_heme:{active:true},...(job.startsWith('off')?{daily_life:{enabled:false}}:{})};
  const y=call(q),iron=y.iron_heme,bone=y.bone_mineral,host=y.closed_loop_physiology;
  result.renal={days:horizon_days,hostGfr:host.gfr_ml_min,busGfr:y.conservation_bus?.snapshot.derived.gfr_ml_min??null,
   epo:iron.coupled_epo_mu_ml,hb:iron.hb_g_dl,hepatic:iron.iron_v2.hepatic_mg,ironResidual:iron.iron_v2.residual_mg,
   pth:bone.pth_pg_ml,lnPth:Math.log(bone.pth_pg_ml),ca:bone.serum_ca_mmol_l,ionizedCa:bone.ionized_ca_mmol_l??null,
   po4:bone.serum_po4_mmol_l,albumin:host.albumin_g_dl,meals:y.daily_life?.nutrition?.meal_events?.length??0};
  for(const [k,v]of Object.entries(result.renal))if(!job.startsWith('off')||!['busGfr','ionizedCa'].includes(k))num(v);
  if(job==='severe'){assert.equal(result.renal.meals,10950);assert(time.firstMiB<=36.0625)}
 }else if(job.startsWith('pk-')){
  const [,id,health,pgp]=job.split('-');
  const drugs=(id==='digoxin'?(pgp==='on'?['digoxin','clarithromycin']:['digoxin']):['metformin','atorvastatin']).map(id=>({id}));
  const q={horizon_days:3650,...(health==='ckd'?ckd(195,16):{}),drugs};
  const y=result.profile=call(q,id);
  for(const k of ['auc_0_24_mg_h_l','unbound_auc_0_24_mg_h_l','auc_ratio_vs_healthy','unbound_auc_ratio_vs_healthy','renal_cl_plasma_ml_min'])num(y[k]);
  if(id==='digoxin')assert.equal(y.first_pass.pgp.tubular<1,pgp==='on');
 }else if(job==='loss'){
  result.arms={};
  const request=(ml,frozen,angle,rescue,t)=>({
   conservation_bus:{maintenance_intake:'adaptive'},...tilt(angle,Math.min(t,10),frozen),
   trauma:{haemorrhage:{whole_blood_loss_ml:ml,bleed_duration_min:10,...(rescue?{packed_rbc_ml:1000,resuscitation_start_min:30,infusion_duration_min:30}:{})}}});
  for(const [name,ml,angle,rescue]of [['supine',0,0],['upright',0,90],['donation',450,90],['shock',.45*(subject==='female_ref'?4300:5200),0],['replacement',.45*(subject==='female_ref'?4300:5200),0,true]]){
   for(const frozen of [false,true]){
    const rows=result.arms[name+(frozen?'Frozen':'')]=[];
    for(const t of [0,1,5,10,15,30,45,60,120,180,240]){
     const y=call({...request(ml,frozen,angle,rescue,t),elapsed_seconds:60*t});
     assert.equal(y.autonomic.baroreflex.baroreflex_frozen,frozen);
     rows.push({t,...point(y)});
    }
   }
  }
  for(const k of ['','Frozen'])assert.deepEqual(result.arms['shock'+k].slice(0,6),result.arms['replacement'+k].slice(0,6));
  result.deltaSI=result.arms.donation[5].si-result.arms.upright[5].si;
  result.replay=replay(request(.45*(subject==='female_ref'?4300:5200),false,0,true,10),14400,913.125);
 }else if(job==='meal'){
  const pre=sim({...clock,...diet(true)},43200);
  const arms=result.arms={};
  for(const name of ['sham','X57']){
   const q={...clock,...diet(false),...(name==='X57'?food:{})};
   arms[name]=[0,...Array.from({length:24},(_,i)=>5*i+5),150,180,210,240].map(t=>({t,...point(t?sim(q,60*t,pre):pre)}));
  }
  const peak=arms.X57.map((p,i)=>({t:p.t,excursion:p.glucose-arms.sham[i].glucose})).reduce((a,b)=>a.excursion>b.excursion?a:b);
  result.peak=peak;assert.equal(peak.t,30);
  for(let mask=0;mask<8;mask++){
   const name=['none','meal','water','mealWater','tilt','mealTilt','waterTilt','all'][mask];
   const q={...clock,...diet(false),...(mask&1?food:{}),...(mask&2?serve(water()):{}),...tilt(mask&4?70:0,10)};
   const rows=arms[name]=[];
   for(const t of [0,5,10,15,30,45,60,90,120,180,240]){
    const y=t?sim(q,t*60,pre):pre;
    rows.push({t,...point(y)});
   }
   if(mask===7){
    result.replay=[137.125,3301.25,7201.5].map(cut=>replay(q,14400,cut,pre));
    for(const t of result.replay)assert.equal(t.law,'oral_v6');
   }
  }
  arms.fasting=[0,5,10,15,30,45,60,90,120,180,240].map(t=>({t,...point(t?sim({...clock,...diet(true),...tilt(0,10)},t*60,pre):pre)}));
  result.interaction=arms.all.map((a,i)=>{
   const row={t:a.t};
   for(const k of ['glucose','insulin','hr','map','sv','gfr','urine','pv','na']){
    const x=n=>arms[n][i][k];
    row[k]={beyondSingles:x('all')-x('meal')-x('water')-x('tilt')+2*x('none'),
     threeWay:x('all')-x('mealWater')-x('waterTilt')-x('mealTilt')+x('meal')+x('water')+x('tilt')-x('none')};
   }
   return row;
  });
 }else if(job==='water'){
  const q={...serve([sip(0,1,500),...water(90)]),conservation_bus:{maintenance_intake:'adaptive'},report_renal_interval:true,
   daily_life:{enabled:true,schedule:[{minute:0,state:'sitting'}]}};
  const rows=result.rows=[];
  for(let i=0;i<=330;i++){
   const y=sim(q,i*60),s=snap(y).stocks;
   const tbw=s.plasma_volume_l+s.interstitial_volume_l+s.intracellular_volume_l+s.extravascular_lung_water_l;
   const r={t:i-90,...point(y),maintenance:y.renal_interval.maintenance_water_ml,tbw};
   r.closure=tbw-(rows[0]?.tbw??tbw)-(r.absorbed+r.maintenance-r.urine)/1000;
   assert(Math.abs(r.closure)<tol);
   rows.push(r);
  }
  const w=rows.slice(90);
  result.window={pre:w[60].urine-w[0].urine,post:[120,180,240].map(i=>w[i].urine-w[60].urine),
    pvMin:Math.min(...w.map(x=>x.pv-rows[0].pv)),gfrMin:Math.min(...w.map(x=>x.gfr)),maxClosure:Math.max(...rows.map(x=>Math.abs(x.closure)))};
  result.replay=replay(q,330*60,90*60+3301.25);
 }else if(job==='repeat'||job==='repeat2'){
  const q={elapsed_seconds:600,conservation_bus:{maintenance_intake:'adaptive'},...tilt(70,10),...food,...serve(water())};
  for(let i=0;i<12;i++)call(q);
  assert.equal(new Set(calls.map(x=>x.sha256)).size,1);
  const a=ms.slice(2).sort((a,b)=>a-b);
  time.warmMedian=(a[4]+a[5])/2;time.warmP95=a[9];
 }else throw Error(job);
 result.seen=[...seen].sort();assert(finite(result));
 time.finalMiB=memory();
 return {result,time};
}

function child(subject,job){
 return new Promise((resolve,reject)=>{
  const proc=fork(fileURLToPath(import.meta.url),[subject,job],{stdio:['ignore','inherit','inherit','ipc']});
  let result;
  proc.once('error',reject);
  proc.once('message',x=>{result=x});
  proc.once('exit',code=>code===0&&result?resolve(result):reject(Error(subject+' '+job+' failed ('+code+')')));
 });
}
const file='v1_ablations.json';
async function run(){
 verify();
 const jobs=['severe','healthy','pk-metformin-ckd','pk-atorvastatin-ckd',
 'pk-digoxin-ckd-on','pk-digoxin-ckd-off','pk-digoxin-healthy-on','pk-digoxin-healthy-off',
 'pk-metformin-healthy','pk-atorvastatin-healthy','mid','reference','off','offHealthy','loss','water','meal','repeat','repeat2'];
 const work=jobs.filter(job=>full||!omittedJobs.includes(job)).flatMap(job=>refs.map(s=>[s,job])),runs=Array(work.length);
 const concurrency=Math.min(24,Math.max(1,availableParallelism()-1));
 let idx=0;
 console.log('Verified InSimulo v1.0, stock manifest and replay inputs. Network loaded:', full, '. Fresh Node jobs:',work.length,'concurrency:',concurrency);
 await Promise.all(Array.from({length:concurrency},async()=>{
  while(idx<work.length){
   const i=idx++;runs[i]=await child(...work[i]);
  }
 }));
 const results=Object.fromEntries(refs.map(s=>[s,{}]));
 for(const {result:x}of runs)results[x.subject][x.job]=x;
 const seen=new Set(runs.flatMap(x=>x.result.seen));
 const calls=runs.flatMap(x=>x.result.calls);
 const audited=calls.filter(c=>c.residual);
 const digest=hash(results);
 const reference=parse(load(file));
 assert.equal(hash(reference.results),'3ea5b5f86619d2c2b7e950765de939291be2c878fe0956a9afccf558f8306f1a','Original reference changed');
 if(!full)for(const subject of refs)for(const job of omittedJobs) {
   assert(Object.hasOwn(reference.results[subject],job));
   delete reference.results[subject][job];
 }
 assert.equal(digest,hash(reference.results),'Results differ from the archived calls');
 assert.equal(calls.length,full?1292:1288);
 const deterministic=refs.map(s=>{
  const v=results[s];
  assert.deepEqual(v.repeat.calls,v.repeat2.calls);
  return v.repeat.calls[0].sha256;
 });
 const receipt={config:full?{...cfg,profile:"paper-replay-with-local-network",runtimeGraphSha256:networkHash,localGraphJobs:omittedJobs}:cfg,registered:Object.keys(registry).length,observed:seen.size,
  omitted:Object.keys(registry).filter(k=>!seen.has(k)),calls:calls.length,busAudits:audited.length,
  worstBus:Math.max(...audited.flatMap(x=>x.residual)),deterministic,sha256:digest};
 if(!full){
  const summary={receipt,results,omitted:refs.flatMap(subject=>omittedJobs.map(job=>({subject,job})))};
  writeFileSync(path('standalone_results.json'),JSON.stringify(summary,null,2)+'\n');
  console.log('Matched all 1,288 standalone calls. Four network-dependent CKD drug profiles are archived only.');
  return;
 }
 const prev=parse(load(file));
 if(prev){
  assert.equal(hash(prev.results),prev.receipt.sha256,'existing data changed');
  if(prev.receipt.sha256!==digest){
   const changed=work.filter(([s,k])=>hash(prev.results[s][k])!==hash(results[s][k]));
   throw Error('Drift from supplied receipt in '+JSON.stringify(changed));
  }
 }
 const timings={node:process.version,platform:process.platform,arch:process.arch,concurrency,
  utc:new Date().toISOString(),wallSeconds:(performance.now()-started)/1000,sha256:digest,jobs:runs.map(x=>x.time)};
 const data={receipt,results,timingHistory:[...(prev?.timingHistory??[]),timings]};
 const json=JSON.stringify(data,null,2)+'\n';
 assert(!json.includes('\r'));writeFileSync(path(file),json);
 console.log(JSON.stringify(receipt),timings.wallSeconds,'s. Matching full invocations:',data.timingHistory.length);
}
if(process.send){
 const x=await worker(...process.argv.slice(2));
 process.send(x);
}else await run();
