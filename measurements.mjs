// Replay the synthetic arms behind Table 2B and the first twelve Figure 3 outcomes.
import {readFileSync, mkdirSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import * as m from './Offline/inputs/body_view.js';
const read = name => readFileSync(new URL(name,import.meta.url));
const input = name => read('Offline/inputs/'+name);
const protocol = JSON.parse(read('analysis/measurements/protocols.json'));
await m.default({module_or_path:input('body_view_bg.wasm')});
const json = name => input(name+'.json').toString('utf8');
m.molecular_load(...['human1_core','gene_bridge','cascades_static'].map(k=>json('molecular/'+k)));
m.research_load(json('research/research_graph'),json('research/signatures_and_drugs'));
m.research_load_odes(json('research/ode_bridges'));
assert(m.molecular_loaded() && m.research_loaded() && m.research_has_odes());
const measurements={};
const drugs={female_ref:[],male_ref:[]};
const arms={female_ref:[{},{}],male_ref:[{},{}]};
let calls=0;
for(const {request,response_sha256,id} of protocol.runs){
  const args=JSON.stringify(request);
  const raw=id?m.living_body_micro_pk_profile(args,id):m.living_body_step(args);
  calls++;
  assert.equal(createHash('sha256').update(raw).digest('hex'),response_sha256);
  const y=JSON.parse(raw);
  assert(!y.error);
  if(id){
    assert.equal(id,'metformin');
    const v=y.single_administration;
    const scale=1000*(request.subject==='female_ref'?60:73)/y.dose_mg;
    drugs[request.subject].push([scale*v.auc_inf_mg_h_l,scale*v.cmax_mg_l,v.tmax_h,v.terminal_half_h]);
  } else if(request.autonomic){
    const g=y.autonomic.chemoreflex_and_ventilation;
    const o=g.isolated_controller??g;
    measurements.Hypoxia=[o.spo2_pct,g.ve_l_min_btps,o.paco2_mmhg,y.cardiovascular.hr_bpm];
  } else {
    const b=y.conservation_bus,{stocks:s,derived:d}=b.snapshot;
    arms[request.subject][request.drugs.length][request.elapsed_seconds/60]={
      ecw:s.plasma_volume_l+s.interstitial_volume_l, urine:b.urine_ml, gfr:d.gfr_ml_min,
      fena:100000*b.renal.urine_na_mmol_min/(d.gfr_ml_min*d.serum_na_mmol_l)};
  }
}
const mean=xs=>xs.reduce((a,b)=>a+b,0)/xs.length;
measurements.Metformin=[0,1,2,3].map(i=>
  (85*mean(drugs.female_ref.map(x=>x[i]))+91*mean(drugs.male_ref.map(x=>x[i])))/176);
const diffs=Object.values(arms).map(([control,active])=>{
  const delta=(key,t)=>active[t][key]-control[t][key];
  return [delta('ecw',300),delta('urine',300)-delta('urine',180),
    Math.max(delta('fena',210),delta('fena',240)),mean([210,240,270,300].map(t=>delta('gfr',t)))];
});
measurements.Furosemide=diffs[0].map((v,i)=>(v+diffs[1][i])/2);
const levels=[];
const {sessions,windows,temp}=protocol.cycling;
for(const {session,label,window:[start,end],step} of windows) {
  for(const active of [true,false]) {
    const bodies=['female_ref','male_ref'].map(subject=>{
      const history=sessions[session].map(([start_min,duration_min,w])=>({
        start_min,duration_min,mechanical_power_w:active?w:0}));
      const samples=[];
      for(let t=start+step/2;t<end;t+=step){
        const q={subject,elapsed_seconds:t,conservation_bus:{maintenance_intake:'adaptive'},
          systemic_homeostasis_t2:{heat_loss:{enabled:true,posture:'sitting',air_temp_c:temp,history}}};
        const y=JSON.parse(m.living_body_step(JSON.stringify(q)));
        calls++;
        assert(!y.error);
        const c=y.cardiovascular;
        samples.push({heart_rate:c.hr_bpm,cardiac_output:c.forward_co_l_min,
          stroke_volume:c.net_forward_sv_ml,map:c.map_mmhg});
      }
      return Object.fromEntries(Object.keys(samples[0]).map(k=>[k,mean(samples.map(v=>v[k]))]));
    });
    for(const k of Object.keys(bodies[0])){
      levels.push({window:label,arm:active?'prediction':'no_work',measure:k,value:(bodies[0][k]+9*bodies[1][k])/10});
    }
  }
}
assert.equal(calls,517);
const output=new URL('output/',import.meta.url);
mkdirSync(output,{recursive:true});
writeFileSync(new URL('measurements.json',output),JSON.stringify({measurements,levels,calls},null,2)+'\n');
console.log('Replayed '+calls+' model requests. Matched '+protocol.runs.length+' archived response hashes.');
