// Branch a fasting checkpoint. Change the water volume without touching the reference suite.
import { readFileSync } from 'node:fs';
import assert from 'node:assert/strict';
import * as m from './Offline/inputs/body_view.js';
const arg = process.argv[2] ?? '1000';
const total = Number(arg);
if(process.argv.length>3 || !Number.isFinite(total) || total<100 || total>1000)
  throw Error('Usage: node example.mjs [total mL from 100 to 1000]');
const input = name => readFileSync(new URL('./Offline/inputs/'+name,import.meta.url));
await m.default({module_or_path:input('body_view_bg.wasm')});
const json = name => input(name+'.json').toString('utf8');
m.molecular_load(...['human1_core','gene_bridge','cascades_static'].map(k=>json('molecular/'+k)));
m.research_load(json('research/research_graph'),json('research/signatures_and_drugs'));
m.research_load_odes(json('research/ode_bridges'));
assert(m.molecular_loaded() && m.research_loaded() && m.research_has_odes());
for(const subject of ['female_ref','male_ref']) {
  function step(params) {
    const result=JSON.parse(m.living_body_step(JSON.stringify({subject,neuro:{circadian_hour:20},
      conservation_bus:{maintenance_intake:'adaptive',metabolism:{fasting:!params.checkpoint}},
      ...params,emit_checkpoint:true})));
    if(result.error)throw Error(JSON.stringify(result.error));
    return result;
  }
  const checkpoint=step({elapsed_seconds:43200}).life_checkpoint;
  assert(checkpoint);
  function urine(food,drink){
    const arm=step({checkpoint,elapsed_seconds:3600,
      ...(food?{gi_transit:{active:true,meal_kcal:404,digestible_carb_g:57,meal_solid_fraction:0.7}}:{}),
      ...(drink?{systemic_homeostasis_t2:{heat_loss:{enabled:true,history:[0,15,30,45].map(start_min=>({
        start_min,duration_min:1,drink_ml:total/4}))}}}:{}),
      autonomic:{enabled:true,initial_posture_deg:0,tilt_angle_deg:0,tilt_start_min:1,elapsed_min:10,freeze_baroreflex:false}});
    const value=arm.conservation_bus.urine_ml;
    assert(Number.isFinite(value));
    return value;
  }
  const values=[urine(false,false),urine(true,false),urine(false,true),urine(true,true)];
  const [baseline,meal,water,together]=values;
  if(total===1000) {
    const ref=JSON.parse(readFileSync(new URL('./Offline/v1_ablations.json',import.meta.url))).results[subject].meal.arms;
    ['none','meal','water','mealWater'].forEach((key,i)=>assert(Math.abs(ref[key].find(r=>r.t===60).urine-values[i])<1e-9,key));
  }
  console.log(subject, '• '+total+' mL water • urine over 60 minutes (mL)');
  console.table({baseline,meal,water,together,waterEffectWithoutMeal:water-baseline,
    waterEffectWithMeal:together-meal,interaction:together-meal-water+baseline});
}
