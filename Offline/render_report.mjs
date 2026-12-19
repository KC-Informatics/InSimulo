import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
const local=f=>new URL(f,import.meta.url);
const {receipt:r,results:data,timingHistory:timings}=JSON.parse(readFileSync(local('v1_ablations.json')));
assert.equal(createHash('sha256').update(JSON.stringify(data)).digest('hex'),r.sha256);
assert(timings.every(x=>x.sha256===r.sha256));
const runs=timings.slice(0,2);
const refs=['female_ref','male_ref'],lines=[],add=x=>lines.push(x);
const f=(x,n=2)=>x==null?'—':x.toFixed(n);
const pair=(fn,n=2)=>refs.map((s,i)=>f(fn(data[s],s,i),n)).join(' / ');
const avg=(fn,w=.466)=>w*fn(data.female_ref)+(1-w)*fn(data.male_ref);
const table=(labels,rows)=>add([labels,labels.map(()=>'---'),...rows].map(row=>{
 assert.equal(row.length,labels.length);
 return '| '+row.join(' | ')+' |';
}).join('\n'));
const all=Object.values(data).flatMap(x=>Object.values(x));
const replay=all.flatMap(x=>x.replay?[x.replay].flat():[]);
const peak=(a)=>Math.max(...a.map(Math.abs));
const jt=(a,s,k)=>a.jobs.find(x=>x.subject===s&&x.job===k);
const ironMax=peak(all.filter(x=>x.renal).map(x=>x.renal.ironResidual));
const raw=all.flatMap(x=>x.calls);
const time=(a,k)=>pair((_,s)=>jt(a,s,k).ms[0]/1000,3);
const last=timings[0];
function pooled(s){
 const sample=runs.flatMap(a=>['repeat','repeat2'].flatMap(k=>jt(a,s,k).ms.slice(2))).sort((a,b)=>a-b);
 assert.equal(sample.length,40);
 return (sample[19]+sample[20])/2;
}
const sname=s=>s[0].toUpperCase();
add('# InSimulo v1.0 · Cross-organ coupling and reproducibility');
add('F / M denotes the female and male synthetic references. All comparisons below are deterministic simulations. No patient records enter the suite.');
add('Only the baroreflex switch directly interrupts a feedback pathway. The renal comparison changes chronic exposures. The factorial experiment varies three inputs. These contrasts describe the model and cannot establish treatment effects.');
add('## 1. Verification');
assert.equal(runs.length,2);
assert.equal(r.observed,43);
assert.equal(r.registered,43);
assert.equal(replay.length,10);
for(const x of replay){assert.equal(x.states[0],x.states[1]);assert.equal(x.states[2],x.states[3])}
add('Both full runs returned the same deterministic result bytes. Each used '+r.calls.toLocaleString('en-US')+' API calls and returned '+r.busAudits.toLocaleString('en-US')+' shared-bus audits. Each repeated-request pair also matched in independent processes. See the [receipt](REPRODUCE.md) for hashes and measurement definitions.');
table(['Measure','Result'],[
 ['Registered coordinates / observed at least once',r.registered+' / '+r.observed],
 ['Maximum accepted-transfer residual, including N and C6 where returned',r.worstBus.toExponential(6)],
 ['Maximum independent water balance error (L)',peak(refs.map(s=>data[s].water.window.maxClosure)).toExponential(5)],
 ['Separate iron inventory residual, maximum absolute mg',ironMax.toExponential(5)],
 ['Exact zero reads and fractional replay endpoints',replay.length+' / '+replay.length],
 ['Max split error, urine / oral water (L) / portal C6 (mmol)',['urine','absorbed','portal'].map(k=>peak(replay.map(x=>x.errors[k])).toExponential(3)).join(' / ')]
]);
add('All 43 coordinates appeared in the snapshots. Some are gas pressures, fractions or vascular controls. The grouped transfer test uses a threshold of 10⁻¹² in each quantity’s own units. Replay compares current Stage 1 state, the full shared snapshot, cardiovascular, autonomic and physical exchange fields. It checks sums of interval receipts separately.');
table(['Run','Wall s','Warm median ms F/M','Warm p95 ms F/M','10 y CKD s F/M','CKD WASM MiB F/M'],runs.map((a,i)=>[i+1,String(a.wallSeconds),pair((_,s)=>jt(a,s,'repeat').warmMedian,3),pair((_,s)=>jt(a,s,'repeat').warmP95,3),time(a,'severe'),pair((_,s)=>jt(a,s,'severe').firstMiB,4)]));
add('Pooling both repeated-request workers from both runs gives a warm median of **'+pair((_,s)=>pooled(s),4)+' ms** across 40 timed calls per reference. The table uses the first repeated-request worker in each run for comparability with the previous run.');
add('Node '+last.node+' on '+last.platform+' '+last.arch+', '+last.concurrency+' concurrent jobs. Ten timed calls after two warmups per 10-minute combined request. Ten-year memory is the exported linear buffer after the first call in a fresh process, excluding JS and process overhead.');
const worstFe=all.find(x=>x.renal && Math.abs(x.renal.ironResidual)===ironMax);
add('The separate iron inventory reached '+ironMax.toExponential(6)+' mg absolute error in '+worstFe.subject+' ('+worstFe.job+'). This exceeds 10⁻¹² mg. The grouped bus criterion applies only to accepted transfers.');
add('## 2. Acute blood loss and baroreflex interruption');
add('A 450 mL withdrawal and its zero-loss control use 90° tilt. Shock removes 45% of the nominal 4.3 / 5.2 L over 10 min at 0°. The replacement arm adds the modeled 1 L packed-cell input over 30 min starting at minute 30. The baroreflex switch is verified in the returned state. Each point is a fresh horizon. The explicit autonomic assay clock advances to 10 min and is held there to preserve the original donation benchmark. It does not provide a four-hour autonomous posture trajectory.');
const loss=(x,k,t)=>x.loss.arms[k].find(a=>a.t===t);
table(['Contrast (F / M)','MAP mmHg','HR bpm','SV mL','SI','CO L/min','DO₂ mL/min','Lac mM','pH','GFR mL/min','Urine mL'],[
 ...[['upright',30],['donation',30],['donationFrozen',30],['supine',30],['shock',10],['shock',30],['shockFrozen',30],['shock',60],['replacement',60],['shock',240],['replacement',240]].map(([k,t])=>[k+' '+t+' min',...['map','hr','sv','si','co','do2','lactate','ph','gfr','urine'].map(key=>pair(x=>loss(x,k,t)[key],['ph','si'].includes(key)?3:2))])
]);
add('ΔSI at 30 minutes versus the matched upright sham is '+pair(x=>x.loss.deltaSI,5)+' with feedback and '+pair(x=>loss(x,'donationFrozen',30).si-loss(x,'uprightFrozen',30).si,5)+' with the reflex frozen. Withdrawal × feedback below is a difference of differences, subtracting the matching zero-loss response in each reflex state. Disabling baroreflex does not clamp all sympathetic or renal regulation.');
table(['At 30 min','ΔHR bpm F/M','ΔMAP mmHg F/M','ΔDO₂ mL/min F/M','ΔGFR mL/min F/M','Δurine mL F/M'],[['donation','upright'],['shock','supine']].map(([a,c])=>[a+' × feedback',...['hr','map','do2','gfr','urine'].map(k=>pair(x=>loss(x,a,30)[k]-loss(x,c,30)[k]-loss(x,a+'Frozen',30)[k]+loss(x,c+'Frozen',30)[k],4))]));
const delta=(x,k)=>loss(x,'donation',30)[k]-loss(x,'upright',30)[k]-loss(x,'donationFrozen',30)[k]+loss(x,'uprightFrozen',30)[k];
add('After sham subtraction, the active reflex preserved '+pair(x=>delta(x,'map'))+' mmHg MAP and '+pair(x=>delta(x,'gfr'))+' mL/min GFR during upright donation. Severe loss reached the zero GFR floor in both reflex states at 30 min. The zero difference at this floor cannot establish renal independence.');
add('The two shock arms agree through minute 30. The rescue replay crosses the delayed input after a 913.125 s cut. DO₂ is a projection of shared flow and blood oxygen content at the observation time. The debt source samples the opening of each integration cell. Parallel movement of lactate and GFR does not establish that lactate caused the GFR change.');

add('## 3. Renal disease, mineral regulation, iron and drug exposure');
add('The primary comparison uses 3,650 days in both arms with ordinary daily activity and nutrition. The exposed references receive chronic hypertension and hyperglycaemia inputs of 185 mmHg and 16 mmol/L. These are fixed synthetic scenarios. The 1,825-day point uses 180/14, so it is a separate intermediate severity scenario. No longitudinal participant series or single-link kidney knockout is implied.');
const cohorts={reference:'Reference 1 y',healthy:'Reference 10 y',mid:'Intermediate 5 y',severe:'Severe 10 y',offHealthy:'Reference 10 y, daily off',off:'Severe 10 y, daily off'};
table(['Scenario F / M','Host GFR','EPO','Hb','Liver Fe','PTH','Serum Ca','Ionized Ca','PO₄'],Object.entries(cohorts).map(([k,label])=>[label,...['hostGfr','epo','hb','hepatic','pth','ca','ionizedCa','po4'].map(key=>pair(x=>x[k].renal[key],3))]));
add('Units are mL/min, mU/mL, g/dL, mg, pg/mL and mmol/L for the final three columns. The matched subjects age for the same duration. Daily-off removes an entire background protocol, including the shared-bus output in these runs. Dashes indicate unavailable ionized calcium. Serum calcium is still reported.');
const diff=(k,key)=>avg(x=>x.severe.renal[key]-x[k].renal[key]);
table(['Severe 10 y minus comparator','ΔHb g/dL','Δln PTH','ΔEPO mU/mL'],['healthy','reference'].map(k=>[cohorts[k],...['hb','lnPth','epo'].map(key=>f(diff(k,key),6))]));
add('The historical weighting is 46.6% F and 53.4% M. The 1-year and 10-year reference Hb and PTH coincide at the returned precision. Hepatic iron decreases in the female reference but increases in the male reference. Male intermediate PTH is slightly below its reference value. The model does not demonstrate a uniformly monotonic bone or iron response.');
const pk=(x,name)=>x['pk-'+name].profile;
const pkJobs=['metformin','atorvastatin','digoxin'];
const prof=(x,id,status)=>pk(x,id+'-'+status+(id==='digoxin'?'-off':''));
const ratio=(x,id,key)=>prof(x,id,'ckd')[key]/prof(x,id,'healthy')[key];
add('### Drug exposures');
add('These 3,650-day PK experiments reproduce a separate historical 195 mmHg / 16 mmol/L challenge. Metformin and atorvastatin appear together in both requests. Digoxin ± clarithromycin is a separate factorial comparison. Absolute 0–24 h plasma AUC is in mg·h/L. The model’s internal fold reference differs from the matched ten-year simulation. Each column names its denominator.');
table(['Drug F / M','AUC healthy','AUC CKD','CKD / healthy run','Unbound CKD / healthy run','Total / internal','Unbound / internal','Renal CL healthy → CKD mL/min'],pkJobs.map(id=>[id,...['healthy','ckd'].map(t=>pair(x=>prof(x,id,t).auc_0_24_mg_h_l,4)),...['auc_0_24_mg_h_l','unbound_auc_0_24_mg_h_l'].map(k=>pair(x=>ratio(x,id,k),4)),...['auc_ratio_vs_healthy','unbound_auc_ratio_vs_healthy'].map(k=>pair(x=>prof(x,id,'ckd')[k],4)),['healthy','ckd'].map(t=>pair(x=>prof(x,id,t).renal_cl_plasma_ml_min,2)).join(' → ')]));
const pg=(x,t,u)=>pk(x,'digoxin-'+t+'-'+u);
const ddi=(x,t)=>pg(x,t,'on').auc_0_24_mg_h_l/pg(x,t,'off').auc_0_24_mg_h_l;
table(['Digoxin F / M','Without inhibitor','With inhibitor','Within-arm ratio','P-gp intestinal / tubular multipliers per body'],['healthy','ckd'].map(t=>[t,...['off','on'].map(k=>pair(x=>pg(x,t,k).auc_0_24_mg_h_l,4)),pair(x=>ddi(x,t),4),refs.map(s=>{const v=pg(data[s],t,'on').first_pass.pgp;return f(v.enterocyte,4)+' / '+f(v.tubular,4)}).join(' and ')]));
add('The digoxin interaction ratio in CKD divided by that in the healthy simulation is '+pair(x=>ddi(x,'ckd')/ddi(x,'healthy'),6)+'. Clarithromycin changes the modeled P-gp interaction. Co-administration cannot isolate a transporter mechanism.');
add('The matched ratios use the returned 0–24 h AUC values, rounded by the API to four decimal places. The internal ratios use a separate engine reference and are reported to three decimals. For comparison, the following table uses the full-precision single-administration total AUC extrapolated to infinity. The JSON preserves both definitions.');
table(['Drug','Disposition','Matched total 0–24 h F / M','Matched unbound 0–24 h F / M','Matched single-dose total 0–∞ F / M'],pkJobs.map(id=>[id,prof(data.female_ref,id,'ckd').route,...['auc_0_24_mg_h_l','unbound_auc_0_24_mg_h_l'].map(k=>pair(x=>ratio(x,id,k),8)),pair(x=>prof(x,id,'ckd').single_administration.auc_inf_mg_h_l/prof(x,id,'healthy').single_administration.auc_inf_mg_h_l,8)]));
add('## 4. Food, water and posture');
add('The X57 benchmark uses a 12-hour fast, an explicit 20:00 clock setting and a 404 kcal, 57 g carbohydrate, 70% solid input. Its glucose excursion is relative to an identically prepared no-meal arm with the fasting flag released. The five-minute grid extends to 120 minutes with later samples through 240 minutes. Both peaks occurred at '+pair(x=>x.meal.peak.t,0)+' min, with excursions of '+pair(x=>x.meal.peak.excursion,4)+' mmol/L.');
add('The separate seated water reconstruction gives 500 mL at −90 min, then four one-minute 250 mL servings at minutes 0, 15, 30 and 45. Urine from 0–60 min excludes preload urine. Later values are cumulative after the minute-60 reset. Minima are sampled each minute over 0–240. Plasma changes use the original pre-preload volume.');
table(['Body','0–60 mL','60–120','60–180','60–240','0–240','Min ΔPV mL','Min GFR mL/min','Min ≥101?'],refs.map(s=>{const a=data[s].water.window;return [sname(s),f(a.pre),...a.post.map(x=>f(x)),f(a.pre+a.post[2]),f(a.pvMin,4),f(a.gfrMin,4),a.gfrMin>=101?'yes':'no']}));
add('The male minimum rounds to 101 mL/min but misses an unrounded ≥101 criterion. Female post-reset urine is lower and minimum plasma displacement is larger. The male headline is not a two-body result.');
add('### Eight matched combinations');
add('Each arm starts at the same 12-hour fasting checkpoint. Food is X57. Water is the 1 L rapid schedule without the separate seated preload. Tilt is the explicit manual 70° assay starting at minute 1 with a 10-minute autonomic clock. The zero-tilt arms have the same clock. Values at minute zero are the common pre-intervention state. The continuing fast is an additional control. The eight factorial arms share the released fasting flag, including the no-input control. This keeps the flag itself out of the interaction estimate.');
const mr=(x,arm,t)=>x.meal.arms[arm].find(v=>v.t===t);
table(['60 min F / M','Glucose mM','Insulin pmol/L','HR bpm','MAP mmHg','SV mL','GFR mL/min','Urine mL','PV mL'],['fasting','none','meal','water','tilt','mealWater','mealTilt','waterTilt','all'].map(k=>[k,...['glucose','insulin','hr','map','sv','gfr','urine','pv'].map(key=>pair(x=>mr(x,k,60)[key],3))]));
table(['All inputs F / M','Glucose mM','Insulin pmol/L','HR bpm','MAP mmHg','GFR mL/min','Urine mL','Na mmol/L','Absorbed mL'],[5,15,30,60,120,240].map(t=>[t+' min',...['glucose','insulin','hr','map','gfr','urine','na','absorbed'].map(key=>pair(x=>mr(x,'all',t)[key],3))]));
const interaction=(x,t)=>x.meal.interaction.find(v=>v.t===t);
table(['60 min F / M','Glucose mM','Insulin pmol/L','HR bpm','GFR mL/min','Urine mL'],['beyondSingles','threeWay'].map(k=>[k,...['glucose','insulin','hr','gfr','urine'].map(m=>pair(x=>interaction(x,60)[m][k],6))]));
const peaks=refs.map(s=>data[s].meal.arms.all.map((x,i)=>({t:x.t,g:x.glucose-data[s].meal.arms.waterTilt[i].glucose})).reduce((a,b)=>a.g>b.g?a:b));
add('With water and tilt held present, the maximum sampled meal increment is '+peaks.map(x=>f(x.g,4)).join(' / ')+' mmol/L at '+peaks.map(x=>x.t).join(' / ')+' min. The grid here is coarser than in the standalone X57 benchmark. Manual tilt holds the HR projection constant after its assay horizon, limiting interpretation of the zero HR interactions.');
add('Beyond singles is all − meal − water − tilt + 2 × none. Three-way is all − the three paired arms + the three single arms − none. The urine departure from simple addition is substantial at 60 minutes. The three-way term is much smaller. Much of the departure is therefore attributable to pairwise effects. This algebra describes model predictions only. The shared-state replay includes 137.125, 3301.25 and 7201.5 s cuts and zero reads. The seated reconstruction uses an additional cut at challenge minute 55 plus 1.25 s.');
add('## Computation time by arm');
add('Each cell sums the timed API calls for one body in one run. These include repeated evaluations from the initial state. Parallel job totals must not be interpreted as sequential wall time.');
table(['Arm','Number of calls per reference','Run 1 F / M s','Run 2 F / M s'],Object.keys(data.female_ref).map(k=>[k,data.female_ref[k].calls.length,...runs.map(a=>pair((_,s)=>jt(a,s,k).ms.reduce((m,n)=>m+n,0)/1000,3)),...(runs.length===1?['—']:[])]));
add('## Boundaries for interpretation');
add('The manual tilt model approximates pulsatile unloading and partitions venous displacement by compliance. These submechanisms have no separate switches here. The two reference bodies cannot establish population effects, and joint perturbations cannot isolate individual transporters.');
add('All results use synthetic inputs. No human outcome benchmark was run. The performance measurements include parallel workload contention and exclude browser rendering.');
add('See [reproduction instructions](REPRODUCE.md), [offline runner](run_v1_reproduce_and_ablations.mjs) and [machine-readable trajectories](v1_ablations.json).');
const text=lines.join('\n\n')+'\n';
assert(!/NaN|Infinity|undefined|\r/.test(text));
writeFileSync(local('COUPLING_ABLATIONS_V1.md'),text);
