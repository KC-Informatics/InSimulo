import csv,json,subprocess as sp,sys,os,math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
here=Path(__file__).resolve().parent
repo=Path(sys.argv[1]).resolve()
out=here/'work'
out.mkdir(exist_ok=True)
def tilt(t,off=False):
    return dict(autonomic=dict(enabled=True,initial_posture_deg=0,tilt_angle_deg=0,tilt_start_min=1,elapsed_min=t,freeze_baroreflex=off))
def meal(food,water,sham=False):
    q=dict(neuro=dict(circadian_hour=20),conservation_bus=dict(maintenance_intake='adaptive',metabolism=dict(fasting=False)),**tilt(10))
    if food:q['gi_transit']=dict(active=True,meal_kcal=404,digestible_carb_g=57,meal_solid_fraction=.7)
    if water or sham:q['systemic_homeostasis_t2']=dict(heat_loss=dict(enabled=True,history=[dict(start_min=k,duration_min=1,drink_ml=water/4) for k in (0,15,30,45)] if water else []))
    return q
def run(key):
    cmd=['node',str(here/'wasm.mjs')] if key=='wasm' else [str(out/key)]
    p=sp.Popen(cmd,cwd=repo,text=True,stdin=sp.PIPE,stdout=sp.PIPE,bufsize=1)
    data=[]
    timing=[]
    def call(q,t,cp=None):
        r=dict(subject=body,**q,elapsed_seconds=t*60,emit_checkpoint=True)
        if cp:r['checkpoint']=cp
        p.stdin.write(json.dumps(r,separators=(',',':'))+'\n');p.stdin.flush()
        line=p.stdout.readline()
        if not line:raise RuntimeError((key,t,p.poll()))
        y=json.loads(line)
        if y.get('error'):raise ValueError(str(y['error'])[:300])
        return y
    def record(case,arm,t,q,cp=None,delta=None):
        meta=dict(run=key,body=body,case=case,arm=arm,minute=t)
        try:y=call(q,delta if delta is not None else t,cp)
        except ValueError as e:
            data.append(dict(**meta,error=str(e)));return None
        b=y['conservation_bus'];d=b['snapshot']['derived'];audit=b['audit']
        row=dict(**meta,urine=b['urine_ml'],absorbed=(b.get('thermal_transfer') or {}).get('water_ml',0),
            glucose=d['glucose_mg_dl']/18.016,sodium=d['serum_na_mmol_l'],tonicity=d['effective_tonicity_mosm_kg'],
            gfr=d['gfr_ml_min'],flow=d['urine_flow_ml_min'],map=y['cardiovascular']['map_mmhg'],hr=y['cardiovascular']['hr_bpm'],
            residual=max(abs(audit['max_'+x+'_balance_residual']) for x in ('volume','mass','ion')),error='')
        data.append(row)
        return y['life_checkpoint']
    for body in ('female_ref','male_ref'):
        q=meal(False,0);del q['autonomic'];q['conservation_bus']['metabolism']['fasting']=True
        pre=call(q,720)['life_checkpoint']
        for i,arm in enumerate(['none','meal','water','both']):
            for total in [500,750,1000]:
                for t in (range(5,61,5) if total==1000 else [60]):
                    record('drink'+str(total),arm,t,meal(i&1,total if i&2 else 0),pre)
            record('matchedHeat',arm,60,meal(i&1,1000 if i&2 else 0,True),pre)
        # The extended experiment gives every branch four scheduled servings.
        # Controls receive 0 mL at each time. Each endpoint resumes the same fast.
        for minute in [60,65,75,90,105,120,150,180,210,240]:
            amounts=[]
            for k in range(4):
                q=meal(k&1,1000,True)
                if not k&2:
                    for serving in q['systemic_homeostasis_t2']['heat_loss']['history']:
                        serving['drink_ml']=0
                amounts.append(call(q,minute,pre)['conservation_bus']['urine_ml'])
            control,food,drink,both=amounts
            timing.append([key,body,minute,*amounts,drink-control,both-food,(both-food)-(drink-control)])
        if key.endswith('sensor'):continue
        for mode in ('cap','uncapped','dry'):
            for off in [False,True]:
                for loss in [False,True]:
                    arm=('loss' if loss else 'zero')+('Off' if off else 'On')
                    def params(t):
                        volume=(1935 if body=='female_ref' else 2340) if loss else 0
                        return dict(conservation_bus=dict(maintenance_intake='no_water_or_salts' if mode=='dry' else 'adaptive'),
                            trauma=dict(haemorrhage=dict(whole_blood_loss_ml=volume,bleed_duration_min=10)),
                            **tilt(t if mode=='uncapped' else min(10,t),off))
                    for t in [2.5,4,5,6,7.5,9,10,11,15,30,60,120,240] if mode=='cap' else [5,10,15,60,240]:
                        record(mode,arm,t,params(t))
                    if mode=='cap':
                        cp=None;last=0
                        for t in [5,10,15,60,240]:
                            cp=record('continued',arm,t,params(10),cp,t-last)
                            if not cp:break
                            last=t
    p.stdin.close();assert p.wait()==0
    with (out/(key+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(max(data,key=len)))
        w.writeheader();w.writerows(data)
    with (out/(key+'-timing.csv')).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('run,reference,minute,control_mL,meal_mL,water_mL,meal_water_mL,net_water_without_meal_mL,net_water_with_meal_mL,meal_water_interaction_mL'.split(','))
        w.writerows(timing)
    print(key,len(data),'errors',sum(bool(x.get('error')) for x in data),next((x for x in data if x.get('error')),None),flush=True)
with ThreadPoolExecutor(max_workers=7) as pool:
    list(pool.map(run,sys.argv[2:] or [f'{s}-{k}' for k in ('base','sensor') for s in (300,150,75)]))
