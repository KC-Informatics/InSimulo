"""Isolated numerical experiments. No source or binary is changed in the release directory."""
from pathlib import Path
import os, subprocess as sp, tempfile, shutil, json, hashlib, sys
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
repo=Path(sys.argv[1]).resolve()
out=here/'work'
out.mkdir(exist_ok=True)
def change(path,old,new):
    s=path.read_text()
    if s.count(old)!=1: raise ValueError((path,old))
    path.write_text(s.replace(old,new))
def variant(key):
    step,key2=key.split('-')
    with tempfile.TemporaryDirectory(prefix='insimulo-grid-') as temp:
        root=Path(temp)
        for directory in ['engine','data','tools','generators']:
            shutil.copytree(repo/directory,root/directory,ignore=shutil.ignore_patterns('target','__pycache__'))
        src=root/'engine/crates/body-core/src'
        if step!='300':
            change(src/'bus_stage1.rs','pub(crate) const TICK: u64 = 300_000_000;',f'pub(crate) const TICK: u64 = {step}_000_000;')
        if key2=='sensor':
            change(src/'bus_cardiorenal_pk.rs','let dilution = (290. - tonicity(v)).min(2. * (NA0 - v.serum_na_mmol_l));','let dilution = 2. * (NA0 - v.serum_na_mmol_l);')
        (src/'bin').mkdir(exist_ok=True)
        shutil.copyfile(here/'driver.rs',src/'bin/paper_probe.rs')
        env=dict(os.environ,CARGO_PROFILE_DEV_DEBUG='0',CARGO_PROFILE_DEV_OPT_LEVEL='0',CARGO_INCREMENTAL='0',CARGO_BUILD_JOBS='3')
        with (out/(key+'.log')).open('w') as f:
            x=sp.run(['cargo','build','--offline','--locked','-p','body-core','--bin','paper_probe'],cwd=root/'engine',env=env,stdout=f,stderr=sp.STDOUT)
        if x.returncode:raise RuntimeError((out/(key+'.log')).read_text()[-1250:])
        shutil.copyfile(root/'engine/target/debug/paper_probe',out/key)
        (out/key).chmod(0o755)
        print('Built',key,flush=True)
with ThreadPoolExecutor(max_workers=3) as pool:
    list(pool.map(variant,sys.argv[2:] or [f'{s}-{k}' for k in ('base','sensor') for s in [300,150,75]]))
