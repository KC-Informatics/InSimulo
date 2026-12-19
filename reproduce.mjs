import {root,hash} from './scripts/verify.mjs';
import {cpSync, readFileSync, mkdirSync, mkdtempSync, writeFileSync, unlinkSync} from 'node:fs';
import {join,resolve} from 'node:path';
import {spawnSync} from 'node:child_process';
import assert from 'node:assert/strict';
const out=join(root,'output');
mkdirSync(out,{recursive:true});
const run=mkdtempSync(join(out,'replay-'));
cpSync(join(root,'Offline'),run,{recursive:true});
const args=process.argv.slice(2);
if(args.length && (args.length!==2 || args[0]!=='--sources' || !args[1]))
  throw Error('Use node reproduce.mjs [--sources PATH_TO_TSV_DIRECTORY]');
const full=args.length===2;
const temp=join(run,'local-interactions.json');
function launch(file){
  const env={...process.env,INSIMULO_REPLAY_PROFILE:full?'with-network':'standalone'};
  const task=spawnSync(process.execPath,[file],{cwd:run,stdio:'inherit',env});
  if(task.error)throw task.error;
  assert.equal(task.status,0,file);
}
if(full){
  const built=spawnSync(process.env.PYTHON||'python',['-I',join(run,'rebuild_network.py'),resolve(args[1])],
    {stdio:['ignore','pipe','inherit'],maxBuffer:2**21});
  if(built.error)throw built.error;
  assert.equal(built.status,0,'Local graph reconstruction failed');
  assert.equal(hash(built.stdout),'1729efe0e5203799d3b4a7e0e161d20754b21e59c7681f642c5d05e9a4643000');
  writeFileSync(temp,built.stdout,{flag:'wx',mode:0o600});
}
try {
  launch('run_v1_reproduce_and_ablations.mjs');
} finally {
  if(full) unlinkSync(temp);
}
if(!full){
  const {results,receipt,omitted}=JSON.parse(readFileSync(join(run,'standalone_results.json')));
  assert.equal(receipt.calls,1288);
  assert.equal(receipt.busAudits,1272);
  assert.equal(omitted.length,4);
  const original=JSON.parse(readFileSync(join(root,'Offline','v1_ablations.json'))).results;
  for(const {subject,job} of omitted) delete original[subject][job];
  assert.deepEqual(results,original);
  console.log('Standalone verified. See '+join(run,'standalone_results.json'));
  process.exit(0);
}
launch('render_report.mjs');
const {results,receipt,timingHistory}=JSON.parse(readFileSync(join(run,'v1_ablations.json')));
assert.equal(receipt.calls,1292);
assert.equal(receipt.busAudits,1272);
assert.equal(hash(JSON.stringify(results)),'3ea5b5f86619d2c2b7e950765de939291be2c878fe0956a9afccf558f8306f1a');
assert.equal(timingHistory.at(-1).sha256,receipt.sha256);
assert.equal(hash(readFileSync(join(run,'COUPLING_ABLATIONS_V1.md'))),hash(readFileSync(join(root,'Offline','COUPLING_ABLATIONS_V1.md'))));
console.log('Matched InSimulo v1.0 numerical results and report. Files in '+run);
