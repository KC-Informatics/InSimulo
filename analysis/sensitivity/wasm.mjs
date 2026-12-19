import {readFileSync} from 'node:fs';
import {createInterface} from 'node:readline';
import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path';
const m=await import(pathToFileURL(resolve('Offline/inputs/body_view.js')));
const input = name => readFileSync(resolve('Offline/inputs/'+name));
await m.default({module_or_path:input('body_view_bg.wasm')});
const json = name => input(name+'.json').toString('utf8');
m.molecular_load(...['human1_core','gene_bridge','cascades_static'].map(k=>json('molecular/'+k)));
m.research_load(json('research/research_graph'),json('research/signatures_and_drugs'));
m.research_load_odes(json('research/ode_bridges'));

for await (const q of createInterface({input:process.stdin})) {
  try { console.log(m.living_body_step(q)); } catch(e) { console.log(JSON.stringify({error:String(e)})); }
}
