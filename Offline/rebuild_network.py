"""Build the optional paper network locally from separately obtained, authorised tables."""
import csv
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent


def encode(x):
    return (json.dumps(x, separators=(',', ':'), ensure_ascii=False) + '\n').encode()


def build(directory):
    policy = json.loads((HERE / 'literature-screen.json').read_bytes())
    graph = json.loads((HERE / 'inputs/research/research_graph.json').read_bytes())
    genes = graph['genes']
    excluded = set(policy['exclude_pmids'])
    best, signs = {}, defaultdict(set)
    for db, filename in [('omnipath', 'omnipath_signed_human.tsv'), ('collectri', 'collectri_human.tsv')]:
        source = directory / filename
        if not source.is_file():
            raise SystemExit('Missing separately supplied input ' + filename)
        if hashlib.sha256(source.read_bytes()).hexdigest() != policy['sha256'][filename]:
            raise SystemExit('Wrong source snapshot for ' + filename)
        with source.open(encoding='utf8', newline='') as f:
            for row in csv.DictReader(f, delimiter='\t'):
                s, t = row['source_genesymbol'], row['target_genesymbol']
                if s == t or s not in genes or t not in genes:
                    continue
                sign = int(row['consensus_stimulation'] == 'True') - int(row['consensus_inhibition'] == 'True')
                refs = sorted(set(re.findall(r':(\d{6,9})', row['references'])) - excluded)
                if not sign or not refs:
                    continue
                effort = int(row['curation_effort'] or 1)
                key = (s, t)
                signs[key].add(sign)
                if key in best and effort <= best[key]['curation_effort']:
                    continue
                best[key] = dict(src=s, dst=t, sign=sign, weight=round(min(.90, .45 + .08 * min(effort, 6)), 3),
                                 db=db, curation_effort=effort, pmids=refs[:3])
    for pair in best:
        if len(signs[pair]) > 1:
            best[pair]['conflicting_signs'] = True
    graph['edges'] = [best[k] for k in sorted(best)]
    if hashlib.sha256(encode(graph['edges'])).hexdigest() != policy['edge_sha256']:
        raise SystemExit('The reconstructed interactions differ from the paper network')
    extra = set(graph['extension_symbols'])
    connected = {g for pair in best for g in pair}
    eligible = {g for pair in best if not extra.intersection(pair) for g in pair} | (extra & connected)
    for symbol, item in genes.items():
        if symbol in eligible and item['evidence_tier'] == 'read_only_hpa':
            item['evidence_tier'] = 'signed_signaling_tf'
    graph['stats'].update(edges=len(best), connected_genes=len(connected))
    graph['about'] = 'Local paper network from user-supplied data. Original source terms apply.'
    graph['sources']['omnipath'] = 'OmniPath, PMID 33749993'
    graph['sources']['collectri'] = 'CollecTRI, PMID 37843125'
    return graph


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Supply the folder containing the two authorised TSV inputs.')
    sys.stdout.buffer.write(encode(build(Path(sys.argv[1]))))
