"""Regenerate numerical checks and compare them with the InSimulo paper tables."""
import csv
import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'output'/'analysis'


def close(a, b):
    if not math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-9):
        raise ValueError(f"Different results {a} and {b}")


EXPECTED = {'Table-S3-controls':4, 'S3-cycling-means':16, 'S3-cycling-changes':8,
            'S4-interactions':4, 'S4-blood-loss':220, 'S4-combinations':314,
            'S4-chronic':14, 'S6-anatomy':12}


def table(name):
    with (ROOT/'Supplement'/f'{name}.csv').open(encoding='utf-8-sig') as fp:
        rows = list(csv.DictReader(fp))
    keys = {'Table-S3-controls': ('body','feedback'), 'S3-cycling-means': ('window','measure'),
            'S3-cycling-changes': ('from','to','metric'), 'S4-interactions': ('body','outcome'),
            'S4-chronic': ('body','metric'), 'S6-anatomy': ('panel',)}
    key = keys.get(name, ('body','arm','t'))
    if len(rows) != EXPECTED[name] or len({tuple(row[k] for k in key) for row in rows}) != len(rows):
        raise ValueError(f'Unexpected or duplicate rows in {name}')
    return rows


def verify_records(data):
    for sheet, key in [('S4-blood-loss', 'loss'), ('S4-combinations', 'meal')]:
        rows = table(sheet)
        points = {(ref, arm, row['t']): row for ref, jobs in data.items()
                  for arm, series in jobs[key]['arms'].items() for row in series}
        for row in rows:
            obs = points.pop((row['body'], row['arm'], int(row['t'])))
            for field in row.keys() - {'body', 'arm'}:
                close(obs[field], row[field])
        if points:
            raise ValueError('Missing trajectory samples')
        print(sheet, len(rows), 'samples matched')

    for row in table('Table-S3-controls'):
        arms = data[row['body']]['loss']['arms']
        suffix = {'intact':'', 'disabled':'Frozen'}[row['feedback']]
        for arm, field in [('upright','control'),('donation','loss')]:
            sample = next(v for v in arms[arm+suffix] if v['t']==30)
            close(sample['hr'], row[field+'_hr'])
            close(sample['brachial_sbp'], row[field+'_sbp'])
            close(sample['hr']/sample['brachial_sbp'], row[field+'_si'])
        close(float(row['loss_si'])-float(row['control_si']), row['delta_si'])
        h0, h1, p0, p1 = (float(row[k]) for k in ('control_hr','loss_hr','control_sbp','loss_sbp'))
        close((h1-h0)*(1/p0+1/p1)/2, row['rate_term'])
        close((1/p1-1/p0)*(h1+h0)/2, row['pressure_term'])
        close(float(row['rate_term'])+float(row['pressure_term']), row['delta_si'])

    for row in table('S4-chronic'):
        ref = data[row['body']]
        metric = row['metric']
        def value(exposed):
            if metric in ('metformin','digoxin','atorvastatin'):
                job = 'pk-'+metric+('-ckd' if exposed else '-healthy')
                if metric=='digoxin':
                    job += '-off'
                return ref[job]['profile']['auc_0_24_mg_h_l']
            return ref['severe' if exposed else 'healthy']['renal'][metric]
        close(value(True), row['exposed'])
        close(value(False), row['control'])
        close(value(True)/value(False), row['ratio'])

    for row in table('S4-interactions'):
        obs = data[row['body']]['meal']['arms']
        def branch(name):
            x = next(v for v in obs[name] if v['t']==int(row['minute']))[row['outcome']]
            close(x, row[name])
            return x
        b, f, w, t, fw, ft, wt, all_inputs = map(branch, (
            'none','meal','water','tilt','mealWater','mealTilt','waterTilt','all'))
        close(all_inputs-f-w-t+2*b, row['minus_additive'])
        close(fw-f-w+b, row['meal_water'])
        close(ft-f-t+b, row['meal_tilt'])
        close(wt-w-t+b, row['water_tilt'])
        close(all_inputs-fw-ft-wt+f+w+t-b, row['three_way'])

    for row in table('S6-anatomy'):
        close(float(row['frame_pt'])*float(row['bar_m'])/float(row['field_m']), row['bar_pt'])
    for row in table('S3-cycling-means'):
        close(float(row['prediction'])-float(row['observed']),row['error'])
    for row in table('S3-cycling-changes'):
        close(float(row['estimate'])-float(row['observed']),row['error'])
        arms={s['window']:s for s in table('S3-cycling-means') if s['measure']==row['metric']}
        for src, target in [('observed','observed'), ('prediction','estimate')]:
            close(float(arms[row['to']][src])-float(arms[row['from']][src]),row[target])
    print('Checked donation controls, chronic ratios, factorial effects, scale bars and cycling changes.')


def check_engine_measurements(path):
    fresh = json.loads(path.read_text(encoding='utf8'))
    if fresh['calls'] != 517 or len(fresh['levels']) != 32:
        raise ValueError('Unexpected replay size')
    for case, values in fresh['measurements'].items():
        expected = [r for r in table_s5() if r['study']==case]
        if len(values)!=4 or len(expected)!=4:
            raise ValueError(case)
        for row, number in zip(expected, values):
            close(number, row['v1'])
    if set(fresh['measurements']) != {'Metformin','Hypoxia','Furosemide'}:
        raise ValueError('Missing or unexpected experiment')
    seen = {(x['window'],x['measure'],x['arm']):x['value'] for x in fresh['levels']}
    for row in table('S3-cycling-means'):
        for arm in ('prediction','no_work'):
            close(seen.pop((row['window'],row['measure'],arm)), row[arm])
    if seen:
        raise ValueError('Extra exercise rows')
    print('Matched 32 cycling values and 12 model outcomes in Figure 3.')


def table_s5():
    with (ROOT/'Supplement/Table-S5-outcomes.csv').open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    obj=json.loads((ROOT/'Offline/v1_ablations.json').read_text(encoding='utf8'))
    verify_records(obj['results'])
    if sys.argv[1:] == ['--engine']:
        subprocess.run(['node', str(ROOT/'measurements.mjs')],check=True)
        check_engine_measurements(ROOT/'output'/'measurements.json')
    elif sys.argv[1:]:
        raise SystemExit('Usage: python benchmarks.py [--engine]')
    tasks=[('measurements','verify.py','--out'), ('cohorts','reproduce.py','--out'),
           ('development','reproduce_figure_s2.py','--out-dir')]
    for folder, entry, arg in tasks:
        subprocess.run([sys.executable, '-I', '-X', 'utf8', str(ROOT/'analysis'/folder/entry),
                        arg, str(OUT/folder)], check=True)
    print('Aggregate checks complete. See', OUT)


if __name__ == '__main__':
    main()
