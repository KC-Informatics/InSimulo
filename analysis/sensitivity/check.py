"""Check the archived sensitivity tables, optionally against fresh simulation outputs."""
from pathlib import Path
from math import isfinite
import argparse
import csv
import hashlib

here = Path(__file__).resolve().parent
runs = ['wasm', '300-base', '150-base', '75-base', '300-sensor', '150-sensor', '75-sensor']
bodies = ['female_ref', 'male_ref']
arms = ['none', 'meal', 'water', 'both']
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--compare', choices=['all', 'wasm', 'native'])
mode = parser.parse_args().compare


def require(test, note):
    if not test:
        raise ValueError(note)


def read(file):
    with file.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))


def compare(key, name, rows, n, tol):
    if not mode or (mode == 'wasm' and key != 'wasm') or (mode == 'native' and key == 'wasm'):
        return
    actual = read(here / 'work' / name)
    require(len(rows) == len(actual), name + ' row count')
    for i, (a, b) in enumerate(zip(rows, actual), 2):
        require(list(a) == list(b), name + ' columns')
        for j, field in enumerate(a):
            if j < n or field == 'error':
                ok = a[field] == b[field]
            else:
                err = abs(float(a[field]) - float(b[field]))
                ok = err <= (1e-10 if field == 'residual' else tol)
            require(ok, f'{name} row {i} {field}: {a[field]} vs {b[field]}')
    print('Matched', name, len(rows))


for line in (here / 'expected.sha256').read_text().splitlines():
    digest, name = line.split('  ', 1)
    require(hashlib.sha256((here / name).read_bytes()).hexdigest() == digest, name)

samples = {}
times = read(here / 'expected' / 'Meal-water-timing.csv')
require(len(times) == 140, 'timing table length')
for key in runs:
    rows = read(here / 'expected' / (key + '.csv'))
    require(len(rows) == (120 if key.endswith('sensor') else 344), key)
    for row in rows:
        label = key, row['body'], row['case'], row['arm'], float(row['minute'])
        require(row['run'] == key and not row['error'] and label not in samples, label)
        v = {k:float(row[k]) for k in list(row)[5:-1]}
        require(all(isfinite(x) for x in v.values()), label)
        samples[label] = v
    compare(key, key + '.csv', rows, 5, 1e-7)
    subset = [x for x in times if x['run'] == key]
    compare(key, key + '-timing.csv', subset, 3, 1e-7)
    for sex in bodies:
        def get(case, arm, t, field):
            return samples[key, sex, case, arm, t][field]
        for minute in range(5, 61, 5):
            require(get('drink1000','water',minute,'absorbed') ==
                    get('drink1000','both',minute,'absorbed'), (key, sex, minute))
        deltas = {}
        for row in subset:
            if row['reference'] != sex:
                continue
            minute = int(row['minute'])
            c, m, w, mw, water, fed, effect = map(float, list(row.values())[3:])
            require(max(abs(w-c-water), abs(mw-m-fed), abs(fed-water-effect)) < 3e-8, row)
            if minute == 60:
                for arm, amount in zip(arms, [c, m, w, mw]):
                    require(abs(get('drink1000', arm, 60, 'urine')-amount) < 1e-7, row)
            deltas[minute] = effect
        require(sorted(deltas) == [60,65,75,90,105,120,150,180,210,240], (key, sex))
        print(key, sex, 'urine interaction (mL) at 60, 120, 240 min',
              *(round(deltas[t], 2) for t in (60,120,240)))
        if key.endswith('sensor'):
            require(deltas[60] > 0, (key, sex))
            continue
        require(deltas[60] < 0 and abs(deltas[240]) < 10, (key, sex))
        for arm in ('lossOn','lossOff','zeroOn','zeroOff'):
            for minute in (5,10,15,60,240):
                require(abs(get('cap',arm,minute,'gfr') -
                            get('uncapped',arm,minute,'gfr')) < 1e-7, (key, sex, arm, minute))
        print('  GFR (mL/min) at 5 and 10 min, then 240 min with and without maintenance',
              *[round(get(case,'lossOn',t,'gfr'),2)
                for case,t in [('cap',5),('cap',10),('cap',240),('dry',240)]])
require(len(samples) == 1736, 'sample count')
print('Checked', len(samples), 'sensitivity records and', len(times), 'timing contrasts')
