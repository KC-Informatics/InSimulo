"""Writes the Python-made test data that the Rust exact-port tests read (engine/crates/body-core/tests via
`cargo test -p body-core`). Re-run only when the references (tools/genseed.py, generators/kcmath.py, generators/kcgen.py)
change:   uv run --with numpy python engine/testdata/make_testdata.py [--packages ./packages]

Floats are written as 16-digit hex of their IEEE-754 bit pattern ("0x..."), so the JSON parser cannot round them.
  genseed_cells.json      1000 random cells (negative addresses and addresses around 2^40 included): seed, 4 stream values, 2 uniforms
  kcmath_vectors.json     10,000 inputs per function of generators/kcmath.py with the Python results
  field_small/            a made-up field pair (1 and 3 components, with NaN nodes) in the exact file format
  field_samples.json      2,000 sample points per field evaluated with kcgen.Field (small fixture + the real female_ref LV fields)
"""
import argparse
import json
import math
import random
import struct
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / 'generators'))
sys.path.insert(0, str(ROOT / 'tools'))
import genseed  # noqa: E402
import kcgen  # noqa: E402
import kcmath  # noqa: E402


def hx(f):
    return '0x%016x' % struct.unpack('<Q', struct.pack('<d', float(f)))[0]


def h64(v):
    return '0x%016x' % (v & ((1 << 64) - 1))


def make_genseed(rng):
    gens = ['heart.l4.cardiomyocyte_and_capillary', 'heart.l3.myocardial_architecture', 'liver.l3.lobule', 'x', '']
    sids = ['ventricle_l', 'heart_ventricle_l', 'liver', 'cérebro', 'a' * 40]
    out = []
    for n in range(1000):
        mode = n % 5
        if mode == 0:
            i, j, k = [rng.randint(-2 ** 20, 2 ** 20) for _ in range(3)]
        elif mode == 1:
            i, j, k = [rng.randint(-2 ** 40 - 5, 2 ** 40 + 5) for _ in range(3)]
        elif mode == 2:
            i, j, k = [rng.choice([-1, 0, 1, 2 ** 40, -2 ** 40, 2 ** 62, -2 ** 63, 2 ** 63 - 1]) for _ in range(3)]
        elif mode == 3:
            i, j, k = [rng.randint(-50, 50) for _ in range(3)]
        else:
            i, j, k = [rng.randint(-2 ** 62, 2 ** 62) for _ in range(3)]
        gs = rng.choice([0, 42, -7, 2 ** 40, rng.randint(-2 ** 63, 2 ** 63 - 1)])
        g, s, lat = rng.choice(gens), rng.choice(sids), rng.randint(0, 5)
        seed = genseed.cell_seed(gs, g, s, lat, i, j, k)
        out.append({'global_seed': gs, 'generator_id': g, 'structure_id': s, 'lattice': lat, 'i': i, 'j': j, 'k': k,
                    'seed': h64(seed), 'streams': [h64(genseed.stream(seed, m)) for m in (0, 1, 2, 5, 1000)],
                    'uniforms': [hx(genseed.uniform(seed, m)) for m in (0, 3, 9)]})
    extra = {'splitmix64_0': h64(genseed.splitmix64(0)), 'fnv1a64_heart': h64(genseed.fnv1a64('heart')),
             'fnv1a64': [[t, h64(genseed.fnv1a64(t))] for t in ['', 'a', 'ventricle_l', 'cérebro', 'heart.l3.myocardial_architecture']]}
    return {'cells': out, **extra}


def make_kcmath(rng, N=10000):
    R = lambda lo, hi: lo + (hi - lo) * rng.random()
    def angle():
        m = rng.randint(0, 3)
        return R(-8, 8) if m == 0 else R(-1e5, 1e5) if m == 1 else R(-1e-3, 1e-3) if m == 2 else R(-60, 60)
    d = {}
    d['sin'] = [[hx(x), hx(kcmath.sin(x))] for x in (angle() for _ in range(N))]
    d['cos'] = [[hx(x), hx(kcmath.cos(x))] for x in (angle() for _ in range(N))]
    sc = []
    for _ in range(N):
        x = angle()
        s, c = kcmath.sincos(x)
        sc.append([hx(x), hx(s), hx(c)])
    d['sincos'] = sc
    at = []
    for n in range(N):
        sc_ = 10 ** R(-3, 3)
        y, x = R(-1, 1) * sc_, R(-1, 1) * 10 ** R(-3, 3)
        if n % 50 == 0:
            x = 0.0
        if n % 97 == 0:
            y = 0.0
        at.append([hx(y), hx(x), hx(kcmath.atan2(y, x))])
    d['atan2'] = at
    d['atan'] = [[hx(x), hx(kcmath.atan(x))] for x in (R(-1, 1) * 10 ** R(-6, 6) for _ in range(N))]
    d['exp'] = [[hx(x), hx(kcmath.exp(x))] for x in (R(-700, 700) if n % 2 else R(-20, 20) for n in range(N))]
    d['log'] = [[hx(x), hx(kcmath.log(x))] for x in (10 ** R(-300, 300) if n % 2 else R(0.1, 10) for n in range(N))]
    g = []
    for n in range(N):
        u1, u2 = rng.random(), rng.random()
        if n == 0:
            u1 = 0.0
        a, b = kcmath.gauss_pair(u1, u2)
        g.append([hx(u1), hx(u2), hx(float(a)), hx(float(b))])
    d['gauss_pair'] = g
    d['consts'] = {k: hx(getattr(kcmath, k)) for k in ('PI', 'PI_2', 'PI_4', 'TWO_OVER_PI', '_P1', '_P2', '_P3', 'LN2_HI', 'LN2_LO', 'LN2', 'INV_LN2', 'TAN_PI_8')}
    d['tables'] = {k: [hx(v) for v in getattr(kcmath, k)] for k in ('_SIN', '_COS', '_EXP', '_ATAN', '_LOG')}
    return d


def write_small_field(rng):
    """A made-up field in the exact file format: 1-component 'wall_depth'-like and 3-component 'fibre_dir'-like."""
    folder = HERE / 'field_small'
    folder.mkdir(exist_ok=True)
    shape = (13, 11, 12)
    origin = [-0.0123, 1.0456, 0.0789]
    spacing = 0.001
    xs = np.arange(shape[0])[:, None, None]
    ys = np.arange(shape[1])[None, :, None]
    zs = np.arange(shape[2])[None, None, :]
    wd = (0.5 + 0.04 * xs - 0.03 * ys + 0.02 * np.sin(zs)).astype('<f4') + np.zeros(shape, '<f4')
    ang = 0.3 * xs + 0.2 * ys + 0.1 * zs
    fd = np.stack([np.cos(ang) + 0 * zs, np.sin(ang) + 0 * zs, 0.3 * np.cos(2 * ang) + 0 * zs], axis=-1).astype('<f4')
    fd = (fd / np.linalg.norm(fd, axis=-1, keepdims=True)).astype('<f4')
    nanmask = (xs + ys + zs) % 7 == 0
    nanmask = np.broadcast_to(nanmask, shape)
    wd = np.where(nanmask, np.float32('nan'), wd).astype('<f4')
    fd = np.where(nanmask[..., None], np.float32('nan'), fd).astype('<f4')
    for name, arr, nc in (('wall_depth', wd, 1), ('fibre_dir', fd, 3)):
        (folder / f'{name}.bin').write_bytes(arr.astype('<f4').tobytes())
        (folder / f'{name}.json').write_text(json.dumps({
            'format': 'kc-body-field', 'format_version': 1, 'name': name, 'structure_id': 'ventricle_l', 'subject': 'synthetic',
            'dtype': 'float32', 'endianness': 'little', 'shape': list(shape), 'components': nc, 'origin_m': origin,
            'spacing_m': spacing, 'file': f'{name}.bin', 'bytes': arr.nbytes, 'sha256': 'fixture', 'tier': 'illustrative'}, indent=1))
    return folder, np.array(origin), spacing, shape


def sample_points(origin, spacing, shape, rng, n=2000):
    lo = np.array(origin) - 1.5 * spacing
    hi = np.array(origin) + (np.array(shape) + 0.5) * spacing
    P = np.stack([lo[a] + (hi[a] - lo[a]) * np.array([rng.random() for _ in range(n)]) for a in range(3)], axis=1)
    # points exactly on nodes and cell faces
    for m in range(0, n, 40):
        P[m] = origin + spacing * np.array([rng.randint(0, shape[a] - 1) for a in range(3)])
    return P


def sample_json(folder, names, origin, spacing, shape, rng):
    P = sample_points(origin, spacing, shape, rng)
    out = {'points': [[hx(v) for v in p] for p in P]}
    for nm in names:
        f = kcgen.Field(folder, nm)
        v = f.sample(P)
        out[nm] = [[hx(x) for x in np.atleast_1d(r)] for r in v]
        out[nm + '_nan'] = int(np.isnan(v).any(axis=-1).sum() if v.ndim > 1 else np.isnan(v).sum())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--packages', default='./packages')
    a = ap.parse_args()
    rng = random.Random(20261204)
    (HERE / 'genseed_cells.json').write_text(json.dumps(make_genseed(rng)))
    (HERE / 'kcmath_vectors.json').write_text(json.dumps(make_kcmath(rng)))
    folder, origin, spacing, shape = write_small_field(rng)
    res = {'small': {'folder': 'field_small', **sample_json(folder, ['wall_depth', 'fibre_dir'], origin, spacing, shape, rng)}}
    real = Path(a.packages) / 'female_ref/cardiovascular/ventricle_l/fields'
    if real.exists():
        f = kcgen.Field(real, 'wall_depth')
        res['female_ref'] = {'folder': 'female_ref/cardiovascular/ventricle_l/fields', 'sha256': f.sha256,
                             **sample_json(real, ['wall_depth', 'fibre_dir'], f.origin, f.h, tuple(f.shape), rng)}
    (HERE / 'field_samples.json').write_text(json.dumps(res))
    for p in sorted(HERE.glob('*.json')):
        print(p.name, p.stat().st_size)


if __name__ == '__main__':
    main()
