#!/usr/bin/env python3
"""kdb_data: exact access to the knot resurgence data in this repository (standard library only).

    import kdb_data as kd
    kd.knots()                                   # ['10_1', '4_1', ...]
    kd.items('5_2')                              # ['cs/knot', 'cs/series_trivial_x1', ..., 'critical/critical_stokes']
    kd.load('5_2', 'cs/stokes_x')                # the JSON object of one file
    kd.series('7_2', 'trivial', x='1')           # [Fraction, ...]: coefficient of h^n of Phi_0(1; h)
    kd.series('7_2', 's1', x='6/5')              # dict of sector s1 at x = 6/5 (numbers stay strings)
    kd.stokes('5_2', 'plus', x='symbol')         # {k: A_k}, A_k[i][j] = {x~ exponent: int}; x='1': A_k[i][j] = int
    kd.trivial_row('5_2', 'minus', x='symbol')   # {k: row}, row[j] = {x~ exponent: Fraction}; x='1': row[j] = Fraction
    kd.critical_series('5_2', 'u_Delta')         # point dict; exact coefficients converted to Fraction
    kd.critical_stokes('5_2', 'u_R', 'plus')     # {k: S_k}, S_k[i][j] = {x~ exponent: int}

Numbers are returned exactly: integers, Fractions, or the decimal strings of the files (never floats).
`python3 kdb_data.py --selftest` loads every file listed in MANIFEST.json and checks its sha256 and header.
"""
import hashlib
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data' / 'knots'
HEADER = ('schema', 'knot', 'group', 'side', 'status', 'label')
_RATIONAL = re.compile(r'-?\d+(/\d+)?')


def _q(v):
    """an exact number as Fraction ('a/b', 'a', int); anything else is returned unchanged"""
    if isinstance(v, bool):
        return v
    if isinstance(v, int):
        return Fraction(v)
    if isinstance(v, str) and _RATIONAL.fullmatch(v.strip()):
        return Fraction(v.strip())
    return v


def _laurent(e, conv=int):
    """{'exp': c} -> {int exp: conv(c)}"""
    return {int(k): conv(v) for k, v in e.items()}


# ------------------------------------------------------------------ files
def manifest():
    return json.loads((HERE / 'MANIFEST.json').read_text())


def knots():
    """the knots of the release"""
    return sorted({f['path'].split('/')[2] for f in manifest()['files']})


def items(knot):
    """the items of a knot, as 'side/name' (side = cs, dual or critical)"""
    out = []
    for f in manifest()['files']:
        p = f['path'].split('/')
        if p[2] == knot:
            out.append(f'{p[4]}/{p[5][:-5]}')
    return sorted(out)


def load(knot, item):
    """the JSON object of one file; item = 'cs/stokes_x' or just 'stokes_x' (searched in cs, dual, critical)"""
    if '/' in item:
        return json.loads((DATA / knot / 'SL2' / f'{item}.json').read_text())
    for side in ('cs', 'dual', 'critical'):
        p = DATA / knot / 'SL2' / side / f'{item}.json'
        if p.exists():
            return json.loads(p.read_text())
    raise FileNotFoundError(f'{knot}: no item {item}')


def _xname(x):
    return str(x).replace('/', '-')


# ------------------------------------------------------------------ perturbative series
def series(knot, sector, x='1'):
    """sector 'trivial' (or '0'): x = '1' -> list of Fractions (coefficient of h^n, the longest stored list);
                                  x = 'symbol' -> the exact result in x (dict of rational-function strings);
                                  x = '6/5' etc. -> the grid entry of series_trivial_xgrid (dict).
       non-abelian sector ('s1', 'g', ...): the sector dict of series_nonabelian_x<x>.json."""
    if sector in ('trivial', '0'):
        if str(x) == '1':
            d = load(knot, 'cs/series_trivial_x1')
            ext = d.get('extension')
            co = ext['coefficients'] if isinstance(ext, dict) and len(ext.get('coefficients', [])) > len(d.get('coefficients', [])) else d['coefficients']
            return [_q(c) for c in co]
        if str(x) == 'symbol':
            return load(knot, 'cs/series')['result']
        grid = load(knot, 'cs/series_trivial_xgrid').get('grid', {}).get('points', {})
        if str(x) not in grid:
            raise KeyError(f'{knot}: x = {x} not on the grid {sorted(grid)}')
        return grid[str(x)]
    d = load(knot, f'cs/series_nonabelian_x{_xname(x)}')
    secs = d.get('sectors') or d.get('result') or {}
    if sector not in secs:
        raise KeyError(f'{knot}: no sector {sector}; sectors: {sorted(secs)}')
    return secs[sector]


# ------------------------------------------------------------------ Stokes data near x = 1
def _side(side):
    s = str(side).lower()
    if s in ('plus', '+', 'upper'):
        return 'plus'
    if s in ('minus', '-', 'lower'):
        return 'minus'
    raise ValueError("side is 'plus' or 'minus'")


def stokes(knot, side, x='symbol'):
    """A^+ (side 'plus', cones I -> II, series in q~) or A^- ('minus', III -> IV, series in y = 1/q~) of the non-abelian block.
       Returns {k: A_k}: x = 'symbol' -> A_k[i][j] = {x~ exponent: int}; x = '1' -> A_k[i][j] = int."""
    item = 'cs/stokes_x' if str(x) == 'symbol' else 'cs/stokes_x1'
    red = load(knot, item)['reduced']
    S = red['S_plus' if _side(side) == 'plus' else 'S_minus']
    k0 = int(S.get('first_order', 0))
    conv = (lambda e: _laurent(e)) if item.endswith('stokes_x') else int
    return {k0 + i: [[conv(e) for e in row] for row in m] for i, m in enumerate(S['coefficients'])}


def trivial_row(knot, side, x='symbol'):
    """the trivial-connection row Gamma^+ ('plus') or Gamma^- ('minus') of the full Stokes matrix [[1, Gamma], [0, A]].
       x = 'symbol' -> {k: row}, row[j] = {x~ exponent: Fraction} (the rows of the radial frame of the file);
       x = '1' -> {k: row}, row[j] = Fraction."""
    s = _side(side)
    if str(x) == '1':
        d = load(knot, 'cs/trivial_radial_x1')
        rows = d['gamma_plus_x1' if s == 'plus' else 'gamma_minus_x1']
        return {k: [_q(c) for c in row] for k, row in enumerate(rows)}
    d = load(knot, 'cs/trivial_radial')
    terms = d['upper' if s == 'plus' else 'lower']['sweep_row']['series']['terms']
    return {int(k): [_laurent(e, Fraction) for e in row] for k, row in sorted(terms.items(), key=lambda t: int(t[0]))}


# ------------------------------------------------------------------ critical points (4_1, 5_2)
def _point(knot, item, point):
    d = load(knot, f'critical/{item}')
    for p in d['points']:
        if p['id'] == point:
            if 'same_as' in p:
                q = dict(_point(knot, item, p['same_as'])); q.update({k: v for k, v in p.items() if k != 'same_as'}); q['id'] = point
                return q
            return p
    raise KeyError(f"{knot}: no point {point}; points: {[p['id'] for p in d['points']]}")


def critical_series(knot, point):
    """the critical series at a point: dict with 'classes' {class: [coefficients]}; exact rationals as Fractions,
       decimal coefficients stay strings (their precision is in 'digits')."""
    p = dict(_point(knot, 'critical_series', point))
    if 'classes' in p:
        p['classes'] = {c: [_q(v) for v in co] for c, co in p['classes'].items()}
    return p


def critical_stokes(knot, point, side):
    """the critical Stokes automorphism S_plus / S_minus at a point: {k: S_k}, S_k[i][j] = {x~ exponent: int}
       (None if not recorded). The rest of the point record (basis, axis factor and series) is critical_point(...)."""
    S = _point(knot, 'critical_stokes', point)['S_plus' if _side(side) == 'plus' else 'S_minus']
    if S is None:
        return None
    out = {}
    for i, row in enumerate(S):
        for j, e in enumerate(row):
            for kn, c in e.items():
                k, n = (int(t) for t in kn.split(','))
                m = out.setdefault(k, [[{} for _ in row] for _ in S])
                m[i][j][n] = int(c)
    return dict(sorted(out.items()))


def critical_point(knot, point):
    """the full critical_stokes record of a point (basis, normalisation, axis factor and axis series)"""
    return _point(knot, 'critical_stokes', point)


# ------------------------------------------------------------------ self test
def selftest():
    bad = 0
    files = manifest()['files']
    for f in files:
        b = (HERE / f['path']).read_bytes()
        ok = hashlib.sha256(b).hexdigest() == f['sha256']
        d = json.loads(b)
        miss = [h for h in HEADER if h not in d]
        if not ok or miss:
            bad += 1
            print('FAIL', f['path'], 'sha256' if not ok else '', 'missing ' + ','.join(miss) if miss else '')
    # one call of each accessor
    phi0 = series('4_1', 'trivial', '1')
    assert phi0[:5] == [1, 0, -1, 0, Fraction(47, 12)], phi0[:5]
    assert stokes('5_2', 'plus', '1')[0][0][0] == 1
    assert critical_series('5_2', 'u_Delta')['classes']['S'][0] == 1
    assert critical_stokes('5_2', 'u_R', 'plus')[0][0][0] == {0: 1}
    trivial_row('5_2', 'plus', 'symbol')
    print(f'{len(files)} files, {bad} failures')
    return bad == 0


if __name__ == '__main__':
    if '--selftest' in sys.argv:
        sys.exit(0 if selftest() else 1)
    print(__doc__)
