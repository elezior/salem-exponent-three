"""m = 2: two-sided trees on consecutive intervals; exact classification; counts comparable with Boyd 1978.
Usage: python run_m2.py a0 a1 a2 ...   (decreasing or increasing list of rationals; consecutive pairs = intervals)
Writes out/m2_<alpha>_<beta>.json and prints one summary line per interval."""
import json
import os
import sys
import time
from fractions import Fraction

import salem_m as A

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
os.makedirs(OUT, exist_ok=True)


def run(m, alpha, beta, max_nodes=None):
    t0 = time.time()
    terms, stats, opn = A.search(m, beta, alpha, maxdepth=10 ** 6, max_nodes=max_nodes)
    if stats.get('aborted'):
        print('m=%d [%s, %s]: ABORTED after %d nodes (height %d), %.0fs'
              % (m, alpha, beta, stats['nodes'], stats['height'], time.time() - t0), flush=True)
        return None
    rows, problems = A.classify(terms, m, beta)
    assert not problems and not opn
    inside = []
    for r in rows:
        if r['salem'] is None:
            continue
        T = r['salem']
        # alpha <= theta_m <= beta  <=>  T(alpha) <= 0 <= T(beta)   (T(1) < 0, one root > 1)
        if A.poly_sign_at(T, Fraction(1)) < 0 and A.poly_sign_at(T, alpha) <= 0 <= A.poly_sign_at(T, beta):
            inside.append(r)
    vals = sorted(set(r['theta_m'] for r in inside))
    dt = time.time() - t0
    print('m=%d [%s, %s]: %d nodes, height %d, %d terminals; Pisot polynomials: %d (theta_m = 1: %d); '
          'P with theta_m in the interval: %d; distinct Salem numbers: %d; max deg P %d; %.0fs'
          % (m, alpha, beta, stats['nodes'], stats['height'], len(terms), len(rows),
             sum(r['salem'] is None for r in rows), len(inside), len(vals),
             max((r['deg'] for r in inside), default=0), dt), flush=True)
    for v in vals:
        rs = [r for r in inside if r['theta_m'] == v]
        print('      %s  deg %d  from %d P' % (v[:14], len(rs[0]['salem']) - 1, len(rs)), flush=True)
    for r in rows:
        r.pop('T', None)
        r['prefixes'] = [list(p) for p in r['prefixes'][:3]]
    name = 'm%d_%s_%s.json' % (m, str(alpha).replace('/', 'over'), str(beta).replace('/', 'over'))
    with open(os.path.join(OUT, name), 'w') as fh:
        json.dump({'m': m, 'alpha': str(alpha), 'beta': str(beta), 'stats': stats,
                   'inside': inside, 'n_rows': len(rows)}, fh)
    return inside


if __name__ == '__main__':
    m = int(sys.argv[1])
    pts = [Fraction(x) for x in sys.argv[2:] if not x.startswith('cap=')]
    cap = next((int(x[4:]) for x in sys.argv[2:] if x.startswith('cap=')), None)
    for hi, lo in zip(pts, pts[1:]):
        if run(m, lo, hi, cap) is None:
            break
