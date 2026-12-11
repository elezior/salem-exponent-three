"""Brute-force check, independent of the Dufresnoy-Pisot theory.

All monic integer polynomials of degree d with coefficients in [-H, H] are enumerated; the Pisot polynomials
among them are found by floating-point eigenvalues of the companion matrix and then certified (python-flint,
ball arithmetic); for each of them and each m = 3..12 the polynomial z^m P + sgn(P(0)) P* is factored and its
root > 1, if any, is compared with 13/10 exactly.  The pairs (P, m) found must be exactly the pairs of the
table of the paper whose P lies in the box.

Usage: python brute_check.py            (boxes: degree <= 8 with H = 3, degree 9 with H = 2)
"""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import fmpz_poly

import salem_m as A

BETA = Fraction(13, 10)
HERE = os.path.dirname(os.path.abspath(__file__))


def pisot_in_box(d, H, chunk=200000):
    """Yield ascending coefficient tuples (c_0..c_(d-1), 1) of the Pisot polynomials of degree d in the box."""
    base = 2 * H + 1
    N = base ** d
    found = []
    idx_pow = base ** np.arange(d, dtype=np.int64)
    for start in range(0, N, chunk):
        ids = np.arange(start, min(N, start + chunk), dtype=np.int64)
        co = (ids[:, None] // idx_pow[None, :]) % base - H              # c_0..c_(d-1)
        # necessary conditions: P(0) != 0, P(1) < 0, sign P(-1) = (-1)^d
        p1 = co.sum(axis=1) + 1
        signs = (-1) ** np.arange(d)
        pm1 = (co * signs[None, :]).sum(axis=1) + (-1) ** d
        keep = (co[:, 0] != 0) & (p1 < 0) & (pm1 * ((-1) ** d) > 0)
        co = co[keep]
        if len(co) == 0:
            continue
        # companion matrices
        M = np.zeros((len(co), d, d))
        M[:, np.arange(1, d), np.arange(0, d - 1)] = 1.0
        M[:, :, d - 1] = -co
        ev = np.abs(np.linalg.eigvals(M))
        nout = (ev > 1.0 + 1e-7).sum(axis=1)
        nnear = (np.abs(ev - 1.0) <= 1e-7).sum(axis=1)
        cand = (nout == 1) | ((nout <= 1) & (nnear > 0))               # near-circle cases go to the exact test
        for row in co[cand]:
            found.append(tuple(int(x) for x in row) + (1,))
    return found


def certify(cands):
    out = []
    for c in cands:
        P = fmpz_poly(list(c))
        content, facs = P.factor()
        if len(facs) != 1 or facs[0][1] != 1:
            continue                                                    # reducible: not a Pisot minimal polynomial
        o, i, u = A._outside_inside(P)
        if (o, i, u) == (1, P.degree() - 1, 0):
            # the root outside must be real and positive: P(1) < 0 was imposed, so there is a root > 1
            out.append(c)
    return out


def pairs_of(polys):
    res = set()
    for c in polys:
        P0 = fmpz_poly(list(c))
        d = P0.degree()
        if d == 2 and c[0] == 1:
            continue                                                    # reciprocal quadratic
        for m in range(3, 13):
            info = A.salem_of(P0, m)
            if info['salem'] is None:
                continue
            T = info['salem']
            if A.poly_sign_at(T, Fraction(1)) < 0 and A.poly_sign_at(T, BETA) >= 0:
                res.add((c, m))
    return res


def main():
    table = json.load(open(os.path.join(HERE, 'out', 'table_m_ge_3.json')))
    ok = True
    for d, H in ((1, 3), (2, 3), (3, 3), (4, 3), (5, 3), (6, 3), (7, 3), (8, 3), (9, 2)):
        t0 = time.time()
        cands = pisot_in_box(d, H)
        pis = certify(cands)
        got = pairs_of(pis)
        want = set((tuple(r['P']), r['m']) for r in table
                   if r['deg'] == d and max(abs(x) for x in r['P']) <= H)
        same = (got == want)
        ok = ok and same
        print('degree %d, |coefficients| <= %d: %d polynomials, %d candidates, %d Pisot polynomials (certified); '
              'pairs (P, m), 3 <= m <= 12, with 1 < theta_m <= 13/10: %d; table: %d; equal: %s; %.0fs'
              % (d, H, (2 * H + 1) ** d, len(cands), len(pis), len(got), len(want), same, time.time() - t0),
              flush=True)
    print('BRUTE-FORCE CHECK PASSED' if ok else 'BRUTE-FORCE CHECK FAILED')
    return ok


if __name__ == '__main__':
    sys.exit(0 if main() else 1)
