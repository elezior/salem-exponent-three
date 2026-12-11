"""Checks for the statement: for m >= 3 the Salem numbers theta_m <= 13/10 are those of the finite list, and
there is none below Lehmer's number.

(a) engine A, m = 3, beta = 13/10, upper test only, everything expanded except the node with the Fibonacci
    prefix of length L; certificate written to disk; width formula asserted at every node.
(b) engine B (independent), same run; node counts by depth and the classification of terminals are compared.
(c) data for Boyd's Lemma 2 along the Fibonacci path.
(d) the two regular families f_n^+- = (z^n (z^2 - z - 1) +- 1)-functions: membership, expansion, theta_3 = 1.
(e) cross-check against two independent lists of Pisot numbers (tree to depth 60 below 1.999; brute force in
    [2, 3.2]): theta_m for every polynomial of the lists, m = 3..12.
(f) m = 4..14: finite trees with both engines.
"""
import json
import os
import sys
import time
from fractions import Fraction

from flint import fmpz_poly

import salem_m as A
import salem_m_b as B

BETA = Fraction(13, 10)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
os.makedirs(OUT, exist_ok=True)


def fib(n):
    a, b, out = 1, 1, []
    for _ in range(n):
        out.append(a)
        a, b = b, a + b
    return out


def rowkey(rows):
    d = {}
    for r in rows:
        if r['salem'] is None:
            d[tuple(r['P'])] = 'one'
        else:
            d[tuple(r['P'])] = 'inside' if r['inside'] else 'above'
    return d


def part_a_b(L):
    F = fib(L)
    log = []
    t0 = time.time()
    terms, stats, opn = A.search(3, BETA, None, maxdepth=10 ** 6, log=log, stop_prefix=F, check_width=True)
    rows, problems = A.classify(terms, 3, BETA)
    ta = time.time() - t0
    assert not problems, problems
    assert [o[0] for o in opn] == [tuple(F)], opn
    print('(a) engine A: %d nodes, %d terminals, %d width checks, open = the Fibonacci prefix of length %d only, '
          '%.1fs' % (stats['nodes'], len(terms), stats.get('width_checks', 0), L, ta))
    print('    by depth:', [stats['by_depth'].get(k, 0) for k in range(1, stats['height'] + 1)])
    ka = rowkey(rows)
    print('    Pisot polynomials at terminals: %d; theta_3 = 1: %d; 1 < theta_3 <= 13/10: %d; > 13/10: %d'
          % (len(ka), sum(v == 'one' for v in ka.values()), sum(v == 'inside' for v in ka.values()),
             sum(v == 'above' for v in ka.values())))
    with open(os.path.join(OUT, 'certificate_m3_L%d.txt' % L), 'w') as fh:
        fh.write('# m = 3, beta = 13/10, upper test only; one line per decision: prefix | u_n | decision\n')
        for prefix, un, what in log:
            fh.write('%s | %d | %s\n' % (' '.join(map(str, prefix)), un, what))
    t0 = time.time()
    termsB, statsB, opnB = B.search(3, BETA, None, maxdepth=10 ** 6, stop_prefix=F)
    kb = B.classify(termsB, 3, BETA)
    tb = time.time() - t0
    assert opnB == [tuple(F)], opnB
    da = [stats['by_depth'].get(k, 0) for k in range(1, stats['height'] + 1)]
    db = [statsB['by_depth'].get(k, 0) for k in range(1, max(statsB['by_depth']) + 1)]
    print('(b) engine B: %d nodes, %d terminals, %.1fs;  node counts by depth equal: %s;  classifications equal: %s'
          % (statsB['nodes'], len(termsB), tb, da == db, ka == kb))
    assert da == db and ka == kb
    assert sorted(t[0] for t in terms) == sorted(t[0] for t in termsB)
    return rows, stats


def part_c(Lmax):
    F = fib(Lmax + 2)
    print('(c) Fibonacci path: n, a_n = u_n - w_n, b_n = w*_n - u_n, width')
    first = None
    for n in range(3, Lmax + 1):
        node = A._node_from_prefix(F[:n])
        wn, wsn = node[4], node[8]
        a, b = F[n] - wn, wsn - F[n]
        if n >= 12:
            print('    n=%2d  a=%s  b=%s  width=%s = %.5f %s' % (n, a, b, a + b, float(a + b),
                                                              '< 9/4' if a + b < Fraction(9, 4) else ''))
        if first is None and a + b < Fraction(9, 4):
            first = n
    print('    first n with width < 9/4: N =', first)
    return first


def series(num, den, N):
    """First N coefficients of num/den (ascending integer lists, den[0] = +-1)."""
    out = []
    num = list(num) + [0] * N
    for k in range(N):
        s = num[k] - sum(den[j] * out[k - j] for j in range(1, min(k, len(den) - 1) + 1))
        assert s % den[0] == 0
        out.append(s // den[0])
    return out


def part_d(nmax):
    F = fib(nmax + 5)
    bad = 0
    for n in range(2, nmax + 1):
        for sgn in (1, -1):
            # A = z^n (z^2 - z - 1) + sgn  (ascending)
            Aco = [0] * (n + 3)
            Aco[0] += sgn
            Aco[n] += -1
            Aco[n + 1] += -1
            Aco[n + 2] += 1
            Astar = list(reversed(Aco))
            eps = sgn                                  # sgn A(0)
            f = series([eps * c for c in Aco], Astar, n + 1)
            ok_exp = (f[:n] == F[:n] and f[n] == F[n] - sgn)
            # Pisot part
            non, cyc, zpow, content = A.split_cyclotomic(fmpz_poly(Aco))
            ok_p = (len(non) == 1 and non[0][1] == 1 and zpow == 0)
            P0 = non[0][0]
            if P0[P0.degree()] < 0:
                P0 = -P0
            if n <= 60:
                o, i, u = A._outside_inside(P0)
                ok_p = ok_p and (o, i, u) == (1, P0.degree() - 1, 0)
            info = A.salem_of(P0, 3)
            ok_s = info['salem'] is None
            # the explicit identity  A* + eps z^3 A = (1 + eps z^(n+2)) (z - 1)^2 (z + 1)
            lhs = [0] * (n + 6)
            for i, c in enumerate(Astar):
                lhs[i] += c
            for i, c in enumerate(Aco):
                lhs[i + 3] += eps * c
            rhs = fmpz_poly([1] + [0] * (n + 1) + [eps]) * fmpz_poly([-1, 1]) ** 2 * fmpz_poly([1, 1])
            ok_id = fmpz_poly(lhs) == rhs
            if not (ok_exp and ok_p and ok_s and ok_id):
                bad += 1
                print('    FAIL n=%d sgn=%d' % (n, sgn), ok_exp, ok_p, ok_s, ok_id)
    print('(d) families z^n (z^2 - z - 1) +- 1, 2 <= n <= %d: expansion = Fibonacci up to index n-1 and '
          'u_n -+ 1 at n; one non-cyclotomic factor; theta_3 = 1; identity: failures = %d' % (nmax, bad))
    return bad


def part_e(tree_inside_by_m):
    p1 = os.path.join(HERE, '..', 'data', 'pisot_b1999_N60.json')            # layout of the published package
    p2 = os.path.join(HERE, '..', 'data', 'brute_pisot_2_3.2.json')
    if not os.path.exists(p1):
        p1 = os.path.join(HERE, '..', 'wf', 'p2-compute', 'data', 'pisot_b1999_N60.json')
        p2 = os.path.join(HERE, '..', 'wf', 'p2-boydparry', 'brute_pisot_2_3.2.json')
    polys = set()
    d = json.load(open(p1))
    for r in d['pisot']:
        polys.add(tuple(reversed(r['poly'])))            # stored descending
    n1 = len(polys)
    for p in json.load(open(p2)):
        polys.add(tuple(p))                              # stored ascending
    print('(e) lists: %d Pisot polynomials below 1.999 (tree to depth 60), %d in [2, 3.2] (brute force)'
          % (n1, len(polys) - n1))
    ok = True
    for m in range(3, 13):
        found = set()
        for p in polys:
            if len(p) < 2:
                continue
            P0 = fmpz_poly(list(p))
            if P0[P0.degree()] < 0:
                P0 = -P0
            if P0.degree() == 2 and [int(P0[i]) for i in range(3)] == [int(P0[2 - i]) for i in range(3)]:
                continue                                 # reciprocal quadratic
            info = A.salem_of(P0, m)
            if info['salem'] is None:
                continue
            T = info['salem']
            if A.poly_sign_at(T, Fraction(1)) < 0 and A.poly_sign_at(T, BETA) >= 0:
                found.add(tuple(int(P0[i]) for i in range(P0.degree() + 1)))
        tree = tree_inside_by_m[m]
        print('    m=%2d: lists give %d polynomials with 1 < theta_m <= 13/10; tree gives %d; '
              'lists subset of tree: %s; tree subset of lists: %s'
              % (m, len(found), len(tree), found <= tree, tree <= found))
        ok = ok and found <= tree
    return ok


def part_g(L1, L2):
    """Direct confirmation of the lemma on the Fibonacci path between the lengths L1 and L2: the subtree below
    the node (F_0..F_(L1-1)), expanded except for the node (F_0..F_(L2-1)), must contain exactly the terminals
    P_(n,eta), L1 <= n <= L2 - 1, both signs, all with theta_3 = 1."""
    F = fib(L2)
    terms, stats, opn = A.search(3, BETA, None, maxdepth=10 ** 6, start=F[:L1], stop_prefix=F[:L2])
    rows, problems = A.classify(terms, 3, BETA)
    exp = {}
    for n in range(L1 - 2, L2 + 3):
        for eta in (1, -1):
            co = [0] * (n + 3)
            co[0] += eta
            co[n] -= 1
            co[n + 1] -= 1
            co[n + 2] += 1
            non, cyc, zp, ct = A.split_cyclotomic(fmpz_poly(co))
            P0 = non[0][0]
            if P0[P0.degree()] < 0:
                P0 = -P0
            exp[tuple(int(P0[i]) for i in range(P0.degree() + 1))] = (n, eta)
    found = sorted(exp.get(tuple(r['P'])) for r in rows if tuple(r['P']) in exp)
    want = sorted((n, eta) for n in range(L1, L2) for eta in (1, -1))
    ok = (not problems and [o[0] for o in opn] == [tuple(F)] and len(rows) == len(terms) == len(found)
          and found == want and all(r['salem'] is None for r in rows))
    print('(g) below the Fibonacci node, lengths %d..%d: %d nodes, %d terminals = the polynomials P_(n,eta), '
          '%d <= n <= %d, both signs, all with theta_3 = 1, nothing else: %s'
          % (L1, L2, stats['nodes'], len(terms), L1, L2 - 1, ok))
    return ok


def part_f():
    res = {}
    for m in range(4, 15):
        terms, stats, opn = A.search(m, BETA, None, maxdepth=10 ** 6, check_width=True)
        rows, problems = A.classify(terms, m, BETA)
        assert not problems and not opn
        termsB, statsB, opnB = B.search(m, BETA, None, maxdepth=10 ** 6)
        kb = B.classify(termsB, m, BETA)
        ka = rowkey(rows)
        assert not opnB and ka == kb, m
        da = [stats['by_depth'].get(k, 0) for k in range(1, stats['height'] + 1)]
        db = [statsB['by_depth'].get(k, 0) for k in range(1, max(statsB['by_depth']) + 1)]
        assert da == db
        ins = [r for r in rows if r['inside']]
        res[m] = (rows, stats)
        print('(f) m=%2d: finite tree, %d nodes, height %d (both engines agree); P with 1 < theta_m <= 13/10: %d; '
              'values: %s' % (m, stats['nodes'], stats['height'], len(ins),
                              ', '.join(sorted(set(r['theta_m'][:8] for r in ins)))))
    return res


if __name__ == '__main__':
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    rows3, stats3 = part_a_b(L)
    N = part_c(L)
    assert N is not None and N < L - 1, 'stop prefix too short for Lemma 2'
    bad = part_d(300)
    resf = part_f()
    inside = {3: set(tuple(r['P']) for r in rows3 if r['inside'])}
    allrows = {3: rows3}
    for m, (rows, stats) in resf.items():
        inside[m] = set(tuple(r['P']) for r in rows if r['inside'])
        allrows[m] = rows
    ok = part_e(inside)
    ok = part_g(L, 70) and ok
    # final table
    table = []
    for m in sorted(allrows):
        for r in allrows[m]:
            if r['inside']:
                table.append({'m': m, 'P': r['P'], 'deg': r['deg'], 'eps': r['eps'], 'theta_m': r['theta_m'],
                              'salem': r['salem'], 'cycS': r['cycS']})
    table.sort(key=lambda t: (t['theta_m'], t['m'], t['deg']))
    with open(os.path.join(OUT, 'table_m_ge_3.json'), 'w') as fh:
        json.dump(table, fh, indent=0)
    print('TABLE: %d pairs (P, m) with m >= 3 and 1 < theta_m <= 13/10; distinct Salem numbers: %d; smallest: %s'
          % (len(table), len(set(t['theta_m'] for t in table)), min(t['theta_m'] for t in table)))
    print('ALL CHECKS PASSED' if (bad == 0 and ok) else 'SOME CHECK FAILED')
