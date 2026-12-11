"""Checks for the section "Integer symmetric matrices" of the paper.

For every pair (P, m) of the table (m >= 3) and of the m = 2 lists:
  (1) beta_n are half-integers and the moments M_k are integers (first 2N+8 terms);
  (2) the Chebyshev algorithm terminates after N steps with all a_k^2 > 0: the M_k are the moments of a
      probability measure nu with exactly N atoms;
  (3) the monic orthogonal polynomial p_N has integer coefficients, R(z) = z^N p_N(z + 1/z) divides
      S = z^m P + eps P*, the Salem polynomial T of theta_m divides R, R(1) != 0: the atoms are numbers
      x + 1/x with x a root of S, x != 1, one atom is theta_m + 1/theta_m and the others lie in [-2, 2);
  (4) h = determinant of the Hankel matrix of size N.
Prints the statistics quoted in the paper.
"""
import json
import os
import sys
from fractions import Fraction

from flint import fmpz_poly, fmpq_poly

import moments as M
import salem_m as A

HERE = os.path.dirname(os.path.abspath(__file__))
ISM14 = ['1.17628', '1.18836', '1.20002', '1.21639', '1.21972', '1.23039', '1.23631', '1.24072', '1.25622',
         '1.26123', '1.26729', '1.28063', '1.29348', '1.29567']


def monic_ops(b, a2):
    """Coefficient lists (ascending Fractions) of the monic orthogonal polynomials p_0..p_N."""
    ps = [[Fraction(1)]]
    N = len(b)
    for k in range(N):
        p = ps[-1]
        new = [Fraction(0)] * (len(p) + 1)
        for i, c in enumerate(p):
            new[i + 1] += c
            new[i] -= b[k] * c
        if k >= 1:
            for i, c in enumerate(ps[-2]):
                new[i] -= a2[k - 1] * c
        ps.append(new)
    return ps


def lift(p):
    """z^N p(z + 1/z) as ascending Fractions (p ascending, degree N)."""
    N = len(p) - 1
    out = [Fraction(0)] * (2 * N + 1)
    # (z + 1/z)^k z^N = z^(N-k) (z^2 + 1)^k
    pw = [Fraction(1)]
    for k in range(N + 1):
        for i, c in enumerate(pw):
            out[N - k + i] += p[k] * c
        nxt = [Fraction(0)] * (len(pw) + 2)
        for i, c in enumerate(pw):
            nxt[i] += c
            nxt[i + 2] += c
        pw = nxt
    return out


def check_pair(P, m):
    deg = len(P) - 1
    NN = 2 * (deg + m) + 8
    beta = M.beta_sequence(P, m, NN)
    assert all((2 * x).denominator == 1 for x in beta) and beta[0] == 1
    mom = M.moments(beta, NN)
    assert all(x.denominator == 1 for x in mom) and mom[0] == 1
    b, a2, norms = M.jacobi(mom[:NN - (NN % 2)])
    N = len(b)
    assert len(a2) == N and a2[-1] == 0, 'no termination'
    assert all(x > 0 for x in a2[:-1]) and all(x > 0 for x in norms)
    # all the NN moments computed (not only the 2N used by the algorithm) are those of the N-atom measure:
    # M_k = (A^k)_(00) for the matrix A of the three-term recurrence.  Because Phi(1/z) = -Phi(z), the series
    # sum M_k y^(-k-1) is a rational function of y with a denominator of degree v <= (deg + m + 1)/2; the
    # moments of the N-atom measure obey a recurrence of order N.  So equality for k < v + N is equality for
    # all k, and NN = 2 (deg + m) + 8 > v + N.
    assert N <= (deg + m + 1) // 2, 'more atoms than the degree of the denominator allows'
    v = [Fraction(0)] * N
    v[0] = Fraction(1)
    for k in range(NN):
        assert v[0] == mom[k], 'moment %d differs' % k
        new = [Fraction(0)] * N
        for i in range(N):
            if v[i] == 0:
                continue
            new[i] += b[i] * v[i]
            if i + 1 < N:
                new[i + 1] += v[i]
            if i >= 1:
                new[i - 1] += a2[i - 1] * v[i]
        v = new
    pN = monic_ops(b, a2[:-1])[N]
    assert all(c.denominator == 1 for c in pN), 'p_N not integral'
    R = fmpz_poly([int(c) for c in lift(pN)])
    eps = 1 if P[0] > 0 else -1
    S = [0] * (deg + m + 1)
    for i, c in enumerate(P):
        S[i + m] += c
    for i, c in enumerate(reversed(P)):
        S[i] += eps * c
    Sp = fmpz_poly(S)
    # an atom at y = -2 lifts to (z + 1)^2 while S may contain z + 1 only once: compare the roots, i.e. the
    # squarefree part of R must divide S
    Rq = fmpq_poly(R)
    Rsf = Rq / Rq.gcd(Rq.derivative())
    q, r = divmod(fmpq_poly(Sp), Rsf)
    assert r == 0, 'a root of R is not a root of S'
    assert R(1) != 0, 'atom at y = 2'
    info = A.salem_of(fmpz_poly(P), m)
    assert info['salem'] is not None
    T = info['T']
    q2, r2 = divmod(fmpq_poly(R), fmpq_poly(T))
    assert r2 == 0, 'T does not divide R'
    h = Fraction(1)
    for x in norms:
        h *= x
    assert h.denominator == 1
    integer = all(x.denominator == 1 for x in b) and all(x.denominator == 1 for x in a2)
    return N, int(h), integer, b, a2


def main():
    t = json.load(open(os.path.join(HERE, 'out', 'table_m_ge_3.json')))
    hs = []
    for r in t:
        N, h, integer, b, a2 = check_pair(r['P'], r['m'])
        hs.append(h)
        if r['theta_m'].startswith('1.17628'):
            print('   Lehmer, m=%d, deg P=%d: N=%d h=%d  b=%s  a^2=%s'
                  % (r['m'], r['deg'], N, h, ' '.join(map(str, b)), ' '.join(map(str, a2[:-1]))))
    print('m >= 3: %d pairs checked; h = 1 for %d; other values of h: %s'
          % (len(t), sum(1 for x in hs if x == 1), sorted(x for x in hs if x != 1)))
    vals3 = sorted(set(r['theta_m'][:7] for r in t))
    print('m >= 3: Salem numbers %s; equal to the list of McKee-Smyth: %s' % (vals3, vals3 == ISM14))
    tot = 0
    small_uni, big_uni_other = set(), set()
    names = sys.argv[1:]
    if not names:
        dd = os.path.join(HERE, '..', 'data')                      # layout of the published package
        names = [os.path.join(dd, 'm2_pairs_1.125_1.2.json'), os.path.join(dd, 'm2_pairs_1.2_1.3.json')]
    for name in names:
        d = json.load(open(name))
        for r in d['inside']:
            N, h, integer, b, a2 = check_pair(r['P'], 2)
            tot += 1
            key = r['theta_m'][:7]
            if h == 1 and N <= 8:
                small_uni.add(key)
            if h == 1 and N >= 9 and key not in ISM14:
                big_uni_other.add(key)
    print('m = 2: %d pairs checked' % tot)
    print('m = 2: Salem numbers with a pair h = 1 and N <= 8: %s; all in the list of McKee-Smyth: %s'
          % (sorted(small_uni), small_uni <= set(ISM14)))
    print('m = 2: Salem numbers not in that list with a pair h = 1 (then N >= 9): %s' % sorted(big_uni_other))
    print('MEASURE CHECKS PASSED')


if __name__ == '__main__':
    main()
