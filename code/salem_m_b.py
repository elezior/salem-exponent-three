"""Engine B: an independent implementation of the tree for Salem's construction with exponent m.

Differences from salem_m.py (engine A): no recurrences at all.  For every node (u_0..u_(n-1)) the polynomials
D_n and D*_n are obtained from scratch by solving the defining linear systems; a child u_n is accepted when
   (i)   w_n <= u_n <= w*_n            (Dufresnoy-Pisot),
   (ii)  B_(n+1)(beta) <= 0            where D_(n+1) is solved from scratch for the extended prefix,
   (iii) optionally B*_(n+1)(alpha) <= 0.
Terminal nodes: u_n = w_n (f = D_n/E_n) or u_n = w*_n (f = D*_n/E*_n).
The linear algebra is done by fraction-free Gaussian elimination over the integers (Bareiss), not shared with
engine A.  Identification of the terminals uses a second route as well: numerical root counting with mpmath-free
interval arithmetic is avoided; instead Pisot polynomials are recognised with python-flint factorisation and
the Salem factor by exact sign evaluations (Sturm-free: one sign change on (1, infinity)).
"""
import math
import sys
import time
from fractions import Fraction

from flint import fmpz_poly


def bareiss_solve(M, rhs):
    """Solve M x = rhs over Q (M integer n x n, rhs integer), fraction-free.  Returns list of Fractions or None."""
    n = len(M)
    A = [list(row) + [r] for row, r in zip(M, rhs)]
    prev = 1
    for k in range(n):
        piv = next((r for r in range(k, n) if A[r][k] != 0), None)
        if piv is None:
            return None
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
        for i in range(k + 1, n):
            for j in range(k + 1, n + 1):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
            A[i][k] = 0
        prev = A[k][k]
    x = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        s = Fraction(A[i][n]) - sum(A[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / A[i][i]
    return x


def solve_D(u, sign):
    """D = sign z^n + d_(n-1) z^(n-1) + .. + d_0 with D - (u_0 + .. + u_(n-1) z^(n-1)) E = O(z^n),
    E(z) = sign z^n D(1/z).  Unknown vector (d_0..d_(n-1)).  Returns ascending list incl. leading term."""
    n = len(u)
    M = [[0] * n for _ in range(n)]
    rhs = [0] * n
    for k in range(n):
        M[k][k] += 1
        rhs[k] = u[k]
        for j in range(1, k + 1):
            M[k][n - j] -= sign * u[k - j]
    x = bareiss_solve(M, rhs)
    if x is None:
        return None
    return x + [Fraction(sign)]


def next_coeff(D, u, sign):
    """Coefficient of z^n in D/E (n = len(u)), E = sign z^n D(1/z):  the number w_n (sign -1) or w*_n (sign +1)."""
    n = len(u)
    # series of D/E up to z^n: (D - sum_{j<n} u_j z^j E)[z^n] / E[0], E[0] = sign*D[n] = 1
    E = [sign * c for c in reversed(D)]
    val = Fraction(0)
    # coefficient n of D is sign; (U*E)[n] = sum_{j=0}^{n-1} u_j E[n-j]
    val = D[n] - sum(u[j] * E[n - j] for j in range(n))
    return val


def peval(p, x):
    v = Fraction(0)
    for c in reversed(p):
        v = v * x + c
    return v


def Bval(D, m, x, sign):
    E = [sign * c for c in reversed(D)]
    return x ** m * peval(D, x) + peval(E, x)


def search(m, beta, alpha=None, maxdepth=60, stop_prefix=None):
    beta = Fraction(beta)
    alpha = Fraction(alpha) if alpha is not None else None
    stop_prefix = tuple(stop_prefix) if stop_prefix is not None else None
    u0max = int(math.floor((beta ** (m + 1) - 1) / (beta ** m - beta)))
    terminals, open_nodes = [], []
    by_depth = {}
    stack = [[u0] for u0 in range(u0max, 0, -1)]
    nodes = 0
    while stack:
        u = stack.pop()
        n = len(u)
        nodes += 1
        by_depth[n] = by_depth.get(n, 0) + 1
        D = solve_D(u, -1)
        wn = next_coeff(D, u, -1)
        Ds = solve_D(u, 1) if (n >= 3 or u[0] >= 2) else None
        wsn = next_coeff(Ds, u, 1) if Ds is not None else None
        lo = math.ceil(wn)
        if n == 1 and u[0] == 1:
            lo = max(lo, 1)
        un = lo
        children = []
        while True:
            if wsn is not None and n >= 2 and un > wsn:
                break
            if un == wn:
                terminals.append((tuple(u) + (un,), 'low', D))
                un += 1
                continue
            unew = u + [un]
            Dnext = solve_D(unew, -1)
            if Bval(Dnext, m, beta, -1) > 0:
                break
            if wsn is not None and n >= 2 and un == wsn:
                terminals.append((tuple(u) + (un,), 'high', Ds))
                un += 1
                continue
            if alpha is not None:
                Dsn = solve_D(unew, 1) if (n + 1 >= 3 or u[0] >= 2) else None
                if Dsn is not None and Bval(Dsn, m, alpha, 1) > 0:
                    un += 1
                    continue
            children.append(unew)
            un += 1
        for c in reversed(children):
            if len(c) > maxdepth or (stop_prefix is not None and tuple(c) == stop_prefix):
                open_nodes.append(tuple(c))
            else:
                stack.append(c)
    return terminals, {'nodes': nodes, 'by_depth': by_depth}, open_nodes


def classify(terminals, m, beta):
    """Independent identification: returns sorted list of (Pisot polynomial ascending tuple, status) where status
    is 'one' (theta_m = 1) or the Salem minimal polynomial (ascending tuple) when 1 < theta_m <= beta,
    or 'above' when theta_m > beta."""
    beta = Fraction(beta)
    out = {}
    for prefix, kind, D in terminals:
        if any(c.denominator != 1 for c in D):
            continue
        co = [int(c) for c in D]
        if co[-1] < 0:
            co = [-c for c in co]
        content, facs = fmpz_poly(co).factor()
        non = [(q, e) for q, e in facs if not q.is_cyclotomic() and not (q.degree() == 1 and q[0] == 0)]
        if len(non) != 1 or non[0][1] != 1:
            out[tuple(co)] = 'BAD'
            continue
        P0 = non[0][0]
        k = P0.degree()
        p = [int(P0[i]) for i in range(k + 1)]
        if p[-1] < 0:
            p = [-c for c in p]
        eps = 1 if p[0] > 0 else -1
        S = [0] * (k + m + 1)
        for i, c in enumerate(p):
            S[i + m] += c
        for i, c in enumerate(reversed(p)):
            S[i] += eps * c
        # remove the factor (z - 1) as often as possible, then decide by signs
        while sum(S) == 0:
            # synthetic division by (z - 1), ascending coefficients
            q = [0] * (len(S) - 1)
            carry = 0
            for i in range(len(S) - 1, 0, -1):
                carry += S[i]
                q[i - 1] = carry
            S = q
        s1 = sum(S)
        if s1 > 0:
            out[tuple(p)] = 'one'             # no sign change on (1, infinity): no root > 1
        else:
            vb = Fraction(0)
            for c in reversed(S):
                vb = vb * beta + c
            out[tuple(p)] = 'inside' if vb >= 0 else 'above'
    return out


if __name__ == '__main__':
    m = int(sys.argv[1])
    beta = Fraction(sys.argv[2])
    alpha = None if sys.argv[3] in ('-', 'none') else Fraction(sys.argv[3])
    maxdepth = int(sys.argv[4]) if len(sys.argv) > 4 else 40
    t0 = time.time()
    terminals, stats, open_nodes = search(m, beta, alpha, maxdepth)
    cl = classify(terminals, m, beta)
    print('engine B: m = %d beta = %s alpha = %s maxdepth = %d: %d nodes, %d terminals, %d open, %.1fs'
          % (m, beta, alpha, maxdepth, stats['nodes'], len(terminals), len(open_nodes), time.time() - t0))
    print('  by depth:', [stats['by_depth'].get(k, 0) for k in range(1, max(stats['by_depth']) + 1)])
    print('  Pisot polynomials: %d;  theta_m = 1: %d;  inside (1, beta]: %d;  above: %d;  bad: %d'
          % (len(cl), sum(v == 'one' for v in cl.values()), sum(v == 'inside' for v in cl.values()),
             sum(v == 'above' for v in cl.values()), sum(v == 'BAD' for v in cl.values())))
