"""Dictionary between Salem's construction and measures with integer moments (exploration, m >= 2).

For a Pisot polynomial P (monic, ascending ints), eps = sgn P(0), f = eps P/P*, w = z^m f,
    Phi = (1 - w)/(1 + w) = sum phi_n z^n   (phi_0 = 1),
    psi_0 = 2, psi_n = phi_n (n >= 1),  d_n = psi_(n+1) - 2 psi_n + psi_(n-1)  (psi even),
    beta_n = -d_n/4:   beta_0 = 1,  beta_n in (1/2)Z.
Claim to test:  beta_n = int x^n dSigma,  Sigma = sigma + (A/2)(delta_tau + delta_(1/tau)),  sigma >= 0 on the
unit circle, total mass 1; tau = theta_m (absent if theta_m = 1).  Pushing forward by y = x + 1/x gives a
probability measure nu on [-2, 2] u {tau + 1/tau} with integer moments
    M_k = sum_j binom(k, j) beta_(k-2j).
We compute the Hankel determinants and the Jacobi parameters (b_k, a_k^2) of nu in exact arithmetic.
"""
import sys
from fractions import Fraction
from math import comb


def series_ratio(num, den, N):
    """First N coefficients of num/den (ascending lists of Fractions/ints, den[0] != 0)."""
    out = []
    num = list(num) + [0] * N
    for k in range(N):
        s = Fraction(num[k]) - sum(Fraction(den[j]) * out[k - j] for j in range(1, min(k, len(den) - 1) + 1))
        out.append(s / den[0])
    return out


def beta_sequence(P, m, N):
    """P ascending ints (monic Pisot polynomial).  Returns (beta_0..beta_(N-1)) as Fractions."""
    k = len(P) - 1
    eps = 1 if P[0] > 0 else -1
    Pstar = list(reversed(P))
    # 1 + w = (P* + eps z^m P)/P*,  1 - w = (P* - eps z^m P)/P*
    plus = [0] * (k + m + 1)
    minus = [0] * (k + m + 1)
    for i, c in enumerate(Pstar):
        plus[i] += c
        minus[i] += c
    for i, c in enumerate(P):
        plus[i + m] += eps * c
        minus[i + m] -= eps * c
    phi = series_ratio(minus, plus, N + 2)
    psi = [Fraction(2)] + phi[1:]
    beta = []
    for n in range(N):
        prev = psi[1] if n == 0 else psi[n - 1]
        d = psi[n + 1] - 2 * psi[n] + prev
        beta.append(-d / 4)
    return beta


def moments(beta, K):
    """Ordinary moments M_0..M_(K-1) of the push-forward under y = x + 1/x (beta even)."""
    out = []
    for k in range(K):
        s = Fraction(0)
        for j in range(k + 1):
            s += comb(k, j) * beta[abs(k - 2 * j)]
        out.append(s)
    return out


def jacobi(M):
    """Chebyshev algorithm: from moments M_0..M_(2n-1) to (b_0..b_(n-1)), (a_1^2..a_(n-1)^2), exact.
    Stops when a_k^2 = 0 (finite support)."""
    n = len(M) // 2
    b, a2 = [], []
    # sigma[k][l] = <p_k, y^l>
    sig_prev = [Fraction(0)] * (2 * n)
    sig = [Fraction(x) for x in M]
    b.append(sig[1] / sig[0])
    norms = [sig[0]]
    for k in range(1, n):
        new = [Fraction(0)] * (2 * n)
        for l in range(k, 2 * n - k):
            new[l] = sig[l + 1] - b[k - 1] * sig[l] - (a2[k - 2] if k >= 2 else 0) * sig_prev[l]
        if new[k] == 0:
            a2.append(Fraction(0))
            break
        a2.append(new[k] / sig[k - 1])
        b.append(new[k + 1] / new[k] - sig[k] / sig[k - 1])
        norms.append(new[k])
        sig_prev, sig = sig, new
    return b, a2, norms


def describe(name, P, m, N=40):
    beta = beta_sequence(P, m, N)
    M = moments(beta, N)
    b, a2, norms = jacobi(M[:N - (N % 2)])
    print('%s  m=%d  deg P=%d' % (name, m, len(P) - 1))
    print('   beta:', ' '.join(str(x) for x in beta[:22]))
    print('   moments:', ' '.join(str(x) for x in M[:14]))
    print('   b_k :', ' '.join(str(x) for x in b[:20]))
    print('   a_k^2:', ' '.join(str(x) for x in a2[:20]))
    print('   norms h_k/h_(k-1):', ' '.join(str(x) for x in norms[:14]))


if __name__ == '__main__':
    # ascending coefficients
    plastic = [-1, -1, 0, 1]
    describe('plastic (Lehmer)', plastic, 8)
    describe('plastic (theta_3 = 1)', plastic, 3)
    describe('golden ratio', [-1, -1, 1], 2)
    describe('z-2', [-2, 1], 2)
    describe('multinacci 4', [-1, -1, -1, -1, 1], 2)
    # z^5 - 2z^4 - 1  (first-order neighbour of F, e = +2)
    describe('z^5-2z^4-1', [-1, 0, 0, 0, -2, 1], 2)
    # Lehmer with m = 3 (degree 8) and m = 4 (degree 7)
    describe('deg 8 (Lehmer, m=3)', list(reversed([1, 0, -1, -2, -2, -2, -2, -2, -1])), 3)
    describe('deg 7 (Lehmer, m=4)', list(reversed([1, 0, -1, -1, -1, -1, -1, -1])), 4)
    if len(sys.argv) > 1:
        import json
        d = json.load(open(sys.argv[1]))
        rows = sorted(d['inside'], key=lambda r: (r['theta_m'], r['deg']))
        seen = set()
        for r in rows:
            if r['theta_m'][:8] in seen:
                continue
            seen.add(r['theta_m'][:8])
            describe('theta_2 = %s' % r['theta_m'][:10], r['P'], 2)
