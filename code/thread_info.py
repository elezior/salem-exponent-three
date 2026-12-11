"""Structure of the tree along the Fibonacci thread u_n = F_(n+1) (f_0 = 1/(1 - z - z^2)) for a given m, beta.
Prints, for each n, w_n - u_n and w*_n - u_n, and the fate of every sibling subtree (explored completely,
upper test only)."""
import sys
from fractions import Fraction

import salem_m as S


def fib(n):
    a, b = 1, 1
    out = []
    for _ in range(n):
        out.append(a)
        a, b = b, a + b
    return out


def main(m, beta, N):
    beta = Fraction(beta)
    F = fib(N + 3)
    for n in range(3, N + 1):
        u = F[:n]
        node = S._node_from_prefix(u)
        _, Dm, Dn, wm, wn, Dsm, Dsn, wsm, wsn = node
        line = 'n=%2d  u_n=%d  w_n-u_n=%s (%.6f)  w*_n-u_n=%s (%.6f)' % (
            n, F[n], wn - F[n], float(wn - F[n]), wsn - F[n], float(wsn - F[n]))
        # children: all integers in [w_n, w*_n] passing the beta test
        Bm = S.B_plain(Dm, m, beta)
        Bn = S.B_plain(Dn, m, beta)
        kids = []
        un = -(-wn.numerator // wn.denominator)
        while un <= wsn:
            if un == wn:
                kids.append((un - F[n], 'T-low'))
            else:
                c = (un - wn) / (u[-1] - wm)
                if (1 + beta) * Bn - c * beta * Bm > 0:
                    kids.append((un - F[n], 'cut-beta'))
                    break
                if un == wsn:
                    kids.append((un - F[n], 'T-high'))
                elif un == F[n]:
                    kids.append((0, 'thread'))
                else:
                    # explore the sibling subtree completely
                    terms, stats, opn = S.search(m, beta, None, maxdepth=n + 40, start=u + [un])
                    rows, problems = S.classify(terms, m, beta)
                    desc = []
                    for r in rows:
                        desc.append('P deg %d theta_m=%s' % (r['deg'], r['theta_m'][:10]))
                    kids.append((un - F[n], 'subtree: %d nodes, height %d, %d terminals, open %d: %s' % (
                        stats['nodes'], stats['height'] - n, len(terms), stats['open'], '; '.join(desc))))
            un += 1
        print(line)
        for k in kids:
            print('        u_n = F%+d : %s' % k)


if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
