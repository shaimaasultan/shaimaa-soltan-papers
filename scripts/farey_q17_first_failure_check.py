"""Exact check: the Farey unit-circle roots observation first fails at N=17.

P_N is the Farey gap polynomial (coefficients = consecutive Farey gaps).
With d = deg P_N (odd) and R_N(theta) = exp(-i d theta/2) P_N(exp(i theta)),
Section 18 of "When x Disappears" factors

    R_N(theta) = cos(theta/2) * Q_N(cos theta),   deg Q_N = (d-1)/2,

so all roots of P_N lie on the unit circle iff Q_N has (d-1)/2 distinct
roots in (-1, 1).  This script counts those roots *exactly* with a Sturm
sequence over the rationals (stdlib only, fractions.Fraction).

Result: full count for every N = 2..16, but at N = 17 only 45 of the
required 47 roots of Q_17 lie in (-1, 1).  So P_17 does not have all
roots on the unit circle: the general statement is false, and N = 17 is
the first failure.  (Numerically the four off-circle roots of P_17 are
approximately 0.422517 +/- 0.895368i, modulus 0.990053, and their
reciprocals 0.431050 +/- 0.913450i, modulus 1.010047, at angle
+/-64.7377 degrees; the other 91 roots lie on the unit circle.)
"""

from fractions import Fraction
import math


def farey_gaps(n):
    fractions = sorted(
        {
            Fraction(a, b)
            for b in range(1, n + 1)
            for a in range(b + 1)
            if math.gcd(a, b) == 1
        }
    )
    return [fractions[i + 1] - fractions[i] for i in range(len(fractions) - 1)]


def q_coeffs(n):
    """Coefficients (low to high, exact Fractions) of Q_N.

    R_N(theta) = sum_t 2*a_{m-t} cos((2t+1) theta/2), m = (d-1)/2, and
    cos((2t+1) phi)/cos(phi) = S_t(cos 2phi) where S_0 = 1, S_1 = 2x-1,
    S_{t+1} = 2x S_t - S_{t-1}.  Hence Q_N(x) = sum_t 2*a_{m-t} S_t(x).
    """
    gaps = farey_gaps(n)
    d = len(gaps) - 1
    assert d % 2 == 1
    m = (d - 1) // 2
    s = [[1]]
    if m >= 1:
        s.append([-1, 2])
    for t in range(1, m):
        cur = [0] * (t + 2)
        for i, c in enumerate(s[t]):
            cur[i + 1] += 2 * c
        for i, c in enumerate(s[t - 1]):
            cur[i] -= c
        s.append(cur)
    q = [Fraction(0)] * (m + 1)
    for t in range(m + 1):
        coeff = 2 * gaps[m - t]
        for i, c in enumerate(s[t]):
            q[i] += coeff * c
    return q, d


def trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_rem(a, b):
    a = a[:]
    while len(a) >= len(b) and any(a):
        coeff = a[-1] / b[-1]
        shift = len(a) - len(b)
        for i in range(len(b)):
            a[shift + i] -= coeff * b[i]
        trim(a)
        if len(a) == 1 and a[0] == 0:
            break
    return trim(a)


def deriv(p):
    return trim([i * p[i] for i in range(1, len(p))] or [Fraction(0)])


def count_roots_in_minus1_1(q):
    """Exact number of distinct roots of q in (-1, 1), by Sturm's theorem."""
    if len(q) == 1:
        return 0
    seq = [q, deriv(q)]
    while True:
        r = [-c for c in poly_rem(seq[-2], seq[-1])]
        if all(c == 0 for c in r):
            break
        seq.append(r)
        if len(r) == 1:
            break

    def sign_changes(x):
        signs = []
        for p in seq:
            v = Fraction(0)
            for c in reversed(p):
                v = v * x + c
            if v:
                signs.append(1 if v > 0 else -1)
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return sign_changes(Fraction(-1)) - sign_changes(Fraction(1))


def main():
    for n in range(2, 18):
        q, d = q_coeffs(n)
        needed = (d - 1) // 2
        got = count_roots_in_minus1_1(q)
        status = "all roots on unit circle" if got == needed else "FAILURE"
        print(f"N={n:2d}  deg P_N={d:3d}  Q_N roots in (-1,1): {got}/{needed}  {status}")
        if n <= 16:
            assert got == needed, n
        else:
            assert (got, needed) == (45, 47), (got, needed)
    print("Exact Sturm check passed: first failure at N=17 (45/47).")


if __name__ == "__main__":
    main()
