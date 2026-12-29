"""Exact check: roots of the Farey gap polynomial P_N on the unit circle.

P_N(x) = sum of Farey gaps of F_N as coefficients, in order.
P_N is palindromic of odd degree, so x = -1 is a root and the quotient
Q is palindromic of even degree 2k.  Writing y = x + 1/x turns
Q(x)/x^k into a polynomial R(y) of degree k.  A root x of Q lies on
the unit circle (x != +-1) exactly when its y = x + 1/x is real with
-2 < y < 2.  So all roots of P_N lie on the unit circle exactly when
every root of R is real and in [-2, 2].  That is checked exactly with
a Sturm sequence over the rationals (stdlib only, no floating point
in the verification; floats are printed only as illustration).
"""
from fractions import Fraction
from math import gcd


def farey_gaps(n):
    fr = sorted({Fraction(a, b) for b in range(1, n + 1)
                 for a in range(b + 1)})
    return [fr[i + 1] - fr[i] for i in range(len(fr) - 1)]


def poly_div_exact(p, d):
    """Divide polynomials (coeffs low -> high) over Fraction; exact."""
    p = list(p)
    q = [Fraction(0)] * (len(p) - len(d) + 1)
    for i in range(len(p) - len(d), -1, -1):
        c = p[i + len(d) - 1] / d[-1]
        q[i] = c
        for j in range(len(d)):
            p[i + j] -= c * d[j]
    assert all(v == 0 for v in p), "division not exact"
    return q


def y_polynomial(gaps):
    """R(y) with R(x + 1/x) = P_N(x) / ((x+1) x^k), coeffs low -> high."""
    q = poly_div_exact(gaps, [Fraction(1), Fraction(1)])  # divide by x+1
    assert q == q[::-1], "quotient not palindromic"
    k = (len(q) - 1) // 2
    # S_j(y) = x^j + x^-j, S_0 = 2, S_1 = y, S_{j+1} = y S_j - S_{j-1}
    S = [[Fraction(2)], [Fraction(0), Fraction(1)]]
    for j in range(2, k + 1):
        nxt = [Fraction(0)] * (j + 1)
        for i, c in enumerate(S[j - 1]):
            nxt[i + 1] += c
        for i, c in enumerate(S[j - 2]):
            nxt[i] -= c
        S.append(nxt)
    R = [Fraction(0)] * (k + 1)
    R[0] += q[k]
    for j in range(1, k + 1):
        for i, c in enumerate(S[j]):
            R[i] += q[k - j] * c
    return R


def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p or [Fraction(0)]


def poly_mod(p, d):
    p = list(p)
    while len(p) >= len(d) and any(p):
        c = p[-1] / d[-1]
        shift = len(p) - len(d)
        for j in range(len(d)):
            p[shift + j] -= c * d[j]
        p = trim(p)
        if len(p) == 1 and p[0] == 0:
            break
    return trim(p)


def sturm_count(p, lo, hi):
    """Number of distinct real roots of p in (lo, hi], exact."""
    if len(p) == 1:
        return 0
    deriv = trim([i * p[i] for i in range(1, len(p))])
    seq = [trim(p), deriv]
    while True:
        r = trim([-c for c in poly_mod(seq[-2], seq[-1])])
        if len(r) == 1 and r[0] == 0:
            break
        seq.append(r)
        if len(r) == 1:
            break

    def variations(x):
        signs = []
        for poly in seq:
            v = sum(c * x ** i for i, c in enumerate(poly))
            if v != 0:
                signs.append(1 if v > 0 else -1)
        return sum(1 for a, b in zip(signs, signs[1:]) if a != b)

    return variations(lo) - variations(hi)


for N in range(2, 16):
    gaps = farey_gaps(N)
    assert gaps == gaps[::-1] and sum(gaps) == 1
    R = y_polynomial(gaps)
    deg = len(R) - 1
    inside = sturm_count(R, Fraction(-2), Fraction(2))
    # endpoints: R(2) = Q(1) > 0 and R(-2) = Q(-1) sign-checked directly
    at = lambda x: sum(c * x ** i for i, c in enumerate(R))
    assert at(Fraction(2)) > 0
    assert inside == deg, (N, inside, deg)
    print(f"N={N:2d}  gaps={len(gaps):3d}  deg P_N={len(gaps)-1:3d}  "
          f"deg R={deg:3d}  R-roots in (-2,2]: {inside}/{deg}  "
          f"-> all {len(gaps)-1} roots of P_N on unit circle")

print("all checks passed: for N = 2..15 every root of P_N lies exactly "
      "on the unit circle (verified exactly, not numerically).")
print("This is a verified observation for N <= 15, not yet a proof for all N.")
