"""Sign, rotation and Jensen comparison check for Section 25.

Exact part (stdlib only): Farey gaps are positive, palindromic and
sum to 1; the reduced polynomial R(y), y = x + 1/x, is counted in
(-2, 2] by a Sturm sequence over the rationals.  Each Sturm term is
rescaled by a positive factor to primitive integers, which does not
change any sign.  This certifies: all roots of P_N on the unit
circle for N <= 16, first failure N = 17 (91 on, 4 off), and
all-on again at N = 22, 25, 26 in the range checked.

Numerical part: the rotation identity at sample angles, and the
Jensen quadratic J^{2,0} from quoted decimal gamma values.  The
gamma decimals are numerical inputs, not proved here; the exact
counterexample 1 + 2x + 2x^2 shows positive coefficients alone do
not force real roots.
"""
import cmath
import math
from fractions import Fraction
from math import gcd


def farey_gaps(n):
    a, b, c, d = 0, 1, 1, n
    seq = [Fraction(0, 1)]
    while c <= n:
        k = (n + b) // d
        a, b, c, d = c, d, k * c - a, k * d - b
        seq.append(Fraction(a, b))
    return [seq[i + 1] - seq[i] for i in range(len(seq) - 1)]


def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_mod(p, d):
    p = trim(p)
    while len(p) >= len(d) and any(p):
        c = p[-1] / d[-1]
        shift = len(p) - len(d)
        for j in range(len(d)):
            p[shift + j] -= c * d[j]
        p = trim(p)
    return p


def primitive(p):
    """Positive rescaling to primitive integer coefficients."""
    dens = 1
    for c in p:
        dens = dens * c.denominator // gcd(dens, c.denominator)
    ints = [int(c * dens) for c in p]
    g = 0
    for v in ints:
        g = gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]
    return [Fraction(v) for v in ints]


def sturm_count(p, lo, hi):
    """Distinct real roots of p in (lo, hi], exact."""
    if len(p) == 1:
        return 0
    deriv = trim([i * p[i] for i in range(1, len(p))])
    seq = [primitive(trim(p)), primitive(deriv)]
    while True:
        r = trim([-c for c in poly_mod(seq[-2], seq[-1])])
        if len(r) == 1 and r[0] == 0:
            break
        seq.append(primitive(r))
        if len(r) == 1:
            break

    assert len(seq[-1]) == 1, "R not squarefree: roots not simple"

    def variations(x):
        signs = []
        for poly in seq:
            v = sum(c * x ** i for i, c in enumerate(poly))
            if v != 0:
                signs.append(1 if v > 0 else -1)
        return sum(1 for a, b in zip(signs, signs[1:]) if a != b)

    return variations(lo) - variations(hi)


def y_polynomial(gaps):
    """R(y) with R(x + 1/x) = P_N(x) / ((x + 1) x^k)."""
    # Divide by x + 1: q[0] = gaps[0], q[i] + q[i-1] = gaps[i].
    q = [gaps[0]]
    for i in range(1, len(gaps) - 1):
        q.append(gaps[i] - q[-1])
    assert q[-1] == gaps[-1] and q == q[::-1]
    k = (len(q) - 1) // 2
    # S_j(y) = x^j + x^-j: S_0 = 2, S_1 = y, S_{j+1} = y S_j - S_{j-1}
    S = [[Fraction(2)], [Fraction(0), Fraction(1)]]
    for j in range(2, k + 1):
        nxt = [Fraction(0)] * (j + 1)
        for i, c in enumerate(S[j - 1]):
            nxt[i + 1] += c
        for i, c in enumerate(S[j - 2]):
            nxt[i] -= c
        S.append(trim(nxt))
    R = [Fraction(0)] * (k + 1)
    R[0] += q[k]
    for j in range(1, k + 1):
        for i, c in enumerate(S[j]):
            R[i] += q[k + j] * c
    return trim(R)


expected_off = {17: 4, 18: 4, 19: 4, 20: 8, 21: 4, 23: 8, 24: 8}
for N in range(2, 27):
    gaps = farey_gaps(N)
    assert all(g > 0 for g in gaps)          # coefficient sign: +
    assert gaps == gaps[::-1] and sum(gaps) == 1
    deg = len(gaps) - 1
    assert deg % 2 == 1
    R = y_polynomial(gaps)
    inside = sturm_count(R, Fraction(-2), Fraction(2))
    on = 1 + 2 * inside                      # root -1 plus pairs
    off = deg - on
    assert off == expected_off.get(N, 0), (N, on, off)
    print(f"N={N:2d} deg={deg:3d} on={on:3d} off={off}")

# Rotation identity, numerically: e^{-i d theta/2} P_N(e^{i theta})
# is real for every theta (palindrome), for N = 5 and N = 17 alike.
for N in (5, 17):
    gaps = farey_gaps(N)
    d = len(gaps) - 1
    for degrees in (0, 30, 90, 179):
        th = math.radians(degrees)
        x = cmath.exp(1j * th)
        val = cmath.exp(-1j * d * th / 2) * sum(
            float(g) * x ** i for i, g in enumerate(gaps))
        assert abs(val.imag) < 1e-9, (N, degrees, val)
print("rotation identity: rotated value real at sample angles")

# Jensen quadratic from quoted gamma decimals (numerical inputs):
# J^{2,0}(x) = gamma0 + 2 gamma1 x + gamma2 x^2.
gamma = [0.497120778188314, 0.0114859721575727, 0.000246904036140636]
a, b, c = gamma[2], 2 * gamma[1], gamma[0]
disc = b * b - 4 * a * c
assert disc > 0
roots = sorted(((-b - math.sqrt(disc)) / (2 * a),
                (-b + math.sqrt(disc)) / (2 * a)))
assert all(r < 0 for r in roots)
print(f"J^(2,0) roots approx {roots[0]:.2f}, {roots[1]:.2f} "
      "(both negative real)")

# Positive coefficients alone do not force real roots:
# 1 + 2x + 2x^2 has discriminant 4 - 8 = -4 < 0.
assert 2 * 2 - 4 * 2 * 1 == -4
print("counterexample 1+2x+2x^2: positive, roots -1/2 +- i/2")
print("all checks passed")
