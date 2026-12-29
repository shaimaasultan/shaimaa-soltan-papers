"""General numerator p/n by the same gap / shift-location method.

Choose a start denominator a > n/p. Then
    p/n - 1/a = (p*a - n) / (a*n) = k / D.
k is the determinant of the pair (1/a, p/n), and gcd(a, n) divides k.
The remainder is finished when k splits into divisors of D; a piece d
gives the unit fraction 1/(D/d).  For p = 2 this is the Rhind case,
k = 2a - n = 2s + 1.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd


def divisors(d):
    return [x for x in range(1, d + 1) if d % x == 0]


def representations(p, n, a, max_pieces=2):
    """Unit-fraction completions of 1/a for p/n by divisor splitting."""
    k, D = p * a - n, a * n
    if k <= 0:
        return []
    assert k % gcd(a, n) == 0  # gcd(a, n) divides k = p*a - n
    out = []
    pieces = [d for d in divisors(D) if d <= k]
    for r in range(1, max_pieces + 1):
        for combo in combinations(pieces, r):
            if sum(combo) == k:
                dens = (a,) + tuple(sorted(D // d for d in combo))
                if len(set(dens)) == len(dens):
                    assert sum(Fraction(1, d) for d in dens) == Fraction(p, n)
                    out.append(dens)
    return out


# Worked examples: (p, n, start a, denominators)
examples = [
    (3, 11, 4, (4, 44)),        # k = 1: Farey-neighbour / basic gap
    (3, 14, 6, (6, 21)),        # k = 4, D = 84: collapse, 4 | 84
    (3, 13, 6, (6, 26, 39)),    # k = 5 = 3 + 2, D = 78
    (4, 13, 4, (4, 26, 52)),    # k = 3 = 2 + 1, D = 52
    (5, 7, 2, (2, 7, 14)),      # k = 3 = 2 + 1, D = 14
]
for p, n, a, dens in examples:
    assert dens in representations(p, n, a)
    print(f"{p}/{n}: a={a}, k={p*a-n}, D={a*n}, gcd(a,n)={gcd(a,n)} -> "
          + " + ".join(f"1/{d}" for d in dens))

# First working start a > n/p for 3/n, remainder in at most two pieces
for n in (7, 11, 13, 17, 19):
    for a in range(n // 3 + 1, 2 * n + 1):
        reps = representations(3, n, a)
        if reps:
            print(f"3/{n}: first working a={a}, k={3*a-n} -> {reps[0]}")
            break

print("verified: formula, gcd(a,n) | k, and every example re-sums exactly")

# Shift-location form: a0 = floor(n/p)+1, k0 in 1..p, k = k0 + p*s.
for p, n in [(2, 13), (3, 13), (4, 13), (5, 7), (3, 25)]:
    a0, k0 = n // p + 1, p * (n // p + 1) - n
    assert 1 <= k0 <= p
    for s in range(20):
        a = a0 + s
        assert p * a - n == k0 + p * s

# gcd(k, a) = gcd(a, n), and collapse k | D iff (k/g) | n.
for p in range(2, 30):
    for n in range(p + 1, 100):
        for a in range(n // p + 1, 100):
            k, D, g = p * a - n, a * n, gcd(a, n)
            assert gcd(k, a) == g and k % g == 0
            assert (D % k == 0) == (n % (k // g) == 0)

# Figure 14 working starts (collapse or two-part split, distinct).
def working(p, n, alo, ahi):
    return [a for a in range(alo, ahi + 1) if representations(p, n, a)]

assert working(3, 13, 5, 12) == [6, 7]
assert working(3, 25, 9, 16) == [10, 12, 13, 14, 15]
print("shift form, gcd(k,a), collapse criterion, Figure 14 rows verified")
