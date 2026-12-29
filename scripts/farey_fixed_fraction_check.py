"""Neighbours of a fixed fraction a/q in the Farey sequence F_N.

For reduced 0 < a/q < 1 with q <= N:
  left neighbour  p/b has a*b - p*q = 1, so b = a^{-1} (mod q),
  right neighbour c/d has c*q - a*d = 1, so d = -a^{-1} (mod q),
  and b, d are the largest such denominators <= N.
The two gap-polynomial coefficients around a/q are 1/(q*b) and 1/(q*d).
They are equal only for q = 2, i.e. only around the centre 1/2.
Stdlib only, exact integer/Fraction arithmetic.
"""
from fractions import Fraction
from math import gcd

def farey(N):
    out = []
    for q in range(1, N + 1):
        for a in range(0, q + 1):
            if gcd(a, q) == 1:
                out.append(Fraction(a, q))
    return sorted(set(out))

def largest_le(N, residue, q):
    # largest b <= N with b % q == residue % q, residue in 1..q-1
    r = residue % q
    b = N - ((N - r) % q)
    assert 1 <= b <= N and b % q == r
    return b

for N in range(2, 81):
    F = farey(N)
    pos = {x: i for i, x in enumerate(F)}
    for q in range(2, N + 1):
        for a in range(1, q):
            if gcd(a, q) != 1:
                continue
            x = Fraction(a, q)
            i = pos[x]
            left, right = F[i - 1], F[i + 1]
            inv = pow(a, -1, q)          # a^{-1} mod q
            b = largest_le(N, inv, q)    # left denominator
            d = largest_le(N, -inv, q)   # right denominator
            assert left.denominator == b, (N, x, left, b)
            assert right.denominator == d, (N, x, right, d)
            assert x - left == Fraction(1, q * b)
            assert right - x == Fraction(1, q * d)
            assert b + q > N and d + q > N   # no mediant fits: true neighbours
            # equal coefficients around a/q exactly at the centre q = 2
            assert ((x - left) == (right - x)) == (q == 2), (N, x)
            # mirror fraction (q-a)/q swaps the two denominators
            j = pos[Fraction(q - a, q)]
            assert F[j - 1].denominator == d and F[j + 1].denominator == b

# Worked examples
F5 = farey(5)
assert F5 == [Fraction(0), Fraction(1,5), Fraction(1,4), Fraction(1,3),
              Fraction(2,5), Fraction(1,2), Fraction(3,5), Fraction(2,3),
              Fraction(3,4), Fraction(4,5), Fraction(1)]
# around 1/3 in F5: coefficients 1/12, 1/15; around 2/3 swapped: 1/15, 1/12
assert Fraction(1,3) - Fraction(1,4) == Fraction(1,12)
assert Fraction(2,5) - Fraction(1,3) == Fraction(1,15)
assert Fraction(2,3) - Fraction(3,5) == Fraction(1,15)
assert Fraction(3,4) - Fraction(2,3) == Fraction(1,12)
# centre 1/2 is the q=2 case: inv = -inv (mod 2), so b = d = largest odd m
for N in range(2, 81):
    m = N if N % 2 else N - 1
    F = farey(N); i = F.index(Fraction(1,2))
    assert F[i] - F[i-1] == F[i+1] - F[i] == Fraction(1, 2*m)

print("all checks passed: neighbours of every a/q, N=2..80")
print("F5 around 1/3: 1/12, 1/15 ; around 2/3: 1/15, 1/12 ; centre 1/2: 1/10, 1/10")
print("equal left/right coefficients around a/q  <=>  q = 2")
