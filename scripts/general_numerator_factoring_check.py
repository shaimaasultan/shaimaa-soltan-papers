"""Rhind-to-factoring for any numerator p: p/n = 1/a + 1/b.

Claim: with k = p*a - n and l = p*b - n, every two-fraction form
satisfies k * l = n * n, exactly as for p = 2. So forms are divisor
pairs of n^2 with k, l == -n (mod p). For prime n the only possible
k < n is k = 1, so at most one form, existing iff p divides n + 1.
When gcd(p, n) = 1, gcd(k, n) = gcd(a, n): a form with k > 1 whose
k shares a factor with n reveals that factor in the start a itself.
Stdlib only.
"""
from fractions import Fraction
from math import gcd

def forms(p, n):
    """All a < b with p/n = 1/a + 1/b, by divisor pairs of n^2."""
    out = []
    for k in range(1, n):            # k < l  <=>  a < b, and k*l = n^2
        if n * n % k:
            continue
        l = n * n // k
        if (n + k) % p or (n + l) % p:
            continue
        a, b = (n + k) // p, (n + l) // p
        assert Fraction(1, a) + Fraction(1, b) == Fraction(p, n)
        assert (p * a - n) * (p * b - n) == n * n
        out.append((a, b, k, l))
    return out

def brute(p, n):
    out = []
    for a in range(n // p + 1, 2 * n // p + 1):  # a<b forces n/p < a < 2n/p
        rest = Fraction(p, n) - Fraction(1, a)
        if rest > 0 and rest.numerator == 1 and rest.denominator > a:
            out.append((a, rest.denominator))
    return out

# exhaustive: divisor-pair enumeration = brute force, identity, gcd rule
for n in range(3, 200):
    for p in range(1, n):
        f = forms(p, n)
        assert [(a, b) for a, b, k, l in f] == brute(p, n), (p, n)
        for a, b, k, l in f:
            assert k * l == n * n and k == p * a - n and l == p * b - n
            if gcd(p, n) == 1:
                assert gcd(k, n) == gcd(a, n)
        # prime n: at most one form, and it needs p | n+1 (k = 1)
        if all(n % d for d in range(2, n)):
            assert len(f) <= 1
            assert bool(f) == ((n + 1) % p == 0), (p, n, f)
            if f:
                assert f[0][2] == 1

# reduced p/n: congruence filter alone suffices (l condition automatic),
# k > 1 reveals a proper factor, and b is factor x multiple:
# g = gcd(a, k), a = g*a', k = g*k'  =>  k' | n, b = (n/k') * a'.
for n in range(3, 300):
    for p in range(1, n):
        if gcd(p, n) != 1:
            continue
        ks = [k for k in range(1, n)
              if n * n % k == 0 and (n + k) % p == 0]
        assert ks == [k for a, b, k, l in forms(p, n)], (p, n)
        for a, b, k, l in forms(p, n):
            assert b * k == n * a
            g = gcd(a, k)
            assert n % (k // g) == 0
            assert b == (n // (k // g)) * (a // g)
            if k > 1:
                assert 1 < gcd(k, n) < n
        if p == 1 or (p == 2 and n % 2 == 1):
            assert len(ks) == sum(1 for k in range(1, n)
                                   if n * n % k == 0)  # filter empty

# fixed p can hide compositeness: only k = 1, or no form at all
assert forms(5, 14) == [(3, 42, 1, 196)]   # 14 composite, reveals nothing
assert forms(7, 15) == []                  # 15 composite, no form
assert forms(3, 25) == [(10, 50, 5, 125)]  # no basic form, k = 5 reveals 5
# non-reduced warning: identity holds, start-sharing can fail; reduce first
assert forms(5, 35) == [(8, 56, 5, 245)]
assert gcd(5, 35) == 5 and gcd(8, 35) == 1
assert Fraction(5, 35) == Fraction(1, 7)

for p, n in [(2, 15), (3, 14), (4, 15), (5, 14), (7, 15),
             (3, 25), (7, 13), (3, 13), (1, 15)]:
    print(f"{p}/{n}:", [(a, b, f"k={k}", f"gcd(k,n)={gcd(k,n)}")
                         for a, b, k, l in forms(p, n)])
print("all checks passed: p<n<200, reduced filter/factor checks n<300")
