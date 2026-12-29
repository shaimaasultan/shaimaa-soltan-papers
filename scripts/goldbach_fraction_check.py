"""Goldbach partitions in (u+v)/(u*v) fraction form.

Twin pairs: numerator u+v = 12k moves, step = numerator increase.
Goldbach partitions of fixed N: numerator u+v = N is fixed;
the denominator p*(N-p) = r^2 - d^2 (r = N/2) carries the step.
Stdlib only. Run: python3 goldbach_fraction_check.py
"""
from fractions import Fraction
from math import gcd


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


# 1. Identity for every partition a + (N-a) = N, small N exhaustive.
for N in range(4, 200):
    for a in range(1, N):
        assert Fraction(N, a * (N - a)) == Fraction(1, a) + Fraction(1, N - a)

# 2. Goldbach pairs: fraction reduced except the centre p = N/2 prime.
#    Off centre: a prime divisor q of N dividing p*(N-p) would divide
#    p or N-p, hence both N and one member, forcing the other member
#    to share q -- impossible for distinct primes. So gcd = 1.
#    Centre N = 2p: gcd(2p, p^2) = p for odd p (N=10: 10/25 = 2/5),
#    and 4 for p = 2 (N=4: 4/4 = 1 = 1/2 + 1/2).
for N in range(4, 2000, 2):
    for p in range(2, N):
        if is_prime(p) and is_prime(N - p):
            g = gcd(N, p * (N - p))
            if 2 * p == N:
                assert g == (4 if p == 2 else p), (N, p, g)
            else:
                assert g == 1, (N, p)

# 3. Denominator step between successive Goldbach p values (p increasing
#    toward the centre): D(p+delta) - D(p) = delta*(N - 2p - delta).
for N in range(4, 500, 2):
    ps = [p for p in range(2, N // 2 + 1) if is_prime(p) and is_prime(N - p)]
    for p, q in zip(ps, ps[1:]):
        delta = q - p
        assert q * (N - q) - p * (N - p) == delta * (N - 2 * p - delta)

# 4. N = 2688: 88 unordered representations, numerator fixed at 2688.
N = 2688
pairs = [(p, N - p) for p in range(2, N // 2 + 1)
         if is_prime(p) and is_prime(N - p)]
assert len(pairs) == 88, len(pairs)
r = N // 2
for p, q in pairs:
    d = r - p
    assert p * q == r * r - d * d
    assert Fraction(N, p * q) == Fraction(1, p) + Fraction(1, q)
    assert gcd(N, p * q) == 1

nearest = pairs[-1]   # closest to centre: largest denominator, smallest fraction
extreme = pairs[0]    # smallest p: smallest denominator, largest fraction
print("N=2688 representations:", len(pairs))
print("nearest pair", nearest, "d =", r - nearest[0],
      "fraction", f"{N}/{nearest[0] * nearest[1]}")
print("extreme pair", extreme, "d =", r - extreme[0],
      "fraction", f"{N}/{extreme[0] * extreme[1]}")
print("denominators:", extreme[0] * extreme[1], "to", nearest[0] * nearest[1],
      " numerator fixed at", N)

# 5. Twin contrast: numerator moves.
for k in (12, 17, 18):
    u, v = 6 * k - 1, 6 * k + 1
    assert is_prime(u) and is_prime(v)
    assert Fraction(u + v, u * v) == Fraction(1, u) + Fraction(1, v)
    print(f"twin k={k}: {u}+{v}={u+v}, fraction {u+v}/{u*v}")

print("All checks passed. Goldbach and twin infinitude remain open;")
print("the fraction encodes each pair, it does not certify the next one.")
