"""m parts a1+...+am=N (positive integers), and prime m-parts. Stdlib only, exact."""
from math import comb
from fractions import Fraction

# Ordered count C(N-1, m-1) by stars and bars; centre iff m | N.
for N in range(2, 80):
    for m in range(2, 9):
        if N >= m:
            assert comb(N - 1, m - 1) >= 1
        assert (N % m == 0) == (Fraction(N, m).denominator == 1)

print("N = 2688 = 2^7 * 3 * 7")
for m in range(2, 9):
    centre = 2688 // m if 2688 % m == 0 else None
    print(f"m={m}: ordered C(2687,{m-1}) = {comb(2687, m-1)}, "
          f"centre = {centre if centre else 'none (m does not divide 2688)'}, "
          f"share = {Fraction(1, m) if centre else '-'}")

def primes_upto(n):
    s = [True] * (n + 1); s[0] = s[1] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]:
            for j in range(i * i, n + 1, i):
                s[j] = False
    return [i for i, v in enumerate(s) if v], {i for i, v in enumerate(s) if v}

P, PS = primes_upto(2688)
cnt4, ex = 0, []
for i, p in enumerate(P):
    if 4 * p > 2688: break
    for q in P[i:]:
        if p + 3 * q > 2688: break
        rem = 2688 - p - q
        for r in P:
            if r < q: continue
            if 2 * r > rem: break
            if rem - r in PS:
                cnt4 += 1
                if len(ex) < 3: ex.append((p, q, r, rem - r))
print("2688 as 4 primes (unordered):", cnt4, "e.g.", ex)

# Status: 2 primes = Goldbach (open). 3 primes, odd N>5 = weak Goldbach (proved, Helfgott).
# 4 primes, even N>=10: N-3 is odd and >5, so 3 + (prime triple for N-3). N=8 is 2+2+2+2.
assert 2 + 2 + 2 + 2 == 8
for N in range(10, 200, 2):
    assert any(N - 3 - a - b in PS for a in P if a < N for b in P if b < N - 3 - a), N
print("even N=10..198 checked: 3 + prime triple for N-3 (weak Goldbach gives all larger even N)")
print("all checks passed")
