"""Complete the m -> m+1 shift for 2/n (n odd).

m = (n+1)/2, shifted start 1/(m+1), remainder 3/k with k = n(m+1).
- 3 | n:      3/k collapses to 1/(k/3)              (2 fractions, n > 3)
- m odd:      k even, 3/k = 1/(k/2) + 1/k          (even split)
- m even:     k = 2 (mod 3) whenever 3 does not divide n, and
              3/k = 1/((k+1)/3) + 1/(k(k+1)/3)     (mod-3 split)
So the shift always gives 3 distinct unit fractions (2 when 3 | n, n > 3).
"""
from fractions import Fraction

def shifted(n):
    m = (n + 1) // 2
    k = n * (m + 1)
    assert Fraction(2, n) - Fraction(1, m + 1) == Fraction(3, k)
    if n % 3 == 0:
        return m, k, [m + 1, k // 3]
    if m % 2 == 1:
        return m, k, [m + 1, k // 2, k]
    assert k % 3 == 2
    return m, k, [m + 1, (k + 1) // 3, k * (k + 1) // 3]

for n in range(5, 2002, 2):
    m, k, dens = shifted(n)
    assert sum(Fraction(1, d) for d in dens) == Fraction(2, n)
    assert len(set(dens)) == len(dens) and dens == sorted(dens)
    # k mod 3 is never 1: 0 iff 3 | n, else 2
    assert k % 3 == (0 if n % 3 == 0 else 2)

for n in (5, 7, 9, 11, 13, 17, 19, 23):
    m, k, dens = shifted(n)
    print(f"2/{n} = " + " + ".join(f"1/{d}" for d in dens),
          f"  (m={m}, k={k})")
print("verified: odd n = 5..2001, exact, distinct increasing denominators")
