"""Centre 1/2 of the Farey gap polynomial: neighbours and the two
centre coefficients 1/(2m), m = largest odd <= N. Also checks what
palindrome alone forces for any polynomial. Stdlib only, exact
Fraction arithmetic."""
from fractions import Fraction
from math import gcd

def farey(n):
    return sorted({Fraction(a, b) for b in range(1, n + 1)
                   for a in range(b + 1) if gcd(a, b) == 1})

for n in range(2, 61):
    f = farey(n)
    gaps = [f[i + 1] - f[i] for i in range(len(f) - 1)]
    m = n if n % 2 else n - 1          # largest odd <= n
    t = len(gaps) // 2                 # half the (even) gap count
    assert len(gaps) == 2 * t
    # 1/2 is the exact middle term; first half of gaps sums to 1/2
    assert f[t] == Fraction(1, 2), (n, f[t])
    assert sum(gaps[:t]) == Fraction(1, 2)
    assert sum(gaps[t:]) == Fraction(1, 2)
    # neighbours of 1/2 and the two centre coefficients
    assert f[t - 1] == Fraction(m - 1, 2 * m), (n, f[t - 1])
    assert f[t + 1] == Fraction(m + 1, 2 * m), (n, f[t + 1])
    assert gaps[t - 1] == gaps[t] == Fraction(1, 2 * m)
    # centre gap against end gap 1/n: ratio 1/2 (n odd), n/(2(n-1)) (n even)
    ratio = gaps[t] / gaps[0]
    assert ratio == (Fraction(1, 2) if n % 2 else Fraction(n, 2 * (n - 1)))

# Palindrome alone: centre pair equal, halves sum to 1/2, but the
# centre value is free -- (a, b, b, a) with 2a + 2b = 1, any b.
for b in [Fraction(0), Fraction(1, 10), Fraction(1, 4),
          Fraction(3, 10), Fraction(1, 2)]:
    a = (1 - 2 * b) / 2
    coeffs = [a, b, b, a]
    assert coeffs == coeffs[::-1] and sum(coeffs) == 1
    assert coeffs[1] == coeffs[2] == b
    assert sum(coeffs[:2]) == Fraction(1, 2)
# b = 3/10 is the non-Farey example 1/5, 3/10, 3/10, 1/5 (Section 14.3)

for n in range(2, 12):
    f = farey(n)
    gaps = [f[i + 1] - f[i] for i in range(len(f) - 1)]
    m = n if n % 2 else n - 1
    t = len(gaps) // 2
    print(f"N={n:2d} m={m:2d} neighbours {f[t-1]} < 1/2 < {f[t+1]}"
          f"  centre coefficients {gaps[t-1]}, {gaps[t]}")
print("all checks passed: N=2..60 neighbours, centre gaps 1/(2m),"
      " halves sum to 1/2; palindrome centre value free")
